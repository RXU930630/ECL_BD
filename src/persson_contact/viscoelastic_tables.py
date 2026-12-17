"""Steady single rigid rough wall. Scaraggi & Persson (2015), Appendix A20."""
import json

import numpy as np
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss

from .psd import PowerSpectrum
from .core import PerssonModel
from .config import Options
from .flow import FlowOptions, pressure_flow
from .interface import make_interface
from .shear import shear_length
from .fluid_friction import scale_inverse_gap, shear_friction_factors
from .macro_output import _csv
from .experiment_excel import _workbook, _sheet


class _StressSpectrum(PowerSpectrum):
    """Vectorized third moments from a common lower bound, without tail subtraction."""
    def moments(self,order,lower,upper):
        if order!=3 or np.ndim(lower):
            return super().moments(order,lower,upper)
        hi = self._check_interval(np.asarray(upper,float))
        if np.any(hi < lower):
            raise ValueError('Reversed moment bounds')
        nodes = self.log10_q*np.log(10.)
        a = np.log(lower)
        grid = np.unique(np.r_[a,nodes[(nodes>a)&(nodes<np.log(self.q1))],np.log(self.q1)])
        if len(grid)==1:
            return np.zeros_like(hi)
        y = np.interp(grid,nodes,self.log10_c*np.log(10.))+4*grid
        beta = np.diff(y)/np.diff(grid)
        def segment(i,width):
            z = beta[i]*width
            return np.exp(y[:-1][i])*width*np.divide(np.expm1(z),z,out=np.ones_like(z),where=z!=0)
        prefix = np.r_[0.,np.cumsum(segment(slice(None),np.diff(grid)))]
        b = np.log(hi)
        i = np.clip(np.searchsorted(grid,b,side='right')-1,0,len(grid)-2)
        return prefix[i]+segment(i,b-grid[i])

    def moment(self,order,lower=None,upper=None):
        return float(self.moments(order,self.q0 if lower is None else lower,
                                  self.q1 if upper is None else upper))


class SlidingContact(PerssonModel):
    """Fixed speed and temperature. Physical heights always use the supplied PSD."""
    def __init__(self, psd, curve, speed, options, q_intervals=512, angular_points=64):
        if not np.isfinite(speed) or speed<=0:
            raise ValueError('Speed magnitude must be positive')
        if type(q_intervals) is not int or not 32<=q_intervals<=20000:
            raise ValueError('q_intervals must be 32..20000')
        if type(angular_points) is not int or not 8<=angular_points<=1024:
            raise ValueError('angular_points must be 8..1024')
        if options.pdf_scale_method!='conservative':
            raise ValueError('Viscoelastic tables require conservative PDF scales')
        knots = psd.log10_q
        lo,hi = np.log10([psd.q0,psd.q1])
        x = np.unique(np.r_[np.linspace(lo,hi,q_intervals+1),knots[(knots>lo)&(knots<hi)]])
        q = np.clip(10**x,psd.q0,psd.q1)
        nodes,w = leggauss(angular_points)
        omega = speed*np.cos((nodes+1)*np.pi/4)
        storage, square = np.empty_like(q), np.empty_like(q)
        for start in range(0,len(q),512):
            block = slice(start,start+512)
            ep,loss = curve.storage_loss(q[block,None]*omega)
            storage[block] = (ep @ (w/2))/(1-curve.nu**2)
            square[block] = ((ep**2+loss**2) @ (w/2))/(1-curve.nu**2)**2
        # The reference modulus cancels identically. Normalize to avoid large moments.
        ref = storage[0]
        self._storage_ratio = PchipInterpolator(x,np.log(storage/ref))
        super().__init__(psd,ref,options.gamma,n_q=options.n_q,
            pdf_afact=options.pdf_afact,pdf_log_step=options.pdf_log_step,
            pdf_scale_method=options.pdf_scale_method,pdf_min_u1_m=options.pdf_min_u1_m,
            pdf_min_relative_contact_area=options.pdf_min_relative_contact_area,
            pdf_max_relative_contact_area=options.pdf_max_relative_contact_area,
            area_model=options.area_model,diffusion_gamma=options.diffusion_gamma)
        self._stress_psd = _StressSpectrum(x,np.log10(psd.evaluate(q)*square/ref**2),
                                         psd.q0,psd.qr,psd.q1)
        self._total_i3 = self._stress_psd.moment(3)
        self._dispersive = np.ptp(square)>1e-12*square.max()

    def _scale_edges(self,lower,upper,count):
        # Resolve rapid area changes near first contact. Uniform in
        # log(log(q/q0)) there, then cap the interval in log(q).
        if not self._dispersive:
            return super()._scale_edges(lower,upper,count)
        edges = [lower]
        step = self.pdf_log_step
        while edges[-1]<upper:
            t = edges[-1]
            dt = min(step,max(t-np.log(self.q0),1e-11)*min(.08,step))
            if len(edges)>20000 or t+dt<=t:
                raise ValueError('Viscoelastic PDF scale resolution exceeded')
            if upper-t<1.5*dt:
                edges.append(upper)
            else:
                edges.append(t+dt)
        return np.linspace(lower,upper,4) if len(edges)<4 else np.asarray(edges)

    def _storage_spectrum(self,q):
        return self.psd.evaluate(q)*np.exp(self._storage_ratio(np.log10(q)))


def run_tables(parameters, psd, curve, out, export_pdf, save_plots):
    raw = parameters['viscoelastic']
    task = raw['table_task']
    if task not in ('contact','flow_factors'):
        raise ValueError('Invalid viscoelastic table task')
    opts = Options(**parameters['options'])
    if len(set(raw['speeds_m_s']))!=len(raw['speeds_m_s']) or len(set(raw['pressures_pa']))!=len(raw['pressures_pa']):
        raise ValueError('Duplicate speeds or pressures in table')
    if opts.area_model!=raw['area_model'] or opts.diffusion_gamma!=raw['diffusion_gamma']:
        raise ValueError('Conflicting contact model settings')
    flow = task=='flow_factors'
    shear = flow and 'shear_flow' in parameters
    if flow:
        if parameters['interface'].get('wall_slip','no_slip')!='no_slip':
            raise NotImplementedError('Viscoelastic tables require no slip')
        fluid = make_interface(parameters['interface'])
        flow_opts = FlowOptions(**parameters['pressure_flow'])
    rows,flows,shears,pdfs,checks = [],[],[],[],[]
    tol = raw['relative_tolerance']
    if not 0 < tol < .1 or raw['q_intervals']>10000 or raw['angular_points']>512:
        raise ValueError('Check tolerance or leave room for doubled quadrature')
    pc = opts.critical_relative_contact_area
    for v in raw['speeds_m_s']:
        model = SlidingContact(psd,curve,v,opts,raw['q_intervals'],raw['angular_points'])
        refined = SlidingContact(psd,curve,v,opts,2*raw['q_intervals'],2*raw['angular_points'])
        critical = model.pressure_for_relative_contact_area(pc)
        hc = model.mean_gap(critical)
        for p in raw['pressures_pa']:
            h = model.mean_gap(p)
            energy,k = model.energy_stiffness(p)
            if h<=0 or not np.isfinite(k):
                raise ValueError(f'Contact saturated at {v} m/s, {p} Pa. Reduce pressure range.')
            key = dict(temperature_c=raw['temperature_c'],speed_m_s=v,pressure_pa=p)
            row = dict(key,relative_contact_area=model.area(p),mean_gap_m=h,
                       energy_j_m2=energy,stiffness_pa_m=k,percolation_pressure_pa=critical,
                       percolation_gap_m=hc)
            rows.append(row)
            energy2,k2 = refined.energy_stiffness(p)
            check = dict(key)
            for name,value in [('relative_contact_area',refined.area(p)),('mean_gap_m',refined.mean_gap(p)),
                               ('energy_j_m2',energy2),('stiffness_pa_m',k2)]:
                if not np.isfinite(value):
                    raise ValueError('Saturation in refined table')
                check[name+'_relative_difference'] = abs(row[name]-value)/max(abs(value),1e-300)
            check['passed'] = all(d<=tol for name,d in check.items() if name.endswith('_difference'))
            checks.append(check)
            if export_pdf or flow:
                gap = np.geomspace(min(h,psd.hrms)*1e-8, max(h,psd.hrms)*40,opts.n_gap)
                pdf = model.gap_distribution(p,gap)
                row.update(pdf_mass_error=pdf.diagnostics.quadrature_mass_error,
                           pdf_unresolved=pdf.diagnostics.unresolved_continuous_mass,
                           pdf_first_moment_error=pdf.diagnostics.first_moment_relative_error)
                if export_pdf:
                    row['pdf_file'] = f'gap_pdf_{len(rows)-1:03d}.csv'
                    pdfs.append((row['pdf_file'],gap,pdf.continuous_density_per_m,pdf.continuous_cdf))
            if flow:
                result = pressure_flow(model,p,fluid,flow_opts,percolation_relative_contact_area=pc)
                flows.append({**key,**result.as_dict()})
            if shear:
                inv = scale_inverse_gap(model,p,parameters['fluid_friction']['minimum_shear_gap_m'])
                factors = shear_friction_factors(h,inv['inverse_gap_m_inv'],psd.hrms,hc)
                shears.append(dict(key,mean_gap_m=h,shear_flow_factor=float(shear_length(h,psd.hrms,hc)/psd.hrms),
                    phi_f=float(factors.phi_f),phi_fs=float(factors.phi_fs),phi_fp=float(factors.phi_fp),**inv))
    out.mkdir(parents=True,exist_ok=True)
    book = _workbook()
    for name,data in [('contact_table',rows),('pressure_flow_table',flows),('shear_flow_table',shears),('viscoelastic_checks',checks)]:
        if data:
            _csv(out/(name+'.csv'),data)
            _sheet(book,name,list(data[0]),[list(r.values()) for r in data])
    book.save(out/'viscoelastic_results.xlsx')
    book.close()
    for name,gap,density,cdf in pdfs:
        np.savetxt(out/name,np.column_stack([gap,density,cdf]),delimiter=',',
                   header='gap_m,continuous_density_per_m,continuous_cdf',comments='')
    status = 'passed' if all(c['passed'] for c in checks) else 'needs_attention'
    print(f'{task}: {len(rows)} cases, q/angle refinement: {status}. Output: {out}')
    summary = dict(numerical_status=status,checks=checks,workflow_status='complete',task=task,parameters_snapshot=parameters,
                   material=curve.diagnostics,area_model=opts.area_model,cases=rows,
                   scope='Steady local rigid roughness. Isotropic transport approximation. No macro coupling.')
    (out/'viscoelastic_diagnostics.json').write_text(json.dumps(summary,ensure_ascii=False,
            indent=2,allow_nan=False),encoding='utf-8')
    if save_plots:
        import matplotlib.pyplot as plt
        fig,axes = plt.subplots(1,2,figsize=(10,4),layout='constrained')
        for p in raw['pressures_pa']:
            group = sorted((r for r in rows if r['pressure_pa']==p),key=lambda r:r['speed_m_s'])
            for ax,col in zip(axes,('relative_contact_area','mean_gap_m')):
                ax.semilogx([r['speed_m_s'] for r in group],[r[col] for r in group],'.-',label=f'{p:g} Pa')
                ax.set(xlabel='Speed [m/s]',ylabel=col)
        axes[0].legend()
        fig.savefig(out/'viscoelastic_contact.png',dpi=150)
        plt.close(fig)
    return summary
