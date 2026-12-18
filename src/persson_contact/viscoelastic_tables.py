"""Steady single rigid rough wall. Scaraggi & Persson (2015), Appendix A20."""
import json
from dataclasses import replace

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
            # Resolve the collapse of remaining roughness at the short-wave end.
            dt=min(dt,step*max(.02,np.log(self.q1)-t))
            if len(edges)>20000 or t+dt<=t:
                raise ValueError('Viscoelastic PDF scale resolution exceeded')
            if upper-t<1.5*dt:
                edges.append(upper)
            else:
                edges.append(t+dt)
        return np.linspace(lower,upper,4) if len(edges)<4 else np.asarray(edges)

    def _compute_conservative_pdf_scales(self,p):
        """Integrate u1=d(A*h)/dA on each resolved area interval."""
        if not self._dispersive:
            return super()._compute_conservative_pdf_scales(p)
        cached=getattr(self,'_conservative_scale_cache',None)
        if cached is not None and cached[0]==p:
            return cached[1]
        from scipy.optimize import brentq
        from .core import ModelResolutionError
        left,right=np.log(self.q0),np.log(self.q1)
        if not 4 <= (right-left)/self.pdf_log_step < 10001:
            raise ModelResolutionError('PDF log step must produce 4..10000 scale nodes')
        contact=self.area(p)
        self.volume_audit={}
        if contact>=self.pdf_max_relative_contact_area:
            empty=np.empty(0)
            return empty,empty,empty,1-contact,0.,0.
        def cutoff(a):
            return brentq(lambda t:self.area(p,float(np.clip(np.exp(t),self.q0,self.q1)))-a,
                          left,right,xtol=1e-14)
        lower=cutoff(self.pdf_max_relative_contact_area)
        upper=cutoff(self.pdf_min_relative_contact_area) if contact<self.pdf_min_relative_contact_area else right
        edges=self._scale_edges(lower,upper,0)
        q=np.clip(np.exp(edges),self.q0,self.q1)
        if upper==right:
            q[-1]=self.q1
        area=self.area(p,q)
        weights=-np.diff(area)
        if np.any(weights<=0):
            raise ModelResolutionError('Unresolved area interval in sliding contact')
        volume=area*np.array([self._mean_gap_above(p/a,float(k)) for a,k in zip(area,q)])
        centers=-np.diff(volume)/weights
        if not np.all(np.isfinite(centers)):
            raise ModelResolutionError('Nonfinite scale gap in sliding contact')
        mid=np.exp((edges[1:]+edges[:-1])/2)
        variance=2*np.pi*self.psd.moments(1,mid,self.q1)
        # Keep the same contiguous range as the parent. Never assign a
        # negative volume to a physical gap or redistribute excluded mass.
        small=np.flatnonzero(centers<self.pdf_min_u1_m)
        stop=int(small[0]) if len(small) else len(weights)
        self.volume_audit=dict(
            resolved_volume_m=float(volume[0]-volume[stop]),
            negative_scale_mass=float(weights[centers<0].sum()),
            excluded_tail_volume_m=float(volume[stop]-volume[-1]))
        result=(centers[:stop],weights[:stop],variance[:stop],
                float(1-area[0]),float(area[-1]-contact),float(weights[stop:].sum()))
        self._conservative_scale_cache=p,result
        return result

    def _storage_spectrum(self,q):
        return self.psd.evaluate(q)*np.exp(self._storage_ratio(np.log10(q)))


def _relative(a,b):
    if not np.isfinite(a) or not np.isfinite(b):
        raise ValueError("Nonfinite local table diagnostic")
    return float(abs(a-b)/max(abs(a),abs(b),1e-300))


def _energy_check(model,p,k):
    # Fixed speed and temperature. dU/dp = -p dh/dp = p/k.
    dp=p*1e-4
    derivative=(model.energy_stiffness(p+dp)[0]-model.energy_stiffness(p-dp)[0])/(2*dp)
    compliance=(model.mean_gap(p-dp)-model.mean_gap(p+dp))/(2*dp)
    return dict(energy_derivative_error=_relative(derivative,p/k),
                gap_derivative_error=_relative(compliance,1/k))


def _transport_bounds(result):
    upper=result.upper_pressure_flow_factor
    if result.upper_bound_unbounded or upper is None:
        return 'unbounded'
    if result.pressure_flow_factor==0:
        return 'blocked' if upper==0 else 'unresolved_zero'
    return 'connected'


def _inverse_moment(centers,weights,cutoff):
    """Piecewise-linear u1 versus lost area. Integrate exactly above cutoff."""
    if len(centers)<2:
        keep=centers>=cutoff
        return float(np.sum(weights[keep]/centers[keep])),float(weights[~keep].sum())
    slopes=2*np.diff(centers)/(weights[:-1]+weights[1:])
    # Limited slopes preserve the cell volume and prevent spurious extrema.
    a,b=slopes[:-1],slopes[1:]
    middle=np.where(a*b>0, np.sign(a)*np.minimum(abs(a),abs(b)),0.)
    half=np.minimum(abs(np.r_[slopes[0],middle,slopes[-1]])*weights/2,centers)
    # A cell with unresolved endpoint cannot support a singular extrapolation.
    half[half>=centers]=0.
    lo,hi=centers-half,centers+half
    flat=hi==lo
    keep=flat & (centers>=cutoff)
    mask=(~flat) & (hi>cutoff)
    width=hi[mask]-lo[mask]
    lower=np.maximum(lo[mask],cutoff)
    moment=np.sum(weights[keep]/centers[keep])+np.sum(weights[mask]*np.log1p((hi[mask]-lower)/lower)/width)
    omitted=weights[hi<cutoff].sum()+weights[(~flat)&(hi==cutoff)].sum()
    omitted+=np.sum(weights[mask]*(lower-lo[mask])/width)
    return float(moment),float(omitted)


def _sliding_inverse(model,p,cutoff):
    if not model._dispersive:
        return scale_inverse_gap(model,p,cutoff)
    if not np.isfinite(cutoff) or cutoff<0:
        raise ValueError('Invalid minimum shear gap')
    u,w,_,high,low,small=model._conservative_pdf_scales(p)
    value,excluded=_inverse_moment(u,w,cutoff)
    return dict(inverse_gap_m_inv=value,uncut_inverse_gap_m_inv=_inverse_moment(u,w,0.)[0],
        half_cutoff_inverse_gap_m_inv=_inverse_moment(u,w,cutoff/2)[0],
        double_cutoff_inverse_gap_m_inv=_inverse_moment(u,w,2*cutoff)[0],
        excluded_shear_probability=excluded,retained_probability=float(w.sum()),
        unrepresented_noncontact_probability=float(high+low+small),
        excluded_small_u1_probability=float(small))


def _shear_row(model,p,h,hc,cutoff):
    inv=_sliding_inverse(model,p,cutoff)
    rms=model.psd.hrms
    factors=shear_friction_factors(h,inv['inverse_gap_m_inv'],rms,hc)
    return dict(mean_gap_m=h,shear_flow_factor=float(shear_length(h,rms,hc)/rms),
                phi_f=float(factors.phi_f),phi_fs=float(factors.phi_fs),
                phi_fp=float(factors.phi_fp),**inv)


_SHEAR = ('shear_flow_factor','phi_f','phi_fs','phi_fp','inverse_gap_m_inv')


def _tight_options(opts):
    """Expand only the resolved magnification range. Keep physical cutoffs fixed."""
    return replace(opts,
        pdf_max_relative_contact_area=1-(1-opts.pdf_max_relative_contact_area)/10,
        pdf_min_relative_contact_area=opts.pdf_min_relative_contact_area/10,
        pdf_min_u1_m=opts.pdf_min_u1_m/10)


def _probe_cutoffs(probe,p,gap,reference,ref_moment,h,hc,tol,pc,
                   fluid=None,flow_opts=None,flow_ref=None,shear_ref=None,cutoff=None):
    """Compare two runs on the refined resolution, excluding physical input changes."""
    centers,weights,*_=probe._conservative_pdf_scales(p)
    pdf=probe.gap_distribution(p,gap)
    d=pdf.diagnostics
    result=dict(tight_area_max=probe.pdf_max_relative_contact_area,
                tight_area_min=probe.pdf_min_relative_contact_area,
                tight_min_u1_m=probe.pdf_min_u1_m,
                reference_missing_mass=reference.unresolved_continuous_mass,
                tight_missing_mass=d.unresolved_continuous_mass,
                reference_center_mean_m=ref_moment,tight_center_mean_m=float(weights@centers),
                reference_pdf_mean_m=reference.analytic_first_moment_m,
                tight_pdf_mean_m=d.analytic_first_moment_m)
    for name in ('center_mean_m','pdf_mean_m'):
        result[name+'_change_over_h']=abs(result['tight_'+name]-result['reference_'+name])/h
    result['mean_sensitive']=max(result['center_mean_m_change_over_h'],result['pdf_mean_m_change_over_h'])>tol
    if flow_ref is not None:
        tight=pressure_flow(probe,p,fluid,flow_opts,percolation_relative_contact_area=pc)
        before,after=map(_transport_bounds,(flow_ref,tight))
        result.update(reference_connectivity=before,tight_connectivity=after)
        for key in ('pressure_flow_factor','geometric_conductivity_m3','upper_pressure_flow_factor'):
            a,b=getattr(flow_ref,key),getattr(tight,key)
            result['reference_'+key]=a
            result['tight_'+key]=b
            result[key+'_absolute_change']=None if a is None or b is None else abs(a-b)
            result[key+'_change']=None if a is None or b is None else _relative(a,b)
        if before!=after:
            state='changed_connectivity'
        elif before not in ('connected','blocked'):
            state='unresolved'
        elif max(result[k+'_change'] for k in ('pressure_flow_factor','geometric_conductivity_m3','upper_pressure_flow_factor'))>tol:
            state='sensitive'
        else:
            state='within_tolerance'
        result['pressure_status']=state
    if shear_ref is not None:
        tight_shear=_shear_row(probe,p,h,hc,cutoff)
        for key in _SHEAR:
            result['reference_'+key]=shear_ref[key]
            result['tight_'+key]=tight_shear[key]
            result[key+'_change']=_relative(shear_ref[key],tight_shear[key])
        result['shear_status']='sensitive' if max(result[k+'_change'] for k in _SHEAR)>tol else 'within_tolerance'
    return result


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
    probes=[]
    pc = opts.critical_relative_contact_area
    for v in raw['speeds_m_s']:
        model = SlidingContact(psd,curve,v,opts,raw['q_intervals'],raw['angular_points'])
        refine_pdf=bool(export_pdf or flow)
        step=opts.pdf_log_step
        if refine_pdf:
            step=min(step,max(step/2,np.log(psd.q1/psd.q0)/10000))
        finer=replace(opts,pdf_log_step=step,n_q=2*opts.n_q)
        refined = SlidingContact(psd,curve,v,finer,2*raw['q_intervals'],2*raw['angular_points'])
        probe=None
        if refine_pdf:
            try:
                probe=SlidingContact(psd,curve,v,_tight_options(finer),2*raw['q_intervals'],2*raw['angular_points'])
            except (ValueError,FloatingPointError) as exc:
                probe_error=str(exc)
        critical = model.pressure_for_relative_contact_area(pc)
        hc = model.mean_gap(critical)
        critical2=refined.pressure_for_relative_contact_area(pc)
        hc2=refined.mean_gap(critical2)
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
            check['contact_refinement_passed']=check.pop('passed')
            check.update(_energy_check(model,p,k))
            check['energy_passed']=max(check['energy_derivative_error'],check['gap_derivative_error'])<=tol
            check['critical_pressure_error']=_relative(critical,critical2)
            check['critical_gap_error']=_relative(hc,hc2)
            check['critical_passed']=max(check['critical_pressure_error'],check['critical_gap_error'])<=tol
            if export_pdf or flow:
                gap = np.geomspace(min(h,psd.hrms)*1e-8, max(h,psd.hrms)*40,opts.n_gap)
                pdf = model.gap_distribution(p,gap)
                row.update(pdf_mass_error=pdf.diagnostics.quadrature_mass_error,
                           pdf_unresolved=pdf.diagnostics.unresolved_continuous_mass,
                           pdf_first_moment_error=pdf.diagnostics.first_moment_relative_error)
                # Check the actual scale probabilities independently. The conservative
                # quadrature_mass field is the target value by construction.
                centers,weights,_,high,low,small=model._conservative_pdf_scales(p)
                raw_mean=float(weights@centers)
                audit=getattr(model,'volume_audit',{})
                fine_pdf=refined.gap_distribution(p,gap)
                centers2,weights2,_,high2,low2,small2=refined._conservative_pdf_scales(p)
                d=pdf.diagnostics
                d2=fine_pdf.diagnostics
                fine_audit=getattr(refined,'volume_audit',{})
                check.update(refined_log_step=step,
                    scale_scheme='area_volume' if model._dispersive else 'elastic_midpoint',
                    resolved_volume_m=audit.get('resolved_volume_m'),
                    excluded_tail_volume_m=audit.get('excluded_tail_volume_m'),
                    negative_scale_mass=audit.get('negative_scale_mass'),
                    refined_negative_scale_mass=fine_audit.get('negative_scale_mass'),
                    cdf_max_abs_difference=float(np.max(abs(pdf.continuous_cdf-fine_pdf.continuous_cdf))),
                    pdf_mass_balance_error=float(max(
                        abs(model.area(p)+sum(weights)+high+low+small-1),
                        abs(refined.area(p)+sum(weights2)+high2+low2+small2-1))),
                    retained_center_mean_m=raw_mean,
                    scale_and_cutoff_bias_m=raw_mean-h,
                    broadening_bias_m=d.analytic_first_moment_m-raw_mean,
                    pdf_total_bias_m=d.analytic_first_moment_m-h,
                    missing_high_area=high,missing_low_area=low,missing_small_u1=small,
                    pdf_step_refined=bool(step<opts.pdf_log_step),
                    pdf_missing_mass=max(d.unresolved_continuous_mass,d2.unresolved_continuous_mass),
                    pdf_mean_bias=max(abs(d.first_moment_relative_error),abs(d2.first_moment_relative_error)))
                check['cdf_converged']=bool(step<opts.pdf_log_step and check['cdf_max_abs_difference']<=tol)
                check['mass_resolved']=bool(max(check['pdf_mass_balance_error'],check['pdf_missing_mass'])<=tol)
                check['pdf_passed']=check['cdf_converged'] and check['pdf_mass_balance_error']<=min(tol,1e-10)
                check['pdf_abs_bias_m']=abs(check['pdf_total_bias_m'])
                check['pdf_signed_relative_bias']=d.first_moment_relative_error
                # Reflected Gaussian broadening changes the mean even at infinite resolution.
                check['closure_status']='needs_attention' if check['pdf_mean_bias']>tol else 'within_tolerance'
                if export_pdf:
                    row['pdf_file'] = f'gap_pdf_{len(rows)-1:03d}.csv'
                    pdfs.append((row['pdf_file'],gap,pdf.continuous_density_per_m,pdf.continuous_cdf))
            if flow:
                result = pressure_flow(model,p,fluid,flow_opts,percolation_relative_contact_area=pc)
                flows.append({**key,**result.as_dict()})
                result2=pressure_flow(refined,p,fluid,flow_opts,percolation_relative_contact_area=pc)
                check.update(connectivity=_transport_bounds(result),refined_connectivity=_transport_bounds(result2),
                    pressure_factor_error=_relative(result.pressure_flow_factor,result2.pressure_flow_factor),
                    conductivity_error=_relative(result.geometric_conductivity_m3,result2.geometric_conductivity_m3))
                check['connectivity_resolved']=(check['connectivity']==check['refined_connectivity']
                    and check['connectivity'] in ('connected','blocked'))
                # Compare the computed lower solution independently of what the
                # missing probability allows. A zero lower bound cannot certify sealing.
                check['pressure_passed']=(check['connectivity']==check['refined_connectivity']
                    and max(check['pressure_factor_error'],check['conductivity_error'])<=tol)
            if shear:
                cutoff=parameters['fluid_friction']['minimum_shear_gap_m']
                base=_shear_row(model,p,h,hc,cutoff)
                fine=_shear_row(refined,p,refined.mean_gap(p),hc2,cutoff)
                shears.append({**key,**base})
                names=_SHEAR
                for name in names:
                    check[name+'_error']=_relative(base[name],fine[name])
                check['half_cutoff_sensitivity']=_relative(base['inverse_gap_m_inv'],base['half_cutoff_inverse_gap_m_inv'])
                check['double_cutoff_sensitivity']=_relative(base['inverse_gap_m_inv'],base['double_cutoff_inverse_gap_m_inv'])
                check['shear_passed']=max(check[n+'_error'] for n in names)<=tol
            check['passed']=all(val for name,val in check.items() if name.endswith('_passed'))
            if refine_pdf:
                report=dict(key,relative_contact_area=row['relative_contact_area'],
                            critical_area=pc,refined_area=refined.area(p),reference_log_step=step)
                try:
                    if probe is None:
                        raise ValueError(probe_error)
                    report.update(_probe_cutoffs(probe,p,gap,d2,float(weights2@centers2),
                        refined.mean_gap(p),hc2,tol,pc,fluid if flow else None,
                        flow_opts if flow else None,result2 if flow else None,
                        fine if shear else None,cutoff if shear else None))
                    sensitive=report['mean_sensitive'] or any(report.get(k,'within_tolerance')!='within_tolerance'
                                                             for k in ('pressure_status','shear_status'))
                    state='needs_attention' if sensitive else 'within_tolerance'
                except (ValueError,FloatingPointError,OverflowError) as exc:
                    state='not_checked'
                    report['error']=str(exc)
                report.update(truncation_status=state,numerically_converged=check['passed'])
                check['truncation_status']=state
                probes.append(report)
            checks.append(check)
    out.mkdir(parents=True,exist_ok=True)
    book = _workbook()
    for name,data in [('contact_table',rows),('pressure_flow_table',flows),('shear_flow_table',shears),('viscoelastic_checks',checks)]:
        if data:
            _csv(out/(name+'.csv'),data)
            _sheet(book,name,list(data[0]),[list(r.values()) for r in data])
    if probes:
        columns=list(dict.fromkeys(k for r in probes for k in r))
        table=[{k:r.get(k) for k in columns} for r in probes]
        _csv(out/'truncation_checks.csv',table)
        _sheet(book,'truncation_checks',columns,[list(r.values()) for r in table])
    book.save(out/'viscoelastic_results.xlsx')
    book.close()
    for name,gap,density,cdf in pdfs:
        np.savetxt(out/name,np.column_stack([gap,density,cdf]),delimiter=',',
                   header='gap_m,continuous_density_per_m,continuous_cdf',comments='')
    status = 'passed' if all(c['passed'] for c in checks) else 'needs_attention'
    warnings=sum(c.get('closure_status')=='needs_attention' for c in checks)
    print(f'{task}: {len(rows)} cases, numerical checks {status}, PDF mean warnings {warnings}. Output {out}')
    truncation='not_checked'
    if probes:
        states={r['truncation_status'] for r in probes}
        truncation=('incomplete' if 'not_checked' in states else
                    'needs_attention' if 'needs_attention' in states else 'within_tolerance')
    missing=sum(c.get('mass_resolved') is False for c in checks)
    uncertain=sum(not c.get('connectivity_resolved',True) for c in checks)
    print(f'Truncation: {truncation}, unresolved PDF mass warnings: {missing}, uncertain connectivity: {uncertain}')
    summary = dict(uncertain_connectivity=uncertain,truncation_status=truncation,truncation_checks=probes,pdf_mass_warnings=missing,
                   closure_status=('not_checked' if not (export_pdf or flow) else
                   'needs_attention' if warnings else 'within_tolerance'),pdf_mean_warnings=warnings,numerical_status=status,checks=checks,workflow_status='complete',task=task,parameters_snapshot=parameters,
                   material=curve.diagnostics,area_model=opts.area_model,cases=rows,
                   scope='Fixed speed and temperature derivative checks. Isotropic steady local rigid roughness. Isotropic transport approximation. No macro coupling.')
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
