"""Independent, steady mixed sweeps. Use project parameters.py for the physics."""
import argparse
import csv
from pathlib import Path
import sys
from copy import deepcopy

import numpy as np
from scipy.interpolate import PchipInterpolator

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT/'src')]
from persson_contact.experiment_excel import _workbook, _sheet
from persson_contact.fluid_friction import shear_friction_factors
from persson_contact.mixed_output import _run_mixed_project, prepare_mixed, make_contact_database
from persson_contact.mixed_checks import compare_cases, check_settings
from persson_contact.macro_output import _csv
from persson_contact.tasks import prepare
from persson_contact.contact_configuration import resolve_configuration


def components(h,theta,f,fs,dx,eta,speed,load):
    """Fixed film and saturation. Return signed increments of resisting mu."""
    weight=dx*eta*abs(speed)*theta/(h*load)
    return dict(mu_smooth=float(weight.sum()),mu_phi_f_increment=float(weight@(f-1)),
                mu_phi_fs=float(weight@fs))


def cutoff_tables(model,rows,cutoffs):
    """Rebuild only phi_f, using exactly the mixed transport blending rule."""
    nodes=np.array([float(r['mean_gap_m']) for r in rows])
    values={nm:[] for nm in cutoffs}
    for r,h in zip(rows,nodes):
        p=float(r['contact_pressure_pa'])
        u,w,*_=model._conservative_pdf_scales(p)
        blend=float(r['large_gap_blend_weight'])
        for nm in cutoffs:
            keep=u>=nm*1e-9
            val=h*np.sum(w[keep]/u[keep])
            values[nm].append((1-blend)*val+blend*(1+(model.psd.hrms/h)**2))
    return {nm:PchipInterpolator(nodes,vals,extrapolate=False) for nm,vals in values.items()}


def profiles(folder,summary,model,curves,base):
    load=summary['target_line_load_n_m']
    params=summary['parameters_snapshot']
    eta=prepare_mixed(params,base)[8].viscosity_pa_s
    hc=summary['transport']['percolation_mean_gap_m']
    rms=model.psd.hrms
    base_nm=summary['transport']['minimum_shear_gap_m']*1e9
    edge_tol=params['macro_contact']['solver']['edge_pressure_ratio_tolerance']
    check_edge=summary['far_field_edge_pressure_check_applied']
    for case in summary['cases']:
        v=case['lower_wall_velocity_m_s']
        profile=np.genfromtxt(folder/case['profile_file'],names=True,delimiter=',')
        h,theta=profile['mean_gap_m'],profile['liquid_saturation']
        dx=profile['cell_right_m']-profile['cell_left_m']
        mu_p=case['lower_resisting_fluid_pressure_coefficient']
        ref=case['lower_resisting_fluid_sliding_coefficient']
        for nm,curve in curves.items():
            f=curve(h)
            large=h>curve.x[-1]
            f[large]=1+(rms/h[large])**2
            fs=shear_friction_factors(h,f/h,rms,hc).phi_fs
            parts=components(h,theta,f,fs,dx,eta,v,load)
            sliding=sum(parts.values())
            if np.isclose(nm,base_nm,rtol=1e-13,atol=0):
                np.testing.assert_allclose(f,profile['phi_f'],atol=1e-10,rtol=1e-10)
                np.testing.assert_allclose(sliding,ref,rtol=1e-10,atol=1e-13)
            yield dict(speed_m_s=v,shear_cutoff_nm=nm,**parts,mu_sliding=sliding,
                       mu_pressure=mu_p,mu_fluid=sliding+mu_p,
                       mu_solid=case['lower_resisting_solid_coefficient'],
                       mu_total=sliding+mu_p+case['lower_resisting_solid_coefficient'],
                       mu_smooth_full_wet=float((dx*eta*abs(v)/(h*load)).sum()),
                       fluid_load_fraction=case['fluid_load_fraction'],
                       area_per_width_m=case['real_contact_area_per_width_m'],
                       min_gap_m=case['minimum_mean_gap_m'],edge_ratio=case['edge_pressure_ratio'],
                       edge_ok=(case['edge_pressure_ratio']<=edge_tol if check_edge else None))


def local_rows(model,rows):
    for r in rows:
        p=float(r['contact_pressure_pa'])
        u,w,*_=model._conservative_pdf_scales(p)
        gap=model.mean_gap(p)
        far=u>40*max(model.psd.hrms,gap)
        yield dict(pressure_pa=p,relative_area=model.area(p),gap_m=gap,
                   phi_p_used=float(r['pressure_flow_factor']),phi_s=float(r['shear_flow_factor']),
                   K_used_m3=float(r['geometric_conductivity_m3']),
                   K_pdf_lower_m3=float(r['raw_pdf_geometric_conductivity_m3']),
                   K_pdf_upper_m3=float(r['raw_pdf_upper_geometric_conductivity_m3']),
                   unresolved_mass=float(r['raw_pdf_unrepresented_probability']),
                   max_u1_m=float(u.max()) if len(u) else None,
                   large_center_mass=float(w[far].sum()),
                   large_center_volume_over_gap=float(w[far]@u[far]/gap),
                   retained_volume_over_gap=float(w@u/gap))


def compare_folders(up,down,settings):
    a,b=up[1]['cases'],down[1]['cases']
    load=up[1]['target_line_load_n_m']
    checks=compare_cases(a,b,settings,load)
    for ca,cb in zip(a,b,strict=True):
        va=ca['lower_wall_velocity_m_s']
        assert va==cb['lower_wall_velocity_m_s']
        pair=[np.genfromtxt(d/c['profile_file'],delimiter=',',names=True)
              for d,c in ((up[0],ca),(down[0],cb))]
        np.testing.assert_array_equal(pair[0]['x_m'],pair[1]['x_m'])
        row=dict(speed_m_s=va,within_tolerance=all(r['within_tolerance'] for r in checks
                                                  if r['lower_wall_velocity_m_s']==va))
        for key in ('fluid_load_fraction','minimum_mean_gap_m','real_contact_area_per_width_m',
                    'lower_resisting_fluid_coefficient','lower_resisting_friction_coefficient'):
            row[key+'_abs_diff']=abs(ca[key]-cb[key])
        for key in ('contact_pressure_pa','fluid_pressure_pa'):
            x,y=[z[key] for z in pair]
            diff=float(np.max(abs(x-y)))
            scale=float(max(np.max(abs(x)),np.max(abs(y))))
            row[key+'_max_diff']=diff
            row[key+'_scaled_diff']=diff/scale if scale else 0.
            row['within_tolerance'] &= diff<=1e-6+settings['relative_tolerance']*scale
        yield row


def compare_limits(film):
    """Match load, direction, shear cutoff and speed with the unmodified 0.999 case."""
    def key(r):
        return r['load_n_m'],r['direction'],r['shear_cutoff_nm'],r['speed_m_s']
    ref={key(r):r for r in film if r['area_max']==.999}
    for r in film:
        if r['area_max']==.999 or key(r) not in ref:
            continue
        a=ref[key(r)]
        result={k:r[k] for k in ('area_max','load_n_m','direction','speed_m_s','shear_cutoff_nm')}
        for field in ('fluid_load_fraction','min_gap_m','area_per_width_m','mu_solid',
                      'mu_pressure','mu_sliding','mu_fluid','mu_total'):
            result['delta_'+field]=r[field]-a[field]
        yield result


def report(output,base,runs,failures):
    """runs contains (folder, summary) pairs from the same material and speed grid."""
    film,local,directions,peaks=[],[],[],[]
    loaded={}
    pairs={}
    for folder,s in runs:
        p=s['parameters_snapshot']
        limit=p['options']['pdf_max_relative_contact_area']
        load=s['target_line_load_n_m']
        direction=s['velocity_sweep']['selected']
        info=dict(area_max=limit,load_n_m=load,direction=direction)
        if p['options']['pdf_scale_method']!='conservative':
            raise ValueError('Require conservative PDF scales')
        if limit not in loaded:
            _,_,_,_,_,_,_,_,_,macro,solver,hertz,elastic,_,opts,_=prepare_mixed(p,base)
            model,_,digest=make_contact_database(p,base,macro,solver,hertz,elastic,opts)
            if digest!=s['psd_sha256']:
                raise ValueError('PSD changed since the forward run')
            with (folder/'mixed_transport_table.csv').open(encoding='utf-8-sig') as f:
                rows=list(csv.DictReader(f))
            cutoffs=sorted({.5,1.,2.,5.,s['transport']['minimum_shear_gap_m']*1e9})
            if min(cutoffs)*1e-9<model.pdf_min_u1_m:
                raise ValueError('Numerical gap cutoff above sensitivity range')
            loaded[limit]=(model,cutoff_tables(model,rows,cutoffs))
            local.extend(dict(area_max=limit,**r) for r in local_rows(model,rows))
        model,curves=loaded[limit]
        data=list(profiles(folder,s,model,curves,base))
        film.extend(dict(**info,**r) for r in data)
        for nm in curves:
            group=[r for r in data if r['shear_cutoff_nm']==nm]
            peak=max(group,key=lambda r:r['mu_sliding'])
            peaks.append(dict(**info,**peak,interior=peak not in (group[0],group[-1])))
        pairs.setdefault((limit,load),{})[direction]=(folder,s)
    for (limit,load),pair in pairs.items():
        if len(pair)==2:
            settings=check_settings(pair['ascending'][1]['parameters_snapshot']['mixed_friction'].get('numerical_checks',{}))
            directions.extend(dict(area_max=limit,load_n_m=load,**r)
                              for r in compare_folders(pair['ascending'],pair['descending'],settings))
    book=_workbook()
    for name,data in [('shear_peaks',peaks),('mixed_sensitivity',film),('directions',directions),
                      ('cutoff_deltas',list(compare_limits(film))),('transport',local),('failed_runs',failures)]:
        if data:
            _sheet(book,name,list(data[0]),[list(r.values()) for r in data])
            for row in book[name]:
                for cell in row:
                    if cell.data_type=='f':cell.data_type='s'
            _csv(output/(name+'.csv'),data)
    book.save(output/'mixed_sensitivity.xlsx')
    book.close()


def run(output):
    import parameters
    template,_=prepare(parameters,'friction',ROOT,str(output))
    template=resolve_configuration(template)
    macro=template.get('macro_contact',{})
    mixed=template.get('mixed_friction',{})
    if ('line_load_n_m' not in macro or 'lower_wall_velocities_m_s' not in mixed
            or template['material']['model']!='elastic'):
        raise ValueError('Select elastic, mixed, cylinder and line_load in parameters.py')
    velocities=mixed['lower_wall_velocities_m_s']
    if min(velocities)<=0 or len(set(velocities))!=len(velocities):
        raise ValueError('Use distinct positive velocities')
    loads=np.atleast_1d(macro['line_load_n_m']).tolist()
    if len(set(loads))!=len(loads):
        raise ValueError('Use distinct line loads')
    output.mkdir(parents=True,exist_ok=False)
    runs,failures=[],[]
    for digits in (3,4,5,6):
        cache={}
        for i,load in enumerate(loads):
            for mode in ('ascending','descending'):
                folder=output/f'cutoff_{digits}'/f'load_{i:03d}'/mode
                p=deepcopy(template)
                p['output_directory']=str(folder)
                p['macro_contact']['line_load_n_m']=load
                p['mixed_friction']['velocity_sweep']=mode
                p['mixed_friction'].setdefault('numerical_checks',{})['enabled']=False
                p['options']['pdf_max_relative_contact_area']=1-10**(-digits)
                try:
                    result=_run_mixed_project(p,base_directory=ROOT,save_plots=False,
                                              _cache=cache,_defer_edge=True)
                except (ValueError,ArithmeticError) as exc:
                    failures.append(dict(area_max=p['options']['pdf_max_relative_contact_area'],
                                         load_n_m=load,direction=mode,error=str(exc)))
                    print('Failed:',folder,exc,flush=True)
                    continue
                runs.append((folder,result))
    report(output,ROOT,runs,failures)
    print('Sensitivity results:',output/'mixed_sensitivity.xlsx')
    print('Check directions and edge_ok. No automatic mesh or domain refinement in this study.')
    if failures:
        raise SystemExit('Partial results only. See failed_runs.csv.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,default=ROOT/'results'/'sensitivity')
    run(parser.parse_args().output.resolve())
