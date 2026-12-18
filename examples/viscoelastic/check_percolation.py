"""Reproduce the 12F local sensitivity benchmark on synthetic inputs only."""
from pathlib import Path
import sys
import tempfile
import csv
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT),str(ROOT/'src')]
from persson_contact.config import Options
from persson_contact.viscoelastic_tables import SlidingContact,run_tables
from persson_contact.viscoelastic_material import MasterCurve
from persson_contact.psd import read_psd


def benchmark():
    directory=Path(__file__).resolve().parent
    psd=read_psd(directory/'roughness.dat')
    curve=MasterCurve(directory/'master_curve.dat',.5,reference_temperature_c=20.,temperature_c=20.,
                      frequency_policy='error')
    settings=dict(gamma=.4,n_q=256,pdf_afact=1.,area_model='persson_2b',diffusion_gamma=.42,
                  pdf_log_step=.05,pdf_scale_method='conservative',n_gap=600)
    opts=Options(**settings)
    data=[]
    for speed in (1e-5,1e-3,.1):
        m=SlidingContact(psd,curve,speed,opts)
        areas=(.2,.35,.4,.415,.419,.42,.421,.45)
        pressures=[m.pressure_for_relative_contact_area(a) for a in areas]
        raw=dict(table_task='flow_factors',temperature_c=20.,speeds_m_s=[speed],pressures_pa=pressures,
                 area_model=opts.area_model,diffusion_gamma=opts.diffusion_gamma,
                 relative_tolerance=.002,q_intervals=512,angular_points=64)
        params=dict(options=settings,viscoelastic=raw,shear_flow={},pressure_flow={},
                    interface=dict(viscosity_pa_s=1.),fluid_friction=dict(minimum_shear_gap_m=1e-9))
        with tempfile.TemporaryDirectory() as d:
            result=run_tables(params,psd,curve,Path(d),False,False)
            for a,r,c in zip(areas,result['truncation_checks'],result['checks']):
                if abs(a-r['relative_contact_area'])>1e-7:
                    raise ValueError('Area inversion failed')
                data.append(dict(target_area=a,**r,closure_status=c['closure_status'],
                                 mass_resolved=c['mass_resolved']))
    return data


def isolate():
    """Vary each cutoff separately at fixed pressure, temperature and speed."""
    from dataclasses import replace
    from persson_contact.flow import pressure_flow,FlowOptions
    from persson_contact.interface import NewtonianNoSlip
    from persson_contact.viscoelastic_tables import _tight_options
    directory=Path(__file__).resolve().parent
    psd=read_psd(directory/'roughness.dat')
    curve=MasterCurve(directory/'master_curve.dat',.5,reference_temperature_c=20.,temperature_c=20.)
    speed=.001
    opts=Options(.4,256,1.,area_model='persson_2b',pdf_log_step=.05,pdf_scale_method='conservative')
    base=SlidingContact(psd,curve,speed,opts)
    rows=[]
    for a in (.35,.4):
        p=base.pressure_for_relative_contact_area(a)
        for step in (.025,.0125,.00625):
            ref=replace(opts,pdf_log_step=step,n_q=512)
            variants={'base':ref,'max_area':replace(ref,pdf_max_relative_contact_area=.9999),
                      'min_area':replace(ref,pdf_min_relative_contact_area=1e-5),
                      'min_gap':replace(ref,pdf_min_u1_m=1e-13),'all':_tight_options(ref)}
            if step==.0125:
                for n in (5,6,7):
                    variants[f'max_area_{n}']=replace(ref,pdf_max_relative_contact_area=1-10**(-n))
            for label,o in variants.items():
                m=SlidingContact(psd,curve,speed,o,1024,128)
                f=pressure_flow(m,p,NewtonianNoSlip(1.),FlowOptions(quadrature_relative_tolerance=.0002))
                rows.append(dict(target_area=a,speed_m_s=speed,variant=label,step=step,
                                 max_area=o.pdf_max_relative_contact_area,min_area=o.pdf_min_relative_contact_area,
                                 min_u1_m=o.pdf_min_u1_m,**f.as_dict()))
    return rows


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--isolate',action='store_true')
    parser.add_argument('output',nargs='?')
    args=parser.parse_args()
    output=args.output or ('cutoff_isolation.csv' if args.isolate else 'percolation_checks.csv')
    if Path(output).exists():
        parser.error('Output already exists')
    rows=isolate() if args.isolate else benchmark()
    with open(output,'x',newline='',encoding='utf-8-sig') as f:
        writer=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in rows for k in r)))
        writer.writeheader()
        writer.writerows(rows)
