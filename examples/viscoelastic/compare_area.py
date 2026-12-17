"""Standalone elastic and isothermal area-law comparison, separate from run outputs."""
import argparse
from pathlib import Path
import tempfile
import numpy as np
from openpyxl import Workbook
from compare_good import ROOT, P, archive_inputs, MasterCurve
from persson_contact.area import MODELS
from persson_contact.core import PerssonModel
from persson_contact.psd import read_psd
from persson_contact.viscoelastic_friction import PerssonViscoelasticFriction


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--psd', type=Path, action='append', help='Repeat for more surfaces')
    parser.add_argument('--good', type=Path, help='Original Rubber Friction ZIP for GOOD road and DMA')
    parser.add_argument('--output', type=Path, default=Path('area_comparison.xlsx'))
    args = parser.parse_args()
    if args.output.exists():
        parser.error('Choose a new output file')
    book = Workbook()
    el = book.active
    el.title = 'Elastic'
    el.append(['surface','model','E_star_pa','rms_slope','p_normalized','pressure_pa',
               'relative_contact_area','energy_j_m2','mean_gap_m','stiffness_pa_m'])
    ve = book.create_sheet('Viscoelastic')
    ve.append(['surface','model','pressure_pa','speed_m_s','relative_contact_area','mu_viscoelastic'])
    info = book.create_sheet('Conditions')
    info.append(['surface','q0_m_inv','q1_m_inv','hrms_m','material'])
    info.append(['original: no corrections. 2B: diffusion 0.42. 2B and Mueser: energy 0.4, loss 0.5.'])
    info.append(['Elastic and viscoelastic use different materials. All cases are numerical comparisons.'])
    with tempfile.TemporaryDirectory() as d:
        surfaces = [(p.name, read_psd(p)) for p in (args.psd or [ROOT/'inputs/mixed_benchmark_psd.dat'])]
        folder = Path(d)
        material = ROOT/'inputs/materials/DemoSLS'
        curve = MasterCurve(material/'master_curve.dat',.5,reference_temperature_c=20.,
                            temperature_c=20.,frequency_policy='constant_endpoint')
        description = 'DemoSLS, 20 C, nu=0.5, constant endpoints'
        if args.good:
            _,road = archive_inputs(args.good,folder)
            surfaces.append(('GOOD',road))
            curve = MasterCurve(folder/'E',.5,reference_temperature_c=19.9394,temperature_c=20.,
                                shift_factors_file=folder/'shift',frequency_policy='constant_endpoint')
            description = 'GOOD, 20 C, nu=0.5, constant endpoints'
        for name,psd in surfaces:
            info.append([name,psd.q0,psd.q1,psd.hrms,description])
            for mode in MODELS:
                model = PerssonModel(psd,4e6,.4,n_q=512,area_model=mode)
                for x in [.01,.03,.1,.2,.3,.5,1.]:
                    p = x*4e6*psd.rms_slope
                    u,k = model.energy_stiffness(p)
                    el.append([name,mode,4e6,psd.rms_slope,x,p,model.area(p),u,model.mean_gap(p),k])
                dry = PerssonViscoelasticFriction(psd,curve,area_model=mode)
                for speed in np.geomspace(1e-6,1.,13):
                    result = dry.evaluate(P,speed)
                    ve.append([name,mode,P,speed,result['relative_contact_area'],result['mu_viscoelastic']])
    args.output.parent.mkdir(exist_ok=True,parents=True)
    book.save(args.output)
    print(args.output)

if __name__ == '__main__':
    main()
