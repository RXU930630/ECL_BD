"""Small analytic checks. No experimental inputs or previous run required."""
from pathlib import Path
import sys
import unittest
from types import SimpleNamespace
import numpy as np
sys.path.insert(0,str(Path(__file__).parent))
from check import components, cutoff_tables, compare_limits


class Tests(unittest.TestCase):
    def test_components(self):
        h=np.array([1.,2.,4.])
        theta=np.array([1.,.5,0.])
        f=np.array([.5,1.2,2.])
        fs=np.array([.1,.2,.3])
        dx=np.array([1.,1.,2.])
        for speed in (-2.,2.):
            r=components(h,theta,f,fs,dx,3.,speed,6.)
            self.assertAlmostEqual(r['mu_smooth'],1.25)
            self.assertAlmostEqual(r['mu_phi_f_increment'],-.45)
            self.assertAlmostEqual(r['mu_phi_fs'],.15)
            self.assertAlmostEqual(sum(r.values()),.95)

    def test_cutoff_blend(self):
        m=SimpleNamespace(psd=SimpleNamespace(hrms=1e-9),
            _conservative_pdf_scales=lambda p:(np.array([1e-9,3e-9]),np.array([.25,.5])))
        rows=[dict(contact_pressure_pa=1,mean_gap_m=h,large_gap_blend_weight=b)
              for h,b in [(1e-9,0.),(4e-9,1.)]]
        table=cutoff_tables(m,rows,[1.,2.,5.])
        self.assertAlmostEqual(table[1.](1e-9),.25+.5/3)
        self.assertAlmostEqual(table[2.](1e-9),.5/3)
        self.assertAlmostEqual(table[5.](1e-9),0.)
        for f in table.values():
            self.assertAlmostEqual(f(4e-9),1.0625)

    def test_pairing(self):
        ref=dict(area_max=.999,load_n_m=10.,direction='ascending',speed_m_s=.001,
                 shear_cutoff_nm=1.,fluid_load_fraction=.4,min_gap_m=1e-6,
                 area_per_width_m=1e-5,mu_solid=.02,mu_pressure=.003,
                 mu_sliding=.1,mu_fluid=.103,mu_total=.123)
        probe=dict(ref,area_max=.99999,fluid_load_fraction=.35)
        result=list(compare_limits([probe,dict(probe,direction='descending'),ref]))
        self.assertEqual(len(result),1)
        self.assertAlmostEqual(result[0]['delta_fluid_load_fraction'],-.05)


if __name__=='__main__':
    unittest.main()
