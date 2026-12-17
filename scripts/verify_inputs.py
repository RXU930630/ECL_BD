"""Small regression checks for the public task selectors, units and spectra."""
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace
from copy import deepcopy
from tempfile import TemporaryDirectory
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT),str(ROOT/'src')]
import parameters
from persson_contact.tasks import prepare, velocities
from persson_contact.geometry import line_load
from persson_contact.psd import read_psd
from persson_contact.surface_law import SpeedLaw,settings


class Check(unittest.TestCase):
    def setUp(self):
        self.c = SimpleNamespace(**deepcopy({k:v for k,v in vars(parameters).items() if k.isupper()}))

    def test_common_area_choice(self):
        c = self.c
        for model in ('original','persson_2b','mueser'):
            c.NUMERICAL['options']['area_model'] = model
            for task in ('contact','flow_factors','macro_contact','leakage','friction','strength_fit'):
                p,_ = prepare(c,task,ROOT,'test')
                self.assertEqual(p['options']['area_model'], model)
                self.assertEqual(p['options']['gamma'], 1. if model=='original' else .4)
        c.MATERIAL['model']='viscoelastic'
        c.GEOMETRY['type']='flat'
        c.LUBRICATION['regime']='dry'
        c.ROUGHNESS['rough_surface']='lower'
        c.CONDITIONS['load_type']='pressure'
        for model in ('original','persson_2b','mueser'):
            c.NUMERICAL['options']['area_model']=model
            p,_=prepare(c,'friction',ROOT,'test')
            self.assertEqual(p['viscoelastic']['area_model'],model)
        c.NUMERICAL['options']['area_model']='typo'
        with self.assertRaises(ValueError):
            prepare(c,'friction',ROOT,'test')

    def test_grid(self):
        c = dict(velocity_model='logspace',logspace=dict(v_min_m_s=1e-8,v_max_m_s=1e2,number_of_points=201))
        np.testing.assert_allclose(np.diff(np.log10(velocities(c))),.05)
        for k,x in [('v_min_m_s',0),('v_min_m_s',100),('number_of_points',1),('number_of_points',2.5)]:
            with self.assertRaises(ValueError):
                velocities(dict(c,logspace=dict(c['logspace'],**{k:x})))

    def test_width(self):
        c = self.c
        c.GEOMETRY['cylinder_plane']['axial_length_m'] = .1
        c.CONDITIONS.update(line_load_n_m=310., normal_force_n=31.)
        for mode in ('line_load','normal_force'):
            c.CONDITIONS['load_type'] = mode
            p, flags = prepare(c,'friction',ROOT,'test')
            self.assertTrue(flags['run_mixed_friction'])
            self.assertAlmostEqual(line_load(p),310.)

    def test_reject_coupling(self):
        self.c.MATERIAL['model']='viscoelastic'
        with self.assertRaises(NotImplementedError):
            prepare(self.c,'friction',ROOT,'test')

    def test_cut(self):
        f = ROOT/'inputs/mixed_benchmark_psd.dat'
        s = read_psd(f,cutoff={'wavevector':1e6})
        self.assertAlmostEqual(read_psd(f,cutoff={'rms_slope':s.rms_slope}).q1,1e6,places=6)
        with self.assertRaises(ValueError):
            read_psd(f,cutoff={'wavevector':1e20})

    def test_laws(self):
        cfg=self.c.INTERFACE
        def law(name,bulk=None):
            cfg['model']=name
            spec=settings(cfg,20.,True)['model_parameters']['speed_law']
            return SpeedLaw(spec,ROOT,bulk)
        self.assertAlmostEqual(law('logarithmic').stress(.01),1.1e6)
        self.assertAlmostEqual(law('power_law').stress(.001),1e6)
        self.assertAlmostEqual(law('gaussian').stress(.005*10**(3.723/2)),4.5e6)
        cfg['temperature_shift']['model']='bulk'
        self.assertAlmostEqual(law('gaussian',10).stress(.0005),9e6)
        with TemporaryDirectory() as td:
            f=Path(td)/'tau.dat'
            f.write_text('-4 100\n-2 200\n')
            cfg['master_curve']['path']=str(f)
            self.assertAlmostEqual(law('master_curve',10).stress(1e-4),150)
            with self.assertRaises(ValueError):
                law('master_curve',10).stress(1.)

if __name__ == '__main__':
    unittest.main()
