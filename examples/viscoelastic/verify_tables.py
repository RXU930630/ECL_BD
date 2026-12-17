"""Step 2 verification using only synthetic inputs."""
from pathlib import Path
import sys
import unittest
import tempfile
from types import SimpleNamespace
from copy import deepcopy

import numpy as np
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT),str(ROOT/'src')]
import parameters
from persson_contact.tasks import prepare
from persson_contact.workflow import run_project
from persson_contact.viscoelastic_tables import SlidingContact
from persson_contact.viscoelastic_friction import PerssonViscoelasticFriction
from persson_contact.config import Options
from persson_contact.core import PerssonModel
from persson_contact.psd import read_psd
from persson_contact.area import MODELS


class Constant:
    nu = .5
    def __init__(self,loss=0.):
        self.loss = loss

    def storage_loss(self,w):
        return np.full_like(w,3e6),np.full_like(w,self.loss)


class SLS:
    nu = .5
    def storage_loss(self,w):
        x = w*.01
        return 1e6+9e6*x*x/(1+x*x),9e6*x/(1+x*x)


class Tables(unittest.TestCase):
    psd = read_psd(ROOT/'examples/viscoelastic/roughness.dat')

    def opts(self,mode):
        return Options(.4,128,1.,area_model=mode,pdf_log_step=.1,pdf_scale_method='conservative')

    def test_lossless(self):
        for mode in MODELS:
            a = PerssonModel(self.psd,4e6,.4,n_q=128,area_model=mode,
                             pdf_log_step=.1,pdf_scale_method='conservative')
            b = SlidingContact(self.psd,Constant(),.1,self.opts(mode))
            p = 3000.
            for f in ('area','mean_gap','energy_stiffness'):
                np.testing.assert_allclose(getattr(a,f)(p),getattr(b,f)(p),rtol=1e-8)
            grid = np.geomspace(1e-10,1e-4,100)
            np.testing.assert_allclose(a.gap_distribution(p,grid).continuous_cdf,
                                       b.gap_distribution(p,grid).continuous_cdf,atol=1e-8)

    def test_storage_vs_absolute(self):
        # Constant complex modulus gives area of the magnitude-matched elastic
        # solid but energy and gap scaled by storage / magnitude = 0.6.
        a = SlidingContact(self.psd,Constant(4e6),.001,self.opts('persson_2b'))
        b = PerssonModel(self.psd,5e6/.75,.4,n_q=128,area_model='persson_2b')
        p = 5000.
        np.testing.assert_allclose([a.area(p),a.mean_gap(p),*a.energy_stiffness(p)],
            [b.area(p),.6*b.mean_gap(p),.6*b.energy_stiffness(p)[0],b.energy_stiffness(p)[1]/.6],rtol=1e-8)

    def test_dispersion(self):
        dry = PerssonViscoelasticFriction(self.psd,SLS(),q_intervals=2048)
        areas = []
        for v in (1e-6,.001,.1):
            m = SlidingContact(self.psd,SLS(),v,self.opts('persson_2b'))
            p,h = 3000.,.3
            areas.append(m.area(p))
            np.testing.assert_allclose(m.area(p),dry.evaluate(p,v)['relative_contact_area'],rtol=1e-4)
            np.testing.assert_allclose((m.mean_gap(p-h)-m.mean_gap(p+h))/(2*h),
                                       1/m.energy_stiffness(p)[1],rtol=1e-5)
        self.assertTrue(np.all(np.diff(areas)<0))

    def test_low_load_transport_refinement(self):
        from dataclasses import replace
        from persson_contact.flow import pressure_flow
        from persson_contact.interface import NewtonianNoSlip
        values = []
        for step in (.1,.05):
            opts = replace(self.opts('persson_2b'),pdf_log_step=step)
            m = SlidingContact(self.psd,SLS(),.1,opts)
            values.append(pressure_flow(m,1000.,NewtonianNoSlip(.1)).pressure_flow_factor)
        self.assertGreater(values[0],0.)
        np.testing.assert_allclose(*values,rtol=.01)

    def test_public_tasks(self):
        cfg = SimpleNamespace(**deepcopy({k:v for k,v in vars(parameters).items() if k.isupper()}))
        cfg.MATERIAL['model']='viscoelastic'
        cfg.ROUGHNESS['rough_surface']='lower'
        cfg.GEOMETRY['type']='flat'
        cfg.LUBRICATION['regime']='dry'
        cfg.CONDITIONS.update(load_type='pressure',pressure_pa=[1000.,5000.,10000.],
                              velocity_list_m_s=[1e-5,1e-3,.1])
        with tempfile.TemporaryDirectory() as d:
            for task in ('contact','flow_factors'):
                path = Path(d)/task
                p,f = prepare(cfg,task,ROOT,str(path))
                r = run_project(p,base_directory=ROOT,save_plots=False,**f)
                self.assertEqual(len(r['cases']),9)
                self.assertTrue((path/'gap_pdf_000.csv').exists())
                book = load_workbook(path/'viscoelastic_results.xlsx',read_only=True)
                if task=='flow_factors':
                    for table in ('pressure_flow_table','shear_flow_table'):
                        self.assertEqual(book[table].max_row,10)
                book.close()
            cfg.ROUGHNESS['rough_surface']='upper'
            p,f=prepare(cfg,'contact',ROOT,d+'/invalid')
            with self.assertRaises(NotImplementedError):
                run_project(p,base_directory=ROOT,**f)

if __name__=='__main__':
    unittest.main()
