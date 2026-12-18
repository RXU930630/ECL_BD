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

    def test_cutoff_inside_cell(self):
        from persson_contact.viscoelastic_tables import _inverse_moment
        # Exact linear gap from 1 to 5 across unit area, unequal cells.
        u=np.array([1.5,3.5])
        w=np.array([.25,.75])
        for cutoff in (0.,1.,1.25,2.,3.,5.,6.):
            inv,excluded=_inverse_moment(u,w,cutoff)
            self.assertAlmostEqual(inv,np.log(5/np.clip(cutoff,1,5))/4)
            self.assertAlmostEqual(excluded,np.clip((cutoff-1)/4,0,1))
        self.assertEqual(_inverse_moment(np.ones(3),np.ones(3),1.),(3.,0.))
        self.assertEqual(_inverse_moment(np.array([]),np.array([]),1.),(0.,0.))

    def test_area_volume(self):
        for mode in MODELS:
            m=SlidingContact(self.psd,SLS(),.001,self.opts(mode))
            p=3000.
            u,w,_,high,low,small=m._conservative_pdf_scales(p)
            self.assertTrue(len(u)>0 and np.all(u>0))
            self.assertAlmostEqual(float(w.sum()+m.area(p)+high+low+small),1.)
            np.testing.assert_allclose(w@u,m.volume_audit['resolved_volume_m'],rtol=1e-12)
            self.assertLessEqual(m.volume_audit['negative_scale_mass'],small+1e-14)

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

    def test_energy_feedback(self):
        from persson_contact.viscoelastic_tables import _energy_check
        from dataclasses import replace
        for g in (.42, .73, 1.):
            m=SlidingContact(self.psd,SLS(),.01,replace(self.opts('persson_2b'),diffusion_gamma=g))
            for a in (.05,.42,.8):
                p=m.pressure_for_relative_contact_area(a)
                self.assertLess(max(_energy_check(m,p,m.energy_stiffness(p)[1]).values()),1e-5)

    def test_zero_classification(self):
        from persson_contact.viscoelastic_tables import _transport_bounds
        r=SimpleNamespace(upper_bound_unbounded=False,pressure_flow_factor=0.,upper_pressure_flow_factor=0.)
        self.assertEqual(_transport_bounds(r),'blocked')
        r.upper_pressure_flow_factor=1e-30
        self.assertEqual(_transport_bounds(r),'unresolved_zero')
        r.upper_bound_unbounded=True
        self.assertEqual(_transport_bounds(r),'unbounded')

    def test_cutoff_settings(self):
        from persson_contact.viscoelastic_tables import _tight_options
        original=self.opts('persson_2b')
        probe=_tight_options(original)
        self.assertEqual(original.pdf_max_relative_contact_area,.999)
        self.assertAlmostEqual(probe.pdf_max_relative_contact_area,.9999)
        self.assertAlmostEqual(probe.pdf_min_relative_contact_area,1e-5)
        self.assertEqual(probe.pdf_min_u1_m,1e-13)
        self.assertEqual(probe.pdf_afact,original.pdf_afact)
        self.assertEqual(probe.pdf_log_step,original.pdf_log_step)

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
                self.assertEqual(len(r['truncation_checks']),9)
                self.assertTrue((path/'truncation_checks.csv').exists())
                for t in r['truncation_checks']:
                    self.assertNotIn('error',t)
                    self.assertEqual('pressure_status' in t,task=='flow_factors')
                    self.assertEqual('shear_status' in t,task=='flow_factors')
                    if task=='flow_factors':
                        self.assertEqual(t['shear_flow_factor_change'],0.)
                self.assertTrue(any(c['pdf_passed'] and not c['mass_resolved'] for c in r['checks']))
                for c in r['checks']:
                    self.assertTrue(c['energy_passed'])
                    self.assertEqual(c['pdf_passed'],c['cdf_converged'] and c['pdf_mass_balance_error']<=1e-10)
                    self.assertEqual(c['scale_scheme'],'area_volume')
                    self.assertLess(c['pdf_mass_balance_error'],1e-12)
                    self.assertAlmostEqual(c['scale_and_cutoff_bias_m']+c['broadening_bias_m'],c['pdf_total_bias_m'],delta=1e-18)
                    self.assertGreaterEqual(c['broadening_bias_m'],-1e-18)
                    if task=='flow_factors':
                        self.assertIn('conductivity_error',c)
                        self.assertIn('phi_fs_error',c)
                        self.assertIn('double_cutoff_sensitivity',c)
                self.assertEqual(r['numerical_status']=='passed',all(c['passed'] for c in r['checks']))
                self.assertTrue((path/'gap_pdf_000.csv').exists())
                book = load_workbook(path/'viscoelastic_results.xlsx',read_only=True)
                self.assertEqual(book['truncation_checks'].max_row,10)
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
