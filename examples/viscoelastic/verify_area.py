"""Independent checks for the three contact laws. Run from any directory."""
from pathlib import Path
import sys
import unittest
import numpy as np
from scipy.special import erf
from scipy.integrate import cumulative_trapezoid

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'src'))
from persson_contact.area import MODELS, area_slope, contact_fraction, gap_kernel
from persson_contact.core import PerssonModel, separation_kernel
from persson_contact.psd import read_psd
from persson_contact.viscoelastic_friction import PerssonViscoelasticFriction


class AreaTests(unittest.TestCase):
    psd = read_psd(ROOT/'examples/viscoelastic/roughness.dat')

    def test_self_consistency_against_picard(self):
        # Direct iteration in bare normalized variance G0, independent of log-z ODE.
        t = np.r_[0., np.geomspace(1e-6, 1e5, 80001)]
        for gamma in (.3, .42, .6):
            g = t.copy()
            for _ in range(60):
                a = np.r_[1., erf(.5/np.sqrt(g[1:]))]
                new = cumulative_trapezoid(gamma+(1-gamma)*a*a, t, initial=0.)
                if np.max(abs(new-g)/(1+t)) < 1e-12:
                    break
                g = new
            else:
                self.fail('Picard reference did not converge')
            np.testing.assert_allclose(contact_fraction(.5/np.sqrt(t[1:]), 'persson_2b', gamma),
                                       a[1:], rtol=2e-8, atol=1e-10)

    def test_limits_and_slopes(self):
        z = np.geomspace(.0001, 2., 80)
        for mode in MODELS:
            a, slope = area_slope(z, mode)
            np.testing.assert_array_equal(contact_fraction([0., np.inf], mode), [0., 1.])
            self.assertTrue(np.all(np.diff(a)>0))
            h = z*1e-5
            fd = (contact_fraction(z+h, mode)-contact_fraction(z-h, mode))/(2*h)
            np.testing.assert_allclose(fd, slope, rtol=1e-7)
        np.testing.assert_allclose(contact_fraction(z, 'persson_2b', 1.), erf(z))
        np.testing.assert_allclose(gap_kernel(z,'persson_2b',1.,.4), separation_kernel(z,.4), rtol=2e-7)
        with self.assertRaises(ValueError):
            contact_fraction(1., 'persson_2b', 0.)

    def test_kernel_tail_and_low_pressure(self):
        for mode in ('persson_2b','mueser'):
            z = np.array([1e-100,1e-50,1e-10,1.,5.,6.,8.,10.,11.,15.])
            u = gap_kernel(z,mode,.42,.4)
            self.assertTrue(np.all(u>0))
            self.assertTrue(np.all(np.diff(u)<0))
        np.testing.assert_allclose(gap_kernel(z,'persson_2b',1.,.4),
                                   separation_kernel(z,.4), rtol=2e-6)

    def test_inverse_energy_and_stiffness(self):
        for mode in MODELS:
            m = PerssonModel(self.psd, 4e6, .4, area_model=mode)
            for target in (.01, .42, .85):
                p = m.pressure_for_relative_contact_area(target)
                self.assertAlmostEqual(m.area(p),target,places=12)
                h = .0001*p
                du = (m.mean_gap(p+h)-m.mean_gap(p-h))/(2*h)
                e,k = m.energy_stiffness(p)
                de = (m.energy_stiffness(p+h)[0]-m.energy_stiffness(p-h)[0])/(2*h)
                self.assertGreater(e,0.)
                np.testing.assert_allclose([de,1/k], [-p*du,-du],rtol=3e-6)

    def test_pdf_mass_and_elastic_limit(self):
        class Elastic:
            nu = .5
            def storage_loss(self,w):
                return np.full_like(w,3e6),np.zeros_like(w)
        for mode in MODELS:
            ve = PerssonViscoelasticFriction(self.psd,Elastic(),area_model=mode)
            for method in ('conservative','fortran'):
                m = PerssonModel(self.psd,4e6,.4,n_q=64,pdf_scale_method=method,area_model=mode)
                p = m.pressure_for_relative_contact_area(.2)
                r = ve.evaluate(p,.01,1e5)
                self.assertAlmostEqual(r['relative_contact_area'],.2,places=10)
                self.assertEqual(r['mu_viscoelastic'],0.)
                self.assertAlmostEqual(r['mu_total'],.2e5/p)
                pdf = m.gap_distribution(p,np.geomspace(1e-11,1e-3,200))
                d = pdf.diagnostics
                self.assertTrue(np.all(pdf.continuous_density_per_m>=0))
                self.assertAlmostEqual(pdf.contact_fraction,.2)
                self.assertLess(abs(d.quadrature_mass_error),.015)
                self.assertAlmostEqual(d.resolved_continuous_mass+d.unresolved_continuous_mass,
                                       .8+d.quadrature_mass_error)

if __name__ == '__main__':
    unittest.main()
