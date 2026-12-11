"""Meaningful numerical/physical checks of the reduced spin model.

Run: python3 -m unittest discover -s tests -p test_spin_model.py -v
"""
import sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from scipy.integrate import solve_ivp
from spin_model import (SpinParameters,operators,generator,integrated_density,
                        integrated_yields,finite_time_trace,no_mixing_escape)


class SpinModelTests(unittest.TestCase):
    def test_projectors_and_initial_state(self):
        o=operators()
        np.testing.assert_allclose(o['Ps']@o['Ps'],o['Ps'],atol=1e-14)
        np.testing.assert_allclose(o['Ps']@o['Pt'],0,atol=1e-14)
        self.assertAlmostEqual(np.trace(o['rho0']).real,1)
        self.assertGreaterEqual(np.linalg.eigvalsh(o['rho0']).min(),-1e-14)

    def test_no_hyperfine_analytic_limit(self):
        p=SpinParameters(a1_mhz=0,a2_mhz=0,j_mhz=.9,d_mhz=.2,k_s_per_us=2,
                         k_t_per_us=.1,k_escape_per_us=.3)
        for b in [0,50,5000]:
            y=integrated_yields(p,b)
            self.assertAlmostEqual(y['yield_escape'],no_mixing_escape(p),places=11)
            self.assertAlmostEqual(y['yield_triplet'],0,places=11)

    def test_equal_reactivity_null_field_effect(self):
        p=SpinParameters(a1_mhz=1.3,a2_mhz=.7,j_mhz=.21,d_mhz=.1,
                         k_s_per_us=.4,k_t_per_us=.4,k_escape_per_us=.2)
        for b in [0,25,1000,30000]:
            y=integrated_yields(p,b)
            self.assertAlmostEqual(y['yield_escape'],1/3,places=9)

    def test_explicit_liouvillian_and_mass_balance(self):
        p=SpinParameters(j_mhz=.13,d_mhz=.08)
        r=integrated_density(p,50)
        np.testing.assert_allclose(r,integrated_density(p,50,method='liouvillian'),atol=2e-11)
        np.testing.assert_allclose(r,r.conj().T,atol=2e-11)
        self.assertGreater(np.linalg.eigvalsh(r).min(),-1e-11)
        for b in [0,50,30000]:
            y=integrated_yields(p,b)
            self.assertLess(abs(y['mass_balance_error']),1e-9)
            self.assertTrue(all(-1e-10<=y[k]<=1+1e-10 for k in ['yield_singlet','yield_triplet','yield_escape']))

    def test_independent_ode_integrated_flows(self):
        p=SpinParameters(a1_mhz=.6,a2_mhz=.35,j_mhz=.1,k_s_per_us=1.4,k_t_per_us=.4,k_escape_per_us=.8)
        a=generator(p,50);o=operators()
        def fun(t,v):
            rho=v[:256].reshape(16,16)
            drho=a@rho+rho@a.conj().T
            flow=[p.k_s_per_us*np.trace(o['Ps']@rho),p.k_t_per_us*np.trace(o['Pt']@rho),p.k_escape_per_us*np.trace(rho)]
            return np.r_[drho.ravel(),flow]
        sol=solve_ivp(fun,(0,30),np.r_[o['rho0'].ravel(),np.zeros(3)],method='DOP853',rtol=2e-10,atol=2e-12)
        self.assertTrue(sol.success)
        y=integrated_yields(p,50)
        np.testing.assert_allclose(sol.y[-3:,-1].real,[y['yield_singlet'],y['yield_triplet'],y['yield_escape']],atol=2e-9)

    def test_finite_trace_population_accounting_and_positivity(self):
        p=SpinParameters();rows=finite_time_trace(p,50,[0,.1,1,10,40])
        a=generator(p,50)
        from scipy.linalg import expm
        for row in rows:
            self.assertAlmostEqual(row['survival']+row['yield_singlet']+row['yield_triplet']+row['yield_escape'],1,places=10)
            u=expm(a*row['time_us']);rho=u@operators()['rho0']@u.conj().T
            self.assertGreaterEqual(np.linalg.eigvalsh(rho).min(),-1e-12)

    def test_common_rate_frequency_scaling_and_rotation(self):
        p=SpinParameters(d_mhz=.12)
        factor=3.7
        from dataclasses import asdict
        q=SpinParameters(**{k:v*factor for k,v in asdict(p).items()})
        y=integrated_yields(p,50);z=integrated_yields(q,50*factor)
        self.assertAlmostEqual(y['yield_escape'],z['yield_escape'],places=11)
        self.assertAlmostEqual(y['mean_survival_us']/factor,z['mean_survival_us'],places=11)
        # Rotate both the applied field and dipolar axis from z to x.
        yx=integrated_yields(p,[50,0,0],dipolar_axis=[1,0,0])
        self.assertAlmostEqual(y['yield_escape'],yx['yield_escape'],places=10)

    def test_reject_unstable_or_nonphysical_inputs(self):
        with self.assertRaises(ValueError):integrated_yields(SpinParameters(k_escape_per_us=-1),0)
        with self.assertRaises(ValueError):integrated_yields(SpinParameters(k_s_per_us=0,k_t_per_us=0,k_escape_per_us=0),0)

if __name__=='__main__':unittest.main()
