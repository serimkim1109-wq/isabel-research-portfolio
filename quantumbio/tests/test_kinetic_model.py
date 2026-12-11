"""Physics/model checks for the reduced synthetic kinetics experiments."""
from pathlib import Path
import sys

import numpy as np
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from kinetic_model import (
    ChainRates, GateRates, chain_combinations, chain_generator,
    chain_mean_survival_time, chain_product_curve, chain_trajectory, chain_yield,
    equal_product_curve_family, gate_average_error, gate_fast_yield,
    gate_generator, gate_initial, gate_required_q, gate_trajectory, gate_yield,
    local_identifiability, ode_trajectory,
)


def test_chain_probability_and_independent_solutions():
    k = ChainRates(2., 1., 1., 3.)
    t = np.r_[0., np.geomspace(1e-4, 15, 100)]
    exact = chain_trajectory(k, t)
    numerical = ode_trajectory(chain_generator(k), np.array([1.,0.,0.,0.]), t)
    assert np.max(np.abs(exact-numerical)) < 2e-9
    assert np.max(np.abs(exact.sum(axis=1)-1)) < 1e-12
    assert exact.min() > -1e-13
    assert np.max(np.abs(exact[:,2]-chain_product_curve(k,t))) < 1e-12
    assert np.isclose(exact[-1,2], chain_yield(k), atol=1e-12, rtol=0)


def test_uniform_scaling_preserves_yield_rescales_time():
    k = ChainRates(2.,1.,1.,3.)
    t = np.geomspace(1e-4, 5, 31)
    for scale in [1e-10,.01,.3,17.,100.]:
        assert np.isclose(chain_yield(k.scaled(scale)),chain_yield(k))
        assert np.isclose(chain_mean_survival_time(k.scaled(scale))*scale,
                          chain_mean_survival_time(k))
        assert np.max(np.abs(chain_trajectory(k.scaled(scale),t/scale)
                             -chain_trajectory(k,t))) < 2e-12
        assert np.max(np.abs(chain_product_curve(k.scaled(scale),t/scale)
                             -chain_product_curve(k,t))) < 2e-12


def test_equal_product_curves_do_not_identify_all_four_rates():
    first, second = equal_product_curve_family(1.5), equal_product_curve_family(2.8)
    t = np.geomspace(1e-4, 5, 101)
    p1, p2 = chain_product_curve(first,t), chain_product_curve(second,t)
    assert np.max(np.abs(p1-p2)) < 2e-14
    s1 = chain_trajectory(first,t)[:,:2].sum(axis=1)
    s2 = chain_trajectory(second,t)[:,:2].sum(axis=1)
    assert np.max(np.abs(s1-s2)) > .06
    assert not np.isclose(chain_mean_survival_time(first),chain_mean_survival_time(second))


def test_product_curve_repeated_decay_root():
    k = ChainRates(1.,0.,1.,2.)
    t = np.linspace(0,10,51)
    assert np.max(np.abs(chain_product_curve(k,t)-chain_trajectory(k,t)[:,2])) < 1e-12


def test_gate_general_initial_population():
    for initial in [0.,.2,.5,1.]:
        k=GateRates(.5,3.,10.,1.,initial)
        t=np.r_[0.,np.geomspace(1e-4,30,91)]
        exact=gate_trajectory(k,t)
        numerical=ode_trajectory(gate_generator(k),gate_initial(k),t)
        assert np.max(np.abs(exact-numerical)) < 2e-9
        assert np.max(np.abs(exact.sum(axis=1)-1)) < 2e-12
        assert np.isclose(exact[-1,2],gate_yield(k),atol=1e-11,rtol=0)


def test_gate_limits_and_thresholds():
    frozen=GateRates(.5,0.,10.,1.)
    assert np.isclose(gate_yield(frozen),5/11)
    assert np.isclose(gate_fast_yield(frozen),5/6)
    assert np.isclose(gate_yield(GateRates(.5,1e10,10.,1.)),5/6,atol=1e-9,rtol=0)
    bound=gate_required_q(.5,10.,1.)
    assert np.isclose(bound["q_for_relative"],47/3)
    assert np.isclose(bound["q_for_absolute"],1217/18)
    for f in [.01,.1,.5,.9]:
        for p in [.01,1.,10.,100.]:
            threshold=gate_required_q(f,p,1.)["q_for_both"]
            err=gate_average_error(GateRates(f,threshold,p,1.))
            assert err["absolute_error"] <= .01+1e-12
            assert err["relative_error"] <= .05+1e-12


def test_gate_near_zero_relative_error_is_not_reported():
    out=gate_average_error(GateRates(.1,1.,1e-12,1.))
    assert out["relative_error"] is None
    assert not out["relative_error_valid"]


def test_information_ranks_and_additional_measurement():
    baseline=ChainRates(2.,1.,1.,3.)
    times=np.array([.02,.05,.1,.2,.5,1.,2.,4.])
    scalar=lambda k: np.array([chain_yield(k)])
    product=lambda k: chain_product_curve(k,times)
    both=lambda k: np.r_[product(k),chain_trajectory(k,np.array([.5]))[0,:2].sum()]
    assert local_identifiability(scalar,baseline)["rank"] == 1
    assert local_identifiability(product,baseline)["rank"] == 3
    assert local_identifiability(both,baseline)["rank"] == 4


def test_invalid_inputs_are_rejected():
    checker=unittest.TestCase()
    with checker.assertRaises(ValueError): ChainRates(-1.,1.,1.,1.)
    with checker.assertRaises(ValueError): GateRates(1.1,1.,1.,1.)
    with checker.assertRaises(ValueError): GateRates(.5,1.,1.,0.)
    with checker.assertRaises(ValueError): equal_product_curve_family(4.)


def load_tests(loader, tests, pattern):
    return unittest.TestSuite(unittest.FunctionTestCase(function)
        for name,function in sorted(globals().items()) if name.startswith("test_"))


if __name__ == "__main__":
    result=unittest.TextTestRunner(verbosity=2).run(load_tests(None,None,None))
    sys.exit(not result.wasSuccessful())
