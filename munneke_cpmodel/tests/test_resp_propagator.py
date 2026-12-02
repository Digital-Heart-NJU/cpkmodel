"""解析线性呼吸传播与原方程、高精度Radau及守恒对照。"""
import numpy as np
import pytest
from scipy.integrate import solve_ivp
from cpmodel.respiratory.boundary import RespiratoryBoundary
from cpmodel.respiratory.parameters import RespiratoryParameters
from cpmodel.respiratory.kernel import evaluate_respiration, reference_gas_state
from cpmodel.respiratory.propagator import RespiratoryPropagator, evaluate_respiration_fast


def test_values_only_and_linear_system_match_original():
    p, b = RespiratoryParameters(), RespiratoryBoundary()
    propagator = RespiratoryPropagator(p, b, .0005)
    rng = np.random.default_rng(20261112)
    for _ in range(24):
        state = reference_gas_state(p)
        state[:4] *= rng.uniform(.97, 1.03, 4)
        state[4], state[5] = rng.uniform(0., .3), rng.uniform(-1., 2.)
        original, fast = evaluate_respiration(p, state, b), evaluate_respiration_fast(p, state, b)
        assert original.values.keys() == fast.values.keys()
        np.testing.assert_allclose(fast.derivative, original.derivative, rtol=3e-14, atol=2e-13)
        for key in original.values:
            np.testing.assert_allclose(fast.values[key], original.values[key], rtol=3e-14, atol=2e-13)
        np.testing.assert_allclose(propagator.A@state[:5]+propagator.b0+
                                   propagator.b1*original.values['p_mus'],
                                   original.derivative[:5], rtol=3e-12, atol=2e-12)


@pytest.mark.parametrize('phase', [0., .137123])
def test_ten_seconds_against_high_precision_radau(phase):
    p, b = RespiratoryParameters(), RespiratoryBoundary()
    initial = reference_gas_state(p)
    initial[5] = phase
    dt, duration = .0005, 10.
    actual = RespiratoryPropagator(p, b, dt).trajectory(initial, round(duration/dt))
    times = np.arange(len(actual))*dt
    reference = solve_ivp(lambda t, x: evaluate_respiration(p, x, b).derivative,
                          [0., duration], initial, method='Radau',
                          rtol=2e-11, atol=2e-13, t_eval=times)
    assert reference.success
    np.testing.assert_allclose(actual, reference.y.T, rtol=2e-9, atol=2e-10)


def test_timestep_independence_chest_invariant_and_air_balance():
    p, b = RespiratoryParameters(), RespiratoryBoundary()
    initial = reference_gas_state(p)
    coarse = RespiratoryPropagator(p, b, .0005).trajectory(initial, 20000)
    fine = RespiratoryPropagator(p, b, .00025).trajectory(initial, 40000)
    np.testing.assert_allclose(coarse, fine[::2], rtol=2e-10, atol=2e-11)
    invariant = coarse[:, 4]-coarse[:, 1:4].sum(axis=1)
    np.testing.assert_allclose(invariant, invariant[0], rtol=0., atol=2e-11)
    # 外部空气账本按精确气室容积差记账，逐步相加与总量完全一致。
    gas = coarse[:, :4].sum(axis=1)
    ledger = np.r_[0., np.cumsum(np.diff(gas))]
    np.testing.assert_allclose(gas-gas[0], ledger, rtol=0., atol=2e-13)
    assert np.min(coarse[:, :4]) > 0.


def test_zero_drive_is_stationary_and_empty_trajectory_valid():
    p, b = RespiratoryParameters(), RespiratoryBoundary(muscle_pressure_min=0.)
    initial = reference_gas_state(p)
    prop = RespiratoryPropagator(p, b, .0005)
    actual = prop.trajectory(initial, 10000)
    np.testing.assert_allclose(actual[:, :5], np.broadcast_to(initial[:5], actual[:, :5].shape),
                               rtol=0., atol=2e-11)
    np.testing.assert_array_equal(prop.trajectory(initial, 0), initial[None, :])
