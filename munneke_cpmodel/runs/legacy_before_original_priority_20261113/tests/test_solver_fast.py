"""融合推进器与原Python OdeCA的连续三搏、因果输出及续算对照。"""
import numpy as np
import pytest
from cpmodel.model import CardiorespiratoryModel, _odeca_beat_python as odeca_beat, beat_data, beat_metrics
from cpmodel.solver_fast import fused_fast_beat


def new_model(mode='transmural', fac=1., fraction=1.):
    model = CardiorespiratoryModel(.0005, use_calibrated=False)
    model.vascular.wave_pressure_mode = mode
    model.facp_control, model.pleural_fraction = fac, fraction
    return model


@pytest.mark.parametrize('mode,fac,fraction', [('transmural', 1., 1.),
                                              ('native_absolute', 1.001, .4)])
def test_three_beats_match_states_metrics_history_and_causal_observations(mode, fac, fraction):
    reference, fast = new_model(mode, fac, fraction), new_model(mode, fac, fraction)
    a = reference.initial_state()
    b = a.copy()
    a[76] = b[76] = .2
    for _ in range(3):
        time_a, states_a = odeca_beat(reference, a)
        time_b, states_b, observations = fused_fast_beat(fast, b)
        reference_observations = reference._last_beat_samples[2]
        np.testing.assert_array_equal(time_a, time_b)
        np.testing.assert_allclose(states_b, states_a, rtol=3e-9, atol=2e-11)
        for reference_sample, fast_sample in zip(reference_observations, observations):
            for key in ('qProx', 'qDist', 'A', 'pTrans', 'ZR', 'ZL'):
                np.testing.assert_allclose(fast_sample[3]['tube'][key],
                    reference_sample[3]['tube'][key], rtol=3e-9, atol=2e-11,
                    err_msg='accepted causal Tube '+key)
        da, db = beat_data(reference, time_a, states_a), beat_data(fast, time_b, states_b)
        for key in da:
            np.testing.assert_allclose(db[key], da[key], rtol=3e-8, atol=2e-8, err_msg=key)
        ma, mb = beat_metrics(da), beat_metrics(db)
        for key in ma:
            np.testing.assert_allclose(mb[key], ma[key], rtol=3e-9, atol=2e-9, err_msg=key)
        for key in ('q', 'pL', 'pR', 'uP', 'uD', 'TauL', 'TauR'):
            np.testing.assert_allclose(getattr(fast.vascular, key), getattr(reference.vascular, key),
                                       rtol=3e-9, atol=2e-8, err_msg=key)
        saved = db['vascular_pressure'].copy()
        saved_tubes = [{key: value.copy() for key, value in observation[3]['tube'].items()}
                       for observation in observations]
        # 因果输出不会随未来或人工波缓冲修改而变。
        saved_up = fast.vascular.uP.copy()
        fast.vascular.uP[:] *= 1.001
        np.testing.assert_array_equal(beat_data(fast, time_b, states_b)['vascular_pressure'], saved)
        for observation, saved_tube in zip(observations, saved_tubes):
            for key in saved_tube:
                np.testing.assert_array_equal(observation[3]['tube'][key], saved_tube[key])
        fast.vascular.uP[:] = saved_up
        a, b = states_a[-1].copy(), states_b[-1].copy()


def test_restore_and_continuous_fused_are_bitwise_equal():
    continuous = new_model()
    start = continuous.initial_state()
    _, first, _ = fused_fast_beat(continuous, start)
    auxiliary = continuous.auxiliary()
    saved = first[-1].copy()
    resumed = new_model()
    resumed.restore_auxiliary(auxiliary)
    a, b = saved.copy(), saved.copy()
    for _ in range(2):
        ta, sa, _ = fused_fast_beat(continuous, a)
        tb, sb, _ = fused_fast_beat(resumed, b)
        np.testing.assert_array_equal(ta, tb)
        np.testing.assert_array_equal(sa, sb)
        for key in ('q', 'pL', 'pR', 'uP', 'uD', 'TauL', 'TauR'):
            np.testing.assert_array_equal(getattr(continuous.vascular, key), getattr(resumed.vascular, key))
        a, b = sa[-1].copy(), sb[-1].copy()
