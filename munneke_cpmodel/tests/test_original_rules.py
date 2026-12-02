"""原TimingInit、P2SVar/SVar2P/P2SVarDot的行为验收。"""
import numpy as np
import json
from pathlib import Path
from cpmodel import heart


def test_original_matlab_timing_cases():
    from cpmodel.timings import original_timings
    fixture=json.loads((Path(__file__).parent/'fixtures/original_timings.json').read_text(encoding='utf-8'))
    h=heart.MunnekeHeart()
    for case in fixture['cases']:
        duration,delay=original_timings(case['period_s'],case['reference_period_s'],
            case['tau_av'],case['time_fac'],h.patch_to_wall,case['patch_delay'])
        np.testing.assert_allclose(duration,case['expected_time_act'],rtol=1e-14,atol=1e-15)
        np.testing.assert_allclose(delay,case['expected_activation_delay'],rtol=1e-14,atol=1e-15)


def test_timings_are_recomputed_from_original_rules():
    h = heart.MunnekeHeart()
    assert hasattr(h, 'refresh_timings'), '需要原TimingInit而不是固定延迟快照'
    np.testing.assert_allclose(h.activation_delay_s[:3], [.02, 0., .15725], atol=1e-15)
    h.period_s = 1.
    h.parameters['general']['time_fac'] = 1.1
    h.patch['dT'][2] = .025
    h.refresh_timings()
    np.testing.assert_allclose(h.patch['TimeAct'][:2], [.15/ .85*1.1]*2)
    np.testing.assert_allclose(h.patch['TimeAct'][2:], [(.1*.85+.4)*1.1]*18)
    assert abs(h.activation_delay_s[2]-(.15725+.025)) < 1e-14
    assert abs(h.activation_delay_s[3]-.15725) < 1e-14


def test_coordinates_follow_original_scalings_and_derivatives():
    import cpmodel.state_coordinates as coordinates
    qref, period = 8.5e-5, .85
    rng = np.random.default_rng(61)
    x = rng.uniform(.1, .5, 70)
    x[:22] *= .001
    x[22], x[23], x[64:70] = -1e-5, .02, np.linspace(-2e-4, 2e-4, 6)
    f = rng.uniform(-.1, .1, 70)
    encoded = coordinates.encode(x, qref, period)
    np.testing.assert_allclose(encoded[:22], np.log(x[:22]))
    assert encoded[22] == np.arcsinh(x[22]/(qref*period))
    assert encoded[23] == np.log(x[23])
    np.testing.assert_allclose(encoded[64:70], np.arcsinh(x[64:70]/qref))
    np.testing.assert_allclose(coordinates.decode(encoded, qref, period), x, rtol=3e-15)
    df = coordinates.derivative(x, f, qref, period)
    np.testing.assert_allclose(df[:22], f[:22]/x[:22])
    np.testing.assert_allclose(df[24:64], f[24:64])
    np.testing.assert_allclose(df[64:70], (f[64:70]/qref)/np.sqrt(1+(x[64:70]/qref)**2))
    assert df[23] == f[23]/x[23]
    assert df[22] == (f[22]/(qref*period))/np.sqrt(1+(x[22]/(qref*period))**2)


def test_default_integrator_identifies_original_coordinates():
    from cpmodel.model import CardiorespiratoryModel
    m = CardiorespiratoryModel(.0005, use_calibrated=False)
    assert getattr(m, 'integration_coordinates', None) == 'munneke_log_asinh'


def test_original_discrete_drift_is_explicit_bounded_and_not_projected():
    from cpmodel.model import blood_error_limit_ml, CardiorespiratoryModel
    original = CardiorespiratoryModel(.0005, use_calibrated=False)
    legacy = CardiorespiratoryModel(.0005, use_calibrated=False, integration_coordinates='legacy_physical')
    assert blood_error_limit_ml(original, .001, 85.) == .1
    assert blood_error_limit_ml(original, .001, 170.) == .2
    assert blood_error_limit_ml(legacy, .001, 85.) == 1e-6


def test_old_coordinate_checkpoint_requires_explicit_migration():
    import pytest
    from cpmodel.model import CardiorespiratoryModel
    original = CardiorespiratoryModel(.0005, use_calibrated=False)
    legacy = CardiorespiratoryModel(.0005, use_calibrated=False, integration_coordinates='legacy_physical')
    values = legacy.auxiliary()
    with pytest.raises(ValueError, match='坐标'):
        original.restore_auxiliary(values)
    original.restore_auxiliary(values, allow_coordinate_migration=True)
    assert original.integration_coordinates == 'munneke_log_asinh'
