"""Numba 心脏逐字段对照、原 MATLAB 离线 fixture 与历史无关性。"""
import json
from pathlib import Path
import numpy as np
import pytest
from cpmodel.heart import MunnekeHeart
from cpmodel.heart_fast import FastMunnekeHeart


def assert_fields(actual, expected, exact=True):
    assert (actual.keys() == expected.keys()) if exact else (expected.keys() <= actual.keys())
    for field, value in expected.items():
        if isinstance(value, dict):
            assert_fields(actual[field], value, exact=exact)
        else:
            np.testing.assert_allclose(actual[field], value, rtol=3e-10, atol=3e-12,
                                       err_msg=field)


def test_random_perturbations_match_canonical_all_diagnostics():
    original, fast = MunnekeHeart(), FastMunnekeHeart()
    rng = np.random.default_rng(20261112)
    for j in range(64):
        state = original.initial_state()
        state[:6] *= rng.uniform(.95, 1.05, 6)
        state[6:26] = rng.uniform(0., .3, 20)
        state[26:46] *= rng.uniform(.97, 1.03, 20)
        state[46:] = rng.uniform(-1e-4, 2e-4, 6)
        t = [0., .85, 1.7, -.1][j] if j < 4 else rng.uniform(0., 2.)
        ports = rng.uniform([2., 3., 65., 10.], [8., 15., 100., 25.])
        pleural, dt = rng.uniform(-5., 2.), rng.uniform(2e-5, 2e-4)
        assert_fields(fast.evaluate(t, state, ports, pleural, dt),
                      original.evaluate(t, state, ports, pleural, dt))


def test_original_matlab_fixture():
    heart = FastMunnekeHeart()
    fixture = Path(__file__).parent/'fixtures/munneke_reference.json'
    reference = json.loads(fixture.read_text(encoding='utf-8'))
    for case in reference['cases']:
        actual = heart.evaluate(case['t_s'], np.asarray(case['state']),
            case['port_pressure_mmhg'], case['pleural_mmhg'], case['dt_s'])
        assert_fields(actual, case['expected'], exact=False)


def test_repeat_is_bitwise_deterministic_and_pleural_applied_once():
    heart = FastMunnekeHeart()
    state = heart.initial_state()
    first = heart.evaluate(.2, state, [5., 8., 80., 15.], -3., 50e-6)
    shifted = heart.evaluate(.2, state, [5., 8., 80., 15.], 2., 50e-6)
    repeated = heart.evaluate(.2, state, [5., 8., 80., 15.], -3., 50e-6)
    np.testing.assert_array_equal(first['derivative'], repeated['derivative'])
    np.testing.assert_allclose(shifted['pressure_mmhg']-first['pressure_mmhg'], 5., atol=1e-13)


def test_public_parameters_are_never_stale():
    original, fast = MunnekeHeart(), FastMunnekeHeart()
    for heart in (original, fast):
        heart.patch['SfAct'] *= 1.01
        heart.patch['SfPas'] = heart.patch['SfPas']*.99
        heart.valve['AOpen'][2] *= .99
        heart.valve['Len'] = heart.valve['Len']*1.01
        heart.parameters['bag']['pAdapt'] *= 1.02
    state = original.initial_state()
    assert_fields(fast.evaluate(.2, state, [5., 8., 80., 15.], -3., 50e-6),
                  original.evaluate(.2, state, [5., 8., 80., 15.], -3., 50e-6))


@pytest.mark.parametrize('index,value', [(0, -1e-6), (5, 0.), (6, -.1), (26, 0.)])
def test_invalid_state(index, value):
    heart = FastMunnekeHeart()
    state = heart.initial_state()
    state[index] = value
    with pytest.raises(ValueError):
        heart.evaluate(.1, state, [5., 8., 80., 15.], -3., 50e-6)
