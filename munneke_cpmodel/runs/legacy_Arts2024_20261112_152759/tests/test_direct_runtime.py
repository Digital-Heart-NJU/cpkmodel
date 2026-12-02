"""源码直算、守恒及无外部CircAdapt依赖的验收。"""
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def test_default_runtime_is_source_and_has_no_native_dependency(tmp_path):
    assert importlib.util.find_spec('cpmodel.model') is not None, '尚未实现源码联合求解'
    from cpmodel.model import simulate
    result = simulate(tmp_path/'direct', beats=1, dt_us=50)
    assert result['heart_backend'] == 'Arts2024_python_source'
    assert 'circadapt' not in sys.modules
    assert not [p for p in ROOT.rglob('*.dll') if 'runs' not in p.relative_to(ROOT).parts]
    assert result['max_blood_volume_error_ml'] < 1e-6
    assert result['max_air_volume_error_L'] < 1e-8
    with np.load(tmp_path/'direct/beat_0001.npz', allow_pickle=False) as data:
        assert data['Xb'].shape[1] == 5
        assert data['cardiac_volume'].shape[1] == 4
        assert np.all(np.isfinite(data['cardiac_pressure']))
        assert np.all(data['cardiac_volume'] > 0)
    checkpoint = json.loads((tmp_path/'direct/checkpoint.json').read_text(encoding='utf-8'))
    assert 'native' not in checkpoint and 'native_checkpoint' not in checkpoint


def test_resume_matches_continuous_beats(tmp_path):
    assert importlib.util.find_spec('cpmodel.model') is not None, '尚未实现源码联合求解'
    from cpmodel.model import simulate
    simulate(tmp_path/'one', beats=2, dt_us=50)
    simulate(tmp_path/'split', beats=1, dt_us=50)
    simulate(tmp_path/'split', beats=1, dt_us=50, resume=True)
    a = json.loads((tmp_path/'one/checkpoint.json').read_text(encoding='utf-8'))
    b = json.loads((tmp_path/'split/checkpoint.json').read_text(encoding='utf-8'))
    np.testing.assert_allclose(a['state'], b['state'], atol=1e-10, rtol=1e-10)


def test_period_mismatch_is_rejected(monkeypatch):
    import pytest
    import cpmodel.model as module
    config = dict(module.load_parameters(), period_s=.86)
    monkeypatch.setattr(module, 'load_parameters', lambda: config)
    with pytest.raises(ValueError, match='周期'):
        module.CardiorespiratoryModel(50e-6)
