"""独立心肺提取的行为验收。"""
import importlib.util
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def package_ready():
    assert importlib.util.find_spec('cpmodel') is not None, '尚未生成独立 cpmodel 包'


def test_native_replay_matches_latest_original():
    package_ready()
    from cpmodel.heart import NativeHeart
    from cpmodel.model import native_step
    from cpmodel.settings import load_initial, load_parameters
    initial = load_initial()
    config = load_parameters()
    with np.load(ROOT/'tests/fixtures/native_replay.npz', allow_pickle=False) as expected:
        trace, _ = native_step(initial['native_checkpoint'], expected['knots'], expected['wave'],
                               config['native_dt_s'], config['native_reference_mmhg'])
        for name in ('time', 'volume', 'pressure', 'flow', 'fiber_activation', 'fiber_length'):
            np.testing.assert_allclose(getattr(trace, name), expected[name], atol=1e-9, rtol=0.)


def test_closed_blood_and_air_volume_conservation(tmp_path):
    package_ready()
    from cpmodel.model import simulate
    result = simulate(tmp_path/'closed', beats=2)
    assert result['beats'] == 2
    assert result['max_blood_volume_error_ml'] < 1e-5
    assert result['max_air_volume_error_L'] < 1e-8
    assert result['max_boundary_pressure_error_mmhg'] <= .005
    with np.load(tmp_path/'closed/beat_0002.npz', allow_pickle=False) as data:
        assert data['vessels'].shape[1] == 16
        assert data['cardiac_volume'].shape[1] == 4
        assert data['gas'].shape[1] == 6
        assert not any('renal' in key or 'GFR' in key for key in data.files)
        assert np.all(data['vessels'] > 0)
    checkpoint = json.loads((tmp_path/'closed/checkpoint.json').read_text(encoding='utf-8'))
    assert len(checkpoint['vascular_volumes_ml']) == 16
    assert 'ledger' not in checkpoint and 'fluid' not in checkpoint
    # 检查点已提交但汇总丢失，模拟最后提交阶段中断；续算应恢复完整逐搏历史。
    (tmp_path/'closed/summary.json').unlink()
    (tmp_path/'closed/beats.json').unlink()
    resumed = simulate(tmp_path/'closed', beats=1, resume=True)
    assert resumed['beats'] == 3
    assert abs(resumed['end_time_s']-result['end_time_s']-.85) < 1e-9
    history = json.loads((tmp_path/'closed/beats.json').read_text(encoding='utf-8'))
    assert [row['beat'] for row in history] == [1, 2, 3]
    after = json.loads((tmp_path/'closed/checkpoint.json').read_text(encoding='utf-8'))
    assert abs(after['respiratory_state'][5]-checkpoint['respiratory_state'][5]-.17) < 1e-9


def test_blood_network_preserves_closed_internal_sum():
    package_ready()
    from cpmodel.circulation.model import VascularCircuit
    from cpmodel.circulation.boundary import BoundaryValues
    from cpmodel.settings import load_initial, vascular_parameters
    circuit = VascularCircuit(vascular_parameters())
    state = np.array(load_initial()['vascular_volumes_ml'])
    for pressure in (-5., -3., -1.):
        ev = circuit.evaluate(state, BoundaryValues(0., 0., 1e6, 1e6), pleural_pressure=pressure)
        assert abs(ev.derivative.sum()) < 1e-10


def test_runtime_does_not_import_original_project():
    package_ready()
    import ast
    forbidden = ('cardiopinn', 'verification', 'cpkmodel')
    for path in (ROOT/'cpmodel').rglob('*.py'):
        tree = ast.parse(path.read_text(encoding='utf-8'))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                assert not any(n.name.startswith(forbidden) for n in node.names)
            if isinstance(node, ast.ImportFrom):
                assert not (node.module or '').startswith(forbidden)
    assert not (ROOT/'cpmodel/renal').exists()
    assert not (ROOT/'cpmodel/fluid').exists()
