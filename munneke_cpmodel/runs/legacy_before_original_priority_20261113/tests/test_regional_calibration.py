"""区域匹配的目标映射、固定物理参数、不可行回溯及程序错误边界。"""
from types import SimpleNamespace
from unittest import mock

import numpy as np
import pytest

from cpmodel import regional_calibration as regional
from cpmodel.model import CardiorespiratoryModel


def test_residual_uses_fixed_si_targets_and_original_region_order():
    ratios = np.array([1.1, .5, 2., .75, 1.25])
    metric = dict(baroreceptor_pressure_mmhg=12200/ regional.PA*ratios[0],
                  artven_flow_m3_s=np.r_[regional.TARGET_SYSTEMIC_FLOW*ratios[1:], 85e-6])
    np.testing.assert_allclose(regional.target_residual(metric), np.log(ratios), atol=1e-15)
    metric['artven_flow_m3_s'][2] = 0.
    with pytest.raises(regional.TrialInfeasible, match='非正'):
        regional.target_residual(metric)
    with pytest.raises(KeyError):
        regional.target_residual({})


def test_parameter_ramp_changes_only_allowed_blood_and_four_loads():
    model = CardiorespiratoryModel(.0005, use_calibrated=False)
    state = model.initial_state()
    initial = state.copy()
    base_blood = float(state[:22].sum())
    base_p0 = model.vascular.p0av.copy()
    patch = {key: value.copy() for key, value in model.heart.patch.items()}
    tube_wall = model.vascular._tube_coefficients.copy()
    av_wall = model.vascular._av_coefficients.copy()
    x = np.array([.05, .4, -.3, .1, -.2])
    adjusted = regional.apply_ramp_parameters(model, state, base_blood, base_p0, x, .5)
    np.testing.assert_array_equal(state, initial)
    assert abs(adjusted[:22].sum()/base_blood-np.exp(.025)) < 1e-14
    np.testing.assert_allclose(model.vascular.p0av[:4]/base_p0[:4], np.exp(x[1:]*.5))
    assert model.vascular.p0av[4] == base_p0[4] == 750.
    np.testing.assert_array_equal(adjusted[18:], initial[18:])
    np.testing.assert_array_equal(adjusted[np.array([0, 2, 4, 6, 8, 10, 11, 12, 13])],
                                  initial[np.array([0, 2, 4, 6, 8, 10, 11, 12, 13])])
    np.testing.assert_array_equal(model.vascular._tube_coefficients, tube_wall)
    np.testing.assert_array_equal(model.vascular._av_coefficients, av_wall)
    for key, value in patch.items():
        np.testing.assert_array_equal(model.heart.patch[key], value)
    assert model.facp_control == model.pleural_fraction == 1.
    with pytest.raises(ValueError, match='非正容积'):
        regional.apply_ramp_parameters(model, state, base_blood, base_p0, [-2., 0, 0, 0, 0], 1.)


def test_backtracking_rejects_infeasible_and_nonimproving_then_accepts():
    calls = []
    def evaluate(point):
        calls.append(point.copy())
        if len(calls) == 1:
            return dict(id=1, rejected=True, reason='血管和心腔容积须正')
        if len(calls) == 2:
            return dict(id=2, rejected=False, residual=[2., 0, 0, 0, 0])
        return dict(id=3, rejected=False, residual=[.25, 0, 0, 0, 0])
    x, result, attempts = regional._backtrack(np.zeros(5), np.ones(5)*.1, np.ones(5)*.5, evaluate)
    np.testing.assert_allclose(x, .025)
    assert result['id'] == 3
    assert [row['rejected'] for row in attempts] == [True, True, False]
    assert '血管' in attempts[0]['reason'] and '未下降' in attempts[1]['reason']
    assert [row['damping'] for row in attempts] == [1., .5, .25]


def test_backtracking_logs_bounds_without_evaluating_and_propagates_io_errors():
    with mock.patch.object(regional, '_candidate_worker', side_effect=AssertionError):
        x, _, attempts = regional._backtrack(np.array([.69, 0, 0, 0, 0]),
            np.array([.2, 0, 0, 0, 0]), np.ones(5), lambda point: pytest.fail('越界候选不应执行'))
    assert x is None and len(attempts) == 4
    assert all('边界' in row['reason'] for row in attempts)
    with pytest.raises(OSError, match='磁盘'):
        regional._backtrack(np.zeros(5), np.ones(5)*.1, np.ones(5),
                            mock.Mock(side_effect=OSError('磁盘写入失败')))
    assert not regional._known_infeasible(RuntimeError('未知程序错误'))
    assert not regional._known_infeasible(ValueError('检查点波压力基准与目标模式不同'))
    assert not regional._known_infeasible(OSError('磁盘写入失败'))
    assert regional._known_infeasible(ValueError('血管和心腔容积须正'))
    assert regional._known_infeasible(RuntimeError('预设共同周期轨迹收敛标准未达到，未输出正式标定初态'))


def test_newton_synthetic_five_target_problem_records_jacobian_and_preserves_checkpoint(tmp_path):
    checkpoint = tmp_path/'source_checkpoint.npz'
    checkpoint.write_bytes(b'opaque checkpoint with wave history')
    target = np.array([.02, .2, -.3, .1, -.1])
    class Candidates:
        def __init__(self):
            self.calls = []
        def __call__(self, point):
            self.calls.append(np.asarray(point).copy())
            return dict(id=len(self.calls), rejected=False, residual=(point-target).tolist(),
                        metrics={'synthetic_only': True}, checkpoint=str(checkpoint))
        def batch(self, points):
            return [self(point) for point in points]
    result = regional._solve(tmp_path, Candidates())
    assert result.read_bytes() == checkpoint.read_bytes()
    import json
    matched = json.loads((tmp_path/'matched.json').read_text('utf-8'))
    np.testing.assert_allclose(matched['log_parameters'], target, atol=2e-14)
    iteration = matched['iterations'][0]
    np.testing.assert_allclose(iteration['jacobian'], np.eye(5), atol=2e-14)
    assert iteration['finite_difference_steps'] == regional.FD_STEPS.tolist()
    assert matched['maximum_target_relative_error'] <= regional.TARGET_TOLERANCE


def test_worker_records_known_physical_rejection_but_reraises_program_error(tmp_path, monkeypatch):
    def model(*args, **kwargs):
        return SimpleNamespace(vascular=SimpleNamespace(
            q0av=np.r_[regional.TARGET_SYSTEMIC_FLOW, 85e-6],
            p0av=np.array([10000., 10000., 10000., 10000., 750.])))
    monkeypatch.setattr(regional, 'CardiorespiratoryModel', model)
    monkeypatch.setattr(regional, 'load_checkpoint', lambda *args: np.ones(77)*1e-5)
    monkeypatch.setattr(regional, 'odeca_beat', mock.Mock(side_effect=ValueError('血管和心腔容积须正')))
    rejected = regional._candidate_worker(regional.CandidateJob(1, (0.,)*5, 'unused', str(tmp_path/'physical')))
    assert rejected['rejected'] is True and '容积' in rejected['reason']
    assert (tmp_path/'physical'/'result.json').is_file()
    monkeypatch.setattr(regional, 'odeca_beat', mock.Mock(side_effect=RuntimeError('未知程序错误')))
    with pytest.raises(RuntimeError, match='未知程序错误'):
        regional._candidate_worker(regional.CandidateJob(2, (0.,)*5, 'unused', str(tmp_path/'program')))
    assert '未知程序错误' in (tmp_path/'program'/'trial.log').read_text('utf-8')
