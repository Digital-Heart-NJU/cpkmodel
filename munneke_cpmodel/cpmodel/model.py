"""Standalone loading, integration orchestration, checkpoint restart and export.

Reading order: load_model_context -> run_simulation -> kernel derivatives/RK4.
STATE_NAMES/OBS_NAMES label the kernel's 64 states and 65 observations.
Parameters come from local frozen snapshots; short-window means are phase dependent.
"""
from pathlib import Path
from datetime import datetime
import hashlib
import json
import numpy as np
from .runtime import ROOT
from . import kernel
# Preserve 64-state column order; cardiac m3 columns are not mL.
STATE_NAMES = ['V_RA_m3',
    'V_LA_m3',
    'V_LV_m3',
    'V_RV_m3',
    'TriSeg_V_m3',
    'TriSeg_radius_m'] + [f'C_{i + 1}' for i in range(20)] + [f'Lsi_{i + 1}_um' for i in range(20)] + ['Q_AV_m3_s',
    'Q_PulmValve_m3_s',
    'Q_TV_m3_s',
    'Q_MV_m3_s',
    'V_sa_ml',
    'V_per_ml',
    'V_sv_ml',
    'V_ev_ml',
    'V_mvbed_ml',
    'V_bv_ml',
    'V_tv_ml',
    'Q_sa_ml_s',
    'V_pa_ml',
    'V_pal_ml',
    'V_pc_ml',
    'V_PuVe_ml',
    'Q_pa_ml_s',
    'Q_PuVeLa_ml_s']
# Observation index dictionary; pressures mmHg, flows mL/s; other units follow names/kernel docs.
OBS_NAMES = ['Psrc_RA',
    'Psrc_LA',
    'Psrc_LV',
    'Psrc_RV',
    'Q_VcRa',
    'Q_PuVeLa',
    'Q_AV',
    'Q_PulmValve',
    'Q_TV',
    'Q_MV',
    'Pnode_RA',
    'Pnode_LA',
    'Pnode_LV',
    'Pnode_RV',
    'P_pericardial_relative',
    'V_heart_native'] + [f'node_area_{i}' for i in range(8)] + ['P_sa',
    'P_per',
    'P_tv',
    'P_pa',
    'P_pal',
    'P_pc',
    'Pnode_PuVe',
    'P_sv',
    'P_ev',
    'P_mvbed',
    'P_bv',
    'Q_sa',
    'Q_pa',
    'Q_sp',
    'Q_ep',
    'Q_mp',
    'Q_bp',
    'Q_sv',
    'Q_ev',
    'Q_mvbed',
    'Q_bv',
    'Q_pal',
    'Q_pc',
    'Q_shunt',
    'V_heart',
    'V_systemic',
    'V_pulmonary',
    'V_total',
    'res_heart',
    'res_systemic',
    'res_pulmonary',
    'res_RA_port',
    'res_PuVe_port',
    'P_pleural',
    'P_alveolar',
    'V_alveolar_L',
    'P_external_heart',
    'Psrc_PuVe',
    'dQ_PuVe_dt',
    'Z_PuVe',
    'C_PuVe']
assert len(STATE_NAMES) == 64 and len(OBS_NAMES) == 65


def read_json(path):
    """Read a UTF-8 JSON file, accepting an optional BOM."""
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def compute_file_sha256(path):
    """Compute SHA-256 of raw file bytes for frozen-parameter/checkpoint identity checks."""
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, data):
    """Write UTF-8 JSON preserving Chinese and rejecting NaN/Inf."""
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + '\n',
        encoding='utf-8')


def load_model_context(checkpoint=None):
    """Load/validate local frozen parameters and the 64-state checkpoint; return explicit context.
    Return y,t0,pack,p,delay,drive,drive_step,fixed,config; preserve absolute phase in t0.
    """
    config = read_json(ROOT / 'data/model.json')
    path = ROOT / 'data/runtime_parameters.npz'
    assert compute_file_sha256(path) == config['parameters_sha256'], '冻结参数文件哈希不符'
    # Validate snapshot identity/layout; load without recalibration.
    with np.load(path, allow_pickle=False) as z:
        pack = tuple((float(z[f'pack_{i}']) if i in config['pack_scalar_indices'] else z[f'pack_{i}'].copy() for i in range(config['pack_count'])))
        p = z['vascular'].copy()
        delay = float(z['delay_s'])
        drive = z['drive'].copy()
        ds = float(z['drive_step_s'])
        fixed = z['fixed_means'].copy()
        np.testing.assert_array_equal(z['volume_columns'], kernel.VOLUME_COLUMNS)
        np.testing.assert_array_equal(z['lung_C'], kernel.LUNG_C)
        np.testing.assert_array_equal(z['lung_Vu'], kernel.LUNG_VU)
    # Absolute checkpoint time determines phases; do not reset it to zero.
    initial = ROOT / 'data/steady_checkpoint.npz' if checkpoint is None else Path(checkpoint)
    with np.load(initial, allow_pickle=False) as z:
        y = z['state'].copy()
        time0 = float(z['time_s'])
        assert str(z['parameter_sha256']) == config['parameters_sha256'], '检查点与冻结参数不一致'
        assert str(z['model_id']) == config['model_id'], '检查点模型身份不同'
    if y.shape != (64,) or not np.isfinite(y).all():
        raise ValueError('需要本模型64态有限检查点')
    if np.any(y[kernel.VOLUME_COLUMNS] <= 0):
        raise ValueError('检查点血量必须为正，不裁剪')
    return (y, time0, pack, p, delay, drive, ds, fixed, config)


def write_timeseries_csv(path, t, values, names):
    """Export absolute time [s] and named numeric columns without scaling or phase shifts."""
    np.savetxt(path,
        np.column_stack((t, values)),
        delimiter=',',
        header=','.join(['absolute_time_s', *names]),
        comments='',
        encoding='utf-8-sig')


def run_simulation(duration=0.85, dt_us=31.25, output=None, checkpoint=None, no_plot=False):
    """Run from a checkpoint, check conservation, export trajectory/CSV/checkpoint/summary/plots.
    duration is seconds; dt_us microseconds; step must divide 1ms; output folder must be new.
    Default 0.85s is one beat, not a respiratory mean; joint cycle is 85s.
    """
    y, t0, pack, p, delay, drive, ds, fixed, config = load_model_context(checkpoint)
    dt = float(dt_us) * 1e-06
    if not np.isfinite([duration, dt]).all() or duration <= 0 or dt <= 0:
        raise ValueError('运行时长与步长必须为有限正数')
    # Require steps to divide 1ms and align the output grid; do not silently alter inputs.
    steps = round(duration / dt)
    save_every = round(0.001 / dt)
    if steps < 1 or save_every < 1 or abs(steps * dt - duration) > 1e-09 or (abs(save_every * dt - 0.001) > 1e-12) or steps % save_every:
        raise ValueError('时长须为1ms整数倍，内部步长须整除1ms；不隐式调整步长')
    dest = Path(output) if output is not None else ROOT / 'runs' / ('simulation_' + datetime.now().strftime('%Y%m%d_%H%M%S_%f'))
    if not dest.is_absolute():
        dest = ROOT / dest
    dest.mkdir(parents=True, exist_ok=False)
    initial = y.copy()
    inventory = float(kernel.compute_blood_volume_totals(y).sum())
    # Use descriptive core entry; mode=3 replays all respiratory boundary signals.
    final, rows, checks = kernel.integrate_cardiopulmonary_rk4(y,
        t0,
        dt,
        steps,
        save_every,
        pack,
        p,
        delay,
        drive,
        ds,
        fixed,
        3)
    if checks[0] >= 1e-06 or checks[1] >= 1e-06 or checks[2] >= 1e-07 or (checks[3] >= 1e-07):
        raise RuntimeError('守恒/接口验收未通过，不改变血量或参数')
    t = rows[:, 0]
    state = rows[:, 1:65]
    obs = rows[:, 65:]
    np.savez_compressed(dest / 'trajectory.npz', absolute_time=t, time=t - t0, state=state, obs=obs)
    np.savez_compressed(dest / 'checkpoint.npz',
        state=final,
        time_s=t[-1],
        step_s=dt,
        parameter_sha256=config['parameters_sha256'],
        model_id=config['model_id'])
    write_timeseries_csv(dest / 'states.csv', t, state, STATE_NAMES)
    # Pressure CSV retains sources and nodes with explicit column names.
    pi = [0, 1, 3, 2, 24, 27, 61, 10, 11, 13, 12, 30, 57, 58, 14]
    write_timeseries_csv(dest / 'pressures.csv',
        t,
        obs[:, pi],
        [OBS_NAMES[i] + '_mmHg' for i in pi])
    qi = [8, 9, 7, 6, 4, 5, 35, 36, 45, 46, 47]
    write_timeseries_csv(dest / 'flows.csv', t, obs[:, qi], [OBS_NAMES[i] + '_ml_s' for i in qi])
    # Average this run window; 85s is needed for a full joint-cycle mean.
    mean = np.trapezoid(obs, t, axis=0) / duration
    summary = dict(model_id=config['model_id'],
        duration_s=duration,
        initial_time_s=t0,
        final_time_s=float(t[-1]),
        step_s=dt,
        initial_blood_ml=inventory,
        final_blood_ml=float(kernel.compute_blood_volume_totals(final).sum()),
        max_blood_drift_ml=float(checks[0]),
        max_partition_integral_error_ml=float(checks[1]),
        max_instant_mass_error_ml_s=float(checks[2]),
        max_port_pressure_error_mmhg=float(checks[3]),
        CO_left_L_min=float(mean[6] * 0.06),
        CO_right_L_min=float(mean[7] * 0.06),
        MAP_mmhg=float(mean[24]),
        RAP_source_mmhg=float(mean[0]),
        LAP_source_mmhg=float(mean[1]),
        mPAP_mmhg=float(mean[27]),
        RAP_node_mmhg=float(mean[10]),
        LAP_node_mmhg=float(mean[11]),
        frozen_neural_state=config['frozen_neural_state'],
        base_parameters_changed=False,
        clinical_healthy_baseline=False,
        short_window_is_full_respiratory_average=bool(abs(duration / 85 - round(duration / 85)) < 1e-09),
        parameter_sha256=config['parameters_sha256'],
        output=str(dest))
    write_json(dest / 'summary.json', summary)
    write_json(dest / 'configuration.json',
        dict(model=config, state_names=STATE_NAMES, observation_names=OBS_NAMES, pressure_note='Psrc为机械源压+生理外压；Pnode为源压+端口阻抗修正。图中统一标注压力。', respiratory_runtime='冻结的5秒自主呼吸稳态波形周期回放；无循环到呼吸反馈'))
    if not no_plot:
        from .plot import plot_pressure_flow_and_pv
        plot_pressure_flow_and_pv(dest, t, state, obs)
    return summary
# Compatibility aliases; active code uses the descriptive names above.
read = read_json
sha = compute_file_sha256
write = write_json
context = load_model_context
export_csv = write_timeseries_csv
simulate = run_simulation
