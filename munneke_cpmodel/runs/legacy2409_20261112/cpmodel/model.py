"""原生四腔/Valve + 16血管池 + 自主呼吸，封闭总血量。"""
from copy import deepcopy
from dataclasses import dataclass, fields
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

from .circulation.boundary import BoundaryValues
from .circulation.model import VascularCircuit
from .heart import HeartBeat, NativeHeart, PORT_POOLS, PORT_SIGNS
from .respiratory.boundary import RespiratoryBoundary
from .respiratory.kernel import evaluate_respiration
from .respiratory.parameters import RespiratoryParameters
from .settings import DATA, PERIOD, ROOT, load_initial, load_parameters, read_json, vascular_parameters

PRESSURE_SCALE = np.array([6., 8., 80., 20.])


def save_json(path, value):
    path = Path(path)
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    temporary.replace(path)


def phase_grid(dt):
    if (not np.isfinite(dt) or dt <= 0 or
        not np.isclose(round(PERIOD/dt)*dt, PERIOD, atol=1e-12, rtol=0) or
        not np.isclose(round(.0025/dt)*dt, .0025, atol=1e-12, rtol=0)):
        raise ValueError('原生步长须为有限正数，并整分0.85秒和2.5毫秒')
    time = np.linspace(0., PERIOD, round(PERIOD/dt)+1)
    indices = np.union1d([1], np.arange(0, len(time), round(.0025/dt)))
    return time[indices], indices


def native_step(checkpoint, knots, wave, dt, p0):
    """保留源版本的冷重放及首行压力缓存处理。"""
    checkpoint = deepcopy(checkpoint)
    checkpoint['native']['Solver']['parameters'].update(dt=dt, dt_export=dt)
    with NativeHeart(pleural=p0, dt=dt, venous_connector='valve') as heart:
        heart.model.model_import(checkpoint['native'])
        trace = heart.advance(knots, wave)
        snapshot = heart.model.model_export(style='General')
    previous = checkpoint['endpoint']
    trace.time += previous['time']
    tolerances = dict(time=1e-9, volume=1e-8, flow=1e-7, boundary_pressure=1e-8,
                      atrial_transmural=1e-7, fiber_activation=1e-9, fiber_length=1e-9,
                      pleural_pressure=1e-8)
    for name, tolerance in tolerances.items():
        np.testing.assert_allclose(getattr(trace, name)[0], previous[name], atol=tolerance, rtol=0.)
    # 源版本将DLL导入后首行代数压力缓存替换为已提交的末值；不修改状态或通量。
    for name in ('pressure', 'pericardial_pressure'):
        getattr(trace, name)[0] = previous[name]
    endpoint = {field.name: getattr(trace, field.name)[-1].tolist() for field in fields(HeartBeat)}
    return trace, dict(native=snapshot, endpoint=endpoint, wave=np.asarray(wave).tolist())


@dataclass
class Respiration:
    time: np.ndarray
    gas: np.ndarray
    mouth: np.ndarray
    pressure: np.ndarray

    def at(self, time):
        return np.interp(time, self.time, self.pressure)


def integrate_respiration(initial, times, config):
    p = RespiratoryParameters(**read_json(DATA/'respiratory_parameters.json')['mechanics'])
    b = RespiratoryBoundary(respiratory_rate=config['respiratory_rate_min'],
                             muscle_pressure_min=config['muscle_pressure_min_cmh2o'])
    x0 = np.r_[initial, 0.]
    if np.asarray(initial).shape != (6,):
        raise ValueError('呼吸初态须包含六个状态')
    local = np.asarray(times)-times[0]
    stop = local[-1]
    frequency = b.respiratory_rate/60.
    alpha = p.inspiratory_expiratory_ratio/(1+p.inspiratory_expiratory_ratio)
    phases = [n+offset for n in range(int(np.floor(x0[5]))-1,
                                     int(np.ceil(x0[5]+stop*frequency))+2) for offset in (0., alpha)]
    cuts = sorted({0., stop, *((phase-x0[5])/frequency for phase in phases
                               if 0. < (phase-x0[5])/frequency < stop)})
    states = np.empty((len(times), 7))

    def rhs(_, state):
        ev = evaluate_respiration(p, state[:6], b)
        return np.r_[ev.derivative, ev.values['q_mouth']]

    for left, right in zip(cuts[:-1], cuts[1:]):
        sol = solve_ivp(rhs, (left, right), x0, method='Radau', dense_output=True,
                        rtol=1e-10, atol=1e-12)
        if not sol.success:
            raise RuntimeError('自主呼吸积分失败：'+sol.message)
        mask = (local >= left) & (local <= right)
        states[mask] = sol.sol(local[mask]).T
        x0 = sol.y[:, -1]
    pressure = np.array([evaluate_respiration(p, x[:6], b).values['ppl_mmhg'] for x in states])
    return Respiration(np.asarray(times), states[:, :6], states[:, 6], pressure)


def integrate_vessels(circuit, initial, trace, indices, respiratory):
    """用原生Euler左端通量累计端口血量，保留源版本积分方法。"""
    phase = trace.time-trace.time[0]
    moved = np.vstack((np.zeros(4), np.cumsum(np.diff(phase)[:, None]*trace.flow[:-1, :4]*PORT_SIGNS, axis=0)))
    ports = [circuit.index[name] for name in PORT_POOLS]
    closed = BoundaryValues(0., 0., 1e6, 1e6)

    def physical(t, state):
        result = state.copy()
        result[ports] += [np.interp(t, phase, col) for col in moved.T]
        return result

    def rhs(t, state):
        return circuit.evaluate(physical(t, state), closed,
                                pleural_pressure=respiratory.at(trace.time[0]+t)).derivative

    def jac(t, state):
        return circuit.jacobian(physical(t, state), closed,
                                pleural_pressure=respiratory.at(trace.time[0]+t))

    sol = solve_ivp(rhs, (0., phase[-1]), initial, t_eval=phase[indices], method='Radau', jac=jac,
                    rtol=2e-8, atol=1e-8)
    if not sol.success or len(sol.t) != len(indices):
        raise RuntimeError('闭合血管积分失败：'+sol.message)
    states = np.array([physical(t, x) for t, x in zip(sol.t, sol.y.T)])
    if not np.all(np.isfinite(states)) or np.any(states <= 0):
        raise ValueError('闭合血管容积越界')
    return states


def simulate(out, *, beats=2, dt_us=None, resume=False):
    if isinstance(beats, bool) or not isinstance(beats, int) or beats < 1:
        raise ValueError('心搏数须为正整数')
    out = Path(out)
    config = load_parameters()
    parameter_hashes = {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
                        for path in (DATA/'config.json', DATA/'respiratory_parameters.json',
                                     ROOT/'cpmodel/circulation/reference_parameters.json')}
    dt = config['native_dt_s'] if dt_us is None else dt_us*1e-6
    knots, indices = phase_grid(dt)
    if resume:
        initial = read_json(out/'checkpoint.json')
        old_config = read_json(out/'protocol.json')
        if old_config['native_dt_s'] != dt:
            raise ValueError('续算须沿用原生步长；细步长对照应从同一初态独立开始')
        if old_config['config'] != config:
            raise ValueError('续算参数与已保存协议不一致')
        if old_config.get('parameter_hashes') != parameter_hashes:
            raise ValueError('续算参数文件身份已改变')
        fallback = read_json(out/'beats.json') if (out/'beats.json').is_file() else []
        history = []
        for number in range(1, initial['completed_beats']+1):
            journal = out/f'beat_{number:04d}.json'
            row = read_json(journal) if journal.is_file() else next((x for x in fallback if x['beat'] == number), None)
            if row is None or row['beat'] != number or not (out/f'beat_{number:04d}.npz').is_file():
                raise ValueError(f'第{number}搏已提交记录缺失，拒绝跳过历史继续计算')
            history.append(row)
        run_start = old_config['source_time_s']
    else:
        out.mkdir(parents=True, exist_ok=False)
        initial = load_initial()
        initial['completed_beats'] = 0
        history = []
        run_start = initial['absolute_time_s']
        save_json(out/'starting_state.json', initial)
    start = initial['absolute_time_s']
    time = np.r_[start, np.concatenate([start+beat*PERIOD+knots[1:] for beat in range(beats)])]
    respiratory = integrate_respiration(initial['respiratory_state'], time, config)
    circuit = VascularCircuit(vascular_parameters())
    ports = [circuit.index[name] for name in PORT_POOLS]
    p0 = config['native_reference_mmhg']
    checkpoint = initial['native_checkpoint']
    source_dt = checkpoint['native']['Solver']['parameters']['dt']
    old_knots, _ = phase_grid(source_dt)
    previous_wave = np.array([np.interp(knots, old_knots, col) for col in np.asarray(checkpoint['wave']).T]).T
    vessels = np.asarray(initial['vascular_volumes_ml'], dtype=float)
    target_blood = initial.get('initial_total_blood_volume_ml', float(vessels.sum()+sum(checkpoint['endpoint']['volume'])))
    config_protocol = dict(config=config, native_dt_s=dt, source_time_s=start,
                           parameter_hashes=parameter_hashes,
                           initial_total_blood_volume_ml=target_blood,
                           scope='原生Valve心脏+16闭合血管池+自主呼吸；无肾脏和慢体液反馈')
    if not resume:
        save_json(out/'protocol.json', config_protocol)
    for local_beat in range(beats):
        number = initial['completed_beats']+local_beat+1
        guess = previous_wave.copy()
        guess += guess[-1]-guess[0]
        guess[0] = previous_wave[-1]

        def evaluate(z):
            wave = guess.copy()
            wave[1:] = z.reshape(-1, 4)*PRESSURE_SCALE
            trace, native = native_step(checkpoint, knots, wave, dt, p0)
            states = integrate_vessels(circuit, vessels, trace, indices, respiratory)
            ppl = respiratory.at(trace.time[indices])
            physical = np.array([circuit._pressures(x, p)[0][ports] for x, p in zip(states, ppl)])
            target = physical-(ppl-p0)[:, None]
            return wave, trace, native, states, ppl, target

        def residual(z):
            wave, _, _, _, _, target = evaluate(z)
            return ((wave[1:]-target[1:])/PRESSURE_SCALE).ravel()

        result = root(residual, (guess[1:]/PRESSURE_SCALE).ravel(), method='krylov',
                       options={'maxiter': 12, 'fatol': 2e-5, 'jac_options': {'rdiff': 1e-4}})
        wave, trace, native, states, ppl, target = evaluate(result.x)
        error = float(np.max(abs(trace.boundary_pressure[indices]-target)))
        if not result.success or error > config['pressure_tolerance_mmhg']:
            raise RuntimeError(f'第{number}搏边界残差 {error:g} mmHg：{result.message}')
        blood = states.sum(axis=1)+trace.volume[indices].sum(axis=1)
        blood_error = float(np.max(abs(blood-target_blood)))
        if blood_error > 1e-5:
            raise ValueError(f'第{number}搏血量守恒超差 {blood_error:g} mL')
        sample_time = trace.time[indices]
        gas = np.array([np.interp(sample_time, respiratory.time, col) for col in respiratory.gas.T]).T
        mouth = np.interp(sample_time, respiratory.time, respiratory.mouth)
        air_error = float(np.max(abs(gas[:, :4].sum(axis=1)-sum(initial['respiratory_state'][:4])-mouth)))
        if air_error > 1e-8:
            raise ValueError(f'第{number}搏气量守恒超差 {air_error:g} L')
        pressures = np.array([circuit._pressures(x, p)[0] for x, p in zip(states, ppl)])
        co = (np.diff(trace.time)[:, None]*trace.flow[:-1, [2, 3]]).sum(axis=0)/PERIOD*.06
        row = dict(beat=number, boundary_pressure_error_mmhg=error, blood_volume_error_ml=blood_error,
                   air_volume_error_L=air_error, native_evaluations=int(result.nfev),
                   LV_RV_CO_L_min=co.tolist(), MAP_mmhg=float(np.trapezoid(pressures[:, 0], sample_time)/PERIOD),
                   mean_RAP_mmhg=float(np.trapezoid(trace.pressure[indices, 0]+ppl-p0, sample_time)/PERIOD))
        temporary_wave = out/f'beat_{number:04d}.tmp.npz'
        np.savez_compressed(temporary_wave, time=sample_time, vessels=states,
                            vascular_pressure=pressures, cardiac_volume=trace.volume[indices],
                            cardiac_pressure=trace.pressure[indices]+(ppl-p0)[:, None],
                            flow=trace.flow[indices], gas=gas, ppl=ppl,
                            blood_volume=blood, boundary_pressure_error=trace.boundary_pressure[indices]-target,
                            activation=trace.fiber_activation[indices], length=trace.fiber_length[indices])
        temporary_wave.replace(out/f'beat_{number:04d}.npz')
        save_json(out/f'beat_{number:04d}.json', row)
        history.append(row)
        vessels, checkpoint, previous_wave = states[-1].copy(), native, wave
        last = dict(source_beat=initial['source_beat'], absolute_time_s=float(sample_time[-1]),
                    completed_beats=number, initial_total_blood_volume_ml=target_blood,
                    vascular_volumes_ml=vessels.tolist(), respiratory_state=gas[-1].tolist(), native_checkpoint=native)
        save_json(out/'checkpoint.json', last)
        # 每搏诊断先于检查点落盘，检查点是提交标记；汇总可从逐搏记录完整重建。
        summary = dict(beats=last['completed_beats'], start_time_s=run_start,
                       end_time_s=last['absolute_time_s'], native_dt_s=dt,
                       max_blood_volume_error_ml=max(x['blood_volume_error_ml'] for x in history),
                       max_air_volume_error_L=max(x['air_volume_error_L'] for x in history),
                       max_boundary_pressure_error_mmhg=max(x['boundary_pressure_error_mmhg'] for x in history),
                       last_beat=row, initial_total_blood_volume_ml=target_blood,
                       formal_steady_reference=False, clinical_validation=False,
                       description='切除肾脏与慢体液过程后的独立心肺短程；未重新校准或验收稳态')
        save_json(out/'summary.json', summary)
        save_json(out/'beats.json', history)
        print(f'第{number}搏完成：压力残差 {error:.3g} mmHg，血量残差 {blood_error:.3g} mL', flush=True)
    export_csv(out)
    return summary


def export_csv(out):
    names = ['time_s', 'P_RA_mmHg', 'P_LA_mmHg', 'P_LV_mmHg', 'P_RV_mmHg',
             'V_RA_mL', 'V_LA_mL', 'V_LV_mL', 'V_RV_mL',
             'Q_TV_RA_mL_s', 'Q_PV_LA_mL_s', 'Q_LV_SA_mL_s', 'Q_RV_PA_mL_s',
             'Q_RA_RV_mL_s', 'Q_LA_LV_mL_s', 'Ppl_mmHg', 'V_alveolar_L', 'V_blood_mL']
    with (out/'waveforms.csv').open('w', newline='', encoding='utf-8-sig') as stream:
        writer = csv.writer(stream)
        writer.writerow(names)
        completed = read_json(out/'checkpoint.json')['completed_beats']
        for i in range(completed):
            file = out/f'beat_{i+1:04d}.npz'
            with np.load(file, allow_pickle=False) as data:
                values = np.column_stack((data['time'], data['cardiac_pressure'], data['cardiac_volume'],
                                          data['flow'], data['ppl'], data['gas'][:, 3], data['blood_volume']))
                writer.writerows(values[int(i > 0):])
