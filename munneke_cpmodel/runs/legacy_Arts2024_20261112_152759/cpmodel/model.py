"""Arts2024心脏源方程与16血管池/自主呼吸的直接联合积分。

44个物理状态及1个口端气量账本；不导入circadapt或调用外部心脏求解器。
"""
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from .circulation.model import VascularCircuit
from .circulation.parameters import load_reference_parameters as vascular_parameters
from .heart import ArtsHeart
from .respiratory.boundary import RespiratoryBoundary
from .respiratory.kernel import evaluate_respiration
from .respiratory.parameters import RespiratoryParameters
from .settings import DATA, ROOT, load_initial, load_parameters, read_json

PORT_INDEX = np.array([11, 14, 0, 12])
PORT_SIGNS = np.array([-1., -1., 1., 1.])


def save_json(path, value):
    path = Path(path)
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False)+'\n', encoding='utf-8')
    temporary.replace(path)


class CardiorespiratoryModel:
    def __init__(self, dt):
        self.config = load_parameters()
        self.period = float(self.config['period_s'])
        if not np.isfinite(dt) or dt <= 0 or not np.isclose(round(self.period/dt)*dt, self.period, atol=1e-12, rtol=0):
            raise ValueError('步长须为有限正数并整分心周期')
        if not np.isclose(round(self.config['output_interval_s']/dt)*dt,
                          self.config['output_interval_s'], atol=1e-12, rtol=0):
            raise ValueError('输出间隔须为积分步长的整数倍')
        self.dt = float(dt)
        self.heart = ArtsHeart()
        if not np.isclose(self.period, self.heart.period_s, atol=1e-12, rtol=0):
            raise ValueError('联合求解周期与Arts2024心脏参数周期不一致')
        self.vascular = VascularCircuit(vascular_parameters())
        self.respiratory = RespiratoryParameters(**read_json(DATA/'respiratory_parameters.json')['mechanics'])
        self.respiratory_boundary = RespiratoryBoundary(respiratory_rate=self.config['respiratory_rate_min'],
                              muscle_pressure_min=self.config['muscle_pressure_min_cmh2o'])
        if 'circadapt' in sys.modules:
            raise RuntimeError('源码运行进程不应加载circadapt，请在新Python进程中运行')

    def initial_state(self):
        initial = load_initial()
        heart = self.heart.initial_state(chamber_volumes_ml=np.asarray(initial['chamber_volumes_ml']))
        return np.r_[initial['vascular_volumes_ml'], heart, initial['respiratory_state'], 0.]

    def evaluate(self, time, state):
        state = np.asarray(state, dtype=float)
        if state.shape != (45,) or not np.all(np.isfinite(state)):
            raise ValueError('心肺模型需要44个有限物理状态和1个气量账本')
        self.vascular.validate_state(state[:16])
        respiration = evaluate_respiration(self.respiratory, state[38:44], self.respiratory_boundary)
        ppl = respiration.values['ppl_mmhg']
        pressure = self.vascular._pressures(state[:16], ppl)[0]
        cardiac = self.heart.evaluate(time, state[16:38], pressure[PORT_INDEX], ppl, self.dt)
        drops = pressure[self.vascular.up]-pressure[self.vascular.down]
        flows = np.where(self.vascular.one_way, np.maximum(drops, 0.), drops)/self.vascular.resistance
        vascular_derivative = self.vascular.incidence@flows
        vascular_derivative[PORT_INDEX] += np.asarray(cardiac['flow_ml_s'])[:4]*PORT_SIGNS
        derivative = np.r_[vascular_derivative, cardiac['derivative'], respiration.derivative,
                           respiration.values['q_mouth']]
        if not np.all(np.isfinite(derivative)):
            raise ValueError('源码心肺导数含非有限数值')
        return derivative, cardiac, respiration, pressure

    def rhs(self, time, state):
        return self.evaluate(time, state)[0]


def odeca_beat(model, start):
    """来源OdeCA.m的二阶预测更新；直接推进物理状态以保持线性收支。"""
    dt = model.dt
    count = round(model.period/dt)
    stride = round(model.config['output_interval_s']/dt)
    samples = [(0., np.array(start, copy=True))]
    h = np.array(start, copy=True)
    first = model.rhs(0., h)
    derivative = model.rhs(dt, h+first*dt)
    g = .5*(derivative+first)
    h = h+g*dt
    if stride == 1:
        samples.append((dt, h.copy()))
    for step in range(2, count+1):
        time = step*dt
        predicted = h+g*dt
        derivative = model.rhs(time, predicted)
        g = (g+2*derivative)/3
        h = h+g*dt
        if step % stride == 0 or step == count:
            model.evaluate(time, h)
            samples.append((time, h.copy()))
    return np.array([row[0] for row in samples]), np.array([row[1] for row in samples])


def physical_signature():
    paths = [DATA/'config.json', DATA/'initial_state.json', DATA/'arts2024_parameters.json',
             DATA/'respiratory_parameters.json', ROOT/'cpmodel/circulation/reference_parameters.json',
             ROOT/'cpmodel/heart.py', ROOT/'cpmodel/model.py', ROOT/'cpmodel/respiratory/kernel.py']
    return {str(path.relative_to(ROOT)).replace('\\', '/'): hashlib.sha256(path.read_bytes()).hexdigest() for path in paths}


def simulate(out, *, beats=2, dt_us=50, resume=False):
    if isinstance(beats, bool) or not isinstance(beats, int) or beats < 1:
        raise ValueError('本次心搏数须为正整数')
    out = Path(out)
    model = CardiorespiratoryModel(float(dt_us)*1e-6)
    signature = physical_signature()
    if resume:
        previous = read_json(out/'checkpoint.json')
        protocol = read_json(out/'protocol.json')
        if previous['heart_backend'] != 'Arts2024_python_source':
            raise ValueError('只能续算Arts2024源码检查点，不能导入旧2409激活状态')
        if protocol['signature'] != signature or protocol['dt_s'] != model.dt:
            raise ValueError('续算参数、方程或步长已改变')
        state = np.asarray(previous['state'])
        completed = previous['completed_beats']
        history = [read_json(out/f'beat_{i:04d}.json') for i in range(1, completed+1)]
    else:
        out.mkdir(parents=True, exist_ok=False)
        state = model.initial_state()
        completed = 0
        history = []
        protocol = dict(heart_backend='Arts2024_python_source', dt_s=model.dt,
            period_s=model.period, physical_states=44, bookkeeping_states=1, signature=signature,
            source_commit='d8bebc1c9dc99031abe5412e09f1af9322aa276c',
            initial_total_blood_volume_ml=float(state[:16].sum()+1e6*state[16:20].sum()),
            initial_air_volume_L=float(state[38:42].sum()),
            initialization=load_initial()['initial_status'],
            numerical_method='OdeCA二阶更新的物理状态形式；原MATLAB使用log/asinh状态坐标',
            scientific_scope='Arts心脏接入原16池和自主呼吸；无肾/体液控制，非完整MATLAB循环复现')
        save_json(out/'protocol.json', protocol)
        save_json(out/'starting_state.json', dict(state=state.tolist(), heart_backend='Arts2024_python_source'))
    for beat in range(completed+1, completed+beats+1):
        time, states = odeca_beat(model, state)
        evaluated = [model.evaluate(float(t), x) for t, x in zip(time, states)]
        cardiac = [row[1] for row in evaluated]
        ppl = np.array([row[2].values['ppl_mmhg'] for row in evaluated])
        pressure = np.array([row[3] for row in evaluated])
        cv = np.array([row['volume_ml'] for row in cardiac])
        cp = np.array([row['pressure_mmhg'] for row in cardiac])
        flow = np.array([row['flow_ml_s'] for row in cardiac])
        total = states[:, :16].sum(axis=1)+cv.sum(axis=1)
        blood_error = float(np.max(abs(total-protocol['initial_total_blood_volume_ml'])))
        air_error = float(np.max(abs(states[:, 38:42].sum(axis=1)-protocol['initial_air_volume_L']-states[:, 44])))
        if blood_error > 1e-6 or air_error > 1e-8:
            raise ValueError(f'源码心肺守恒超差：血量{blood_error:g}mL，气量{air_error:g}L')
        absolute_time = (beat-1)*model.period+time
        temporary = out/f'beat_{beat:04d}.tmp.npz'
        np.savez_compressed(temporary, time=absolute_time, vessels=states[:, :16],
            vascular_pressure=pressure, cardiac_volume=cv, cardiac_pressure=cp, flow=flow,
            gas=states[:, 38:44], ppl=ppl, blood_volume=total,
            Xb=np.array([row['Xb'] for row in cardiac]), Lsi=np.array([row['Lsi'] for row in cardiac]),
            Ca=np.array([row['Ca'] for row in cardiac]),
            sarcomere_length=np.array([row['sarcomere_length'] for row in cardiac]),
            wall_tension=np.array([row['wall_tension_N_m'] for row in cardiac]),
            pericardial_pressure=np.array([row['pericardial_pressure_mmhg'] for row in cardiac]))
        temporary.replace(out/f'beat_{beat:04d}.npz')
        co = np.trapezoid(flow[:, [2, 3]], time, axis=0)/model.period*.06
        row = dict(beat=beat, blood_volume_error_ml=blood_error, air_volume_error_L=air_error,
                   LV_RV_CO_L_min=co.tolist(), MAP_mmhg=float(np.trapezoid(pressure[:, 0], time)/model.period),
                   mean_RAP_mmhg=float(np.trapezoid(cp[:, 0], time)/model.period),
                   min_cardiac_volume_ml=float(cv.min()), max_Xb=float(states[:, 22:27].max()))
        save_json(out/f'beat_{beat:04d}.json', row)
        history.append(row)
        state = states[-1].copy()
        checkpoint = dict(heart_backend='Arts2024_python_source', completed_beats=beat,
                          time_s=beat*model.period, state=state.tolist())
        save_json(out/'checkpoint.json', checkpoint)
        summary = dict(heart_backend='Arts2024_python_source', beats=beat, end_time_s=beat*model.period,
            dt_s=model.dt, physical_states=44, max_blood_volume_error_ml=max(x['blood_volume_error_ml'] for x in history),
            max_air_volume_error_L=max(x['air_volume_error_L'] for x in history), last_beat=row,
            circadapt_module_loaded='circadapt' in sys.modules, dll_required=False, matlab_required=False,
            formal_steady_reference=False, clinical_validation=False,
            description='Arts2024源码心脏直接参与联合积分；未声称完整MATLAB循环或2409逐点等价')
        save_json(out/'summary.json', summary)
        save_json(out/'beats.json', history)
        print(f'Arts2024源码第{beat}搏完成：血量残差{blood_error:.3g}mL，气量残差{air_error:.3g}L', flush=True)
    export_csv(out)
    return summary


def export_csv(out):
    names = ['time_s', 'P_RA_mmHg', 'P_LA_mmHg', 'P_LV_mmHg', 'P_RV_mmHg',
             'V_RA_mL', 'V_LA_mL', 'V_LV_mL', 'V_RV_mL', 'Q_TV_RA_mL_s', 'Q_PV_LA_mL_s',
             'Q_LV_SA_mL_s', 'Q_RV_PA_mL_s', 'Q_RA_RV_mL_s', 'Q_LA_LV_mL_s',
             'Ppl_mmHg', 'V_alveolar_L', 'V_blood_mL']
    completed = read_json(out/'checkpoint.json')['completed_beats']
    with (out/'waveforms.csv').open('w', newline='', encoding='utf-8-sig') as stream:
        writer = csv.writer(stream)
        writer.writerow(names)
        for beat in range(1, completed+1):
            with np.load(out/f'beat_{beat:04d}.npz', allow_pickle=False) as d:
                values = np.column_stack((d['time'], d['cardiac_pressure'], d['cardiac_volume'], d['flow'],
                                          d['ppl'], d['gas'][:, 3], d['blood_volume']))
                writer.writerows(values[int(beat > 1):])
