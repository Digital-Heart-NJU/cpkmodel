"""从最近原生四腔/Valve 实现提取，计算方法保持来源版本。"""
from copy import deepcopy
from dataclasses import dataclass
import json
import numpy as np
from .native import NativeLibrary as NativeRA
from .settings import (PA, DT, PERIOD, SEED, CHAMBERS, CLOCK_TOL_S, CONNECTORS,
                       HEART, PATCHES, PORTS, WALLS)

PORT_POOLS = ('TV', 'PV', 'SA', 'PA')
PORT_SIGNS = np.array([-1., -1., 1., 1.])
ML_PER_M3 = 1e6


@dataclass
class HeartBeat:
    time: np.ndarray
    pressure: np.ndarray
    volume: np.ndarray
    flow: np.ndarray
    boundary_pressure: np.ndarray
    atrial_transmural: np.ndarray
    fiber_activation: np.ndarray
    fiber_length: np.ndarray
    pericardial_pressure: np.ndarray
    pleural_pressure: np.ndarray


class NativeHeart:
    """持有原生状态，用整搏压力曲线推进一个 0.85 s 心动周期。"""

    def __init__(self, *, pleural, native=None, dt=DT, venous_connector='valve'):
        if not np.isfinite(pleural) or not np.isfinite(dt) or dt <= 0 or not np.isclose(
            round(PERIOD/dt)*dt, PERIOD, rtol=0, atol=1e-12
        ):
            raise ValueError('胸膜压须有限，内部步长须整分 0.85 s 心动周期')
        if venous_connector not in ('valve', 'diode'):
            raise ValueError('静脉入口须使用原生 Valve 或历史 Diode')
        self.native = native if native is not None else NativeRA()
        self.pleural = pleural
        self.dt = dt
        self.venous_connector = venous_connector
        self.beats = 0
        self._knot_grid = None
        self.model = self.native.lib.CircAdapt('forward_euler', model_state=False)
        try:
            self._build()
        except BaseException:
            self.close()
            raise

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def close(self):
        if self.model is not None:
            model, self.model = self.model, None
            model._destroy_model()

    def _set(self, path, value):
        if not self.model.set('Model.' + path, float(value), float):
            raise ValueError('原生参数写入失败 ' + path)

    def _link(self, port, component):
        if not self.model.set_component(port, component):
            raise ValueError('原生组件连接失败 ' + port)

    def _build(self):
        m = self.model
        reference = json.loads(SEED.read_text(encoding='utf-8'))
        if reference['CA']['Version'] != self.native.identity['version']:
            raise ValueError('原生初态与求解库版本不符')
        source = {c['name']: c for c in reference['Model']['subcomponents']}
        for port in PORTS:
            m.add_component('NodePressure', port)
        m.add_component('Bag', 'Thorax')
        m.add_component('Bag', 'Peri', 'Thorax')
        for chamber in ('Ra', 'La'):
            m.add_component('Chamber', chamber, HEART)
        m.add_component('TriSeg', 'TriSeg', HEART)
        for wall, patch in zip(WALLS, PATCHES):
            m.add_component('Patch', patch, HEART + '.' + wall)
        ra, la, lv, rv = (HEART + '.' + c for c in CHAMBERS)
        endpoints = (('SyVen', ra), ('PuVen', la), (lv, 'SyArt'), (rv, 'PuArt'), (ra, rv), (la, lv))
        for i, (name, (upstream, downstream)) in enumerate(zip(CONNECTORS, endpoints)):
            kind = 'Diode' if i < 2 and self.venous_connector == 'diode' else 'Valve'
            m.add_component(kind, name, HEART)
            self._link(f'{HEART}.{name}.prox', upstream)
            self._link(f'{HEART}.{name}.dist', downstream)
        self._link(HEART + '.RaRv.wPapMus', HEART + '.TriSeg.wRv')
        self._link(HEART + '.LaLv.wPapMus', HEART + '.TriSeg.wLv')
        m.add_component('Timings', 'Timings')
        for wall in WALLS:
            self._link('Timings.' + wall.split('.')[-1], HEART + '.' + wall)

        skeleton = m.model_export(style='General')
        components = {c['name']: c for c in skeleton['Model']['subcomponents']}
        peri = components['Thorax']['subcomponents'][0]
        seed_peri = deepcopy(source['Peri'])
        if self.venous_connector == 'diode':
            diodes = {c['name']: c for c in peri['subcomponents'] if c['type'] == 'Diode'}
            seed_peri['subcomponents'] = [diodes.get(c['name'], c) for c in seed_peri['subcomponents']]
        else:
            components_by_name = {c['name']: c for c in seed_peri['subcomponents']}
            for name in CONNECTORS[:2]:
                inlet = components_by_name[name]
                if inlet['type'] != 'Valve' or 'q' not in inlet['state_variables']:
                    raise ValueError('官方参考初态缺少原生静脉 Valve 流量状态 ' + name)
        components['Thorax']['subcomponents'] = [seed_peri]
        components['Timings'].update(deepcopy(source['Timings']))
        skeleton['Model']['parameters']['t_cycle'] = PERIOD
        skeleton['Solver']['parameters'].update(dt=self.dt, dt_export=self.dt, store_beats=1)
        m.model_import(skeleton)
        for port in PORTS:
            params = source[port]['parameters']
            self._set(port + '.A', params['V'] / params['l'])
        self._set('Thorax.k', 0.)
        self._set('Thorax.p_ref', self.pleural * PA)
        self._set('Thorax.p', self.pleural * PA)

    def chamber_volumes(self):
        return np.array([self.model.get(f'Model.{HEART}.{c}.V', float) for c in CHAMBERS]) * ML_PER_M3

    def advance(self, knots, pressures, *, resistance_tv=None, resistance_pv=.012):
        knots, pressures = np.asarray(knots, dtype=float), np.asarray(pressures, dtype=float)
        if (knots.ndim != 1 or knots.size < 2 or knots[0] != 0 or knots[-1] != PERIOD or
            not np.all(np.diff(knots) > 0) or pressures.shape != (len(knots), 4) or
            not np.all(np.isfinite(pressures))):
            raise ValueError('需要覆盖完整心搏的有限压力节点')
        if self.venous_connector == 'diode':
            resistances = np.array([resistance_tv, resistance_pv], dtype=float)
            if not np.all(np.isfinite(resistances)) or np.any(resistances <= 0):
                raise ValueError('历史 Diode 需要正静脉阻力')
            for name, resistance in zip(CONNECTORS[:2], resistances):
                self._set(f'{HEART}.{name}.R', resistance * PA * ML_PER_M3)
        elif resistance_tv is not None or resistance_pv != .012:
            raise ValueError('官方 Valve 使用参考初态的原生参数')
        if self._knot_grid is not None and not np.array_equal(knots, self._knot_grid):
            raise ValueError('同一实例须使用固定相位节点，避免保留先前压力预设节点')
        self._knot_grid = knots.copy()
        for path, waveform in zip(PORTS, pressures.T):
            for phase, pressure in zip(knots, waveform):
                self._set(path + '.Pressure.set_time', phase)
                self._set(path + '.Pressure.set_value', pressure * PA)

        m = self.model
        m.run(1)
        t = np.asarray(m.get('Solver.t', 'double_vector'), dtype=float)
        expected = self.beats * PERIOD + np.arange(round(PERIOD/self.dt) + 1)*self.dt
        if t.shape != expected.shape or np.max(abs(t-expected)) > CLOCK_TOL_S:
            raise ValueError('原生时间网格或整搏相位不符')
        self.beats += 1

        def signals(paths, field, scale=1.):
            array = np.column_stack([m.get(f'Model.{path}.{field}', 'double_vector') for path in paths]) * scale
            if len(array) != len(t) or not np.all(np.isfinite(array)):
                raise ValueError('原生轨迹不完整或非有限 ' + field)
            return array

        chamber_paths = [HEART + '.' + c for c in CHAMBERS]
        patch_paths = [f'{HEART}.{w}.{p}' for w, p in zip(WALLS, PATCHES)]
        volume = signals(chamber_paths, 'V', ML_PER_M3)
        if np.any(volume <= 0):
            raise ValueError('原生心腔容积越界')
        return HeartBeat(t, signals(chamber_paths, 'p', 1/PA), volume,
                         signals([HEART + '.' + c for c in CONNECTORS], 'q', ML_PER_M3),
                         signals(PORTS, 'p', 1/PA), signals(chamber_paths[:2], 'p_trans', 1/PA),
                         signals(patch_paths, 'C'), signals(patch_paths, 'l_si'),
                         signals((HEART,), 'p', 1/PA)[:, 0], signals(('Thorax',), 'p', 1/PA)[:, 0])

