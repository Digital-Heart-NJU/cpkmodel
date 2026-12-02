"""原非冠脉网络：物理守恒、传播历史及独立MATLAB参考。"""
from pathlib import Path
import json
import copy
import unittest

import numpy as np

from cpmodel.original_circulation import OriginalCirculation, waterfall_drop, tube_mechanics, NUMBA_AVAILABLE


class OriginalCirculationTests(unittest.TestCase):
    def setUp(self):
        self.network = OriginalCirculation()

    def evaluate(self, time=.123, **kwargs):
        return self.network.evaluate(time, self.network.initial_state(),
            np.array([600., 1000., 1500., 800.]), np.full(4, 1e8),
            np.full(4, .001), np.array([50., 60., 80., 75., 45., 55.])*1e-6,
            self.network.valve_area, **kwargs)

    def test_frozen_closed_network_conserves_blood(self):
        result = self.evaluate()
        self.assertEqual(result['node_pressure'].shape, (16,))
        self.assertEqual(result['vessel_derivative'].shape, (18,))
        self.assertLess(abs(result['vessel_derivative'].sum()+result['heart_vdot'].sum()), 2e-17)
        self.assertTrue(np.isfinite(result['node_pressure']).all())
        self.assertTrue(np.all(result['tube']['Att'] > 0))
        self.assertTrue(np.all(result['tube']['cR'] > .5))

    def test_readonly_evaluation_and_explicit_current_next_update(self):
        initial = self.network.export_delay_state()
        result = self.evaluate()
        for name in self.network.history_fields:
            np.testing.assert_array_equal(initial[name], self.network.export_delay_state()[name])
        time = .123
        self.network.update_delay(time, result)
        state = self.network.export_delay_state()
        slot = int(np.floor(time/self.network.dt+.5))
        for name in self.network.history_fields:
            np.testing.assert_array_equal(state[name][slot], state[name][slot+1])
        self.assertFalse(np.array_equal(initial['TauL'], state['TauL']))
        self.network.restore_delay_state(initial)
        np.testing.assert_array_equal(self.evaluate()['node_pressure'], result['node_pressure'])

    def test_delay_wave_reaches_opposite_end_and_is_attenuated(self):
        # 历史脉冲通过真正延迟传播；不会退化为当前端点电阻。
        time = .3
        result = self.evaluate(time)
        before = self.network.export_delay_state()
        self.network.update_delay(time, result)
        base = self.network.export_delay_state()
        self.network.restore_delay_state(before)
        pulse = self.network.export_delay_state()
        pulse['pL'] += 100.
        self.network.restore_delay_state(pulse)
        self.network.update_delay(time, result)
        changed = self.network.export_delay_state()
        slot = int(np.floor(time/self.network.dt+.5))
        expected = 100*np.exp(-changed['TauL']*result['tube']['Att'])/np.sqrt(result['tube']['ZR'])
        np.testing.assert_allclose(changed['uP'][slot]-base['uP'][slot], expected, rtol=2e-12)

    def test_waterfall_only_in_outflow_and_pleural_coverage(self):
        self.assertGreater(waterfall_drop(np.array([-10.]), np.array([0.]),
            np.array([10.]), np.array([1.]), np.array([2.]))[0], 0)
        self.assertEqual(waterfall_drop(np.array([-10.]), np.array([0.]),
            np.array([-20.]), np.array([1.]), np.array([2.]))[0], 0)
        first, shifted = self.evaluate(), self.evaluate(ppl=300.)
        expected = np.zeros(14)
        expected[self.network.thorax_cavities] = 300.
        # 心腔外压由心脏模块负责，网络只加前十血管腔。
        np.testing.assert_allclose((shifted['cavity_pressure']-first['cavity_pressure'])[:10], expected[:10], atol=1e-11)

    def test_negative_physical_volume_is_rejected(self):
        volume = self.network.initial_state()
        volume[0] = -1e-9
        with self.assertRaises(ValueError):
            self.network.evaluate(0., volume, np.ones(4), np.ones(4),
                np.ones(4), np.ones(6), self.network.valve_area)

    def test_reference_geometry_updates_both_kernels_and_preserves_other_physics(self):
        slow, fast = OriginalCirculation(use_numba=False), OriginalCirculation(use_numba=True)
        geometry = slow.export_reference_geometry()
        geometry['av_p0'] *= np.array([[1.1]*5, [.95]*5])
        geometry['av_a0'] *= np.array([[1.05]*5, [1.2]*5])
        geometry['tube_p0'] *= np.linspace(.9, 1.1, 8)
        geometry['tube_a0'] *= np.linspace(.95, 1.15, 8)
        av_before = {name: value.copy() for name, value in slow.av.items()}
        tube_before = {name: value.copy() for name, value in slow.tb.items()}
        history = slow.export_delay_state()
        inputs = (.123, slow.initial_state(), np.array([600., 1000., 1500., 800.]),
                  np.full(4, 1e8), np.full(4, .001), np.full(6, 50e-6))
        before = slow.evaluate(*inputs)
        for network in (slow, fast):
            network.set_reference_geometry(**geometry)
            np.testing.assert_array_equal(network._av_coefficients[1:3], geometry['av_p0'])
            np.testing.assert_array_equal(network._av_coefficients[3:5], geometry['av_a0'])
            np.testing.assert_array_equal(network._tube_coefficients[1], geometry['tube_p0'])
            np.testing.assert_array_equal(network._tube_coefficients[2], geometry['tube_a0'])
            for name in av_before.keys()-{'p0', 'A0'}:
                np.testing.assert_array_equal(network.av[name], av_before[name])
            for name in tube_before.keys()-{'p0', 'A0'}:
                np.testing.assert_array_equal(network.tb[name], tube_before[name])
            for name in (*network.history_fields, 'TauL', 'TauR'):
                np.testing.assert_array_equal(getattr(network, name), history[name])
        updated_slow, updated_fast = slow.evaluate(*inputs), fast.evaluate(*inputs)
        self.assertGreater(np.max(abs(updated_slow['vessel_pressure']-before['vessel_pressure'])), 1.)
        self.assertGreater(np.max(abs(updated_slow['artven_flow']-before['artven_flow'])), 1e-9)
        for name in ('node_pressure', 'vessel_derivative', 'heart_vdot', 'valve_dp', 'vessel_pressure', 'artven_flow'):
            np.testing.assert_allclose(updated_fast[name], updated_slow[name], rtol=3e-10, atol=3e-12)
        exported = slow.export_reference_geometry()
        self.assertEqual(set(exported), {'av_p0', 'av_a0', 'tube_p0', 'tube_a0'})
        for name in geometry:
            np.testing.assert_array_equal(exported[name], geometry[name])
            exported[name][:] *= 2
        np.testing.assert_array_equal(slow.av['A0'], geometry['av_a0'])
        geometry['tube_a0'][:] *= 2
        self.assertFalse(np.array_equal(slow.tb['A0'], geometry['tube_a0']))

    def test_invalid_reference_geometry_is_rejected_before_any_mutation(self):
        geometry = self.network.export_reference_geometry()
        av_coefficients = self.network._av_coefficients.copy()
        tube_coefficients = self.network._tube_coefficients.copy()
        for name in geometry:
            for invalid in (np.ones(1), np.zeros_like(geometry[name]),
                            -np.ones_like(geometry[name]), np.full_like(geometry[name], np.nan),
                            np.full_like(geometry[name], np.inf)):
                proposed = {key: value*1.1 for key, value in geometry.items()}
                proposed[name] = invalid
                with self.subTest(field=name, invalid=invalid), self.assertRaises(ValueError):
                    self.network.set_reference_geometry(**proposed)
                for key, value in self.network.export_reference_geometry().items():
                    np.testing.assert_array_equal(value, geometry[key])
                np.testing.assert_array_equal(self.network._av_coefficients, av_coefficients)
                np.testing.assert_array_equal(self.network._tube_coefficients, tube_coefficients)

    def test_checkpoint_resamples_for_half_step_and_retains_delays(self):
        result = self.evaluate()
        self.network.update_delay(.123, result)
        saved = self.network.export_delay_state()
        half = OriginalCirculation(dt=.00025)
        half.restore_delay_state(saved)
        for name in self.network.history_fields:
            np.testing.assert_array_equal(getattr(half, name)[::2], saved[name])
        np.testing.assert_array_equal(half.TauL, saved['TauL'])
        np.testing.assert_array_equal(half.TauR, saved['TauR'])
        self.assertEqual(half.dt, .00025)
        half.start_beat()
        for name in self.network.history_fields:
            np.testing.assert_array_equal(getattr(half, name)[::2], saved[name])

    def test_explicit_pressure_control_accounts_for_volume_source(self):
        result = self.evaluate(facp_control=1.02)
        actual = result['vessel_derivative'].sum()+result['heart_vdot'].sum()
        self.assertAlmostEqual(actual, result['facp_volume_source'], delta=2e-17)
        self.assertLess(actual, 0.)

    def test_tiny_heart_impedance_uses_stable_equivalent_conservation(self):
        # 强屈曲产生极小Z，原(pNode-pCavity)/Z把压力末位误差放大为巨大流量。
        # 稳定式只重排同一节点平衡，不改变任何物理压力或连接流。
        q = np.array([50., 60., 80., 75., 45., 55.])*1e-6
        expected_heart = np.array([q[0]-q[4], q[1]-q[5], q[5]-q[2], q[4]-q[3]])
        results = []
        for accelerated in (False, True):
            network = OriginalCirculation(use_numba=accelerated)
            result = network.evaluate(.123, network.initial_state(),
                np.array([600.123, 1000.456, 1500.789, 800.321]),
                np.array([1e-16, 3e-16, 9e-17, 2e-16]), np.full(4, .001), q)
            np.testing.assert_allclose(result['heart_vdot'], expected_heart, rtol=0., atol=1e-20)
            self.assertLess(abs(result['vessel_derivative'].sum()+result['heart_vdot'].sum()), 2e-17)
            self.assertGreater(np.max(abs(result['source_cavity_vdot'][10:]-expected_heart)), 1e-6)
            results.append(result)
        np.testing.assert_allclose(results[0]['vessel_derivative'], results[1]['vessel_derivative'], rtol=3e-10, atol=3e-18)
        np.testing.assert_array_equal(results[0]['heart_vdot'], results[1]['heart_vdot'])

    def test_wave_pressure_modes_are_identical_at_zero_external_pressure(self):
        native = OriginalCirculation(wave_pressure_mode='native_absolute')
        trans = OriginalCirculation(wave_pressure_mode='transmural')
        inputs = (native.initial_state(), np.full(4, 1000.), np.full(4, 1e8),
                  np.full(4, .001), np.full(6, 50e-6))
        for time in native.history_time[:500]:
            rn, rt = native.evaluate(time, *inputs), trans.evaluate(time, *inputs)
            np.testing.assert_array_equal(rn['node_pressure'], rt['node_pressure'])
            native.update_delay(time, rn)
            trans.update_delay(time, rt)
        for field in (*native.history_fields, 'TauL', 'TauR'):
            np.testing.assert_array_equal(getattr(native, field), getattr(trans, field))
        self.assertEqual(trans.export_delay_state()['wave_pressure_mode'], 'transmural')
        with self.assertRaises(ValueError):
            trans.restore_delay_state(native.export_delay_state())

    def test_transmural_history_is_invariant_to_uniform_pressure_offset(self):
        parameters = copy.deepcopy(self.network.parameters)
        parameters['Thorax']['cavity_indices0'] = list(range(14))
        parameters['Thorax']['tube_indices0'] = list(range(8))
        for accelerated in (False, True):
            baseline = OriginalCirculation(parameters, use_numba=accelerated, wave_pressure_mode='transmural')
            shifted = OriginalCirculation(parameters, use_numba=accelerated, wave_pressure_mode='transmural')
            p = np.array([600., 1000., 1500., 800.])
            inputs = (np.full(4, 1e8), np.full(4, .001), np.full(6, 50e-6))
            external = -4*133.322
            for time in baseline.history_time[:500]:
                rb = baseline.evaluate(time, baseline.initial_state(), p, *inputs)
                rs = shifted.evaluate(time, shifted.initial_state(), p+external, *inputs, ppl=external)
                np.testing.assert_allclose(rs['node_pressure']-rb['node_pressure'], external, rtol=0., atol=2e-10)
                np.testing.assert_allclose(rs['vessel_derivative'], rb['vessel_derivative'], rtol=3e-9, atol=3e-15)
                baseline.update_delay(time, rb)
                shifted.update_delay(time, rs)
            for field in (*baseline.history_fields, 'TauL', 'TauR'):
                np.testing.assert_allclose(getattr(baseline, field), getattr(shifted, field), rtol=3e-9, atol=3e-10)

    def test_fixed_negative_external_pressure_does_not_accumulate_in_delay_lines(self):
        # 隔离Tube压力基准测试：固定容积，零端流，边界跟随源压；并非生理运行。
        # 若绝对外压进入历史，AoBrAr会按1/(1-exp(-Tau*Att))重复放大该偏置。
        for accelerated in (False, True):
            network = OriginalCirculation(use_numba=accelerated, wave_pressure_mode='transmural')
            tb, zero = network.tb, np.zeros(8)
            initial = tube_mechanics(network.initial_state()[10:], tb['Len'], tb['p0'],
                tb['A0'], tb['AWall'], tb['k'], network.rho, network.viscosity,
                network.frequency, zero, zero, zero)
            pressure, impedance = initial['pTrans'], initial['ZR']
            network.q[:] = 0.
            network.pL[:], network.pR[:] = pressure, pressure
            network.uP[:], network.uD[:] = pressure/np.sqrt(impedance), pressure/np.sqrt(impedance)
            network.TauL[:], network.TauR[:] = tb['Len']/initial['cL'], tb['Len']/initial['cR']
            keys = ('pTrans', 'A', 'ZR', 'ZL', 'cR', 'cL', 'Att', 'pSProx', 'pSDist', 'p', 'qProx', 'qDist', 'VDot')
            matrix = np.zeros((13, 8))
            for j, key in enumerate(keys[:7]):
                matrix[j] = initial[key]
            tube = {key: matrix[j] for j, key in enumerate(keys)}
            result = {'tube': tube, '_tube_core': matrix}
            external = -4*133.322
            for beat in range(3):
                if beat:
                    network.start_beat()
                for time in network.history_time:
                    slot = network._slot(time)
                    matrix[7] = network.uP[slot]*np.sqrt(impedance)+external
                    matrix[8] = network.uD[slot]*np.sqrt(impedance)+external
                    matrix[9] = pressure+external
                    np.testing.assert_allclose(matrix[7]-pressure, external, rtol=0., atol=2e-9)
                    np.testing.assert_allclose(matrix[8]-pressure, external, rtol=0., atol=2e-9)
                    network.update_delay(time, result)
            np.testing.assert_allclose(network.pL, np.broadcast_to(pressure, network.pL.shape), rtol=0., atol=2e-9)

    def test_independent_original_matlab_network_and_delay_reference(self):
        fixture = Path(__file__).parent/'fixtures'/'original_network_reference.json'
        reference = json.loads(fixture.read_text(encoding='utf-8'))
        self.assertEqual(len(reference['cases']), 4)
        for case in reference['cases']:
            # 隔离网络，直接采用原生MATLAB固定心腔端口；不依赖心肌实现。
            x, expected = case['input'], case['expected']
            network = OriginalCirculation(dt=self.network.parameters['General']['dt'])
            ext = x['external_pressure']
            result = network.evaluate(x['t'], np.r_[x['cavity_V'][:10], x['tube_V']],
                np.asarray(x['heart_pTrans'])+ext, x['heart_Z'], x['heart_A'],
                x['valve_q'], ppl=ext,
                facp_control=x.get('FacpControl', network.parameters['General']['FacpControl']))
            quantities = {'artven_pTrans': result['artven']['pTrans'],
                'artven_Z': result['artven']['Z'], 'artven_A': result['artven']['A'],
                'pNode': result['node_pressure'], 'ANode': result['node_area'],
                'YNode': result['node_conductance'], 'qNode': result['node_source_flow'],
                'qAV': result['qAv'], 'qProx': result['tube']['qProx'],
                'qDist': result['tube']['qDist'],
                'cavity_VDot': np.r_[result['vessel_derivative'][:10], result['heart_vdot']],
                'tube_VDot': result['vessel_derivative'][10:]}
            for key, value in quantities.items():
                with self.subTest(time=x['t'], field=key):
                    # 细小净流量受压力相减消减影响，仍限制绝对SI误差。
                    np.testing.assert_allclose(value, expected[key], rtol=3e-10, atol=3e-14)
            np.testing.assert_allclose(result['source_cavity_vdot'], expected['cavity_VDot'], rtol=3e-10, atol=3e-14)
            for key, value in expected['tube'].items():
                actual = result['tube'][key].copy()
                if key in ('pSProx', 'pSDist'):
                    actual[network.thorax_tubes] -= ext
                with self.subTest(time=x['t'], field='tube.'+key):
                    np.testing.assert_allclose(actual, value, rtol=3e-10, atol=3e-12)
            network.update_delay(x['t'], result)
            saved = network.export_delay_state()
            for key, value in expected['delay'].items():
                if key == 'rows0':
                    continue
                actual = saved[key] if key.startswith('Tau') else saved[key][expected['delay']['rows0']]
                with self.subTest(time=x['t'], field='delay.'+key):
                    np.testing.assert_allclose(actual, value, rtol=3e-10, atol=3e-12)

    @unittest.skipUnless(NUMBA_AVAILABLE, 'Numba未安装时采用可读NumPy内核')
    def test_numba_matches_numpy_across_beats_and_checkpoint(self):
        # 覆盖连续写入、端点双写、下一搏历史沿用及checkpoint恢复；不是仅点值比较。
        slow = OriginalCirculation(use_numba=False)
        fast = OriginalCirculation(use_numba=True)
        base = fast.initial_state()
        z, a = np.full(4, 1e8), np.full(4, .001)
        for beat in range(2):
            if beat:
                slow.start_beat()
                fast.start_beat()
                # 同步恢复后还要继续推进，避免只验证静态数组形状。
                slow.restore_delay_state(slow.export_delay_state())
                fast.restore_delay_state(fast.export_delay_state())
            for step, time in enumerate(fast.history_time):
                phase = 2*np.pi*time/fast.period_s
                volume = base*(1+.05*np.sin(phase+np.arange(18)))
                pressure = 1000.+600*np.sin(phase+np.arange(4))
                q = 50e-6*(1+.2*np.sin(phase+np.arange(6)))
                inputs = (time, volume, pressure, z, a, q)
                result_slow = slow.evaluate(*inputs, ppl=100*np.sin(phase), facp_control=1.001)
                result_fast = fast.evaluate(*inputs, ppl=100*np.sin(phase), facp_control=1.001)
                if step % 100 == 0 or step == len(fast.history_time)-1:
                    for key in ('node_pressure', 'vessel_derivative', 'heart_vdot', 'valve_dp', 'qAv'):
                        with self.subTest(beat=beat, step=step, field=key):
                            np.testing.assert_allclose(result_fast[key], result_slow[key], rtol=3e-9, atol=3e-12)
                slow.update_delay(time, result_slow)
                fast.update_delay(time, result_fast)
            for key in (*fast.history_fields, 'TauL', 'TauR'):
                with self.subTest(beat=beat, field='history.'+key):
                    np.testing.assert_allclose(getattr(fast, key), getattr(slow, key), rtol=3e-9, atol=3e-12)


if __name__ == '__main__':
    unittest.main()
