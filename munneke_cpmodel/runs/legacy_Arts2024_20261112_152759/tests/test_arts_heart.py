"""Arts2024直算：材料/几何对照、节点守恒和物理状态边界。"""
import importlib.util
import json
from pathlib import Path
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


class ArtsHeartTests(unittest.TestCase):
    def test_arts2024_direct_kernel_exists(self):
        # 能捕获：遗漏直算内核、仍只暴露旧DLL桥接。
        self.assertIsNotNone(importlib.util.find_spec('cpmodel.heart'))

    def test_initial_state_and_flux_conservation(self):
        from cpmodel.heart import ArtsHeart
        heart = ArtsHeart()
        state = heart.initial_state([50., 60., 120., 130.])
        np.testing.assert_allclose(state[:4], [50e-6, 60e-6, 120e-6, 130e-6])
        self.assertEqual(state.shape, (22,))
        state[16:] = [30e-6, 40e-6, 50e-6, 60e-6, 70e-6, 80e-6]
        result = heart.evaluate(.1, state, [5., 8., 80., 15.], -3., 50e-6)
        np.testing.assert_allclose(result['derivative'][:4], [-40e-6, -40e-6, 30e-6, 10e-6], atol=1e-19)
        self.assertAlmostEqual(sum(result['derivative'][:4]), -40e-6, places=15)
        self.assertTrue(np.isfinite(result['derivative']).all())
        np.testing.assert_allclose((result['pressure_mmhg']-result['source_pressure_mmhg'])*133.322368,
            result['source_impedance_pa_s_m3']*result['derivative'][:4], atol=3e-13)
        # 各端口只进出一次；包括逆流时也须精确守恒。
        for q in [[-30., 40., -50., 60., -70., 80.], [0., 0., 0., 0., 0., 0.]]:
            state[16:] = np.asarray(q)*1e-6
            value = heart.evaluate(.1, state, [5., 8., 80., 15.], -3., 50e-6)
            self.assertAlmostEqual(sum(value['derivative'][:4])*1e6, q[0]+q[1]-q[2]-q[3], places=12)

    def test_pleural_pressure_is_added_once_and_evaluation_has_no_history(self):
        from cpmodel.heart import ArtsHeart
        heart = ArtsHeart()
        state = heart.initial_state()
        first = heart.evaluate(.2, state, [5., 8., 80., 15.], -3., 50e-6)
        second = heart.evaluate(.2, state, [5., 8., 80., 15.], 2., 50e-6)
        np.testing.assert_allclose(second['pressure_mmhg']-first['pressure_mmhg'], [5.]*4, atol=1e-13)
        repeated = heart.evaluate(.2, state, [5., 8., 80., 15.], -3., 50e-6)
        np.testing.assert_array_equal(first['derivative'], repeated['derivative'])

    def test_invalid_physical_states_raise(self):
        from cpmodel.heart import ArtsHeart
        heart = ArtsHeart()
        for index, value in [(0, -1e-6), (5, 0.), (6, -.1), (11, 0.)]:
            state = heart.initial_state()
            state[index] = value
            with self.assertRaises(ValueError):
                heart.evaluate(.1, state, [5., 8., 80., 15.], -3., 50e-6)

    def test_spherical_cap_inverse_is_odd_and_satisfies_volume(self):
        from cpmodel.heart import cap_height
        # 能捕获：TriSeg归一化三倍因子丢失或负V立方根溢出/抵消。
        np.testing.assert_allclose(cap_height(np.array([-2/3, 0., 2/3])), [-1., 0., 1.], atol=2e-15)
        value = cap_height(np.array([-1e12, 1e12]))
        np.testing.assert_allclose((value**3+3*value)/6, [-1e12, 1e12], rtol=3e-14)

    def test_original_matlab_reference(self):
        # 能捕获：漏ApDead、Chamber屈曲阻抗、TriSeg单次修正及SarcDot次序错误。
        from cpmodel.heart import (ArtsHeart, sarc_sf, wall_linear, chamber_geometry,
                                   triseg_geometry, sarc_dot, valve_derivative, PROX, DIST)
        fixture = ROOT/'tests/fixtures/arts2024_reference.json'
        self.assertTrue(fixture.exists(), '需要独立原始MATLAB参考')
        reference = json.loads(fixture.read_text(encoding='utf-8'))
        heart = ArtsHeart()
        self.assertGreaterEqual(len(reference['cases']), 5)
        for case in reference['cases']:
            with self.subTest(case=case['name']):
                inp = case['input']
                xb, lsi = np.asarray(inp['Xb']), np.asarray(inp['Lsi'])
                volume = np.asarray(inp['chamber_volume_m3'])
                material = wall_linear(heart.patch, heart.ap_dead, xb, lsi)
                sf, stiffness = sarc_sf(heart.patch, xb, lsi)
                def compare(actual, expected, field):
                    np.testing.assert_allclose(actual, expected, rtol=3e-10, atol=3e-12,
                                               err_msg=case['name']+':'+field)
                compare(sf, case['sarcsf']['Sf'], 'SarcSf.Sf')
                compare(stiffness, case['sarcsf']['DSfDEf'], 'SarcSf.DSfDEf')
                for field in ['Aw0', 'DADT']:
                    compare(material[field], case['linear_wall'][field], 'Wall.'+field)
                compare(material['Ap0'], case['linear_patch']['Ap0'], 'Patch.Ap0')
                chamber = chamber_geometry(volume[[1, 0]], heart.patch['VWall'][:2],
                    material['Aw0'][:2], material['DADT'][:2], heart.rho, heart.p0)
                for field in ['A', 'Z', 'pTrans']:
                    compare(chamber[field], case['chamber'][field], 'Chamber.'+field)
                tri = triseg_geometry(volume[2], volume[3], inp['triseg_volume_m3'],
                    inp['junction_radius_m'], heart.patch['VWall'][2:], material['Aw0'][2:],
                    material['DADT'][2:], heart.rho, heart.p0, inp['dt_s'])
                for field in ['VDot', 'YDot', 'VS', 'YS']:
                    compare(tri[field], case['triseg'][field], 'TriSeg.'+field)
                for field, actual in [('AL', tri['A'][0]), ('AR', tri['A'][1]),
                    ('ZL', tri['Z'][0]), ('ZR', tri['Z'][1]),
                    ('pTransL', tri['pTrans'][0]), ('pTransR', tri['pTrans'][1])]:
                    compare(actual, case['triseg'][field], 'TriSeg.'+field)
                for field in ['T', 'Aw', 'Cm']:
                    compare(np.r_[chamber[field], tri[field]], case['wall'][field], 'Wall.'+field)
                sarc = sarc_dot(heart.patch, material, np.r_[chamber['T'], tri['T']], xb,
                    lsi, inp['t_s'], np.asarray(inp['tDep']), heart.period_s, heart.period_ref_s, inp['dt_s'])
                for field in ['XbDot', 'LsiDot', 'Ca', 'Ls', 'Sf', 'Ef', 'Ap']:
                    compare(sarc[field], case['sarc'][field], 'SarcDot.'+field)
                peri = ((volume.sum()+heart.patch['VWall'].sum())/heart.parameters['bag']['VRef'])**heart.parameters['bag']['k']*heart.parameters['bag']['pAdapt']
                compare(peri, case['bag']['pTrans'][0], 'Pericardium')
                valve = case['valve']
                pressure = np.empty(8)
                area = np.empty(8)
                for current, source in [(PROX, valve['input_node_prox']), (DIST, valve['input_node_dist'])]:
                    source = np.asarray(source)-1
                    pressure[current] = np.asarray(valve['input_node_p_pa'])[source]
                    area[current] = np.asarray(valve['input_node_area_m2'])[source]
                qdot = valve_derivative(np.asarray(valve['input_q_m3_s']), pressure, area,
                    heart.valve['AOpen'], heart.valve['ALeak'], heart.valve['Len'], heart.rho, inp['dt_s'])
                compare(qdot, valve['qDot_m3_s2'], 'ValveqDot')


if __name__ == '__main__':
    unittest.main()
