"""核验原AdaptRest直径适应：独立MATLAB参考、状态隔离与显式体积跳变。"""
from pathlib import Path
from types import SimpleNamespace
import json
import unittest
import numpy as np
from cpmodel.vascular_adaptation import adapt_diameter

ROOT=Path(__file__).resolve().parents[1]
FIXTURE=ROOT/'verification/vascular_adaptation/matlab_reference.json'

class VascularDiameterAdaptationTests(unittest.TestCase):
    def setUp(self):
        self.fixture=json.loads(FIXTURE.read_text(encoding='utf-8'))
        source=json.loads((ROOT/'data/original_circulation.json').read_text(encoding='utf-8'))
        self.model=SimpleNamespace(vascular=SimpleNamespace(
            av={k:np.asarray(source['ArtVen'][k],dtype=float) for k in ('Len','p0','A0','AWall','k')},
            tb={k:np.asarray(source['Tube'][k],dtype=float) for k in ('p0','A0','AWall','k')},rho=source['General']['RhoB']))

    def inputs(self,case):
        source=case['input'];n=len(source['av_V']);states=np.zeros((n,77))
        states[:,:10]=source['av_V'];states[:,10:18]=source['tube_V']
        data=dict(states=states,artven_flow=np.asarray(source['av_q'])*1e6,
                  tube_q_prox=source['tube_q_prox'],tube_q_dist=source['tube_q_dist'],
                  tube_area=source['tube_area'],tube_ptrans=source['tube_ptrans'],
                  tube_impedance=source['tube_impedance'])
        end=np.r_[states[-1,:18],np.arange(59,dtype=float)+100]
        return end,data

    def test_original_matlab_diameter_functions_match(self):
        for case in self.fixture['cases']:
            with self.subTest(case=case['name']):
                state,data=self.inputs(case);before=state.copy()
                original={kind:{k:v.copy() for k,v in getattr(self.model.vascular,kind).items()} for kind in ('av','tb')}
                updated,diagnostic=adapt_diameter(self.model,state,data)
                expected=case['expected']
                np.testing.assert_allclose(updated[:18],expected['vessel_V'],rtol=3e-13,atol=2e-19)
                np.testing.assert_array_equal(updated[18:],state[18:])
                np.testing.assert_array_equal(state,before)
                for key in ('av_p0','av_a0','tube_p0','tube_a0'):
                    np.testing.assert_allclose(diagnostic['reference_geometry'][key],expected[key],rtol=3e-13,atol=1e-19)
                for kind in original:
                    for key in original[kind]:np.testing.assert_array_equal(getattr(self.model.vascular,kind)[key],original[kind][key])
                self.assertAlmostEqual(diagnostic['blood_volume_jump_m3'],float((updated[:18]-state[:18]).sum()),places=18)
                # 诊断可直接写入初始化审计JSON；不返回模型对象或numpy标量。
                json.dumps(diagnostic,ensure_ascii=False,allow_nan=False)

    def test_rejects_missing_or_invalid_history_instead_of_clipping(self):
        state,data=self.inputs(self.fixture['cases'][0])
        for key in ('tube_area','tube_q_prox','tube_impedance'):
            invalid=dict(data);invalid.pop(key)
            with self.subTest(missing=key),self.assertRaises(ValueError):adapt_diameter(self.model,state,invalid)
        invalid=dict(data);invalid['states']=np.asarray(data['states']).copy();invalid['states'][0,0]=0.
        with self.assertRaises(ValueError):adapt_diameter(self.model,state,invalid)
        invalid=dict(data);invalid['tube_ptrans']=np.full_like(data['tube_ptrans'],np.nan,dtype=float)
        with self.assertRaises(ValueError):adapt_diameter(self.model,state,invalid)

if __name__=='__main__':unittest.main()
