"""旧MAP/CO校准不应在未检验新压力目标时覆盖健康冻结参考。"""
import numpy as np
from cpmodel import validation
from cpmodel.model import CardiorespiratoryModel
from cpmodel.calibration import checkpoint

def test_legacy_validation_keeps_current_reference_by_default(tmp_path,monkeypatch):
    data=tmp_path/'data';data.mkdir();reference=data/'calibrated_reference.npz'
    reference.write_bytes(b'current-healthy-reference')
    m=CardiorespiratoryModel(.00025,use_calibrated=False)
    initial=tmp_path/'initial.npz';checkpoint(initial,m,m.initial_state())
    def fake_settle(model,state,*args,**kwargs):
        metric=dict(baroreceptor_pressure_mmhg=validation.TARGET_P,MAP_mmhg=90.,mean_PAP_mmhg=7.,
            LV_RV_CO_L_min=[5.1,5.1],artven_flow_m3_s=model.vascular.q0av.tolist(),
            max_blood_volume_error_ml=.001*(model.dt/.00025)**2)
        return state,{},metric,[]
    monkeypatch.setattr(validation,'DATA',data)
    monkeypatch.setattr(validation,'settle',fake_settle)
    monkeypatch.setattr(validation,'_assert_periods',lambda *a:None)
    monkeypatch.setattr(validation,'trajectory_difference',lambda *a:{'mock':0.})
    result=validation.validate(tmp_path/'legacy_result',initial)
    assert result['accepted'] is True
    assert reference.read_bytes()==b'current-healthy-reference'
    assert not (data/'calibrated_reference.json').exists()
