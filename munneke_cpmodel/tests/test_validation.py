"""验收必须拒绝支路失配、气量失守和过期参考。"""
import copy
import json
import numpy as np
import pytest
from cpmodel import model as runtime
from cpmodel.validation import _assert_periods


def valid_records():
    row=dict(consecutive_passes=2,pressure_target_relative_error=0.,flow_target_relative_error=0.,
        LV_RV_CO_L_min=[5.1,5.1],relative_LV_RV_output_difference=0.,max_blood_volume_error_ml=1e-10,
        max_air_volume_error_L=1e-12,max_chest_invariant_error_L=1e-12,
        minimum_blood_compartment_volume_ml=.1,artven_flow_m3_s=[1.275e-5,1.02e-5,4.845e-5,1.36e-5,8.5e-5])
    return [copy.deepcopy(row) for _ in range(3)]


def test_total_output_match_does_not_replace_regional_match():
    records=valid_records();targets=np.array(records[-1]['artven_flow_m3_s'])
    _assert_periods(records,targets)
    records[-1]['artven_flow_m3_s'][1]*=.8
    with pytest.raises(ValueError,match='ArtVen'):_assert_periods(records,targets)


@pytest.mark.parametrize('field',['max_air_volume_error_L','max_chest_invariant_error_L'])
def test_formal_validation_checks_air_and_chest_invariants(field):
    records=valid_records();targets=records[-1]['artven_flow_m3_s']
    records[-1][field]=1e-4
    with pytest.raises(ValueError,match='气量'):_assert_periods(records,targets)


def test_changed_physics_cannot_load_a_formerly_accepted_reference(tmp_path,monkeypatch):
    model=runtime.CardiorespiratoryModel(runtime.DEFAULT_DT)
    (tmp_path/'calibrated_reference.npz').write_bytes(b'unneeded-before-identity-check')
    (tmp_path/'calibrated_reference.json').write_text(json.dumps({'physics_signature':{'old':'x'}}),encoding='utf-8')
    monkeypatch.setattr(runtime,'DATA',tmp_path)
    monkeypatch.setattr(runtime,'physical_signature',lambda **kw:{'new':'y'})
    with pytest.raises(ValueError,match='身份已改变'):model.initial_state()
