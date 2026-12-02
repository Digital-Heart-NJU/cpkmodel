"""联合心肺的范围、状态接口和收支；不将短程运行当作生理标定。"""
from pathlib import Path
import json
import sys
import numpy as np
import pytest

from cpmodel.model import CardiorespiratoryModel, physical_signature, simulate


def test_default_is_twenty_patch_munneke_without_external_runtime():
    model=CardiorespiratoryModel(50e-6)
    assert type(model.heart).__name__=='MunnekeHeart'
    assert model.heart.patch_count==20 and model.heart.state_size==52
    assert model.initial_state().shape==(75,)
    assert 'circadapt' not in sys.modules
    assert model.heart.parameters['reduction']['coronary_network'] is False
    assert model.heart.parameters['reduction']['coronary_supply_demand'] is False


def test_joint_derivative_preserves_blood_and_uses_source_cavity_pressure():
    model=CardiorespiratoryModel(50e-6)
    state=model.initial_state()
    assert state.shape==(75,)
    derivative,cardiac,respiration,pressure=model.evaluate(0.,state)
    assert derivative.shape==state.shape and np.isfinite(derivative).all()
    assert abs(derivative[:16].sum()+1e6*derivative[16:20].sum())<1e-8
    assert cardiac['C'].shape==(20,) and cardiac['Lsi'].shape==(20,)
    np.testing.assert_allclose(cardiac['pressure_mmhg'],cardiac['source_pressure_mmhg'])
    assert 'Xb' not in cardiac and 'Ca' not in cardiac
    assert len(state[model.respiratory_slice])==6


def test_signature_includes_new_parameters():
    assert 'data/munneke_parameters.json' in physical_signature()
    assert 'data/arts2024_parameters.json' not in physical_signature()


def test_signature_covers_all_numerical_dependencies():
    signature=physical_signature()
    for name in ('cpmodel/circulation/model.py','cpmodel/circulation/parameters.py',
                 'cpmodel/respiratory/parameters.py','cpmodel/respiratory/boundary.py','cpmodel/settings.py'):
        assert name in signature


def test_old_backend_checkpoint_is_rejected_before_loading_states(tmp_path):
    out=tmp_path/'old';out.mkdir()
    (out/'checkpoint.json').write_text(json.dumps({'heart_backend':'Arts2024_python_source','state':[0.]*45}),encoding='utf-8')
    (out/'protocol.json').write_text('{}',encoding='utf-8')
    with pytest.raises(ValueError,match='Munneke'):
        simulate(out,beats=1,dt_us=50,resume=True)


def test_resume_is_identical_and_output_states_have_classic_names(tmp_path):
    split=tmp_path/'split';whole=tmp_path/'whole'
    first=simulate(split,beats=1,dt_us=50)
    assert first['heart_backend']=='Munneke2023_python_source'
    assert first['physical_states']==74
    assert first['patch_count']==20
    assert first['max_blood_volume_error_ml']<1e-6
    simulate(split,beats=1,dt_us=50,resume=True)
    simulate(whole,beats=2,dt_us=50)
    a=json.loads((split/'checkpoint.json').read_text(encoding='utf-8'))
    b=json.loads((whole/'checkpoint.json').read_text(encoding='utf-8'))
    np.testing.assert_array_equal(a['state'],b['state'])
    with np.load(split/'beat_0002.npz') as z:
        assert z['C'].shape[1]==20 and z['Lsi'].shape[1]==20
        assert 'Xb' not in z and 'Ca' not in z
        assert z['cardiac_pressure'].shape[1]==4
        assert z['node_pressure'].shape[1]==4
