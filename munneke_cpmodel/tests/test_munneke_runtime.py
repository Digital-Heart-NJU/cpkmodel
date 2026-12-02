"""联合心肺的范围、状态接口和收支；不将短程运行当作生理标定。"""
from pathlib import Path
import json
import sys
import numpy as np
import pytest
from cpmodel.settings import DEFAULT_DT

from cpmodel.model import CardiorespiratoryModel, physical_signature, simulate, odeca_beat, beat_data


def test_default_is_twenty_patch_munneke_without_external_runtime():
    model=CardiorespiratoryModel(500e-6,use_calibrated=False)
    assert model.heart.patch_count==20 and model.heart.state_size==52
    assert model.initial_state().shape==(77,)
    assert 'circadapt' not in sys.modules
    assert model.heart.parameters['reduction']['coronary_network'] is False
    assert model.heart.parameters['reduction']['coronary_supply_demand'] is False


def test_joint_derivative_preserves_blood_and_uses_source_cavity_pressure():
    model=CardiorespiratoryModel(500e-6,use_calibrated=False)
    state=model.initial_state()
    assert state.shape==(77,)
    derivative,cardiac,respiration,pressure=model.evaluate(0.,state)
    assert derivative.shape==state.shape and np.isfinite(derivative).all()
    assert abs(derivative[:22].sum())<1e-15
    assert cardiac['C'].shape==(20,) and cardiac['Lsi'].shape==(20,)
    np.testing.assert_allclose(cardiac['pressure_mmhg'],cardiac['source_pressure_mmhg'])
    assert 'Xb' not in cardiac and 'Ca' not in cardiac
    assert len(state[model.respiratory_slice])==6


def test_signature_includes_new_parameters():
    assert 'data/munneke_parameters.json' in physical_signature()
    assert 'data/original_circulation.json' in physical_signature()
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
        simulate(out,beats=1,dt_us=DEFAULT_DT*1e6,resume=True)


def test_resume_is_identical_and_output_states_have_classic_names(tmp_path):
    split=tmp_path/'split';whole=tmp_path/'whole'
    first=simulate(split,beats=1,dt_us=DEFAULT_DT*1e6)
    assert first['heart_backend']=='Munneke2023_python_source'
    assert first['physical_states']==76
    assert first['patch_count']==20
    assert first['integration_coordinates']=='munneke_log_asinh'
    assert first['max_blood_volume_error_ml']<first['blood_volume_error_limit_ml']
    assert first['exact_discrete_blood_conservation'] is False
    simulate(split,beats=1,dt_us=DEFAULT_DT*1e6,resume=True)
    simulate(whole,beats=2,dt_us=DEFAULT_DT*1e6)
    a=json.loads((split/'checkpoint.json').read_text(encoding='utf-8'))
    b=json.loads((whole/'checkpoint.json').read_text(encoding='utf-8'))
    np.testing.assert_array_equal(a['state'],b['state'])
    with np.load(split/'delay_checkpoint.npz') as x, np.load(whole/'delay_checkpoint.npz') as y:
        for key in x.files:
            np.testing.assert_array_equal(x[key],y[key])
    with np.load(split/'beat_0002.npz') as z:
        assert z['C'].shape[1]==20 and z['Lsi'].shape[1]==20
        assert 'Xb' not in z and 'Ca' not in z
        assert z['cardiac_pressure'].shape[1]==4
        assert z['node_pressure'].shape[1]==4


def test_output_preserves_causal_sample_after_history_changes():
    model=CardiorespiratoryModel(.0005,use_calibrated=False)
    time,states=odeca_beat(model,model.initial_state())
    first=beat_data(model,time,states)['vascular_pressure'].copy()
    model.vascular.uP[:]*=1.1
    model.vascular.uD[:]*=.9
    np.testing.assert_array_equal(beat_data(model,time,states)['vascular_pressure'],first)


def test_nonzero_initial_air_ledger_is_an_offset_not_a_conservation_error(tmp_path,monkeypatch):
    original=CardiorespiratoryModel.initial_state
    def initial(model):
        state=original(model);state[76]+=.2
        return state
    monkeypatch.setattr(CardiorespiratoryModel,'initial_state',initial)
    summary=simulate(tmp_path/'nonzero_ledger',beats=1,dt_us=DEFAULT_DT*1e6)
    assert summary['max_air_volume_error_L']<1e-8


def test_canonical_heart_retains_reference_solver_path():
    model=CardiorespiratoryModel(.0005,use_calibrated=False,fast=False)
    time,states=odeca_beat(model,model.initial_state())
    assert states.shape==(341,77)
    assert abs(time[-1]-.85)<1e-12
    assert np.isfinite(states).all()


def test_transient_windows_file_lock_does_not_lose_json(tmp_path,monkeypatch):
    from cpmodel import model as runtime
    path=tmp_path/'progress.json';path.write_text('{"old":true}',encoding='utf-8')
    original=Path.replace;attempts=[]
    def locked_once(source,target):
        attempts.append(1)
        if len(attempts)==1:
            assert json.loads(path.read_text(encoding='utf-8'))=={'old':True}
            raise PermissionError('temporary OneDrive sharing lock')
        return original(source,target)
    monkeypatch.setattr(Path,'replace',locked_once)
    monkeypatch.setattr(runtime.wall_time,'sleep',lambda seconds:None)
    runtime.save_json(path,{'new':'已写入'})
    assert json.loads(path.read_text(encoding='utf-8'))=={'new':'已写入'}


def test_checkpoint_restores_adapted_vascular_reference_geometry():
    first=CardiorespiratoryModel(.0005,use_calibrated=False)
    geometry=first.vascular.export_reference_geometry()
    geometry['av_a0']*=1.1;geometry['av_p0']*=.95
    geometry['tube_a0']*=.9;geometry['tube_p0']*=1.02
    first.vascular.set_reference_geometry(**geometry)
    second=CardiorespiratoryModel(.0005,use_calibrated=False)
    second.restore_auxiliary(first.auxiliary())
    for key,value in geometry.items():
        np.testing.assert_array_equal(second.vascular.export_reference_geometry()[key],value)
    state=first.initial_state()
    np.testing.assert_array_equal(first.evaluate(0.,state)[0],second.evaluate(0.,state)[0])
