from pathlib import Path
import sys
import numpy as np
import pytest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from cpmodel.runtime import configure
configure()
from cpmodel import kernel
from cpmodel.model import context,simulate


def test_seventeen_independent_original_rhs_states():
    _,_,pack,p,delay,drive,ds,fixed,_=context()
    with np.load(ROOT/'verification/reference_rhs.npz',allow_pickle=False) as z:
        for t,y,expected_d,expected_o in zip(z['time'],z['state'],z['derivative'],z['obs']):
            d,o=kernel.rhs(t,y,.00003125,pack,p,delay,drive,ds,fixed,3)
            np.testing.assert_allclose(d,expected_d,atol=1e-8,rtol=1e-11)
            np.testing.assert_allclose(o,expected_o,atol=1e-9,rtol=1e-11)


def test_complete_heartbeat_reproduces_archived_state_pressure_flow_and_conservation(tmp_path):
    result=simulate(.85,31.25,tmp_path/'heartbeat',no_plot=True)
    with np.load(ROOT/'verification/reference_heartbeat.npz',allow_pickle=False) as ref, np.load(tmp_path/'heartbeat/trajectory.npz',allow_pickle=False) as actual:
        np.testing.assert_allclose(actual['absolute_time'],ref['absolute_time'],atol=1e-10,rtol=0)
        np.testing.assert_allclose(actual['state'],ref['state'],atol=1e-9,rtol=1e-10)
        np.testing.assert_allclose(actual['obs'],ref['obs'],atol=1e-6,rtol=1e-10)
    assert result['max_blood_drift_ml']<1e-6
    assert result['max_partition_integral_error_ml']<1e-6
    assert result['max_instant_mass_error_ml_s']<1e-7


def test_checkpoint_continuation_matches_direct_integration(tmp_path):
    first=tmp_path/'first';second=tmp_path/'second';direct=tmp_path/'direct'
    simulate(.001,31.25,first,no_plot=True)
    simulate(.001,31.25,second,checkpoint=first/'checkpoint.npz',no_plot=True)
    simulate(.002,31.25,direct,no_plot=True)
    with np.load(second/'checkpoint.npz',allow_pickle=False) as a,np.load(direct/'checkpoint.npz',allow_pickle=False) as b:
        np.testing.assert_allclose(a['state'],b['state'],atol=1e-9,rtol=1e-10)
        assert abs(float(a['time_s'])-float(b['time_s']))<1e-10


def test_old_or_mismatched_checkpoint_is_rejected(tmp_path):
    y,t,*_=context();path=tmp_path/'wrong.npz'
    np.savez(path,state=y,time_s=t,parameter_sha256='wrong',model_id='old77')
    with pytest.raises(AssertionError):context(path)


def test_runtime_modules_are_local_and_no_native_circadapt_loaded():
    for name,module in sys.modules.copy().items():
        if name=='cpmodel' or name.startswith('cpmodel.'):
            assert Path(module.__file__).resolve().is_relative_to(ROOT),name
    assert 'circadapt' not in sys.modules
