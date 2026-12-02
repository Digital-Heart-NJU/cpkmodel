"""冻结参考须支持经验证的非整数微秒细步，不能复用旧125us文件名。"""
import hashlib,json
import numpy as np
from cpmodel import model as runtime
from cpmodel.calibration import checkpoint

def test_noninteger_fine_step_loads_its_own_frozen_reference(tmp_path,monkeypatch):
    monkeypatch.setattr(runtime,'DEFAULT_DT',.000125)
    monkeypatch.setattr(runtime,'FINE_DT',.0000625)
    m=runtime.CardiorespiratoryModel(.0000625,use_calibrated=False)
    state=m.initial_state();m.heart.parameters['bag']['VRef']*=.7
    path=tmp_path/'calibrated_reference_62p5us.npz';checkpoint(path,m,state)
    (tmp_path/'calibrated_reference.npz').write_bytes(b'other-step')
    signature={'verified':'test'}
    path.with_suffix('.json').write_text(json.dumps(dict(accepted=True,physics_signature=signature,
        reference_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),dt_s=m.dt,
        reference_kind='压力研究候选',pressure_research_accepted=True,all_health_screens_accepted=False,
        health_checks={'RA_Vmax':False})),encoding='utf-8')
    loaded=runtime.CardiorespiratoryModel(.0000625)
    monkeypatch.setattr(runtime,'DATA',tmp_path)
    monkeypatch.setattr(runtime,'physical_signature',lambda **kw:signature)
    np.testing.assert_array_equal(loaded.initial_state(),state)
    assert loaded.calibrated_reference_loaded
    assert loaded.heart.parameters['bag']['VRef']==m.heart.parameters['bag']['VRef']
    assert loaded.reference_assessment['pressure_research_accepted'] is True
    assert loaded.reference_assessment['all_health_screens_accepted'] is False
    assert loaded.reference_assessment['health_checks']['RA_Vmax'] is False
