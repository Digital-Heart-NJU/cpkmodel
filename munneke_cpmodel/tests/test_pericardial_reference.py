import copy
import numpy as np
import pytest
from cpmodel.model import CardiorespiratoryModel as PericardialModel
from cpmodel.calibration import checkpoint,load_checkpoint
from cpmodel.model import odeca_beat

def test_checkpoint_restores_frozen_vref_and_identical_next_beat(tmp_path):
    first=PericardialModel(.000125,use_calibrated=False);state=first.initial_state()
    first.heart.parameters['bag']['VRef']*=.8
    path=tmp_path/'frozen.npz';checkpoint(path,first,state)
    second=PericardialModel(.000125,use_calibrated=False);restored=load_checkpoint(path,second)
    assert second.heart.parameters['bag']['VRef']==first.heart.parameters['bag']['VRef']
    _,a=odeca_beat(first,state);_,b=odeca_beat(second,restored)
    np.testing.assert_array_equal(a,b)

def test_nonpositive_frozen_vref_is_rejected():
    m=PericardialModel(.000125,use_calibrated=False);aux=m.auxiliary();aux['bag_VRef']=np.array(0.)
    with pytest.raises(ValueError,match='VRef'):m.restore_auxiliary(aux)

def test_only_vref_changes_and_original_pericardial_formula_is_preserved():
    m=PericardialModel(.000125,use_calibrated=False);s=m.initial_state()
    before=copy.deepcopy(m.heart.parameters);native=m.heart.evaluate(0.,s[18:70],np.zeros(4),-3.67,m.dt)
    m.heart.parameters['bag']['VRef']*=.8
    after=m.heart.evaluate(0.,s[18:70],np.zeros(4),-3.67,m.dt)
    np.testing.assert_allclose(after['pericardial_pressure_mmhg']/native['pericardial_pressure_mmhg'],.8**-10,rtol=1e-12)
    frozen=m.auxiliary();assert 'bag_VRef' in frozen
    before['bag']['VRef']=m.heart.parameters['bag']['VRef']
    assert before==m.heart.parameters
