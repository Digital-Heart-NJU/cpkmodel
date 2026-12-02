import numpy as np

def test_absolute_parameter_delta_does_not_repeat_previous_injection():
    from worker import planned_volume_delta
    b=.001
    assert abs(planned_volume_delta(b,.01,.015)-b*(np.exp(.015)-np.exp(.01)))<1e-18
    assert planned_volume_delta(b,.01,.01)==0.

def test_research_acceptance_preserves_separate_nominal_RA_failure():
    from worker import research_checks,j
    s=dict(j.BASE_TARGET);s.update(RA_Vmax=52.,LA_Vmax=75.,LA_venous_reverse_ml=13.,LA_venous_reverse_percent=14.)
    assert all(research_checks(s).values())
    assert not j.joint_checks(s)['RA_Vmax']

def test_lowered_right_atrial_maximum_is_rejected_even_if_reverse_flow_improves():
    from worker import research_checks,j
    s=dict(j.BASE_TARGET);s.update(RA_Vmax=51.,LA_Vmax=75.,LA_venous_reverse_ml=13.,LA_venous_reverse_percent=14.)
    assert not research_checks(s)['RA_nonregression']
