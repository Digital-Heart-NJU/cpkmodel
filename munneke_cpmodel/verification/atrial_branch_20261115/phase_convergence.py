"""可重复时相和物理波形的精度检查；近等容平台argmax代理保留为非收敛诊断。"""
import math
POLICY='physical_full_grid_and_fixed_activation_phase_v2_20261115'
REQUIRED_WAVEFORMS={'node_pressure','source_pressure','vascular_pressure','flow','artven_flow','tube_q_prox','tube_q_dist',
    'tube_area','tube_ptrans','tube_impedance','blood_volume','C','Lsi','heart_geometry','respiration',
    'pleural_pressure','pericardial_pressure',*[f'history_{k}' for k in ('q','pL','pR','uP','uD','TauL','TauR')]}
NONUNIQUE={f'{group}.{ch}_PatVmax_proxy' for group in ('beat_metrics','source_beat_metrics') for ch in ('LV','RV')}
REQUIRED_OBSERVATIONS=set('MAP CO RAP_end_node LAP_end_node mPAP_end_node RAP_end_source LAP_end_source mPAP_end_source RV_end_mean LV_end_mean RA_end_node LA_end_node LV_end_node RV_end_node RA_end_source LA_end_source LV_end_source RV_end_source'.split())
for _group in ('beat_metrics','source_beat_metrics'):
    REQUIRED_OBSERVATIONS.update(f'{_group}.{ch}_{metric}' for ch in ('RA','LA','LV','RV') for metric in ('Pmax','Pmin','Vmax','Vmin','EF','PatVmax_proxy'))
    REQUIRED_OBSERVATIONS.update(f'{_group}.{ch}_Ppreactivation' for ch in ('LV','RV'))
    REQUIRED_OBSERVATIONS.update(f'{_group}.{v}_{extreme}' for v in ('PA','Ao') for extreme in ('Pmax','Pmin'))

def assess_physical_convergence(differences,waveforms,tolerance=.005):
    required={f'{group}.{ch}_Ppreactivation' for group in ('beat_metrics','source_beat_metrics') for ch in ('LV','RV')}
    if not required<=set(differences):raise ValueError('缺少固定激活时相压力，不可用代理排除掩盖误差')
    if not REQUIRED_OBSERVATIONS<=set(differences):raise ValueError('连续观测覆盖不全：'+','.join(sorted(REQUIRED_OBSERVATIONS-set(differences))))
    if not REQUIRED_WAVEFORMS<=set(waveforms):raise ValueError('完整积分网格波形/传播历史覆盖不全：'+','.join(sorted(REQUIRED_WAVEFORMS-set(waveforms))))
    if not waveforms or any(not math.isfinite(x) or x<0 for x in [*differences.values(),*waveforms.values()]):
        raise ValueError('缺少有限的完整波形对照')
    stable={k:v for k,v in differences.items() if k not in NONUNIQUE}
    diagnostic={k:v for k,v in differences.items() if k in NONUNIQUE}
    worst=max([*stable.values(),*waveforms.values()])
    return dict(accepted=worst<=tolerance,policy=POLICY,tolerance=tolerance,
        maximum_physical_relative_difference=worst,physical_observation_differences=stable,
        full_waveform_differences=waveforms,nonunique_proxy_differences=diagnostic,
        legacy_maximum_relative_difference=max(differences.values()),
        legacy_all_observables_accepted=max(differences.values())<=tolerance)
