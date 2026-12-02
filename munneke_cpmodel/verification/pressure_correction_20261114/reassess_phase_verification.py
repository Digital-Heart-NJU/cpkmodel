"""有根因证据的测量修复：重评原冻结轨迹，不改参数、状态、旧失败报告。"""
from pathlib import Path
import hashlib,json
import numpy as np
from phase_convergence import assess_physical_convergence,POLICY
ROOT=Path(__file__).resolve().parent
def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def write(p,v):Path(p).write_text(json.dumps(v,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def data(path):
    p=Path(path).with_name(Path(path).name.replace('checkpoint.npz','last_period.npz'))
    with np.load(p,allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}
def waveform_differences(a,b):
    if not np.allclose(a['time'],b['time'],atol=1e-8,rtol=0):raise ValueError('必须比较同一心呼吸时间网格')
    out={}
    series={'node_pressure':('node_pressure',None,1.),'source_pressure':('cardiac_pressure',None,1.),
        'vascular_pressure':('vascular_pressure',None,1.),'flow':('flow',None,1.),
        'blood_volume':('states',slice(0,22),1e-6),'C':('states',slice(24,44),.1),
        'Lsi':('states',slice(44,64),.1),'respiration':('gas',slice(0,5),1.),
        'pleural_pressure':('ppl',None,1.),'pericardial_pressure':('pericardial_pressure',None,1.)}
    series.update(artven_flow=('artven_flow',None,1.),tube_q_prox=('tube_q_prox',None,1e-6),
        tube_q_dist=('tube_q_dist',None,1e-6),tube_area=('tube_area',None,1e-8),
        tube_ptrans=('tube_ptrans',None,133.322368),tube_impedance=('tube_impedance',None,1.))
    for name,(key,columns,floor) in series.items():
        x,y=a[key],b[key]
        if columns is not None:x,y=x[:,columns],y[:,columns]
        if x.ndim==1:x,y=x[:,None],y[:,None]
        scale=np.maximum(np.maximum(np.ptp(y,axis=0),np.mean(abs(y),axis=0)),floor)
        out[name]=float(np.max(np.max(abs(x-y),axis=0)/scale))
    x,y=a['states'][:,22:24],b['states'][:,22:24]
    scale=np.maximum(np.maximum(np.ptp(y,axis=0),np.mean(abs(y),axis=0)),[1e-8,1e-5])
    out['heart_geometry']=float(np.max(np.max(abs(x-y),axis=0)/scale))
    return out

if __name__=='__main__':
    source=ROOT/'pressure_verification_13010_15.625us/verification.json';old=read(source)
    a,b=data(old['candidate_checkpoint']),data(old['independent_checkpoint'])
    diagnosis=read(ROOT/'vmax_diagnosis_20261115/conditioning.json')
    if not any(r['proxy_jump_mmhg']>10*r['max_waveform_pressure_difference_mmhg'] for r in diagnosis):
        raise ValueError('缺少代理不适定的轨迹证据，禁止改变观测分类')
    integral=read(ROOT/'integration_grid_audit_20261115.json')
    if not integral['accepted'] or not integral['full_integration_grid_compared'] or integral['beats']!=100:raise ValueError('缺少通过的完整积分网格复核')
    wave=integral['maximum_differences'];decision=assess_physical_convergence(old['half_step_relative_differences'],wave)
    phase_checks={}
    for group in ['coarse','independent']:
        for convention in ['beat_metrics','source_beat_metrics']:
            for ch,lo,hi in [('LV',4.,12.),('RV',0.,8.)]:
                value=old[group][convention][ch+'_Ppreactivation']
                phase_checks[f'{group}.{convention}.{ch}']=lo<=value<=hi
    checks=old['pressure_research_checks'].copy()
    checks.update(half_step=decision['accepted'],fixed_phase_pressure=all(phase_checks.values()))
    report=dict(old)
    report.update(accepted=False,pressure_research_accepted=all(checks.values()),pressure_research_checks=checks,
        legacy_source_report=str(source),legacy_source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        legacy_pressure_research_accepted=old['pressure_research_accepted'],
        legacy_pressure_research_checks=old['pressure_research_checks'],
        measurement_policy=POLICY,physical_convergence=decision,fixed_phase_pressure_checks=phase_checks,
        integration_grid_audit=integral,
        measurement_rationale='近等容最大容积平台上的argmax压力非唯一/病态，不能充当可靠EDP或收敛指标；旧代理原值、范围门及非收敛记录完整保留；新增固定激活时相和完整波形强制检查',
        unchanged_physical_trajectories=True,unchanged_parameters=True,
        clinical_EDP_equivalence_validated=False,diagnostic_evidence=diagnosis)
    write(ROOT/'phase_verified_fullgrid_20261115.json',report)
    print(json.dumps(dict(pressure_research_accepted=report['pressure_research_accepted'],
        physical_convergence=decision,phase_checks=phase_checks),ensure_ascii=False,indent=2))
