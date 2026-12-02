"""保持两套冻结参考，逐搏比较全部主步公共网格及完整Tube传播历史。"""
from pathlib import Path
import hashlib,json,time
import numpy as np
import solve_full_grid as setup
from full_grid_measurements import full_grid_beat
from reassess_phase_verification import waveform_differences
from phase_convergence import REQUIRED_WAVEFORMS
ROOT=setup.ROOT

def augmented(d):
    return dict(d,flow=d['states'][:,64:70]*1e6,gas=d['states'][:,70:76])

if __name__=='__main__':
    source=json.loads((ROOT/'pressure_verification_13010_15.625us/verification.json').read_text(encoding='utf-8'))
    paths=[source['candidate_checkpoint'],source['independent_checkpoint']]
    models=[setup.trial.CardiorespiratoryModel(dt*1e-6,use_calibrated=False) for dt in [31.25,15.625]]
    states=[setup.trial.load_checkpoint(p,m) for p,m in zip(paths,models)]
    initial=[float(s[:22].sum()) for s in states];blood=[0.,0.];minimum=[float(s[:22].min())*1e6 for s in states]
    maximum={k:0. for k in REQUIRED_WAVEFORMS};locations={};rows=[];started=time.perf_counter()
    for beat in range(100):
        ds=[]
        for i,m in enumerate(models):
            _,d=full_grid_beat(m,states[i]);states[i]=d['states'][-1].copy();ds.append(augmented(d))
            blood[i]=max(blood[i],float(abs(d['states'][:,:22].sum(axis=1)-initial[i]).max()*1e6))
            minimum[i]=min(minimum[i],float(d['states'][:,:22].min()*1e6))
        common_fine={k:a[::2] for k,a in ds[1].items()}
        values=waveform_differences(ds[0],common_fine)
        aux=[m.auxiliary() for m in models]
        for k in ('q','pL','pR','uP','uD','TauL','TauR'):
            a,b=aux[0]['delay__'+k],aux[1]['delay__'+k]
            if a.shape!=b.shape:b=b[::2]
            if a.shape!=b.shape:raise ValueError('传播网格不一致：'+k)
            floor=1. if k in ('pL','pR') else 1e-9
            scale=np.maximum(np.max(abs(b),axis=0),floor)
            values['history_'+k]=float(np.max(abs(a-b)/scale))
        if set(values)!=REQUIRED_WAVEFORMS:raise ValueError('完整积分网格字段覆盖错误')
        for key,value in values.items():
            if value>maximum[key]:maximum[key]=value;locations[key]=beat
        rows.append(dict(beat=beat,maximum=max(values.values()),differences=values))
        if beat%10==9:print(json.dumps(dict(beats=beat+1,max_difference=max(maximum.values()),elapsed_s=time.perf_counter()-started)),flush=True)
    numerical=[dict(max_blood_error_ml=blood[i],blood_budget_ml=setup.trial.blood_error_limit_ml(m,initial[i],85.),
        minimum_blood_volume_ml=minimum[i]) for i,m in enumerate(models)]
    report=dict(accepted=max(maximum.values())<=.005 and all(r['max_blood_error_ml']<=r['blood_budget_ml'] and r['minimum_blood_volume_ml']>0 for r in numerical),
        full_integration_grid_compared=True,coarse_dt_us=31.25,fine_dt_us=15.625,beats=100,duration_s=85.,
        comparison='全部主步积分时点与细步重合时点比较；两步长全网格极值另由原逐搏观测检验',
        coarse_samples_per_beat=len(ds[0]['time']),fine_samples_per_beat=len(ds[1]['time']),
        maximum_differences=maximum,maximum_locations_beat=locations,numerical=numerical,
        source_checkpoint_sha256={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in paths},
        frozen_VRef_m3=[float(m.heart.parameters['bag']['VRef']) for m in models],
        no_parameter_fitting=True,no_volume_normalization=True,per_beat=rows,elapsed_s=time.perf_counter()-started)
    setup.trial.save_json(ROOT/'integration_grid_audit_20261115.json',report)
    print(json.dumps(dict(accepted=report['accepted'],maximum=maximum),ensure_ascii=False),flush=True)
    if not report['accepted']:raise ValueError('完整积分网格或传播历史超差')
