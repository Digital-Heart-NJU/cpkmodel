"""实际候选独立主/细步与全积分网格复核；不改实验目标或默认文件。"""
from worker import *
from history_grid import regrid_terminal_buffer
from reassess_phase_verification import waveform_differences
from phase_convergence import assess_physical_convergence,REQUIRED_WAVEFORMS
import argparse

def data(path):
    with np.load(path,allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}

def capture_verifier(stage):
    capture=source_capture(stage)
    capture['files'][str(Path(__file__).resolve())]=f.sha(__file__)
    f.save_json(ROOT/f'{stage}_sources_before.json',capture)
    return capture

def adapt_record(raw):
    r=dict(raw);checks=research_checks(r['summary'])
    checks['RA_upper_bound']=r['summary']['RA_Vmax']<=142.2
    r['research_checks']=checks
    r['research_accepted']=r['numeric_accepted'] and r['pressure_protected'] and all(checks.values())
    r['all_health_screens_accepted']=all(r['pressure_checks'].values())
    r['failed_health_screens']=[k for k,v in r['pressure_checks'].items() if not v]
    r['raw_result_sha256']=f.sha(ROOT/r['name']/'result.json')
    m=f.make_model(r['dt_us']);f.load_checkpoint(r['checkpoint'],m)
    display=f.fg.display_observations(data(ROOT/r['name']/'full_last_period.npz'),m)
    o=r['observations']
    o['display_grid_pressure_checks']=f.fg.pressure_acceptance(display)
    o['source_primary']=[r['summary']['MAP'],r['summary']['CO_LV'],o['RAP_end_source'],o['LAP_end_source'],o['mPAP_end_source']]
    o['legacy_source_checks']=f.fg.pressure_acceptance(dict(o,primary=o['source_primary'],beat_metrics=o['source_beat_metrics']))
    r['measurement_annotation']='研究门和上界补充；展示网格与源压旧范围明确重算；原结果原文件保留，不改物理轨迹'
    f.save_json(ROOT/r['name']/'result_research.json',r)
    return r

def verify_step(stage):
    selection=read(ROOT/'selection.json')
    if not selection['research_accepted']:raise ValueError('没有通过实际研究门的候选')
    name=selection['selected']
    candidate=read(ROOT/name/'result.json') if stage=='coarse' else read(ROOT/'verify_31.25us/result_research.json')
    if not candidate['numeric_accepted']:raise ValueError('不得继承无效检查点')
    dt=31.25 if stage=='coarse' else 15.625
    j.OUT=ROOT
    capture=capture_verifier('verification_'+stage)
    raw=j.run_trial((f'verify_{dt:g}us',candidate['x'],dt,True,candidate['checkpoint']))
    r=adapt_record(raw)
    unchanged=verify_sources(capture)
    f.save_json(ROOT/f'verification_{stage}_sources_after.json',dict(unchanged=unchanged))
    print(json.dumps(dict(stage=stage,numeric=r['numeric_accepted'],research=r['research_accepted'],
        summary={k:r['summary'][k] for k in ('MAP','CO_LV','RA_Vmax','LA_Vmax','LA_venous_reverse_ml','LA_venous_reverse_percent')},
        failed=r['failed_health_screens']),ensure_ascii=False),flush=True)
    if not unchanged:raise ValueError('复核期间实际源码变化')

def compare():
    c,b=[read(ROOT/f'verify_{dt}us/result_research.json') for dt in ('31.25','15.625')]
    ds=[data(ROOT/f'verify_{dt}us/full_last_period.npz') for dt in ('31.25','15.625')]
    ac,bc=[data(ROOT/f'verify_{dt}us/full_checkpoint.npz') for dt in ('31.25','15.625')]
    summary={};proxy={}
    for k,v in c['summary'].items():
        error=abs(v-b['summary'][k])/max(abs(b['summary'][k]),1.)
        (proxy if k.endswith('_PatVmax_proxy') else summary)[k]=error
    history={};naive={};sensitivity={};seam={}
    for key in ('q','pL','pR','uP','uD','TauL','TauR'):
        x,y=ac['delay__'+key],bc['delay__'+key]
        if key not in ('TauL','TauR'):
            plain=np.column_stack([np.interp(bc['delay__t'],ac['delay__t'],x[:,i]) for i in range(8)])
            reconstructed=regrid_terminal_buffer(ac['delay__t'],x,bc['delay__t'])
            quadratic=regrid_terminal_buffer(ac['delay__t'],x,bc['delay__t'],True)
            seam[key]=bool(np.array_equal(x[0],x[-1]) and np.array_equal(y[0],y[-1]));x=reconstructed
        scale=np.maximum(np.maximum(np.max(abs(x),axis=0),np.max(abs(y),axis=0)),1. if key in ('pL','pR') else 1e-9)
        history[key]=float(np.max(abs(x-y)/scale))
        if key not in ('TauL','TauR'):
            naive[key]=float(np.max(abs(plain-y)/scale));sensitivity[key]=float(np.max(abs(x-quadratic)/scale))
    trajectory=f.extra_difference(*ds)
    ratio=b['numerical_metrics']['max_blood_volume_error_ml']/max(c['numerical_metrics']['max_blood_volume_error_ml'],1e-15)
    checks=dict(coarse_numeric=c['numeric_accepted'],fine_numeric=b['numeric_accepted'],
        stable_summary=max(summary.values())<=.005,display_trajectory=max(trajectory.values())<=.005,
        semantic_complete_history=max(history.values())<=.005 and all(seam.values()),
        history_reconstruction_sensitivity=max(sensitivity.values())<=.005,blood_drift_ratio=ratio<.4,
        research_coarse=c['research_accepted'],research_fine=b['research_accepted'],
        CO_MAP_full_grid=all(all(abs(r['summary'][k]-np.mean([p[k] for p in r['per_beat']]))<1e-12 for k in ('MAP','CO_LV')) for r in (c,b)))
    r=dict(accepted=all(checks.values()),checks=checks,stable_summary_differences=summary,
        legacy_Vmax_proxy_differences=proxy,legacy_Vmax_proxy_half_step_passed=max(proxy.values())<=.005,
        display_trajectory_differences=trajectory,representation_aware_complete_history=history,
        naive_linear_history_differences=naive,one_sided_linear_quadratic_sensitivity=sensitivity,blood_drift_ratio=ratio,
        scope='完整网格100搏统计、2.5ms轨迹及完整细网格终态缓存；完整主步公共网格另由integration_grid_audit.json验证',
        clinical_validation=False)
    f.save_json(ROOT/'verification.json',r)
    print(json.dumps(dict(accepted=r['accepted'],checks=checks,max_summary=max(summary.values()),max_history=max(history.values()),blood_ratio=ratio),ensure_ascii=False),flush=True)
    return r

def full_grid_audit():
    capture=capture_verifier('integration_grid_audit')
    paths=[ROOT/f'verify_{dt}us/full_checkpoint.npz' for dt in ('31.25','15.625')]
    models=[f.make_model(dt) for dt in (31.25,15.625)]
    states=[f.load_checkpoint(path,m) for path,m in zip(paths,models)]
    sig=[j.immutable_signature(m) for m in models]
    initial=[float(s[:22].sum()) for s in states];blood=[0.,0.];minimum=[float(s[:22].min()*1e6) for s in states]
    air0=[float(s[70:74].sum()) for s in states];ledger0=[float(s[76]) for s in states]
    chest0=[float(s[74]-s[71:74].sum()) for s in states];air=[0.,0.];chest=[0.,0.]
    maximum={k:0. for k in REQUIRED_WAVEFORMS};locations={};rows=[];started=time.perf_counter()
    for beat in range(100):
        ds=[]
        for i,m in enumerate(models):
            _,d=f.fg.full_grid_beat(m,states[i]);s=d['states'];states[i]=s[-1].copy()
            d.update(flow=s[:,64:70]*1e6,gas=s[:,70:76]);ds.append(d)
            blood[i]=max(blood[i],float(abs(s[:,:22].sum(axis=1)-initial[i]).max()*1e6))
            minimum[i]=min(minimum[i],float(s[:,:22].min()*1e6))
            air[i]=max(air[i],float(abs(s[:,70:74].sum(axis=1)-air0[i]-(s[:,76]-ledger0[i])).max()))
            chest[i]=max(chest[i],float(abs(s[:,74]-s[:,71:74].sum(axis=1)-chest0[i]).max()))
        common={k:a[::2] for k,a in ds[1].items()}
        values=waveform_differences(ds[0],common)
        aux=[m.auxiliary() for m in models]
        for key in ('q','pL','pR','uP','uD','TauL','TauR'):
            a,b=aux[0]['delay__'+key],aux[1]['delay__'+key]
            if a.shape!=b.shape:b=b[::2]
            if a.shape!=b.shape:raise ValueError('传播网格不一致：'+key)
            scale=np.maximum(np.max(abs(b),axis=0),1. if key in ('pL','pR') else 1e-9)
            values['history_'+key]=float(np.max(abs(a-b)/scale))
        if set(values)!=REQUIRED_WAVEFORMS:raise ValueError('完整积分网格字段覆盖错误')
        for key,value in values.items():
            if value>maximum[key]:maximum[key]=value;locations[key]=beat
        rows.append(dict(beat=beat,maximum=max(values.values()),differences=values))
        if beat%10==9:print(json.dumps(dict(beats=beat+1,maximum=max(maximum.values()),elapsed_s=time.perf_counter()-started)),flush=True)
    numerical=[dict(max_blood_error_ml=blood[i],blood_budget_ml=f.blood_error_limit_ml(m,initial[i],85.),
        minimum_blood_volume_ml=minimum[i],air_error_L=air[i],chest_error_L=chest[i]) for i,m in enumerate(models)]
    identity=verify_sources(capture) and all(j.immutable_signature(m)==sig[i] for i,m in enumerate(models))
    checks=dict(full_grid=max(maximum.values())<=.005,blood=all(r['max_blood_error_ml']<=r['blood_budget_ml'] for r in numerical),
        positive=min(minimum)>0,air=max(air)<=1e-8,chest=max(chest)<=1e-8,identity=identity)
    report=dict(accepted=all(checks.values()),checks=checks,full_integration_grid_compared=True,beats=100,duration_s=85.,
        comparison='全部主步时点对细步公共时点；两步长各自极值由独立100搏完整统计检查；完整细步终态缓存另有语义重建检查',
        coarse_samples_per_beat=len(ds[0]['time']),fine_samples_per_beat=len(ds[1]['time']),
        maximum_differences=maximum,maximum_locations_beat=locations,numerical=numerical,
        source_checkpoint_sha256={str(p):f.sha(p) for p in paths},per_beat=rows,elapsed_s=time.perf_counter()-started,
        no_parameter_fitting=True,no_volume_normalization=True)
    f.save_json(ROOT/'integration_grid_audit.json',report)
    print(json.dumps(dict(accepted=report['accepted'],checks=checks,maximum=max(maximum.values())),ensure_ascii=False),flush=True)
    return report

def release_decision():
    from release_policy import assess_pressure_release
    c,b=[read(ROOT/f'verify_{dt}us/result_research.json') for dt in ('31.25','15.625')]
    a,z=c['observations'],b['observations'];diff={}
    keys=('MAP','CO','RAP_end_node','LAP_end_node','mPAP_end_node','RAP_end_source','LAP_end_source','mPAP_end_source',
        'RV_end_mean','LV_end_mean','RA_end_node','LA_end_node','LV_end_node','RV_end_node','RA_end_source','LA_end_source','LV_end_source','RV_end_source')
    for key in keys:diff[key]=abs(a[key]-z[key])/max(abs(z[key]),1.)
    for group in ('beat_metrics','source_beat_metrics'):
        for key in a[group]:diff[group+'.'+key]=abs(a[group][key]-z[group][key])/max(abs(z[group][key]),1.)
    audit=read(ROOT/'integration_grid_audit.json');v=read(ROOT/'verification.json')
    convergence=assess_physical_convergence(diff,audit['maximum_differences'])
    phase={}
    for name,r in (('coarse',c),('independent',b)):
        for group in ('beat_metrics','source_beat_metrics'):
            for ch,lo,hi in (('LV',4.,12.),('RV',0.,8.)):
                phase[f'{name}.{group}.{ch}']=lo<=r['observations'][group][ch+'_Ppreactivation']<=hi
    pressure=lambda checks:all(val for key,val in checks.items() if key!='RA_Vmax')
    checks=dict(numeric=c['numeric_accepted'] and b['numeric_accepted'],half_step=convergence['accepted'],
        drift_ratio=v['blood_drift_ratio']<.4,cumulative_blood=c['numerical_checks']['cumulative_blood'] and b['numerical_checks']['cumulative_blood'],
        coarse_pressure=pressure(c['pressure_checks']),independent_pressure=pressure(b['pressure_checks']),
        coarse_display_pressure=pressure(a['display_grid_pressure_checks']),independent_display_pressure=pressure(z['display_grid_pressure_checks']),
        fixed_phase_pressure=all(phase.values()))
    result=dict(accepted=False,pressure_research_accepted=all(checks.values()),pressure_research_checks=checks,
        measurement_policy=convergence['policy'],physical_convergence=convergence,fixed_phase_pressure_checks=phase,
        half_step_relative_differences=diff,integration_grid_audit=audit,coarse_health_checks=c['pressure_checks'],
        independent_health_checks=b['pressure_checks'],coarse=a,independent=z,
        atrial_research_checks=dict(coarse=c['research_checks'],fine=b['research_checks']),
        atrial_research_accepted=v['accepted'] and c['research_accepted'] and b['research_accepted'],
        all_health_screens_accepted=c['all_health_screens_accepted'] and b['all_health_screens_accepted'],
        raw_Vmax_proxy_half_step_passed=v['legacy_Vmax_proxy_half_step_passed'],clinical_external_validation=False)
    f.save_json(ROOT/'release_verification.json',result)
    try:decision=assess_pressure_release(result)
    except ValueError as exc:
        result['release_policy_error']=str(exc);f.save_json(ROOT/'release_verification.json',result);raise
    result['accepted']=result['atrial_research_accepted'] and audit['accepted'] and decision['pressure_research_accepted']
    result['policy_decision']=decision
    f.save_json(ROOT/'release_verification.json',result)
    print(json.dumps(dict(release_accepted=result['accepted'],checks=checks,failed=decision['failed_screens']),ensure_ascii=False),flush=True)
    return result

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['coarse','fine','compare','audit','decision','all']);args=parser.parse_args()
    if args.stage in ('coarse','fine'):verify_step(args.stage)
    elif args.stage=='compare':compare()
    elif args.stage=='audit':full_grid_audit()
    elif args.stage=='decision':release_decision()
    else:
        verify_step('coarse');verify_step('fine');r=compare()
        if not r['accepted']:raise ValueError('独立半步/研究门未过，不进入发布审计')
        a=full_grid_audit()
        if not a['accepted']:raise ValueError('完整积分网格未过')
        if not release_decision()['accepted']:raise ValueError('联合发布验收未过')
