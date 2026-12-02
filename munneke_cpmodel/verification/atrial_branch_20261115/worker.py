"""沿完整锚点作全局参数延续，显式血量分账，固定原心肌。"""
from pathlib import Path
from contextlib import redirect_stdout,redirect_stderr
import hashlib,json,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parent
PREVIOUS=ROOT.parent/'atrial_joint_constraints_20261115'
sys.path.insert(0,str(PREVIOUS))
import joint as j
import source_identity as old_identity
f=j.f

def read(p):return json.loads(Path(p).read_text(encoding='utf-8'))
def planned_volume_delta(b0,old,new):return float(b0*(np.exp(new)-np.exp(old)))

def elapsed_to_record(path):
    r=read(path);segment=85.*(1+r['periods'])
    return segment+(elapsed_to_record(r['anchor_record']) if r.get('anchor_record') else 0.)

def research_checks(s):
    result=j.joint_checks(s);result.pop('RA_Vmax')
    result['RA_nonregression']=s['RA_Vmax']>=j.BASE_TARGET['RA_Vmax']
    return result

def source_capture(stage):
    previous=old_identity.capture_sources()
    files={**previous['physics_files'],**previous['controller_measurement_and_target_files']}
    files.update({str(p):f.sha(p) for p in ROOT.glob('*.py') if p.name not in ('report.py','verify_outputs.py')})
    files[str(ROOT/'targets.json')]=f.sha(ROOT/'targets.json')
    for path in ROOT.glob('original_default*'):files[str(path)]=f.sha(path)
    result=dict(stage=stage,files=files,historical_physics=previous['historical_snapshot_checks'],
        original_physics_matches=previous['historical_snapshot_all_match'],
        installed_manifest_sha256=f.check_installed_identity())
    f.save_json(ROOT/f'{stage}_sources_before.json',result)
    if not result['original_physics_matches']:raise ValueError('实际物理模块与历史签名不一致')
    return result

def verify_sources(capture):
    return old_identity.verify_file_hashes(capture['files']) and f.check_installed_identity()==capture['installed_manifest_sha256']

def initial_anchor():return PREVIOUS/'baseline/result.json'

def run(job):
    name,x,anchor_path,dt_us,full=job;x=np.asarray(x,dtype=float);anchor_path=Path(anchor_path)
    anchor=read(anchor_path);oldx=np.asarray(anchor['x'],dtype=float)
    folder=ROOT/name;folder.mkdir(exist_ok=False);start=time.perf_counter()
    with (folder/'run.log').open('w',encoding='utf-8',buffering=1) as log,redirect_stdout(log),redirect_stderr(log):
        m=j.make_model(dt_us);state=f.load_checkpoint(anchor['checkpoint'],m);original=state.copy()
        base=j.make_model(dt_us);base_state=f.load_checkpoint(ROOT/'original_default_checkpoint.npz',base);a=j.anchor_parameters(base)
        b0=float(base_state[:22].sum());initial=float(state[:22].sum());immutable=j.immutable_signature(m)
        if immutable!=j.immutable_signature(base):raise ValueError('锚点改变了未授权心肌/固定参数')
        # 参数源校验：全局坐标必须能重建锚点，不允许在锚点上重复乘绝对倍率。
        before_geometry=m.vascular.export_reference_geometry();before_p0=m.vascular.p0av.copy();before_vref=m.heart.parameters['bag']['VRef']
        j.apply(m,a,oldx,1.)
        if any(not np.allclose(v,m.vascular.export_reference_geometry()[k],rtol=1e-13,atol=0) for k,v in before_geometry.items()) or not np.allclose(before_p0,m.vascular.p0av,rtol=1e-13,atol=0) or not np.isclose(before_vref,m.heart.parameters['bag']['VRef'],rtol=1e-13,atol=0):
            raise ValueError('锚点全局参数重建不一致')
        injected=0.;drift_max=0.;air0=float(state[70:74].sum());ledger0=float(state[76]);chest0=float(state[74]-state[71:74].sum())
        weights=j.weights_from_state(original);air=0.;chest=0.;minimum=float(state[:22].min()*1e6)
        f.save_json(folder/'protocol.json',dict(name=name,x=x.tolist(),anchor_x=oldx.tolist(),anchor_record=str(anchor_path),
            anchor_result_sha256=f.sha(anchor_path),source_checkpoint=anchor['checkpoint'],source_sha256=f.sha(anchor['checkpoint']),
            initial_state_sha256=hashlib.sha256(state.tobytes()).hexdigest(),
            initial_wave_sha256={k:hashlib.sha256(np.asarray(v).tobytes()).hexdigest() for k,v in m.auxiliary().items() if k.startswith('delay__')},
            dt_us=dt_us,full=full,base_blood_ml=b0*1e6,initial_blood_ml=initial*1e6,
            planned_added_blood_ml=planned_volume_delta(b0,oldx[0],x[0])*1e6,
            inherited_blood_drift_ml=float((initial-b0*np.exp(oldx[0]))*1e6),no_normalization=True,
            immutable_signature=immutable,all_original_myocardium_activation_valves_fixed=True))
        try:
            for beat in range(1,101):
                q=oldx+(x-oldx)*(beat/100.) if beat<100 else x.copy()
                previous=oldx+(x-oldx)*((beat-1)/100.)
                j.apply(m,a,q,1.);delta=planned_volume_delta(b0,previous[0],q[0]);injected+=delta
                state=j.add_known_volume(state,delta,weights)
                _,s=f.odeca_beat(m,state);state=s[-1].copy()
                drift_max=max(drift_max,float(abs(s[:,:22].sum(axis=1)-initial-injected).max()*1e6))
                air=max(air,float(abs(s[:,70:74].sum(axis=1)-air0-(s[:,76]-ledger0)).max()))
                chest=max(chest,float(abs(s[:,74]-s[:,71:74].sum(axis=1)-chest0).max()))
                minimum=min(minimum,float(s[:,:22].min()*1e6))
            f.checkpoint(folder/'conditioned_checkpoint.npz',m,state)
            state,d,metric,history=j.settle(m,state,folder);difference=history[-1]['differences']
            if full:
                before=m.auxiliary();state,dd,metric,rows=f.complete_period(m,state)
                difference=f.extra_difference(dd,d);difference['wave_history']=f.calibration.history_difference(m.auxiliary(),before)
                d=dd;summary,o,pressure,rows=j.summarize(d,m,rows)
                np.savez_compressed(folder/'full_last_period.npz',**d);f.checkpoint(folder/'full_checkpoint.npz',m,state)
            else:summary,o,pressure,rows=j.summarize(d,m)
            elapsed=85.*(1+len(history)+(1 if full else 0));drift=float((state[:22].sum()-initial-injected)*1e6)
            checks=dict(steady=max(difference.values())<=.002,
                transition_blood=drift_max<=f.blood_error_limit_ml(m,initial,85.),
                blood=all(r['max_blood_volume_error_ml']<=r['blood_volume_error_limit_ml'] for r in [*history,metric]),
                segment_cumulative_blood=abs(drift)<=f.blood_error_limit_ml(m,initial,elapsed),
                air=air<=1e-8 and all(r['max_air_volume_error_L']<=1e-8 for r in [*history,metric]),
                chest=chest<=1e-8 and all(r['max_chest_invariant_error_L']<=1e-8 for r in [*history,metric]),
                positive=minimum>0 and all(r['minimum_blood_compartment_volume_ml']>0 for r in [*history,metric]),
                fixed_myocardium=j.immutable_signature(m)==immutable,
                balanced=abs(summary['CO_LV']-summary['CO_RV'])/summary['CO_LV']<=.002)
            research=research_checks(summary);pressure_ok=all(v for k,v in pressure.items() if k!='RA_Vmax')
            result=dict(name=name,x=x.tolist(),anchor_record=str(anchor_path),dt_us=dt_us,full_grid_measurement=full,
                numeric_accepted=all(checks.values()),numerical_checks=checks,pressure_checks=pressure,pressure_protected=pressure_ok,
                research_checks=research,research_accepted=all(checks.values()) and pressure_ok and all(research.values()),
                all_health_screens_accepted=all(pressure.values()),legacy_joint_checks=j.joint_checks(summary),
                summary=summary,observations=o,per_beat=rows if full else None,
                known_added_blood_ml=injected*1e6,new_numeric_drift_ml=drift,
                total_numeric_drift_ml=float((state[:22].sum()-b0*np.exp(x[0]))*1e6),
                segment_model_time_s=elapsed,total_model_time_s=elapsed_to_record(anchor_path)+elapsed,time_accounting_version=2,
                final_difference=difference,numerical_metrics=metric,periods=len(history)+(1 if full else 0),
                checkpoint=str(folder/('full_checkpoint.npz' if full else 'settled_checkpoint.npz')),elapsed_s=time.perf_counter()-start)
        except (ValueError,RuntimeError,FloatingPointError,ZeroDivisionError) as exc:
            result=dict(name=name,x=x.tolist(),anchor_record=str(anchor_path),numeric_accepted=False,error=repr(exc),elapsed_s=time.perf_counter()-start)
        f.save_json(folder/'result.json',result)
    return result
