"""新冻结参考实际加载和下一搏逐位核对，不硬编码旧候选的源压失败。"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parent;STAGE=ROOT/'release_staging';INSTALLED=Path('D:/data/OneDrive/Desktop/cpmodel')
def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def write(path,obj):Path(path).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def prototype():
    from worker import f
    if not read(ROOT/'release_verification.json')['accepted']:raise ValueError('未通过完整独立验收')
    for dt in (31.25,15.625):
        r=read(ROOT/f'verify_{dt:g}us/result_research.json');m=f.make_model(dt);s=f.load_checkpoint(r['checkpoint'],m)
        t,x=f.odeca_beat(m,s);d=f.fg.calibration.beat_data(m,t,x) if hasattr(f.fg.calibration,'beat_data') else None
        if d is None:
            from cpmodel.model import beat_data
            d=beat_data(m,t,x)
        d.update({'aux__'+k:v for k,v in m.auxiliary().items()})
        np.savez_compressed(ROOT/f'prototype_next_beat_{dt:g}us.npz',**d)
    print('两种步长的实验内核下一搏原始输出已保存',flush=True)

def stage():
    sys.path.insert(0,str(STAGE))
    from cpmodel.model import CardiorespiratoryModel,odeca_beat,beat_data,physical_signature
    reports=[]
    for dt,suffix in ((31.25,''),(15.625,'_15p625us')):
        m=CardiorespiratoryModel(dt*1e-6);s=m.initial_state();meta=read(STAGE/'data'/f'calibrated_reference{suffix}.json')
        t,x=odeca_beat(m,s);d=beat_data(m,t,x);d.update({'aux__'+k:v for k,v in m.auxiliary().items()})
        with np.load(ROOT/f'prototype_next_beat_{dt:g}us.npz',allow_pickle=False) as z:
            checks={k:bool(k in z and np.array_equal(v,z[k])) for k,v in d.items()}
            missing=set(z.files)-set(d)
            checks['omitted_only_diagnostics']=all(k.startswith('aux__diagnostic_pleural_') or k=='respiratory_ppl' for k in missing)
            checks['dynamic_pleural']=str(z['aux__diagnostic_pleural_mode'])=='dynamic' and float(z['aux__diagnostic_pleural_weight'])==1.
            checks['actual_ppl']=np.array_equal(z['respiratory_ppl'],d['ppl'])
        checks.update(reference_loaded=m.calibrated_reference_loaded,parameters_frozen=m.facp_control==1. and m.pleural_fraction==1.,
            original_scientific_signature=meta['physics_signature']==physical_signature(include_reference=False),
            research_accepted=meta['atrial_research_accepted'],failed_RA_label=meta['health_checks']['RA_Vmax'] is False,
            all_health_false=meta['all_health_screens_accepted'] is False)
        reports.append(dict(dt_us=dt,accepted=all(checks.values()),checks=checks))
    manifest=read(STAGE/'manifest.json');identity={p:sha(STAGE/p)==h for p,h in manifest.items()}
    report=dict(accepted=all(r['accepted'] for r in reports) and all(identity.values()),references=reports,
        manifest_verified=all(identity.values()),verified_files=len(identity))
    write(ROOT/'staged_reference_validation.json',report);print(json.dumps(report,ensure_ascii=False),flush=True)
    if not report['accepted']:raise ValueError('待发布实际加载或下一搏不一致')

def runcheck(installed=False):
    project=INSTALLED if installed else STAGE;out=project/'runs/atrial_joint_20261115_verified';summary=read(out/'summary.json')
    with np.load(out/'beat_0001.npz',allow_pickle=False) as actual,np.load(ROOT/'prototype_next_beat_31.25us.npz',allow_pickle=False) as expected:
        bitwise={k:bool(k in expected and np.array_equal(actual[k],expected[k])) for k in actual.files}
    with np.load(out/'delay_checkpoint.npz',allow_pickle=False) as z:
        auxchecks=dict(facp_control=float(z['facp_control'])==1.,pleural_fraction=float(z['pleural_fraction'])==1.)
        vref=float(z['bag_VRef'])*1e6
    assessment=summary['reference_assessment'];meta=read(project/'data/calibrated_reference.json')
    controls=dict(default_dt=summary['dt_s']==31.25e-6,two_beats_with_resume=summary['beats']==2,
        reference_loaded=summary['formal_steady_reference'],no_circadapt_module=not summary['circadapt_module_loaded'],
        no_coronary=summary['coronary_network'] is False and summary['coronary_supply_demand'] is False,
        research_label=assessment['reference_kind']==meta['reference_kind'],pressure_research=assessment['pressure_research_accepted'],
        health_failure_preserved=assessment['all_health_screens_accepted'] is False and assessment['health_checks']['RA_Vmax'] is False,
        proxy_result_matches=assessment['legacy_all_observables_half_step_accepted']==meta['legacy_all_observables_half_step_accepted'],
        source_checks_match_actual=assessment['legacy_source_health_checks']==meta['legacy_source_health_checks'],**auxchecks)
    manifest=read(project/'manifest.json');identity={p:sha(project/p)==h for p,h in manifest.items()}
    report=dict(accepted=all(bitwise.values()) and all(controls.values()) and all(identity.values()),
        controls=controls,first_beat_bitwise=bitwise,manifest_verified=all(identity.values()),verified_files=len(identity),
        default_run=str(out),project=str(project),VRef_ml=vref)
    write(ROOT/('post_install_verification.json' if installed else 'staged_cli_verification.json'),report)
    print(json.dumps(dict(accepted=report['accepted'],controls=controls,files=len(identity)),ensure_ascii=False),flush=True)
    if not report['accepted']:raise ValueError('实际默认运行检查未过')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('mode',choices=['prototype','stage','runcheck','installed']);args=parser.parse_args()
    if args.mode=='prototype':prototype()
    elif args.mode=='stage':stage()
    else:runcheck(args.mode=='installed')
