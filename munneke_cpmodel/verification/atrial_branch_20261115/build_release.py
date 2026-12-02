"""从原正式清单制作可审查副本；只改冻结参考和说明，不改科学代码。"""
from pathlib import Path
import hashlib,json,shutil
import numpy as np
ROOT=Path(__file__).resolve().parent
PRODUCTION=Path('D:/data/OneDrive/Desktop/cpmodel')
STAGE=ROOT/'release_staging';BACKUP=ROOT/'production_before'
def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,obj):Path(path).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

if __name__=='__main__':
    release=read(ROOT/'release_verification.json');audit=read(ROOT/'parameter_audit.json')
    if not release['accepted'] or not audit['accepted']:raise ValueError('联合独立验收或参数路径未通过')
    original=read(ROOT/'original_default_manifest.json')
    if sha(PRODUCTION/'manifest.json')!=sha(ROOT/'original_default_manifest.json'):raise ValueError('原默认清单已改变')
    if any(sha(PRODUCTION/p)!=h for p,h in original.items()):raise ValueError('原默认文件已改变')
    if STAGE.exists() or BACKUP.exists():raise ValueError('副本已存在，不覆盖')
    STAGE.mkdir();BACKUP.mkdir()
    shutil.copy2(PRODUCTION/'manifest.json',BACKUP/'manifest.json')
    for relative in original:
        dest=STAGE/relative
        if not dest.resolve().is_relative_to(STAGE.resolve()):raise ValueError('清单越界')
        dest.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(PRODUCTION/relative,dest)
    evidence=STAGE/'verification/atrial_branch_20261115';evidence.mkdir(parents=True)
    for name in ('protocol.md','targets.json','selection.json','continuation_history.json','initial_jacobian.json',
            'parameter_audit.json','blood_distribution.json','verification.json','integration_grid_audit.json','release_verification.json',
            'REPORT.md','pressure_comparison.png','pv_comparison.png','atrial_volume_flow.png','worker.py','continuation.py',
            'worker_small_probe_v1.py.txt','probes.py','verify_outputs.py','report.py','test_branch.py','build_release.py',
            'original_default_metadata.json','original_default_checkpoint.npz','original_default_manifest.json',
            'small_probes_sources_before.json','small_probes_sources_after.json','continuation_sources_before.json',
            'continuation_sources_after.json','verification_coarse_sources_before.json','verification_coarse_sources_after.json',
            'verification_fine_sources_before.json','verification_fine_sources_after.json','integration_grid_audit_sources_before.json'):
        shutil.copy2(ROOT/name,evidence/name)
    for segment in audit['chain']:
        folder=Path(segment['result']).parent;dest=evidence/'lineage'/folder.name;dest.mkdir(parents=True)
        for name in ('result.json','protocol.json','settled_checkpoint.npz'):shutil.copy2(folder/name,dest/name)
    refs=[]
    for dt,suffix in ((31.25,''),(15.625,'_15p625us')):
        r=read(ROOT/f'verify_{dt:g}us/result_research.json');path=Path(r['checkpoint'])
        dest=STAGE/'data'/f'calibrated_reference{suffix}.npz'
        with np.load(path,allow_pickle=False) as z:arrays={k:z[k].copy() for k in z.files if not k.startswith('diagnostic_pleural_')}
        np.savez_compressed(dest,**arrays)
        meta=read(PRODUCTION/'data'/f'calibrated_reference{suffix}.json')
        meta['previous_initialization']=dict(parameter_names=meta['parameter_names'],parameters_log=meta['parameters_log'],
            parameter_multipliers=meta['parameter_multipliers'],reference_sha256=meta['reference_sha256'])
        meta.update(accepted=True,acceptance_kind='固定心肌的两房负荷/静脉流量联合研究验收；非全指标健康',
            reference_kind='两房联合校正研究参考（右房容积名义筛查未通过）',pressure_research_accepted=True,atrial_research_accepted=True,
            atrial_research_checks=r['research_checks'],all_health_screens_accepted=r['all_health_screens_accepted'],
            health_checks=r['pressure_checks'],failed_health_screens=r['failed_health_screens'],
            pressure_convention='Node主验收；PV使用Cavity源压；源压旧范围结果另列',
            legacy_source_health_checks=r['observations']['legacy_source_checks'],reference_sha256=sha(dest),dt_s=dt*1e-6,
            observations=r['observations'],parameter_names=audit['parameter_names'],parameters_log=audit['global_x'],
            parameter_multipliers=audit['parameter_multipliers'],parameters_relative_to='修改前正式参考，完整副本及hash见本轮验证目录',
            original_reference_sha256=sha(ROOT/'original_default_checkpoint.npz'),
            pericardial_VRef_m3=float(arrays['bag_VRef']),final_actual_model_blood_ml=float(arrays['state'][:22].sum()*1e6),
            independent_verification='verification/atrial_branch_20261115/release_verification.json',
            legacy_all_observables_half_step_accepted=release['physical_convergence']['legacy_all_observables_accepted'],
            research_targets=read(ROOT/'targets.json'),source_working_checkpoint_sha256=sha(path))
        write(dest.with_suffix('.json'),meta)
        shutil.copy2(ROOT/f'verify_{dt:g}us/result_research.json',evidence/f'fullgrid_{dt:g}us.json')
        refs.append(dict(dt_us=dt,relative_path=str(dest.relative_to(STAGE)).replace('\\','/'),origin_checkpoint=str(path),
            reference_sha256=sha(dest),failed_health_screens=r['failed_health_screens']))
    provenance=read(STAGE/'provenance.json')
    provenance['atrial_joint_20261115']=dict(research_accepted=True,all_health_screens_accepted=False,
        fixed_original_myocardium_activation_valves=True,only_initialization_load_and_VRef_adjusted=True,
        evidence='verification/atrial_branch_20261115',clinical_external_validation=False)
    write(STAGE/'provenance.json',provenance)
    readme=STAGE/'README.md'
    readme.write_text('# 当前默认：Munneke两房联合校正研究参考\n\n'
        '2026-11-15：固定原20Patch心肌、激活、瓣膜与全部方程，仅在初始化联合调整循环负荷、等效血量和心包VRef，随后冻结；保持自主呼吸与原ArtVen/Tube。两房容积及静脉流量研究目标通过独立主/细步与完整网格检查。\n\n'
        '右房Vmax的55.8mL名义CMR筛查仍未通过，不称全指标健康或临床外部验证。肺静脉负流量原样保留，未截零。证据和原始图见verification/atrial_branch_20261115/REPORT.md；下文旧版本说明属于历史背景。\n\n'+readme.read_text(encoding='utf-8'),encoding='utf-8')
    manifest={str(p.relative_to(STAGE)).replace('\\','/'):sha(p) for p in STAGE.rglob('*') if p.is_file() and p.name!='manifest.json'}
    write(STAGE/'manifest.json',manifest)
    changed=[p for p,h in manifest.items() if original.get(p)!=h]
    scientific=[p for p in changed if p.startswith('cpmodel/') or p in ('data/munneke_parameters.json','data/respiratory_parameters.json','data/original_circulation.json','data/config.json')]
    if scientific:raise ValueError('不允许科学源文件改变：'+str(scientific))
    write(ROOT/'release_manifest.json',dict(accepted=True,references=refs,verification_sha256=sha(ROOT/'release_verification.json'),
        staged_manifest_sha256=sha(STAGE/'manifest.json'),changed_files=changed,scientific_files_unchanged=True,production_updated=False))
    print(json.dumps(dict(staged=True,files=len(manifest),changed=len(changed),scientific_files_unchanged=True),ensure_ascii=False))
