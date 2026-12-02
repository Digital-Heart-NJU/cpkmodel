"""在运行/审查完成后封存额外证据，严格不把runs缓存加入发布清单。"""
from pathlib import Path
import hashlib,json,shutil
ROOT=Path(__file__).resolve().parent;STAGE=ROOT/'release_staging'
def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,obj):Path(path).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

if __name__=='__main__':
    for name in ('review_resolution.json','auxiliary_identity_recheck.json','staged_reference_validation.json','staged_cli_verification.json'):
        if read(ROOT/name).get('accepted') is not True:raise ValueError('封存前证据未过：'+name)
    if read(ROOT/'staged_test_status.json').get('exit_code')!=0:raise ValueError('完整测试未过')
    manifest=read(STAGE/'manifest.json');evidence=STAGE/'verification/atrial_branch_20261115'
    names=['REPORT.md','parameter_audit.json','blood_distribution.json','pressure_comparison.png','pv_comparison.png','atrial_volume_flow.png',
        'auxiliary_policy_sources_before_audit.json','auxiliary_reevaluation_sources_before.json','auxiliary_identity_recheck.json',
        'release_verification_before_identity_recheck.json','release_verification.json','review_resolution.json',
        'staged_reference_validation.json','staged_cli_verification.json','staged_test_status.json',
        'validate_release.py','publish_release.py','seal_release.py','auxiliary_identity.py','complete_coverage.py',
        'coverage_amendment.json','coverage_amendment_sources_before.json']
    for name in names:
        dest=evidence/name;shutil.copy2(ROOT/name,dest);manifest[str(dest.relative_to(STAGE)).replace('\\','/')]=sha(dest)
    for name in ('phase_convergence.py','reassess_phase_verification.py','release_policy.py'):
        dest=evidence/name;shutil.copy2(ROOT.parent/'pressure_correction_20261114'/name,dest)
        manifest[str(dest.relative_to(STAGE)).replace('\\','/')]=sha(dest)
    for dt in (31.25,15.625):
        dest=evidence/f'fullgrid_{dt:g}us_before_coverage.json'
        shutil.copy2(ROOT/f'verify_{dt:g}us/result_research_before_coverage.json',dest)
        manifest[str(dest.relative_to(STAGE)).replace('\\','/')]=sha(dest)
    if any(sha(STAGE/p)!=h for p,h in manifest.items()):raise ValueError('封存文件身份不符')
    write(STAGE/'manifest.json',manifest)
    release=read(ROOT/'release_manifest.json');release['staged_manifest_sha256']=sha(STAGE/'manifest.json')
    release['verification_sha256']=sha(ROOT/'release_verification.json');release['sealed_files']=len(manifest)
    original=read(ROOT/'original_default_manifest.json')
    release['changed_files']=[p for p,h in manifest.items() if original.get(p)!=h]
    write(ROOT/'release_manifest.json',release)
    print(json.dumps(dict(sealed=True,files=len(manifest),no_runtime_cache_packaged=not any(p.startswith('runs/') for p in manifest)),ensure_ascii=False))
