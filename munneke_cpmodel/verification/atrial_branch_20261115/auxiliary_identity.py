"""如实补充辅助验收脚本身份，前期缺口不回填；新进程重评纯观测/发布门。"""
from pathlib import Path
from datetime import datetime,timezone
import argparse,hashlib,json
ROOT=Path(__file__).resolve().parent;BASE=ROOT.parent/'pressure_correction_20261114'
def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,obj):Path(path).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def capture():
    files=[BASE/name for name in ('phase_convergence.py','reassess_phase_verification.py','release_policy.py')]
    files += [ROOT.parent/'atrial_factorial_20261115/new_dynamic_15.625us/result_v2.json']
    installed=Path('D:/data/OneDrive/Desktop/cpmodel');manifest=read(installed/'manifest.json');historical={}
    for path in files[:2]:
        relative='verification/pressure_correction_20261114/'+path.name
        historical[path.name]=sha(path)==sha(installed/relative)==manifest[relative]
    r=dict(recorded_at_utc=datetime.now(timezone.utc).isoformat(),files={str(p):sha(p) for p in files},
        original_independent_run_already_started=True,
        full_grid_audit_not_yet_started=not (ROOT/'integration_grid_audit_sources_before.json').exists(),
        historical_installed_module_matches=historical,
        disclosure='此清单未在独立coarse/fine启动前建立，不回填为起点审计；完整网格审计与新进程纯观测重评另核前后身份')
    if not r['full_grid_audit_not_yet_started']:raise ValueError('补充记录已晚于audit开始，不能标成前审计')
    write(ROOT/'auxiliary_policy_sources_before_audit.json',r)

def recheck():
    import verify_outputs as v
    start=read(ROOT/'auxiliary_policy_sources_before_audit.json')
    if any(sha(p)!=h for p,h in start['files'].items()):raise ValueError('辅助算子/目标源已变化')
    stage=dict(recorded_at_utc=datetime.now(timezone.utc).isoformat(),files=dict(start['files']))
    stage['files'].update({str(p):sha(p) for p in ROOT.glob('*.py')})
    write(ROOT/'auxiliary_reevaluation_sources_before.json',stage)
    # 在有前后身份的独立进程中重算纯比较/既定政策，不改变原始轨迹和统计。
    raw=ROOT/'release_verification.json'
    if raw.exists():
        historical=ROOT/'release_verification_before_identity_recheck.json'
        if historical.exists():raise ValueError('重评前结果已备份，不覆盖')
        historical.write_bytes(raw.read_bytes())
    comparison=v.compare();decision=v.release_decision()
    target=read(ROOT/'targets.json')['baseline'];actual=read(ROOT.parent/'atrial_factorial_20261115/new_dynamic_15.625us/result_v2.json')['summary']
    unchanged=all(sha(p)==h for p,h in stage['files'].items())
    r=dict(accepted=unchanged and target==actual and comparison['accepted'] and decision['accepted'],
        unchanged=unchanged,targets_equal_actual_baseline=target==actual,
        audit_auxiliary_identity_unchanged=all(sha(p)==h for p,h in start['files'].items()),
        historical_module_matches=start['historical_installed_module_matches'],
        original_pre_coarse_identity_gap_preserved=True,reevaluated_in_fresh_process=True,
        old_result_preserved_as='release_verification_before_identity_recheck.json',
        complete_physics_trajectory_not_rerun=True)
    write(ROOT/'auxiliary_identity_recheck.json',r);print(json.dumps(r,ensure_ascii=False))
    if not r['accepted']:raise ValueError('补充纯观测重评未通过')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['capture','recheck']);args=parser.parse_args()
    capture() if args.stage=='capture' else recheck()
