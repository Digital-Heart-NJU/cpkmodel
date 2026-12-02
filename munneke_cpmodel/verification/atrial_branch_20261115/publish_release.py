"""对已通过审查和真实运行的副本作可逆部署，完整备份所有变更文件。"""
from pathlib import Path
import hashlib,json,shutil
ROOT=Path(__file__).resolve().parent;STAGE=ROOT/'release_staging'
PRODUCTION=Path('D:/data/OneDrive/Desktop/cpmodel');BACKUP=ROOT/'production_before'
def read(path):return json.loads(Path(path).read_text(encoding='utf-8'))
def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def write(path,obj):Path(path).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')

if __name__=='__main__':
    for name in ('release_verification.json','parameter_audit.json','staged_reference_validation.json','staged_cli_verification.json','review_resolution.json'):
        if read(ROOT/name).get('accepted') is not True:raise ValueError('部署必需证据未过：'+name)
    if read(ROOT/'staged_test_status.json').get('exit_code')!=0:raise ValueError('待发布测试未过')
    release=read(ROOT/'release_manifest.json')
    if sha(ROOT/'release_verification.json')!=release['verification_sha256'] or sha(STAGE/'manifest.json')!=release['staged_manifest_sha256']:
        raise ValueError('已审查的部署副本/验证身份已变化')
    old=read(BACKUP/'manifest.json');new=read(STAGE/'manifest.json')
    if set(old)-set(new):raise ValueError('本轮不允许移除原登记文件')
    if sha(PRODUCTION/'manifest.json')!=sha(BACKUP/'manifest.json') or any(sha(PRODUCTION/p)!=h for p,h in old.items()):
        raise ValueError('正式文件在计算后被其他修改，拒绝覆盖')
    if any(sha(STAGE/p)!=h for p,h in new.items()):raise ValueError('待发布清单校验失败')
    paths=[p for p,h in new.items() if old.get(p)!=h]+['manifest.json']
    for relative in paths:
        target=(PRODUCTION/relative).resolve();source=(STAGE/relative).resolve();backup=(BACKUP/relative).resolve()
        if not target.is_relative_to(PRODUCTION.resolve()) or not source.is_relative_to(STAGE.resolve()) or not backup.is_relative_to(BACKUP.resolve()):
            raise ValueError('清单路径越界')
        if relative not in old and relative!='manifest.json' and target.exists():raise ValueError('目标有未登记文件：'+relative)
        if target.exists():
            backup.parent.mkdir(parents=True,exist_ok=True)
            if backup.exists() and sha(backup)!=sha(target):raise ValueError('备份冲突：'+relative)
            if not backup.exists():shutil.copy2(target,backup)
    copied=[]
    try:
        for relative in paths:
            target=PRODUCTION/relative;target.parent.mkdir(parents=True,exist_ok=True)
            copied.append(relative) # 包含可能已开始但未成功返回的写入，异常时也恢复该原件。
            shutil.copy2(STAGE/relative,target)
        identity={p:sha(PRODUCTION/p)==h for p,h in new.items()}
        if not all(identity.values()):raise ValueError('部署写后身份不符')
    except Exception:
        # 只恢复覆盖过的已登记文件；新文件保留并报告，不做递归删除。
        for relative in copied:
            backup=BACKUP/relative
            if backup.is_file():shutil.copy2(backup,PRODUCTION/relative)
        raise
    write(ROOT/'publication.json',dict(accepted=True,changed_files=paths,verified_files=len(new),
        destination=str(PRODUCTION),backup=str(BACKUP),all_original_scientific_files_unchanged=True))
    release['production_updated']=True;write(ROOT/'release_manifest.json',release)
    print(json.dumps(dict(deployed=True,verified_files=len(new),changed_files=len(paths),backup=str(BACKUP)),ensure_ascii=False))
