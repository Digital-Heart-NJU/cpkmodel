"""离线导出产物完整性检查与来源哈希记录，不调用生产移植公式。"""
import hashlib, json, math
from pathlib import Path
root = Path(__file__).resolve().parents[1]
package = root / 'package'
refpath = package / 'tests/fixtures/arts2024_reference.json'
parpath = package / 'data/arts2024_parameters.json'
par=json.loads(parpath.read_text(encoding='utf-8'))
ref=json.loads(refpath.read_text(encoding='utf-8'))
assert ref['parameters'] == par
assert len(ref['cases']) == 5
assert ref['component_chamber_order'] == ['La','Ra']
assert par['initial']['Xb'] == [0.1]*5
assert par['initial']['Lsi'] == [2.1]*5
assert par['timings']['tDep'] == par['timings']['normal_tDep']
assert par['timings']['PNew_tDep'][1] != par['timings']['normal_tDep'][1]
count=0
nulls=[]
def walk(value, path=''):
    global count
    if isinstance(value, dict):
        for k,v in value.items(): walk(v,path+'.'+k)
    elif isinstance(value, list):
        for k,v in enumerate(value): walk(v,path+f'[{k}]')
    elif isinstance(value, (int,float)):
        assert math.isfinite(value), (path,value)
        count+=1
    elif value is None:
        nulls.append(path)
walk(ref)
assert not nulls, nulls
manifest={
 '说明':'固定提交原始MATLAB源码与离线参考SHA256；只作组件验证，未运行完整MATLAB循环。',
 'commit':par['source']['commit'],
 'matlab':'25.2.0.2998904 (R2025b)',
 'numeric_finite_count':count,
 'reference_cases':len(ref['cases']),
 'sha256':{},
}
paths=sorted((package/'third_party/Arts2024ContractionModel/CircAdaptXC07').glob('*.m'))
paths += [parpath,refpath,root/'reference/export_arts2024_reference.m',root/'reference/arts2024_PNew_original.mat',root/'reference/arts2024_reference_input_normal.mat']
for p in paths:
    manifest['sha256'][p.relative_to(root).as_posix()]=hashlib.sha256(p.read_bytes()).hexdigest()
(root/'reference/reference_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print(json.dumps({'状态':'通过','有限数值数量':count,'参考案例':len(ref['cases']),'源码文件数量':len(paths)-5},ensure_ascii=False))
