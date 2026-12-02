"""从固定PRef抽取原血管适应目标；不执行拟合或更新生产几何。"""
from pathlib import Path
import hashlib,json
import numpy as np
from scipy.io import loadmat
ROOT=Path(__file__).resolve().parents[2]
path=ROOT/'third_party/Munneke2023/PRef.mat'
p=loadmat(path,simplify_cells=True)['P']
source=json.loads((ROOT/'data/original_circulation.json').read_text(encoding='utf-8'))
ti=source['provenance']['source_tube_indices0']
convert=lambda value:np.asarray(value).tolist()
out={'schema_version':1,'source':{'file':'third_party/Munneke2023/PRef.mat','sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'tube_indices0':ti},
     'formula':{'artven_feedback':.15,'tube_feedback':.20,'critical_small_area_m2':.7698e-6,'mode':'原AdaptRest仅Diameter；不适应壁量、心肌、心包或阀口'},
     'ArtVen':{'Name':source['ArtVen']['Name'],**{k:convert(p['ArtVen']['Adapt'][k]) for k in ['vImpact','vFlowMean','WallStress']}},
     'Tube':{'Name':source['Tube']['Name'],**{k:convert(p['Tube']['Adapt'][k][ti]) for k in ['vImpact','vFlowMean','WallStress']}}}
(ROOT/'data/vascular_adaptation_parameters.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
print('已提取5对ArtVen与8条Tube原适应目标')
