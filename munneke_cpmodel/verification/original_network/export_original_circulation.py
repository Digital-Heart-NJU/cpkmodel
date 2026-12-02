"""从固定Munneke PRef导出无冠脉ArtVen/Tube原参数；不执行拟合。"""
from pathlib import Path
import json, hashlib
import numpy as np
from scipy.io import loadmat
BASE=Path(__file__).resolve().parents[1]
PKG=BASE/'package'
SRC=PKG/'third_party/Munneke2023/PRef.mat'
p=loadmat(SRC,simplify_cells=True)['P']
def native(x):
 if isinstance(x,dict): return {k:native(v) for k,v in x.items()}
 if isinstance(x,np.ndarray): return x.tolist()
 if isinstance(x,np.generic): return x.item()
 return x
cn=['CaAr','CaVe','BrAr','BrVe','CeAr','CeVe','FeAr','FeVe','PuAr','PuVe','Ra','La','Lv','Rv']
nn=cn+['Ao','Vc']
tn=['AoBrAr','BrArCaAr','BrArCeAr','CeArFeAr','VcBrVe','BrVeCaVe','BrVeCeVe','CeVeFeVe']
vn=['VcRa','PuVeLa','LvAo','RvPuAr','RaRv','LaLv']
ci=[list(p['Cavity']['Name']).index(n) for n in cn]
ti=[list(p['Tube']['Name']).index(n) for n in tn]
vi=[list(p['Valve']['Name']).index(n) for n in vn]
ni=[list(p['Node']['Name']).index(n) for n in nn]
index={n:i for i,n in enumerate(nn)}
av={k:p['ArtVen'][k] for k in ['Name','Len','p0','A0','AWall','k','p0AV','q0AV','kAV','Adapt']}
av['source_q0AV']=av['q0AV'].copy()
av['q0AV']=av['q0AV'].copy(); av['q0AV'][:4]*=p['General']['q0']/sum(av['q0AV'][:4]); av['q0AV'][4]=p['General']['q0']
av.update(n=5,iCavity=np.arange(0,10,2),iNode=np.arange(0,10,2))
tube={k:np.asarray(p['Tube'][k])[ti] for k in ['Len','p0','A0','AWall','k']}
tube.update(Name=tn,n=8,iNodeProx=[index[p['Node']['Name'][i-1]] for i in p['Tube']['iNodeProx'][ti]],iNodeDist=[index[p['Node']['Name'][i-1]] for i in p['Tube']['iNodeDist'][ti]])
valve={k:np.asarray(p['Valve'][k])[vi] for k in ['Len','AOpen','ALeak']}
valve.update(Name=vn,n=6,iNodeProx=[index[p['Node']['Name'][i-1]] for i in p['Valve']['iNodeProx'][vi]],iNodeDist=[index[p['Node']['Name'][i-1]] for i in p['Valve']['iNodeDist'][vi]],AvValves=[5,4],AvWalls=[2,4])
history={k:np.asarray(p['Tube'][k])[:,ti] for k in ['q','pL','pR','uP','uD']}
history.update(t=p['t'],TauL=p['Tube']['TauL'][ti],TauR=p['Tube']['TauR'][ti])
initial=dict(cavity_V=p['Cavity']['V'][-1,ci],tube_V=p['Tube']['V'][-1,ti],valve_q=p['Valve']['q'][-1,vi],source_time_s=float(p['t'][-1]),source_row=-1)
output=dict(schema_version=1,units='SI: m, m3, s, Pa, kg',index_base=0,
 General={k:p['General'][k] for k in ['dt','Dt','tCycle','tCycleRest','RhoB','EtaB','p0','q0','FacpControl','AdaptFeedback','TauAv','TimeFac']},
 ArtVen=av,Tube=tube,Valve=valve,Cavity=dict(Name=cn,n=14,iNode=list(range(14))),Node=dict(Name=nn,n=16,iBaro=2),
 Thorax=dict(cavity_indices0=[8,9,10,11,12,13],tube_indices0=[0,2,4,6],vascular_cavity_indices0=[8,9],source='PRef.Bag Thorax，含嵌套Peri；只剪除冠脉。Ao/Vc为零容积节点'),
 initial=initial,history=history,
 source_blood_volume=dict(noncoronary_cavity_m3=float(sum(initial['cavity_V'])),noncoronary_tube_m3=float(sum(initial['tube_V'])),noncoronary_total_m3=float(sum(initial['cavity_V'])+sum(initial['tube_V'])),original_cavity_m3=float(sum(p['Cavity']['V'][-1])),original_tube_m3=float(sum(p['Tube']['V'][-1])),original_intramyocardial_m3=float(sum(p['CorArtVen']['VMyo'][-1])),removed_volume_not_redistributed=True),
 feedback=dict(systemic_indices0=[0,1,2,3],pulmonary_indices0=[4],q0AV_normalization='原四器官q0AV比例归一至General.q0=85e-6；肺q0AV=85e-6',FacpControl='(mean(pNode[:,iBaro])/General.p0)**AdaptFeedback；每搏Adapt一次，当前搏常数',node_flow='系统和肺均使用DqCav[:,arterial]-=qAV*FacpControl；DqCav[:,venous]+=qAV/FacpControl。控制通过不守恒总血量调整压力；Fac=1时严格守恒',p0AV_update='仅系统：p0AV *= exp(AdaptFeedback*(1-mean(qSy)/q0Sy))**(-1/kAV)/FacpControl；肺p0AV固定不更新',q0AV_update='每搏按原器官比例重分配总General.q0；无冠脉时冠脉目标流量项为0',matching='必须按原顺序先读取q0AvSy，再重设q0AV，再计算反馈。无冠脉归一后q0AV不变；FacpControl取BrAr节点而非Ao或平均四动脉',delay_update='TubeDelays仅在已接受整步更新，更新当前与下一行，末行与首行循环；RHS中不更新缓存'),
 provenance=dict(source=str(SRC.relative_to(PKG)).replace('\\','/'),sha256=hashlib.sha256(SRC.read_bytes()).hexdigest(),source_tube_indices0=ti,source_cavity_indices0=ci,source_valve_indices0=vi,source_node_indices0=ni,initial='PRef末态；四腔与munneke_parameters初态一致；VcRa取原VcRa，不汇入CsRa；冠脉血量直接移除不重分配',history='PRef完整末搏，850点，保留q,pL,pR,uP,uD原SI值及TauL/R；不按q0归一缩放缓存',assumption='删除冠脉后以原非冠脉流量比例恢复全身目标85e-6，为明确网络缩减假设，不声称切除后初态稳态'))
(PKG/'data/original_circulation.json').write_text(json.dumps(native(output),ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(native(output['source_blood_volume']),ensure_ascii=False,indent=2))
print('q0AV',av['q0AV']); print('JSON bytes',(PKG/'data/original_circulation.json').stat().st_size)
