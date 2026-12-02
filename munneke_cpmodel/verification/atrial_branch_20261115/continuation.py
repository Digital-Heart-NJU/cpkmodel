"""同分支七参数最小改动与实际步验收；研究门/健康筛查明确分开。"""
from worker import *
from concurrent.futures import ProcessPoolExecutor,as_completed
from scipy.optimize import linprog
from model_trial import GUARD_RANGES
import multiprocessing

GLOBAL_LIMIT=np.array([.04,.30,.35,.25,.25,.30,.08])
STEP_LIMIT=np.array([.01,.08,.08,.06,.06,.08,.01])

def bounds(strict=True):
    b=dict(MAP=(85.,100.),CO_LV=(.95*j.BASE_TARGET['CO_LV'],1.05*j.BASE_TARGET['CO_LV']),
        RAP_end=(2.,6.),LAP_end=(6.,12.),mPAP_end=(10.,20.),**GUARD_RANGES,
        RA_AV_reverse_ml=(0.,.05),LA_AV_reverse_ml=(0.,.05))
    b['RA_Vmax']=(j.BASE_TARGET['RA_Vmax']+.15,GUARD_RANGES['RA_Vmax'][1])
    if strict:
        b['LA_Vmax']=(45.,.95*j.BASE_TARGET['LA_Vmax'])
        b['LA_venous_reverse_ml']=(0.,.9*j.BASE_TARGET['LA_venous_reverse_ml'])
        b['LA_venous_reverse_percent']=(0.,.9*j.BASE_TARGET['LA_venous_reverse_percent'])
    return b

def validity(minus,plus,base,labels):
    if not(minus['numeric_accepted'] and plus['numeric_accepted']):return False,None
    a,b,y=[np.array([s['summary'][k] for k in labels]) for s in (minus,plus,base)]
    stable=np.array([not k.endswith('_PatVmax_proxy') for k in labels]);scale=np.maximum(abs(y[stable]),1.)
    asym=float(np.linalg.norm((a[stable]+b[stable]-2*y[stable])/scale)/max(np.linalg.norm((b[stable]-a[stable])/scale),1e-12))
    branch=all(r['summary']['CO_LV']>=.85*base['summary']['CO_LV'] and r['summary']['MAP']<=1.4*base['summary']['MAP'] for r in (minus,plus))
    return branch and asym<=.35,asym

def initial_jacobian(base,labels):
    J=np.zeros((len(labels),7));active=[];audit=[]
    for idx,name in enumerate(j.PARAMETERS):
        folder=ROOT if idx in (0,6) else PREVIOUS;eps=.002 if idx in (0,6) else .02
        paths=[folder/f'probe_{idx}_{sign}/result.json' for sign in ('minus','plus')]
        minus,plus=[read(p) for p in paths];valid,asym=validity(minus,plus,base,labels)
        if valid:
            J[:,idx]=(np.array([plus['summary'][k] for k in labels])-np.array([minus['summary'][k] for k in labels]))/(2*eps);active.append(idx)
        audit.append(dict(parameter=name,epsilon=eps,valid=valid,asymmetry=asym,paths=[str(p) for p in paths],hashes=[f.sha(p) for p in paths]))
    f.save_json(ROOT/'initial_jacobian.json',dict(labels=labels,jacobian=J.tolist(),active=active,provenance=audit))
    return J,active

def objective(r):
    s=r['summary']
    return float(max(s['LA_Vmax']-.95*j.BASE_TARGET['LA_Vmax'],0)/5.+
        max(s['LA_venous_reverse_ml']-.9*j.BASE_TARGET['LA_venous_reverse_ml'],0)/2.+
        max(s['LA_venous_reverse_percent']-.9*j.BASE_TARGET['LA_venous_reverse_percent'],0)/2.)

def propose(base,J,labels,active,step_scale=1.):
    y=np.array([base['summary'][k] for k in labels]);x=np.asarray(base['x']);n=7
    lim=STEP_LIMIT*step_scale;lim[[i for i in range(7) if i not in active]]=0.
    low=np.maximum(-lim,-GLOBAL_LIMIT-x);high=np.minimum(lim,GLOBAL_LIMIT-x)
    def constraints(b):
        A=[];v=[]
        for k,(lo,hi) in b.items():
            if k.endswith('_PatVmax_proxy'):continue # 时相不适定代理只保留实际范围门，不以噪声导数驱动。
            i=labels.index(k);s=max(abs(y[i]),1.)
            A.extend([J[i]/s,-J[i]/s]);v.extend([(hi-y[i])/s,(y[i]-lo)/s])
        return np.array(A),np.array(v)
    signed=np.vstack([np.c_[np.eye(n),-np.eye(n)],np.c_[-np.eye(n),-np.eye(n)]])
    A,b=constraints(bounds(True));c=np.r_[np.zeros(n),1/np.maximum(lim,1e-9)]
    varbounds=list(zip(low,high))+[(0,float(t)) for t in lim]
    lp=linprog(c,A_ub=np.vstack([np.c_[A,np.zeros_like(A)],signed]),b_ub=np.r_[b,np.zeros(2*n)],bounds=varbounds,method='highs')
    strict=bool(lp.success)
    if not strict:
        A,b=constraints(bounds(False));keys=['LA_Vmax','LA_venous_reverse_ml','LA_venous_reverse_percent'];scales=[5.,2.,2.]
        G=np.array([J[labels.index(k)]/s for k,s in zip(keys,scales)])
        rhs=np.array([(bounds(True)[k][1]-base['summary'][k])/s for k,s in zip(keys,scales)])
        aa=np.vstack([np.c_[A,np.zeros((len(A),n+3))],np.c_[signed,np.zeros((2*n,3))],np.c_[G,np.zeros((3,n)),-np.eye(3)]])
        lp=linprog(np.r_[np.zeros(n),.001/np.maximum(lim,1e-9),np.ones(3)],A_ub=aa,b_ub=np.r_[b,np.zeros(2*n),rhs],
            bounds=varbounds+[(0,None)]*3,method='highs')
    if not lp.success:return None,dict(strict=strict,status=lp.status,message=lp.message)
    dx=lp.x[:n]
    return dx,dict(strict=strict,message=lp.message,predicted=dict(zip(labels,(y+J@dx).tolist())),step=dx.tolist())

def actual_protected(r):
    return r['numeric_accepted'] and r.get('pressure_protected',False) and r['research_checks']['preserve_CO'] and r['research_checks']['RA_nonregression']

def refresh(pool,base,labels,iteration):
    jobs=[];usable={}
    for idx in range(7):
        eps=.002 if idx in (0,6) else .01;x=np.asarray(base['x'])
        if np.any(x[idx]+np.array([-eps,eps])<-GLOBAL_LIMIT[idx]) or np.any(x[idx]+np.array([-eps,eps])>GLOBAL_LIMIT[idx]):continue
        usable[idx]=eps
        for sign in (-1,1):
            q=x.copy();q[idx]+=sign*eps;jobs.append((f'refresh_{iteration}_{idx}_{"plus" if sign>0 else "minus"}',q.tolist(),base['_record'],31.25,False))
    records={}
    for future in as_completed([pool.submit(run,job) for job in jobs]):
        r=future.result();records[r['name']]=r
    J=np.zeros((len(labels),7));active=[];audit=[]
    for idx,eps in usable.items():
        a,b=[records[f'refresh_{iteration}_{idx}_{s}'] for s in ('minus','plus')];valid,asym=validity(a,b,base,labels)
        if valid:
            J[:,idx]=(np.array([b['summary'][k] for k in labels])-np.array([a['summary'][k] for k in labels]))/(2*eps);active.append(idx)
        audit.append(dict(index=idx,valid=valid,asymmetry=asym))
    f.save_json(ROOT/f'refresh_{iteration}.json',dict(jacobian=J.tolist(),active=active,audit=audit))
    return J,active

if __name__=='__main__':
    manifest=source_capture('continuation')
    base=read(ROOT/'baseline/result.json');base['_record']=str(ROOT/'baseline/result.json')
    if not base['numeric_accepted']:raise ValueError('零变化控制无效')
    labels=list(bounds(True));J,active=initial_jacobian(base,labels);history=[];accepted=None;scale=1.;refresh_needed=False
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('spawn')) as pool:
        for iteration in range(1,7):
            if refresh_needed:J,active=refresh(pool,base,labels,iteration);refresh_needed=False
            dx,proposal=propose(base,J,labels,active,scale)
            if dx is None:
                history.append(dict(iteration=iteration,status='局部保护约束无方向',proposal=proposal));break
            if np.linalg.norm(dx)<1e-7:
                history.append(dict(iteration=iteration,status='局部步停滞',proposal=proposal));break
            f.save_json(ROOT/f'proposal_{iteration}.json',dict(anchor=base['_record'],anchor_x=base['x'],model=proposal,jacobian=J.tolist(),labels=labels))
            jobs=[(f'iteration_{iteration}_{n}',(np.asarray(base['x'])+factor*dx).tolist(),base['_record'],31.25,False) for n,factor in enumerate((1.,.5,.25),1)]
            results=[]
            for future in as_completed([pool.submit(run,job) for job in jobs]):
                r=future.result();r['_record']=str(ROOT/r['name']/'result.json');results.append(r)
                notice=dict(iteration=iteration,name=r['name'],numeric=r['numeric_accepted'])
                if r['numeric_accepted']:
                    notice.update(protected=actual_protected(r),research=r['research_accepted'],
                        summary={k:r['summary'][k] for k in ('MAP','CO_LV','RA_Vmax','LA_Vmax','LA_venous_reverse_ml','LA_venous_reverse_percent')})
                else:notice['error']=r.get('error')
                print(json.dumps(notice,ensure_ascii=False),flush=True)
            good=[r for r in results if actual_protected(r) and objective(r)<objective(base)-1e-4]
            if not good:
                history.append(dict(iteration=iteration,status='实际保护/改善未通过',anchor=base['_record'],proposal=proposal));scale*=.5;refresh_needed=True
                f.save_json(ROOT/'continuation_history.json',history);continue
            chosen=min(good,key=objective);actual_dx=np.asarray(chosen['x'])-np.asarray(base['x'])
            oldy=np.array([base['summary'][k] for k in labels]);newy=np.array([chosen['summary'][k] for k in labels]);predicted=J@actual_dx
            stable=np.array([not k.endswith('_PatVmax_proxy') for k in labels]);normal=np.maximum(abs(oldy),1.)
            error=float(np.linalg.norm((newy-oldy-predicted)[stable]/normal[stable])/max(np.linalg.norm((newy-oldy)[stable]/normal[stable]),1e-12))
            history.append(dict(iteration=iteration,status='实际保护通过，沿此完整锚点延续',chosen=chosen['name'],objective=objective(chosen),model_error=error))
            f.save_json(ROOT/'continuation_history.json',history)
            if chosen['research_accepted']:accepted=chosen;break
            if np.dot(actual_dx,actual_dx)>1e-16:J+=np.outer(newy-oldy-predicted,actual_dx)/np.dot(actual_dx,actual_dx)
            base=chosen;refresh_needed=error>.20;scale=1. if error<.20 else .5
    f.save_json(ROOT/'selection.json',dict(selected=None if accepted is None else accepted['name'],
        checkpoint=None if accepted is None else accepted['checkpoint'],history=history,
        research_accepted=accepted is not None,nominal_health_screens_waived=False,
        user_scope='沿用压力优先/保留RA名义筛查失败，但研究门RA不得低于原参考'))
    if not verify_sources(manifest):raise ValueError('延续期间实际源码或默认参考变化')
    f.save_json(ROOT/'continuation_sources_after.json',dict(unchanged=True))
