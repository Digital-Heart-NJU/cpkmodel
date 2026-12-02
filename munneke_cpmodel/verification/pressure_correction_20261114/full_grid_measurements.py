"""完整积分网格测量事件，图形保留原2.5ms采样；不改变推进方程或时序。"""
import numpy as np
from numba import njit
import cpmodel.calibration as calibration
from cpmodel.model import odeca_beat,beat_data,beat_metrics,blood_error_limit_ml
from cpmodel.original_circulation import artven_mechanics
from cpmodel.settings import PA
from feasibility import observations as display_observations
from model_trial import pressure_acceptance
from measurement_grid import pressure_at_volume_peak
from cpmodel.heart_fast import _evaluate_core
import cpmodel.solver_fast as fast

@njit(cache=True)
def source_pressure_grid(time,states,ppl,dt,hp):
    p,ptw,dead,vw,delay,period,rho,p0,bag,valve,ports=hp
    out=np.empty((len(time),5))
    for i in range(len(time)):
        values=_evaluate_core(time[i],states[i,18:70],np.zeros(4),ppl[i],dt,
            p,ptw,dead,vw,delay,period,rho,p0,bag,valve,ports)
        out[i,:4]=values[1]/PA;out[i,4]=values[7]/PA
    return out

def full_grid_beat(model,state):
    """原融合核完整输出，原Python包装仅重建显示点，事件量用同一材料核批量计算。"""
    original=fast._beat_core;captured=[]
    stride=round(model.config['output_interval_s']/model.dt)
    def capture(*args):
        raw=original(*args);captured.append((raw,args[3].copy(),args[8]))
        return tuple(a[::stride] for a in raw)
    interval=model.config['output_interval_s']
    try:
        fast._beat_core=capture;model.config['output_interval_s']=model.dt
        t,s=odeca_beat(model,state);display=beat_data(model,t,s)
    finally:
        fast._beat_core=original;model.config['output_interval_s']=interval
    (time,states,nodes,qav,tubes),ppl,hp=captured[0]
    source=source_pressure_grid(time,states,ppl,model.dt,hp)
    full=dict(time=time,states=states,cardiac_volume=states[:,18:22]*1e6,
        node_pressure=nodes[:,0,fast.HEART_NODES[:4]]/PA,
        vascular_pressure=nodes[:,0]/PA,ppl=ppl,
        cardiac_pressure=source[:,:4],pericardial_pressure=source[:,4],artven_flow=qav*1e6,
        tube_q_prox=tubes[:,10],tube_q_dist=tubes[:,11],tube_area=tubes[:,1],tube_ptrans=tubes[:,0],
        tube_impedance=.5*(tubes[:,2]+tubes[:,3]))
    return display,full

def event_metrics(d,m):
    t=d['time'];av=m.vascular.av
    pa=artven_mechanics(d['states'][:,8],av['Len'][4],av['p0'][0,4],av['A0'][0,4],av['k'][0,4],m.vascular.rho)[0]/PA+d['ppl']
    rows=[]
    for key in ['node_pressure','cardiac_pressure']:
        row={}
        for j,ch in enumerate(['RA','LA','LV','RV']):
            v=d['cardiac_volume'][:,j];p=d[key][:,j];vmax,vmin=float(v.max()),float(v.min())
            pressure,time=pressure_at_volume_peak(t,v,p)
            row.update({ch+'_Vmax':vmax,ch+'_Vmin':vmin,ch+'_EF':100*(vmax-vmin)/vmax,
                ch+'_Pmax':float(p.max()),ch+'_Pmin':float(p.min()),ch+'_PatVmax_proxy':pressure})
            if ch in ['LV','RV']:
                walls=[2,3] if ch=='LV' else [3,4]
                activation=float(m.heart.activation_delay_s[np.isin(m.heart.patch_to_wall,walls)].min())
                row[ch+'_Ppreactivation']=float(np.interp(activation,t,p))
        pressure=d['vascular_pressure'][:,8] if key=='node_pressure' else pa
        row.update(PA_Pmax=float(pressure.max()),PA_Pmin=float(pressure.min()),
            Ao_Pmax=float(d['vascular_pressure'][:,14].max()),Ao_Pmin=float(d['vascular_pressure'][:,14].min()))
        rows.append(row)
    return rows

def common_period_full_grid(model,state):
    if model.facp_control!=1. or model.pleural_fraction!=1.:raise ValueError('冻结验收必须关闭校正并完整接入胸膜压')
    rows=[];events=[];initial_blood=float(state[:22].sum());max_error=0.
    air0=float(state[70:74].sum());ledger0=float(state[76]);chest0=float(state[74]-state[71:74].sum())
    air_error=0.;chest_error=0.;minimum=float(state[:22].min()*1e6)
    for beat in range(100):
            display,d=full_grid_beat(model,state);s=d['states']
            max_error=max(max_error,float(np.max(abs(s[:,:22].sum(axis=1)-initial_blood))*1e6))
            air_error=max(air_error,float(np.max(abs(s[:,70:74].sum(axis=1)-air0-(s[:,76]-ledger0)))))
            chest_error=max(chest_error,float(np.max(abs(s[:,74]-s[:,71:74].sum(axis=1)-chest0))))
            minimum=min(minimum,float(s[:,:22].min()*1e6))
            events.append(event_metrics(d,model))
            reduced={k:v.copy() for k,v in display.items()};reduced['time']+=beat*model.period
            rows.append({k:v[int(beat>0):] for k,v in reduced.items()});state=s[-1].copy()
    joined={k:np.concatenate([r[k] for r in rows]) for k in rows[0]}
    metric=beat_metrics(joined,85.)
    metric.update(max_blood_volume_error_ml=max_error,integration_coordinates=model.integration_coordinates,
        initial_blood_volume_ml=initial_blood*1e6,blood_volume_error_limit_ml=blood_error_limit_ml(model,initial_blood,85.),
        max_air_volume_error_L=air_error,max_chest_invariant_error_L=chest_error,
        minimum_blood_compartment_volume_ml=minimum,
        relative_LV_RV_output_difference=abs(np.diff(metric['LV_RV_CO_L_min'])[0])/calibration.TARGET_Q,
        pressure_target_relative_error=abs(metric['baroreceptor_pressure_mmhg']/calibration.TARGET_P-1),
        flow_target_relative_error=abs(np.mean(metric['LV_RV_CO_L_min'])/calibration.TARGET_Q-1))
    labels=list(events[0][0]);joined['measurement_labels']=np.array(labels)
    joined['measurement_node_metrics']=np.array([[r[0][k] for k in labels] for r in events])
    joined['measurement_source_metrics']=np.array([[r[1][k] for k in labels] for r in events])
    joined['measurement_grid_s']=np.array(model.dt)
    return state,joined,metric

def observations(d,m):
    o=display_observations(d,m)
    o['display_grid_beat_metrics']=o['beat_metrics'].copy()
    o['display_grid_source_beat_metrics']=o['source_beat_metrics'].copy()
    o['display_grid_pressure_checks']=pressure_acceptance(o)
    labels=[str(k) for k in d['measurement_labels']]
    o['beat_metrics']={k:float(v) for k,v in zip(labels,d['measurement_node_metrics'].mean(axis=0))}
    o['source_beat_metrics']={k:float(v) for k,v in zip(labels,d['measurement_source_metrics'].mean(axis=0))}
    o['measurement_grid_s']=float(d['measurement_grid_s'])
    o['Vmax_pressure_definition']='完整积分网格三点局部二次最大容积时相，压力局部线性插值；仍是代理，不等同临床EDP'
    return o

def install():
    calibration.common_period=common_period_full_grid
