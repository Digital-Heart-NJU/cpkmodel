"""以原MATLAB/OdeCA产生的独立整搏轨迹核对Python原坐标推进。"""
from pathlib import Path
import hashlib
import os
import numpy as np
from scipy.io import loadmat
from cpmodel.heart_fast import FastMunnekeHeart
from cpmodel.state_coordinates import encode, decode, derivative
from cpmodel.model import save_json

root=Path(__file__).resolve().parent
output=Path(os.environ.get('CPMODEL_VERIFICATION_OUT',root.parents[1]/'runs/original_trajectory_check'))
output.mkdir(parents=True,exist_ok=True)
inputs=loadmat(root/'trajectory_input.mat',simplify_cells=True)
qref,period=8.5e-5,.85
report={'scope':'相同初态、原PRef端口压力轨迹、自主呼吸胸膜压输入的去冠脉四腔整搏；独立MATLAB原函数+原坐标/OdeCA',
        'full_unmodified_coronary_model_equivalence':False,'cases':[]}
for us in [500,250,125]:
    ref=loadmat(root/f'original_trajectory_{us}us.mat',simplify_cells=True)
    dt=us*1e-6
    heart=FastMunnekeHeart()
    def rhs(t,z):
        x=decode(z,qref,period)
        ports=np.array([np.interp(t,inputs['boundary_time'],inputs['boundary_ports'][:,j]) for j in range(4)])
        ppl=float(np.interp(t,inputs['respiratory_time'],inputs['respiratory_ppl']))
        cardiac=heart.evaluate(t,x[18:],ports,ppl,dt)
        f=np.zeros(70);f[18:]=cardiac['derivative']
        return derivative(x,f,qref,period)
    x=np.full(70,1e-5);x[18:]=inputs['initial_heart']
    z=encode(x,qref,period)
    states=[x[18:].copy()]
    time=0.
    first=rhs(time,z);time+=dt;next_=rhs(time,z+first*dt)
    g=.5*(first+next_);z=z+g*dt
    states.append(decode(z,qref,period)[18:])
    for step in range(2,round(period/dt)+1):
        time+=dt
        f=rhs(time,z+g*dt);g=(g+2*f)/3;z=z+g*dt
        states.append(decode(z,qref,period)[18:])
    states=np.array(states)
    pressure=[]
    for t,x in zip(ref['time'],states):
        ports=np.array([np.interp(t,inputs['boundary_time'],inputs['boundary_ports'][:,j]) for j in range(4)])
        ppl=float(np.interp(t,inputs['respiratory_time'],inputs['respiratory_ppl']))
        pressure.append(heart.evaluate(t,x,ports,ppl,dt)['pressure_mmhg'])
    pressure=np.asarray(pressure)
    errors={
        'pressure_mmhg':float(np.max(abs(pressure-ref['pressure']))),
        'volume_ml':float(np.max(abs(states[:,:4]-ref['states'][:,:4]))*1e6),
        'flow_ml_s':float(np.max(abs(states[:,46:]-ref['states'][:,46:]))*1e6),
        'C':float(np.max(abs(states[:,6:26]-ref['states'][:,6:26]))),
        'Lsi_um':float(np.max(abs(states[:,26:46]-ref['states'][:,26:46]))),
        'TriSeg_volume_m3':float(np.max(abs(states[:,4]-ref['states'][:,4]))),
        'junction_radius_m':float(np.max(abs(states[:,5]-ref['states'][:,5]))),
    }
    limits=dict(pressure_mmhg=1e-6,volume_ml=1e-6,flow_ml_s=1e-5,C=1e-7,
                Lsi_um=1e-8,TriSeg_volume_m3=1e-12,junction_radius_m=1e-10)
    passed=all(errors[k]<=limits[k] for k in errors)
    entry=dict(dt_us=us,samples=len(states),passed=passed,max_absolute_errors=errors,limits=limits,
               matlab_sha256=hashlib.sha256((root/f'original_trajectory_{us}us.mat').read_bytes()).hexdigest())
    report['cases'].append(entry)
    np.savez_compressed(output/f'python_trajectory_{us}us.npz',time=ref['time'],states=states,pressure=pressure)
    print(entry,flush=True)
report['passed']=all(c['passed'] for c in report['cases'])
save_json(output/'trajectory_verification.json',report)
if not report['passed']:raise SystemExit(1)
