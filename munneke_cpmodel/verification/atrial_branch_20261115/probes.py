from worker import *
from concurrent.futures import ProcessPoolExecutor,as_completed
import multiprocessing

if __name__=='__main__':
    previous=read(PREVIOUS/'targets.json')
    f.save_json(ROOT/'targets.json',dict(previous_targets_sha256=f.sha(PREVIOUS/'targets.json'),
        baseline=previous['baseline'],research=dict(RA_nonregression_ml=j.BASE_TARGET['RA_Vmax'],
            LA_Vmax_upper_ml=.95*j.BASE_TARGET['LA_Vmax'],PV_reverse_volume_upper_ml=.9*j.BASE_TARGET['LA_venous_reverse_ml'],
            PV_reverse_fraction_upper_percent=.9*j.BASE_TARGET['LA_venous_reverse_percent'],
            CO_range=[.95*j.BASE_TARGET['CO_LV'],1.05*j.BASE_TARGET['CO_LV']]),
        nominal_RA_screen_lower_ml=55.8,nominal_screen_is_not_waived=True,small_probe_log_step=.002,
        scope='研究版本与全健康筛查分开，沿用用户压力优先授权'))
    manifest=source_capture('small_probes');jobs=[('baseline',np.zeros(7).tolist(),str(initial_anchor()),31.25,False)]
    for idx in (0,6):
        for sign in (-1,1):
            x=np.zeros(7);x[idx]=sign*.002
            jobs.append((f'probe_{idx}_{"plus" if sign>0 else "minus"}',x.tolist(),str(initial_anchor()),31.25,False))
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context('spawn')) as pool:
        for future in as_completed([pool.submit(run,job) for job in jobs]):
            r=future.result();s=r.get('summary',{})
            print(json.dumps(dict(name=r['name'],numeric=r['numeric_accepted'],summary={k:s[k] for k in ('MAP','CO_LV','RA_Vmax','LA_Vmax','LA_venous_reverse_ml','LA_venous_reverse_percent') if k in s},error=r.get('error')),ensure_ascii=False),flush=True)
    f.save_json(ROOT/'small_probes_sources_after.json',dict(unchanged=verify_sources(manifest)))
    if not verify_sources(manifest):raise ValueError('探测期间实际源码或默认参考变化')
