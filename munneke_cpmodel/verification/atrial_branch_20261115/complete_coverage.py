"""原发布门拦截后补齐主动脉两项范围检查，原始轨迹和失败结果完整保留。"""
from worker import *

def data(path):
    with np.load(path,allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}

if __name__=='__main__':
    capture=source_capture('coverage_amendment')
    meta=read(ROOT/'original_default_metadata.json')
    limits={k:meta['original_health_screen_ranges'][k] for k in ('Ao_Pmax','Ao_Pmin')}
    if limits!={'Ao_Pmax':[100.,140.],'Ao_Pmin':[60.,90.]}:raise ValueError('主动脉原范围不符')
    reports=[]
    for dt in (31.25,15.625):
        folder=ROOT/f'verify_{dt:g}us';path=folder/'result_research.json';r=read(path)
        backup=folder/'result_research_before_coverage.json'
        if backup.exists():raise ValueError('原覆盖缺口结果已备份，不覆盖')
        backup.write_bytes(path.read_bytes())
        m=f.make_model(dt);f.load_checkpoint(r['checkpoint'],m)
        d=data(folder/'full_last_period.npz');display=f.fg.display_observations(d,m)
        values={}
        for key,(lo,hi) in limits.items():
            full=float(r['observations']['beat_metrics'][key]);shown=float(display['beat_metrics'][key]);source=float(r['observations']['source_beat_metrics'][key])
            r['pressure_checks'][key]=lo<=full<=hi
            r['observations']['display_grid_pressure_checks'][key]=lo<=shown<=hi
            r['observations']['legacy_source_checks'][key]=lo<=source<=hi
            values[key]=dict(full=full,display=shown,source=source,range=[lo,hi])
        r['pressure_protected']=all(v for k,v in r['pressure_checks'].items() if k!='RA_Vmax')
        r['research_accepted']=r['numeric_accepted'] and r['pressure_protected'] and all(r['research_checks'].values())
        r['all_health_screens_accepted']=all(r['pressure_checks'].values())
        r['failed_health_screens']=[k for k,v in r['pressure_checks'].items() if not v]
        r['coverage_amendment']=dict(original_derived_result_sha256=f.sha(backup),
            detected_by='原release_policy生理检查覆盖不全异常',original_health_range_source_sha256=f.sha(ROOT/'original_default_metadata.json'),
            no_model_or_trajectory_change=True,values=values)
        f.save_json(path,r);reports.append(dict(dt_us=dt,passed=all(r['pressure_checks'][k] and r['observations']['display_grid_pressure_checks'][k] for k in limits),values=values))
    unchanged=verify_sources(capture)
    result=dict(accepted=all(r['passed'] for r in reports) and unchanged,all_original_ranges_retained=True,
        original_initial_screen_omission_disclosed=True,original_policy_failure_preserved=True,records=reports,source_unchanged=unchanged)
    f.save_json(ROOT/'coverage_amendment.json',result);print(json.dumps(result,ensure_ascii=False),flush=True)
    if not result['accepted']:raise ValueError('主动脉原门补充未通过')
