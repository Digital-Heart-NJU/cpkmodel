"""用户仅允许RA最大容积名义筛查保留失败，其余原门及数值门仍必需。"""
REQUIRED_HEALTH=set('MAP CO RAP LAP mPAP LV_Pmax RV_Pmax PA_Pmax PA_Pmin LV_PatVmax_proxy RV_PatVmax_proxy LV_EF RV_EF LV_Vmax LV_Vmin RV_Vmax RV_Vmin RA_Vmax RA_Vmin LA_Vmax LA_Vmin Ao_Pmax Ao_Pmin'.split())
REQUIRED_PHASE={f'{stage}.{kind}.{ch}' for stage in ('coarse','independent') for kind in ('beat_metrics','source_beat_metrics') for ch in ('LV','RV')}
REQUIRED_RESEARCH_CHECKS=set('numeric half_step drift_ratio cumulative_blood coarse_pressure independent_pressure coarse_display_pressure independent_display_pressure fixed_phase_pressure'.split())
def assess_pressure_release(report):
    if not report['pressure_research_accepted'] or not all(report['pressure_research_checks'].values()):
        raise ValueError('压力或数值验收失败')
    if 'measurement_policy' in report:
        if not REQUIRED_RESEARCH_CHECKS<=set(report['pressure_research_checks']):raise ValueError('压力与数值检查覆盖不全')
        from phase_convergence import POLICY,assess_physical_convergence
        p=report['physical_convergence']
        if report['measurement_policy']!=POLICY or p.get('accepted') is not True:
            raise ValueError('固定时相/完整波形验收未通过')
        actual=assess_physical_convergence(report['half_step_relative_differences'],p['full_waveform_differences'])
        phase=report['fixed_phase_pressure_checks']
        if not REQUIRED_PHASE<=set(phase):raise ValueError('固定时相范围检查覆盖不全')
        if actual!=p or not all(phase.values()):
            raise ValueError('时相验收记录不一致')
        audit=report.get('integration_grid_audit',{})
        if audit.get('accepted') is not True or audit.get('full_integration_grid_compared') is not True or audit.get('beats')!=100 or audit.get('duration_s')!=85. or audit.get('maximum_differences')!=p['full_waveform_differences']:
            raise ValueError('完整积分网格审计覆盖不全或不一致')
    groups=[report['coarse_health_checks'],report['independent_health_checks'],
        report['coarse']['display_grid_pressure_checks'],report['independent']['display_grid_pressure_checks']]
    if any(not REQUIRED_HEALTH<=set(c) or any(not isinstance(v,bool) for v in c.values()) for c in groups):raise ValueError('生理检查覆盖不全或无效')
    failed=set().union(*[{k for k,v in c.items() if not v} for c in groups])
    if failed-{'RA_Vmax'}:raise ValueError('存在超出用户授权范围的其他失败：'+','.join(sorted(failed)))
    return dict(pressure_research_accepted=True,all_health_screens_accepted=not failed,failed_screens=sorted(failed))
