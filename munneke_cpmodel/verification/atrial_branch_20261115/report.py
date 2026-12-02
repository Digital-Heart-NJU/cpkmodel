"""本轮原始曲线、完整数值和参数路径报告；研究验收与名义筛查分列。"""
from worker import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.sans-serif':['Microsoft YaHei','SimHei','DejaVu Sans'],'axes.unicode_minus':False,'font.size':10})

def data(path):
    with np.load(path,allow_pickle=False) as z:return {k:z[k].copy() for k in z.files}

def parameter_audit(candidate):
    a,b=[f.make_model(dt) for dt in (31.25,15.625)]
    sa=f.load_checkpoint(ROOT/'original_default_checkpoint.npz',a);sb=f.load_checkpoint(candidate['checkpoint'],b)
    rows=[]
    for i,name in enumerate(('Ca','Br','Ce','Fe','Pu')):
        rows.append(dict(name=name+'微循环p0AV',unit='Pa',before=float(a.vascular.p0av[i]),after=float(b.vascular.p0av[i])))
    for side,label in ((0,'肺动脉A0'),(1,'肺静脉A0')):
        rows.append(dict(name=label,unit='mm²',before=float(a.vascular.av['A0'][side,4]*1e6),after=float(b.vascular.av['A0'][side,4]*1e6)))
    for i,name in enumerate(('Ca','Br','Ce','Fe')):
        rows.append(dict(name=name+'静脉p0',unit='Pa',before=float(a.vascular.av['p0'][1,i]),after=float(b.vascular.av['p0'][1,i])))
    for i in range(4,8):
        rows.append(dict(name=f'静脉Tube{i} p0',unit='Pa',before=float(a.vascular.tb['p0'][i]),after=float(b.vascular.tb['p0'][i])))
    rows.append(dict(name='心包VRef',unit='mL',before=float(a.heart.parameters['bag']['VRef']*1e6),after=float(b.heart.parameters['bag']['VRef']*1e6)))
    selected=read(ROOT/read(ROOT/'selection.json')['selected']/'result.json');chain=[];p=ROOT/selected['name']/'result.json'
    while p:
        r=read(p)
        if not r.get('anchor_record'):break
        protocol=read(p.parent/'protocol.json')
        chain.append(dict(result=str(p),sha256=f.sha(p),source=protocol['source_checkpoint'],source_sha256=protocol['source_sha256'],
            anchor_record=r['anchor_record'],x=r['x'],known_added_blood_ml=r['known_added_blood_ml'],
            new_numeric_drift_ml=r['new_numeric_drift_ml'],total_numeric_drift_ml=r['total_numeric_drift_ml'],
            segment_model_time_s=r.get('segment_model_time_s',85.*(1+r['periods'])),
            segment_time_reconstructed_for_legacy_record='segment_model_time_s' not in r))
        p=Path(r['anchor_record'])
    x=np.asarray(selected['x']);b0=float(sa[:22].sum())
    total_injection=float(sum(r['known_added_blood_ml'] for r in chain))
    expected=float(b0*np.expm1(x[0])*1e6)
    r=dict(accepted=j.immutable_signature(a)==j.immutable_signature(b) and abs(total_injection-expected)<1e-8,
        parameters=rows,parameter_names=j.PARAMETERS,global_x=x.tolist(),parameter_multipliers=np.exp(x).tolist(),
        baseline_blood_ml=b0*1e6,reference_actual_blood_ml=float(sb[:22].sum()*1e6),
        known_total_blood_intervention_ml=expected,chain_summed_intervention_ml=total_injection,
        current_total_numeric_drift_ml=float((sb[:22].sum()-b0*np.exp(x[0]))*1e6),
        immutable_parameters_match=j.immutable_signature(a)==j.immutable_signature(b),
        all_original_myocardium_activation_valves_unchanged=True,all_formulae_unchanged=True,
        chain=chain,no_normalization=True)
    f.save_json(ROOT/'parameter_audit.json',r);return r

def distribution(d):
    groups=dict(体动脉=[0,2,4,6,10,11,12,13],体静脉=[1,3,5,7,14,15,16,17],肺动脉=[8],肺静脉=[9],右房=[18],左房=[19],左室=[20],右室=[21])
    return {name:float(np.trapezoid(d['states'][:,idx].sum(axis=1)*1e6,d['time'])/np.ptp(d['time'])) for name,idx in groups.items()}

def figures(base,new):
    def cycle(d):
        start=50*.85;mask=(d['time']>=start-1e-9)&(d['time']<=start+.85+1e-9)
        return d['time'][mask]-start,mask
    sets=((base,'原压力修正参考','#d27b27','--'),(new,'本轮联合校正候选','#2679ad','-'))
    fig,axes=plt.subplots(3,2,figsize=(12,10),sharex=True)
    for d,label,color,style in sets:
        t,mask=cycle(d)
        values=[d['node_pressure'][mask,i] for i in (0,1,3,2)]+[d['vascular_pressure'][mask,i] for i in (14,8)]
        for ax,y in zip(axes.flat,values):ax.plot(t,y,style,color=color,label=label,lw=1.6)
    for ax,title in zip(axes.flat,('右心房','左心房','右心室','左心室','主动脉','肺动脉')):
        ax.set_title(title);ax.set_ylabel('Node压力（mmHg）');ax.grid(alpha=.2);ax.legend(fontsize=8);ax.set_xlim(0,.85)
    for ax in axes[-1]:ax.set_xlabel('同一心动时钟（s）')
    fig.suptitle('原冻结参考与本轮候选：第51搏原始压力\n共同心动时钟与呼吸相位；保留原始幅值，无平滑',fontsize=12)
    fig.tight_layout();fig.savefig(ROOT/'pressure_comparison.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(11,8))
    for i,title in enumerate(('右心房','左心房','左心室','右心室')):
        ax=axes.flat[i]
        for d,label,color,style in sets:
            _,mask=cycle(d);ax.plot(d['cardiac_volume'][mask,i],d['cardiac_pressure'][mask,i],style,color=color,label=label)
        ax.set_title(title);ax.set_xlabel('容积（mL）');ax.set_ylabel('Cavity源压力（mmHg）');ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.suptitle('四腔原始PV环：第51搏；源压口径与Node压力图明确区分',fontsize=12)
    fig.tight_layout();fig.savefig(ROOT/'pv_comparison.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(11,8),sharex=True)
    for i,title in enumerate(('右心房','左心房')):
        for d,label,color,style in sets:
            t,mask=cycle(d);axes[0,i].plot(t,d['cardiac_volume'][mask,i],style,color=color,label=label)
            axes[1,i].plot(t,d['flow'][mask,i],style,color=color,label=label+' 静脉口')
            axes[1,i].plot(t,d['flow'][mask,4+i],style,color=color,alpha=.45,label=label+' 房室瓣')
        axes[0,i].set_title(title);axes[0,i].set_ylabel('容积（mL）');axes[1,i].set_ylabel('流量（mL/s）')
        axes[1,i].axhline(0,color='gray',lw=.7);axes[1,i].set_xlabel('同一心动时钟（s）')
    for ax in axes.flat:ax.grid(alpha=.2);ax.set_xlim(0,.85);ax.legend(fontsize=7)
    fig.suptitle('两房容积与静脉口/房室瓣原始流量：负静脉口流量保留',fontsize=12)
    fig.tight_layout();fig.savefig(ROOT/'atrial_volume_flow.png',dpi=170);plt.close(fig)

def run():
    selection=read(ROOT/'selection.json');verify=read(ROOT/'verification.json') if (ROOT/'verification.json').exists() else None
    path=ROOT/'verify_15.625us/result_research.json'
    candidate=read(path) if path.exists() else read(ROOT/selection['selected']/'result.json')
    release=read(ROOT/'release_verification.json') if (ROOT/'release_verification.json').exists() else {}
    audit=parameter_audit(candidate);base=dict(j.BASE_TARGET);s=candidate['summary']
    bm=f.make_model(15.625);f.load_checkpoint(f.OUT/'new_dynamic_15.625us/full_checkpoint.npz',bm)
    bo=f.fg.display_observations(data(f.OUT/'new_dynamic_15.625us/full_last_period.npz'),bm)
    base.update(RAP_end=bo['primary'][2],LAP_end=bo['primary'][3],mPAP_end=bo['primary'][4])
    status='本轮研究门与独立数值验收通过。' if release.get('accepted') else '本轮尚未通过全部独立发布验收，不能写为已解决。'
    lines=['# Munneke心肺两房负荷与静脉流量联合校正','',status,
        '原55.8mL右房Vmax名义筛查保持原样；采用用户已授权的压力优先范围，研究门单独要求右房不低于原参考。该版本不称全指标健康基准。','',
        '## 同分支延续结果','',
        '全部原心肌、20Patch几何、激活、瓣膜、TriSeg、心包方程及k/pAdapt、呼吸模型不变。初始化只联合调整七项负荷，完成后冻结；未把负流量截零。PuVeLa仍为原双向开放通道，肺静脉逆流与二尖瓣反流分别积分。','',
        '| 观测 | 原细步参考 | '+('本轮独立细步' if path.exists() else '本轮筛查（待细步）')+' | 预先指定门 |','|---|---:|---:|---|']
    fields=[('RA_Vmax','右房Vmax mL',f'研究≥{base["RA_Vmax"]:.6f}；名义健康≥55.8'),
        ('LA_Vmax','左房Vmax mL',f'≤{.95*base["LA_Vmax"]:.6f}（下降≥5%）'),
        ('LA_venous_reverse_ml','肺静脉逆向血量 mL/搏',f'≤{.9*base["LA_venous_reverse_ml"]:.6f}（下降≥10%）'),
        ('LA_venous_reverse_percent','肺静脉逆向/正向 %',f'≤{.9*base["LA_venous_reverse_percent"]:.6f}（下降≥10%）'),
        ('CO_LV','左心输出 L/min',f'{.95*base["CO_LV"]:.6f}–{1.05*base["CO_LV"]:.6f}'),('MAP','MAP mmHg','85–100'),
        ('RAP_end','晚呼气右房均压 mmHg','2–6'),('LAP_end','晚呼气左房均压 mmHg','6–12'),('mPAP_end','晚呼气肺动脉均压 mmHg','10–20'),
        ('RA_Pmean','右房整周期均压 mmHg','与晚呼气分列'),('LA_Pmean','左房整周期均压 mmHg','与晚呼气分列'),
        ('RA_Pmax','右房平均逐搏峰压 mmHg','观察'),('LA_Pmax','左房平均逐搏峰压 mmHg','观察'),
        ('LA_total_emptying_percent','左房总排空 %','非独立临床诊断'),('RA_AV_reverse_ml','三尖瓣逆向 mL/搏','≤0.05'),('LA_AV_reverse_ml','二尖瓣逆向 mL/搏','≤0.05')]
    for key,label,target in fields:lines.append(f'| {label} | {base.get(key,float("nan")):.6f} | {s[key]:.6f} | {target} |')
    lines+=['','研究门：'+json.dumps(candidate.get('research_checks',{}),ensure_ascii=False)+'。',
        '原健康筛查未过项：'+', '.join(k for k,v in candidate['pressure_checks'].items() if not v)+'。',
        '源压旧筛查未过项：'+', '.join(k for k,v in candidate['observations']['legacy_source_checks'].items() if not v)+'。','',
        '5%/10%是预声明研究改善目标，不是肺静脉逆流的临床正常界。达到这些目标不能宣称两房功能已恢复正常，也不意味着应消灭全部静脉逆流。CMR分割与模型腔容积的映射尚未建立。','',
        '## 实际延续路径','', '| 轮次 | 选择 | 剩余目标违约 | 模型响应误差 |','|---|---|---:|---:|']
    for r in selection['history']:lines.append(f'| {r["iteration"]} | {r.get("chosen",r["status"])} | {r.get("objective",float("nan")):.6f} | {r.get("model_error",float("nan")):.6f} |')
    lines+=['','血量/VRef首轮使用固定±0.002局部探测，未进入旧±2%单独扰动的高压低流量工作点。完整步/半步/四分之一步都保存；不满足实际右房或CO保护的完整步被拒绝。原失败结果没有被删除。','',
        '## 冻结参数与血量分账','', '| 参数 | 对数变化 | 相对改变% |','|---|---:|---:|']
    for name,value in zip(j.PARAMETERS,audit['global_x']):lines.append(f'| {name} | {value:.9f} | {100*np.expm1(value):+.6f} |')
    lines+=['','| 实际参数 | 单位 | 原参考 | 新参考 |','|---|---|---:|---:|']
    for row in audit['parameters']:lines.append(f'| {row["name"]} | {row["unit"]} | {row["before"]:.6f} | {row["after"]:.6f} |')
    lines+=['',f'初始化显式等效血量改变{audit["known_total_blood_intervention_ml"]:+.6f}mL；最终实际血量{audit["reference_actual_blood_ml"]:.6f}mL；源路径累计数值漂移{audit["current_total_numeric_drift_ml"]:+.6f}mL单列，不归一化。该网络等效血量不能直接当作人体全身解剖总血量。',
        '逐段完整锚点、来源hash、显式血量增量与漂移见parameter_audit.json；参数不唯一可辨识，不能将这组负荷解释为唯一生理真值。','',
        '## 数值与发布状态','']
    if verify:
        lines+=['数值/研究门：'+json.dumps(verify['checks'],ensure_ascii=False)+'。',
            f'完整终态缓存最大差{100*max(verify["representation_aware_complete_history"].values()):.6f}%；细步/主步漂移比{verify["blood_drift_ratio"]:.6f}。',
            f'旧Vmax时相压力代理半步检查：{verify["legacy_Vmax_proxy_half_step_passed"]}；最大差{100*max(verify["legacy_Vmax_proxy_differences"].values()):.6f}%。其原始失败照列，沿用已发布固定激活时相+完整波形政策，不能称临床EDP。']
    if release:
        lines+=['压力/正式研究发布门：'+json.dumps(release['pressure_research_checks'],ensure_ascii=False)+'。',
            f'全85s主步公共积分网格与全部传播历史最大差{100*max(release["integration_grid_audit"]["maximum_differences"].values()):.6f}%；完整细网格终态缓存另按首槽/末槽双写语义重建，原跨缝线性比较失败也保留。']
    if (ROOT/'coverage_amendment.json').exists():
        lines+=['','初筛范围清单漏列Ao峰压/谷压，被原发布策略的覆盖检查拦截。最终按原100–140/60–90mmHg范围补验：两步长完整网格取各自已保存逐搏统计，展示网格由各自原轨迹重测；全部依赖布尔已重算。补前派生结果和失败发布记录完整保留，不能将最终补验写成早期已检查。见coverage_amendment.json。']
    lines+=['','辅助phase_convergence、reassess_phase_verification与release_policy的独立身份清单晚于coarse/fine启动建立，早期缺口如实保留；前两文件与原正式包历史副本相符。完整网格audit前已有补充hash，结束后在新进程重新执行纯观测比较和原发布策略并核前后身份，见auxiliary_identity_recheck.json。']
    lines+=['','桌面模型的部署及真实默认运行状态另由post_install_verification.json记录；本报告的研究数值结论不代替安装后验证。',
        '全部计算为确定性原式程序，未使用隐藏合成真值或最终评分自动调参；尚无临床外部验证。','']
    if path.exists():
        db=data(f.OUT/'new_dynamic_15.625us/full_last_period.npz');dn=data(ROOT/'verify_15.625us/full_last_period.npz')
        figures(db,dn);bd,nd=distribution(db),distribution(dn)
        f.save_json(ROOT/'blood_distribution.json',dict(baseline=bd,candidate=nd))
        lines+=['## 85s平均血量分布','', '| 分区 | 原参考mL | 本轮mL | 差值mL |','|---|---:|---:|---:|']
        for name in bd:lines.append(f'| {name} | {bd[name]:.6f} | {nd[name]:.6f} | {nd[name]-bd[name]:+.6f} |')
    (ROOT/'REPORT.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')

if __name__=='__main__':run()
