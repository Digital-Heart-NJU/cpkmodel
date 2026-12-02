# Munneke基础心脏接入说明

用户确认范围：保留20个Patch，去掉冠脉血管网络、供需/耗氧调节、冠脉相关壁质量反馈；仍用原16血管池与自主呼吸。没有引入DLL/MEX/MATLAB运行依赖。

## 原方程对应

| 原始MATLAB文件 | Python实现 | 保留内容 |
|---|---|---|
| SarcEf2Sf.m | heart.sarc_ef2sf | C/Lsi导数、长度依赖、主动/ECM/titin应力与刚度 |
| PatchWallA2T.m | heart.patch_wall_linear | 初始Corr修正及零张力面积/顺应性 |
| Wall2Patch2Sarc.m | MunnekeHeart.evaluate | 同壁共张力、逐Patch面积与应变回算 |
| ChamberV2p.m | heart.chamber_geometry | 心房几何、屈曲、阻抗及抗塌陷 |
| TriSegV2p.m | heart.triseg_geometry | 两次DvDp、源限幅、Tau=dt及V/Y导数 |
| SVarDot.m | MunnekeHeart.evaluate | 固定4轮材料—几何外循环，不减少次数 |
| ValveqDot.m | heart.valve_derivative | 原开闭判定、Bernoulli损失、惯性及dt闭合 |
| pCavity.m | evaluate中的Peri及Ppl | 原心包非线性关系；包内容积移除冠脉 |
| pNodeVDot.m | 六连接节点消元 | 理想四压力端口，节点源压加Z乘净流入 |
| TimingInit/Depolarization | 参数文件activation_delay_s | 原正常参考固定周期表，包含20Patch时序 |
| OdeCA.m | model.odeca_beat | 二阶更新；联合实现用物理坐标而非log/asinh |

## 状态及符号

心脏52态：[Ra/La/Lv/Rv容积0:4；TriSegV/Y4:6；C20为6:26；Lsi20为26:46；q6为46:52]。Patch顺序La1、Ra1、Lv1…12、Sv1…5、Rv1。五壁顺序La、Ra、Lv、Sv、Rv。

q顺序为VcRa、PuVeLa、LvAo、RvPuAr、RaRv、LaLv。外端口顺序TV/PV/SA/PA；外部端口流量符号为[-,-,+,+]，与外围池交换的血量完全相反。右房不再单列冠脉回流，原CsRa仅合并到初始VcRa流量一次。

默认激活时刻从原正常DepPath导出，保存在timings.activation_delay_s。当前运行使用该20项表；patch.dT保留来源信息，单独修改它不会自动重建传播图。需要改变分区激活时，应明确更新激活表并重新验证，而不是声称实现了完整传播算法。

联合状态16池在0:16，心脏16:68，呼吸68:74，口端气量账本74。模型按心脏state_size生成切片，避免旧22态/45维索引残留。

cardiac_pressure输出心腔源压（Cavity.p，壁压+Peri+胸膜压）；node_pressure另存节点压力，包含源阻抗乘净流入。这一点与旧Arts版把节点压用于主要压力输出的口径不同，比较历史图时须标清。

原瓣膜公式将肺静脉入口作为可双向流连接：本参考PuVeLa的AOpen=ALeak，因此保留左房收缩时肺静脉逆向流。反向流动不是绘图错误，也不据此宣称其幅度已通过正常生理范围验证。

## 初态和边界

外周血量、四腔血量、呼吸状态保持旧initial_state.json数值。C/Lsi与几何取原PRef末态；参数文件初态中另保留原参考心腔值，联合初态显式用旧血量覆盖。端口截面积来自原VcBrVe/AoBrAr Tube以及PuVe/PuAr Cavity的末态截面积，未拟合输出。

Peri仅四腔与壁体积，原VRef不重标；这是一项明确的去冠脉缩减，可能改变原参考心包负荷，未自动重新校准。血管、心脏、呼吸联合为新模型，不称为原完整Munneke发布参考或2409等价实现。

## 检查点及历史

仅接受相同Munneke后端、相同步长、所有数值JSON与整个cpmodel源码树身份相同的检查点。任何Arts/2409旧状态均拒绝续算。历史Arts模型与测试保留在独立版本备份，当前tests只验证新默认后端。

验证时MATLAB是离线真值导出工具；模型运行本身只需Python依赖。移植未继承Arts的Xb/Ca或其NaN回退机制。长期稳态、健康标定和临床验证仍需独立开展。
