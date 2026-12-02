# cpmodel：Munneke20Patch基础心脏—循环—自主呼吸模型

当前默认心脏已替换为 **Munneke2023经典C/Lsi方程的本地Python直接实现**。保留左房1、右房1、左室游离壁12、室间隔5、右室1，共20个心肌Patch。模型接现有16血管池和自主呼吸；没有冠脉网络、供需/耗氧耦合、冠脉壁质量反馈或PFC。

正常运行不导入circadapt，不加载CircAdapt.dll，不调用MEX、MATLAB或MATLAB Runtime。MATLAB只用于已标识的离线参考验证。

## 运行

只使用已有环境D:/anaconda/envs/biomodel/python.exe，不创建.venv。在PowerShell执行：

```powershell
Set-Location -LiteralPath 'D:\data\OneDrive\Desktop\cpmodel'
& .\run_windows.ps1 -Check
& .\run_windows.ps1 -Beats 2 -Out 'runs\munneke_example'
```

已有结果目录不会被自动覆盖。同一步长接着算：

```powershell
& .\run_windows.ps1 -Beats 1 -Out 'runs\munneke_example' -Resume
```

从同一初态独立使用25微秒步长：

```powershell
& .\run_windows.ps1 -Beats 2 -DtUs 25 -Out 'runs\munneke_fine'
```

测试入口为run_tests.ps1。启动脚本将TEMP、TMP、MPLCONFIGDIR和Python缓存设到D盘本项目runs。旧Arts2024或2409检查点不能直接续算；参数或源码身份改变后也会拒绝续算。

## 组成及状态

- 心脏：四腔、五壁、20Patch、TriSeg左右室相互作用、Peri心包和六个流量连接。
- 心肌：经典C/Lsi、主动收缩、ECM和titin被动关系。每个Patch保留独立C和Lsi；没有Xb或Ca输出。
- 计算：原材料几何外循环4次、每次TriSeg两次修正、原瓣膜开闭/惯性公式；保持来源中dt相关数值闭合。
- 时序：原正常DepPath与逐Patch dT形成的固定周期激活表；默认周期0.85秒。不是离子通道电生理或全部心律失常传播模型。
- 循环与呼吸：现有16血管池、19条外围阻力支路，以及喉/气管/支气管/肺泡、胸壁、呼吸相位。胸膜压动态作用于心脏和胸内血管。
- 74个物理状态：16血管池＋52心脏＋6呼吸；另有1个口端累计气量账本，共75维。

不含肾滤过、水钠、慢体液、跨毛细血管体液交换/淋巴或肺泡O₂/CO₂气体交换。

## 初态与接口

16池、四心腔血量和呼吸状态保留此前85秒检查点数据。新的C/Lsi、TriSeg几何及材料、瓣口参数取原Munneke PRef末态，不把Arts的Xb转换为C。去掉CsRa后，初始体静脉入右房流量取原VcRa+CsRa之和。固定来源与映射记录在data/munneke_parameters.json。

Peri原VRef/k/pAdapt不重新标定，包内容积仅计四腔和心壁，去掉原冠脉容积；原Thorax外压由本项目自主呼吸胸膜压提供。没有为了得到特定CO或MAP调整血量、阻力或心肌参数。该混合初态不是独立心肺稳态，输出可存在压力偏高和左右排量暂态差异。

内部心脏使用SI，Lsi/Ls沿用微米；外围接口为mmHg、mL、mL/s。心腔压力输出采用Cavity.p；节点压力另存，供瓣膜计算使用，两者不能混为一谈。

联合积分仍用OdeCA二阶物理状态形式，以保持线性总血量守恒；原MATLAB使用log/asinh状态坐标。原多区域ArtVen/Tube、冠脉和逐搏控制没有移植进现有外围，因此不宣称完整Munneke原循环轨迹复刻。

## 输出

每搏保存NPZ、JSON、检查点、waveforms.csv及中文图：心肺波形、四腔与动脉压力、四腔流入流出、四腔PV。NPZ的C/Lsi为20列；node_pressure为四腔节点压力，cardiac_pressure为四腔实际压力。原始反向流量保留，PV不强制闭合。

summary.json明确标识Munneke2023_python_source、20Patch、无冠脉/供需耦合及运行依赖状态。血量守恒、参考一致性和短程运行不等于健康成人标定或临床外部验证。

## 来源与验证

固定来源为CircAdapt/Munneke2023提交85d9d8bdaddb6b09902ba3578cba1721caa6e145，原始文件保存在third_party/Munneke2023。原PRef.mat的Git blob为ea17f2316eccde1fd2d62089ed4751fcfc3c274c。

已用真实MATLAB R2025b直接执行原函数，导出6组独立参考，覆盖材料、几何、逆流关闭、胸膜/端口以及25微秒步长。离线脚本及输出在verification/munneke_matlab，fixture在tests/fixtures/munneke_reference.json。这里的节点连接为明确记录的精简边界适配，不冒充原完整网络。

详细状态与移植对应见docs/Munneke源码接入说明.md，实际检查结果见docs/Munneke接入验证记录.md。此前Arts默认实现备份在runs/legacy_Arts2024_*，历史结果保留。
