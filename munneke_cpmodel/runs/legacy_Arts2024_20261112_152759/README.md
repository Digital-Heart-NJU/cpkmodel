**cpmodel：Arts2024源码心脏—循环—自主呼吸模型**

当前默认心脏计算已经改为 **Arts2024 方程的项目内Python实现**。运行不导入 `circadapt`，不加载 `CircAdapt.dll`，不通过MATLAB/Octave外部进程求解。`cpmodel/heart.py` 直接计算五壁心肌、双心房、TriSeg双心室、心包、节点和六连接流量；`cpmodel/model.py` 将其与原16血管池和自主呼吸一起积分。

来源固定为 `third_party/Arts2024ContractionModel` 的提交 `d8bebc1c9dc99031abe5412e09f1af9322aa276c`。原始MATLAB源码保持原样，本地Python移植与其组件输出进行了离线独立对照；MATLAB只用于取得验证数据，不是模型运行依赖。

**运行**

只使用已有环境 `D:\anaconda\envs\biomodel\python.exe`，不创建 `.venv`。在PowerShell中执行：

```powershell
Set-Location -LiteralPath 'D:\data\OneDrive\Desktop\cpmodel'
& .\run_windows.ps1 -Check
& .\run_windows.ps1 -Beats 2 -Out 'runs\arts_example'
```

已有输出目录不会被自动覆盖。续算同一步长的源码检查点：

```powershell
& .\run_windows.ps1 -Beats 1 -Out 'runs\arts_example' -Resume
```

细步长从同一初态独立开始：

```powershell
& .\run_windows.ps1 -Beats 2 -DtUs 25 -Out 'runs\arts_fine'
```

测试入口为 `.\run_tests.ps1`。脚本在Python启动前将TEMP、TMP、MPLCONFIGDIR和Python/Numba缓存设到本项目D盘runs。当前运行依赖NumPy、SciPy和Matplotlib，无需安装CircAdapt、pywin32或MATLAB。

**模型内容**

- 心脏：四腔、五面单Patch心肌壁、TriSeg单次几何修正、Peri心包、正常固定传导时序及六个Valve类型连接。
- 心肌：Arts2024机械化学钙—横桥耦合，直接推进Xb与Lsi；输出Ca、肌节长度、应力相关量和壁张力。Xb不是旧2409模型的C。
- 循环：保留原项目16个血管池及19条内部阻力支路，四端口与心脏通过当前压力/有符号流量直接相连；没有PFC压力流量控制器。
- 呼吸：喉、气管、支气管、肺泡四气室、胸壁容积和呼吸相位；动态胸膜压同时进入心脏与胸内血管。
- 共44个物理状态：16血管池＋22心脏状态＋6呼吸状态；另有一个口端累计气量账本。总血量由16池和四心腔共同核查。
- 肾脏、水钠、慢体液、组织交换与淋巴仍不接入，肺泡O₂/CO₂交换和血气呼吸反馈尚未实现。

**初始化与数值边界**

血管、四心腔血量和呼吸状态保留原85秒检查点的值；新心肌Xb=0.1、Lsi=2.1以及壁参数、几何种子、瓣口/非收缩面积ApDead、心包参考量按Arts2024原始PNew初始化。没有将旧C转换为Xb，也没有为得到某个CO/MAP而调参。

模型时间从0重新计，保留原呼吸累计相位。固定正常传导采用原CircAdapt首次积分前的TimingInit表，每搏重复；不宣称实现所有DepPath传播和心律失常工况。

默认步长50微秒，细步长25微秒；输出间隔2.5毫秒。联合积分采用源OdeCA的二阶预测更新，但直接推进物理容积/流量状态，以保持线性总血量守恒；原MATLAB对容积使用log、对部分流量/几何量使用asinh坐标。因此本实现不宣称与完整MATLAB循环轨迹逐点相同。源中dt相关的TriSeg更新、Xb导数限幅和瓣膜惯性项均保留。

现有16池网络没有替换为MATLAB的ArtVen/Tube传播网络；源Thorax的外压由当前自主呼吸胸膜压提供，Peri关系保留。原生2409检查点不能直接作为新心肌状态续算，旧运行结果仅作历史保存。

**已核定的源码数值局限**

离线MATLAB参考发现，源SarcDot的X2S中间表达式在部分给定输入下溢出成NaN，随后MATLAB的max处理使Ca落入约0.9999988的回退值。Python显式保留这一源数值语义；没有将其静默替换为另一个稳定迭代算法。五组参考的25个Ca值中有12个落入该分支。这是继承的源码数值病态，组件匹配和短程运行不能据此被解释为生理有效性证明。

**输出与证据**

每搏输出NPZ、逐搏JSON、检查点、CSV和中文波形图。`summary.json` 标识 `heart_backend=Arts2024_python_source`、`dll_required=false`、`matlab_required=false`，并报告总血量和气量误差。`Xb/Lsi/Ca`以各自名称输出，未沿用旧激活C的标签。

现阶段完成组件对照、短程联合运行、步长敏感性和续算一致性核查，尚未验收独立心肺稳态、健康成人校准或临床外部验证。左右排量可存在暂态差异，初态也不是原MATLAB发布参考稳态。

来源与移植对应见 [Arts2024源码运行说明](docs/Arts2024源码运行说明.md)，实际验证见 [源码版验证记录](docs/Arts2024源码版验证记录.md)。原始源码、离线脚本和参考数值随项目保存，源文件SHA和交付文件清单可复核。
