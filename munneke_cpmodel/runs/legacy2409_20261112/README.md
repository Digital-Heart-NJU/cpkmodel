**cpmodel：原生 CircAdapt 心脏—循环—自主呼吸研究模型**

本项目从最近修改的心肺肾研究模型中独立提取心肺部分，使用 **2026-11-10 原生 CircAdapt 2409／Valve 版本**。保留原生四腔、TriSeg、心肌 Patch、心包和六个原生 Valve 类型连接，结合原项目的16血管池和自主呼吸力学。Arts2024 最新提交的完整MATLAB源码已补充到 `third_party/Arts2024ContractionModel/`，默认仿真仍使用原生2409内核。

已移除肾滤过、排尿、水钠调节、跨毛细血管体液交换、淋巴及慢反馈。外围为封闭血量的19支路血管网络；压力容积关系、阻力和呼吸参数来自最近耦合模型。去掉这些过程会改变系统负荷；本项目是从相同心脏与血管初态出发的独立心肺模型，不能当作完整心肺肾模型的原轨迹续算。

默认初态取原生 Valve 完整模型第100搏、约85秒的检查点，保留16血池容积、原生心脏完整机械状态和六个呼吸状态。**这是来源检查点，不是已验收的独立心肺稳态。** 没有为匹配某个CO、MAP或评分而调参。肺模块包含肺循环与通气力学，尚不包含肺泡O₂/CO₂交换；未完成临床外部验证。

**运行**

统一使用已有环境 `D:\anaconda\envs\biomodel\python.exe`，不创建 `.venv`。PowerShell 中进入本目录：

```powershell
Set-Location -LiteralPath 'D:\data\OneDrive\Desktop\cpmodel'
& .\run_windows.ps1 -Check
& .\run_windows.ps1 -Beats 2 -Out 'runs\example'
```

第二个命令将创建新目录，输出逐搏NPZ、CSV、检查点、中文波形图和摘要。若目录已有结果，使用新目录名；继续已有结果时显式使用：

```powershell
& .\run_windows.ps1 -Beats 1 -Out 'runs\example' -Resume
```

细步长对照从同一打包初态独立开始：

```powershell
& .\run_windows.ps1 -Beats 2 -DtUs 25 -Out 'runs\fine'
```

默认内部步长50微秒，细步长25微秒；心周期0.85秒，压力交换节点为2.5毫秒并保留首个Euler更新节点。已有环境满足依赖时无需安装任何包，CircAdapt从本目录的固定原生副本加载。启动器会在Python启动前将TEMP、TMP、MPLCONFIGDIR、Python与Numba缓存全部指向本项目D盘runs。CLI内部也会检查输出路径。

测试：

```powershell
& .\run_tests.ps1
```

**结果文件**

| 文件 | 内容 |
|---|---|
| `protocol.json` | 参数、原生步长、模型范围和初始总血量 |
| `starting_state.json` | 本次独立运行的初态 |
| `beat_0001.npz` 等 | 血管容积／压力、四腔压力／容积、六连接流量、呼吸六状态、胸膜压、总血量、心肌状态 |
| `beats.json` | 逐搏CO、MAP、RAP与守恒／边界误差 |
| `summary.json` | 总体核查及末搏指标；`formal_steady_reference=false` |
| `checkpoint.json` | 独立心肺状态，可在相同步长和参数下续算 |
| `waveforms.csv` | 可直接读取的压力、容积、流量与呼吸波形 |
| `心肺波形.png` | 四腔压力／容积、端口流量和呼吸图 |

时间列保留来源的绝对时刻，默认从85秒附近开始；图中横轴从本次起点归零。血管和心脏的工作单位为mL、mmHg、s，呼吸气室容积为L。六状态中的后两个是胸壁相对容积和累计呼吸相位，不能解释为血气浓度。压力输出已从原生固定胸膜压坐标转换到物理压力坐标。

**提取与验证边界**

- 原生库、Python wrapper和参考构建种子随项目携带，运行不依赖原 `CardioPINN-Research-Agent` 或桌面旧 `cpkmodel`。
- 原生心脏构建和推进方法提取自最近版本；同输入重放测试比较压力、容积、流量和心肌内部状态。
- 使用原生Euler左端流量累计端口血量，避免改用梯形积分造成心脏与外围账本不一致。
- 外围旧心端通量关闭，心脏射血和回流只通过原生连接计入一次；没有原生PFC控制器或外部水量源汇。
- 压力匹配阈值0.005 mmHg针对交换节点；总血量阈值1e-5 mL、气室气量阈值1e-8 L是工程核查阈值，不能替代生理验证。
- 数值检查通过不表示达到心肺共同周期稳态，也不表示原完整模型与切除后的模型生理等价。

来源与SHA256见 `provenance.json`；交付文件清单见 `manifest.json`；实际测试、步长对照与交付记录见 `docs/验证记录.md`。第三方文件说明见 `THIRD_PARTY_NOTICES.md`。

**补充的计算源码**

已原样收录Arts2024ContractionModel的34个MATLAB源文件和原始Readme，固定提交 `d8bebc1c9dc99031abe5412e09f1af9322aa276c`（2026-11-12核对仍为默认分支最新提交）。TriSeg、Chamber、心肌收缩、节点、瓣膜等文件入口与版本差异见 [Arts2024源码说明](docs/Arts2024源码说明.md)。完整来源、Git blob与SHA256清单位于该源码目录。
