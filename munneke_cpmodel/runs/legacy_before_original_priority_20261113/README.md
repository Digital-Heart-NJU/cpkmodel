# cpmodel：Munneke20Patch—原ArtVen/Tube—自主呼吸

心脏与循环均由项目内Python源码直接运行，不调用circadapt模块、CircAdapt.dll、MEX或MATLAB运行时。MATLAB仅用于离线独立参考验证。

当前包含20个心肌Patch（左房1、右房1、左室游离壁12、室间隔5、右室1）、四腔五壁、TriSeg、心包、6个心脏/大血管流量连接；外围为原5对ArtVen、8条非冠脉Tube和自主呼吸。没有冠脉网络、冠脉供需/耗氧、肾脏、慢体液或肺泡O₂/CO₂交换。

## 运行

仅使用已有环境D:/anaconda/envs/biomodel/python.exe。PowerShell：

~~~powershell
Set-Location -LiteralPath 'D:\data\OneDrive\Desktop\cpmodel'
& .\run_windows.ps1 -Check
& .\run_windows.ps1 -Beats 2 -Out 'runs\example'
& .\run_windows.ps1 -Beats 1 -Out 'runs\example' -Resume
& .\run_windows.ps1 -Beats 2 -DtUs 250 -Out 'runs\fine_example'
~~~

默认步长500微秒；250微秒用于半步长复核。脚本将临时文件、Python/Numba缓存及Matplotlib配置全部放在D盘本项目runs。已有输出目录不会被自动覆盖。

默认步长从data/calibrated_reference.npz初始化；250微秒使用独立稳定后的data/calibrated_reference_250us.npz。两者包含77个状态、匹配后的血管负荷及全部波传播历史。源码或数值参数改变后，旧参考会被身份核验拒绝，不能继续标成已达稳态。旧16池、Arts2024、2409及不同波压力模式检查点均不能隐式续算。

重新执行完整负荷匹配和半步长验收：

~~~powershell
& .\run_calibration.ps1 -Out 'runs\recalibration'
~~~

## 循环与数值

原ArtVen为Ca、Br、Ce、Fe、Pu，共10个血管容积；原8条Tube为AoBrAr、BrArCaAr、BrArCeAr、CeArFeAr、VcBrVe、BrVeCaVe、BrVeCeVe、CeVeFeVe。主动脉Ao和腔静脉Vc是连接节点，没有另加容积池。

Tube保留壁本构、Womersley衰减、流速依赖阻抗、真实传播延迟、反射与waterfall。全部内部血液容积使用m³；输出为mmHg、mL、mL/s。

状态为18血管＋52心脏＋6呼吸＋1口端气量账本，共77维；另保存Tube整搏q/pL/pR/uP/uD和左右延迟。心肌保留原4次材料—几何迭代与每次2次TriSeg修正。Numba只加速确定性计算，不减少迭代。

心血管使用OdeCA二阶物理状态推进；极小心腔阻抗下，用同一节点方程的连接流平衡计算容积导数，避免压力相减放大舍入误差。自主呼吸方程保持不变，采用分段矩阵指数精确传播，避免最快约0.22ms时间尺度导致的显式失稳。输出在推进时保存，避免波历史被后续更新后改变早期输出。

## 外压与原源码的区别

胸膜压作用于原Thorax覆盖的肺血管、四心腔及4条胸内Tube；心包仅包含心腔和心壁，保留原VRef、k与pAdapt，不包含已删除冠脉。

原调用链会把已含外压的反射源写入历史，再与跨壁DC基线及当前外压混合。自主呼吸下采用明确的跨壁波缓存：写反射历史前还原当前外压，节点处只加入一次当前外压。零外压下与原式一致；非零外压下属于明确的压力基准修正，不能声称所有原始MATLAB输出逐点相同。native_absolute模式保留供来源核对，正式模型使用transmural模式。

## 负荷匹配与稳态

目标在计算前固定：BrAr压力感受节点的时间平均压12200Pa（约91.51mmHg）、心输出量5.1L/min、心周期0.85s。主动脉均压单独报告，不把两个测点混为一谈。

初始化使用原AdaptRest的ArtVen/Tube Diameter规则及逐搏PFC：按原流速/压力尺度目标更新参考A0和参考p0，并同步缩放血管容积。不调整心肌、激活、壁量、阀口或心包。对齐100搏统计窗口稳定后冻结参考几何，再确定性微调总血量和四个系统ArtVen的p0AV，保留肺微循环p0AV=750Pa。Ca/Br/Ce/Fe目标分别为0.765、0.612、2.907、0.816 L/min，总计5.1 L/min。每次试算从同一相位检查点开始，记录有限差分、参数和残差；血量与几何改变只发生在初始化。最终运行关闭PFC和结构适应，全部参数与总血量冻结。

呼吸周期5s与心周期0.85s的共同周期为85s（100心搏、17呼吸）。验收需要连续两次共同周期的压力、流量、血管容积、心肌状态及波历史归一化差≤0.2%；平均压力、左右心输出量和各ArtVen支路流量误差≤1%，左右排量差≤0.2%；冻结血量守恒，并通过250微秒复核，主要均值及各支路流量差≤0.5%。不要求呼吸相位不同的相邻心搏完全重合。

详细数值与参考几何变化见data/calibrated_reference.json和docs/联合模型标定报告.md。这里的血量是原参考循环的等效模型血量，不能当作人体约5L总血量。当前仍沿用原Thorax外压覆盖，非胸腔隔室外压取0，尚未把呼吸腹压连接到Ce腹腔床。目标负荷与数值周期稳态通过，不代表临床外部验证。

## 输出和来源

每搏输出NPZ、JSON、CSV、含波历史的检查点及四腔/主动脉/肺动脉压力、流量和PV图。cardiac_pressure是实际心腔源压力；node_pressure是瓣膜计算所用节点压力，两者分别保存。保留反向流量和自主呼吸造成的PV轨迹变化，不强制闭合。

固定来源为CircAdapt/Munneke2023提交85d9d8bdaddb6b09902ba3578cba1721caa6e145。源文件、原PRef与来源记录在third_party/Munneke2023；心肌及循环独立MATLAB参考在verification和tests/fixtures。测试入口为run_tests.ps1。历史16池说明仅存docs/历史16池，不描述当前默认模型。
