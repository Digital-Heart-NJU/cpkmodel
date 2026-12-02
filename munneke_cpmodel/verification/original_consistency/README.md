# 原式一致性验证的范围

原始源码提交：85d9d8bdaddb6b09902ba3578cba1721caa6e145。

- `original_timings.json`由原TimingInit和SarcEf2Sf/Depolarization导出，覆盖基准、周期/TimeFac/分区延迟和房室时延扰动。
- `original_trajectory_*us.mat`由原P2SVar、SVar2P、P2SVarDot和OdeCA生成，使用未经修改的心肌、心房、TriSeg和瓣膜函数。
- `original_heart_point.m`是明确的去冠脉四腔适配器：心包只计四腔五壁，保留原VRef/k/pAdapt；四个循环端口在此为给定压力源。
- 端口压力轨迹来自原PRef，胸膜压轨迹由现有自主呼吸方程独立算出；Python和MATLAB读取完全相同的边界输入。
- 这是独立心脏整搏验证，不是原含冠脉全模型等价证明，也不代替联合ArtVen/Tube历史、负荷、稳定性和步长验收。

从项目根目录、设置项目规定的D盘缓存和Python环境后执行：

```powershell
& 'D:/anaconda/envs/biomodel/python.exe' verification/original_consistency/verify_trajectory.py
```

Python重新计算输出写入项目runs/original_trajectory_check；不修改独立MATLAB参考。可用CPMODEL_VERIFICATION_OUT指定D盘下另一个结果目录。

MATLAB仅用于重新生成离线参考，在此目录执行export_trajectory、export_timings；生产模型没有MATLAB运行依赖。
