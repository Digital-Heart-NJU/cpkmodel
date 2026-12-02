始终使用简体中文交流，面向用户的文档和科研报告使用中文。

- 所有Python执行只使用 `D:\anaconda\envs\biomodel\python.exe`，不创建或使用 `.venv`。
- 结果、临时文件和缓存保存在D盘本项目runs；Python启动前设置TEMP、TMP、MPLCONFIGDIR及Python缓存。
- 当前默认心脏内核是Munneke2023基础方程的项目内Python直接实现，20个Patch；禁止默默回退到Arts2024、circadapt模块、CircAdapt.dll或MATLAB外部求解。原始MATLAB仅用于明确标识的离线验证。
- 保留16血管池和自主呼吸；肾脏、慢体液与肺泡气体交换尚未接入。
- 当前状态是经典C/Lsi，不能把旧Arts2024的Xb或旧检查点视为同一状态。参数、单位、20Patch索引、4次材料几何迭代、TriSeg两次修正及dt相关瓣膜数值关系必须可追溯；生理计算与验证由确定性程序执行，不使用隐藏真值或最终评分调参。
- 不加入冠脉网络、冠脉供需/耗氧、冠脉相关壁质量反馈或PFC。当前Peri仅包四心腔和心壁，保留原VRef不重标；胸膜压由呼吸模型提供。
- 新初始化保留旧血量与呼吸，C/Lsi/几何来自Munneke原PRef；不是独立心肺稳态。组件一致性、守恒或短程运行不构成健康成人或临床外部验证。
