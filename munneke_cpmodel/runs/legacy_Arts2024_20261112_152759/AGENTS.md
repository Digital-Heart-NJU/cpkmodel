始终使用简体中文交流，面向用户的文档和科研报告使用中文。

- 所有Python执行只使用 `D:\anaconda\envs\biomodel\python.exe`，不创建或使用 `.venv`。
- 结果、临时文件和缓存保存在D盘本项目runs；Python启动前设置TEMP、TMP、MPLCONFIGDIR及Python缓存。
- 当前默认心脏内核是Arts2024方程的项目内Python直接实现，禁止默默回退到circadapt模块、CircAdapt.dll或MATLAB外部求解。原始MATLAB仅可用于明确标识的离线验证。
- 保留16血管池和自主呼吸；肾脏、慢体液与肺泡气体交换尚未接入。
- 不把旧2409的C状态当作Xb。参数、单位、dt相关源数值闭合和继承的NaN回退语义必须可追溯；生理计算与验证由确定性程序执行，不使用隐藏真值或最终评分调参。
- 新初始化保留旧血量，但心肌/几何按PNew；不是独立心肺稳态。组件一致性、守恒或短程运行不构成健康成人或临床外部验证。
