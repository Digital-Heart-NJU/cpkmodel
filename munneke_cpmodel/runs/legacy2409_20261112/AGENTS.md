请始终使用简体中文交流，用户文档和科研报告使用中文。

- 所有Python执行使用 `D:\anaconda\envs\biomodel\python.exe`，不得创建或使用 `.venv`。
- 项目、实验、缓存和测试临时文件均保存在D盘；Python启动前设置TEMP、TMP、MPLCONFIGDIR和缓存目录到本项目runs。
- 这是从最近原生CircAdapt心肺肾模型提取的独立心肺研究工程，保留原生2409 Valve心脏、16血管池与自主呼吸；肾脏和慢体液反馈已移除。
- 第三方DLL和wrapper保持原样；生理计算、反演和验证由确定性程序执行，不使用隐藏合成真值或按最终评分调参。
- 默认初态来自85秒检查点，不是独立心肺稳态；肺泡气体交换和临床外部验证尚未完成。

- Arts2024完整MATLAB源码位于 `third_party/Arts2024ContractionModel`，用于可追溯的源码研究；尚未证明与2409 DLL逐点等价，当前默认入口不执行该源码。
