# 原AdaptRest血管直径适应验证

实现：`cpmodel/vascular_adaptation.py` 的 `adapt_diameter(model,state77,data)`，返回新的77态和JSON可序列化诊断。函数不修改传入state、data或model；调用方显式应用：

```python
newstate, diagnostic = adapt_diameter(model, state, data)
model.vascular.set_reference_geometry(**diagnostic['reference_geometry'])
state = newstate
```

本函数只处理原 `ArtVenAdapt('All','Diameter')` 和 `TubeAdapt('All','Diameter')`。不更新p0AV、AWall、k、Len、心肌、激活、阀口、心包或呼吸状态。p0AV的原逐搏压力/流量反馈由调用方先执行。

输入data：

- `states`：N×77，血管/心腔容积SI。
- `artven_flow`：N×5，mL/s；函数内转换为m³/s。
- `tube_q_prox/tube_q_dist`：N×8，m³/s。
- `tube_area`：N×8，m²。
- `tube_ptrans`：N×8，Pa，必须为跨壁压。
- `tube_impedance`：N×8，(ZL+ZR)/2，Pa·s/m³。

使用原样本算术mean/max，保留调用方提供的采样点与端点，不替换成时间积分。AV增益0.15、Tube增益0.20、临界面积0.7698e-6 m²、AV压力RMS与Tube的abs(mean)均逐式保留。负跨壁压不裁剪、不添加正静脉压约束。若零流或零平均Tube跨壁压使原公式产生零A0/p0，则显式拒绝该无效参考几何，不添加人为下限。

`vessel_volume_multiplier`及`vessel_volume_jump_m3`显式记录源函数的容积缩放；`blood_volume_jump_m3`是初始化几何重塑产生的血量变化，不应计为冻结运行中的守恒误差。仅前18血管态改变；其余59态保持逐位相同。适应完成后须冻结新几何和全部波缓存并重新验证共同周期稳态。

`data/vascular_adaptation_parameters.json`从固定PRef提取5对ArtVen与8条原非冠脉Tube的vImpact、vFlowMean、WallStress，并记录源SHA-256与Tube原索引。`export_parameters.py`可复现提取。

独立MATLAB：`generate_reference.m`直接调用第三方原 `ArtVenV2p`、`ArtVenAdapt`、`TubeAdapt`及原Get，生成3组13点小数组参考。案例覆盖源PRef切片、低AV容积与正反向流、负Tube跨壁压和反向流。未运行完整联合模型。日志为 `matlab.log`，参考为 `matlab_reference.json`。

验证命令使用项目指定Python，TEMP/TMP/MPLCONFIGDIR均须先指向D盘本runs缓存：

```
D:/anaconda/envs/biomodel/python.exe -m pytest tests/test_vascular_adaptation.py -q -p no:cacheprovider
```

本次结果：2项测试、6个subtest通过；3个MATLAB案例的A0/p0/末态容积相对容差3e-13。测试还验证输入/model不被修改、心肌/呼吸态逐位不变、血量跳变及诊断JSON可序列化。
