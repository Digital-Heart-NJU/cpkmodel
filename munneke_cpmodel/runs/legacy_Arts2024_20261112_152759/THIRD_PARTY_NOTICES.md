**来源与第三方说明**

当前心脏方程的原始MATLAB来源为CircAdapt/Arts2024ContractionModel，固定提交 d8bebc1c9dc99031abe5412e09f1af9322aa276c。完整原始文件与作者注释保存于 `third_party/Arts2024ContractionModel`，文件原样保留，没有为其重新指定许可证。该提交的文件树未附独立LICENSE。Python移植及16池/呼吸耦合是本项目新增实现，不冒充2409 DLL的C++源码。

呼吸力学来自原工程已实现的容积状态形式，上游为Bianca Maria Laudenzi、Caterina Dalmaso、Lucas Omar Muller的Cardio-respiratory-model项目，原工程记载Apache-2.0；原始许可证保留为 `third_party/respiratory_LICENSE`。

原CircAdapt 2409 DLL、wrapper和其许可随此前版本备份保存，默认入口不再调用。历史使用条款不因本次源码移植而改变。源码移植尚未证明与完整MATLAB循环或原DLL逐点等价。
