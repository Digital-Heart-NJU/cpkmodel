**第三方与来源说明**

CircAdapt 2409 的 DLL、Python wrapper、参考状态和原始 wheel 从本机此前归档的发布包复制，未修改第三方文件。原始METADATA与许可文本位于 `third_party/METADATA`、`third_party/LICENSE`、`third_party/license.md`。其中LICENSE是占位文本，完整文件另见license.md；本项目不为这些文件重新指定许可证。

固定 wheel SHA256：`870e20989edf2e28681fd290bdb01d0dc3036c857b2d50a25c492f2cd42dc777`。

固定 DLL SHA256：`b69aecca91eb284167020393cf568c933d192de682c989ba9a01b389b84d9298`。

肺通气力学采用原项目已实现的容积状态形式，其来源为 Bianca Maria Laudenzi、Caterina Dalmaso、Lucas Omar Muller 的 Cardio-respiratory-model 项目，原项目记载为Apache-2.0。呼吸参数JSON保留原始来源记录，若本地来源目录附带许可证，原样复制到third_party。

血管网络、耦合与导出代码从用户本地科研工程提取，具体文件身份见provenance.json。本项目没有将第三方原生实现表述为独立重写源码，当前运行内核仍为原生2409；Arts2024 MATLAB版本另作源码参考收录。

Arts2024ContractionModel的完整源码保存于 `third_party/Arts2024ContractionModel/`，固定提交 `d8bebc1c9dc99031abe5412e09f1af9322aa276c`。上游此提交文件树没有独立LICENSE文件，原始Readme和作者注释均原样保留，不为其重新指定许可证。来源与逐文件身份见源码目录的SOURCE_PROVENANCE.json和SOURCE_MANIFEST.json。
