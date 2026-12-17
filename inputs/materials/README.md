# 本地材料库

每份材料或不同批次放一个文件夹，例如 BD16VLO_batch01。更换材料只改
`MATERIAL['viscoelastic']['material_directory']`，同时核实泊松比和工作温度。
DemoSLS 是合成标准线性固体，用于试运行。原始 DMA、实验条件和出处建议另行存档。

| 文件 | 格式 |
|---|---|
| material.json | 必填 reference_temperature_c 与 modulus_type，另可记 name、source、批次 |
| master_curve.dat | 频率 Hz、储能模量 MPa、损耗模量 MPa，线性值 |
| shift_factors.dat | 选 table 时需要。温度 °C、aT、bT，均用线性因子 |
| nonlinear.dat | 可选存档。应变、储能模量比、损耗模量比，暂不参与计算 |

三列数据用空格分隔，首行可写材料名，第一列须严格递增。模板见 DemoSLS。
模量类型 young / shear / reduced 分别为 E、G、E/(1−ν²)。程序使用
E(ω,T)=bT E(aT ω,Tref)。参考温度取实际单位移位点。
只有主曲线时选 none 并在参考温度运行，或选 manual 手填该温度的 aT、bT。
界面剪切温移是另一套物性，不能把它的 log10(aT) 列当作这里的 aT。

## 从本地文件导入

在项目根目录执行以下命令。支持单套 Persson 的 IN_TREADCOMPOUND 文件或已规范命名的文件夹。
也支持直接读 ZIP 中的一套数据，嵌套 ZIP 请先单独取出。不会执行压缩包内的程序。
以下两个参考温度取自配套温移表，不要套用于其他材料。

```text
python scripts/materials.py --source "AI.QQQ.RubberFriction.20.11.2026.GNU.zip" --name Compound_B --type young --reference 22.4502
python scripts/materials.py --source "GOOD.data.Emodulus.RoadSurface.zip" --name Yokohama02A --type young --reference 19.9394
python scripts/materials.py
```

将引号中的名称换成实际路径。最后一条命令列出本地材料并核对主曲线、温移表。
导入不会覆盖已有材料，也不检查 nonlinear.dat 的物理适用性。
默认仅在测量频带内计算。超界时请先检查 q、速度、温度和 DMA 覆盖范围。
