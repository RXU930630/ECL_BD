# ECL_BD · 0.3.0.dev7

在项目根目录运行，建议 Python 3.12，最低 3.11。

```text
python -m pip install -r requirements.txt
python scripts/check_installation.py
python main.py
```
开发版 12G/12H 增加了[弹性混合润滑敏感性研究](examples/mixed_sensitivity/README.md)，普通计算入口保持不变。


默认运行合成谱的弹性混合摩擦对照。这个基准对远场截断敏感，数值核查会提示
needs_attention。它用于核对程序版本，不能用作实验标定。重跑前请指定空目录。

| 日常入口 | 内容 |
|---|---|
| [main.py](main.py) | TASK、SAVE_PLOTS、OUTPUT_DIRECTORY |
| [parameters.py](parameters.py) | 材料、表面、几何、工况、界面、流体、润滑、密封及拟合 |
| [numerical.py](numerical.py) | 网格、查表、积分、求解及收敛核查。通常沿用默认值 |

## 任务与生效参数

| TASK | 其他选择 | 主要输入 |
|---|---|---|
| contact | elastic | pressure_pa 至少三个递增正数 |
| contact / flow_factors | viscoelastic | [局部接触及输运表](docs/viscoelastic.md)，按 pressure_pa、速度及温度生成 |
| flow_factors | elastic + liquid | 同上，另读 FLUID 的剪切流动测试条件 |
| macro_contact | elastic + 圆柱 | GEOMETRY、载荷。smooth 仅用于光滑干接触 |
| leakage | elastic | LEAKAGE 选择密封几何、表压及周长，FLUID 选液体或气体 |
| friction | elastic + 圆柱 + dry 或 mixed | 载荷、速度及界面强度。混合自动计算两类流动因子 |
| friction | viscoelastic + flat + dry | 均匀名义压力、速度、材料目录，粗糙度在刚体侧 |
| strength_fit | elastic + 圆柱 + mixed | [实验表与拟合](docs/shear_strength_fit.md)，当前拟合单个共享常数 |

圆柱包括 cylinder_plane 与 finite_cylindrical_pad，当前上部弹性、下部刚性。
[有限曲面尺寸](docs/finite_geometry.md)直接给出流向边界。无限圆柱默认域半宽为 6 倍 Hertz 半宽。
载荷用 load_type 选择。line_load 为 N/m，绝不再除长度。normal_force 为 N，仅除一次轴向长度。
混合正向可用列表依次运行。拟合从 Excel 获取速度和载荷，缺载荷时才用参数中的单个载荷。
把 inputs/experiment_template.xlsx 另存为 inputs/experiment.xlsx，填好并关闭后再运行。

## 一个可直接试的黏弹性算例

从默认配置开始，保留 main.py 中的 friction，在 parameters.py 对应位置修改以下键。
也可以把这几行临时加到该文件末尾，测试完删除，避免覆盖上方选择。

```python
MATERIAL['model'] = 'viscoelastic'
ROUGHNESS['rough_surface'] = 'lower'
GEOMETRY['type'] = 'flat'
LUBRICATION['regime'] = 'dry'
CONDITIONS.update(load_type='pressure', pressure_pa=[1e4, 1e5], velocity_model='logspace')
INTERFACE['model'] = 'gaussian'
```

默认 logspace 从 1e-8 到 1 m/s，共 81 点，含首尾。每十倍速度 10 个间隔。
切回 list 使用实验速度。混合取下平面有符号速度，圆柱干摩擦取上体相对下体速度，
平面黏弹干摩擦取正速度大小。示例使用合成材料，剪切参数仅演示。
[材料库与导入命令](inputs/materials/README.md) · [黏弹性理论与限制](docs/viscoelastic.md)

## 从旧输入迁移

- 保留旧工程，解压到独立目录。先选 TASK，再按新模板转填，避免把旧参数整份覆盖进去。
  底层 run_project 仍支持旧字典和旧开关。examples/silicone_forward_parameters.py 是旧字典的正向示例。
- 旧 mixed_friction.lower_wall_velocities_m_s 对应 CONDITIONS.velocity_list_m_s。
  旧 macro_contact.geometry 改选 GEOMETRY.type，原 transverse_width_m 填到所选圆柱的 axial_length_m。
- 界面 constant 的 shear_stress_pa 单位 Pa。gaussian 的 width_decades 是 log10(v) 半高全宽，
  等于旧 gaussian_log_velocity 标准差的 2.35482 倍。对数模型按每个速度数量级的应力增量定义，
  幂律使用参考速度。界面表为两列纯数值，支持 # 注释，不直接读取含参数头的 Fortran 剪切文件。
  温移后查表不外推。Arrhenius 以指定温度为基准，bulk 用主曲线 aT。
- PSD 截止只允许在原谱内截短。rms_slope 从 q0 积分 2πq³C(q)，求均方根等于目标的波数。
  tail_is_extrapolated 仅标记原文件，程序不会自动补尾。
- 旧输出文件、工作表和列名沿用。[输出定义](docs/output_format.md) ·
  [数值核查](docs/mixed_numerical_checks.md) · [常见问题](docs/local_run.md)。
  python scripts/verify_inputs.py 可复查新接口。

本版没有黏弹性混合润滑、应变软化、Flash temperature 或宏观黏弹变形。

## Rubber Friction 等温对照

[三种接触面积模型和验证方法](docs/contact_area.md) · numerical.py 的 options.area_model 统一选择 original、persson_2b（默认）或 mueser。
使用 `python examples/viscoelastic/compare_area.py` 生成独立对照表。复现 dev4 的独立干摩擦请选择 mueser。

[GOOD 对照记录、面积公式与适用范围](docs/viscoelastic.md#good-2026)

```text
python examples/viscoelastic/compare_good.py "AI.QQQ.RubberFriction.20.11.2026.GNU.zip"
```

脚本读取你本地已有的 ZIP，不执行其中的程序。输出 results/good/comparison.xlsx 和 comparison.png。
