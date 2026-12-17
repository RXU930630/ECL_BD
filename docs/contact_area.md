# 三种粗糙接触模型

在 numerical.py 的 NUMERICAL['options'] 中设置 area_model。main.py 的任务名和结果文件名保持不变。
切换模型后，重新生成正向结果再拟合。saved_forward 读取保存时的物理条件，当前设置不会重算旧数据。

| area_model | 面积 | 压力扩散 | 弹性储能及黏弹损耗 |
|---|---|---|---|
| original | 原始 erf | 原始 | 两个权重均为 1 |
| persson_2b（默认） | 自洽 erf | 每个方差增量乘 S_D | 分别使用 S_U 和 S_F |
| mueser | Rubber Friction 的 AreaExact | 原始 | 分别使用 S_U 和 S_F |

三个权重均取 S(A) = c + (1−c) A²，A 指相对面积。各参数独立。

- S_D 的 diffusion_gamma 默认 0.42，范围 (0,1]，仅 2B 使用。
- S_U 的 gamma 沿用 0.4。S_F 的 kappa 沿用 parameters.py 中的 0.5。
- 临界渗流面积 critical_relative_contact_area 也常取 0.42，含义与扩散系数无关。
- 界面剪切贡献使用面积本身，不能再乘储能或损耗修正。

这里的 2B 是对 [Dapp、Prodanov 和 Müser (2014)](https://arxiv.org/pdf/1406.6151) 式 (6)–(10) 的实现选择。
把扩散修正用于等温黏弹性裸压力方差是本程序的建模扩展，尚未验证其对不同谱和材料的普适性。
mueser 沿用上传的 2026 年 Fortran 拟合式，与论文预印本式 (15)–(16) 有差别，见[系数与 GOOD 对照](viscoelastic.md#good-2026)。

## 数值方法

令 B 为未修正的无量纲累计压力方差参数，z=1/(2√B)。弹性时 z=p/(E*√(π I₃))，I₃=∫q³C(q)dq。
2B 求解 dG/dB=S_D(A)，G(0)=0，A=erf(1/(2√G))。
设 r=G/B，则 dr/dln(z)=2(r−S_D)，A=erf(z/√r)。从完全接触端 r=1 向较小的 z 积分。
每次评估右端时都更新 A 和 S_D。这样不同 PSD、压力、速度可共用同一无量纲解。
独立测试在 B 网格上反复积分更新 G，直至迭代收敛，与该解对照。

面积导数为 dA/dz=2 exp(−z²/r) S_D/(√π r^(3/2))。原始和 AreaExact 使用各自的解析导数。
两种间隙分布离散方法共用 dA/dln(q)=−(z/2)(dA/dz)q⁴C(q)/I₃。
临界压力根据选定面积函数反解。弹性储能单位为 J/m²，刚度为 −dp/dū。

    U/A₀ = πE*/2 ∫ q² C(q) A S_U(A) dq
    ū(p) = ∫ₚ^∞ [d(U/A₀)/dp'] dp'/p'

间隙积分核使用 d(A S_U)/dz = [γ+3(1−γ)A²] dA/dz。
大 z 区间用指数积分保留极小的正间隙。PDF 仍为反射高斯近似，检查概率截断与一阶矩诊断。
工作流按源码指纹、算法版本及所选参数隔离混合润滑缓存。底层旧 JSON 和直接调用保留省略模型时的历史弹性行为。
旧版 MATERIAL 中若有 area_model，请移到 numerical.py，并按上表重新选取。

## 本地核查

在程序根目录执行以下命令。比较工具单独输出简单的 Excel 表，不修改常规任务的输出。

    python scripts/verify_inputs.py
    python examples/viscoelastic/verify_area.py
    python examples/viscoelastic/verify.py
    python examples/viscoelastic/compare_area.py

可重复指定 --psd 文件路径，或用 --good 指定原 Rubber Friction ZIP。--output 指定新的工作簿路径。
弹性比较统一取 E*=4 MPa，与实际实验材料无关。黏弹比较统一取 150 kPa、20 °C，默认用 DemoSLS。
给出 --good 时所有谱共用 GOOD 模量以隔离谱的影响。超出模量频带时本比较采用常端点，仅用于数值比较。
弹性压力以 p/(E*×RMS slope) 归一化，因此相同归一化压力下各谱的面积相同，储能、间隙和刚度仍随谱变化。
