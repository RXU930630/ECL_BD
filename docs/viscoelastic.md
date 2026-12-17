# 黏弹性微观接触与输运表

在 main.py 选择 `contact` 或 `flow_factors`。从开发版默认配置开始，在 parameters.py 最后加入以下示例。

```python
MATERIAL['model'] = 'viscoelastic'
ROUGHNESS['rough_surface'] = 'lower'
CONDITIONS.update(pressure_pa=[1000., 5000., 10000.], temperature_c=20.,
                  velocity_model='list', velocity_list_m_s=[1e-5, 1e-3, .1])
```

两项任务直接使用局部名义压力 Pa 与相对速度大小 m/s 的所有组合。一次运行对应一个温度。
载荷、圆柱几何、界面剪切强度及独立流量测试用的上下壁速度均不参与。
使用刚性粗糙面扫过光滑黏弹半空间的稳态近似。BD 粗糙软胶与光滑玻璃仍用原弹性路径。
flow_factors 读取 FLUID 的牛顿液体黏度和无滑移条件，both 同时计算剪切流动与壁面摩擦因子。
采用 numerical.py 中 conservative 尺度积分。频散显著时在低波数端自动加密，仍需独立检验尺度分辨率。

## 局部模型

参考 [Scaraggi 与 Persson (2015)](https://doi.org/10.1063/1.4936558) 的[附录式 A20](https://arxiv.org/pdf/1506.06955)。
单侧刚性粗糙、各向同性、泊松比恒定时，令 M=E(qv cosφ,T)/(1−ν²)，尖括号表示方向平均。

    B(q) = π/(4p²) ∫ q³ C(q) ⟨|M|²⟩ dq
    U/A₀ = π/2 ∫ q² C(q) ⟨Re M⟩ P S_U(P) dq
    ū(p) = ∫ₚ^∞ [∂(U/A₀)/∂p′] dp′/p′

B 从 q₀ 累积至当前 q，储能从 q₀ 至 q₁。压力导数固定速度和温度。
B 决定面积，储能仅用实部，未分辨高度方差始终由原始 PSD 决定。
2B、AreaExact 和将局部条件间隙用于反射高斯 PDF、各向同性有效介质及剪切插值均属模型扩展。
尚未考虑速度诱导的输运各向异性、宏观变形记忆、液膜压力反馈和闪温。

## 输出和核查

- viscoelastic_results.xlsx 包含 contact_table、按任务选择的 pressure_flow_table 和 shear_flow_table，以及 viscoelastic_checks。各表有同名 CSV。
- 面积、平均间隙 m、单位面积储能 J/m² 和法向刚度 Pa/m 按速度和压力查找。剪切流动因子为无符号幅值。phi_f、phi_fs、phi_fp 为壁面摩擦因子。
- export_gap_pdf 控制 gap_pdf_*.csv。连续分布不含零间隙处的接触概率，索引见 contact_table。
- 加倍 q 和角度分辨率核查四个接触量。另查压力流动表的 status、积分差异与概率截断，单独减半 pdf_log_step 检查尺度收敛。接触核查通过不代表输运或实验验证通过。
- `python examples/viscoelastic/verify_tables.py` 检查弹性极限、复模量分离、速度响应、能量导数与工作簿。

## 两个Persson输入文件

主曲线：首行可为材料名，后面三列 f[Hz], storage[MPa], loss[MPa]。
温移表：首行可为材料名，后面三列 T[C], aT, bT（线性值，均为正）。
空行及#或!开头注释可用；频率/温度严格递增，不静默排序、平滑或补尾。
默认标准主曲线表示Young模量；shear或reduced必须显式选择，分别换算
E=2(1+nu)G及E=(1-nu²)E_reduced，然后内部只执行一次接触约化。

E(omega,T)=bT E(aT omega,Tref)。参考温度须与温移表的单位移位点一致。
可以不填温移文件且在参考温度计算；也可手填shift_factors={'aT':...,'bT':...}，
与shift_factors_file二选一。参考温度为必填元数据，程序不从材料名称猜测。
温移表的log(aT)、log(bT)按温度线性插值，不外推。
模量在log频率上用保形插值；正模量/损耗用log值，含零损耗时直接插值损耗。
默认frequency_policy='error'：移位后频率覆盖不足则停止。
显式constant_endpoint仅用于诊断，超出范围时记录out_of_band，不能当作测得的外推。
有限带宽数据的独立插值不保证Kramers--Kronig因果一致性。

## 运行已知解析例子

    python examples/viscoelastic/run_example.py

默认results/run须为空。可用 --output 指定另一空目录，--temperature 10 改温度。
示例材料是明确标记的合成标准线性固体，不是用户橡胶：
E0=1MPa, Einf=10MPa, tau=0.01s，参考温度20C。
E'=E0+(Einf-E0)(omega*tau)^2/(1+(omega*tau)^2)，
E''=(Einf-E0)omega*tau/(1+(omega*tau)^2)。配套温移表为演示假设，非实测。
master_curve.dat、shift_factors.dat及roughness.dat均在示例目录中。

## 日常参数与开关

在 main.py 选择 friction。在 parameters.py 选择 MATERIAL.model=viscoelastic、
ROUGHNESS.rough_surface=lower、MATERIAL.deformable_body=upper、GEOMETRY.type=flat、
LUBRICATION.regime=dry 和 CONDITIONS.load_type=pressure。输入速度大小，单位 m/s。
可交换上下体，但粗糙度须在刚体侧。仅给总力时用平面面积换算名义压力。
材料库格式见 [材料说明](../inputs/materials/README.md)。旧版底层字典调用仍可用。

## 理论与摩擦分解

采用Persson等温、稳态、各向同性单侧刚性粗糙面对光滑黏弹半空间的公式：
https://doi.org/10.1063/5.0293616 的式17--20，其中式18的面积关系可选，默认用 [2B 自洽压力扩散](contact_area.md)。

G(q)=1/8 integral[q0,q] dq q³ C(q) integral[0,2pi] dphi
 |E(q v cos(phi))/((1-nu²)p)|²。令 z=1/(2sqrt(G))，经典模型取 P(q)=erf(z)。
S(q)=kappa+(1-kappa)P(q)²，默认kappa=0.5（与旧间隙能量gamma独立）。
mu_visco=1/2 integral dq q³ C(q) P(q)S(q) integral dphi
 cos(phi) Im[E(qv cos(phi))/((1-nu²)p)]。
四象限对称性在代码中显式处理。损耗输入为非负幅值；复数API采用exp(+i omega t)，
负频率为正频率的共轭，与原版另一傅里叶号约定的物理耗散相同。

mu_adhesive=tau*P(q1)/p，代表真实接触面积上的界面剪切，不是法向黏附力。
本任务为干态，因此mu_fluid=0；mu_total=mu_viscoelastic+mu_adhesive。
这些系数均按同一名义压力归一化；不用接触面积内平均应力替代名义压力。

谱积分拆分每个PSD折点，用各小区间精确的q³C谱矩及中点材料响应，累加G。
角积分使用Gauss节点，分别加倍谱分辨率和角分辨率核查mu和面积；
核查不改变主结果。只有压力、速度变化时同一速度的材料积分在内存复用。

## 验证及限制

可独立运行 `python examples/viscoelastic/verify.py` 重复8项检查。

测试覆盖SI转换、温移、模量类型、频率越界、无耗散弹性极限、正反向对称、
全接触角积分系数、以及与独立DOP853连续ODE积分对照。
原NBR格式文件可读取，但未将其与同工况Fortran的摩擦输出完成对照；不能声称原版复现。
本阶段未实现宏观黏弹变形/滚动损耗、液膜耦合、热、应变软化、法向黏附或双侧粗糙。
软体自身粗糙不能直接套用刚性粗糙扫过软体的损耗公式，因此该组合明确拒绝，而不把所有黏弹损耗设为0。
原混合润滑和tau拟合仍拒绝viscoelastic；禁止把独立干摩擦结果不加说明地加到旧液膜解。

后续混合润滑的目标分解为mu_viscoelastic+mu_adhesive+mu_fluid，但还需要
自洽地更新接触面积、平均间隙/输运闭合及宏观材料响应；不能只把E换成复数或加一个摩擦常数。

## GOOD 2026

仅用于等温、刚性粗糙面与光滑黏弹半空间的均匀名义压力干摩擦。
原版 AI.RubberFriction.12.10.2026.f90 第 15459 行默认 iold=1，
第 25100 行附近计算面积，AreaExact 在 32800 行。手册的积分等价于 erf，
这份代码另用两项组合。AreaExact 是子程序名，其物理精度尚需实验验证。

### 面积公式出处

- `iold=0` 对应 Persson 经典解。见 [2001 年理论论文](https://doi.org/10.1063/1.1388626)、[2006 年综述式 (20)](https://arxiv.org/pdf/cond-mat/0603807) 和 [2025 年综述式 (18)](https://arxiv.org/pdf/2507.18782)。
- 同一压缩包内 `iold.AI.RubberFriction.14.09.2026.f90` 第 17990 行将 `iold=1` 指向 [Dapp、Prodanov 和 Müser (2014)](https://doi.org/10.1088/0953-8984/26/35/355002) 的式 (15)。该研究拟合粗糙弹性接触模拟数据。[公开预印本](https://arxiv.org/pdf/1406.6151) 式 (15)–(16) 使用切换函数和系数 1.075、1.025。下方组合式的直接来源是 Fortran 的 AreaExact，具体系数的独立发表出处尚未确认。2026 表示代码版本。

dev4 默认使用 AreaExact。dev5 起在 numerical.py 的 options 中选择 `'area_model': 'mueser'` 可复现该面积公式。与 GOOD 对照另设 kappa=0.6。
取 z=p/(2√G_stress)、u=z√(π/2)。新选项为

    P = 1.1281 erf(u/1.1281) + (1−1.1281) erf(u/0.729253)³

每个波数的 P 均参与 P S(P) 权重，末端面积决定界面剪切贡献。
小 z 时 P/erf(z) 趋于 √(π/2)，大 z 时两者趋于 1。
仅改最后的面积或拟合强度无法同步修正黏弹损耗。dev5 的统一选择也用于弹性、混合润滑和重新模拟的拟合。

### 复现步骤

从项目根目录运行 README 中的命令，或直接传入内层 GOOD.data.Emodulus.RoadSurface.zip。
脚本校验内层 ZIP 的 SHA256，限定本算例。可加 --output 指定空目录。
可选 --rerun 指向独立 Fortran 复跑的 VERY_...5sigm0...WITH.and.WITHOUT.FLASH 文件。
脚本先核对第 307 行起的 300 行无温升数据。第一段有温升，含额外绘图点，不能混入。
仅传档案时对照历史数据，不编译 Fortran。

复跑使用 GNU Fortran 14，-mcmodel=large -ffree-line-length-none -O1 -std=legacy -fallow-argument-mismatch。
在独立目录保留原包辅助输入，覆盖 GOOD 的 IN 文件，编译 12.10.2026 源码。
原版完整运行后报告 IEEE_UNDERFLOW_FLAG、IEEE_DENORMAL，输出均为有限值，冷段与历史数据按打印精度逐项相同。
另一次只在副本增加诊断输出，核实 q 网格、温移、面积与速度。两次未修改原始文件。

- Yokohama 02A，20 °C，名义压力 0.15 MPa，ν=0.5，线性材料，无应变软化。
- Toom_surface_long 的实测谱止于约 5.0024e6 /m。为对齐原版，仅此脚本按最后 5% 对数波数区间的割线延长至实跑 q1=8066985.595328124 /m。正常程序不自动延长。原版离散 RMS slope 为 1.297，连续积分为 1.29442。
- 低频角度节点会低于模量表下限，按原版取端值。日常默认仍拒绝超频带。
- 界面高斯增量 1.9 MPa、中心 log10(v)=-3.2、半高全宽 2.5 decades。为对齐第三列，额外加 0.18 无量纲背景，仅在脚本内计入一次。第二列是黏弹分量。总摩擦为二者之和。
- right_rule 仅用于诊断。原版右端点角度积分 200 点，波数步长 0.03，共 392 点。主输出界面项和面积用 PP(391)，黏弹积分算到 392。Python 正常用 q1 末端面积，保留分段谱矩与高斯角度积分。速度由输入下限与温移重建，按打印精度核对。
- 比较表每项为 300 点平均绝对相对差（%），界面含背景。refined 相对 area_exact，其余相对 GOOD。

| 模型 | A/A0 | 黏弹 | 界面含背景 | 总计 |
|---|---:|---:|---:|---:|
| erf | 20.4573 | 19.1945 | 6.3588 | 15.6991 |
| area_exact | 0.3569 | 0.2341 | 0.0765 | 0.1358 |
| refined (1024,128 vs 512,64) | 0.00027 | 0.00054 | 0.00003 | 0.00028 |
| right_rule | 0.0080 | 0.0093 | 0.0067 | 0.0073 |

独立交叉核查只把 Fortran 副本 iold 改成 0，Python 显式选择 erf 的面积、黏弹和总摩擦平均绝对相对差分别为 0.357%、0.276%、0.142%。
用同一 AreaExact 模型截在实测谱末端，面积平均增大约 15.52%，黏弹摩擦平均降低约 8.09%。
把表外低频损耗改为随频率线性降到零时，黏弹摩擦最大相对变化约 0.0093%。这些结论限此材料和输入。
