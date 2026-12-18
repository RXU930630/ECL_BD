# 12G 与 12H · 稳态弹性混合润滑敏感性

在项目根目录运行。读取本地 parameters.py 与 numerical.py 的材料、PSD、几何、界面、黏度、速度和线载荷。默认文件是合成算例，用户数据自行保存在本地。要求弹性上体、混合润滑、圆柱、正且互异的速度，载荷支持标量或列表。

```text
python examples/mixed_sensitivity/check.py --output results/sensitivity
```

使用新的输出目录。普通 python main.py 不会自动做这项研究。按 0.999、0.9999、0.99999、0.999999 独立建表，覆盖本次研究的面积上限。每个载荷独立升速和降速。各次计算共享同一截断下的接触和输运表，不跨方向传递解。此任务不执行常规网格和计算域加密，远场边缘检查保留为 edge_ok，False 时应扩大域复算。方向核查不代替网格核查。失败记录在 failed_runs 中，未完成的方向不拼接。多组扫描耗时可能较长。

## mixed_sensitivity.xlsx 和同名 CSV 表

- mixed_sensitivity 保存速度、线载荷、截断、方向、摩擦分项、真实面积除以轴向宽度、最小平均间隙、流体承载比例及边缘检查。mu_solid 使用本地界面定律。对常数强度 tau 也可直接用 tau × area_per_width_m / load_n_m 得到固体项。
- cutoff_deltas 按方向、载荷、速度、剪切截断配对，报告当前值减去 0.999 的值。承载比例差乘 100 得百分点。
- directions 比较升降速主解，采用 numerical_checks 的混合容差，并比较两种压力剖面的最大绝对差。主解采用输入文件中给定的剪切截断。缺少任一方向时不做配对。
- transport 为独立查表节点，K_pdf_lower_m3、K_pdf_upper_m3 是未解析概率取极端导流假设的局部界限。下界为零而上界为正时不能确认阻断。K_used_m3 包含大间隙过渡。max_u1_m 是尺度中心最大值。large_center_mass 和 large_center_volume_over_gap 筛查中心大于 40 倍 max(RMS 高度, 能量平均间隙) 的概率和体积贡献。它们只提示异常长尾，不删除数据。
- shear_peaks 给出各组滑动剪切在采样点的最大值。interior=False 表示端点，不能称为已定位峰值。

## 如何解释剪切分解

保持每个速度已求出的间隙 h、压力及液体充满度 theta 不变。令权重为 eta × |v| × theta × dx / (h × W')。
mu_smooth 是权重之和，mu_phi_f_increment 和 mu_phi_fs 分别加权积分 phi_f−1 和 phi_fs。
三项相加等于 mu_sliding。再加 mu_pressure 得到 mu_fluid，最后加 mu_solid 得到 mu_total。
mu_smooth_full_wet 仅在此基准中将 theta 取 1。两个基准都没有重新求解光滑表面或无空化工况。
两种粗糙修正都依赖逆间隙，不能当作两个独立的实验机制。

后处理将尺度间隙剪切截断设置为 0.5、1、2、5 nm 并保留用户指定值。从原尺度概率重建 phi_f，沿用同一大间隙过渡和 PCHIP，重新计算 phi_fs。检查用户截断下的结果能否重现原始剪切。截断只影响本模型的壁面摩擦，不改变压力、空化、接触或流量。被排除的薄膜剪切未被转为固体摩擦。此研究不含困液、瞬态、黏弹性宏观响应或分子润滑。

运行 python examples/mixed_sensitivity/verify.py 检查分解、剪切截断和工况配对。

### 精度提示

发布包的合成示例为普通任务采用较粗的 pdf_log_step=0.1。本次测试中 0.99999 和 0.999999 的输运表出现未解析的零下界，程序保留前两组并返回部分完成。遇到 Mixed transport PDF is unresolved 时，在 numerical.py 中逐步减小 pdf_log_step，使用新目录重算并比较。较小步长也不保证所有表面均可解析。切勿将缺失结果补零或当作真实封闭。
