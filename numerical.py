"""高级设置。默认沿用开发版的合成谱基准，实际工况仍需检查收敛。"""

NUMERICAL = {
    'export_gap_pdf': True,  # 仅控制导出，不影响内部积分
    'viscoelastic': {'q_intervals': 512, 'angular_points': 64, 'relative_tolerance': 0.002},
    'mixed_friction': {
        'velocity_sweep': 'input',  # input 原顺序，ascending 升速，descending 降速，auto 升速失败后降速，both 双向独立核查
        'transport_points': 41,          # 独立输运/摩擦查表分辨率；可用321检查
        'relative_tolerance': 1e-8,
        'max_iterations': 100,
        'numerical_checks': {            # 正向与simulate拟合均执行；额外计算，结果单独保存
            'enabled': True,             # False只算输入工况，不代表数值精度已核查
            'representative_cases': 3,    # 从实际速度中选低/中/高代表点；不改变主扫描
            'relative_tolerance': 0.02,  # 加密前后允许相对变化2%，另加下方绝对容限
            'absolute_mu_tolerance': 1e-4, # 小摩擦分项的绝对容限；面积按tau=1MPa的灵敏度换算
            'absolute_load_fraction_tolerance': 0.001, # 流体承载比例的绝对容限
            'check_domain': True,        # 仅无限圆柱扩大截断域；finite胶块绝不扩大物理尺寸
            'maximum_cells': 1025,       # 核查所需网格超过上限会报告未完成，不冒充通过
        },
    },
    'macro_contact': {
        'domain_half_width_m': None,  # None 自动取 6 倍 Hertz 半宽，仅无限圆柱
        'reference_length_m': None,
        'solver': {
            'cells': 129,             # 均匀压力单元数；通常129/257/513检查收敛
            'relative_tolerance': 1e-9,
            'max_iterations': 80,
            'edge_pressure_ratio_tolerance': 1e-4, # 仅旧圆柱远场截断检查；finite模式的物理边缘不应用此阈值
        },
        'contact_table': {            # 仅persson读取；远场极小压力保留正值，不加压力地板
            'minimum_pressure_pa': 1e-100,
            'maximum_pressure_pa': 2e5, # 必须覆盖局部峰值；范围不足明确报错，不外推
            'points': 601,           # 独立于泄漏数据库；远场尾部与工作区分配不同密度
        },
    },
    'contact_pressure': {             # 接触数据库，不是流体入口压力
        'reference_pa': 1.0e5,         # 参考接触压力，Pa；扫描包含该点
        'upper_factor': 2.0,           # 扫描上限/参考压力；必要时为泄漏自动扩展
        'number_of_points': 110,       # 基础压力节点数，近似对数分布
    },
    'options': {
        # original 原始 erf 且关闭储能/损耗修正，persson_2b 自洽扩散，mueser 原版 AreaExact
        'area_model': 'persson_2b',     # 全部粗糙接触任务共用
        'diffusion_gamma': 0.42,        # 仅 2B 压力扩散，独立于下方储能和材料 kappa
        'gamma': 0.4,                 # 弹性能量修正
        'pdf_afact': 1.0,             # 分布展宽修正
        'critical_relative_contact_area': 0.42,
        'critical_area_tolerance': 0.005, # 面积分数的绝对容差
        'n_q': 128,                   # 平均/临界间隙积分分辨率
        # conservative：准确谱积分、面积差守恒的尺度积分（推荐）
        # fortran：保留原右矩形和中心差分规则，供历史复算
        'pdf_scale_method': 'conservative',
        'pdf_log_step': 0.1,         # PDF尺度步长；需独立减半检查，导流分箱收敛不能代替它
        'pdf_max_relative_contact_area': 0.999,
        'pdf_min_relative_contact_area': 0.0001,
        'pdf_min_u1_m': 1e-12,
        'n_gap': 600,                 # 仅控制导出的间隙网格
    },
    'pressure_flow': {
        'closure': 'fortran_isotropic_bruggeman',
        'gap_points': 2049,           # 内部导流积分网格，独立于n_gap
        'quadrature_relative_tolerance': 0.002,
        'max_gap_refinements': 4,      # 临界点允许2049→4097→8193→16385→32769；不放宽精度要求
        'unresolved_flow_policy': 'zero_conductance_with_upper_bound',
    },
    'leakage': {
        'database_interpolation': 'log_pchip', # 对数保形插值；linear为线性插值
        'compute_upper_bound': True,   # 遗漏PDF概率的导流界限
        'solver': {
            'nodes': 201,             # 初始空间网格点数
            'output_points': 1001,    # 导出的压力曲线点数
            'tolerance': 1e-5,        # 空间求解收敛容差
            'max_nodes': 20001,       # 自适应空间网格点数上限
        },
    },
}
