"""只修改选中的模型。默认是旧版合成谱混合润滑算例，SI 单位，温度 °C。
黏弹干摩擦示例见 README.md。材料路径相对于项目目录。"""
from numerical import NUMERICAL

# 01 材料。upper 上体 / lower 下体，另一侧刚性。圆柱目前只支持上体变形。
MATERIAL = {
    'model': 'elastic',  # elastic / viscoelastic
    'deformable_body': 'upper',
    'poisson_ratio': 0.5,
    'elastic': {'young_modulus_pa': 3e6},
    'viscoelastic': {  # 目前仅 flat + dry + 刚体侧粗糙
        'material_directory': 'inputs/materials/DemoSLS',
        # 目录下 material.json 记录参考温度与模量类型，master_curve.dat 为 Hz, MPa, MPa
        'shift_model': 'table',  # table 读取 shift_factors.dat (°C,aT,bT) / manual / none 仅参考温度
        'manual_shift': {'aT': 1., 'bT': 1.},
        'frequency_policy': 'error',  # error / constant_endpoint 仅诊断
        'kappa': 0.5,  # S(q) 修正系数；Persson GOOD 使用 0.6
        'strain_softening': False,  # 预留 nonlinear.dat，不支持开启
    },
}

# 02 粗糙度。只读取选中侧。两列为 log10(q [1/m]), log10(C [m⁴])，保留原谱头。
ROUGHNESS = {
    'rough_surface': 'upper',  # upper / lower；双侧暂不支持
    'upper': {'path': 'inputs/mixed_benchmark_psd.dat', 'scale_c': 1., 'tail_is_extrapolated': False},
    'lower': {'path': 'examples/viscoelastic/roughness.dat', 'scale_c': 1., 'tail_is_extrapolated': False},
    'cutoff_model': 'from_file',  # from_file / wavevector / rms_slope，仅截短，不补尾
    'wavevector': {'q_max_m_inv': 1e6},
    'rms_slope': {'target': 1.3},
}

# 03 几何。轴向长度用于 N 和 N/m 换算。有限胶块厚度仅记录。
GEOMETRY = {
    'type': 'cylinder_plane',  # cylinder_plane / finite_cylindrical_pad / flat
    'contact_model': 'persson',  # smooth 仅光滑宏观干接触检验
    'cylinder_plane': {'radius_m': 5e-3, 'axial_length_m': 0.01},
    'finite_cylindrical_pad': {
        'outer_radius_m': 0.17, 'axial_length_m': 0.10, 'sliding_length_m': 0.03,
        'length_definition': 'projected',  # projected 投影长度 / arc_length 弧长
        'rubber_thickness_m': 0.02,
    },
    'flat': {'length_m': 0.03, 'width_m': 0.10},  # 均匀压力；输入总力时才需要面积
}

# 04 工况。圆柱用 line_load 或 normal_force，平面用 pressure 或 normal_force。
# 混合正向载荷可给列表。拟合优先用实验表，若未给载荷则用此处单值。
CONDITIONS = {
    'temperature_c': 20.,
    'load_type': 'line_load',
    'line_load_n_m': 2.,  # 例如 [310., 910., 1510., 2110.]
    'normal_force_n': 40.,
    'pressure_pa': [1e4, 5e4, 1e5],  # contact / flow_factors 至少 3 个递增正数
    'velocity_model': 'list',  # list / logspace；混合为下壁速度，干摩擦为相对速度
    'velocity_list_m_s': [1e-8, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3],
    'logspace': {'v_min_m_s': 1e-8, 'v_max_m_s': 1., 'number_of_points': 81},  # 含首尾
}

# 05 界面。所有应力均作用于真实接触面积。拟合任务使用自身的参考强度。
INTERFACE = {
    'model': 'constant',  # none / constant / gaussian / logarithmic / power_law / master_curve / custom
    'constant': {'shear_stress_pa': 1e6},
    'gaussian': {'peak_stress_pa': 9e6, 'background_stress_pa': 0.,
                 'peak_velocity_m_s': 5e-3, 'width_decades': 3.723},  # log10(v) 半高全宽，峰高为增量
    'logarithmic': {'reference_stress_pa': 1e6, 'reference_velocity_m_s': 1e-3,
                    'slope_pa_per_decade': 1e5},  # 负应力截为 0
    'power_law': {'reference_stress_pa': 1e6, 'reference_velocity_m_s': 1e-3, 'exponent': 0.1},
    'master_curve': {'path': 'inputs/shear_stress.dat'},  # 两列 log10(v [m/s]), τ [Pa]
    'temperature_shift': {
        'model': 'none',  # none / arrhenius / table / bulk (仅黏弹材料)
        'activation_energy_ev': 1., 'reference_temperature_c': 20.,
        'shift_factors_file': 'inputs/shear_shift.dat',  # 两列 °C, log10(aT)
    },
    'custom': {'module_file': 'examples/contact_shear_model.py', 'function': 'shear_strength',
               'parameters': {'shear_strength_pa': 1e6}},  # 仅圆柱，使用可信代码
}

# 06 流体。独立剪切流动因子的测试速度不影响摩擦计算。
FLUID = {
    'type': 'liquid',  # liquid / gas（仅泄漏）
    'rheology': 'newtonian',
    'viscosity_pa_s': 0.1,
    'wall_slip': {'model': 'none', 'upper_slip_length_m': 1e-8, 'lower_slip_length_m': 1e-8},
    # none / navier；混合润滑与独立剪切流动目前只支持 none
    'gas': {'mean_molecular_speed_m_s': 471., 'viscosity_pa_s': 1.82e-5,
            'ambient_pressure_pa': 1e5, 'reference_pressure_pa': 1e5},
    'flow_factors': 'both',  # both / pressure，仅独立流动任务
    'shear_flow': {'lower_wall_velocity_m_s': 0., 'upper_wall_velocity_m_s': 0.01,
                   'pressure_gradient_pa_m': 0., 'pressure_floor_pa': 0.},
}

# 07 润滑。正向与拟合共用。混合润滑内部自动计算两类流动因子。
LUBRICATION = {
    'regime': 'mixed',  # dry / mixed
    'inlet_pressure_pa': 0., 'outlet_pressure_pa': 0.,  # 小、大坐标端表压
    'cavitation': {'model': 'mass_conserving', 'friction': 'uniform_wetted_fraction'},
    'minimum_shear_gap_m': 1e-9,
}

# 08 密封。独立气体为 ballistic，液体可附加等效气体估算。
LEAKAGE = {
    'geometry': 'oring_hertz',  # 下列四选一，入口在小坐标端
    'oring_hertz': {'cross_section_diameter_m': 3e-3, 'peak_pressure_pa': 1e5},
    'square_ring': {'length_m': 1e-3, 'reference_contact_pressure_pa': 1e5},
    'prescribed_profile': {'pressure_file': 'examples/data/seal_pressure_profile.csv',
                           'file_format': 'csv', 'interpolation': 'pchip'},
    'gaussian': {'length_m': 1e-3, 'peak_pressure_pa': 1e5, 'sigma_m': 2e-4},
    'seal_width_m': 1e-2,  # 密封周长，圆形塞子填 2πR
    'inlet_pressures_pa': [0., 1e4, 2e4, 5e4], 'outlet_pressure_pa': 0.,
    'coupling': 'local_unloading',  # local_unloading / fixed_contact
    'conductance_model': 'effective_medium',  # effective_medium / critical_junction
    'percolation_policy': 'legacy_spc_plateau',  # legacy_spc_plateau / physical_zero
    'spc': 0.8, 'compute_equivalent_gas': True,  # Navier 滑移时关闭气体估算
}

# 09 反演。复制 inputs/experiment_template.xlsx，填写后另存为 experiment.xlsx。
STRENGTH_FIT = {
    'experiment_file': 'inputs/experiment.xlsx',
    'source': 'simulate',  # simulate / saved_forward；后者指向各单载荷结果目录
    'saved_forward_directories': ['results/my_forward'],
    'fit_model': 'constant', 'reference_strength_pa': 1e6,
    'sliding_direction': 1, 'weighting': 'equal',  # equal / standard_uncertainty_mu
    'speed_range_m_s': [None, None],
    'minimum_solid_coefficient_at_1mpa': 1e-5,
    'diagnostics': {'maximum_relative_rmse': 0.1, 'maximum_tau_ratio_across_loads': 2.,
                    'maximum_reduced_chi_square': 4.},
}

# 10 预留功能。开启会明确报错，避免把未实现的效应当作已计算。
ADVANCED = dict(flash_temperature=False, capillary_force=False, normal_adhesion=False, transient=False)
