"""Translate the three user files into the existing solver API, without changing user data."""
import json
from copy import deepcopy
from pathlib import Path
import numpy as np

from .area import DEFAULT_AREA_MODEL, MODELS

TASKS = ('contact', 'flow_factors', 'macro_contact', 'leakage', 'friction', 'strength_fit')


def choice(value, options, field):
    if value not in options:
        raise ValueError(f'{field}={value!r}，可选 {", ".join(options)}')
    return value


def sequence(value, *, positive=True):
    items = value if isinstance(value, (list, tuple)) else [value]
    if not items or any(type(x) not in (int, float) or not np.isfinite(x)
                        or (positive and x <= 0) for x in items):
        raise ValueError('载荷/压力应为正数，速度必须有限，列表不能为空')
    return list(items)


def velocities(c):
    if choice(c['velocity_model'], ('list', 'logspace'), 'velocity_model') == 'list':
        return sequence(c['velocity_list_m_s'], positive=False)
    grid = c['logspace']
    lo, hi, count = (grid[k] for k in ('v_min_m_s', 'v_max_m_s', 'number_of_points'))
    sequence([lo, hi])
    if type(count) is not int or count < 2 or lo >= hi:
        raise ValueError('logspace 需要 0 < v_min < v_max，点数为至少 2 的整数')
    speeds = np.geomspace(lo, hi, count)
    if np.any(np.diff(speeds) <= 0):
        raise ValueError('logspace 速度间隔小于浮点精度')
    return speeds.tolist()


def visco_settings(p, m, c, base, n, pressures, speeds):
    v = m['viscoelastic']
    if v['strain_softening']:
        raise NotImplementedError('应变软化尚未实现')
    folder = Path(v['material_directory'])
    meta = json.loads((base / folder / 'material.json').read_text(encoding='utf-8-sig'))
    if not isinstance(meta, dict):
        raise ValueError('material.json 需要一个对象')
    p['material']['master_curve_file'] = (folder / 'master_curve.dat').as_posix()
    mode = choice(v['shift_model'], ('none', 'manual', 'table'), 'shift_model')
    p['viscoelastic'] = dict(n, pressures_pa=pressures, speeds_m_s=speeds,
        area_model=p['options']['area_model'], diffusion_gamma=p['options']['diffusion_gamma'], temperature_c=c['temperature_c'], kappa=1. if p['options']['area_model']=='original' else v['kappa'], frequency_policy=v['frequency_policy'],
        reference_temperature_c=meta['reference_temperature_c'], modulus_type=meta['modulus_type'],
        shift_factors_file=(folder / 'shift_factors.dat').as_posix() if mode == 'table' else None,
        shift_factors=v['manual_shift'] if mode == 'manual' else None)


def fluid(p, f, temp, task, n, seal, rough):
    liquid = choice(f['type'], ('gas', 'liquid'), 'fluid') == 'liquid'
    if not liquid and task != 'leakage':
        raise NotImplementedError('气体仅用于泄漏')
    slip = choice(f['wall_slip']['model'], ('none', 'navier'), 'wall_slip')
    if slip == 'navier' and (not liquid or task not in ('leakage','flow_factors') or (task=='flow_factors' and f['flow_factors']!='pressure')):
        raise NotImplementedError('当前仅液体泄漏及独立压力流动支持 Navier 滑移')
    p['interface'] = dict(rheology=choice(f['rheology'], ('newtonian',), 'rheology'),
        rheology_parameters={'newtonian': {'viscosity_pa_s': f['viscosity_pa_s']}},
        wall_slip='no_slip' if slip == 'none' else slip,
        slip_parameters={'no_slip': {}, 'navier': {k:v for k,v in f['wall_slip'].items() if k != 'model'}})
    p['pressure_flow'] = n['pressure_flow']
    if task == 'flow_factors' and f['flow_factors']=='both':
        p['shear_flow'] = dict(f['shear_flow'], model='persson_interpolation', rough_surface=rough)
    if task == 'leakage':
        names = ('oring_hertz', 'square_ring', 'prescribed_profile', 'gaussian')
        geom = choice(seal['geometry'], names, 'leakage.geometry')
        p['leakage'] = {**n['leakage'], **{k:v for k,v in seal.items() if k not in names},
            'geometry_parameters': {geom: seal[geom]}, 'mode': 'spatial', 'fluid': f['type'],
            'compute_equivalent_gas': liquid and seal['compute_equivalent_gas'],
            'gas': dict(f['gas'], temperature_c=temp)}


def prepare(cfg, task, base, output):
    choice(task, TASKS, 'TASK')
    if not hasattr(cfg, 'MATERIAL'):  # legacy complete dictionary
        p = deepcopy(cfg.PARAMETERS)
        p['output_directory'] = output
        return p, switches(task, 'mixed', False)
    for name, enabled in cfg.ADVANCED.items():
        if enabled is not False:
            raise NotImplementedError(f'{name} 暂未实现')
    c, m, g, r, n = cfg.CONDITIONS, cfg.MATERIAL, cfg.GEOMETRY, cfg.ROUGHNESS, cfg.NUMERICAL
    temp = c['temperature_c']
    if type(temp) not in (int, float) or not np.isfinite(temp) or temp <= -273.15:
        raise ValueError('temperature_c 应为高于绝对零度的摄氏温度')
    rough = choice(r['rough_surface'], ('upper', 'lower'), 'rough_surface')
    psd = dict(r[rough])
    cut = choice(r['cutoff_model'], ('from_file','wavevector','rms_slope'), 'cutoff_model')
    if cut != 'from_file':
        psd[cut] = r[cut]['target' if cut == 'rms_slope' else 'q_max_m_inv']
    mat = choice(m['model'], ('elastic', 'viscoelastic'), 'material.model')
    ve = mat == 'viscoelastic'
    p = dict(output_directory=output, psd=psd, options=n['options'],
             material=dict(model=mat, poisson_ratio=m['poisson_ratio']),
             contact_pressure=n['contact_pressure'])
    options = dict(p['options'])
    old = m['viscoelastic'].get('area_model') if ve else None
    if old is not None and 'area_model' in options:
        raise ValueError('请删除 MATERIAL 中旧的 area_model，只在 numerical.py 的 options 中选择')
    options['area_model'] = old if old is not None else choice(
        options.get('area_model', DEFAULT_AREA_MODEL), MODELS, 'area_model')
    options.setdefault('diffusion_gamma', .42)
    if options['area_model'] == 'original':
        options['gamma'] = 1.
    p['options'] = options
    if not ve:
        p['material'].update(m['elastic'])
    lub = cfg.LUBRICATION
    regime = choice(lub['regime'], ('dry','mixed'), 'regime') if task in ('friction','strength_fit') else None
    fit = task == 'strength_fit'
    if fit and regime != 'mixed':
        raise NotImplementedError('拟合当前仅支持弹性混合润滑')
    if ve and task in ('contact','flow_factors'):
        p['macro_contact'] = dict(deformable_body=m['deformable_body'])
        p['mixed_friction'] = dict(rough_surface=rough)
        visco_settings(p,m,c,Path(base),n['viscoelastic'],sequence(c['pressure_pa']),velocities(c))
        p['viscoelastic']['table_task'] = task
        if task == 'flow_factors':
            if cfg.FLUID['wall_slip']['model']!='none':
                raise NotImplementedError('Viscoelastic flow tables require no slip')
            choice(cfg.FLUID['flow_factors'], ('both','pressure'), 'flow_factors')
            fluid(p,cfg.FLUID,temp,task,n,cfg.LEAKAGE,rough)
            p['fluid_friction'] = dict(minimum_shear_gap_m=cfg.LUBRICATION['minimum_shear_gap_m'])
        flags = switches('contact',None,True)
        flags['compute_gap_pdf'] = n['export_gap_pdf']
        return p,flags
    if ve and not (task == 'friction' and regime == 'dry' and g['type'] == 'flat'):
        raise NotImplementedError('黏弹性支持 contact、flow_factors 和 friction + dry + flat')
    flags = switches(task, regime, ve)
    if task in ('flow_factors','leakage','contact'):
        flags['compute_gap_pdf'] = n['export_gap_pdf']
    if task == 'flow_factors':
        flags['compute_shear_flow'] = choice(cfg.FLUID['flow_factors'], ('both','pressure'), 'flow_factors')=='both'
    if task in ('flow_factors','leakage') or regime == 'mixed':
        fluid(p, cfg.FLUID, temp, task, n, cfg.LEAKAGE, rough)
    if task in ('contact','flow_factors'):
        del p['contact_pressure']
        p['pressures_pa'] = sequence(c['pressure_pa'])
    if task in ('contact','flow_factors','leakage'):
        return p, flags
    kind = g['type']
    body = m['deformable_body']
    p['macro_contact'] = macro = dict(deformable_body=body)
    p['mixed_friction'] = mixed = dict(rough_surface=rough)
    speeds = velocities(c) if task == 'friction' else []
    load_type = c['load_type']
    width = None
    if ve:
        choice(load_type, ('normal_force','pressure'), 'flat.load_type')
        if load_type == 'pressure':
            pressures = sequence(c['pressure_pa'])
        else:
            length, width = sequence([g[kind]['length_m'], g[kind]['width_m']])
            pressures = [x/(length*width) for x in sequence(c['normal_force_n'])]
        visco_settings(p, m, c, Path(base), n['viscoelastic'], pressures, speeds)
    else:
        choice(kind, ('cylinder_plane','finite_cylindrical_pad'), '弹性宏观几何')
        shape = dict(g[kind])
        if kind == 'cylinder_plane':
            width = shape.pop('axial_length_m')
        macro.update(n['macro_contact'], geometry=kind, geometry_parameters={kind:shape},
                     contact_model=g['contact_model'], elastic_model='half_space_plane_strain')
        choice(load_type, ('line_load','normal_force'), 'cylinder.load_type')
        key = 'line_load_n_m' if load_type == 'line_load' else 'normal_force_n'
        if not (fit and isinstance(c[key], (list,tuple))):
            macro[key] = c[key]
    if task == 'macro_contact':
        p['contact_friction'] = dict(transverse_width_m=width)
        return p, flags
    if regime == 'mixed':
        mixed.update(n['mixed_friction'], lower_wall_velocities_m_s=speeds,
                     inlet_pressure_pa=lub['inlet_pressure_pa'], outlet_pressure_pa=lub['outlet_pressure_pa'],
                     cavitation_model=lub['cavitation']['model'], cavitation_friction=lub['cavitation']['friction'])
        p['fluid_friction'] = dict(model='persson_scale_u1', minimum_shear_gap_m=lub['minimum_shear_gap_m'])
    if fit:
        fit_cfg = dict(cfg.STRENGTH_FIT)
        choice(fit_cfg.pop('fit_model'), ('constant',), 'fit_model')
        folders = fit_cfg.pop('saved_forward_directories')
        p['shear_strength_fit'] = dict(fit_cfg, model='constant_shear_strength',
            source_parameters={'simulate': {}, 'saved_forward': {'directories': folders}})
        strength = dict(model='constant_shear_strength', model_parameters={
            'constant_shear_strength': {'shear_strength_pa': fit_cfg['reference_strength_pa']}})
    else:
        from .surface_law import settings
        strength = settings(cfg.INTERFACE, temp, ve)
    p['contact_friction'] = dict(strength, temperature_k=temp+273.15,
                                 transverse_width_m=width, relative_velocities_m_s=speeds or [0.])
    return p, flags


def switches(task, regime, ve):
    return dict(run_contact=task in ('contact','flow_factors','leakage'),
                compute_pressure_flow=task=='flow_factors', compute_shear_flow=task=='flow_factors',
                run_macro_contact=task=='macro_contact', run_leakage=task=='leakage',
                run_shear_strength_fit=task=='strength_fit', run_viscoelastic_friction=ve,
                run_mixed_friction=task=='friction' and regime=='mixed',
                run_contact_friction=task=='friction' and regime=='dry' and not ve)
