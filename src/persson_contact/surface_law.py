"""Isothermal interface stress as a function of reduced sliding speed."""
from pathlib import Path
import math
import numpy as np
from .tasks import choice


def settings(cfg, temperature_c, ve):
    name = choice(cfg['model'], ('none','constant','custom','power_law','logarithmic','gaussian','master_curve'), 'interface')
    if name in ('none','constant'):
        tau = 0. if name == 'none' else cfg[name]['shear_stress_pa']
        return dict(model='constant_shear_strength', model_parameters={
            'constant_shear_strength': {'shear_strength_pa': tau}})
    if name == 'custom':
        if ve:
            raise NotImplementedError('平面黏弹性不提供自定义模型所需的局部间隙')
        return dict(model=name, model_parameters={name: cfg[name]})
    shift = cfg['temperature_shift']
    kind = choice(shift['model'], ('none','table','arrhenius','bulk'), 'temperature_shift')
    if kind == 'bulk' and not ve:
        raise ValueError('bulk 温移需要黏弹材料')
    return dict(model='speed_law', model_parameters={'speed_law': dict(
        name=name, values=cfg[name], shift=shift, temperature_c=temperature_c)})


def table(file):
    rows = np.loadtxt(file, comments='#', ndmin=2)
    if (rows.shape[1] != 2 or len(rows)<2 or not np.isfinite(rows).all()
            or np.any(np.diff(rows[:,0])<=0)):
        raise ValueError(f'{file}: 需要两列有限数据，第一列严格递增')
    return rows.T


def lookup(x, data):
    if np.any(x<data[0,0]) or np.any(x>data[0,-1]):
        raise ValueError('界面剪切主曲线或温移表覆盖范围不足')
    return np.interp(x, *data)


class SpeedLaw:
    def __init__(self, spec, base, bulk=None):
        self.name, self.values = spec['name'], spec['values']
        shift, t = spec['shift'], spec['temperature_c']
        self.offset = 0.
        if shift['model'] == 'bulk':
            if bulk is None:
                raise ValueError('bulk 温移缺少 aT')
            self.offset = math.log10(bulk)
        elif shift['model'] == 'table':
            self.offset = float(lookup(t, table(Path(base)/shift['shift_factors_file'])))
        elif shift['model'] == 'arrhenius':
            energy, ref = shift['activation_energy_ev'], shift['reference_temperature_c']
            if ref <= -273.15 or energy < 0:
                raise ValueError('Arrhenius 参考温度或活化能无效')
            self.offset = energy / (8.617333262e-5 * math.log(10)) * (1/(t+273.15)-1/(ref+273.15))
        if not math.isfinite(self.offset):
            raise ValueError('界面温移无效')
        if self.name == 'master_curve':
            self.data = table(Path(base)/self.values['path'])
            if np.any(self.data[1]<0):
                raise ValueError('主曲线剪切应力不能为负')
        else:
            for k, x in self.values.items():
                if (type(x) not in (int,float) or not np.isfinite(x)
                        or (k.endswith('_pa') and x<0)
                        or (k.endswith(('_m_s','_decades')) and x<=0)):
                    raise ValueError(f'无效的界面参数 {k}')
        self.metadata = dict(model='speed_law', **spec, log10_aT=self.offset)

    def stress(self, speed):
        v = np.abs(speed)
        a = self.values
        if np.any(v==0) and self.name!='gaussian':
            raise ValueError('对数、幂律及表格界面模型需要非零速度')
        with np.errstate(divide='ignore'):
            x = np.log10(v)+self.offset
        if self.name=='master_curve':
            return lookup(x, self.data)
        if self.name=='gaussian':
            z = (x-math.log10(a['peak_velocity_m_s']))/a['width_decades']
            return a['background_stress_pa']+a['peak_stress_pa']*np.exp(-4*math.log(2)*z*z)
        z = x-math.log10(a['reference_velocity_m_s'])
        if self.name=='power_law':
            return a['reference_stress_pa']*np.power(10., a['exponent']*z)
        return np.maximum(0.,a['reference_stress_pa']+a['slope_pa_per_decade']*z)

    def strength_pa(self, state):
        return self.stress(state.relative_velocity_m_s)
