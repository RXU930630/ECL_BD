"""Area and its slope versus bare z=p/(2 sqrt(G_stress)). See docs/contact_area.md."""
from functools import lru_cache

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.interpolate import CubicSpline, PchipInterpolator
from scipy.optimize import brentq
from scipy.special import erf, erfinv, exp1

MODELS = ('original', 'persson_2b', 'mueser')
DEFAULT_AREA_MODEL = 'persson_2b'
DEFAULT_DIFFUSION_GAMMA = .42
_LOG_Z = np.linspace(-28., np.log(10.), 65537)


def validate(model, diffusion_gamma):
    # Legacy low-level names preserve explicit dev4 benchmark calls.
    if model not in (*MODELS, 'erf', 'area_exact_2026'):
        raise ValueError(f'area_model must be one of {MODELS}')
    if (isinstance(diffusion_gamma, (bool, np.bool_)) or
            not isinstance(diffusion_gamma, (int, float, np.number)) or
            not 0 < diffusion_gamma <= 1):
        raise ValueError('diffusion_gamma must be in (0,1]')


@lru_cache(maxsize=8)
def _ratio(gamma):
    # dG/dG0 = S(P). r=G/G0 gives dr/dlog(z)=2(r-S), integrated
    # from full contact toward lower z. This universal solution also
    # applies to a speed-dependent bare G0 with nonnegative increments.
    def rhs(t, r):
        a = erf(np.exp(t)/np.sqrt(r[0]))
        return [2*(r[0] - gamma - (1-gamma)*a*a)]
    sol = solve_ivp(rhs, (_LOG_Z[-1], _LOG_Z[0]), [1.], method='DOP853',
                    t_eval=_LOG_Z[::-1], rtol=2e-12, atol=1e-14)
    if not sol.success or not np.all(np.isfinite(sol.y)):
        raise ArithmeticError('Self-consistent pressure broadening failed')
    return CubicSpline(_LOG_Z, sol.y[0, ::-1])


def area_slope(z, model=DEFAULT_AREA_MODEL, diffusion_gamma=DEFAULT_DIFFUSION_GAMMA):
    """Return A/A0 and d(A/A0)/dz, including pressure feedback in 2B."""
    validate(model, diffusion_gamma)
    z = np.asarray(z, dtype=float)
    if np.any(z < 0) or np.any(np.isnan(z)):
        raise ValueError('z must be nonnegative')
    z = np.minimum(z, 32.)  # saturated well beyond double precision
    if model in ('original', 'erf'):
        return erf(z), 2/np.sqrt(np.pi)*np.exp(-z*z)
    if model in ('mueser', 'area_exact_2026'):
        u = np.sqrt(np.pi/2)*z
        b, c = 1.1281, .729253
        e = erf(u/c)
        return (b*erf(u/b)+(1-b)*e**3,
                np.sqrt(2)*(np.exp(-(u/b)**2)+3*(1-b)/c*e**2*np.exp(-(u/c)**2)))
    g = diffusion_gamma
    t = np.log(np.clip(z, np.exp(_LOG_Z[0]), 10.))
    r = np.clip(_ratio(g)(t), g, 1.)
    y = z/np.sqrt(r)
    a = erf(y)
    return a, 2/np.sqrt(np.pi)*np.exp(-y*y)*(g+(1-g)*a*a)/r**1.5


def contact_fraction(z, model=DEFAULT_AREA_MODEL, diffusion_gamma=DEFAULT_DIFFUSION_GAMMA):
    return area_slope(z, model, diffusion_gamma)[0]


def inverse_area(target, model, diffusion_gamma):
    if model in ('original', 'erf'):
        return erfinv(target)
    return brentq(lambda z: contact_fraction(z, model, diffusion_gamma)-target,
                  0., 10., xtol=1e-300, maxiter=1100)


@lru_cache(maxsize=12)
def _gap_table(model, diffusion_gamma, gamma):
    # sqrt(pi)/2 integral_z^inf d[A S_energy(A)]/dx dlog(x).
    # At small x the log-space integrand tends to a constant.
    a, slope = area_slope(np.exp(_LOG_Z), model, diffusion_gamma)
    f = np.sqrt(np.pi)/2*slope*(gamma+3*(1-gamma)*a*a)
    values = cumulative_simpson(f[::-1], x=-_LOG_Z[::-1], initial=0.)[::-1]
    return PchipInterpolator(_LOG_Z, values), values[0], f[0]


def gap_kernel(z, model, diffusion_gamma, gamma):
    table, initial, limit = _gap_table(model, diffusion_gamma, gamma)
    with np.errstate(divide='ignore'):
        t = np.log(z)
    result = table(np.clip(t, _LOG_Z[0], _LOG_Z[-1]))
    if limit:
        result = np.where(t < _LOG_Z[0], initial+limit*(_LOG_Z[0]-t), result)
    # Once erf has saturated, integrate the remaining Gaussian tail
    # analytically. Extrapolating the last spline knot can give negative gaps.
    mask = t >= np.log(6.)
    if np.any(mask):
        x = np.minimum(np.asarray(z)[mask], 32.)
        if model in ('mueser','area_exact_2026'):
            b, c = 1.1281, .729253
            u = np.sqrt(np.pi/2)*x
            tail = np.sqrt(np.pi/2)*(exp1((u/b)**2)+3*(1-b)/c*exp1((u/c)**2))
        else:
            tail = exp1(x*x)
        result[mask] = (3-2*gamma)*tail/2
    return result
