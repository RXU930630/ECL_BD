"""Reproduce the isothermal GOOD comparison. Only data is read from the user's archive."""
import argparse
import hashlib
from io import BytesIO
from pathlib import Path
import sys
import tempfile
from zipfile import ZipFile

import numpy as np
from openpyxl import Workbook

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'src'))
from persson_contact.psd import PowerSpectrum
from persson_contact.surface_law import SpeedLaw
from persson_contact.viscoelastic_friction import PerssonViscoelasticFriction, contact_fraction
from persson_contact.viscoelastic_material import MasterCurve

# Measured from the instrumented Oct 12 build. Never applied to ordinary user spectra.
GOOD_SHA = '48543f1d6607f89f3f1f9421e710b27d5e53fb22f70c4c8fe2a2604993cfc672'
Q1 = 8066985.595328124
P = 150000.
BACKGROUND = .18


def archive_inputs(source, folder):
    data = source.read_bytes()
    if hashlib.sha256(data).hexdigest() != GOOD_SHA:
        with ZipFile(BytesIO(data)) as z:
            name = next((s for s in z.namelist() if s.endswith('GOOD.data.Emodulus.RoadSurface.zip')), None)
            if not name:
                raise ValueError('Expected the November 2026 RubberFriction ZIP or its GOOD ZIP')
            data = z.read(name)
    if hashlib.sha256(data).hexdigest() != GOOD_SHA:
        raise ValueError('Different GOOD archive. This comparison uses case-specific settings.')
    with ZipFile(BytesIO(data)) as z:
        def read(prefix):
            return z.read(next(s for s in z.namelist() if Path(s).name.startswith(prefix)))
        (folder/'E').write_bytes(read('IN_TREADCOMPOUND.1frequency'))
        (folder/'shift').write_bytes(read('IN_TREADCOMPOUND.1temperature'))
        spectrum = read('IN_ROADTYPE.q0')
        results = read('VERY_1log')
    # The first block includes occasional 4-column plot markers. Only read the second.
    cold = np.loadtxt(BytesIO(results), skiprows=306)
    x, y = np.loadtxt(BytesIO(spectrum), skiprows=6).T
    q0 = float(spectrum.splitlines()[1])
    start = x[-1]-.05*(x[-1]-x[0])
    slope = (y[-1]-np.interp(start,x,y))/(x[-1]-start)
    end = y[-1]+slope*(np.log10(Q1)-x[-1])
    psd = PowerSpectrum(np.r_[x,np.log10(Q1)],np.r_[y,end],q0,q0,Q1)
    return cold, psd


def right_endpoint(psd, folder, speeds):
    """Diagnostic only. Original angular rule, linear DMA interpolation and PP(nn-1)."""
    f, storage, loss = np.loadtxt(folder/'E',skiprows=1).T
    temp, a, b = np.loadtxt(folder/'shift',skiprows=1).T
    at = 10**np.interp(20.,temp,np.log10(a))
    bt = np.interp(20.,temp,b)
    cos = np.cos(np.arange(200)*np.pi/400)
    q = Q1*np.exp(.03*np.arange(-391,1))
    w = .03*q**4*psd.evaluate(q)
    result = []
    for v in speeds:
        freq = q[:,None]*v*at*cos/(2*np.pi)
        re = np.interp(freq,f,storage)*bt*1e6/(.75*P)
        im = np.interp(freq,f,loss)*bt*1e6/(.75*P)
        g = np.cumsum(w*2*np.pi*np.mean(re**2+im**2,axis=1))/8
        area = contact_fraction(.5/np.sqrt(g),'area_exact_2026')
        angular = 2*np.pi*np.mean(im*cos,axis=1)
        mu = np.sum(w*angular*area*(.6+.4*area**2))/2
        result.append((area[-2],mu))
    return np.array(result).T


def compare(folder, archive, rerun):
    cold, psd = archive_inputs(archive,folder)
    if rerun:
        ref = np.loadtxt(rerun,skiprows=306)
        np.testing.assert_array_equal(ref,cold)
        print('Fortran cold block matches GOOD (300 rows).')
    logv, mu, interface, area, normal = cold.T
    assert len(logv)==300 and np.all(normal==P)
    curve = MasterCurve(folder/'E',.5,reference_temperature_c=19.9394,temperature_c=20.,
                        shift_factors_file=folder/'shift',frequency_policy='constant_endpoint')
    # Recover unrounded speeds from original grid; check against the printed values.
    v0 = curve.frequency_hz[0]*2*np.pi/(psd.q0*curve.aT)
    speeds = np.geomspace(v0,1e3,301)[1:]
    np.testing.assert_allclose(np.log10(speeds),logv,rtol=5.1e-4,atol=1e-7)
    law = SpeedLaw(dict(name='gaussian',temperature_c=20.,shift=dict(model='none'),
                        values=dict(peak_velocity_m_s=10**-3.2,peak_stress_pa=1.9e6,
                                    background_stress_pa=0.,width_decades=2.5)),folder)
    tau = law.stress(speeds)
    observed = np.array([area,mu,interface,interface+mu])
    def columns(a,m):
        shear = a*tau/P
        return np.array([a,m,shear+BACKGROUND,m+shear+BACKGROUND])
    def kernel(model,n,angles):
        solver = PerssonViscoelasticFriction(psd,curve,kappa=.6,area_model=model,
                                            q_intervals=n,angular_points=angles)
        cases = [solver.evaluate(P,v,t) for v,t in zip(speeds,tau)]
        return columns(np.array([r['relative_contact_area'] for r in cases]),
                       np.array([r['mu_viscoelastic'] for r in cases]))
    sets = {'GOOD':observed,'erf':kernel('erf',512,64),
            'area_exact':kernel('area_exact_2026',512,64),
            'refined':kernel('area_exact_2026',1024,128),
            'right_rule':columns(*right_endpoint(psd,folder,speeds))}
    return speeds, sets


def report(speeds, sets, out):
    names = ['area_fraction','mu_visco','mu_interface_incl_background','mu_total']
    book = Workbook()
    sheet = book.active
    sheet.title = 'Comparison'
    sheet.append(['speed_m_s','background_mu']+[f'{k}_{name}' for k in sets for name in names])
    for i,v in enumerate(speeds):
        sheet.append([v,BACKGROUND]+[float(x) for a in sets.values() for x in a[:,i]])
    stats = book.create_sheet('Errors')
    stats.append(['model','reference','quantity','mean_abs_relative_pct','max_abs_relative_pct','max_abs'])
    for k, values in sets.items():
        if k=='GOOD':
            continue
        base = 'area_exact' if k=='refined' else 'GOOD'
        for name, row, ref in zip(names,values,sets[base]):
            diff = abs(row-ref)
            rel = 100*diff/ref
            stats.append([k,base,name,float(rel.mean()),float(rel.max()),float(diff.max())])
            print(k,base,name,'mean / max (%)',round(rel.mean(),6),round(rel.max(),6))
    for ws in book:
        for cells in ws.columns:
            ws.column_dimensions[cells[0].column_letter].width = max(20,len(cells[0].value)+2)
    out.mkdir(parents=True,exist_ok=True)
    book.save(out/'comparison.xlsx')
    import matplotlib.pyplot as plt
    fig,axes = plt.subplots(2,2,figsize=(11,7),layout='constrained')
    for ax,title,i in zip(axes.flat,['Real contact fraction','Viscoelastic friction',
                                    'Interface incl. 0.18 background','Total friction'],range(4)):
        ax.semilogx(speeds,sets['erf'][i],'--',color='#b65231',label='Python · erf')
        ax.semilogx(speeds,sets['area_exact'][i],color='#087b85',lw=2,label='Python · AreaExact')
        ax.semilogx(speeds[::10],sets['GOOD'][i,::10],'o',ms=4,mfc='none',color='#202b45',label='Fortran · GOOD')
        ax.set(title=title,xlabel='Speed [m/s]')
        ax.grid(alpha=.22)
    axes[0,0].legend(fontsize=9)
    fig.suptitle('Yokohama 02A   /   20 °C   /   0.15 MPa   /   isothermal',fontsize=14)
    fig.savefig(out/'comparison.png',dpi=150)
    plt.close(fig)


if __name__=='__main__':
    app = argparse.ArgumentParser(description=__doc__)
    app.add_argument('archive',type=Path)
    app.add_argument('--rerun',type=Path,help='Fortran 5sigm0 WITH.and.WITHOUT.FLASH output')
    app.add_argument('--output',type=Path,default=ROOT/'results/good')
    args = app.parse_args()
    if args.output.exists() and any(args.output.iterdir()):
        app.error('Select an empty output directory')
    with tempfile.TemporaryDirectory() as tmp:
        report(*compare(Path(tmp),args.archive,args.rerun),args.output)
