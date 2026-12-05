"""Compare closed displacement-loop area with both bare-energy changes on the same run."""
import argparse
import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import savgol_filter

HERE = Path(__file__).resolve().parent


def cycles(t, x, w, vx, vw, g, masses, stiffness, *, losses=None):
    """Select consecutive upward roots from a measured probe, then close along W² = 0."""
    interpolated_w = CubicSpline(t, w)
    roots = interpolated_w.roots(extrapolate=False)
    roots = roots[(interpolated_w(roots, 1) > 0) & (roots > t[0]) & (roots < t[-1])]
    interpolated_x, velocity_x, velocity_w = [CubicSpline(t, c) for c in (x, vx, vw)]
    corrected_rates = [CubicSpline(t, c) for c in losses] if losses is not None else []
    nodes, weights = np.polynomial.legendre.leggauss(6)
    rows, paths = [], []
    for start, end in zip(roots[:-1], roots[1:]):
        times = np.r_[start, t[(t > start) & (t < end)], end]
        u = interpolated_x(times) ** 2
        v = interpolated_w(times) ** 2
        v[[0, -1]] = 0.0
        area = np.trapezoid(u, x=v)
        # For cubic displacement interpolants X²·2W W′ is a polynomial of degree <=11.
        half = np.diff(times) / 2
        quadrature_times = (times[:-1]+half)[:,None] + half[:,None]*nodes
        integrand = (interpolated_x(quadrature_times)**2 * 2*interpolated_w(quadrature_times)
                     * interpolated_w(quadrature_times,1))
        spline_area = np.sum(half * (integrand @ weights))
        delta_ex = (masses[0] * np.diff(velocity_x([start, end])**2).item()
                    + stiffness[0] * (u[-1] - u[0])) / 2
        delta_ew = masses[1] * np.diff(velocity_w([start, end])**2).item() / 2
        corrections = [f.integrate(start, end) for f in corrected_rates] or [0., 0.]
        rows.append(dict(start=start, end=end, signed_area=area, probe_prediction=-g*area/2,
                         probe_spline_prediction=-g*spline_area/2, bare_delta_X=delta_ex, bare_delta_W=delta_ew,
                         corrected_X=delta_ex+corrections[0], corrected_W=delta_ew+corrections[1]))
        paths.append((u, v))
    return rows, paths


def summarize(rows):
    target = np.array([r['probe_prediction'] for r in rows])
    measured = np.array([[r['corrected_W'], -r['corrected_X']] for r in rows])
    scale = np.linalg.norm(target)
    if scale == 0:
        raise ValueError("unresolved signed work")
    spline = np.array([r['probe_spline_prediction'] for r in rows])
    return dict(polygon_vs_spline_rms=np.linalg.norm(target-spline)/np.linalg.norm(spline),
                intervals=len(rows), min_prediction=min(target), max_prediction=max(target),
                probe_relative_rms=np.linalg.norm(measured[:, 0]-target)/scale,
                carrier_relative_rms=np.linalg.norm(measured[:, 1]-target)/scale,
                probe_slope=target@measured[:, 0]/scale**2,
                carrier_slope=target@measured[:, 1]/scale**2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo', type=Path, default=HERE.parents[2])
    parser.add_argument('--out', type=Path, default=HERE)
    args = parser.parse_args()
    emulator = args.repo/'research/v3/emulator'
    ledger = args.repo/'research/unified/ledger/data'
    fit = json.loads((emulator/'data/scores.json').read_text())['forecast']['calibration']
    spacing = json.loads((emulator/'protocol.json').read_text())['simulation']['spacing']
    all_rows, report = [], {}
    for name in ('intact', 'deleted'):
        d = np.genfromtxt(emulator/f'data/stripe_{name}.csv', delimiter=',', names=True,
                          usecols=(0, 1, 2, 3, 4))
        rows, _ = cycles(d['time'],d['X'],d['W'],d['pX'],d['pW'],
                         4*fit['lam']/spacing**2, [1.,1.], [fit['nu']**2,0.])
        report[name] = summarize(rows)
        all_rows += [dict(series=name, **r) for r in rows]
    cal = json.loads((ledger/'results.json').read_text())['calibration']
    d = np.genfromtxt(ledger/'nominal_trace.csv', delimiter=',', names=True)
    t = d['t_s']
    def smooth(key, order=0):
        return savgol_filter(d[key], 21, 4, deriv=order, delta=t[1]-t[0])
    x,w = smooth('X_m'),smooth('W_m')
    vx,vw,ay = smooth('X_m',1),smooth('W_m',1),smooth('y_m',2)
    met = cal['metrology']
    b_x,b_w = cal['fitted_drag_Ns_m']
    reaction_scale = met['m_y']*ay/met['L']
    rates = [(b_x*vx-d['port_X_N']+w*reaction_scale)*vx,
             (b_w*vw-d['port_W_N']+x*reaction_scale)*vw]
    valid = slice(10,-10)
    rows, paths = cycles(t[valid],x[valid],w[valid],vx[valid],vw[valid],
                         np.mean(cal['force_coefficients_N_m3']),[met['M_X'],met['M_W']],
                         cal['static_stiffness_N_m'],losses=[rate[valid] for rate in rates])
    report['apparatus_synthetic'] = summarize(rows)
    all_rows += [dict(series='apparatus_synthetic', **r) for r in rows]
    # A prescribed harmonic loop tests normalization and orientation without either dataset.
    phi, a, b, omega, g = .43, .03, .018, 7., 12000.
    t = np.linspace(0, 6*np.pi/omega, 3001)
    u,v = (a*np.cos(omega*t))**2,(b*np.cos(omega*t+phi))**2
    expected = 3*np.pi*g*a*a*b*b*np.sin(2*phi)/4
    actual = -g*np.trapezoid(u,x=v)/2
    np.testing.assert_allclose(actual,expected,rtol=3e-5)
    report['analytic_orientation_relative_error'] = abs(actual/expected-1)
    for name in ('intact','apparatus_synthetic'):
        assert max(report[name][key] for key in ('probe_relative_rms','carrier_relative_rms')) < .05
    assert report['deleted']['probe_relative_rms'] < .05 and abs(report['deleted']['carrier_slope']) < .01
    args.out.mkdir(parents=True,exist_ok=True)
    with (args.out/'returns.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=all_rows[0])
        writer.writeheader()
        writer.writerows(all_rows)
    (args.out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
    fig, axes = plt.subplots(1,2,figsize=(8.1,3.3),layout='constrained')
    teal,wine='#1f6967','#762f48'
    target = np.array([r['probe_prediction'] for r in rows])*1e3
    for index,color in [(np.argmax(target),teal),(np.argmin(target),wine)]:
        u,v = (p*1e4 for p in paths[index])
        axes[0].plot(np.r_[u,u[0]],np.r_[v,0],color=color,lw=1.2,label=f'{target[index]:+.2f} mJ')
        at=len(u)//7
        axes[0].annotate('',xy=(u[at+3],v[at+3]),xytext=(u[at],v[at]),
                         arrowprops=dict(arrowstyle='->',lw=1.5,color=color))
    axes[0].set(xlabel='Carrier displacement squared (cm²)',ylabel='Probe displacement squared (cm²)',
                title='A   Same-release loops')
    axes[0].legend(frameon=False,fontsize=8)
    axes[1].axhline(0,color='.8',lw=.7)
    axes[1].plot([target.min(),target.max()],[target.min(),target.max()],color='.45',lw=1)
    axes[1].scatter(target,[r['corrected_W']*1e3 for r in rows],facecolors='none',edgecolors=teal,
                    s=40,label='Into probe')
    axes[1].scatter(target,[-r['corrected_X']*1e3 for r in rows],color=wine,marker='x',
                    s=18,label='Out of carrier')
    axes[1].set(xlabel='Work from closed area (mJ)',ylabel='Corrected energy change (mJ)',
                title='B   Energy at upward crossings')
    axes[1].legend(frameon=False,fontsize=8)
    for ax in axes:
        ax.spines[['right','top']].set_visible(False)
        ax.title.set_ha('left');ax.title.set_position((0,1))
    fig.savefig(args.out/'return-work.pdf',metadata={'CreationDate':None})
    plt.close(fig)
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    main()
