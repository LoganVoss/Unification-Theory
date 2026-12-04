"""Third-edition geometry checks. Run with Python 3 and the repository requirements."""
import csv
import json
from itertools import combinations
from math import comb
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import sparse
from scipy.integrate import quad, solve_ivp
from scipy.sparse.csgraph import breadth_first_order
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIGURES = ROOT / "figures"
# A nonconstant anisotropic, positive bond field on a side-2*pi three-torus.
# Each record is (bond displacement, mean, amplitude, wavevector, phase).
EDGES = [
    ((1, 0, 0), 1.0, 0.10, (0, 0, 1), 0.0),
    ((0, 1, 0), 0.8, 0.10, (1, 0, 0), -np.pi / 2),
    ((0, 0, 1), 1.2, 0.10, (0, 1, 0), 0.0),
    ((1, 1, 0), 0.35, 0.10, (1, 1, -1), 0.0),
]
MODE = (1, 2, -1)


def phase(x, direction):
    return sum(a * b for a, b in zip(x, direction))


def flux_check(n):
    h = 2 * np.pi / n
    axis = h * np.arange(n)
    coordinates = np.meshgrid(axis, axis, axis, indexing="ij", sparse=True)
    theta = phase(coordinates, MODE)
    u = np.sin(theta)
    discrete = np.zeros_like(theta)
    continuum = np.zeros_like(theta)
    quartic_term = np.zeros_like(theta)
    bounds = {4: 0, 6: 0}
    for r, mean, amp, q, offset in EDGES:
        axes = (0, 1, 2)
        beta = np.dot(r, MODE)
        alpha = np.dot(r, q) / 2
        phi = phase(coordinates, q) + offset
        plus = mean + amp * np.cos(phi + h * alpha)
        minus = np.roll(plus, shift=r, axis=axes)
        discrete += (plus * (np.roll(u, shift=tuple(-i for i in r), axis=axes) - u)
                     - minus * (u - np.roll(u, shift=r, axis=axes))) / h**2
        for order in (2, 4, 6):
            def sine_derivative(arg, freq):
                return freq**order * np.sin(arg + order * np.pi / 2)
            if order in (2, 4):
                derivative = mean * sine_derivative(theta, beta)
                derivative += amp * (sine_derivative(theta + phi, beta + alpha)
                                     + sine_derivative(theta - phi, beta - alpha)) / 2
                derivative -= amp * u * alpha**order * np.cos(phi + order * np.pi / 2)
                if order == 2:
                    continuum += derivative
                else:
                    quartic_term += derivative / 12
            if order in bounds:
                bounds[order] += abs(mean) * abs(beta)**order + abs(amp) * (
                    (abs(beta + alpha)**order + abs(beta - alpha)**order) / 2 + abs(alpha)**order)
    error = discrete - continuum
    corrected = error - h**2 * quartic_term
    sup_raw = float(np.max(abs(error)))
    sup_corrected = float(np.max(abs(corrected)))
    assert sup_raw <= h**2 * bounds[4] / 12 + 1e-11
    assert sup_corrected <= h**4 * bounds[6] / 360 + 1e-11
    return dict(n=n, h=h, linf=sup_raw, linf_bound=h**2 * bounds[4] / 12,
                corrected_linf=sup_corrected, corrected_bound=h**4 * bounds[6] / 360,
                rms=float(np.sqrt(np.mean(error**2))),
                corrected_rms=float(np.sqrt(np.mean(corrected**2))))


def relabelled_ball_counts():
    """Use an adjacency matrix with randomly scrambled labels in graph-distance BFS."""
    n = 19
    lattice = np.arange(n**3).reshape((n, n, n))
    permutation = np.random.default_rng(4923).permutation(n**3)
    mapped = permutation[lattice]
    pairs = [(mapped.ravel(), np.roll(mapped, -1, axis=axis).ravel()) for axis in range(3)]
    left, right = (np.concatenate(group) for group in zip(*pairs))
    graph = sparse.coo_matrix((np.ones(2 * len(left)),
                               (np.r_[left, right], np.r_[right, left])),
                              shape=(n**3, n**3)).tocsr()
    order, predecessors = breadth_first_order(graph, int(mapped[0, 0, 0]), directed=False)
    distance = np.zeros(n**3, dtype=int)
    for vertex in order[1:]:
        distance[vertex] = distance[predecessors[vertex]] + 1
    observed = {r: int(np.sum(distance <= r)) for r in range(1, 9)}
    exact = {r: sum(2**j * comb(3, j) * comb(r, j) for j in range(4)) for r in observed}
    assert observed == exact
    return observed


def ricci_crosscheck():
    """Differentiate metric components before contracting with an orthonormal null vector."""
    t = sp.symbols("t", real=True)
    c = sp.Function("C", positive=True)(t)
    g = sp.diag(-c**sp.Rational(3, 2), *([sp.sqrt(c)] * 3))
    inverse = g.inv()
    def d(f, coord):
        return sp.diff(f, t) if coord == 0 else 0
    four = range(4)
    gamma = [[[sum(inverse[a, s] * (d(g[s, j], i) + d(g[s, i], j) - d(g[i, j], s))
                   for s in four) / 2 for j in four] for i in four] for a in four]
    def ric(i, j):
        return sp.simplify(sum(d(gamma[k][i][j], k) - d(gamma[k][i][k], j)
                               + sum(gamma[k][k][l] * gamma[l][i][j]
                                     - gamma[k][j][l] * gamma[l][i][k] for l in four)
                               for k in four))
    direct = ric(0, 0) / c**sp.Rational(3, 2) + ric(1, 1) / sp.sqrt(c)
    expected = -sp.diff(c, t, 2)/(2*c**sp.Rational(5, 2)) + 7*sp.diff(c, t)**2/(8*c**sp.Rational(7, 2))
    assert sp.simplify(direct - expected) == 0
    assert all(ric(i, j) == 0 for i, j in combinations(four, 2))
    return str(sp.factor(expected))


def curvature(beat_fraction):
    a, b, frequency = 90/49, -67/490, 49/20
    phase_value = 2*np.pi*beat_fraction
    c = 1 + a*a + b*b + 2*a*b*np.cos(phase_value)
    cprime = -2*a*b*frequency*np.sin(phase_value)
    cpp = -2*a*b*frequency**2*np.cos(phase_value)
    value = -cpp/(2*c**2.5) + 7*cprime**2/(8*c**3.5)
    return c, cpp, value


def averaged_null():
    a, b, frequency = 90/49, -67/490, 49/20
    mean = 1 + a*a + b*b
    amplitude = 2*a*b
    period = 2*np.pi/frequency
    # k=(P/b_spatial)*ell, ds=b_spatial*C**(3/4)dt/P gives
    # R_kk ds=P*R_ell_ell*sqrt(C)dt, with affine momentum P=1.
    def integrand(fraction):
        c, _, ricci = curvature(fraction)
        return period * np.sqrt(c) * ricci
    direct = quad(integrand, 0, 1, epsabs=5e-14)[0]
    analytic = -np.pi*frequency*amplitude**2/(8*(mean**2-amplitude**2)**1.5)
    assert abs(direct - analytic) < 1e-13
    return {"P": 1, "quadrature": direct, "closed_form": analytic}


def modal_propagation():
    # The same stencil with spatially constant weights admits an independent
    # time-domain initial-value check on a single fixed physical wavevector.
    stiffness = np.array([edge[1] for edge in EDGES])
    projections = np.array([np.dot(edge[0], MODE) for edge in EDGES])
    beat_period = 2*np.pi / (49/20)
    times = np.linspace(0, 2 * beat_period, 801)
    def trajectory(symbol):
        def rhs(t, state):
            c, _, _ = curvature(t/beat_period)
            return [state[1], -((49/40)**2 + c*symbol)*state[0]]
        result = solve_ivp(rhs, (times[0], times[-1]), [1., 0.], t_eval=times,
                           method="DOP853", rtol=2e-13, atol=2e-14)
        assert result.success
        return result.y[0]
    exact = trajectory(np.dot(stiffness, projections**2))
    rows = []
    for n in (24, 48, 96, 192):
        h = 2*np.pi/n
        symbol = np.dot(stiffness, (2*np.sin(h*projections/2)/h)**2)
        numerical = trajectory(symbol)
        rows.append({"n": n, "h": h, "max_field_error": np.max(abs(numerical - exact))})
    rate = np.log2(rows[-2]["max_field_error"]/rows[-1]["max_field_error"])
    assert abs(rate-2) < .05
    with (DATA / "propagation_refinement.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    return {"finest_order": rate, "finest_max_field_error": rows[-1]["max_field_error"]}


def main():
    DATA.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)
    rows = [flux_check(n) for n in (12, 24, 48, 96)]
    for previous, current in zip(rows, rows[1:]):
        for field, expected in [("rms", 2), ("corrected_rms", 4)]:
            observed = np.log2(previous[field] / current[field])
            assert abs(observed - expected) < .17
    with (DATA / "wave_refinement.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)

    fractions = np.linspace(0, 1, 401)
    c, cpp, null = curvature(fractions)
    curve = np.column_stack((fractions, c, cpp, null))
    np.savetxt(DATA / "null_curvature.csv", curve, delimiter=",",
               header="beat_fraction,C,C_second_lab,R_null_observer_normalized", comments="")
    result = {"units": "dimensionless model units", "graph_counts": relabelled_ball_counts(),
              "curvature_symbolic": ricci_crosscheck(),
              "affine_null_integral_per_beat": averaged_null(),
              "two_beat_propagation": modal_propagation(),
              "C_at_minimum": float(c[0]), "C_second_at_minimum": float(cpp[0]),
              "positive_null_residual_lower_bound": float(-null[0]),
              "rates_finest_rms": {field: float(np.log2(rows[-2][field] / rows[-1][field]))
                                   for field in ("rms", "corrected_rms")}}
    assert abs(result["positive_null_residual_lower_bound"] - 0.0505106918930166) < 1e-14
    (DATA / "geometry_summary.json").write_text(json.dumps(result, indent=2) + "\n")

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.8, 3.3), layout="constrained")
    ns = [row["n"] for row in rows]
    ax.loglog(ns, [row["rms"] for row in rows], "o-", color="#166887", label="Continuum error")
    ax.loglog(ns, [row["corrected_rms"] for row in rows], "s-", color="#ad4f29",
              label="With quartic correction")
    ax.set_xticks(ns, labels=ns)
    ax.minorticks_off()
    ax.set(xlabel="Sites per side", ylabel="RMS operator error", title="Anisotropic link field")
    ax.grid(axis="y", alpha=.18)
    ax.legend(loc="lower left", frameon=False, fontsize=9)
    bx.axhline(0, color="#77858b", lw=.8)
    bx.fill_between(fractions, null, 0, where=null < 0, color="#d7e8ed")
    bx.plot(fractions, null, color="#166887", lw=2, label="Reference beat")
    bx.plot([0, 1], [0, 0], "--", color="#ad4f29", lw=1.3, label="Circular control")
    bx.set(xlabel="Fraction of carrier beat", ylabel="Normalized null Ricci contraction",
           title="Einstein null projection", xlim=(0, 1))
    bx.legend(loc="upper right", frameon=False, fontsize=9)
    fig.savefig(FIGURES / "wave_and_null.png", dpi=200)
    plt.close(fig)
    print(json.dumps(result, indent=2))

if __name__ == "__main__":
    main()
