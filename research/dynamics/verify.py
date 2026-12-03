#!/usr/bin/env python3
"""Check the published scalar-dynamics evidence. Add --rerun for a clean reproduction.

The fast pass uses NumPy and Pillow. It verifies the repository manifest when
available and tests physical identities against the saved time series. A full
run executes every study in a temporary directory using the active Python
environment, then compares every numerical file, including every CSV cell,
JSON leaf and NPZ array. Figures are checked for completeness and readability.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

import numpy as np
from PIL import Image


ROOT = Path(__file__).resolve().parent
# Preserve the published experiment inventory even if an entire study is removed.
SCRIPTS = {
    "radial.py", "feedback_response.py", "feedback_rays.py", "feedback_ricci.py",
    "interference.py", "null_shift.py", "induced_action.py", "induced_match.py",
}
FIGURES = {
    "radial_optics.png", "radial_stripe.png", "feedback_response.png", "feedback_rays.png",
    "interference.png", "interference_trace.png", "induced_response.png",
    "induced_paired.png", "induced_exact_pair.png", "null_shift.png",
}
# Relative tolerance for cross-machine integration and differencing, absolute
# floor for entries at or near zero. Separate tighter physical tests below
# guard conservation laws and the matched-energy differences.
RERUN_RTOL, RERUN_ATOL = 2e-6, 2e-8


def require(condition, message):
    if not condition:
        raise ValueError(message)


def close(actual, expected, label, *, atol, rtol=0.0):
    x, y = np.asarray(actual), np.asarray(expected)
    require(x.shape == y.shape, f"{label}: shapes {x.shape} and {y.shape} differ")
    if not np.allclose(x, y, rtol=rtol, atol=atol, equal_nan=False):
        raise ValueError(f"{label}: maximum absolute discrepancy {np.max(np.abs(x-y)):.8g}")


def check_manifest():
    # In the full release this file lives at research/dynamics/verify.py.
    paths = (ROOT / "SHA256SUMS", ROOT.parent.parent / "SHA256SUMS")
    manifest = next((p for p in paths if p.is_file()), None)
    if manifest is None:
        print("INFO  No release checksum manifest found in this standalone study copy.")
        return
    base = manifest.parent.resolve()
    listed = set()
    for i, line in enumerate(manifest.read_text().splitlines(), 1):
        match = re.fullmatch(r"([a-fA-F0-9]{64}) [ *](.+)", line)
        require(match is not None, f"{manifest.name}:{i}: malformed checksum")
        digest, name = match.groups()
        path = (base / name).resolve()
        require(path.is_relative_to(base) and path not in listed, f"Invalid manifest path {name}")
        with path.open("rb") as f:
            check = hashlib.file_digest(f, "sha256").hexdigest()
        require(check == digest.lower(), f"Checksum mismatch for {name}")
        listed.add(path)
    expected = {ROOT / "verify.py", *list((ROOT / "code").glob("*.py"))}
    for subdir in ("data", "figures"):
        expected.update(p for p in (ROOT / subdir).iterdir() if p.is_file() and not p.name.startswith("."))
    require(expected <= listed, f"Files missing from manifest: {sorted(expected-listed)}")
    print(f"PASS  SHA-256 digests for {len(listed)} release files.")


def images(root):
    paths = sorted((root / "figures").glob("*.png"))
    require(FIGURES <= {p.name for p in paths}, "Published study figures are missing")
    for p in paths:
        with Image.open(p) as im:
            require(im.format == "PNG" and min(im.size) >= 300, f"{p.name}: invalid PNG size/format")
            im.verify()  # Validate PNG chunk checksums.
        with Image.open(p) as im:
            lo, hi = im.convert("L").getextrema()
            require(hi - lo > 100, f"{p.name}: unexpectedly blank figure")
    return {p.name for p in paths}


def data_json(root, stem):
    return json.loads((root / "data" / (stem + ".json")).read_text())


def table(root, stem):
    p = root / "data" / (stem + ".csv")
    result = np.genfromtxt(p, delimiter=",", names=True, dtype=None, encoding="utf-8", ndmin=1)
    require(result.size > 0, f"{p.name}: empty table")
    for col in result.dtype.names:
        if result[col].dtype.kind in "fi":
            require(np.isfinite(result[col]).all(), f"{p.name}: nonfinite {col}")
    return result


def radial(root):
    summary = data_json(root, "radial_summary")
    require(set(summary["symbolic"].values()) == {"0"}, "Symbolic evolution/geometry residual")
    nu = summary["settings"]["nu"]
    floor = summary["settings"]["floor"]
    coupling = summary["settings"]["lambda"]
    for key in ("reference", "balanced", "circular"):
        s = summary["optics"][key]
        r = table(root, "radial_optics_" + key)
        t, c, v, acc = (r[k] for k in ("t", "C", "C_t", "C_tt"))
        d = c - floor
        require(np.all(d >= -1e-10) and np.all(np.diff(t) > 0), f"{key}: admissible radial orbit")
        close(v**2, 8*coupling*s["energy"]*d - 4*nu**2*d**2 - 4*coupling**2*s["charge"]**2,
              f"{key} squared first integral", atol=1e-9)
        close(acc + 4*nu**2*d, np.full_like(t, 4*coupling*s["energy"]), f"{key} acceleration", atol=1e-9)
        close(r["R"], 2*acc/c**3 - 2.5*v**2/c**4, f"{key} scalar curvature", atol=1e-9)
        ricci_integral = np.trapezoid(r["Rkk_P1"]*c**1.5, t)
        square_integral = -np.trapezoid(v**2/(4*c**3.5), t)
        close(ricci_integral, square_integral, f"{key} optical sum rule", atol=2e-9)
        close(ricci_integral, s["null_Ricci_integral"], f"{key} integrated curvature", atol=2e-9)
        if key == "circular":
            require(abs(ricci_integral) < 1e-10, "Circular null-convergence control")
        else:
            require(ricci_integral < -1e-4, f"{key}: negative null convergence")
        close(np.array([r[n][-1] for n in ("j11","j12","j21","j22")]),
              [1, c[0]*np.trapezoid(np.sqrt(c),t), 0, 1], f"{key} geodesic monodromy", atol=2e-8)
    for key in ("charged", "balanced"):
        r = table(root, "radial_stripe_" + key)
        close(r["C_cartesian"], r["C_metric"], key + " independent stripe equations", atol=1e-8)
        close(r["E_over_initial"], np.ones(len(r)), key + " conserved stripe energy", atol=1e-9)
        require(np.max(np.abs(r["C_metric"]-r["C_unloaded"])) > 0.5, f"{key}: stripe backreaction")
    require(summary["stripe"]["balanced"]["cartesian_X_zero_crossings"] == 10, "Carrier zero crossings")


def feedback(root):
    s = data_json(root, "feedback_summary")
    require(data_json(root,"feedback_ricci")["residual"] == "0", "Full curvature contraction")
    grid = table(root, "feedback_refinement")
    orders = -np.diff(np.log2(grid["relative_spatial_l2_error"]))
    require(min(orders) > 1.8 and max(grid["site_energy_max_difference"]) < 1e-10, "Equal-energy refinement")
    require(max(grid["total_charge_max_abs"]) < 1e-10, "Equal-charge preparation")
    t = s["time_test"]
    require(t["max_pointwise_metric_equation_abs_residual"] < 1e-9 and
            t["max_spatial_mean_virial_abs_residual"] < 1e-9, "Microscopic metric balance")
    require(t["fine_relative_energy_drift"] < 1e-6 and
            t["relative_L2_measured_vs_predicted_acceleration"] < 2e-4, "Lattice integration controls")
    with np.load(root / "data" / "feedback_fields.npz", allow_pickle=False) as f:
        ix, iy = [int(np.argmin(abs(f["grid"]-x))) for x in s["probe_site"]]
        a, b = (f["initial_metric_acceleration_"+k] for k in ("velocity","phase"))
        trace = table(root, "feedback_trace")
        idx = int(np.argmin(abs(trace["t"]-f["t"])))
        require(a[ix,iy] > 0 > b[ix,iy], "Opposite signs of geometric acceleration")
        close(np.sum(b)/np.sum(a), s["predicted_signed_continuum_ratio"],
              "Spatially integrated signed source ratio", atol=2e-3)
        for label, col in (("velocity","C_v"),("phase","C_g")):
            close(f["response_"+label][ix,iy], trace[col][idx]-trace["C_unloaded"][idx],
                  label + " field/trace measurement", atol=1e-9)
    rays, tracks = data_json(root, "feedback_rays"), table(root, "feedback_rays")
    for i, (key, sign) in enumerate((("velocity",-1),("phase",1))):
        point = int(np.argmin(abs(tracks["t"]-.01)))
        cubic = tracks["angle_"+key][point]/tracks["t"][point]**3
        analytic = rays["results"][key]["analytic_cubic_coefficient"]
        require(sign*cubic > 0 and abs(cubic/analytic-1) < .035, key + " cubic bending")
        estimates = [abs(v["cubic"][i]-rays["continuum_launch_cubic_coefficients"][i])
                     for v in rays["spatial_refinement"]]
        require(np.all(np.diff(estimates)<0), key + " characteristic refinement")


def interference(root):
    s, records = data_json(root, "interference"), table(root, "interference")
    require(set(records["case"]) == set(s), "Interference cases disagree with traces")
    for case, v in s.items():
        r = records[records["case"] == case]
        t = r["time"]
        low, high = v["pole_frequencies"]
        design = np.column_stack((np.ones(len(t)), np.cos(low*t), np.cos(high*t)))
        # Refit the DC coefficients using only the saved time series.
        obs = np.column_stack([r[k] for k in
                 ("radial_cosine_per_eps2","x_probe_cosine_per_eps2","y_probe_cosine_per_eps2")])
        dc = np.linalg.lstsq(design, obs, rcond=None)[0][0]
        close(dc, [v["fitted_dc_radial"], *v["fitted_dc_edges"]], case + " fitted DC", atol=1e-8)
        require(v["maximum_relative_energy_drift"] < 3e-7 and
                v["max_probe_stencil_identity_error"] < 1e-8, case + " energy/probe controls")
        if case.startswith("orientation_"):
            predicted = -v["radius"]*v["kappa_p_squared"]/((1+v["radius"]**2)*v["kappa_q_squared"])
            close(dc[0], predicted, case + " Poisson response", rtol=.004, atol=1e-9)
    require(s["null_radius_0"]["fitted_dc_edges"][0] > .1 and s["null_radius_2"]["fitted_dc_edges"][0] < -.1,
            "Directional fringe reversal")
    tags = ("amplitude_0.06","amplitude_0.03","null_radius_1","amplitude_0.0075")
    residual = np.abs([s[k]["fitted_dc_edges"][0] for k in tags])
    require(np.all(np.abs(np.log2(residual[:-1]/residual[1:])-2) < .06), "Directional null convergence order")
    require(np.max(np.abs(s["single_wave"]["fitted_dc_edges"])) < 1e-8, "Single-wave fringe control")


def calibrated_fringe(root):
    s = data_json(root, "null_shift")
    a, lam, c, nu = (s[k] for k in ("lattice_spacing","coupling","bare_stiffness","nu"))
    p, p2 = np.asarray(s["k1"]), np.asarray(s["k2"])
    q = p-p2
    require(q[0] == 0, "Horizontal null geometry")
    kp, kq = (4*np.sum(np.sin(.5*a*k)**2)/a**2 for k in (p,q))
    direct = np.cos(a*p[0])
    r0 = np.sqrt(c*direct*kq / (lam*(2*kp-direct*kq)))
    slope = -4*lam**2*c*r0*kp / (kq*(c+lam*r0**2)**2)
    close([r0, slope], [s["quadratic_null_radius"], s["analytic_horizontal_slope"]],
          "Analytic null and derivative", atol=1e-11)

    def refit(run, radius, epsilon):
        close([run["radius"],run["epsilon"]], [radius,epsilon], "Launch parameters", atol=1e-11)
        samples = np.asarray(run["time_and_horizontal_pulse_samples"])
        require(samples.shape==(161,2) and np.all(np.diff(samples[:,0])>0), "Two-pole pulse record")
        t, x = samples.T
        h = np.sqrt(nu**2 + (c+lam*radius**2)*kq)
        basis = np.column_stack([np.ones(len(t)), np.cos((h-nu)*t), np.cos((h+nu)*t)])
        coeff = np.linalg.lstsq(basis,x,rcond=None)[0]
        close(coeff, run["fit_coefficients_in_order_dc_slow_fast"], "Refitted pulse coefficients", atol=1e-10)
        close(coeff[0], run["fitted_dc_x"], "Horizontal pulse DC", atol=1e-10)
        return coeff[0]

    calibrator = s["calibration_epsilon"]
    close(calibrator, .0075, "Calibration amplitude", atol=1e-12)
    alpha = -refit(s["calibration_measurement"],r0,calibrator)/(calibrator**2*slope)
    close(alpha, s["predicted_radius_shift_per_epsilon_squared"], "Single-calibration shift", atol=1e-9)
    tests = s["held_out"]
    close([v["epsilon"] for v in tests], [.02,.04,.05], "Held-out amplitudes", atol=1e-12)
    for v in tests:
        eps = v["epsilon"]
        radius = r0 + alpha*eps**2
        before = refit(v["unshifted_measurement"],r0,eps)
        after = refit(v["corrected_measurement"],radius,eps)
        require(0 < abs(after) < abs(before)/10, "Held-out horizontal fringe suppression")
        require(v["corrected_measurement"]["fitted_dc_y"] > .3, "Surviving vertical fringe")
        close(abs(before/after), v["absolute_suppression_factor"], "Measured suppression factor", rtol=1e-8, atol=1e-8)
    smallest = min(tests, key=lambda item: abs(item["corrected_fitted_dc_x"]))
    tight = s["tighter_tolerance_repeat_of_smallest_residual"]
    refined = refit(tight, r0+alpha*smallest["epsilon"]**2, smallest["epsilon"])
    close(tight["rtol"], smallest["corrected_measurement"]["rtol"]/50,
          "Tightened solver tolerance", atol=1e-16)
    close(refined, smallest["corrected_fitted_dc_x"], "Smallest residual under refinement", rtol=.01, atol=1e-12)


def induced(root):
    summary, pair = data_json(root, "induced_summary"), data_json(root, "induced_exact_pair")
    coeff = table(root, "induced_coefficients")
    close(coeff["EH_ratio"], coeff["Z_x"]/(2*coeff["C"]*coeff["Z_tau"]), "Induced coefficient ratio", atol=1e-8)
    for name in ("direct_static_check","direct_temporal_check"):
        s = summary[name]
        close(s["extrapolated"], s["kernel"], name, rtol=1e-6, atol=1e-10)
    require(.34 < summary["stiffness_cases"]["4.0"]["EH_ratio"] < .37, "Restricted Einstein-action ratio")
    traj = table(root, "induced_trajectory")
    for h in np.unique(traj["hbar"]):
        r = traj[traj["hbar"]==h]
        total = r["carrier_energy"] + r["fluctuation_energy"]
        require(np.max(abs(total/total[0]-1)) < 5e-8, "Conserved semiclassical energy")
    require(summary["instantaneous_controls"]["circular_carrier"]["max_C_excursion_from_launch"] < 1e-8,
            "Stationary dressed circular control")
    r = table(root, "induced_paired")
    close(r["difference"], r["C_positive_squeeze"]-r["C_negative_squeeze"], "Squeeze series", atol=1e-11)
    a2 = np.dot([45,-154,214,-156,61,-10],r["difference"][:6])/(12*(r["time"][1]-r["time"][0])**2)
    close(a2, summary["equal_energy_pair"]["C_ddot_difference"], "Squeeze acceleration split", rtol=1e-4, atol=1e-8)
    a, b = pair["state_A"], pair["state_B"]
    close(a["full_energy"], b["full_energy"], "Exact matched quartic-lattice energy", atol=1e-11)
    delta = b["C_mean_ddot"]-a["C_mean_ddot"]
    require(.009 < delta < .011, "Matched-energy mean acceleration contrast")
    close(b["R_mean"]-a["R_mean"], 2*delta/pair["C_mean"]**3, "Mean-field curvature contrast", atol=1e-11)
    for key, state in (("state_A",a),("state_B",b)):
        gh = pair["gauss_hermite_unsplit_edge_checks"][key]
        close([gh["energy"], gh["C_mean_ddot"]], [state["full_energy"], state["C_mean_ddot"]],
              key + " independent quadrature", atol=1e-11)
        displaced = pair["displaced_potential_moment_checks"][key]
        k2 = np.asarray(displaced["kappa_squared"])
        require(len(np.unique(k2)) == 6, key + " sampled wave numbers")
        close(displaced["measured_moments"],
              state["retarded_moment_intercept"] + state["retarded_moment_slope"]*k2,
              key + " retarded short-time response", atol=1e-10)


def compare_json(a, b, label):
    if isinstance(a, dict):
        require(isinstance(b,dict) and a.keys()==b.keys(), label + ": keys differ")
        for k in a:
            compare_json(a[k], b[k], label+"."+k)
    elif isinstance(a, list):
        require(isinstance(b,list) and len(a)==len(b), label + ": list size mismatch")
        for i, (x, y) in enumerate(zip(a,b)):
            compare_json(x, y, f"{label}[{i}]")
    elif type(a) is float:
        require(type(b) in (int,float), label + ": expected a number")
        # Dividing by a measured residual near 1e-6 amplifies fit roundoff.
        # The two underlying pulse traces and DC coefficients keep the usual
        # tolerances and the fast test refits the reported ratio independently.
        rtol = 2e-3 if label.endswith(".absolute_suppression_factor") else RERUN_RTOL
        close(b, a, label, rtol=rtol, atol=RERUN_ATOL)
    else:
        require(type(a) is type(b) and a == b, label + ": metadata differ")


def numeric_files(root):
    files = {p.name for p in (root / "data").iterdir() if p.is_file() and not p.name.startswith(".")}
    require(all(Path(name).suffix in (".csv",".json",".npz") for name in files), "Unrecognized numerical format.")
    return files


def compare_artifacts(stored, fresh):
    baseline, generated = numeric_files(stored), numeric_files(fresh)
    require(baseline == generated, f"Numerical file inventory differs: {baseline ^ generated}")
    for name in sorted(baseline):
        path = Path(name)
        if path.suffix == ".json":
            compare_json(data_json(stored,path.stem), data_json(fresh,path.stem), name)
        elif path.suffix == ".csv":
            ref, new = table(stored,path.stem), table(fresh,path.stem)
            require(ref.dtype.names==new.dtype.names and ref.shape==new.shape, name + ": CSV schema/shape differ")
            for key in ref.dtype.names:
                if ref[key].dtype.kind in "fi":
                    close(new[key], ref[key], name+"."+key, atol=RERUN_ATOL, rtol=RERUN_RTOL)
                else:
                    require(np.array_equal(new[key],ref[key]), name+"."+key+": text columns differ")
        elif path.suffix == ".npz":
            with (np.load(stored/"data"/name,allow_pickle=False) as ref,
                  np.load(fresh/"data"/name,allow_pickle=False) as new):
                require(set(ref.files)==set(new.files), name + ": NPZ keys differ")
                for key in ref.files:
                    close(new[key], ref[key], name+"."+key, atol=RERUN_ATOL, rtol=RERUN_RTOL)
    return len(baseline)


def check_physics(root):
    for name, check in (("Radial dynamics, optical sum rule and stripe closure", radial),
                        ("Local metric balance and characteristic bending", feedback),
                        ("Poisson fringe, directional null and single-wave control", interference),
                        ("Single-calibration null correction on three held-out amplitudes", calibrated_fringe),
                        ("Induced action, semiclassical energy and exact matched pair", induced)):
        check(root)
        print("PASS  "+name, flush=True)


def rerun():
    with tempfile.TemporaryDirectory(prefix="unification-dynamics-") as folder:
        root = Path(folder)
        shutil.copytree(ROOT/"code", root/"code", ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        for name in ("data","figures"):
            (root/name).mkdir()
        env = os.environ.copy()
        for key in ("VECLIB_MAXIMUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","OMP_NUM_THREADS"):
            env[key] = "1"
        env.update(MPLCONFIGDIR=str(root/"mpl"), MPLBACKEND="Agg", PYTHONOPTIMIZE="0")
        scripts = sorted((root/"code").glob("*.py"))
        for script in scripts:
            print(f"RUN   {script.name}", flush=True)
            started = time.monotonic()
            proc = subprocess.run([sys.executable, "-B", str(script)], cwd=root, env=env,
                                  stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            require(proc.returncode==0, f"{script.name} exited {proc.returncode}\n{proc.stdout[-4000:]}")
            print(f"PASS  {script.name} ({time.monotonic()-started:.1f} s)", flush=True)
        check_physics(root)
        nfiles = compare_artifacts(ROOT,root)
        figures = images(root)
        original = images(ROOT)
        require(original==figures, f"Regenerated figure inventory differs: {sorted(original ^ figures)}")
        print(f"PASS  Reproduced {nfiles} numerical files and {len(figures)} readable figures "
              f"with {len(scripts)} studies (default rtol={RERUN_RTOL:g}, atol={RERUN_ATOL:g}).")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rerun", action="store_true", help="run all studies in temporary storage and compare outputs")
    args = parser.parse_args()
    check_manifest()
    require(SCRIPTS <= {p.name for p in (ROOT/"code").glob("*.py")}, "Analysis script(s) missing")
    check_physics(ROOT)
    count = len(images(ROOT))
    print(f"PASS  {count} archived figures decode and have image content.", flush=True)
    if args.rerun:
        rerun()


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError) as exc:
        print(f"FAIL  {exc}", file=sys.stderr)
        sys.exit(1)
