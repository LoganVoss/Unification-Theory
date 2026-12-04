"""Null-projected curvature of the square-array metric at its archived launch.

Run in a repository checkout: python research/v3/geometry/code/check_original_event.py
The optional --output path saves the same JSON printed to stdout. The finite-ring
values are numerical. The harmonic 2+1 value is rational and checked exactly.
"""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path

from mpmath import iv

COMMIT = "b6a52811e73cb010f94cf8279a7af2cbd8f25a93"
PATHS = {
    "sources/source_parameters.json": "1c64ac390079c8ee4482d21f8170954a5cf2333dd703de15eccd6224ac6656e6",
    "data/source_results.json": "be0bb64ee4bfd3eb856aab1cac607a255c27c1bd8a3ab50f4ac4568bc1bfadcf",
    "code/source_return.py": "73a704491fa03d27e58293836d5a2789ef481208cff0fe1f195131a13a4d934e",
}


def outward(interval):
    return [math.nextafter(float(interval.a), -math.inf),
            math.nextafter(float(interval.b), math.inf)]


def event(repo):
    for name, digest in PATHS.items():
        observed = hashlib.sha256((repo/name).read_bytes()).hexdigest()
        if observed != digest:
            raise ValueError(f"Source differs from the archived revision: {name}")
    source = json.loads((repo/"sources/source_parameters.json").read_text())
    results = json.loads((repo/"data/source_results.json").read_text())
    ref, ring = source["reference"], source["anchor_ring"]
    x, y = map(Fraction, ref["initial_position"])
    vx, vy = map(Fraction, ref["initial_velocity"])
    assert y == vx == 0
    k, omega = Fraction(ref["k"]), Fraction(ref["omega"])
    c = 1+x*x
    dd = 2*(vy**2+x*(-k*x+omega*vy))
    harmonic = dd/(2*c**3)
    assert harmonic == Fraction(1507500, 58863869)

    iv.dps = 45
    def ratio(value):
        return iv.mpf(value.numerator)/value.denominator

    n, radius = ring["anchor_count"], ring["reference_radius"]
    xr, vr, cr = map(ratio, (x, vy, c))
    strength = 2*ratio(k)*radius/n
    force = iv.mpf(0)
    for j in range(n):
        angle = 2*iv.pi*j/n
        dx, dy = radius*iv.cos(angle)-xr, radius*iv.sin(angle)
        distance = iv.sqrt(dx**2+dy**2)
        lower, upper = ring["strict_distance_window"]
        assert distance.a > lower and distance.b < upper
        force += strength*dx/distance

    def summary(w):
        dd_ring = 2*(vr**2+xr*(force+w*vr))
        return {"omega_enclosure": outward(w), "C_second_enclosure": outward(dd_ring),
                "2plus1_NEC_residual_floor_enclosure": outward(dd_ring/(2*cr**3)),
                "3plus1_NEC_residual_floor_enclosure": outward(dd_ring/(2*cr**iv.mpf("2.5")))}

    at_tuned = iv.mpf(str(results["tuned_omega"]))
    bracket = sorted(row["omega"] for row in results["root_bracket"])
    brackets = iv.mpf([str(bracket[0]), str(bracket[-1])])
    finite = {"archived_fixed": summary(ratio(omega)),
              "archived_tuned_value": summary(at_tuned),
              "any_omega_in_archived_shooting_bracket": summary(brackets)}
    for row in finite.values():
        assert row["2plus1_NEC_residual_floor_enclosure"][0] > 0.0255
    return {"archived_commit": COMMIT, "source_sha256": PATHS, "units": "dimensionless",
            "dimension_2_metric": "lapse C, scale sqrt(C), observer-normalized null vector",
            "dimension_3_metric": "lapse C^(3/4), scale C^(1/4), observer-normalized null vector",
            "C_at_launch": str(c), "C_prime_at_launch": 0,
            "harmonic": {"C_second_exact": str(dd),
                         "2plus1_NEC_residual_floor_exact": str(harmonic),
                         "2plus1_NEC_residual_floor": float(harmonic),
                         "3plus1_NEC_residual_floor": float(dd)/(2*float(c)**2.5)},
            "finite_anchor": {"anchor_count": n, "radius": radius,
                              "x_component_of_restoring_force_enclosure": outward(force),
                              "cases": finite},
            "finite_anchor_assumption": "Use the archived finite-ring onsite potential at every site with the same midpoint edge law. Only the launch event is evaluated."}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    repo = args.repo or next(p for p in Path(__file__).resolve().parents
                             if (p/"sources/source_parameters.json").exists())
    text = json.dumps(event(repo), indent=2) + "\n"
    print(text, end="")
    if args.output:
        args.output.write_text(text)


if __name__ == "__main__":
    main()
