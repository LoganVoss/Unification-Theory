#!/usr/bin/env python3
"""Rebuild the scientific evidence in isolation and compare with the release."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile
from importlib.metadata import version

from PIL import Image, ImageStat

ROOT = Path(__file__).resolve().parent
SCRIPTS = (
    "source_return", "source_figures", "orbit_geometry", "model_study",
    "model_inverse", "model_packets", "relational", "null_lift",
)
RTOL = 2e-6
ATOL = 3e-8


def compare_item(reference, result, name, stats):
    """Check structure, exact symbolic/discrete values and bounded float changes."""
    if isinstance(reference, dict):
        if not isinstance(result, dict) or reference.keys() != result.keys():
            raise ValueError(f"Different keys in {name}")
        for key in reference:
            if key not in ("environment", "versions"):
                compare_item(reference[key], result[key], f"{name}/{key}", stats)
        return
    if isinstance(reference, list):
        if not isinstance(result, list) or len(reference) != len(result):
            raise ValueError(f"Different lengths in {name}")
        for i, (left, right) in enumerate(zip(reference,result)):
            compare_item(left, right, f"{name}/{i}", stats)
        return
    if isinstance(reference, float):
        if not isinstance(result, (float,int)) or not math.isfinite(result):
            raise ValueError(f"Non-finite or non-numeric value at {name}")
        error = abs(result-reference)
        limit = ATOL+RTOL*abs(reference)
        if error > limit:
            raise ValueError(f"{name} differs by {error:.5g} (tolerance {limit:.5g})")
        stats["compared_floats"] += 1
        stats["max_abs_difference"] = max(stats["max_abs_difference"],error)
        return
    if type(reference) is not type(result) or reference != result:
        raise ValueError(f"Exact comparison failed at {name}")
    stats["exact_values"] += 1


def csv_value(cell):
    try:
        return int(cell)
    except ValueError:
        try:
            return float(cell)
        except ValueError:
            return cell


def compare_record(ref, generated):
    stats = {"compared_floats":0,"exact_values":0,"max_abs_difference":0.0}
    if ref.suffix==".json":
        compare_item(json.loads(ref.read_text()),json.loads(generated.read_text()),ref.name,stats)
    else:
        with ref.open(newline="") as original, generated.open(newline="") as rebuilt:
            left, right = csv.reader(original), csv.reader(rebuilt)
            if next(left) != next(right):
                raise ValueError(f"Different headers in {ref.name}")
            count=0
            for a,b in zip(left,right,strict=True):
                count+=1
                compare_item([csv_value(x) for x in a],[csv_value(x) for x in b],
                             f"{ref.name}/row{count}",stats)
            stats["data_rows"]=count
    return stats


def run(stage):
    (stage/"code").mkdir()
    (stage/"sources").mkdir()
    (stage/"data").mkdir()
    (stage/"figures").mkdir()
    (stage/"logs").mkdir()
    for script in SCRIPTS:
        shutil.copyfile(ROOT/"code"/f"{script}.py",stage/"code"/f"{script}.py")
    shutil.copyfile(ROOT/"sources/source_parameters.json",stage/"sources/source_parameters.json")
    env=os.environ.copy()
    env.update({"PYTHONDONTWRITEBYTECODE":"1","MPLCONFIGDIR":str(stage/".mplconfig"),
                "MPLBACKEND":"Agg","OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1",
                "MKL_NUM_THREADS":"1","PYTHONOPTIMIZE":"0"})
    for script in SCRIPTS:
        print(f"Running {script}.py",flush=True)
        logfile=stage/"logs"/f"{script}.txt"
        with logfile.open("w") as log:
            status=subprocess.run([sys.executable,str(stage/"code"/f"{script}.py")],
                                  cwd=stage,env=env,stdout=log,stderr=subprocess.STDOUT)
        if status.returncode:
            raise RuntimeError(f"{script}.py exited {status.returncode}\n{logfile.read_text()[-3000:]}")
    expected = {p.name for p in (ROOT/"data").glob("*")
                if p.name.startswith(("model_","source_","orbit_geometry.","relational.","null_lift."))
                and p.suffix in (".json",".csv")}
    actual={p.name for p in (stage/"data").iterdir()}
    if expected!=actual or not expected:
        raise ValueError(f"Evidence file set mismatch: {sorted(expected^actual)}")
    comparisons={name:compare_record(ROOT/"data"/name,stage/"data"/name) for name in sorted(expected)}
    expected_figures={p.name for p in (ROOT/"figures").glob("*.png")
                      if p.name.startswith(("source_","orbit_geometry.","model_","relational.","null_lift."))}
    generated_figures={p.name for p in (stage/"figures").iterdir()}
    if expected_figures!=generated_figures or not expected_figures:
        raise ValueError(f"Figure set mismatch: {sorted(expected_figures^generated_figures)}")
    for name in sorted(generated_figures):
        with Image.open(stage/"figures"/name) as im:
            im.verify()
        with Image.open(stage/"figures"/name) as im:
            if min(im.size)<300 or ImageStat.Stat(im.convert("L")).stddev[0]<5:
                raise ValueError(f"Empty or unreadable scientific figure: {name}")
    report={
        "result":"passed",
        "python":platform.python_version(),
        "versions":{pkg:version(pkg) for pkg in ("numpy","scipy","sympy","matplotlib","Pillow")},
        "clean_inputs":"Eight analysis scripts and sources/source_parameters.json; output folders initially empty.",
        "scripts_completed":list(SCRIPTS),
        "comparison":"Exact schemas, integer and symbolic values; all finite floating values within absolute_tolerance + relative_tolerance * abs(reference). Software version metadata excluded.",
        "absolute_tolerance":ATOL,"relative_tolerance":RTOL,
        "numerical_records":comparisons,
        "scientific_pngs_regenerated_and_decoded":sorted(generated_figures),
    }
    (stage/"data/reproduction_check.json").write_text(json.dumps(report,indent=2)+"\n")
    print(f"Passed. {len(SCRIPTS)} scripts, {len(comparisons)} numerical records, {len(generated_figures)} figures.")
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,help="Keep regenerated files and logs in this new or empty directory.")
    args=parser.parse_args()
    if args.output is None:
        with tempfile.TemporaryDirectory(prefix="unification-reproduction-") as folder:
            run(Path(folder))
    else:
        folder=args.output.resolve()
        folder.mkdir(parents=True,exist_ok=True)
        if any(folder.iterdir()):
            parser.error("Choose a new or empty directory for --output.")
        run(folder)
        print(f"Records saved in {args.output}")


if __name__=="__main__":
    main()
