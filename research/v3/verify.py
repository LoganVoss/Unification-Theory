"""Rebuild the third-edition evidence in temporary directories and compare the records."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from PIL import Image, ImageStat

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO))
from reproduce import compare_item, compare_record


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(args):
    registration = json.loads((HERE/"emulator/registration.json").read_text())
    protected = {
        HERE/"emulator/protocol.json": registration["protocol_sha256"],
        HERE/"emulator/data/forecast.csv": registration["forecast_csv_sha256"],
        REPO/"research/archive/Unification-Theory-v1.pdf": "8e27e65a1f5492fee4e0f1dbac6c2f4041e2c64ce3f017f4307d114a62236a2b",
        REPO/"research/archive/Unification-Theory-v2.pdf": "dfc55be2fc37df27496517952452f704cc18285fa0152f2fa039dfbcc6624e0b",
    }
    for path, reference in protected.items():
        if digest(path) != reference:
            raise ValueError(f"Changed original: {path.name}")

    with tempfile.TemporaryDirectory() as tmp:
        root=Path(tmp)
        target=root/"research/v3"
        def copy(source, destination):
            destination.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(source,destination)
        for script in HERE.glob("**/*.py"):
            if script.name!="verify.py":
                copy(script,target/script.relative_to(HERE))
        for name in ("emulator/protocol.json","hardware/sun_fig1_points.csv"):
            copy(HERE/name,target/name)
        copy(REPO/"benchmark/summary.json", root/"benchmark/summary.json")
        env=os.environ.copy()
        env.update(PYTHONDONTWRITEBYTECODE="1",PYTHONOPTIMIZE="0",MPLCONFIGDIR=str(root/"mpl"),
                   OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
        def invoke(script,*params):
            print(f"Running {script}",flush=True)
            result=subprocess.run([sys.executable,str(target/script),*map(str,params)],cwd=target,
                                  env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            if result.returncode:
                raise RuntimeError(result.stdout[-4000:])
        invoke("geometry/code/geometry.py")
        invoke("geometry/code/check_original_event.py","--repo",REPO,"--output",target/"geometry/data/original_event.json")
        invoke("affine/check.py")
        invoke("spin/check.py")
        invoke("covariant/check.py")
        invoke("matter/verify_matter.py")
        invoke("emulator/run.py","forecast")
        invoke("emulator/run.py","score")
        invoke("experiment/reanalyze.py","--raw-dir",args.raw_dir or (root/"raw"))
        invoke("hardware/reanalyze.py",*(["--pdf",args.resonator_pdf] if args.resonator_pdf else []))

        # An independent readback uses the original committed forecast and its pinned digest.
        original=root/"original-emulator"
        shutil.copytree(HERE/"emulator",original)
        subprocess.run([sys.executable,str(original/"check_scores.py")],env=env,check=True,stdout=subprocess.DEVNULL)
        copy(original/"data/sensitivity.json", target/"emulator/data/sensitivity.json")

        rows=0
        inputs={"emulator/registration.json","emulator/protocol.json"}
        expected={p.relative_to(HERE).as_posix() for p in HERE.rglob("*") if p.suffix in (".csv",".json")} - inputs
        actual={p.relative_to(target).as_posix() for p in target.rglob("*") if p.suffix in (".csv",".json")} - inputs
        if expected != actual:
            raise ValueError(f"Difference in result inventory: {expected ^ actual}")
        forecast_hash=digest(target/"emulator/data/forecast.csv")
        for name in sorted(expected):
            left,right=HERE/name,target/name
            if name in {"emulator/data/forecast_record.json","emulator/data/scores.json"}:
                a,b=json.loads(left.read_text()),json.loads(right.read_text())
                path_a,path_b=(a["forecast"],b["forecast"]) if name.endswith("scores.json") else (a,b)
                if path_a.pop("forecast_sha256")!=registration["forecast_csv_sha256"] or path_b.pop("forecast_sha256")!=forecast_hash:
                    raise ValueError("A forecast differs from the one used by its scoring record")
                compare_item(a,b,name,dict(compared_floats=0,max_abs_difference=0,exact_values=0))
            else:
                rows+=compare_record(left,right).get("data_rows",0)
        figures={p.relative_to(HERE) for p in HERE.rglob("*.png")}
        if figures!={p.relative_to(target) for p in target.rglob("*.png")}:
            raise ValueError("Generated figure inventory differs")
        for name in figures:
            with Image.open(target/name) as im:
                if min(im.size)<280 or ImageStat.Stat(im.convert("L")).stddev[0]<5:
                    raise ValueError(f"Unreadable figure: {name}")
        print(f"Passed. {len(expected)} numerical files, {rows} tabular rows, {len(figures)} figures, four protected originals.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir",type=lambda x:Path(x).resolve(),help="Reuse/cache the four original Zenodo files")
    parser.add_argument("--resonator-pdf",type=lambda x:Path(x).resolve(),help="Re-extract all markers from the pinned publisher PDF")
    run(parser.parse_args())
