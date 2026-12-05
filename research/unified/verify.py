"""Rebuild research outputs in a disposable directory and check reported results."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

SOURCE = Path(__file__).resolve().parent
REPO = SOURCE.parents[1]

def compare_data(expected, recovered, label):
    if isinstance(expected, dict):
        if set(expected) != set(recovered):
            raise ValueError(f"Changed result keys at {label}")
        for k, value in expected.items():
            compare_data(value, recovered[k], f"{label}/{k}")
    elif isinstance(expected, list):
        if len(expected) != len(recovered):
            raise ValueError(f"Changed result size at {label}")
        for i, value in enumerate(expected):
            compare_data(value, recovered[i], f"{label}/{i}")
    elif isinstance(expected, (float,int)) and not isinstance(expected, bool):
        np.testing.assert_allclose(recovered, expected, rtol=5e-6, atol=4e-8, err_msg=label)
    elif recovered != expected:
        raise ValueError(f"Changed value at {label}: {recovered!r}")

def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mems',type=Path,help='Original source XLSX for the full raw-voltage analysis')
    parser.add_argument('--pendulum',type=Path,help='Original Video_Tracking_Data.zip for the work analysis')
    parser.add_argument('--plate',type=Path,help='Original HAL manuscript for the physical plate digitization')
    parser.add_argument('--gourdon',type=Path,help='Folder containing source mechanical figures 4 and 25')
    parser.add_argument('--mussot',type=Path,help='Source optical paper with embedded Figure 4')
    args=parser.parse_args()
    archive = REPO/'research/archive'
    for filename,digest in [
        ('The-Unified-Field-of-Reality-first-release.pdf','41503c0be07741fd6b11c69c58257a668e3fa5f7344a6032fc3f08ea4092fe56'),
        ('Unification-Theory-v1.pdf','8e27e65a1f5492fee4e0f1dbac6c2f4041e2c64ce3f017f4307d114a62236a2b'),
        ('Unification-Theory-v2.pdf','dfc55be2fc37df27496517952452f704cc18285fa0152f2fa039dfbcc6624e0b'),
        ('Unification-Theory-v3.pdf','3c2058e5d7261c8e75299bc1cb3aec22111a1e79bea21f35e1124c469040b1c4'),
        ('Anchored-Information-and-Emergent-Geometry.pdf','9888a4a49521dddf267b3e57f8be7dae616788a65c91efc6e91173cf2e5bc1fd')]:
        if hashlib.sha256((archive/filename).read_bytes()).hexdigest()!=digest:
            raise ValueError('Archive checksum failure: '+filename)
    with tempfile.TemporaryDirectory(prefix='unified-field-') as tmp:
        scratch = Path(tmp)/'research'
        shutil.copytree(SOURCE,scratch,ignore=shutil.ignore_patterns('__pycache__','cache'))
        def python(script,*arguments):
            env=dict(os.environ, MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1')
            process=subprocess.run([sys.executable,str(scratch/script),*map(str,arguments)],cwd=scratch,
                                   env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            if process.returncode:
                raise RuntimeError(f'{script}\n{process.stdout[-3500:]}')
            return script
        jobs=[('affine/check.py',),('bridge/verify_bridge.py','--repo',REPO),('foundations/verify.py',),
              ('apparatus/calculate.py',),('ledger/generate.py',),('mechanics/controls.py',),('mechanics/amplitudes.py',),('notation/draw.py',)]
        expected=['ledger/data/results.json','area/results.json','apparatus/dimensions.json','affine/results.json','bridge/data/checks.json','foundations/results.json',
                  'mechanics/results.json','mechanics/amplitudes.json','notation/verification.json','transfer/rollout.json']
        physical_tables = []
        if args.gourdon:
            physical_tables += ['comparisons/mechanical_attached_accelerations.csv',
                                'comparisons/mechanical_no_absorber_control.csv',
                                'comparisons/static_force.csv']
            jobs.append(('comparisons/mechanical.py','--local-source-folder',args.gourdon.resolve()))
            expected.append('comparisons/mechanical_results.json')
        if args.mussot:
            physical_tables.append('comparisons/optical_restored_spatial_curves.csv')
            jobs.append(('comparisons/optical.py','--source',args.mussot.resolve()))
            expected.append('comparisons/optical_results.json')
        if args.pendulum:
            jobs.append(('pendulum/check.py','--source',args.pendulum.resolve()))
            expected.append('pendulum/results.json')
        if args.plate:
            jobs.append(('search/plate.py',args.plate.resolve()))
            expected.append('search/plate_results.json')
        if args.mems:
            expected.append('transfer/results.json')
        # Remove shipped outputs before comparing, while retaining independent inputs.
        for item in [*expected,*physical_tables,'notation/lv.svg','notation/LV-Manuscript.ttf']:
            (scratch/item).unlink()
        # Rebuild every synthetic pickup record from scratch before scoring it.
        shutil.rmtree(scratch/'ledger/data')
        (scratch/'ledger/data').mkdir()
        with ThreadPoolExecutor(max_workers=3) as executor:
            futures=[executor.submit(python,*job) for job in jobs]
            for future in futures:
                print('Ran',future.result(),flush=True)
        python('ledger/analyze.py')
        python('ledger/render.py')
        # Use freshly generated apparatus channels and the prior archived ring traces.
        area_root = Path(tmp)/'area-inputs'
        (area_root/'research/unified').mkdir(parents=True)
        (area_root/'research/unified/ledger').symlink_to(scratch/'ledger',target_is_directory=True)
        (area_root/'research/v3').symlink_to(REPO/'research/v3',target_is_directory=True)
        python('area/check.py','--repo',area_root)
        if args.mems:
            raw=args.mems.resolve()
            python('transfer/extract.py',raw,scratch/'source.npz')
            python('transfer/analyze.py',scratch/'source.npz')
        python('transfer/rollout.py')
        if args.mems:
            python('qa/independent_transfer.py',raw,scratch/'transfer')
        for file in expected:
            compare_data(json.loads((SOURCE/file).read_text()),json.loads((scratch/file).read_text()),file)
        for table in physical_tables:
            original = np.genfromtxt(SOURCE/table,delimiter=',',names=True,dtype=None,encoding='utf-8')
            rebuilt = np.genfromtxt(scratch/table,delimiter=',',names=True,dtype=None,encoding='utf-8')
            assert original.dtype.names == rebuilt.dtype.names and original.shape==rebuilt.shape,table
            for col in original.dtype.names:
                if original[col].dtype.kind in 'iuf':
                    np.testing.assert_allclose(original[col],rebuilt[col],rtol=1e-8,atol=1e-10,err_msg=table)
                else:
                    np.testing.assert_array_equal(original[col],rebuilt[col],err_msg=table)
        # Fonts and vector curves are deterministic from the archived crop.
        for path in ['notation/lv.svg','notation/LV-Manuscript.ttf','notation/LV.txt']:
            if (SOURCE/path).read_bytes()!=(scratch/path).read_bytes():
                raise ValueError(f'Glyph mismatch in {path}')
        print(f'Passed {len(expected)} numerical records, {len(physical_tables)} experimental tables, the LV font and vector, and five historical hashes.')
        if not all([args.mems,args.pendulum,args.plate,args.gourdon,args.mussot]):
            print('For raw-data replication supply --mems, --pendulum, --plate, --gourdon and --mussot with the original inputs.')
if __name__=='__main__':
    run()
