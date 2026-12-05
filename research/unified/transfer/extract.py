"""Extract simultaneous voltage ADC records and independent spectral calibration."""
import argparse
import hashlib
import io
from pathlib import Path
import re
from zipfile import ZipFile
import numpy as np
ROOT=Path(__file__).resolve().parent
DIGEST="a0bee883c8883904b8a7f88375d27239aec4fcecf424dc4dafce8d9ffea118fa"

def extract(path,store):
    """Read worksheet rows in bounded memory. The audited OOXML stores numerical values in v."""
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest()!=DIGEST: raise ValueError("Workbook checksum mismatch")
    all_arrays={}
    source_rows=[("adc",8,4,["B","C","E","F","I","J","L","M"]),
                 ("spectra",1,3,["A","B","E","F"]),
                 ("sym1",12,3,["A","B","AB"]),("sym2",13,3,["A","B","AB"])]
    with ZipFile(path) as book:
        for name,sheet,first,columns in source_rows:
            collected=[]
            pat=re.compile(rb'<c\b[^>]*\br="('+'|'.join(columns).encode()+rb')(\d+)"[^>]*>\s*<v>([^<]+)</v>')
            with book.open(f"xl/worksheets/sheet{sheet}.xml") as handle:
                leftover=b""
                while chunk:=handle.read(1024*1024):
                    body,_,leftover=(leftover+chunk).rpartition(b'</row>')
                    if not body:continue
                    for row in body.split(b'</row>'):
                        fields=pat.findall(row)
                        if not fields or int(fields[0][1])<first:continue
                        values={c.decode():float(v) for c,_,v in fields}
                        collected.append([values.get(c,np.nan) for c in columns])
            all_arrays[name]=np.asarray(collected)
            print(name,all_arrays[name].shape,flush=True)
    np.savez(store,**all_arrays)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("xlsx",type=Path)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    extract(args.xlsx,args.output)
