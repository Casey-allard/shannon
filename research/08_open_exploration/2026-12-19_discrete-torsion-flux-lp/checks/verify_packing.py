#!/usr/bin/env python3
"""Standalone exact pairwise verifier for a C7^d independent set witness."""
import sys,json
from pathlib import Path
import numpy as np

def verify(d, path):
    rows=[]
    for ln,line in enumerate(Path(path).read_text().splitlines(),1):
        if not line.strip(): continue
        v=[int(x) for x in line.split()]
        if len(v)!=d: raise ValueError(f"line {ln}: expected {d} coords")
        if any(x<0 or x>6 for x in v): raise ValueError(f"line {ln}: coordinate out of range")
        rows.append(v)
    p=np.array(rows,dtype=np.int8); M=len(p)
    unique=len({tuple(x) for x in rows})
    conflicts=0
    # exact pairwise check in chunks over i
    for i in range(M):
        dlt=(p[i+1:].astype(np.int16)-p[i].astype(np.int16))%7
        ds=np.minimum(dlt,7-dlt)
        conflicts+=int(np.all(ds<=1,axis=1).sum())
    return {'d':d,'M':M,'unique':unique,'duplicates':M-unique,'conflicts':conflicts,'pass':bool(unique==M and conflicts==0)}

if __name__=='__main__':
    d=int(sys.argv[1]); p=sys.argv[2]; r=verify(d,p); print(json.dumps(r)); raise SystemExit(0 if r['pass'] else 1)
