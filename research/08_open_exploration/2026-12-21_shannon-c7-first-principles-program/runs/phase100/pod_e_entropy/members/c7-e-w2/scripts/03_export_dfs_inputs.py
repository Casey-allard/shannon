#!/usr/bin/env python3
"""Export sorted canonical +-pair lists for the C++ forced-zero certificate."""
from __future__ import annotations
import sys, json
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"outputs"
sys.path.insert(0,str(HERE))
import importlib.util
spec=importlib.util.spec_from_file_location("dfsmod", str(HERE/"03_forced_dfs.py"))
dfsmod=importlib.util.module_from_spec(spec); spec.loader.exec_module(dfsmod)
getcontext().prec=110
uD=dfsmod.decimal_u(105)
d12=Decimal("0.0035518952554371985"); l12=Decimal("0.04854721834766851")
c12=d12/(d12+l12)
d21=Decimal("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
l21=Decimal("0.05588606702367638"); c21=d21/(d21+l21)
for name in ("n21","n24new","n30new"):
    f=np.load(OUT/f"D_{name}.npz")
    D=f["D"].astype(np.int64)%7; wt=f["wt"]
    r,piv=dfsmod.rank_piv(f["D"]); d=r
    z=f["D"][:,piv].astype(np.int64)%7
    nz=z!=0; first=np.argmax(nz,axis=1); val=z[np.arange(len(z)),first]
    keep=nz.any(axis=1)&(val<=3)
    zr=(z[keep]%7).astype(np.int16); wr=wt[keep].astype(np.int64)
    order=np.argsort(wr,kind="stable"); zr=zr[order]; wr=wr[order]
    assert len(zr)==(len(D)-1)//2
    vals,cnts=np.unique(wt,return_counts=True)
    Z=sum(Decimal(int(cc))*(uD**int(ww)) for ww,cc in zip(vals,cnts))
    # write text
    path=OUT/f"dfs_input_{name}.txt"
    with open(path,"w") as fh:
        fh.write(f"{name} {d} {len(zr)} {len(z)}\n")
        fh.write(" ".join(str(int(x)) for x in wr)+"\n")
        for row in zr:
            fh.write(" ".join(str(int(x)) for x in row)+"\n")
    consts=dict(name=name,d=d,Npairs=int(len(zr)),Z=str(Z),u=str(uD),c12=str(c12),c21=str(c21),
                u_f=float(uD),c12_f=float(c12),c21_f=float(c21),Z_f=float(Z))
    (OUT/f"consts_{name}.json").write_text(json.dumps(consts,indent=1))
    print(name,d,len(zr),Z,c12,flush=True)
