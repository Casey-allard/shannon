#!/usr/bin/env python3
"""Exact Decimal evaluation of best searched p0 and residual P_bad for all B."""
from __future__ import annotations
import json, sys, importlib.util
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
spec=importlib.util.spec_from_file_location('own', str(HERE/'03_forced_dfs.py')); own=importlib.util.module_from_spec(spec); spec.loader.exec_module(own)
getcontext().prec=110
uD=own.decimal_u(105)
d21=Decimal("0.000595336259903839194249886735766955966240627310743850445339189710004103286499")
l21=Decimal("0.05588606702367638")
d12=Decimal("0.0035518952554371985"); l12=Decimal("0.04854721834766851")
c21=d21/(d21+l21); c12=d12/(d12+l12)
search=json.load(open(OUT/'02_H_search.json'))
res={'u':str(uD),'c12':str(c12),'c21':str(c21),'H_thr12':str(1-c12),'H_thr21':str(1-c21),'B':{}}
for name in ('n21','n24new','n30new'):
    f=np.load(OUT/f'D_{name}.npz'); D=f['D'].astype(np.int64); wt=f['wt']
    hf=np.load(OUT/f'H_{name}.npz'); a=np.array(search[name]['best_a_full'],dtype=np.int64)
    v=(D@a)%7
    assert np.array_equal(v,hf['best_v'])
    vals,cnts=np.unique(wt,return_counts=True)
    Z=sum(Decimal(int(cc))*(uD**int(ww)) for ww,cc in zip(vals,cnts))
    S0=Decimal(0); Sout=Decimal(0)
    for ww,cc in zip(vals,cnts):
        m0=int(((wt==ww)&(v==0)).sum()); mout=int(((wt==ww)&(v!=0)).sum())
        S0 += Decimal(m0)*(uD**int(ww)); Sout += Decimal(mout)*(uD**int(ww))
    H=S0/Z; P=Sout/Z
    rec={'a_support':[(i,int(x)) for i,x in enumerate(a) if x],
         'Z':str(Z),'H_exact':str(H),'P_bad_exact':str(P),
         'H_float':float(H),'P_bad_float':float(P),
         'H_lt_Hthr12':bool(H < 1-c12),'H_lt_Hthr21':bool(H < 1-c21),
         'c12_margin':str(P-c12),'c21_margin':str(P-c21),
         'in_kernel_count':int((v==0).sum()),'outside_count':int((v!=0).sum()),
         'residue_weight_mass':{int(r):str(sum(Decimal(int(((wt==ww)&(v==r)).sum()))*(uD**int(ww)) for ww in vals)/Z) for r in range(7)}}
    res['B'][name]=rec
    print(name, rec['H_float'], rec['P_bad_float'], 'P-c12',rec['c12_margin'][:16])
(OUT/'04_exact_H.json').write_text(json.dumps(res,indent=1))
