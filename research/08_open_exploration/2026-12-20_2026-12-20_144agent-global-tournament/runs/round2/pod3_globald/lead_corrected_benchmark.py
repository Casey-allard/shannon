#!/usr/bin/env python3
"""Lead-side corrected canonical benchmark: d=6 uses M=1118 (E3 correction)."""
import json, math, sys
from pathlib import Path
import numpy as np
CAMPAIGN = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(CAMPAIGN / 'runs/round1/pod3_globald/lib'))
import seed_io

REC = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt"},
    {"name": "M1118_d6", "d": 6, "M": 1118, "kind": "m1118"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt"},
]
P1118 = CAMPAIGN / 'runs/round1/pod4_witness/data/d6_stage25_1118.txt'
def load_points(rec):
    if rec['kind'] == 'm1118':
        pts=[]
        with open(P1118) as fh:
            for line in fh:
                line=line.strip()
                if not line or line.startswith('#'): continue
                toks=line.split()
                assert len(toks)==6, line
                pts.append(tuple(int(t)%7 for t in toks))
        return pts
    return seed_io.load_points(rec)
def stats(rec):
    d=rec['d']; pts=load_points(rec); M=len(pts)
    audit=seed_io.independence_audit(pts,d)
    x=seed_io.indicator(pts,d); n=7**d; xh=seed_io.fourier(x); a=np.abs(xh); a2=a*a; tot=float(a2.sum())
    out,pm1,inB0=seed_io.coordinate_grids(d); zero=np.zeros((7,)*d,dtype=bool); zero[(0,)*d]=True
    npm=~zero; np2=float(a2[npm].sum())
    p=a2[npm]/np2
    H=float(-(p*np.log(p+1e-300)).sum())
    heavy=(out==1)&(a/M>=0.25)
    return {"name":rec['name'],"d":d,"M":M,"independent":audit['independent'],"adjacent_pairs":audit['adjacent_pairs'],
            "M_root":float(M**(1/d)),"M_over_theta_d":float(M/(seed_io.THETA**d)),
            "floor_theta_d":int(math.floor(seed_io.THETA**d)),
            "parseval_rel":float(abs(tot/(n*M)-1)),
            "max_nonprincipal_abs_xhat_over_M":float(a[npm].max()/M),
            "b1_mass_nonprincipal":float(a2[out==1].sum()/np2),
            "l4_nonprincipal":float((a2[npm]**2).sum()/M**4),
            "sixth_nonprincipal":float((a2[npm]**3).sum()/M**6),
            "spec_entropy_deficit":float((math.log(n-1)-H)/d),
            "heavy_b1_count":int(heavy.sum()),
            "heavy_b1_f7_rank":int(seed_io._f7_rank([tuple(int(c) for c in row) for row in np.argwhere(heavy)],d)),
            "size_entropy_deficit":float(math.log(7)-math.log(M)/d)}
if __name__=='__main__':
    res=[stats(r) for r in REC]
    print(json.dumps(res,indent=2))
