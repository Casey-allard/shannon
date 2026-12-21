#!/usr/bin/env python3
"""Extend exact D4 / spectral bounds to w2/w4 sparse 77-family escape candidates:
O34_allones and O20_extraheavy_allones for families 357/367/567 (from w2 phase1_invariants.json)."""
import sys, os, json, time, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p1_lib as L
from p1_block_ansatz import PARTS, block_ansatz

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"
W2 = HERE.parent / "c7-t-w2" / "outputs" / "phase1_invariants.json"
inv = json.loads(W2.read_text())
families = {"357": "S357", "367": "S367", "567": "S567"}

def build(entries, fam):
    mask = L.mask_77(fam)
    T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7):
        T[u][u][u] = Fraction(1)
    for (u,a,b) in entries:
        if not mask[u][a][b]:
            raise ValueError(f"entry {(u,a,b)} not in {fam}")
        T[u][a][b] = Fraction(1)
    return T

def coord_cert(T):
    for W in itertools.combinations(range(7), 4):
        ok = True
        for i,u in enumerate(W):
            for j,a in enumerate(W):
                for k,b in enumerate(W):
                    if i==j==k:
                        if T[u][a][b]==0: ok=False; break
                    elif T[u][a][b]!=0:
                        ok=False; break
                if not ok: break
            if not ok: break
        if ok: return W
    return None

cands = {}
for fam in ["357","367","567"]:
    for key,label in [("O34","O34_allones"),("O20_extraheavy","O20_extraheavy_allones")]:
        entries = [tuple(t) for t in inv[fam][key]]
        cands[f"T_{label}_{fam}"] = (build(entries, families[fam]), f"w2/w4 {label} in family {fam}")

out = {"meta": {"agent":"c7-t-w3","phase":1,"source":str(W2)},
       "candidates": {}}
t0=time.time()
for name,(T,desc) in cands.items():
    t=time.time()
    ranks = L.flattening_ranks(T)
    th = [Fraction(1,3)]*3
    up = L.power_product_bounds(ranks, th)[:2]
    pur = L.purity_bounds_S(T)
    lo, hi = L.certified_F_lower_from_purities(th, [p[0] for p in pur])
    W = coord_cert(T)
    rec = {"description": desc, "ranks_Q": ranks, "support_size": sum(1 for u in range(7) for a in range(7) for b in range(7) if T[u][a][b]!=0),
           "F_uniform_purity_lower": [float(lo),float(hi)], "F_uniform_upper": [float(up[0]),float(up[1])],
           "coord_D4_W": list(W) if W else None}
    maps_found = None
    if W is not None:
        As=[];Bs=[];Cs=[]
        for w in W:
            d=T[w][w][w]
            As.append([Fraction(1)/d if u==w else Fraction(0) for u in range(7)])
            Bs.append([Fraction(1) if u==w else Fraction(0) for u in range(7)])
            Cs.append([Fraction(1) if u==w else Fraction(0) for u in range(7)])
        maps_found=("coordinate_projection",{"W":list(W)},(As,Bs,Cs))
    else:
        rn,x = L.find_D4_numeric(T,restarts=3,seed=11,max_nfev=150)
        rec["D4_numeric_residual"]=rn
        for blocks in PARTS:
            maps = block_ansatz(T, blocks)
            if maps is not None:
                ok,_ = L.verify_D4_exact(T,*maps)
                if ok:
                    maps_found=("block_ansatz_A_eq_B",{"blocks":blocks},maps); break
    if maps_found:
        method,meta,maps = maps_found
        ok,_ = L.verify_D4_exact(T,*maps)
        rec["exact_D4_certificate"]={"method":method,"meta":meta,"verified":bool(ok),
             "maps_rational":[[[str(x) for x in row] for row in M] for M in maps]}
        rec["plain_Q_ge_4_exact"]=True
    else:
        rec["exact_D4_certificate"]=None; rec["plain_Q_ge_4_exact"]=False
        rec["status"]="numeric-only"
    rec["seconds"]=round(time.time()-t,2)
    out["candidates"][name]=rec
    print(name,"ranks",ranks,"support",rec["support_size"],"coordW",W,"exactQ>=4",rec["plain_Q_ge_4_exact"],
          "method",rec["exact_D4_certificate"]["method"] if rec["exact_D4_certificate"] else "NUMERIC", "res",rec.get("D4_numeric_residual"),flush=True)
out["elapsed_s"]=round(time.time()-t0,2)
with open(OUT/"p1_extend77.json","w") as f: json.dump(out,f,indent=1)
print("WROTE p1_extend77.json elapsed",out["elapsed_s"])
