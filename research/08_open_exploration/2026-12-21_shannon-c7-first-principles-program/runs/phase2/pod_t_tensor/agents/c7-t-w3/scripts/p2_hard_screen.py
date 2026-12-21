#!/usr/bin/env python3
"""Screen w4 phase-2 hard sparse candidates (P3 escape_search_p3.json and 77-escape
escape77_milp.json): exact ranks, certified F_uniform intervals, coordinate D4
certificate, block-ansatz exact certificate (A=B), numeric D4 residual."""
import sys, os, json, time, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p2_lib as L
from p1_block_ansatz import PARTS, block_ansatz

HERE = Path(__file__).resolve().parent.parent
RUNS = HERE.parents[3]
W4 = RUNS / "phase2" / "pod_t_tensor" / "agents" / "c7-t-w4" / "outputs"
p3 = json.loads((W4 / "escape_search_p3.json").read_text())
e77 = json.loads((W4 / "escape77_milp.json").read_text())

def tensor_from_O(O, mask):
    T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for u in range(7):
        T[u][u][u] = Fraction(1)
    for (u,a,b) in O:
        if not mask[u][a][b]:
            raise ValueError(f"entry {(u,a,b)} outside mask")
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
                    elif T[u][a][b]!=0: ok=False; break
                if not ok: break
            if not ok: break
        if ok: return W
    return None

cands = []
# P3 records: all rank tuples; keep those not already covered? include all distinct
seen = set()
for i,r in enumerate(p3["rank_drop_records"]):
    key = tuple(sorted(map(tuple,r["O"])))
    if key in seen: continue
    seen.add(key)
    cands.append((f"P3rec{i}_rank{tuple(r['ranks_tuple'])}", r["O"], L.p3_mask(), "P3"))
# 77 supports without coord/block cert
for i,s in enumerate(e77["supports"]):
    if s.get("coord_cert") or s.get("block_cert_blocks") is not None: continue
    cands.append((f"E77_{i}_rank{tuple(s['ranks_tuple'])}_sz{s['size']}", s["O"], L.mask_77("S357") if False else None, "S357?"))

out = {"meta": {"agent":"c7-t-w3","phase":2,"source":str(W4),
                "note":"w4 77 supports are all embedded/permuted variants in one family; mask containment is checked against all families."},
       "candidates": {}}
for name, O, mask, kind in cands:
    # determine family mask containing O
    if kind == "S357?":
        mask = None
        for famm in ["S357","S367","S567"]:
            m = L.mask_77(famm)
            if all(m[int(u)][int(a)][int(b)] for (u,a,b) in O):
                mask = m; kind = famm; break
        if mask is None:
            raise RuntimeError("no family contains "+name)
    T = tensor_from_O(O, mask)
    rec = {"kind": kind, "support_size": sum(1 for u in range(7) for a in range(7) for b in range(7) if T[u][a][b]!=0),
           "offdiag": len(O)}
    t0 = time.time()
    ranks = L.flattening_ranks(T)
    rec["ranks_Q"] = ranks
    th = [Fraction(1,3)]*3
    up = L.power_product_bounds(ranks, th)[:2]
    pur = L.purity_bounds_S(T)
    lo, hi = L.certified_F_lower_from_purities(th, [p[0] for p in pur])
    rec["F_uniform_purity_lower"] = [float(lo), float(hi)]
    rec["F_uniform_upper"] = [float(up[0]), float(up[1])]
    W = coord_cert(T)
    rec["coord_D4_W"] = list(W) if W else None
    rec["exact_Q_ge_4"] = False
    rec["method"] = None
    if W is not None:
        rec["exact_Q_ge_4"] = True; rec["method"] = "coordinate"; rec["meta"] = {"W": list(W)}
    else:
        # block ansatz exact (slow); only try for smaller subset or all? do all but time.
        found = None
        for blocks in PARTS:
            maps = block_ansatz(T, blocks)
            if maps is not None:
                ok,_ = L.verify_D4_exact(T,*maps)
                if ok: found = (blocks, maps); break
        if found is not None:
            blocks, maps = found
            rec["exact_Q_ge_4"] = True; rec["method"] = "block_ansatz_A_eq_B"; rec["meta"] = {"blocks": blocks}
            rec["maps_rational"] = [[[str(x) for x in row] for row in M] for M in maps]
        else:
            rn, x = L.find_D4_numeric(T, restarts=3, seed=13, max_nfev=120)
            rec["D4_numeric_residual_3restarts"] = rn
            # if residual tiny try rational rounding
            if rn < 1e-9 and x is not None:
                ok2, maps2, D = L.try_rationalize_maps(x, T)
                rec["rational_round_success"] = bool(ok2)
            rec["status"] = "numeric-only"
    rec["seconds"] = round(time.time()-t0, 2)
    out["candidates"][name] = rec
    print(name, "kind",kind,"ranks",ranks,"coordW",W,"exactQ4",rec["exact_Q_ge_4"],rec["method"],
          "numres",rec.get("D4_numeric_residual_3restarts"),flush=True)
with open(HERE / "outputs" / "p2_hard_screen.json", "w") as f:
    json.dump(out, f, indent=1)
print("WROTE p2_hard_screen.json")
