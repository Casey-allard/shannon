#!/usr/bin/env python3
"""Phase-1 w3: exact/certified spectral bounds and D4-restriction screen on sparse P3
and the three 77-support sound families. Writes outputs/p1_scan.json."""
import sys, os, json, time, itertools, random
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from pathlib import Path
import numpy as np
import w3p1_lib as L

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "outputs"
OUT.mkdir(exist_ok=True)
PH0_W4 = HERE.parent.parent.parent.parent / "phase0" / "pod_t_tensor" / "agents" / "c7-t-w4" / "outputs"
PH0_LEAD = HERE.parent.parent.parent.parent / "phase0" / "pod_t_tensor" / "agents" / "c7-pod-t" / "outputs"

def frac_str(x):
    return str(x)

def tensor_mask(T):
    return {(u,a,b) for u in range(7) for a in range(7) for b in range(7) if T[u][a][b] != 0}

def offdiag_list(T):
    return [(u,a,b) for u in range(7) for a in range(7) for b in range(7)
            if not (u==a==b) and T[u][a][b] != 0]

cands = {}
cands["T_clique_K3_allones"] = (L.all_ones_clique(), "clique K3 support all-ones (49)")
cands["T_P3_allones"] = (L.all_ones_p3(), "P3-star support all-ones (63)")
for fam in ["S357","S367","S567"]:
    cands[f"T_77_{fam}_allones"] = (L.all_ones_77(fam), f"maximal sound 77-support family {fam} all-ones")

# phase-0 w4 rank-4 P3 tensor
p = PH0_W4 / "tensor_p3_rank4_Q4.json"
if p.exists():
    d = json.loads(p.read_text())
    T = [[[Fraction(0) for _ in range(7)] for _ in range(7)] for _ in range(7)]
    for (u,a,b), v in d["nonzero_entries"]:
        T[int(u)][int(a)][int(b)] = Fraction(str(v))
    cands["T_w4_rank4_P3"] = (T, "w4 P3 tensor with exact <4><=T and tensor rank 7 (14 entries)")

# phase-0 lead minimal O-support all-ones
p = PH0_LEAD / "minimal_hitting.json"
if p.exists():
    d = json.loads(p.read_text())
    T = L.sparse_tensor(L.p3_mask(), [tuple(t) for t in d.get("O", [])])
    cands["T_lead_minO_allones"] = (T, "diagonal + lead 20-entry minimal hitting set O")

# structured sparse candidates
p3mask = L.p3_mask()
m357 = L.mask_77("S357")
m367 = L.mask_77("S367")
m567 = L.mask_77("S567")

# all nonconstant triples of edge {0,1}
edge01 = [(u,a,b) for u in (0,1) for a in (0,1) for b in (0,1) if not (u==a==b)]
cands["T_sparse_edge01"] = (L.sparse_tensor(p3mask, edge01), "diagonal + 6 edge-{0,1} nonconstant triples")

# one triple per cycle edge: (i,i,i+1) for i=0..6
cyc = [(i,i,(i+1)%7) for i in range(7)]
cands["T_sparse_cycle7"] = (L.sparse_tensor(p3mask, cyc), "diagonal + 7 triples (i,i,i+1)")

# diagonal + all 14 P3 extra non-clique triples
extra14 = []
A = L.closed_adj_C7()
for u in range(7):
    for a in range(7):
        for b in range(7):
            if p3mask[u,a,b] and not L.clique_mask()[u,a,b]:
                extra14.append((u,a,b))
cands["T_sparse_p3_extra14"] = (L.sparse_tensor(p3mask, extra14), "diagonal + 14 P3 non-clique extra triples")

# random sparse supports inside P3 and each 77 family (fixed seed, reproducible)
rng = random.Random(20261221)
p3_off = [(u,a,b) for u in range(7) for a in range(7) for b in range(7) if p3mask[u,a,b] and not (u==a==b)]
for size in (8, 12, 16, 20):
    pos = sorted(rng.sample(p3_off, size))
    cands[f"T_sparse_random_P3_{size}"] = (L.sparse_tensor(p3mask, pos), f"diagonal + {size} random P3 off-diagonal triples (seed 20261221)")
for fam, m in [("S357",m357),("S367",m367),("S567",m567)]:
    off = [(u,a,b) for u in range(7) for a in range(7) for b in range(7) if m[u,a,b] and not (u==a==b)]
    pos = sorted(rng.sample(off, 20))
    cands[f"T_sparse_random_77_{fam}_20"] = (L.sparse_tensor(m, pos), f"diagonal + 20 random off-diagonal triples in {fam} (seed 20261221)")

# p3 clique-cover and rank4 variants
blocks=[(0,1),(2,3),(4,5),(6,)]
Tcov = L.cover_clique()
cands["T_cover"] = (Tcov, "4-clique cover direct sum = <4>")

# all C(7,4) subsets for coordinate-projection D4 certificate
subsets4 = list(itertools.combinations(range(7), 4))

def coord_D4_certificate(T):
    """Return a 4-subset W (as tuple) such that T restricted to W^3 is diagonal with
    nonzero diagonal. Then coordinate projection maps (rows e_w) give (A x B x C)T = D4
    after row scaling by nonzero diagonal entries. Exact 0/1-plus-diagonal certificate."""
    for W in subsets4:
        ok = True
        for i, u in enumerate(W):
            for j, a in enumerate(W):
                for k, b in enumerate(W):
                    if i == j == k:
                        if T[u][a][b] == 0:
                            ok = False; break
                    else:
                        if T[u][a][b] != 0:
                            ok = False; break
                if not ok: break
            if not ok: break
        if ok:
            return W
    return None

results = {"meta": {"agent":"c7-t-w3","phase":1,"date":"2026-12-21",
                     "window":[3.2588407547461085,3.3176672073940954],"H_f_C7":3.5},
           "candidates": {}}
t0 = time.time()
for name, (T, desc) in cands.items():
    rec = {"description": desc}
    tt = time.time()
    ranks = L.flattening_ranks(T)
    rec["flattening_ranks_Q"] = ranks
    rec["support_size"] = sum(1 for u in range(7) for a in range(7) for b in range(7) if T[u][a][b] != 0)
    rec["offdiag_count"] = len(offdiag_list(T))
    # determine which of the known sound masks contain support
    supp = tensor_mask(T)
    contains = {}
    for nm, m in [("K3", L.clique_mask()), ("P3", p3mask), ("S357", m357), ("S367", m367), ("S567", m567)]:
        contains[nm] = all(m[u,a,b] for (u,a,b) in supp)
    rec["contained_in_sound_mask"] = contains
    # certified F bounds at uniform theta via exact ranks + exact rational purity lower bound
    th = [Fraction(1,3)]*3
    up = L.power_product_bounds(ranks, th)[:2]
    pur = L.purity_bounds_S(T)
    lo, hi = L.certified_F_lower_from_purities(th, [p[0] for p in pur])
    rec["F_uniform_purity_lower_certified"] = [float(lo), float(hi)]
    rec["F_uniform_flattening_upper_certified"] = [float(up[0]), float(up[1])]
    rec["purities"] = [str(p[0]) for p in pur]
    # coordinate-projection D4 certificate
    W = coord_D4_certificate(T)
    rec["coord_D4_certificate_W"] = list(W) if W is not None else None
    # numeric D4 residual if no coordinate certificate
    if W is None:
        rn, x = L.find_D4_numeric(T, restarts=3, seed=7, max_nfev=150)
        rec["D4_numeric_best_residual"] = rn
        if rn < 1e-10 and x is not None:
            ok, maps, D = L.try_rationalize_maps(x, T)
            rec["D4_rational_round_success"] = bool(ok)
            rec["D4_rational_round_den"] = D
    else:
        # verify the 0/1 projection exact gives diagonal D4 (scaled)
        # maps rows are e_w scaled by 1/T[w,w,w]; diagonal=T[w,w,w]*(1/T[w,w,w])^3=1/T^2; we can instead scale one mode.
        rec["D4_numeric_best_residual"] = 0.0
        rec["D4_exact_coordinate_proof"] = True
    rec["seconds"] = round(time.time()-tt, 2)
    results["candidates"][name] = rec
    print(name, "ranks", ranks, "offdiag", rec["offdiag_count"], "coordW", W,
          "numres", rec.get("D4_numeric_best_residual"), flush=True)

results["elapsed_s"] = round(time.time()-t0, 2)
with open(OUT/"p1_scan.json", "w") as f:
    json.dump(results, f, indent=1)
print("WROTE", OUT/"p1_scan.json", "elapsed", results["elapsed_s"])
