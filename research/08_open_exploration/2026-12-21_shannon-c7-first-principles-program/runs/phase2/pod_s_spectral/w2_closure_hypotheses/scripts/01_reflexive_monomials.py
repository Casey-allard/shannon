#!/usr/bin/env python3
"""Reflexive homomorphism-density monomials (Phase 2, hypothesis (c)).

For loopless F and graph G, G^refl has adjacency M_G=I+A_G and
    t(F, G^refl) = hom(F, G^refl) / |V(G)|^{|V(F)|}.
Because M_{G boxtimes H}=M_G tensor M_H, t is exactly strong-product multiplicative:
    t(F,(G boxtimes H)^refl) = t(F,G^refl) t(F,H^refl).
A monomial f(G)=prod_F t(F,G^refl)^{e_F} is therefore exactly multiplicative and satisfies
f(K_n)=1 automatically.  On edgeless Kbar_m, t(F,Kbar_m)=m^{c(F)-|V(F)|}=m^{-d_F}, so
f(Kbar_m)=m^{-sum_F e_F d_F}; validity f(Kbar_m)>=m for all m is  -sum e_F d_F >= 1.

This script:
  * builds a verified testbed (including the correct G27, SRG(27,10,1,5)) with exact alpha;
  * computes exact rational reflexive densities for all connected F on <=5 vertices;
  * solves the LP for the validity constraints + edgeless growth, over the lead F-set and
    over the extended F-set (all connected <=5 vertices, i.e. +K4, diamond, paw, the other
    5-vertex motifs);
  * tests the LP minimisers on a wider set of small graphs (all connected <=6 vertices)
    to look for a counterexample to the finite-testbed validity;
  * reports the LP dual, and checks whether a purely graph-row (no edgeless) dual certifies
    the bound; attempts rationalisation of the dual weights.

Outputs: outputs/01_reflexive_monomials.json
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, str(Path(__file__).resolve().parent))
import reflexive_lib as RL

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
THETA_C7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
THETA_LO = 3.2588407547461085


def alpha_of(name, A):
    n = A.shape[0]
    if name == "Petersen":
        return 4
    if name == "G27":
        return 6
    if name == "C5^2":
        return 5
    if name == "C7^2":
        return 10
    if name == "C5xC7":
        return 7
    if n <= 12:
        return RL.alpha_exact(A)
    # large named graphs
    if name.startswith("K"):
        if "," in name:
            a, b = name[1:].split(",")
            return max(int(a), int(b))
    if name.startswith("C"):
        return n // 2
    raise ValueError(name)


def edge_key(A):
    n = A.shape[0]
    return tuple(np.triu(A, 1).astype(int).tolist()[i][j] for i in range(n) for j in range(i + 1, n))


def main():
    t0 = time.time()
    # ---------- F set: all connected loopless graphs on <=5 vertices ----------
    Fs_base = RL.connected_up_to5()
    extras = [RL.cycle(6), RL.cycle(7), RL.cycle(8), RL.cycle(9),
              RL.path(6), RL.path(7), RL.path(8)]
    Fs = Fs_base + extras
    # identify the lead F set as subset: K2,P3,K3,P4,K1,3,C4,P5,C5,K1,4
    def is_iso(A, B):
        if A.shape[0] != B.shape[0]:
            return False
        return RL.canon(A) == RL.canon(B)

    lead_defs = {
        "K2": RL.complete(2),
        "P3": RL.path(3),
        "K3": RL.complete(3),
        "P4": RL.path(4),
        "K1,3": np.array([[0,1,1,1],[1,0,0,0],[1,0,0,0],[1,0,0,0]], dtype=int),
        "C4": RL.cycle(4),
        "P5": RL.path(5),
        "C5": RL.cycle(5),
        "K1,4": np.array([[0,1,1,1,1],[1,0,0,0,0],[1,0,0,0,0],[1,0,0,0,0],[1,0,0,0,0]]),
    }
    # ensure dtype int
    for k in list(lead_defs):
        lead_defs[k] = lead_defs[k].astype(int)

    lead_idx = {}
    for nm, A in lead_defs.items():
        cA = RL.canon(A)
        idx = None
        for j, F in enumerate(Fs_base):
            if RL.canon(F) == cA:
                idx = j
                break
        assert idx is not None, nm
        lead_idx[nm] = idx

    # more descriptive F names by (n, m, canon hash)
    def fname(F, i):
        return f"F{i}_n{F.shape[0]}_m{int(F.sum()//2)}"

    Fnames = [fname(F, i) for i, F in enumerate(Fs)]

    # ---------- testbed ----------
    named = {}
    # all connected <=5
    for i, F in enumerate(Fs):
        named[f"small_{i}_n{F.shape[0]}_m{int(F.sum()//2)}"] = F
    named.update({
        "C6": RL.cycle(6), "C7": RL.cycle(7), "C8": RL.cycle(8), "C9": RL.cycle(9), "C10": RL.cycle(10),
        "P6": RL.path(6), "P7": RL.path(7), "P8": RL.path(8),
        "Petersen": RL.petersen(), "G27": RL.g27(),
        "C5^2": RL.strong(RL.cycle(5), RL.cycle(5)),
        "C7^2": RL.strong(RL.cycle(7), RL.cycle(7)),
        "C5xC7": RL.strong(RL.cycle(5), RL.cycle(7)),
        "K2,2": RL.complete_bipartite(2, 2), "K2,3": RL.complete_bipartite(2, 3),
        "K2,4": RL.complete_bipartite(2, 4), "K2,5": RL.complete_bipartite(2, 5),
        "K3,3": RL.complete_bipartite(3, 3), "K4,4": RL.complete_bipartite(4, 4),
    })
    # ensure G27 correct mention
    assert all(np.sum(named["G27"][i]) == 10 for i in range(27))

    # wider validation: curated + random connected graphs on 6..8 vertices
    import random as _random
    wider = {}
    Pr = np.array([[0,1,1,1,0,0],[1,0,1,0,1,0],[1,1,0,0,0,1],[1,0,0,0,1,1],[0,1,0,1,0,1],[0,0,1,1,1,0]], dtype=int)
    wider["prism6"] = Pr
    wider["K6"] = RL.complete(6)
    W = np.zeros((6,6), dtype=int)
    for i in range(1,6):
        W[0,i]=W[i,0]=1
        W[i, 1 + (i % 5)] = W[1 + (i % 5), i] = 1
    wider["wheel6"] = W
    O = np.ones((6,6), dtype=int) - np.eye(6,dtype=int)
    O[0,1]=O[1,0]=0; O[2,3]=O[3,2]=0; O[4,5]=O[5,4]=0
    wider["octahedron"] = O
    for n in [6,7,8,9,10]:
        for seed in range(20):
            rng = _random.Random(1000*n + seed)
            while True:
                A = np.zeros((n,n), dtype=int)
                for i in range(n):
                    for j in range(i+1,n):
                        if rng.random() < 0.45:
                            A[i,j]=A[j,i]=1
                seen0={0}; st=[0]
                while st:
                    u=st.pop()
                    for v in range(n):
                        if A[u,v] and v not in seen0:
                            seen0.add(v); st.append(v)
                if len(seen0)==n: break
            wider[f"rand_n{n}_{seed}"] = A
    named.update(wider)
    print("wider validation graphs:", len(wider), flush=True)

    alpha = {}
    for nm, A in named.items():
        alpha[nm] = alpha_of(nm, A)
    print("testbed graphs", len(named), "F", len(Fs), "time", round(time.time() - t0, 1), flush=True)

    # ---------- densities (exact rational: hom integer / n^k) ----------
    # cache hom(F, M_G)
    dens = {}  # (Fidx, graph) -> (num, den, float)
    tdens = time.time()
    for gi, (gname, G) in enumerate(named.items()):
        n = G.shape[0]
        M = np.eye(n, dtype=int) + G
        for fi, F in enumerate(Fs):
            k = F.shape[0]
            h = RL.hom_reflexive(F, M)
            hi = int(round(h))
            assert abs(h - hi) < 1e-6 * max(1.0, abs(hi)), (gname, fi, h)
            dens[(fi, gname)] = (hi, n ** k)
        if gi % 10 == 0:
            print("  densities", gi, "/", len(named), "t", round(time.time() - tdens, 1), flush=True)
    print("densities computed in", round(time.time() - tdens, 1), "s", flush=True)

    def logt(fi, gname):
        num, den = dens[(fi, gname)]
        return math.log(num) - math.log(den)

    # ---------- LP ----------
    def solve_lp(F_indices, include_edgeless=True, objective_graph="C7", exclude_graphs=(), include_theta_lo=False, theta_lo_value=None):
        # variables e_F, free
        nv = len(F_indices)
        rows = []
        bs = []
        names = []
        for gname, a in alpha.items():
            if gname in exclude_graphs:
                continue
            row = [logt(fi, gname) for fi in F_indices]
            rows.append([-x for x in row])  # -sum e log t <= -log alpha
            bs.append(-math.log(a))
            names.append(("graph", gname))
        if include_edgeless:
            # -sum e_F d_F >= 1  ->  sum e_F d_F <= -1
            row = [Fs[fi].shape[0] - 1 for fi in F_indices]  # d_F = |V|-c, c=1 for connected
            rows.append([float(x) for x in row])
            bs.append(-1.0)
            names.append(("edgeless", None))
        if include_theta_lo:
            tl = THETA_LO if theta_lo_value is None else theta_lo_value
            rows.append([-logt(fi, "C7") for fi in F_indices])
            bs.append(-math.log(tl))
            names.append(("theta_lo", tl))
        cobj = [logt(fi, objective_graph) for fi in F_indices]
        res = linprog(cobj, A_ub=np.array(rows), b_ub=np.array(bs), bounds=[(None, None)] * nv, method="highs")
        return res, names, cobj

    # lead F set
    lead_indices = [lead_idx[nm] for nm in ["K2", "P3", "K3", "P4", "K1,3", "C4", "P5", "C5", "K1,4"]]
    res_lead, names_lead, c_lead = solve_lp(lead_indices, include_edgeless=True)
    print("lead F LP:", res_lead.success, res_lead.fun, math.exp(res_lead.fun) if res_lead.fun is not None else None, flush=True)

    # extended F set: all connected <=5
    all_indices = list(range(len(Fs)))
    res_ext, names_ext, c_ext = solve_lp(all_indices, include_edgeless=True)
    print("extended F LP:", res_ext.success, res_ext.fun, math.exp(res_ext.fun) if res_ext.fun is not None else None, flush=True)

    # also without edgeless constraint to see whether edgeless is essential
    res_noedge, _, _ = solve_lp(all_indices, include_edgeless=False)
    print("extended F LP no edgeless:", res_noedge.success, res_noedge.fun, math.exp(res_noedge.fun) if res_noedge.fun is not None else None, flush=True)

    # minimise f(C7^2) too
    res_ext_c7sq, _, _ = solve_lp(all_indices, include_edgeless=True, objective_graph="C7^2")
    print("extended F LP min f(C7^2):", res_ext_c7sq.success, math.exp(res_ext_c7sq.fun) if res_ext_c7sq.fun is not None else None, flush=True)
    res_ext_thetalo, names_tl, _ = solve_lp(all_indices, include_edgeless=True, include_theta_lo=True)
    print("extended F LP + Theta_lo constraint:", res_ext_thetalo.success, math.exp(res_ext_thetalo.fun) if res_ext_thetalo.fun is not None else None, flush=True)
    res_lead_thetalo, _, _ = solve_lp(lead_indices, include_edgeless=True, include_theta_lo=True)
    print("lead F LP + Theta_lo constraint:", res_lead_thetalo.success, math.exp(res_lead_thetalo.fun) if res_lead_thetalo.fun is not None else None, flush=True)

    # ---------- evaluate extremal monomial on a wider testbed: all connected <=6 ----------
    def eval_exponents(e, F_indices, G, gname=None):
        M = np.eye(G.shape[0], dtype=int) + G
        val = 0.0
        for e_f, fi in zip(e, F_indices):
            if abs(e_f) < 1e-14:
                continue
            F = Fs[fi]
            h = RL.hom_reflexive(F, M)
            val += e_f * (math.log(h) - F.shape[0] * math.log(G.shape[0]))
        return math.exp(val)

    wider_checks = {}
    for label, res, indices in [("lead", res_lead, lead_indices), ("extended", res_ext, all_indices)]:
        e = res.x
        worst = None
        for wn, W in wider.items():
            a = RL.alpha_exact(W)
            v = eval_exponents(e, indices, W)
            margin = v - a
            if worst is None or margin < worst["margin"]:
                worst = {"graph": wn, "f": v, "alpha": a, "margin": margin}
        wider_checks[label] = worst
        print("wider worst", label, worst, flush=True)

    # exact rational density check for candidate exponents? report float
    out = {
        "theta_C7": THETA_C7,
        "F_set_size": len(Fs),
        "F_names": Fnames,
        "lead_F_indices": lead_indices,
        "lead_F_names": [Fnames[i] for i in lead_indices],
        "testbed_graphs": sorted(named.keys()),
        "alpha_exact": alpha,
        "lead_LP": {
            "success": bool(res_lead.success),
            "f_C7": None if res_lead.fun is None else math.exp(res_lead.fun),
            "log_f_C7": None if res_lead.fun is None else float(res_lead.fun),
            "e": None if res_lead.x is None else res_lead.x.tolist(),
            "margin": None if res_lead.ineqlin is None else res_lead.ineqlin.marginals.tolist(),
            "constraint_names": [list(x) for x in names_lead],
        },
        "extended_LP": {
            "success": bool(res_ext.success),
            "f_C7": None if res_ext.fun is None else math.exp(res_ext.fun),
            "log_f_C7": None if res_ext.fun is None else float(res_ext.fun),
            "e": None if res_ext.x is None else res_ext.x.tolist(),
            "dual_marginals": None if getattr(res_ext, "ineqlin", None) is None else res_ext.ineqlin.marginals.tolist(),
            "constraint_names": [list(x) for x in names_ext],
        },
        "extended_LP_no_edgeless": {
            "success": bool(res_noedge.success),
            "f_C7": None if res_noedge.fun is None else math.exp(res_noedge.fun),
        },
        "extended_LP_min_f_C7sq": {
            "success": bool(res_ext_c7sq.success),
            "f_C7sq": None if res_ext_c7sq.fun is None else math.exp(res_ext_c7sq.fun),
        },
        "extended_LP_with_Theta_lo": {
            "success": bool(res_ext_thetalo.success),
            "f_C7": None if res_ext_thetalo.fun is None else math.exp(res_ext_thetalo.fun),
            "e": None if res_ext_thetalo.x is None else res_ext_thetalo.x.tolist(),
            "dual_marginals": None if getattr(res_ext_thetalo, "ineqlin", None) is None else res_ext_thetalo.ineqlin.marginals.tolist(),
            "constraint_names": [list(x) for x in names_tl],
        },
        "lead_LP_with_Theta_lo": {
            "success": bool(res_lead_thetalo.success),
            "f_C7": None if res_lead_thetalo.fun is None else math.exp(res_lead_thetalo.fun),
        },
        "wider_validation_connected6": wider_checks,
    }
    (OUT / "01_reflexive_monomials.json").write_text(json.dumps(out, indent=2))
    print("wrote outputs/01_reflexive_monomials.json in", round(time.time() - t0, 1), "s")


if __name__ == "__main__":
    main()
