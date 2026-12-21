#!/usr/bin/env python3
"""Phase 10: multi-start projected-gradient global-minimizer search for
m_n(s)=min_{p in Delta} p^T W_s^{tensor n} p, and entropy-gap / collision tests
for n=1..5, s in [u1,0.6].

All numerics are float64 projected-gradient candidates (not certified global
except where matched to prior exact results); any violation of
H>=17/16 L, c>0, qx<=m^{1/16}, norm2<=m^{17/16} would be reported.
"""
import json
import math
import os
import sys
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from fast_entropy import (U1, THETA, W1, A, energy, apply_W, project_simplex,
                          entropy, features)

# campaign root
CAMPAIGN = None
for q in HERE.parents:
    if (q / "runs").is_dir() and (q / "runs" / "phase8").is_dir():
        CAMPAIGN = q
        break
assert CAMPAIGN is not None
PH8 = CAMPAIGN / "runs/phase8/pod_e_entropy/members/c7-e-w1"
sys.path.insert(0, str(PH8 / "scripts"))
import entropy_lib as EL  # noqa: E402


def dirichlet_seed(rng, dim, alpha):
    v = rng.gamma(alpha, 1.0, size=dim)
    return v / v.sum()


def load_seed_bank():
    with open(PH8 / "outputs/n2_minimizers.json") as f:
        n2 = json.load(f)
    p2u1 = np.array([o for o in n2 if abs(o["s"] - U1) < 1e-9][0]["p"])
    p2s6 = np.array([o for o in n2 if abs(o["s"] - 0.6) < 1e-9][0]["p"])
    # p1 at u1 from phase8 table
    den = 5 - U1 - U1 * U1
    pb = np.zeros(7)
    pb[0] = 1 / den
    pb[1] = (1 - U1) / den
    pb[2] = (1 - U1) / den
    pb[3] = 1 / den
    pb[5] = (1 + U1 - U1 * U1) / den
    p1u1 = np.roll(pb, 1)
    assert abs(p1u1.sum() - 1) < 1e-12
    # hyperplane H uniform on x0+2x1+3x2=0
    pH = np.zeros(343)
    idx = 0
    for x0 in range(7):
        for x1 in range(7):
            for x2 in range(7):
                if (x0 + 2 * x1 + 3 * x2) % 7 == 0:
                    pH[idx] = 1 / 49
                idx += 1
    pstar = EL.pstar_numpy()
    # S62, S65 supports at s=.6 from entropy_gap_table.py
    S62 = [3,18,20,29,30,34,38,39,43,48,54,57,59,64,67,73,74,98,108,117,118,127,131,132,137,139,140,142,143,152,162,171,176,178,193,194,196,205,207,214,216,218,229,231,240,258,266,268,275,276,278,280,290,292,295,300,302,305,307,310,319,337]
    S65 = [10,20,22,23,29,30,34,39,43,45,48,54,57,59,61,64,73,74,79,98,108,117,118,127,131,132,137,139,140,142,152,162,171,172,176,178,193,194,196,205,207,214,216,227,229,231,240,258,266,268,275,276,278,280,281,283,290,292,300,301,302,304,306,319,337]

    def solve_support3(S):
        W = EL.tensor_W(0.6, 3)
        k = len(S)
        M = np.zeros((k + 1, k + 1))
        b = np.zeros(k + 1)
        M[:k, :k] = W[np.ix_(S, S)]
        M[:k, k] = -1
        M[k, :k] = 1
        b[k] = 1
        sol = np.linalg.solve(M, b)
        p = np.zeros(343)
        p[S] = sol[:k]
        return p
    pS62 = solve_support3(S62)
    pS65 = solve_support3(S65)
    return dict(p1=p1u1, p2u1=p2u1, p2s6=p2s6, pH=pH, pstar=pstar,
                pS62=pS62, pS65=pS65)


def seeds_for(n, s, bank, rng, n_random):
    seeds = []
    u = np.ones(7 ** n) / (7 ** n)
    seeds.append(("uniform", u))
    if n == 1:
        seeds += [("p1u1", bank["p1"]),
                  ("p1u1_shift", np.roll(bank["p1"], 3))]
    elif n == 2:
        seeds += [("p2u1", bank["p2u1"]), ("p2s6", bank["p2s6"]),
                  ("p1xp1", np.kron(bank["p1"], bank["p1"]))]
    elif n == 3:
        seeds += [("pH", bank["pH"]), ("pstar", bank["pstar"]),
                  ("S62", bank["pS62"]), ("S65", bank["pS65"]),
                  ("p1xp2", np.kron(bank["p1"], bank["p2u1"])),
                  ("p2xp1", np.kron(bank["p2u1"], bank["p1"])),
                  ("p1^3", np.kron(np.kron(bank["p1"], bank["p1"]), bank["p1"]))]
    elif n == 4:
        seeds += [("p2s6xp2s6", np.kron(bank["p2s6"], bank["p2s6"])),
                  ("p2u1xp2u1", np.kron(bank["p2u1"], bank["p2u1"])),
                  ("pHxp1", np.kron(bank["pH"], bank["p1"])),
                  ("p1xpH", np.kron(bank["p1"], bank["pH"])),
                  ("p1^4", np.kron(np.kron(bank["p1"], bank["p1"]),
                                    np.kron(bank["p1"], bank["p1"])))]
    elif n == 5:
        seeds += [("p2s6xpH", np.kron(bank["p2s6"], bank["pH"])),
                  ("pHxp2s6", np.kron(bank["pH"], bank["p2s6"])),
                  ("p2u1xpH", np.kron(bank["p2u1"], bank["pH"])),
                  ("p1^5", np.kron(np.kron(np.kron(np.kron(bank["p1"], bank["p1"]), bank["p1"]), bank["p1"]), bank["p1"]))]
    seen = set()
    out = []
    for tag, p in seeds:
        p = np.maximum(np.asarray(p, float), 0)
        p = p / p.sum()
        out.append((tag, p))
    for t in range(n_random):
        alpha = rng.choice([0.05, 0.2, 0.5, 1.0, 3.0])
        out.append((f"rand{t}_a{alpha}", dirichlet_seed(rng, 7 ** n, alpha)))
    return out


def fista(seed, s, n, maxiter, tol=1e-13):
    p = project_simplex(seed)
    f = energy(p, s, n)
    y = p.copy()
    t = 1.0
    Lf = 2.0 * (1.0 + 2.0 * s) ** n * 1.01
    step = 1.0 / Lf
    for k in range(maxiter):
        gy = apply_W(y, s, n).ravel()
        pn = project_simplex(y - step * gy)
        fn = float(pn @ apply_W(pn, s, n)) if False else energy(pn, s, n)
        if fn > f + 1e-18:
            y = p.copy()
            t = 1.0
            pn = project_simplex(p - step * apply_W(p, s, n).ravel())
            fn = energy(pn, s, n)
            if fn > f:
                break
        tn = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t * t))
        y = project_simplex(pn + ((t - 1.0) / tn) * (pn - p))
        t = tn
        if abs(f - fn) <= tol * max(1.0, abs(f)) and k > 200:
            p, f = pn, fn
            break
        p, f = pn, fn
    return p, f


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else str(HERE.parent / "outputs" / "phase10_search.json")
    rng = np.random.default_rng(20261225)
    bank = load_seed_bank()
    s_vals = [U1, 0.56, 0.57, 0.58, 0.59, 0.6]
    configs = []
    for n in [1, 2, 3]:
        for s in s_vals:
            configs.append((n, s, 18 if n < 3 else 14, 1800 if n < 3 else 1400))
    for n, s in [(4, U1), (4, 0.56), (4, 0.58), (4, 0.60)]:
        configs.append((n, s, 10, 900))
    for n, s in [(5, U1), (5, 0.57), (5, 0.60)]:
        configs.append((n, s, 6, 500))
    res = {"U1": U1, "THETA": THETA, "configs": []}
    overall_viol = []
    for n, s, nrand, maxiter in configs:
        seeds = seeds_for(n, s, bank, rng, nrand)
        best = (np.inf, None, None)
        min_c = (np.inf, None)
        min_gap17 = (np.inf, None)
        max_qx_ratio = (0.0, None)
        max_norm_ratio = (0.0, None)
        product_best = (np.inf, None)
        n_kkt_like = 0
        local_summary = []
        for tag, p0 in seeds:
            p, f = fista(p0, s, n, maxiter)
            ft = features(p, s, n, m=f)
            if f < best[0]:
                best = (f, p.copy(), tag)
            # only record candidates close to KKT/local? record all but violations flagged separately
            if ft["c"] < min_c[0]:
                min_c = (ft["c"], tag)
            if ft["gap17"] < min_gap17[0]:
                min_gap17 = (ft["gap17"], tag)
            if ft["qx_over_m116"] > max_qx_ratio[0]:
                max_qx_ratio = (ft["qx_over_m116"], tag)
            if ft["norm2_over_m1716"] > max_norm_ratio[0]:
                max_norm_ratio = (ft["norm2_over_m1716"], tag)
            if "p1^" in tag or "p1xp1" in tag or "p1^3" in tag or "p1^4" in tag or "p1^5" in tag:
                if f < product_best[0]:
                    product_best = (f, tag)
            if ft["entropy_gap_violation"] or ft["collision_violation"] or ft["c"] <= 0:
                overall_viol.append(dict(n=n, s=float(s), tag=tag, **ft))
        m, pb, tagb = best
        ftb = features(pb, s, n, m=m)
        # actual metrics using best global m
        qx_glob = float((pb @ pb) / m)
        H2glob = float(-math.log(pb @ pb))
        row = dict(n=n, s=float(s), m_best=float(m), best_seed=tagb,
                   L_best=ftb["L"], H=ftb["H"], H2=ftb["H2"], q_x=ftb["qx"],
                   E_a=ftb["E"], Lambda=ftb["Lambda"], I_q=ftb["Iq"],
                   c=ftb["c"], gap17=ftb["gap17"], gap23=ftb["gap23"],
                   H2_minus_17_16L=float(H2glob - 17.0 / 16.0 * ftb["L"]),
                   qx_over_m116=ftb["qx_over_m116"],
                   norm2_over_m1716=ftb["norm2_over_m1716"],
                   min_c_seed=float(min_c[0]), min_c_tag=min_c[1],
                   min_gap17_seed=float(min_gap17[0]), min_gap17_tag=min_gap17[1],
                   max_qx_ratio_seed=float(max_qx_ratio[0]),
                   max_norm_ratio_seed=float(max_norm_ratio[0]),
                   product_seed_best_m=float(product_best[0]) if product_best[1] else None,
                   product_seed_best_tag=product_best[1],
                   correlated_beats_product=bool(product_best[1] is not None and m < product_best[0] - 1e-12),
                   n_seeds=len(seeds))
        # product-only best among product tensor seeds may be in random/hyperplane; record all
        res["configs"].append(row)
        print(f"n={n} s={s:.6f}: m_best={m:.10f} seed={tagb} c={ftb['c']:.6f} "
              f"gap17={ftb['gap17']:.6f} qx_ratio={ftb['qx_over_m116']:.5f} "
              f"min_c_all={min_c[0]:.6f} min_gap17_all={min_gap17[0]:.6f} "
              f"viol={ftb['entropy_gap_violation'] or ftb['collision_violation']}", flush=True)
    res["overall_violations"] = overall_viol
    res["any_violation"] = len(overall_viol) > 0
    with open(out_path, "w") as f:
        json.dump(res, f, indent=1)
    print("violations:", len(overall_viol))
    print("DONE ->", out_path)


if __name__ == "__main__":
    main()
