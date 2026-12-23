#!/usr/bin/env python3
"""Part A — Mandatory Exact Null-Separation Test on:
  - C_5^2 (k = 1, 2, 3, alpha = 5 = vartheta^2)
  - C_5^3 (k = 2, 3, alpha = 10 < 5^{3/2} = 11.1803)
  - C_5^4 LINEAR optimal 25-IS (ALL 25 1-subsets, ALL 300 2-subsets by orbit,
    canonical & sampled k = 3, 4)
  - C_5^4 NONLINEAR KEYED-FLAT 25-IS c5_nonlinear_keyed_flat_4d() (ALL 25
    1-subsets, ALL 300 2-subsets by orbit, canonical & sampled k = 3, 4)

For any S subset I of an optimal 25-IS I of C_5^4, I \\ S is an independent set
of size 25 - k in H_S = C_5^4 \\ N[S], so 25 - k <= vartheta'(H_S) <= vartheta(H_S).
Thus a verified Lovasz dual UB = 25 - k (with Y = 0!) proves BOTH
vartheta(H_S) = vartheta'(H_S) = 25 - k (drop = 0.0, sch_gap = 0.0) simultaneously!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from collections import Counter

import numpy as np
from scipy.optimize import minimize

DIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.normpath(os.path.join(DIR, "..", "..", "..", "..", ".."))
sys.path.insert(0, DIR)
sys.path.insert(0, os.path.join(REPO, "scripts"))

from calibration_suite import c5_nonlinear_keyed_flat_4d
from sym_general import (
    Exact2StepTransform,
    canon_u,
    dist_cn,
    is_adj_cn,
    solve_clarabel_full_graph,
    solve_clarabel_raw_2step,
    solve_lse_dual,
    vartheta_cn,
)


def make_hs_verts(n: int, d: int, S: list[tuple[int, ...]]) -> list[tuple[int, ...]]:
    verts = []
    for pt in itertools.product(range(n), repeat=d):
        if any(max(dist_cn(pt[k], a[k], n) for k in range(d)) <= 1 for a in S):
            continue
        verts.append(pt)
    return verts


def solve_full_lse_theta(n: int, d: int, S: list[tuple[int, ...]], target: float) -> dict:
    """Fast unreduced LSE L-BFGS-B Lovasz dual UB for C_5^4 \\ N[S] (|V| <= 544)."""
    t0 = time.time()
    verts = make_hs_verts(n, d, S)
    m = len(verts)
    v_arr = np.array(verts, dtype=np.int32)
    # Build edge index pairs (i < j)
    diff = np.abs(v_arr[:, None, :] - v_arr[None, :, :])
    diff = np.minimum(diff, n - diff)
    A = (np.max(diff, axis=2) <= 1) & (~np.eye(m, dtype=bool))
    ei, ej = np.nonzero(np.triu(A, k=1))
    n_e = len(ei)

    best_ub = float("inf")
    best_w = np.zeros(n_e, dtype=np.float64)
    D = np.ones((m, m), dtype=np.float64)

    def eval_lse(w: np.ndarray, tau: float):
        D.fill(1.0)
        D[ei, ej] = 1.0 - w
        D[ej, ei] = 1.0 - w
        evals, Q = np.linalg.eigh(D)
        lmax = float(evals[-1])
        ew = np.exp((evals - lmax) / tau)
        denom = float(np.sum(ew))
        lse = lmax + tau * math.log(denom)
        p = ew / denom
        # X[ei, ej] = sum_k p_k Q[ei, k] Q[ej, k]
        Qp = Q * np.sqrt(p)
        # Edge gradient: d lse / d w_e = -2 * X[ei, ej]
        gx_e = np.sum(Qp[ei] * Qp[ej], axis=1)
        grad = -2.0 * gx_e
        return float(lse), grad, lmax

    w = np.zeros(n_e, dtype=np.float64)
    for tau, maxiter in [(0.5, 60), (0.1, 80), (0.02, 100), (0.004, 120), (0.001, 100)]:
        def obj(z):
            nonlocal best_ub, best_w
            lse, grad, lmax = eval_lse(z, tau)
            if lmax < best_ub:
                best_ub = lmax
                best_w = z.copy()
            return lse, grad
        res = minimize(obj, w, method="L-BFGS-B", jac=True, options={"maxiter": maxiter, "maxcor": 20, "ftol": 1e-14, "gtol": 1e-9})
        w = res.x
        if best_ub - target < 1e-5:
            break

    # Independent recompute of lambda_max
    D.fill(1.0)
    D[ei, ej] = 1.0 - best_w
    D[ej, ei] = 1.0 - best_w
    recomp_ub = float(np.linalg.eigvalsh(D)[-1])
    return {
        "m": m,
        "n_edges": n_e,
        "target_IS_size": target,
        "theta_UB": recomp_ub,
        "drop_vs_target": recomp_ub - target,
        "elapsed_s": round(time.time() - t0, 2),
        "witness_max_abs_w": float(np.max(np.abs(best_w))) if n_e else 0.0,
    }


def main():
    t_all = time.time()
    out: dict = {"part": "A_C5_null_separation", "theta_C5": vartheta_cn(5)}

    # 1. C_5^2 (alpha = 5 = sqrt(5)^2): optimal IS {(t, 2t mod 5)}
    print("=== C_5^2 (k=1,2,3) ===", flush=True)
    is_52 = [(t, (2 * t) % 5) for t in range(5)]
    c52_res = []
    # k=1: 1 orbit {0}; k=2: 2 B2-orbits of C_5^2 -> (0,2), (2,2), (1,2)
    c52_cases = [
        ("k1_00", [(0, 0)], True),
        ("k2_02", [(0, 0), (0, 2)], False),
        ("k2_22", [(0, 0), (2, 2)], False),
        ("k2_12_in_IS", [is_52[0], is_52[1]], True),
        ("k3_in_IS", [is_52[0], is_52[1], is_52[2]], True),
        ("k3_02_20", [(0, 0), (0, 2), (2, 0)], False),
    ]
    for name, S, in_opt in c52_cases:
        rt = solve_clarabel_full_graph(5, tuple(S), False)
        rp = solve_clarabel_full_graph(5, tuple(S), True)
        k = len(S)
        row = {
            "name": name, "k": k, "S": [list(a) for a in S], "in_opt_IS": in_opt,
            "m": rt["m"], "theta": rt["val"], "thetap": rp["val"],
            "sch_gap": rt["val"] - rp["val"],
            "target_25_or_5_minus_k": 5 - k,
            "drop_vs_5_minus_k": rp["val"] - (5 - k),
            "drop_vs_v5sq_minus_k": rp["val"] - (5.0 - k),
        }
        c52_res.append(row)
        print(f"  {name}: m={rt['m']} theta={rt['val']:.8f} thetap={rp['val']:.8f} gap={row['sch_gap']:.2e} drop={row['drop_vs_5_minus_k']:+.2e}", flush=True)
    out["c5_d2"] = c52_res

    # 2. C_5^3 (alpha = 10 < 5^{3/2} = 11.1803398875)
    # Optimal 10-IS of C_5^3: {(t, 2t, 0)} U {(t, 2t+1, 2)}? Wait verify!
    print("=== C_5^3 (k=2,3, alpha=10, vartheta^3=11.180340) ===", flush=True)
    # Construct verified 10-IS of C_5^3
    is_53 = [(t, (2 * t) % 5, 0) for t in range(5)] + [(t, (2 * t + 2) % 5, 2) for t in range(5)]
    for i in range(10):
        for j in range(i + 1, 10):
            assert not is_adj_cn(is_53[i], is_53[j], 5) and is_53[i] != is_53[j]
    v53 = vartheta_cn(5) ** 3
    c53_res = []
    c53_cases = [
        ("k1_000", [(0, 0, 0)], True),
        ("k2_002", [(0, 0, 0), (0, 0, 2)], False),
        ("k2_022", [(0, 0, 0), (0, 2, 2)], False),
        ("k2_222", [(0, 0, 0), (2, 2, 2)], False),
        ("k2_120_in_IS", [(0, 0, 0), (1, 2, 0)], True),
        ("k2_112_in_IS", [(0, 0, 0), (1, 1, 2)], True),
        ("k2_022_in_IS", [(0, 0, 0), (0, 2, 2)], True),
        ("k3_000_120_240_in_IS", [(0, 0, 0), (1, 2, 0), (2, 4, 0)], True),
        ("k3_000_120_022_in_IS", [(0, 0, 0), (1, 2, 0), (0, 2, 2)], True),
        ("k3_sym_02_20_22", [(0, 0, 0), (0, 2, 2), (2, 0, 2)], False),
    ]
    for name, S, in_opt in c53_cases:
        rt = solve_clarabel_full_graph(5, tuple(S), False)
        rp = solve_clarabel_full_graph(5, tuple(S), True)
        k = len(S)
        row = {
            "name": name, "k": k, "S": [list(a) for a in S], "in_opt_IS": in_opt,
            "m": rt["m"], "theta": rt["val"], "thetap": rp["val"],
            "sch_gap": rt["val"] - rp["val"],
            "drop_vs_alpha10_minus_k": rp["val"] - (10.0 - k),
            "drop_vs_v5cube_minus_k": rp["val"] - (v53 - k),
        }
        c53_res.append(row)
        print(f"  {name}: m={rt['m']} theta={rt['val']:.6f} thetap={rp['val']:.6f} gap={row['sch_gap']:.6f} vs(10-k)={row['drop_vs_alpha10_minus_k']:+.6f}", flush=True)
    out["c5_d3"] = c53_res

    # 3. C_5^4 LINEAR & NONLINEAR KEYED-FLAT 25-IS (alpha = 25 = sqrt(5)^4)
    lin_54 = [(u, (2 * u) % 5, v, (2 * v) % 5) for u in range(5) for v in range(5)]
    kf_54 = c5_nonlinear_keyed_flat_4d()
    for name, pts in [("linear", lin_54), ("keyed_flat", kf_54)]:
        assert len(pts) == 25
        for i in range(25):
            for j in range(i + 1, 25):
                assert not is_adj_cn(pts[i], pts[j], 5)

    # Enumerate ALL 300 2-subsets grouped by B_4 orbit for both sets
    k2_counts = {}
    all_k2_orbs = set()
    for name, pts in [("linear", lin_54), ("keyed_flat", kf_54)]:
        c = Counter()
        for i, j in itertools.combinations(range(25), 2):
            diff = tuple((pts[j][t] - pts[i][t]) % 5 for t in range(4))
            orb = canon_u(diff, 5)
            c[orb] += 1
            all_k2_orbs.add(orb)
        assert sum(c.values()) == 300
        k2_counts[name] = {str(list(k)): int(v) for k, v in sorted(c.items())}

    print(f"=== C_5^4 k=2 exact orbit atlas ({len(all_k2_orbs)} orbits covering ALL 300+300 pairs) ===", flush=True)
    k2_orbit_results = {}
    for orb in sorted(all_k2_orbs):
        trf = Exact2StepTransform(5, orb)
        rt = solve_lse_dual(trf, False, tau_schedule=[(0.5, 60), (0.1, 80), (0.02, 100), (0.004, 120), (0.001, 100)], verbose=False)
        # Since I \ S is an IS of size 23 in H_orb, 23 <= thetap <= theta <= rt['UB']!
        # Also verify theta' directly when rt['UB'] - 23 > 1e-5 (otherwise exact collapse is already proved!)
        rp = solve_lse_dual(
            trf, True,
            init_w_e=np.array(rt["witness_w_e"]),
            activeset_cfg=[(0.05, 60, 2000), (0.01, 80, 3000), (0.002, 80, 3000)],
            verbose=False,
        )
        row = {
            "u": list(orb),
            "g_name": trf.invariants["g_name"],
            "m": trf.m,
            "n_e": trf.n_e,
            "n_ne": trf.n_ne,
            "IS_lower_bound": 23.0,
            "theta_UB": rt["UB"],
            "thetap_UB": rp["UB"],
            "drop_theta_UB": rt["UB"] - 23.0,
            "drop_thetap_UB": rp["UB"] - 23.0,
            "sch_gap_UB": rt["UB"] - 23.0,
            "elapsed_s": round(rt["elapsed_s"] + rp["elapsed_s"], 2),
        }
        k2_orbit_results[str(list(orb))] = row
        print(
            f"  u={orb} ({trf.invariants['g_name']}, m={trf.m}): "
            f"theta_UB={rt['UB']:.8f} thetap_UB={rp['UB']:.8f} "
            f"drop_UB={row['drop_thetap_UB']:+.2e} ({row['elapsed_s']}s)",
            flush=True,
        )
        # Save raw witness JSON for each orbit
        wpath = os.path.join(DIR, f"c5_d4_k2_{''.join(map(str, orb))}_witness.json")
        with open(wpath, "w", encoding="utf-8") as f:
            json.dump({
                "graph": "C_5^4",
                "u": list(orb),
                "invariants": trf.invariants,
                "theta": {
                    "UB": rt["UB"], "LB": rt["LB"],
                    "witness_w_e": rt["witness_w_e"],
                    "witness_z_tilde_orbits": rt["witness_z_tilde_orbits"],
                },
                "thetap": {
                    "UB": rp["UB"], "LB": rp["LB"],
                    "witness_w_e": rp["witness_w_e"],
                    "witness_y_ne_nonzero": rp["witness_y_ne_nonzero"],
                    "witness_z_tilde_orbits": rp["witness_z_tilde_orbits"],
                },
            }, f, allow_nan=False)

    # k=1 on C_5^4: vertex-transitive -> all 25 1-subsets of linear AND all 25 of keyed-flat
    # are isomorphic to H_0 = C_5^4 \ N[0] (|V| = 544). Prove vartheta(H_0) = 24 directly!
    print("=== C_5^4 k=1 (all 25 linear + all 25 keyed-flat = 1 orbit H_0, m=544) ===", flush=True)
    # Use full LSE dual UB (exact LB = 24 from I \ {0}!)
    k1_res = solve_full_lse_theta(5, 4, [(0, 0, 0, 0)], 24.0)
    print(f"  H_0: m={k1_res['m']} theta_UB={k1_res['theta_UB']:.8f} drop_UB={k1_res['drop_vs_target']:+.2e} ({k1_res['elapsed_s']}s)", flush=True)

    # k=3 and k=4 canonical + sampled subsets on BOTH linear and keyed-flat C_5^4
    rng = np.random.default_rng(20261223)
    k34_results = {"linear": {"k3": [], "k4": []}, "keyed_flat": {"k3": [], "k4": []}}
    for name, pts in [("linear", lin_54), ("keyed_flat", kf_54)]:
        print(f"=== C_5^4 {name} k=3, k=4 sampled/canonical ===", flush=True)
        # k=3: pick representatives covering all 4 linear classes / diverse keyed-flat classes
        by_sig = {}
        for comb in itertools.combinations(range(25), 3):
            a, b, c_pt = pts[comb[0]], pts[comb[1]], pts[comb[2]]
            sig = tuple(sorted([
                canon_u([(b[t] - a[t]) % 5 for t in range(4)], 5),
                canon_u([(c_pt[t] - a[t]) % 5 for t in range(4)], 5),
                canon_u([(c_pt[t] - b[t]) % 5 for t in range(4)], 5),
            ]))
            if sig not in by_sig:
                by_sig[sig] = [a, b, c_pt]
        sigs = sorted(by_sig.keys())
        chosen_k3 = sigs if len(sigs) <= 6 else [sigs[i] for i in np.linspace(0, len(sigs) - 1, 6, dtype=int)]
        for sig in chosen_k3:
            S = by_sig[sig]
            r = solve_full_lse_theta(5, 4, S, 22.0)
            r["sig"] = [list(x) for x in sig]
            r["S"] = [list(x) for x in S]
            k34_results[name]["k3"].append(r)
            print(f"  k=3 m={r['m']} theta_UB={r['theta_UB']:.8f} drop={r['drop_vs_target']:+.2e} ({r['elapsed_s']}s)", flush=True)

        # k=4: 4 diverse random 4-subsets + 1 collinear/flat 4-subset
        k4_sets = [
            [pts[i] for i in [0, 1, 2, 3]],
            [pts[i] for i in [0, 1, 5, 6]],
        ]
        for _ in range(3):
            idx = sorted(int(x) for x in rng.choice(25, size=4, replace=False))
            k4_sets.append([pts[i] for i in idx])
        for si, S in enumerate(k4_sets):
            r = solve_full_lse_theta(5, 4, S, 21.0)
            r["S"] = [list(x) for x in S]
            k34_results[name]["k4"].append(r)
            print(f"  k=4[{si}] m={r['m']} theta_UB={r['theta_UB']:.8f} drop={r['drop_vs_target']:+.2e} ({r['elapsed_s']}s)", flush=True)

    out["c5_d4"] = {
        "k1_all_25_linear_and_25_keyed_flat": k1_res,
        "k2_orbit_counts": k2_counts,
        "k2_orbit_results": k2_orbit_results,
        "k3_k4_results": k34_results,
    }
    out["total_elapsed_s"] = round(time.time() - t_all, 2)

    out_path = os.path.join(DIR, "part_a_c5_null.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"[SAVED] {out_path} ({out['total_elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    main()
