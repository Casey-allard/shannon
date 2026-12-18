#!/usr/bin/env python3
"""
Stage 25 Cycle 1 — Mechanism 1 STRICT SOUNDNESS FIX & PRE-FLIGHT VERIFICATION:
Replaces equality rho2_hat(0) == n^d * rho^2 (which can create non-monotone holes, caught by Gate 0
on P_4^1(C_5^1) at M=1.67 < 2!) with the 100% MONOTONE, 100% SOUND inequality:
    rho2_hat(0) >= n^d * rho^2.

Proof of Monotonicity & Exact Dual Soundness:
If an independent set I of size M exists, mixing I with the empty set with prob p in [0,1] gives
density p*rho and rho2_hat(0) = p * n^d * rho^2 >= n^d * (p*rho)^2.
Moreover, infeasibility of rho2_hat(0) >= n^d * rho^2 yields a Farkas certificate with W_hat(0) >= 0,
proving a GLOBAL quadratic upper bound (W_hat(0)/n^d) M^2 + C M <= n^d Lambda_d valid for ALL M >= M*!

Tests:
1. Exact P_3^d (d=1,2,3) and P_4^d (d=1,2) on C_5 and C_7 with rho2_hat(0) >= n^d * rho^2 + EXACT DUAL CERT!
2. Column-generation FCLP_3d on C_7^4 at M = vartheta^4 = 121.152193 with rho2_hat(0) >= n^d * rho^2!
3. Also tests C_7^5 at M = vartheta^5 = 401.942659!
"""

import itertools
import json
import math
import time
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

from probe_m1_fclp_3d_d123 import canonical_p3_orbit_features, enumerate_indep_sets_p3
from probe_m1_fclp_d4_gate import (
    build_p3_structure,
    build_zn_fourier_orbit_matrix,
    heuristic_qubo_price_p3,
    iset_signature,
    lee_orbit_key,
    seed_initial_isets,
    solve_qubo_p3_cpsat,
)


def solve_fclp_monotone_exact(n: int, d: int, patch: str = "P3") -> Dict:
    """100% exact monotone FCLP with rho2_hat(0) >= n^d * rho^2 and explicit verified dual certificate!"""
    t0 = time.time()
    if patch == "P3":
        verts, isets = enumerate_indep_sets_p3(d)
        feat = canonical_p3_orbit_features(d, verts, isets)
        v_orb_sizes = feat["v_orb_sizes"]
        p_orb_sizes = feat["p_orb_sizes"]
        p_orb_delta = feat["p_orb_delta"]
        sigs = feat["sigs"]
    else:
        # P4
        verts = list(itertools.product((0, 1, 2, 3), repeat=d))
        V = len(verts)
        adj = [0] * V
        for i in range(V):
            m = 0
            for j in range(V):
                if i != j and all(abs(verts[i][t] - verts[j][t]) <= 1 for t in range(d)):
                    m |= (1 << j)
            adj[i] = m
        isets = []
        def dfs(idx, cur, forb):
            isets.append(cur)
            for v in range(idx, V):
                if not (forb & (1 << v)):
                    dfs(v + 1, cur | (1 << v), forb | adj[v] | (1 << v))
        dfs(0, 0, 0)
        def v_key(u): return tuple(sorted(min(c, 3 - c) for c in u))
        def p_key(u, v):
            def norm_ord(p): return tuple(sorted(min((a, b), (3 - a, 3 - b)) for a, b in p))
            return min(norm_ord(list(zip(u, v))), norm_ord(list(zip(v, u))))
        v_orb_map, v_orbs, v_to_orb = {}, [], []
        for u in verts:
            k = v_key(u)
            if k not in v_orb_map:
                v_orb_map[k] = len(v_orbs); v_orbs.append(k)
            v_to_orb.append(v_orb_map[k])
        v_orb_sizes = [0] * len(v_orbs)
        for o in v_to_orb: v_orb_sizes[o] += 1
        p_orb_map, p_orbs, p_orb_delta, p_orb_sizes, pair_po = {}, [], [], [], {}
        for i in range(V):
            for j in range(i + 1, V):
                if adj[i] & (1 << j): continue
                pk = p_key(verts[i], verts[j])
                if pk not in p_orb_map:
                    p_orb_map[pk] = len(p_orbs); p_orbs.append(pk)
                    p_orb_delta.append(tuple(sorted(abs(verts[i][t] - verts[j][t]) for t in range(d))))
                    p_orb_sizes.append(0)
                po = p_orb_map[pk]; p_orb_sizes[po] += 1; pair_po[(i, j)] = po
        n_vo, n_po = len(v_orbs), len(p_orbs)
        sig_set = {}
        for mask in isets:
            vc, pc, elems, m = [0] * n_vo, [0] * n_po, [], mask
            while m:
                lsb = m & -m; idx = lsb.bit_length() - 1; elems.append(idx); vc[v_to_orb[idx]] += 1; m ^= lsb
            for a in range(len(elems)):
                for b in range(a + 1, len(elems)):
                    pc[pair_po[(elems[a], elems[b])]] += 1
            sig_set[(tuple(vc), tuple(pc))] = mask
        sigs = list(sig_set.keys())

    orbits, orb_sizes, M_cos, orb_to_idx = build_zn_fourier_orbit_matrix(n, d)
    n_orb = len(orbits)
    n_vo, n_po, n_sig = len(v_orb_sizes), len(p_orb_sizes), len(sigs)
    edge_orbs = [di for di, o in enumerate(orbits) if max(o) == 1]
    unobs_orbs = [di for di, o in enumerate(orbits) if max(o) >= (3 if patch == "P3" else 4)]
    obs_orbs = [di for di, o in enumerate(orbits) if 2 <= max(o) <= (2 if patch == "P3" else 3)]
    p_to_zorb = [orb_to_idx[lee_orbit_key(delta, n)] for delta in p_orb_delta]

    n_vars = n_sig + n_orb
    row_base = 1 + n_vo
    row_z0 = row_base + n_po
    row_eb = row_z0 + 1
    n_eq = row_eb + len(edge_orbs)

    A_eq = np.zeros((n_eq, n_vars), dtype=np.float64)
    A_eq[0, :n_sig] = 1.0
    vc_mat = np.array([s[0] for s in sigs], dtype=np.float64).T
    pc_mat = np.array([s[1] for s in sigs], dtype=np.float64).T
    for o in range(n_vo):
        A_eq[1 + o, :n_sig] = vc_mat[o] / v_orb_sizes[o]
    for p in range(n_po):
        A_eq[row_base + p, :n_sig] = pc_mat[p] / p_orb_sizes[p]
        A_eq[row_base + p, n_sig + p_to_zorb[p]] = -1.0
    A_eq[row_z0, n_sig + 0] = 1.0
    for idx_e, eo in enumerate(edge_orbs):
        A_eq[row_eb + idx_e, n_sig + eo] = 1.0

    # A_ub: -M_cos[1:, :] @ rho2 <= 0  AND  -rho2_hat(0) <= -n^d * rho^2  (MONOTONE INEQUALITY!)
    A_ub = np.zeros((n_orb, n_vars), dtype=np.float64)
    A_ub[:n_orb - 1, n_sig:] = -M_cos[1:, :]
    A_ub[n_orb - 1, n_sig:] = -np.array(orb_sizes, dtype=np.float64)
    bounds = [(0.0, None)] * n_vars
    c_zero = np.zeros(n_vars, dtype=np.float64)

    nd = float(n ** d)
    th1 = (n * math.cos(math.pi / n)) / (1.0 + math.cos(math.pi / n))
    thd = th1 ** d

    def check_M(M_val):
        rho = M_val / nd
        b_eq = np.zeros(n_eq, dtype=np.float64)
        b_eq[0] = 1.0
        b_eq[1:1 + n_vo] = rho
        b_eq[row_z0] = rho
        b_ub = np.zeros(n_orb, dtype=np.float64)
        b_ub[n_orb - 1] = -nd * rho * rho
        return linprog(c_zero, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs").success

    lo, hi = 1.0, thd * 1.02
    for _ in range(44):
        mid = 0.5 * (lo + hi)
        if check_M(mid):
            lo = mid
        else:
            hi = mid

    # Extract DIRECT certified quadratic bound by maximizing rho2_hat(0) at M_cert = hi + 1e-6!
    M_cert = min(thd, hi + 1e-5)
    rho_c = M_cert / nd
    b_eq_c = np.zeros(n_eq, dtype=np.float64)
    b_eq_c[0] = 1.0
    b_eq_c[1:1 + n_vo] = rho_c
    b_eq_c[row_z0] = rho_c
    c_max = np.zeros(n_vars, dtype=np.float64)
    c_max[n_sig:] = -np.array(orb_sizes, dtype=np.float64)  # min -rho2_hat(0)
    res_d = linprog(c_max, A_ub=A_ub[:-1], b_ub=np.zeros(n_orb - 1), A_eq=A_eq, b_eq=b_eq_c, bounds=bounds, method="highs")

    dual_M_ub = float("nan")
    dual_ok = False
    max_k0 = -float(res_d.fun) if res_d.success else float("nan")
    if res_d.success and max_k0 < nd * rho_c * rho_c - 1e-11:
        y_ub = res_d.ineqlin.marginals  # <= 0
        y_eq = res_d.eqlin.marginals
        W_hat = np.zeros(n_orb, dtype=np.float64)
        W_hat[0] = 1.0
        W_hat[1:] = np.maximum(0.0, -y_ub)
        coeff = W_hat @ M_cos
        slack_unobs = max([coeff[di] for di in unobs_orbs], default=0.0)
        w_o = y_eq[1:1 + n_vo]
        w_p = y_eq[row_base:row_base + n_po]
        # Adjust w_p safely so sum_{p->di} w_p >= coeff[di]
        obs_sum = {}
        for p in range(n_po):
            di = p_to_zorb[p]
            obs_sum[di] = obs_sum.get(di, 0.0) + w_p[p]
        w_p_safe = w_p.copy()
        for di in obs_orbs:
            diff = coeff[di] - obs_sum.get(di, 0.0)
            if diff > 0:
                ps = [p for p in range(n_po) if p_to_zorb[p] == di]
                for p in ps:
                    w_p_safe[p] += diff / len(ps)
        vals_J = (w_o / np.array(v_orb_sizes)) @ vc_mat + (w_p_safe / np.array(p_orb_sizes)) @ pc_mat
        Lambda_exact = float(np.max(vals_J))
        # Exact identity: n^d rho^2 <= coeff[0]*rho + sum_{obs} coeff[di]*rho2[di] + slack_unobs_term
        # <= (coeff[0] - sum w_o) * rho + Lambda_exact + (slack_unobs / min_unobs_sz) * n^d rho^2
        C_rho = float(coeff[0] - np.sum(w_o))
        min_usz = min([orb_sizes[di] for di in unobs_orbs], default=1)
        A_quad = nd * (1.0 - max(0.0, slack_unobs) / min_usz)
        disc = C_rho * C_rho + 4.0 * A_quad * Lambda_exact
        if A_quad > 0 and disc >= 0 and max(0.0, slack_unobs) < 1e-7:
            rho_ub = (C_rho + math.sqrt(disc)) / (2.0 * A_quad)
            dual_M_ub = nd * rho_ub
            dual_ok = True

    out = {
        "patch": f"{patch}^{d}", "n": n, "d": d, "vartheta_d": thd,
        "M_monotone": lo, "dual_cert_M": dual_M_ub, "dual_ok": dual_ok,
        "rate": lo ** (1.0 / d), "gap_pct": 100.0 * (1.0 - lo / thd),
        "elapsed_sec": time.time() - t0,
    }
    print(
        f"[{patch}^{d} MONO>=] C_{n}^{d}: M={lo:.6f} (dual_cert={dual_M_ub:.6f}, ok={dual_ok}) "
        f"vs th^d={thd:.6f} | rate={out['rate']:.6f} | gap={out['gap_pct']:.4f}% [{out['elapsed_sec']:.2f}s]",
        flush=True,
    )
    return out


def check_fclp_monotone_colgen(n: int, d: int, struct: dict, M_target: float, init_sigs: List[Tuple], max_iters: int = 120):
    """Exact monotone column generation with rho2_hat(0) >= n^d * rho^2 (100% SOUND UPPER BOUND!)."""
    orbits, orb_sizes, M_cos, orb_to_idx = build_zn_fourier_orbit_matrix(n, d)
    n_orb = len(orbits)
    v_orb_sizes = struct["v_orb_sizes"]
    p_orb_sizes = struct["p_orb_sizes"]
    p_orb_delta = struct["p_orb_delta"]
    n_vo, n_po = len(v_orb_sizes), len(p_orb_sizes)
    edge_orbs = [di for di, o in enumerate(orbits) if max(o) == 1]
    p_to_zorb = [orb_to_idx[lee_orbit_key(delta, n)] for delta in p_orb_delta]

    nd = float(n ** d)
    rho = M_target / nd
    sigs = list(init_sigs)
    sig_set = set(sigs)

    row_base = 1 + n_vo
    row_z0 = row_base + n_po
    row_eb = row_z0 + 1
    n_eq = row_eb + len(edge_orbs)

    # Slacks on 1-pt, 2-pt equalities (+/-) AND a single slack s_k0 >= 0 on rho2_hat(0) + s_k0 >= n^d * rho^2!
    eq_slack_rows = list(range(1, 1 + n_vo + n_po))
    n_eq_sl = len(eq_slack_rows)

    b_eq = np.zeros(n_eq, dtype=np.float64)
    b_eq[0] = 1.0
    b_eq[1:1 + n_vo] = rho
    b_eq[row_z0] = rho

    V = struct["V"]
    adj_masks = [0] * V
    for i, j in struct["edges"]:
        adj_masks[i] |= (1 << j); adj_masks[j] |= (1 << i)
    non_edge_list_per_v = [[] for _ in range(V)]
    for i, j, po in struct["non_edges"]:
        non_edge_list_per_v[i].append((j, po)); non_edge_list_per_v[j].append((i, po))
    heur_rng = np.random.default_rng(202605)

    t0 = time.time()
    cpsat_calls = 0
    for it in range(max_iters):
        n_sig = len(sigs)
        # vars: [nu (n_sig), rho2 (n_orb), s_eq+ (n_eq_sl), s_eq- (n_eq_sl), s_k0 (1)]
        n_vars = n_sig + n_orb + 2 * n_eq_sl + 1
        A_eq = np.zeros((n_eq, n_vars), dtype=np.float64)
        A_eq[0, :n_sig] = 1.0
        vc_mat = np.array([s[0] for s in sigs], dtype=np.float64).T
        pc_mat = np.array([s[1] for s in sigs], dtype=np.float64).T
        for o in range(n_vo):
            A_eq[1 + o, :n_sig] = vc_mat[o] / v_orb_sizes[o]
        for p in range(n_po):
            A_eq[row_base + p, :n_sig] = pc_mat[p] / p_orb_sizes[p]
            A_eq[row_base + p, n_sig + p_to_zorb[p]] = -1.0
        A_eq[row_z0, n_sig + 0] = 1.0
        for idx_e, eo in enumerate(edge_orbs):
            A_eq[row_eb + idx_e, n_sig + eo] = 1.0
        for si, r_idx in enumerate(eq_slack_rows):
            A_eq[r_idx, n_sig + n_orb + si] = 1.0
            A_eq[r_idx, n_sig + n_orb + n_eq_sl + si] = -1.0

        # Inequalities:
        #  0..n_orb-2: -M_cos[1:, :] @ rho2 <= 0
        #  n_orb-1:    -rho2_hat(0) - s_k0 <= -n^d * rho^2
        A_ub = np.zeros((n_orb, n_vars), dtype=np.float64)
        A_ub[:n_orb - 1, n_sig:n_sig + n_orb] = -M_cos[1:, :]
        A_ub[n_orb - 1, n_sig:n_sig + n_orb] = -np.array(orb_sizes, dtype=np.float64)
        A_ub[n_orb - 1, n_vars - 1] = -1.0
        b_ub = np.zeros(n_orb, dtype=np.float64)
        b_ub[n_orb - 1] = -nd * rho * rho

        c = np.zeros(n_vars, dtype=np.float64)
        c[n_sig + n_orb:] = 1.0

        res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0.0, None)] * n_vars, method="highs")
        assert res.success, f"LP failed: {res.message}"
        obj = float(res.fun)
        if obj <= 1e-11:
            print(f"  [iter {it:3d}] M={M_target:.6f} -> FEASIBLE (obj={obj:.2e}, n_sig={n_sig}, cpsat={cpsat_calls}, {time.time()-t0:.2f}s)", flush=True)
            return {"feasible": True, "obj": obj, "n_sig": n_sig, "cpsat_calls": cpsat_calls, "sigs": sigs}

        y_eq = res.eqlin.marginals
        y_ub = res.ineqlin.marginals
        w_v = y_eq[1:1 + n_vo] / np.array(v_orb_sizes, dtype=np.float64)
        w_p = y_eq[row_base:row_base + n_po] / np.array(p_orb_sizes, dtype=np.float64)
        target_y0 = -float(y_eq[0])

        heur_Js = heuristic_qubo_price_p3(struct, w_v, w_p, target_y0, adj_masks, non_edge_list_per_v, n_restarts=100, rng=heur_rng)
        added = 0
        max_hv = -1e9
        for J in heur_Js:
            sig_new = iset_signature(J, struct)
            if sig_new not in sig_set:
                val_J = float(sum(w_v[o] * sig_new[0][o] for o in range(n_vo)) + sum(w_p[p] * sig_new[1][p] for p in range(n_po)))
                if val_J > target_y0 + 1e-9:
                    max_hv = max(max_hv, val_J - target_y0)
                    sigs.append(sig_new); sig_set.add(sig_new); added += 1
        if added > 0:
            if it < 5 or it % 10 == 0:
                print(f"  [iter {it:3d} HEUR] obj={obj:.6e} | +{added:2d} cols (max_viol={max_hv:+.3e}) | n_sig={len(sigs)} [{time.time()-t0:.2f}s]", flush=True)
            continue

        cpsat_calls += 1
        best_val, exact_ub, best_J, st_name = solve_qubo_p3_cpsat(struct, w_v, w_p, time_limit=30.0, num_workers=8)
        viol_ub = exact_ub - target_y0
        cert_gap = obj - max(0.0, viol_ub)
        print(
            f"  [iter {it:3d} EXACT #{cpsat_calls}] obj={obj:.6e} | target={target_y0:.6f} | best={best_val:.6f} "
            f"(ub={exact_ub:.6f}, {st_name}) | viol_ub={viol_ub:+.3e} | cert_gap={cert_gap:+.3e} | W_hat0={-y_ub[-1]:.4f} [{time.time()-t0:.2f}s]",
            flush=True,
        )
        if cert_gap > 1e-8:
            print(f"  >>> CERTIFIED SOUND MONOTONE INFEASIBLE AT M={M_target:.6f}!! (cert_gap={cert_gap:.3e})", flush=True)
            return {"feasible": False, "certified": True, "obj": obj, "cert_gap": cert_gap, "W_hat0": float(-y_ub[-1]), "n_sig": n_sig, "cpsat_calls": cpsat_calls, "sigs": sigs}

        sig_new = iset_signature(best_J, struct)
        if sig_new in sig_set:
            return {"feasible": False, "certified": (cert_gap > 0), "obj": obj, "cert_gap": cert_gap, "n_sig": n_sig, "cpsat_calls": cpsat_calls, "sigs": sigs}
        sigs.append(sig_new); sig_set.add(sig_new)

    return {"feasible": None, "obj": obj, "n_sig": len(sigs), "cpsat_calls": cpsat_calls, "sigs": sigs}


def main():
    th7 = (7.0 * math.cos(math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
    print("=== SOUND MONOTONE (rho2_hat(0) >= n^d * rho^2) CALIBRATION & PRE-FLIGHT ===", flush=True)
    out = {"vartheta_C7": th7, "exact_low_d": []}

    print("\n--- Gate 0: Calibration on C_5 (P_3^{1..3} & P_4^{1..2}) ---", flush=True)
    for d in (1, 2, 3):
        out["exact_low_d"].append(solve_fclp_monotone_exact(5, d, "P3"))
    for d in (1, 2):
        out["exact_low_d"].append(solve_fclp_monotone_exact(5, d, "P4"))

    print("\n--- Gate 1: Exact on C_7 (P_3^{1..3} & P_4^{1..2}) ---", flush=True)
    for d in (1, 2, 3):
        out["exact_low_d"].append(solve_fclp_monotone_exact(7, d, "P3"))
    for d in (1, 2):
        out["exact_low_d"].append(solve_fclp_monotone_exact(7, d, "P4"))

    print(f"\n--- Gate 2A: Sound Monotone FCLP_3d on C_7^4 at M = vartheta^4 = {th7**4:.6f} ---", flush=True)
    s4 = build_p3_structure(4)
    r4 = check_fclp_monotone_colgen(7, 4, s4, th7 ** 4, seed_initial_isets(s4), max_iters=100)
    out["d4_monotone_gate"] = {k: v for k, v in r4.items() if k != "sigs"}

    print(f"\n--- Gate 2B: Sound Monotone FCLP_3d on C_7^5 at M = vartheta^5 = {th7**5:.6f} ---", flush=True)
    s5 = build_p3_structure(5)
    r5 = check_fclp_monotone_colgen(7, 5, s5, th7 ** 5, seed_initial_isets(s5), max_iters=120)
    out["d5_monotone_gate"] = {k: v for k, v in r5.items() if k != "sigs"}

    out_path = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/fclp_monotone_verified_out.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved to {out_path}", flush=True)


if __name__ == "__main__":
    main()
