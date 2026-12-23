#!/usr/bin/env python3
"""Part A — Complete Aut(C_7^3) k = 3 Orbit Atlas (ALL 406 orbits) &
Exact Fourier Optimal-Face Fixed Point M*^{(3)}(d = 3) on C_7^3.

1. Enumerates ALL canonical 3-IS orbits {0, u, v} under Aut(C_7^3) = Z_7^3 rtimes B_3.
   Verifies exact orbit count (406), sum of unordered pairs at 0 (45,855),
   exact total unordered 3-ISs (5,242,755), and exact labeled ordered 3-ISs (31,456,530).
2. Computes rigorous theta_UB and thetap_UB (warm-started from exact Schur-complement
   Lovasz dual w0!) across ALL 406 orbits, saving full raw dual (w_e, y_ne_nonzero)
   witnesses for every single orbit.
3. Solves the exact Z_7^3 Fourier pair-marginal optimal-face LP:
     M*^{(3)}(3) = 3 + max_{mu in F_3^{(3)}(M*)} sum_{t=1}^{406} mu_t * thetap_UB(H_t)
   where mu >= 0, sum mu = 1, w_u = (M-1) * sum_t mu_t P_{u,t}, k_hat(xi) >= 0.
4. Certifies EVERY active orbit in the optimal-face LP support (mu_t > 0) AND the
   top tightest orbits via native CLARABEL (exact primal Z_tilde + dual (w_e, y_ne_nz)),
   then re-solves the LP with the CLARABEL-tightened values!
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
from scipy.optimize import linprog

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)
CHUNK15_DIR = os.path.abspath(os.path.join(DIR, "..", "..", "chunk15", "alpha_averaged_schrijver"))
sys.path.insert(0, CHUNK15_DIR)

from common import (
    VARTHETA_C7,
    build_exact_group_orbits,
    build_induced_hs,
    canon_u,
    dist_cn,
    is_independent_set,
    load_json_strict,
    save_json_strict,
    solve_hs_clarabel,
    solve_hs_lse,
)
from fourier_lp import build_fourier_data

WIT_DIR = os.path.join(DIR, "witnesses_c7_d3_k3")
CLAR_DIR = os.path.join(DIR, "witnesses_c7_d3_k3_clarabel")


def enumerate_all_c7_d3_k3_orbits() -> tuple[list[dict], dict]:
    """Enumerate ALL canonical 3-IS orbits of C_7^3 under Aut(C_7^3) = Z_7^3 rtimes B_3."""
    n, d = 7, 3
    pts = list(itertools.product(range(n), repeat=d))
    non_adj_0 = [p for p in pts if max(dist_cn(p[c], 0, n) for c in range(d)) >= 2]
    na = np.array(non_adj_0, dtype=np.int8)
    diff = np.abs(na[:, None, :] - na[None, :, :])
    diff = np.minimum(diff, n - diff)
    A = (np.max(diff, axis=2) <= 1) & (~np.eye(len(na), dtype=bool))
    n_pairs_at_0 = int(np.sum(~A) - len(na)) // 2

    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    B3 = [(p, s) for p in perms for s in signs]

    def enc(p):
        return p[0] * 49 + p[1] * 7 + p[2]

    B3_tbl = np.zeros((48, 343), dtype=np.int32)
    for gi, (p, s) in enumerate(B3):
        for i, pt in enumerate(pts):
            q = ((s[0] * pt[p[0]]) % 7, (s[1] * pt[p[1]]) % 7, (s[2] * pt[p[2]]) % 7)
            B3_tbl[gi, i] = q[0] * 49 + q[1] * 7 + q[2]

    shift_tbl = np.zeros((343, 343), dtype=np.int32)
    for ui, u in enumerate(pts):
        for i, pt in enumerate(pts):
            shift_tbl[ui, i] = ((pt[0] - u[0]) % 7) * 49 + ((pt[1] - u[1]) % 7) * 7 + ((pt[2] - u[2]) % 7)

    na_idx = [enc(p) for p in non_adj_0]
    reps = {}
    orb0_sizes = Counter()
    for i in range(len(na_idx)):
        ui = na_idx[i]
        for j in range(i + 1, len(na_idx)):
            if A[i, j]:
                continue
            vi = na_idx[j]
            su = (shift_tbl[ui, 0], shift_tbl[ui, vi])
            sv = (shift_tbl[vi, 0], shift_tbl[vi, ui])
            a0, b0 = B3_tbl[:, ui], B3_tbl[:, vi]
            p0 = np.minimum(a0, b0) * 343 + np.maximum(a0, b0)
            a1, b1 = B3_tbl[:, su[0]], B3_tbl[:, su[1]]
            p1 = np.minimum(a1, b1) * 343 + np.maximum(a1, b1)
            a2, b2 = B3_tbl[:, sv[0]], B3_tbl[:, sv[1]]
            p2 = np.minimum(a2, b2) * 343 + np.maximum(a2, b2)
            key = int(min(p0.min(), p1.min(), p2.min()))
            orb0_sizes[key] += 1
            if key not in reps:
                # Decode canonical (u, v) from key
                cu = key // 343
                cv = key % 343
                u_pt = (cu // 49, (cu // 7) % 7, cu % 7)
                v_pt = (cv // 49, (cv // 7) % 7, cv % 7)
                assert is_independent_set(((0, 0, 0), u_pt, v_pt), 7)
                reps[key] = (u_pt, v_pt)

    assert sum(orb0_sizes.values()) == n_pairs_at_0
    total_unordered = 343 * n_pairs_at_0 // 3
    total_labeled = 6 * total_unordered
    aut_ord = 343 * 48

    orbits = []
    sum_total_orbs = 0
    for tid, key in enumerate(sorted(reps.keys())):
        u_pt, v_pt = reps[key]
        # Pair-orbit at 0 size -> total unordered 3-IS orbit size = 343 * orb0 / 3
        o0 = int(orb0_sizes[key])
        assert (343 * o0) % 3 == 0
        otot = 343 * o0 // 3
        assert aut_ord % otot == 0
        stab_ord = aut_ord // otot
        sum_total_orbs += otot
        d_uv = tuple((v_pt[c] - u_pt[c]) % 7 for c in range(3))
        edge_orbs = sorted([canon_u(u_pt, 7), canon_u(v_pt, 7), canon_u(d_uv, 7)])
        orbits.append({
            "tid": tid,
            "key": key,
            "S": [[0, 0, 0], list(u_pt), list(v_pt)],
            "orb0_size": o0,
            "orb_total_size": otot,
            "stab_ord": stab_ord,
            "edge_pair_orbits": [list(x) for x in edge_orbs],
        })

    assert sum_total_orbs == total_unordered
    meta = {
        "n_orbits": len(orbits),
        "n_pairs_at_0": n_pairs_at_0,
        "sum_orb0_sizes": int(sum(orb0_sizes.values())),
        "total_unordered_3is": total_unordered,
        "total_labeled_3is": total_labeled,
        "sum_orb_total_sizes": sum_total_orbs,
        "aut_order": aut_ord,
        "orbit_size_histogram_at_0": sorted(Counter(orb0_sizes.values()).items()),
    }
    return orbits, meta


def _solve_one_orbit(args):
    orb, force = args
    tid = orb["tid"]
    S = [tuple(x) for x in orb["S"]]
    wpath = os.path.join(WIT_DIR, f"t{tid:03d}.json")
    if os.path.exists(wpath) and not force:
        d = load_json_strict(wpath)
        return {
            "tid": tid,
            "S": orb["S"],
            "m": d["m"],
            "n_e": d["n_e"],
            "n_ne": d["n_ne"],
            "g_ord": d["g_ord"],
            "z2_rank": d["z2_rank"],
            "theta_UB": d["theta"]["UB"],
            "theta_LB": d["theta"]["LB"],
            "thetap_UB": d["thetap"]["UB"],
            "thetap_LB": d["thetap"]["LB"],
            "drop_thetap_UB": d["thetap"]["UB"] - (VARTHETA_C7**3 - 3.0),
            "sch_gap": d["theta"]["UB"] - d["thetap"]["UB"],
            "elapsed_s": d.get("elapsed_s", 0.0),
            "cached": True,
        }

    t0 = time.time()
    hs = build_induced_hs(7, 3, S)
    # Deep LSE schedule (warm-started from exact Schur-complement w0!)
    rt = solve_hs_lse(
        hs, False,
        tau_schedule=[(0.4, 25), (0.1, 40), (0.025, 50), (0.006, 55), (0.0015, 50)],
        maxcor=18,
        use_z2_blocks=True,
        certify_primal=True,
    )
    rp = solve_hs_lse(
        hs, True,
        init_w_e=np.array(rt["witness_w_e"]),
        activeset_cfg=[(0.08, 40, 1500), (0.02, 50, 2500), (0.006, 55, 3500), (0.002, 50, 4500)],
        maxcor=18,
        use_z2_blocks=True,
        certify_primal=True,
    )
    el = round(time.time() - t0, 3)

    rec = {
        "tid": tid,
        "graph": "C_7^3",
        "k": 3,
        "S": orb["S"],
        "m": hs["m"],
        "n_e": hs["n_e"],
        "n_ne": hs["n_ne"],
        "g_ord": rt["g_ord"],
        "z2_rank": rt["z2_rank"],
        "block_sizes": rt["block_sizes"],
        "ref_v7_cube_minus_3": VARTHETA_C7**3 - 3.0,
        "solver": "LSE_LBFGSB_ACTIVESET_LOVASZ_WARMSTART",
        "elapsed_s": el,
        "theta": {
            "init_UB": rt["init_UB"],
            "UB": rt["UB"],
            "LB": rt["LB"],
            "gap": rt["gap"],
            "tot_fev": rt["tot_fev"],
            "primal_info": rt["primal_info"],
            "witness_w_e": rt["witness_w_e"],
        },
        "thetap": {
            "init_UB": rp["init_UB"],
            "UB": rp["UB"],
            "LB": rp["LB"],
            "gap": rp["gap"],
            "tot_fev": rp["tot_fev"],
            "n_y_pos": rp["n_y_pos"],
            "primal_info": rp["primal_info"],
            "witness_w_e": rp["witness_w_e"],
            "witness_y_ne_nonzero": rp["witness_y_ne_nonzero"],
        },
    }
    save_json_strict(wpath, rec, indent=None)
    return {
        "tid": tid,
        "S": orb["S"],
        "m": hs["m"],
        "n_e": hs["n_e"],
        "n_ne": hs["n_ne"],
        "g_ord": rt["g_ord"],
        "z2_rank": rt["z2_rank"],
        "theta_UB": rt["UB"],
        "theta_LB": rt["LB"],
        "thetap_UB": rp["UB"],
        "thetap_LB": rp["LB"],
        "drop_thetap_UB": rp["UB"] - (VARTHETA_C7**3 - 3.0),
        "sch_gap": rt["UB"] - rp["UB"],
        "elapsed_s": el,
        "cached": False,
    }


def _clarabel_one_orbit(args):
    orb, force = args
    tid = orb["tid"]
    S = [tuple(x) for x in orb["S"]]
    cpath = os.path.join(CLAR_DIR, f"t{tid:03d}_clarabel.json")
    if os.path.exists(cpath) and not force:
        d = load_json_strict(cpath)
        return {
            "tid": tid,
            "theta_UB": d["theta"]["UB"],
            "theta_LB": d["theta"]["LB"],
            "thetap_UB": d["thetap"]["UB"],
            "thetap_LB": d["thetap"]["LB"],
            "cached": True,
        }
    hs = build_induced_hs(7, 3, S)
    rt = solve_hs_clarabel(hs, False)
    rp = solve_hs_clarabel(hs, True)
    # Save FULL raw dual + primal Z_tilde (compact exact upper triangle or full matrix)
    rec = {
        "tid": tid,
        "graph": "C_7^3",
        "k": 3,
        "S": orb["S"],
        "m": hs["m"],
        "n_e": hs["n_e"],
        "n_ne": hs["n_ne"],
        "solver": "CLARABEL_EXACT",
        "theta": {
            "status": rt["status"], "UB": rt["UB"], "LB": rt["LB"], "gap": rt["gap"],
            "elapsed_s": rt["elapsed_s"], "primal_info": rt["primal_info"],
            "witness_w_e": rt["witness_w_e"],
            "witness_z_tilde": rt["X_primal"].tolist(),
        },
        "thetap": {
            "status": rp["status"], "UB": rp["UB"], "LB": rp["LB"], "gap": rp["gap"],
            "elapsed_s": rp["elapsed_s"], "primal_info": rp["primal_info"],
            "n_y_pos": rp["n_y_pos"],
            "witness_w_e": rp["witness_w_e"],
            "witness_y_ne_nonzero": rp["witness_y_ne_nonzero"],
            "witness_z_tilde": rp["X_primal"].tolist(),
        },
    }
    save_json_strict(cpath, rec, indent=None)
    return {
        "tid": tid,
        "theta_UB": rt["UB"],
        "theta_LB": rt["LB"],
        "thetap_UB": rp["UB"],
        "thetap_LB": rp["LB"],
        "cached": False,
    }


def solve_k3_fourier_lp(orbits: list[dict], h_vals: np.ndarray, fdata: dict) -> dict:
    """Solve exact Z_7^3 Fourier pair-marginal optimal-face LP for k = 3:
       M <= 3 + max_{mu >= 0, sum mu = 1, k_hat(xi) >= 0} sum mu_t * h_t
       where w_u = (M - 1) * sum_t mu_t * P_{u, t}.
    """
    u_orbs = fdata["u_orbs"]
    u2i = {u: i for i, u in enumerate(u_orbs)}
    C = fdata["C"]
    n_t = len(orbits)
    n_u = len(u_orbs)

    P = np.zeros((n_u, n_t), dtype=np.float64)
    for ti, orb in enumerate(orbits):
        for u in orb["edge_pair_orbits"]:
            P[u2i[tuple(u)], ti] += 1.0 / 3.0
    assert np.allclose(P.sum(axis=0), 1.0, atol=1e-12)

    CP = C @ P  # shape (n_xi, n_t)
    v7_cube = VARTHETA_C7 ** 3

    def solve_at(M: float, mode: str = "schrijver_psd") -> dict:
        if mode == "unconstrained":
            idx = int(np.argmax(h_vals))
            val = 3.0 + float(h_vals[idx])
            return {"mode": mode, "M": M, "feasible": True, "bound_3_plus_avg": val, "gap_vs_M": val - M, "top_tid": int(idx)}
        A_ub = -(M - 1.0) * CP
        b_ub = np.ones(C.shape[0], dtype=np.float64)
        A_eq_rows = [np.ones(n_t, dtype=np.float64)]
        b_eq_rows = [1.0]
        if mode == "lovasz_face":
            for i in fdata["lov_zero_idx"]:
                A_eq_rows.append((M - 1.0) * CP[i])
                b_eq_rows.append(-1.0)
        A_eq = np.stack(A_eq_rows, axis=0)
        b_eq = np.array(b_eq_rows, dtype=np.float64)
        res = linprog(-h_vals, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not res.success:
            return {"mode": mode, "M": M, "feasible": False, "status": res.message}
        mu = np.asarray(res.x, dtype=np.float64)
        p_pair = P @ mu
        w_pair = (M - 1.0) * p_pair
        k_hat = 1.0 + C @ w_pair
        avg = float(np.dot(mu, h_vals))
        val = 3.0 + avg
        top = [
            {
                "tid": int(i),
                "S": orbits[i]["S"],
                "mu": float(mu[i]),
                "h": float(h_vals[i]),
                "edge_pair_orbits": orbits[i]["edge_pair_orbits"],
            }
            for i in np.argsort(-mu)
            if mu[i] > 1e-7
        ]
        pair_top = [
            {"u": list(u_orbs[j]), "p": float(p_pair[j])}
            for j in np.argsort(-p_pair)
            if p_pair[j] > 1e-6
        ]
        return {
            "mode": mode,
            "M": float(M),
            "feasible": True,
            "avg_h": avg,
            "bound_3_plus_avg": val,
            "gap_vs_M": val - float(M),
            "min_khat": float(np.min(k_hat)),
            "max_eq_res": float(np.max(np.abs(A_eq @ mu - b_eq))),
            "n_support": len(top),
            "top_triples": top,
            "pair_marginal_p": p_pair.tolist(),
            "pair_marginal_top": pair_top,
            "p_has_zero": float(sum(p_pair[j] for j, u in enumerate(u_orbs) if u[0] == 0)),
            "p_full_support": float(sum(p_pair[j] for j, u in enumerate(u_orbs) if u[0] >= 2)),
            "dual_ineq_marginals": res.ineqlin.marginals.tolist() if res.ineqlin is not None else None,
            "dual_eq_marginals": res.eqlin.marginals.tolist() if res.eqlin is not None else None,
        }

    lp_uncon = solve_at(v7_cube, "unconstrained")
    lp_lov = solve_at(v7_cube, "lovasz_face")
    lp_sch_at_v = solve_at(v7_cube, "schrijver_psd")

    # Binary search fixed point M* solving M* = 3 + max_{mu in F_3^{(3)}(M*)} sum mu_t h_t
    a, b = 3.0, v7_cube
    for _ in range(80):
        if b - a < 1e-10:
            break
        mid = 0.5 * (a + b)
        rm = solve_at(mid, "schrijver_psd")
        if not rm["feasible"] or rm["bound_3_plus_avg"] < mid:
            b = mid
        else:
            a = mid
    lp_at_UB = solve_at(b, "schrijver_psd")
    lp_at_LB = solve_at(a, "schrijver_psd")
    return {
        "vartheta_cube": v7_cube,
        "lp_unconstrained": lp_uncon,
        "lp_lovasz_face_at_v3": lp_lov,
        "lp_schrijver_psd_at_v3": lp_sch_at_v,
        "M_star_UB": float(b),
        "M_star_LB": float(a),
        "M_star": float(0.5 * (a + b)),
        "M_star_minus_v3": float(b - v7_cube),
        "rel_gap_pct": float(100.0 * (b - v7_cube) / v7_cube),
        "lp_at_UB": lp_at_UB,
        "lp_at_LB": lp_at_LB,
    }


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--skip-clarabel", action="store_true")
    args = ap.parse_args()

    os.makedirs(WIT_DIR, exist_ok=True)
    os.makedirs(CLAR_DIR, exist_ok=True)
    t0_all = time.time()

    print("[Part A] Enumerating ALL Aut(C_7^3) k = 3 IS orbits...", flush=True)
    orbits, meta = enumerate_all_c7_d3_k3_orbits()
    print(
        f"  Orbits: {meta['n_orbits']} | sum_orb0={meta['sum_orb0_sizes']} (exact {meta['n_pairs_at_0']}) | "
        f"total unordered 3-IS={meta['total_unordered_3is']} | labeled={meta['total_labeled_3is']}",
        flush=True,
    )

    print(f"[Part A] Solving theta & thetap on ALL {len(orbits)} orbits with {args.workers} workers...", flush=True)
    rows_by_tid = {}
    t_solve = time.time()
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(_solve_one_orbit, (orb, args.force)) for orb in orbits]
        done = 0
        for fut in as_completed(futs):
            r = fut.result()
            rows_by_tid[r["tid"]] = r
            done += 1
            if done % 50 == 0 or done == len(orbits):
                el = time.time() - t_solve
                print(
                    f"  Progress: {done}/{len(orbits)} ({el:.1f}s) | last tid={r['tid']} m={r['m']} "
                    f"thetap={r['thetap_UB']:.6f} drop={r['drop_thetap_UB']:+.6f} sch={r['sch_gap']:.6f}",
                    flush=True,
                )

    rows = [rows_by_tid[i] for i in range(len(orbits))]
    fdata = build_fourier_data(7, 3)

    h_tp = np.array([r["thetap_UB"] for r in rows], dtype=np.float64)
    h_th = np.array([r["theta_UB"] for r in rows], dtype=np.float64)
    lp_tp_lse = solve_k3_fourier_lp(orbits, h_tp, fdata)
    lp_th_lse = solve_k3_fourier_lp(orbits, h_th, fdata)

    v7_cube = VARTHETA_C7 ** 3
    print("\n[Part A] LSE-based Exact Optimal-Face Fixed Points on C_7^3 (k = 3):", flush=True)
    print(f"  vartheta(C_7)^3                = {v7_cube:.8f}", flush=True)
    print(f"  unconstrained 3 + max(thetap)  = {lp_tp_lse['lp_unconstrained']['bound_3_plus_avg']:.8f} ({lp_tp_lse['lp_unconstrained']['bound_3_plus_avg']-v7_cube:+.6f})", flush=True)
    print(f"  lovasz_face at v^3 (thetap)    = {lp_tp_lse['lp_lovasz_face_at_v3']['bound_3_plus_avg']:.8f} ({lp_tp_lse['lp_lovasz_face_at_v3']['gap_vs_M']:+.6f})", flush=True)
    print(f"  M*^(3)(3, thetap) [LSE]        = {lp_tp_lse['M_star_UB']:.8f} ({lp_tp_lse['M_star_minus_v3']:+.6f}, {lp_tp_lse['rel_gap_pct']:+.4f}%)", flush=True)
    print(f"  M*^(3)(3, theta)  [LSE]        = {lp_th_lse['M_star_UB']:.8f} ({lp_th_lse['M_star_minus_v3']:+.6f}, {lp_th_lse['rel_gap_pct']:+.4f}%)", flush=True)
    print(f"  LP support size = {lp_tp_lse['lp_at_UB']['n_support']} | p*(has_0)={lp_tp_lse['lp_at_UB']['p_has_zero']:.4f} | p*(full_supp)={lp_tp_lse['lp_at_UB']['p_full_support']:.4f}", flush=True)

    # Also test Chunk 15's optimal k=2 pair distribution p2* consistency (check average over all 397 orbits weighted by uniform/orbit size)
    orb_tot = np.array([o["orb_total_size"] for o in orbits], dtype=np.float64)
    orb_tot /= orb_tot.sum()
    avg_unif_tp = 3.0 + float(np.dot(orb_tot, h_tp))
    print(f"  Uniform 3-IS average 3 + E[tp] = {avg_unif_tp:.8f} ({avg_unif_tp - v7_cube:+.6f}, {100*(avg_unif_tp-v7_cube)/v7_cube:+.4f}%)", flush=True)

    # Native CLARABEL certification on ALL LP-support triples + top 15 tightest triples!
    clarabel_tids = sorted(set(
        [int(x["tid"]) for x in lp_tp_lse["lp_at_UB"]["top_triples"]]
        + [int(x["tid"]) for x in lp_tp_lse["lp_lovasz_face_at_v3"]["top_triples"]]
        + [int(x["tid"]) for x in lp_th_lse["lp_at_UB"]["top_triples"]]
        + [int(x) for x in np.argsort(-h_tp)[:15]]
    ))
    clar_results = {}
    if not args.skip_clarabel:
        print(f"\n[Part A] Running exact native CLARABEL on {len(clarabel_tids)} LP-support + top-tightest orbits...", flush=True)
        # Note: m ~ 270 -> CLARABEL takes ~3-8s per graph, run sequentially or 2-3 workers (avoid RAM spike)
        with ProcessPoolExecutor(max_workers=min(3, args.workers)) as ex:
            futs = [ex.submit(_clarabel_one_orbit, (orbits[tid], args.force)) for tid in clarabel_tids]
            for fut in as_completed(futs):
                cr = fut.result()
                clar_results[cr["tid"]] = cr
                row = rows[cr["tid"]]
                print(
                    f"  CLARABEL tid={cr['tid']:3d}: LSE_tp={row['thetap_UB']:.6f} -> CLAR_tp={cr['thetap_UB']:.6f} "
                    f"(LB={cr['thetap_LB']:.6f}, gap={cr['thetap_UB']-cr['thetap_LB']:.2e})",
                    flush=True,
                )

    # Combine best certified UB (min of LSE and CLARABEL)
    h_tp_best = h_tp.copy()
    h_th_best = h_th.copy()
    for tid, cr in clar_results.items():
        if cr["thetap_UB"] < h_tp_best[tid]:
            h_tp_best[tid] = cr["thetap_UB"]
        if cr["theta_UB"] < h_th_best[tid]:
            h_th_best[tid] = cr["theta_UB"]
        rows[tid]["clarabel_thetap_UB"] = cr["thetap_UB"]
        rows[tid]["clarabel_thetap_LB"] = cr["thetap_LB"]
        rows[tid]["clarabel_theta_UB"] = cr["theta_UB"]
        rows[tid]["clarabel_theta_LB"] = cr["theta_LB"]
        rows[tid]["best_thetap_UB"] = float(h_tp_best[tid])
        rows[tid]["best_theta_UB"] = float(h_th_best[tid])
    for r in rows:
        r.setdefault("best_thetap_UB", r["thetap_UB"])
        r.setdefault("best_theta_UB", r["theta_UB"])

    lp_tp_best = solve_k3_fourier_lp(orbits, h_tp_best, fdata)
    lp_th_best = solve_k3_fourier_lp(orbits, h_th_best, fdata)
    print("\n[Part A] FINAL Exact Optimal-Face Fixed Points on C_7^3 (k = 3, best LSE+CLARABEL UB):", flush=True)
    print(f"  M*^(3)(3, thetap) [BEST]       = {lp_tp_best['M_star_UB']:.8f} ({lp_tp_best['M_star_minus_v3']:+.6f}, {lp_tp_best['rel_gap_pct']:+.4f}%)", flush=True)
    print(f"  M*^(3)(3, theta)  [BEST]       = {lp_th_best['M_star_UB']:.8f} ({lp_th_best['M_star_minus_v3']:+.6f}, {lp_th_best['rel_gap_pct']:+.4f}%)", flush=True)

    # Compare to Chunk 15's exact k=2 distribution p2* weighted average of k=3!
    ch15_res = load_json_strict(os.path.join(CHUNK15_DIR, "results.json"))
    m2_3 = ch15_res["part_b_c7_d3"]["fixed_point_thetap"]["M_star_UB"]
    m3_2 = ch15_res["part_b_c7_d2_k3_pair_marginal_lp"]["M_star_UB"]
    m2_2 = ch15_res["part_b_c7_d2"]["fixed_point_thetap"]["M_star_UB"]
    print("\n  Direct Comparison:", flush=True)
    print(f"    M*^(2)(2) = {m2_2:.6f} ({100*(m2_2-VARTHETA_C7**2)/(VARTHETA_C7**2):+.4f}%)", flush=True)
    print(f"    M*^(3)(2) = {m3_2:.6f} ({100*(m3_2-VARTHETA_C7**2)/(VARTHETA_C7**2):+.4f}%)", flush=True)
    print(f"    M*^(2)(3) = {m2_3:.6f} ({100*(m2_3-v7_cube)/v7_cube:+.4f}%)", flush=True)
    print(f"    M*^(3)(3) = {lp_tp_best['M_star_UB']:.6f} ({lp_tp_best['rel_gap_pct']:+.4f}%)", flush=True)

    out = {
        "graph": "C_7^3",
        "k": 3,
        "vartheta_cube": v7_cube,
        "orbit_enumeration_meta": meta,
        "n_orbits": len(orbits),
        "n_clarabel_certified": len(clar_results),
        "clarabel_tids": clarabel_tids,
        "stats_thetap_UB": {
            "min": float(np.min(h_tp_best)),
            "median": float(np.median(h_tp_best)),
            "max": float(np.max(h_tp_best)),
            "uniform_3is_avg_3_plus_h": avg_unif_tp,
            "uniform_3is_rel_gap_pct": float(100.0 * (avg_unif_tp - v7_cube) / v7_cube),
        },
        "stats_theta_UB": {
            "min": float(np.min(h_th_best)),
            "median": float(np.median(h_th_best)),
            "max": float(np.max(h_th_best)),
        },
        "lp_thetap_lse": lp_tp_lse,
        "lp_theta_lse": lp_th_lse,
        "lp_thetap_best": lp_tp_best,
        "lp_theta_best": lp_th_best,
        "comparison": {
            "M_star_d2_k2": m2_2,
            "M_star_d2_k3": m3_2,
            "M_star_d3_k2": m2_3,
            "M_star_d3_k3": lp_tp_best["M_star_UB"],
            "delta_ratio_k3_over_k2_at_d3": float((v7_cube - lp_tp_best["M_star_UB"]) / (v7_cube - m2_3)),
            "delta_ratio_k3_over_k2_at_d2": float((VARTHETA_C7**2 - m3_2) / (VARTHETA_C7**2 - m2_2)),
        },
        "orbits_meta": orbits,
        "orbit_results": rows,
        "total_elapsed_s": round(time.time() - t0_all, 2),
    }
    out_path = os.path.join(DIR, "part_a_c7_d3_k3.json")
    save_json_strict(out_path, out, indent=2)
    print(f"[SAVED] {out_path} ({out['total_elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    main()
