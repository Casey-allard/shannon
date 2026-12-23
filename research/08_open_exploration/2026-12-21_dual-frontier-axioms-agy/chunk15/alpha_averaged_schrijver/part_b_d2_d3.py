#!/usr/bin/env python3
"""Part B (d = 2, 3) — Complete exact orbit atlas for C_7^2 (7 orbits) and
C_7^3 (16 orbits), exact optimal-face LP + fixed-point M*(d), plus exact
averaged k = 3 test on C_7^2 (ALL k = 3 orbits!) and symmetric/diverse k = 3
orbits on C_7^3.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from collections import Counter, defaultdict

import numpy as np

DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, DIR)

from fourier_lp import build_fourier_data, solve_fixed_point, solve_optimal_face_lp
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


def canon_triple_c7(S: tuple[tuple[int, ...], ...], n: int = 7) -> tuple:
    """Exact canonical representative of a 3-IS {a, b, c} under Aut(C_n^d) = Z_n^d rtimes B_d."""
    d = len(S[0])
    # Try all 3 choices of anchor -> translate to 0, then apply all B_d elements
    best = None
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    for anchor in S:
        shifted = [tuple((x[k] - anchor[k]) % n for k in range(d)) for x in S if x != anchor]
        for p in perms:
            for s in signs:
                mapped = sorted(
                    tuple((s[k] * v[p[k]]) % n for k in range(d))
                    for v in shifted
                )
                cand = tuple(mapped)
                if best is None or cand < best:
                    best = cand
    return best


def run_d2_d3():
    t0_all = time.time()
    v7 = vartheta_cn(7)
    out = {"vartheta_C7": v7}

    for d in [2, 3]:
        print(f"=== C_7^{d} Complete 2-Step Orbit Atlas (vartheta^{d} = {v7**d:.8f}) ===", flush=True)
        fdata = build_fourier_data(7, d)
        u_orbs = fdata["u_orbs"]
        sizes = fdata["sizes"]
        expected = {2: 7, 3: 16}[d]
        assert len(u_orbs) == expected, (d, len(u_orbs))

        orbit_rows = []
        theta_ubs = []
        thetap_ubs = []
        thetap_lbs = []
        witness_dir = os.path.join(DIR, f"witnesses_c7_d{d}")
        os.makedirs(witness_dir, exist_ok=True)

        for u in u_orbs:
            trf = Exact2StepTransform(7, u)
            if d == 2:
                rt = solve_clarabel_raw_2step(trf, False)
                rp = solve_clarabel_raw_2step(trf, True)
                solver_tag = "CLARABEL_RAW"
            else:
                # For C_7^3, check CLARABEL when tiny (n_ne <= 4000), else ultra-tight LSE
                if trf.n_ne <= 4500 and trf.tot_block_vars <= 2500:
                    rt = solve_clarabel_raw_2step(trf, False)
                    rp = solve_clarabel_raw_2step(trf, True)
                    solver_tag = "CLARABEL_RAW"
                else:
                    # Run high-precision LSE L-BFGS-B + active-set theta' (matches CLARABEL to ~1e-6!)
                    rt = solve_lse_dual(
                        trf, False,
                        tau_schedule=[(0.5, 60), (0.1, 80), (0.02, 100), (0.005, 120), (0.001, 120), (0.0003, 100)],
                        verbose=False,
                    )
                    rp = solve_lse_dual(
                        trf, True,
                        init_w_e=np.array(rt["witness_w_e"]),
                        activeset_cfg=[(0.1, 80, 2000), (0.025, 100, 3000), (0.006, 120, 4000), (0.002, 120, 6000), (0.0006, 100, 8000)],
                        verbose=False,
                    )
                    solver_tag = "LSE_LBFGSB_ACTIVESET"

            # Save full raw witness JSON
            wfile = f"c7_d{d}_{''.join(map(str, u))}.json"
            with open(os.path.join(witness_dir, wfile), "w", encoding="utf-8") as f:
                json.dump({
                    "graph": f"C_7^{d}",
                    "u": list(u),
                    "solver": solver_tag,
                    "invariants": trf.invariants,
                    "theta": {
                        "UB": rt["UB"], "LB": rt["LB"], "gap": rt["gap"],
                        "dual_check": rt["dual_check"], "primal_check": rt["primal_check"],
                        "primal_residuals": rt["primal_residuals"],
                        "witness_w_e": rt["witness_w_e"],
                        "witness_z_tilde_orbits": rt["witness_z_tilde_orbits"],
                    },
                    "thetap": {
                        "UB": rp["UB"], "LB": rp["LB"], "gap": rp["gap"],
                        "dual_check": rp["dual_check"], "primal_check": rp["primal_check"],
                        "primal_residuals": rp["primal_residuals"],
                        "witness_w_e": rp["witness_w_e"],
                        "witness_y_ne_nonzero": rp["witness_y_ne_nonzero"],
                        "witness_z_tilde_orbits": rp["witness_z_tilde_orbits"],
                    },
                }, f, allow_nan=False)

            ref = v7**d - 2.0
            row = {
                "u": list(u),
                "orb_size": int(sizes[u_orbs.index(u)]),
                "g_name": trf.invariants["g_name"],
                "m": trf.m,
                "n_e": trf.n_e,
                "n_ne": trf.n_ne,
                "solver": solver_tag,
                "witness_file": f"witnesses_c7_d{d}/{wfile}",
                "theta_UB": rt["UB"],
                "theta_LB": rt["LB"],
                "thetap_UB": rp["UB"],
                "thetap_LB": rp["LB"],
                "sch_gap_est": rt["UB"] - rp["UB"],
                "sch_gap_rig_LB": rt["LB"] - rp["UB"],
                "drop_thetap_UB": rp["UB"] - ref,
                "elapsed_s": round(rt["elapsed_s"] + rp["elapsed_s"], 2),
            }
            orbit_rows.append(row)
            theta_ubs.append(rt["UB"])
            thetap_ubs.append(rp["UB"])
            thetap_lbs.append(rp["LB"])
            print(
                f"  u={u} |orb|={row['orb_size']:3d} m={row['m']:3d} ({solver_tag:20s}) "
                f"theta={rt['UB']:.6f} thetap={rp['UB']:.6f} drop={row['drop_thetap_UB']:+.6f} "
                f"sch={row['sch_gap_est']:.6f} ({row['elapsed_s']}s)",
                flush=True,
            )

        # Solve optimal-face LPs & fixed points!
        M_v = v7**d
        lp_uncon = solve_optimal_face_lp(fdata, thetap_ubs, M_v, mode="unconstrained")
        lp_lov_face = solve_optimal_face_lp(fdata, thetap_ubs, M_v, mode="lovasz_face")
        lp_sch_at_v = solve_optimal_face_lp(fdata, thetap_ubs, M_v, mode="schrijver_psd")
        lp_sch_no_nn = solve_optimal_face_lp(fdata, thetap_ubs, M_v, mode="lovasz_psd_no_nn")
        fp_sch = solve_fixed_point(fdata, thetap_ubs, m_lo=2.0, m_hi=M_v, mode="schrijver_psd")
        fp_sch_theta = solve_fixed_point(fdata, theta_ubs, m_lo=2.0, m_hi=M_v, mode="schrijver_psd")

        print(f"  --- Optimal-Face Summary C_7^{d} (vartheta^{d} = {M_v:.6f}) ---", flush=True)
        print(f"    (i)   unconstrained:          2 + max = {lp_uncon['bound_2_plus_avg']:.6f} (vs v^d: {lp_uncon['bound_2_plus_avg']-M_v:+.6f})", flush=True)
        print(f"    (ii)  lovasz_face (at v^d):   2 + avg = {lp_lov_face['bound_2_plus_avg']:.6f} (vs v^d: {lp_lov_face['bound_2_plus_avg']-M_v:+.6f})", flush=True)
        print(f"    (iii) schrijver_psd (at v^d): 2 + avg = {lp_sch_at_v['bound_2_plus_avg']:.6f} (vs v^d: {lp_sch_at_v['bound_2_plus_avg']-M_v:+.6f})", flush=True)
        print(f"    (iii*)fixed point M*(thetap): {fp_sch['M_star']:.6f} (UB={fp_sch['M_star_UB']:.6f}, vs v^d: {fp_sch['M_star_UB']-M_v:+.6f})", flush=True)
        print(f"    (iii*)fixed point M*(theta):  {fp_sch_theta['M_star']:.6f} (UB={fp_sch_theta['M_star_UB']:.6f}, vs v^d: {fp_sch_theta['M_star_UB']-M_v:+.6f})", flush=True)
        print(f"    p* has_zero={fp_sch['lp_at_UB']['p_has_zero']:.4f}, full_supp={fp_sch['lp_at_UB']['p_full_support']:.4f}", flush=True)
        for item in fp_sch["lp_at_UB"]["p_top_orbits"][:6]:
            print(f"      u={item['u']} p={item['p']:.5f} h={item['h']:.6f}", flush=True)

        out[f"c7_d{d}"] = {
            "d": d,
            "vartheta_d": M_v,
            "n_orbits": len(u_orbs),
            "sum_orb_sizes": int(np.sum(sizes)),
            "orbits": orbit_rows,
            "lp_unconstrained": lp_uncon,
            "lp_lovasz_face_at_v_d": lp_lov_face,
            "lp_schrijver_psd_at_v_d": lp_sch_at_v,
            "lp_lovasz_psd_no_nn_at_v_d": lp_sch_no_nn,
            "fixed_point_thetap": fp_sch,
            "fixed_point_theta": fp_sch_theta,
        }

    # Exact ALL k=3 orbits on C_7^2!
    print("=== C_7^2 COMPLETE k = 3 Orbit Atlas ===", flush=True)
    # Enumerate all 2-subsets {0, u} and third vertex v non-adj to both 0 and u
    k3_orbs_2d = {}
    pts_2d = list(itertools.product(range(7), repeat=2))
    non_adj_0 = [u for u in pts_2d if max(min(x, 7 - x) for x in u) >= 2]
    for u in non_adj_0:
        for v in non_adj_0:
            if v <= u:
                continue
            if max(dist_cn(u[k], v[k], 7) for k in range(2)) <= 1:
                continue
            key = canon_triple_c7(((0, 0), u, v), 7)
            if key not in k3_orbs_2d:
                k3_orbs_2d[key] = ((0, 0), key[0], key[1])

    print(f"  Total Aut(C_7^2) k=3 IS orbits: {len(k3_orbs_2d)}", flush=True)
    k3_2d_rows = []
    for key in sorted(k3_orbs_2d.keys()):
        S = k3_orbs_2d[key]
        rt = solve_clarabel_full_graph(7, S, False)
        rp = solve_clarabel_full_graph(7, S, True)
        k3_2d_rows.append({
            "S": [list(a) for a in S],
            "m": rt["m"],
            "theta": rt["val"],
            "thetap": rp["val"],
            "sch_gap": rt["val"] - rp["val"],
            "bound_3_plus_thetap": 3.0 + rp["val"],
        })
    max_t3 = max(r["thetap"] for r in k3_2d_rows)
    max_th3 = max(r["theta"] for r in k3_2d_rows)
    min_t3 = min(r["thetap"] for r in k3_2d_rows)
    print(
        f"  C_7^2 k=3: {len(k3_2d_rows)} orbits, thetap in [{min_t3:.6f}, {max_t3:.6f}], "
        f"3 + max(thetap) = {3.0 + max_t3:.6f} (vs v7^2={v7**2:.6f}, alpha=10!)",
        flush=True,
    )
    out["c7_d2_k3_all_orbits"] = {
        "n_orbits": len(k3_2d_rows),
        "min_thetap": min_t3,
        "max_thetap": max_t3,
        "max_theta": max_th3,
        "bound_unconstrained_3_plus_max_thetap": 3.0 + max_t3,
        "orbits": k3_2d_rows,
    }

    # Exact k=3 averaged test on C_7^2 over optimal-face pair marginals?
    # Note: for ANY I in C_7^2 of size M, 3 + max_S thetap(H_S) = 10.0 ALREADY matches alpha(C_7^2) = 10!
    # Also run diverse C_7^3 k=3 orbits (including Chunk 11's 11 symmetric triples + 10 random triples)
    print("=== C_7^3 k = 3 Representative Orbits (exact/LSE) ===", flush=True)
    # Build C_7^3 k=3 exact solver using unreduced or fast LSE on |V| ~ 260
    def solve_c7_3_k3_lse(S: tuple[tuple[int, ...], ...]) -> dict:
        verts = []
        for pt in itertools.product(range(7), repeat=3):
            if any(max(dist_cn(pt[k], a[k], 7) for k in range(3)) <= 1 for a in S):
                continue
            verts.append(pt)
        m = len(verts)
        v_arr = np.array(verts, dtype=np.int32)
        diff = np.abs(v_arr[:, None, :] - v_arr[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        A = (np.max(diff, axis=2) <= 1) & (~np.eye(m, dtype=bool))
        ei, ej = np.nonzero(np.triu(A, k=1))
        ni, nj = np.nonzero(np.triu((~A) & (~np.eye(m, dtype=bool)), k=1))
        from scipy.optimize import minimize
        D = np.ones((m, m), dtype=np.float64)
        # First theta
        w = np.zeros(len(ei))
        best_th = float("inf")
        best_w = w.copy()
        for tau, mit in [(0.5, 40), (0.08, 60), (0.015, 60), (0.004, 60)]:
            def obj_t(z):
                nonlocal best_th, best_w
                D.fill(1.0); D[ei, ej] = 1.0 - z; D[ej, ei] = 1.0 - z
                ev, Q = np.linalg.eigh(D)
                lm = float(ev[-1]); ew = np.exp((ev - lm) / tau); den = float(np.sum(ew))
                Qp = Q * np.sqrt(ew / den)
                if lm < best_th: best_th = lm; best_w = z.copy()
                return lm + tau * math.log(den), -2.0 * np.sum(Qp[ei] * Qp[ej], axis=1)
            res = minimize(obj_t, w, method="L-BFGS-B", jac=True, options={"maxiter": mit, "maxcor": 15})
            w = res.x
        # Then active-set theta'
        y = np.zeros(len(ni))
        act = np.zeros(len(ni), dtype=bool)
        best_tp = best_th
        for tau, mit, madd in [(0.08, 50, 1500), (0.02, 60, 2500), (0.005, 60, 3500)]:
            D.fill(1.0); D[ei, ej] = 1.0 - w; D[ej, ei] = 1.0 - w; D[ni, nj] = 1.0 + y; D[nj, ni] = 1.0 + y
            ev, Q = np.linalg.eigh(D); lm = float(ev[-1]); ew = np.exp((ev - lm) / tau)
            Qp = Q * np.sqrt(ew / float(np.sum(ew)))
            gx_ne = np.sum(Qp[ni] * Qp[nj], axis=1)
            cand = np.nonzero((~act) & (gx_ne < -1e-6))[0]
            if len(cand) > madd:
                top = np.argpartition(-gx_ne[cand], -madd)[-madd:]
                act[cand[top]] = True
            else:
                act[cand] = True
            A_idx = np.nonzero(act)[0]
            n_e = len(ei)
            x = np.concatenate([w, y[A_idx]])
            bnds = [(None, None)] * n_e + [(0.0, None)] * len(A_idx)
            yw = y.copy()
            ai_r, aj_r = ni[A_idx], nj[A_idx]
            def obj_p(z):
                nonlocal best_tp
                wc = z[:n_e]; yc = np.maximum(0.0, z[n_e:])
                yw[A_idx] = yc
                D.fill(1.0); D[ei, ej] = 1.0 - wc; D[ej, ei] = 1.0 - wc
                D[ni, nj] = 1.0 + yw; D[nj, ni] = 1.0 + yw
                ev, Q = np.linalg.eigh(D); lm = float(ev[-1]); ew = np.exp((ev - lm) / tau); den = float(np.sum(ew))
                Qp = Q * np.sqrt(ew / den)
                if lm < best_tp: best_tp = lm
                g_e = -2.0 * np.sum(Qp[ei] * Qp[ej], axis=1)
                g_n = 2.0 * np.sum(Qp[ai_r] * Qp[aj_r], axis=1)
                return lm + tau * math.log(den), np.concatenate([g_e, g_n])
            res = minimize(obj_p, x, method="L-BFGS-B", jac=True, bounds=bnds, options={"maxiter": mit, "maxcor": 15})
            w = res.x[:n_e]
            y[A_idx] = np.maximum(0.0, res.x[n_e:])
        return {"m": m, "theta_UB": best_th, "thetap_UB": best_tp, "sch_gap": best_th - best_tp, "bound_3_plus_thetap": 3.0 + best_tp}

    c7_d3_k3_triples = [
        ((0,0,0), (2,2,2), (5,5,5)),
        ((0,0,0), (2,2,2), (4,4,4)),
        ((0,0,0), (3,3,3), (5,5,5)),
        ((0,0,0), (0,0,2), (0,0,5)),
        ((0,0,0), (0,2,2), (0,5,5)),
        ((0,0,0), (3,3,3), (0,0,2)),
        ((0,0,0), (0,0,2), (2,2,0)),
        ((0,0,0), (1,2,3), (2,4,6)),
        ((0,0,0), (1,2,3), (3,6,2)),
        ((0,0,0), (0,2,3), (2,5,6)),
        ((0,0,0), (1,1,2), (3,4,5)),
        ((0,0,0), (0,3,3), (3,0,3)),
    ]
    k3_3d_rows = []
    for S in c7_d3_k3_triples:
        r = solve_c7_3_k3_lse(S)
        r["S"] = [list(a) for a in S]
        r["drop_vs_v7cube_minus_3"] = r["thetap_UB"] - (v7**3 - 3.0)
        k3_3d_rows.append(r)
        print(f"  S={S}: m={r['m']} theta={r['theta_UB']:.5f} thetap={r['thetap_UB']:.5f} drop={r['drop_vs_v7cube_minus_3']:+.5f} sch={r['sch_gap']:.5f}", flush=True)
    out["c7_d3_k3_samples"] = k3_3d_rows

    out["total_elapsed_s"] = round(time.time() - t0_all, 2)
    out_path = os.path.join(DIR, "part_b_d2_d3.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"[SAVED] {out_path} ({out['total_elapsed_s']}s)", flush=True)


if __name__ == "__main__":
    run_d2_d3()
