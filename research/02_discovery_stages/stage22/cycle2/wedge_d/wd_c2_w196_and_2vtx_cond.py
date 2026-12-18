r"""Exact Non-boxtimes-Closed 2-Vertex Conditioned Lovasz theta & Schrijver theta' Suite:
  1. C_7^2 (49v): ALL 7 B_2-orbits (exact CLARABEL + certified dual lambda_max).
  2. C_7^3 (343v): ALL 16 B_3-orbits (SCS + certified dual lambda_max).
  3. W_196 = W_{(1,2,3)}({0,1,2,3}) (196v): BOTH 1-vtx orbits AND ALL 226 exact Aut(W_196)
     2-vtx non-edge pair orbits (SCS + certified dual lambda_max).
  4. C_7^{1..4}: Exact Thm D1-KCOND universal lower-bound table across ALL k=1 and k=2 orbits.

Uses at most 6 single-threaded CPU workers (<= 8 thread cap) and certifies EVERY upper bound
independently via exact eigenvalue lambda_max(Z) of a dual-feasible matrix Z >= 1 on diag + non-edges.
"""

import concurrent.futures
import itertools
import json
import math
import os
import time
import numpy as np
import cvxpy as cp

C_PI7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * C_PI7 / (1.0 + C_PI7)


def is_adj_c7d(u, v):
    if u == v:
        return False
    for a, b in zip(u, v):
        d = (a - b) % 7
        if d not in (0, 1, 6):
            return False
    return True


def solve_schrijver_certified(verts, use_nonneg=True, solver="SCS", eps=1e-6, max_iters=6000):
    r"""Solve Lovasz theta (use_nonneg=False) or Schrijver theta' (use_nonneg=True) on induced subgraph
    of C_7^d on verts, returning (primal_val, certified_dual_ub, status)."""
    m = len(verts)
    if m == 0:
        return 0.0, 0.0, "trivial"
    v_arr = np.array(verts, dtype=np.int8)
    d = v_arr.shape[1]
    adj = np.ones((m, m), dtype=bool)
    for ax in range(d):
        diff = (v_arr[:, ax][:, None] - v_arr[:, ax][None, :]) % 7
        adj &= (diff <= 1) | (diff == 6)
    np.fill_diagonal(adj, False)
    e_i, e_j = np.nonzero(np.triu(adj, 1))

    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(e_i) > 0:
        cons.append(X[e_i, e_j] == 0)
    if use_nonneg:
        cons.append(X >= 0)

    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    if solver == "CLARABEL":
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    else:
        prob.solve(solver=cp.SCS, eps=eps, max_iters=max_iters)

    # Construct 100% rigorous dual-feasible Z with Z_{ij} >= 1 on diag and non-edges!
    Z = np.ones((m, m), dtype=np.float64)
    idx_c = 2
    if len(e_i) > 0:
        ye = cons[idx_c].dual_value
        Z[e_i, e_j] -= 0.5 * ye
        Z[e_j, e_i] -= 0.5 * ye
        idx_c += 1
    if use_nonneg:
        U = cons[idx_c].dual_value
        U = np.maximum(0.5 * (U + U.T), 0.0)
        # Keep U only on diagonal and non-edges (it's free on edges anyway, and >= 0 on non-edges & diag)
        Z += U
    Z = 0.5 * (Z + Z.T)
    # Double-check dual feasibility rigorously: Z >= 1 on diag and non-edges
    if use_nonneg:
        assert float(np.min(Z[~adj])) >= 1.0 - 1e-12
    else:
        assert float(np.max(np.abs(Z[~adj] - 1.0))) < 1e-12
    cert_ub = float(np.max(np.linalg.eigvalsh(Z)))
    return float(prob.value), cert_ub, str(prob.status)


def worker_c73_orbit(args):
    u, verts_rem = args
    t0 = time.time()
    val_t, ub_t, st_t = solve_schrijver_certified(verts_rem, use_nonneg=False, solver="SCS", eps=1e-6, max_iters=6000)
    val_p, ub_p, st_p = solve_schrijver_certified(verts_rem, use_nonneg=True, solver="SCS", eps=1e-6, max_iters=6000)
    return {
        "u": list(u),
        "n_rem": len(verts_rem),
        "val_2_plus_theta": 2.0 + val_t,
        "cert_ub_2_plus_theta": 2.0 + ub_t,
        "st_theta": st_t,
        "val_2_plus_theta_prime": 2.0 + val_p,
        "cert_ub_2_plus_theta_prime": 2.0 + ub_p,
        "st_theta_prime": st_p,
        "elapsed_s": time.time() - t0,
    }


def worker_w196_pair(args):
    idx, u, v, verts_rem = args
    t0 = time.time()
    val_p, ub_p, st_p = solve_schrijver_certified(verts_rem, use_nonneg=True, solver="SCS", eps=1e-6, max_iters=6000)
    return {
        "orbit_id": idx,
        "u": list(u),
        "v": list(v),
        "layers": [(u[0] + 2 * u[1] + 3 * u[2]) % 7, (v[0] + 2 * v[1] + 3 * v[2]) % 7],
        "n_rem": len(verts_rem),
        "val_2_plus_theta_prime": 2.0 + val_p,
        "cert_ub_2_plus_theta_prime": 2.0 + ub_p,
        "status": st_p,
        "elapsed_s": time.time() - t0,
    }


def main():
    os.environ["OPENBLAS_NUM_THREADS"] = "1"
    os.environ["OMP_NUM_THREADS"] = "1"
    os.environ["MKL_NUM_THREADS"] = "1"
    t_all = time.time()
    out = {}

    # =========================================================================
    # 1. C_7^2 exact 2-vertex conditioned theta & theta' (all 7 B_2-orbits)
    # =========================================================================
    print("=== PART 1: C_7^2 Exact 2-Vertex Conditioned theta & theta' (7 orbits) ===", flush=True)
    verts2 = list(itertools.product(range(7), repeat=2))
    u_reps2 = [(0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    c72_res = []
    for u in u_reps2:
        rem = [v for v in verts2 if v != (0, 0) and v != u and not is_adj_c7d(v, (0, 0)) and not is_adj_c7d(v, u)]
        vt, ubt, stt = solve_schrijver_certified(rem, use_nonneg=False, solver="CLARABEL")
        vp, ubp, stp = solve_schrijver_certified(rem, use_nonneg=True, solver="CLARABEL")
        c72_res.append({
            "u": list(u),
            "n_rem": len(rem),
            "val_2_plus_theta": 2.0 + vt,
            "cert_ub_2_plus_theta": 2.0 + ubt,
            "val_2_plus_theta_prime": 2.0 + vp,
            "cert_ub_2_plus_theta_prime": 2.0 + ubp,
        })
        print(f"  C7^2 u={u}: m={len(rem):2d}, 2+th={2+ubt:.8f}, 2+th'={2+ubp:.8f}", flush=True)
    max_c72_th = max(r["cert_ub_2_plus_theta"] for r in c72_res)
    max_c72_thp = max(r["cert_ub_2_plus_theta_prime"] for r in c72_res)
    print(f"  => C_7^2 CERTIFIED MAX: 2+theta <= {max_c72_th:.8f}, 2+theta' <= {max_c72_thp:.8f}", flush=True)
    out["C7_2"] = {"max_2vtx_theta": max_c72_th, "max_2vtx_theta_prime": max_c72_thp, "orbits": c72_res}

    # =========================================================================
    # 2. C_7^3 exact 2-vertex conditioned theta & theta' (all 16 B_3-orbits)
    # =========================================================================
    print("\n=== PART 2: C_7^3 Exact 2-Vertex Conditioned theta & theta' (16 orbits, 6 workers) ===", flush=True)
    verts3 = list(itertools.product(range(7), repeat=3))
    u_reps3 = [
        t for t in itertools.combinations_with_replacement(range(4), 3) if any(x >= 2 for x in t)
    ]
    assert len(u_reps3) == 16
    tasks3 = []
    for u in u_reps3:
        rem = [v for v in verts3 if v != (0, 0, 0) and v != u and not is_adj_c7d(v, (0, 0, 0)) and not is_adj_c7d(v, u)]
        tasks3.append((u, rem))

    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as ex:
        c73_res = list(ex.map(worker_c73_orbit, tasks3))
    for r in c73_res:
        print(
            f"  C7^3 u={tuple(r['u'])}: m={r['n_rem']:3d}, 2+th<={r['cert_ub_2_plus_theta']:.6f} "
            f"(p={r['val_2_plus_theta']:.6f}), 2+th'<={r['cert_ub_2_plus_theta_prime']:.6f} "
            f"(p={r['val_2_plus_theta_prime']:.6f}) [{r['elapsed_s']:.1f}s]",
            flush=True,
        )
    max_c73_th = max(r["cert_ub_2_plus_theta"] for r in c73_res)
    max_c73_thp = max(r["cert_ub_2_plus_theta_prime"] for r in c73_res)
    print(
        f"  => C_7^3 CERTIFIED MAX ({time.time()-t0:.1f}s): 2+theta <= {max_c73_th:.6f}, "
        f"2+theta' <= {max_c73_thp:.6f} (vs theta^3={THETA_C7**3:.6f}, 1+th'=36.347977)",
        flush=True,
    )
    out["C7_3"] = {"max_2vtx_theta": max_c73_th, "max_2vtx_theta_prime": max_c73_thp, "orbits": c73_res}

    # =========================================================================
    # 3. W_196: 1-vtx (both orbits) + ALL 226 exact Aut(W_196) 2-vtx pair orbits
    # =========================================================================
    print("\n=== PART 3: W_196 Exact 1-Vtx (2 orbits) & Exhaustive 2-Vtx (226 orbits, 6 workers) ===", flush=True)
    w196 = [v for v in itertools.product(range(7), repeat=3) if (v[0] + 2 * v[1] + 3 * v[2]) % 7 in (0, 1, 2, 3)]
    assert len(w196) == 196

    w196_1vtx = []
    for r, u0 in [(0, (0, 0, 0)), (1, (1, 0, 0))]:
        rem = [v for v in w196 if v != u0 and not is_adj_c7d(v, u0)]
        vt, ubt, stt = solve_schrijver_certified(rem, use_nonneg=False, solver="SCS", eps=1e-7, max_iters=8000)
        vp, ubp, stp = solve_schrijver_certified(rem, use_nonneg=True, solver="SCS", eps=1e-7, max_iters=8000)
        w196_1vtx.append({
            "layer": r,
            "u": list(u0),
            "n_rem": len(rem),
            "val_1_plus_theta": 1.0 + vt,
            "cert_ub_1_plus_theta": 1.0 + ubt,
            "val_1_plus_theta_prime": 1.0 + vp,
            "cert_ub_1_plus_theta_prime": 1.0 + ubp,
        })
        print(f"  W_196 1-vtx layer r={r} (m={len(rem)}): 1+th<={1+ubt:.7f}, 1+th'<={1+ubp:.7f}", flush=True)

    # Canonicalize all non-edge pairs under Aut(W_196) = H_0 x Z_2 (98 automorphisms)
    def canon_pair_w196(a, b):
        cands = []
        for x, y in ((a, b), (b, a)):
            rx = (x[0] + 2 * x[1] + 3 * x[2]) % 7
            if rx in (2, 3):
                x = ((3 - x[0]) % 7, (-x[1]) % 7, (-x[2]) % 7)
                y = ((3 - y[0]) % 7, (-y[1]) % 7, (-y[2]) % 7)
                rx = 3 - rx
            y2 = ((y[0] - x[0] + rx) % 7, (y[1] - x[1]) % 7, (y[2] - x[2]) % 7)
            cands.append(((rx, 0, 0), y2))
        return min(cands)

    pair_orbs = {}
    for u in [(0, 0, 0), (1, 0, 0)]:
        for v in w196:
            if v != u and not is_adj_c7d(u, v):
                cpair = canon_pair_w196(u, v)
                if cpair not in pair_orbs:
                    pair_orbs[cpair] = (u, v)
    orb_list = sorted(pair_orbs.items())
    assert len(orb_list) == 226

    tasks_w196 = []
    for idx, (cpair, (u, v)) in enumerate(orb_list):
        rem = [w for w in w196 if w != u and w != v and not is_adj_c7d(w, u) and not is_adj_c7d(w, v)]
        tasks_w196.append((idx, u, v, rem))

    t0 = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as ex:
        w196_2vtx = list(ex.map(worker_w196_pair, tasks_w196))
    w196_2vtx.sort(key=lambda r: -r["cert_ub_2_plus_theta_prime"])
    best_w = w196_2vtx[0]
    min_w = w196_2vtx[-1]
    print(
        f"  => W_196 ALL 226 2-vtx pair orbits solved in {time.time()-t0:.1f}s:\n"
        f"     CERTIFIED MAX 2 + theta' <= {best_w['cert_ub_2_plus_theta_prime']:.7f} "
        f"(primal={best_w['val_2_plus_theta_prime']:.7f}) at u={best_w['u']}, v={best_w['v']}, layers={best_w['layers']}, m={best_w['n_rem']}\n"
        f"     MIN across 226 orbits     = {min_w['cert_ub_2_plus_theta_prime']:.7f} at u={min_w['u']}, v={min_w['v']}, m={min_w['n_rem']}",
        flush=True,
    )
    print("  Top 5 W_196 2-vtx orbits:", flush=True)
    for r in w196_2vtx[:5]:
        print(f"    u={r['u']} v={r['v']} layers={r['layers']} m={r['n_rem']}: 2+th'<={r['cert_ub_2_plus_theta_prime']:.7f} (p={r['val_2_plus_theta_prime']:.7f})", flush=True)
    out["W_196"] = {
        "1vtx": w196_1vtx,
        "n_2vtx_orbits": len(w196_2vtx),
        "max_2vtx_theta_prime_cert_ub": best_w["cert_ub_2_plus_theta_prime"],
        "max_2vtx_theta_prime_primal": best_w["val_2_plus_theta_prime"],
        "min_2vtx_theta_prime_cert_ub": min_w["cert_ub_2_plus_theta_prime"],
        "top10_orbits": w196_2vtx[:10],
        "worst_orbit": best_w,
    }

    # =========================================================================
    # 4. Exact Thm D1-KCOND Table across C_7^{1..4} (k=1 and ALL k=2 orbits)
    # =========================================================================
    print("\n=== PART 4: Exact Thm D1-KCOND Universal Lower Bounds (C_7^{1..4}) ===", flush=True)
    kcond_table = []
    for d in [1, 2, 3, 4]:
        n = 7 ** d
        delta0 = 3 ** d
        th_d = THETA_C7 ** d
        lb_k1 = 1.0 + (1.0 - delta0 / n) * th_d
        # Exact min |N[0] u N[u]| and max |N[0] u N[u]| over all u notin N[0]:
        # Wait: |N[0] cap N[u]| = prod_{j=1}^d c_1d(u_j) where c_1d(0)=3, c_1d(+-1)=2, c_1d(+-2)=1, c_1d(+-3)=0!
        c1d = {0: 3, 1: 2, 2: 1, 3: 0}
        u_reps = [t for t in itertools.combinations_with_replacement(range(4), d) if any(x >= 2 for x in t)]
        min_ov = min(math.prod(c1d[x] for x in u) for u in u_reps)
        max_ov = max(math.prod(c1d[x] for x in u) for u in u_reps)
        max_union = 2 * delta0 - min_ov  # disjoint worst-case = 2*3^d when u has a +-3 coord!
        min_union = 2 * delta0 - max_ov  # e.g. u = (0,...,0,2) has overlap 3^{d-1}!
        lb_k2_universal = 2.0 + (1.0 - max_union / n) * th_d
        lb_k2_max_orbit = 2.0 + (1.0 - min_union / n) * th_d
        row = {
            "d": d,
            "n": n,
            "delta0": delta0,
            "theta_d": th_d,
            "k1_lb": lb_k1,
            "k2_universal_lb_all_u": lb_k2_universal,
            "k2_sharpest_orbit_lb_u0002": lb_k2_max_orbit,
            "k2_max_union_size": max_union,
            "k2_min_union_size": min_union,
        }
        kcond_table.append(row)
        print(
            f"  d={d}: theta^d={th_d:.6f} | k=1 lb={lb_k1:.6f} | "
            f"k=2 ALL-u lb={lb_k2_universal:.6f} | k=2 u=(0..0,2) lb={lb_k2_max_orbit:.6f}",
            flush=True,
        )
    out["D1_KCOND"] = kcond_table
    out["total_elapsed_s"] = time.time() - t_all

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage22/cycle2/wedge_d/wd_c2_w196_and_2vtx_cond.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved all 2-vtx & W_196 results to {out_path} ({time.time()-t_all:.1f}s)", flush=True)


if __name__ == "__main__":
    main()
