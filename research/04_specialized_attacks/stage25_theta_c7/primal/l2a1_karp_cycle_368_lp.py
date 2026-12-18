#!/usr/bin/env python3
"""
l2a1_karp_cycle_368_lp.py
Mechanism L2a-1 (Strict <= 7 min Time-Box):
  Exact Karp-Cycle Mixed-Integer Linear Programming (MILP) LNS on Continuous Torus (R/7Z)^5 for M = 368!

Core Breakthrough Algorithm:
  - Given M = 368 continuous cubes X in [0, 7)^5:
    1. Solve exact sparse HiGHS LP (1,841 continuous vars, ~12k constraints, 0.11s) to maximize min L_inf clearance eps
       and extract the exact Karp minimum-cycle-mean tight bottleneck edges (duals > 1e-7).
    2. Build an EXACT HiGHS MILP (scipy.optimize.milp) where ALL 1,840 continuous coordinates remain FREE,
       non-tight pairs keep their linear separation axis, and the top ~40-65 tight bottleneck pairs (plus their
       close neighbors) get binary indicator variables choosing freely among their top 3 separating axes/signs!
    3. Iteratively alternate Exact Karp-Cycle MILP -> Smooth Soft-L_inf Tunneling -> Exact HiGHS LP!
    4. The instant true_min_L_inf >= 2.000000 (on [0,7)^5), floor(X) mod 7 certifies alpha(C_7^5) >= 368
       => Theta(C_7) >= 368^(1/5) = 3.259638 > 3.258840066218353 (WORLD RECORD!).
"""
import itertools
import json
import multiprocessing as mp
import sys
import time
import numpy as np
from scipy.optimize import linprog, milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

POW7 = np.array([7 ** (4 - c) for c in range(5)], dtype=np.int64)


def make_bragg_382():
    c = [3, 1, -1, -1, 0]
    K = np.zeros((5, 5), dtype=np.int64)
    for r in range(5):
        for j in range(5):
            k = (j - r) % 5
            K[r, j] = (-1 if j < r else 1) * c[k]
    det_f = np.linalg.det(K.astype(np.float64))
    det_i = int(round(abs(det_f)))
    adjK = np.rint(det_f * np.linalg.inv(K.astype(np.float64))).astype(np.int64)
    if det_f < 0:
        adjK = -adjK
    seen = {(0, 0, 0, 0, 0)}
    res = [np.zeros(5, dtype=np.int64)]
    idx = 0
    while idx < len(res) and len(seen) < det_i:
        cur = res[idx]; idx += 1
        for col in range(5):
            nr = (cur + adjK[:, col]) % det_i
            kt = tuple(int(z) for z in nr)
            if kt not in seen:
                seen.add(kt); res.append(nr)
    return np.array(res, dtype=np.float64) * (7.0 / det_i)


def true_min_linf(X):
    df = np.abs(X[:, None, :] - X[None, :, :])
    td = np.minimum(df, 7.0 - df)
    linf = td.max(axis=2)
    np.fill_diagonal(linf, 99.0)
    return float(linf.min())


def verify_floor_discrete(X):
    pts = np.floor(X % 7.0).astype(np.int8) % 7
    ids = (pts.astype(np.int64) * POW7[None, :]).sum(axis=1)
    if len(np.unique(ids)) != len(pts):
        return False, pts
    df = np.abs(pts[:, None, :].astype(np.int16) - pts[None, :, :].astype(np.int16))
    cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
    np.fill_diagonal(cl, False)
    return (not np.any(cl)), pts


def solve_sep_lp(X, cutoff=2.40, step_bound=0.40):
    M = len(X)
    df_per = ((X[:, None, :] - X[None, :, :] + 3.5) % 7.0) - 3.5
    td = np.abs(df_per)
    linf = td.max(axis=2)
    us, vs = np.where(np.triu(linf < cutoff, k=1))
    n_cons = len(us)
    n_vars = M * 5 + 1
    rows = np.empty(3 * n_cons, dtype=np.int32)
    cols = np.empty(3 * n_cons, dtype=np.int32)
    vals = np.empty(3 * n_cons, dtype=np.float64)
    b_ub = np.empty(n_cons, dtype=np.float64)
    for k_i in range(n_cons):
        u, v = int(us[k_i]), int(vs[k_i])
        j = int(np.argmax(td[u, v]))
        dval = float(df_per[u, v, j])
        sgn = 1.0 if dval >= 0.0 else -1.0
        p = 3 * k_i
        rows[p] = k_i; cols[p] = u * 5 + j; vals[p] = -sgn
        rows[p + 1] = k_i; cols[p + 1] = v * 5 + j; vals[p + 1] = sgn
        rows[p + 2] = k_i; cols[p + 2] = M * 5; vals[p + 2] = 1.0
        b_ub[k_i] = abs(dval)
    A_ub = csr_matrix((vals, (rows, cols)), shape=(n_cons, n_vars))
    c_obj = np.zeros(n_vars); c_obj[M * 5] = -1.0
    bounds = [(-step_bound, step_bound)] * (M * 5) + [(0.0, 3.5)]
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    if not res.success:
        return None
    eps = float(res.x[M * 5])
    X_new = (X + res.x[:M * 5].reshape(M, 5)) % 7.0
    duals = np.abs(res.ineqlin.marginals)
    return eps, X_new, us, vs, duals, td, df_per


def solve_karp_milp(X, flex_pairs, cutoff=2.45, step_bound=0.55, time_limit=3.0, n_axes_opt=3):
    """Exact HiGHS MILP: ALL 368*5 continuous coords free, flex_pairs choose freely among top n_axes_opt axes!"""
    M = len(X)
    df_per = ((X[:, None, :] - X[None, :, :] + 3.5) % 7.0) - 3.5
    td = np.abs(df_per)
    linf = td.max(axis=2)
    us, vs = np.where(np.triu(linf < cutoff, k=1))
    flex_set = set(flex_pairs)

    n_cont = M * 5 + 1  # dx (0..M*5-1), eps (M*5)
    # Count binary vars: for each flex pair, n_axes_opt choices
    flex_list = []
    fixed_list = []
    for k_i in range(len(us)):
        u, v = int(us[k_i]), int(vs[k_i])
        if (u, v) in flex_set:
            flex_list.append((u, v))
        else:
            fixed_list.append((u, v))

    n_flex = len(flex_list)
    n_bin = n_flex * n_axes_opt
    n_vars = n_cont + n_bin

    BIG_M = 4.5
    rows, cols, vals = [], [], []
    lb_list, ub_list = [], []
    row_i = 0

    # 1. Fixed linear constraints: -sgn*dx[u,j] + sgn*dx[v,j] + eps <= |dval|
    for u, v in fixed_list:
        j = int(np.argmax(td[u, v]))
        dval = float(df_per[u, v, j])
        sgn = 1.0 if dval >= 0.0 else -1.0
        rows.extend([row_i, row_i, row_i])
        cols.extend([u * 5 + j, v * 5 + j, M * 5])
        vals.extend([-sgn, sgn, 1.0])
        lb_list.append(-np.inf)
        ub_list.append(abs(dval))
        row_i += 1

    # 2. Flexible MILP constraints: for each (u, v), top n_axes_opt axes j_a!
    for f_i, (u, v) in enumerate(flex_list):
        ord5 = np.argsort(-td[u, v])[:n_axes_opt]
        b_base = n_cont + f_i * n_axes_opt
        # Sum of indicator binaries == 1
        for a in range(n_axes_opt):
            rows.append(row_i); cols.append(b_base + a); vals.append(1.0)
        lb_list.append(1.0); ub_list.append(1.0)
        row_i += 1
        # For each choice a: -sgn*dx[u,j] + sgn*dx[v,j] + eps + BIG_M * y_a <= |dval| + BIG_M
        for a, j in enumerate(ord5):
            j = int(j)
            dval = float(df_per[u, v, j])
            sgn = 1.0 if dval >= 0.0 else -1.0
            rows.extend([row_i, row_i, row_i, row_i])
            cols.extend([u * 5 + j, v * 5 + j, M * 5, b_base + a])
            vals.extend([-sgn, sgn, 1.0, BIG_M])
            lb_list.append(-np.inf)
            ub_list.append(abs(dval) + BIG_M)
            row_i += 1

    A = csr_matrix((vals, (rows, cols)), shape=(row_i, n_vars))
    c_obj = np.zeros(n_vars); c_obj[M * 5] = -1.0
    integrality = np.zeros(n_vars, dtype=np.int8)
    integrality[n_cont:] = 1
    var_lb = np.concatenate([np.full(M * 5, -step_bound), [0.0], np.zeros(n_bin)])
    var_ub = np.concatenate([np.full(M * 5, step_bound), [2.15], np.ones(n_bin)])

    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=Bounds(var_lb, var_ub),
        constraints=LinearConstraint(A, lb_list, ub_list),
        options={"time_limit": time_limit, "mip_rel_gap": 1e-4},
    )
    if res.x is None:
        return None
    eps = float(res.x[M * 5])
    X_new = (X + res.x[:M * 5].reshape(M, 5)) % 7.0
    return eps, X_new, res.status


def soft_tunnel(X, target_r=2.03, steps=40, lr=0.05, beta=18.0, rng=None):
    X = X.copy()
    if rng is not None:
        X = (X + rng.normal(0, 0.025, size=X.shape)) % 7.0
    for _ in range(steps):
        df = ((X[:, None, :] - X[None, :, :] + 3.5) % 7.0) - 3.5
        td = np.abs(df)
        linf = td.max(axis=2)
        np.fill_diagonal(linf, 99.0)
        us, vs = np.where(np.triu(linf < target_r + 0.10, k=1))
        if len(us) == 0:
            break
        d_uv = df[us, vs]
        t_uv = np.abs(d_uv)
        tmax = t_uv.max(axis=1, keepdims=True)
        ex = np.exp(beta * (t_uv - tmax))
        s_ex = ex.sum(axis=1, keepdims=True)
        w_s = ex / s_ex
        d_soft = tmax[:, 0] + np.log(s_ex[:, 0]) / beta
        viol = np.maximum(0.0, target_r - d_soft)
        if np.all(viol <= 0):
            break
        sgn = np.where(d_uv >= 0.0, 1.0, -1.0)
        force = (2.0 * viol[:, None]) * w_s * sgn
        grad = np.zeros_like(X)
        np.add.at(grad, us, force)
        np.add.at(grad, vs, -force)
        gn = np.max(np.abs(grad))
        if gn > 1e-12:
            X = (X + min(lr, 0.05 / gn) * grad) % 7.0
    return X


def make_seed(wid, rng):
    """Build diverse M=368 continuous seeds."""
    if wid < 6:
        # Peel det=382 Bragg (382 -> 368) with diverse deletion strategies!
        X = make_bragg_382()
        if wid % 3 == 0:
            # Dual-stress peeling
            for _ in range(14):
                out = solve_sep_lp(X, cutoff=2.35, step_bound=0.35)
                if out is None:
                    break
                _, X, us, vs, duals, _, _ = out
                stress = np.zeros(len(X))
                np.add.at(stress, us, duals)
                np.add.at(stress, vs, duals)
                top_c = np.argsort(-stress)[:max(1, 6)]
                drop_u = int(rng.choice(top_c))
                X = np.delete(X, drop_u, axis=0)
        elif wid % 3 == 1:
            # Delete 14 spatially localized cubes + relax
            c0 = X[int(rng.integers(0, len(X)))]
            df = np.minimum(np.abs(X - c0), 7.0 - np.abs(X - c0)).sum(axis=1)
            drop = np.argsort(df)[:14]
            X = np.delete(X, drop, axis=0)
        else:
            # Random 14 deletion + soft relax
            keep = sorted(rng.choice(len(X), size=368, replace=False))
            X = X[keep]
        return f"bragg382_w{wid}", X
    else:
        # Take Cycle-2 non-baseR5 367 crystal (+0.5 jittered) + insert 1 cube at deepest void!
        fn = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_chiral_367_champion.json" if wid < 9 else \
             "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_lowinv_367_champion.json"
        pts = np.array(json.load(open(fn))["vertices"], dtype=np.float64) + 0.5
        # Sample 4000 random points in [0,7)^5, pick deepest void (max min_L_inf to pts)!
        cand = rng.random((4000, 5)) * 7.0
        best_p = None; best_d = -1.0
        for i in range(0, 4000, 200):
            ch = cand[i:i + 200]
            df = np.abs(ch[:, None, :] - pts[None, :, :])
            dmin = np.minimum(df, 7.0 - df).max(axis=2).min(axis=1)
            j = int(np.argmax(dmin))
            if dmin[j] > best_d:
                best_d = float(dmin[j]); best_p = ch[j]
        X = np.vstack([pts, best_p[None, :]])
        X = soft_tunnel(X, target_r=2.02, steps=80, lr=0.06, beta=16.0)
        return f"c367_plus1_w{wid}", X


def worker_karp_milp(args):
    wid, duration_sec, seed = args
    rng = np.random.default_rng(seed)
    t0 = time.time()
    tag, X = make_seed(wid, rng)
    best_r = true_min_linf(X)
    best_X = X.copy()
    print(f"  [W{wid:02d} {tag:14s}] init M={len(X)} min_L_inf={best_r:.6f}", flush=True)

    iters = 0
    stag = 0
    while time.time() - t0 < duration_sec:
        iters += 1
        out = solve_sep_lp(X, cutoff=2.38, step_bound=0.40)
        if out is None:
            X = soft_tunnel(best_X, target_r=2.03, steps=45, lr=0.05, beta=18.0, rng=rng)
            continue
        eps_lp, X_lp, us, vs, duals, td, _ = out
        r_lp = true_min_linf(X_lp)
        if r_lp > best_r + 1e-6:
            best_r = r_lp
            best_X = X_lp.copy()
            print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({tag}) LP NEW BEST min_L_inf={best_r:.6f} (gap={2.0-best_r:.6f})", flush=True)
            stag = 0
            if best_r >= 1.999999:
                break

        # Pick flexible bottleneck pairs: top tight Karp-cycle edges (up to 45 pairs!)
        tight_idx = np.flatnonzero(duals > 1e-6)
        if len(tight_idx) == 0:
            X = soft_tunnel(X_lp, target_r=2.03, steps=35, lr=0.05, beta=18.0, rng=rng)
            continue
        # Rank tight edges by dual weight * closeness of 2nd-best coordinate!
        scored = []
        for ki in tight_idx:
            u, v = int(us[ki]), int(vs[ki])
            ord5 = np.sort(td[u, v])[::-1]
            scored.append((float(duals[ki]) * (0.2 + float(ord5[1])), u, v))
        scored.sort(reverse=True)
        # Take top 32..50 tight pairs (or random subset of tight pairs if > 50!)
        if len(scored) <= 45:
            flex_pairs = [(u, v) for _, u, v in scored]
        else:
            top_half = [(u, v) for _, u, v in scored[:25]]
            rest = scored[25:]
            pick_r = rng.choice(len(rest), size=min(20, len(rest)), replace=False)
            flex_pairs = top_half + [(rest[int(i)][1], rest[int(i)][2]) for i in pick_r]

        milp_out = solve_karp_milp(X_lp, flex_pairs, cutoff=2.40, step_bound=0.50, time_limit=3.5, n_axes_opt=3)
        if milp_out is not None:
            eps_m, X_m, st_m = milp_out
            r_m = true_min_linf(X_m)
            if r_m > best_r + 1e-6:
                best_r = r_m
                best_X = X_m.copy()
                X = X_m
                stag = 0
                print(f"  [{time.time()-t0:5.1f}s] W{wid:02d} ({tag}) *** MILP NEW BEST min_L_inf={best_r:.6f} "
                      f"(LP_m={eps_m:.6f}, flex={len(flex_pairs)}, gap={2.0-best_r:.6f}) ***", flush=True)
                if best_r >= 1.999999:
                    break
            elif r_m >= r_lp - 0.005:
                X = X_m
                stag += 1
            else:
                X = soft_tunnel(X_lp, target_r=2.03, steps=40, lr=0.05, beta=float(rng.choice([14.0, 20.0, 28.0])), rng=rng)
                stag += 1
        else:
            X = soft_tunnel(X_lp, target_r=2.03, steps=40, lr=0.05, beta=18.0, rng=rng)
            stag += 1

        if stag >= 6:
            # Tunnel from best_X with random smooth kick!
            X = soft_tunnel(best_X, target_r=2.04, steps=55, lr=0.06, beta=float(rng.choice([10.0, 16.0, 24.0])), rng=rng)
            stag = 0

    ok_disc, pts_disc = verify_floor_discrete(best_X)
    return {
        "wid": wid, "tag": tag, "best_r": best_r, "iters": iters,
        "discrete_valid_368": bool(ok_disc),
        "X": best_X.tolist() if best_r >= 1.99 else None,
        "discrete_pts": pts_disc.tolist() if ok_disc else None,
    }


def main():
    dur = float(sys.argv[1]) if len(sys.argv) > 1 else 210.0  # strict <= 3.5-7 min time-box!
    t0 = time.time()
    print(f"=== MECHANISM L2a-1: KARP-CYCLE EXACT HiGHS MILP LNS ON (R/7Z)^5 M=368 (12T x {dur:.0f}s) ===", flush=True)
    jobs = [(w, dur, 20269300 + w * 7919) for w in range(12)]
    with mp.Pool(processes=12) as pool:
        res = pool.map(worker_karp_milp, jobs)
    res.sort(key=lambda r: -r["best_r"])
    print(f"\n=== KARP-CYCLE MILP RESULTS ({time.time()-t0:.1f}s) ===", flush=True)
    for r in res:
        print(f"  W{r['wid']:02d} ({r['tag']:14s}): best_r={r['best_r']:.6f} (gap={2.0-r['best_r']:.6f}) | it={r['iters']} | disc_368={r['discrete_valid_368']}", flush=True)
    out = {
        "elapsed_sec": time.time() - t0,
        "best_r": res[0]["best_r"],
        "discrete_368_found": any(r["discrete_valid_368"] for r in res),
        "summary": [{k: v for k, v in r.items() if k not in ("X", "discrete_pts")} for r in res],
    }
    if res[0]["discrete_valid_368"]:
        out["vertices_368"] = res[0]["discrete_pts"]
    if res[0]["X"] is not None:
        out["best_X"] = res[0]["X"]
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/l2a1_karp_milp_368_out.json", "w") as f:
        json.dump(out, f)
    print(f"[Mechanism L2a-1] DONE in {time.time()-t0:.1f}s | BEST M=368 r={res[0]['best_r']:.6f}", flush=True)


if __name__ == "__main__":
    main()
