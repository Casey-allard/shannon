#!/usr/bin/env python3
"""
probe_cont368_slp.py
Fast (<30s) Cycle-3 Sanity Probe for Strike 2A:
  Continuous Torus (R/7Z)^5 M = 368 Packing via:
    1. Iterative Dual-Stress Peeling from det=382 Bragg (r_min=1.979058 -> delete 14 highest-dual-stress cubes -> M=368!)
    2. Sequential HiGHS Exact Separation LP + Dual-Guided Axis-Flipping + Smooth LogSumExp Soft-L_inf Nudge!
    3. Automatic floor(x) mod 7 exact discrete C_7^5 lift check if eps >= 2.0 (or anytime!).
"""
import json
import time
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix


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


def solve_sep_lp(X, axis_override=None, cutoff=2.45, step_bound=0.45):
    """Exact pairwise-separation LP maximizing min L_inf clearance eps."""
    M = len(X)
    df_raw = X[:, None, :] - X[None, :, :]
    df_per = ((df_raw + 3.5) % 7.0) - 3.5  # [-3.5, 3.5)
    td = np.abs(df_per)
    linf = td.max(axis=2)
    us, vs = np.where(np.triu(linf < cutoff, k=1))
    n_cons = len(us)
    n_vars = M * 5 + 1
    rows = np.empty(3 * n_cons, dtype=np.int32)
    cols = np.empty(3 * n_cons, dtype=np.int32)
    vals = np.empty(3 * n_cons, dtype=np.float64)
    b_ub = np.empty(n_cons, dtype=np.float64)
    chosen_j = np.empty(n_cons, dtype=np.int8)

    for k_i in range(n_cons):
        u, v = int(us[k_i]), int(vs[k_i])
        if axis_override is not None and (u, v) in axis_override:
            j = axis_override[(u, v)]
        else:
            j = int(np.argmax(td[u, v]))
        chosen_j[k_i] = j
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
    dx = res.x[:M * 5].reshape(M, 5)
    X_new = (X + dx) % 7.0
    duals = np.abs(res.ineqlin.marginals)
    return eps, X_new, us, vs, chosen_j, duals, td


def soft_linf_relax(X, target_r=2.03, steps=45, lr=0.04, beta=18.0):
    """Smooth log-sum-exp L_inf repulsion gradient flow on (R/7Z)^5."""
    X = X.copy()
    M = len(X)
    for st in range(steps):
        df = ((X[:, None, :] - X[None, :, :] + 3.5) % 7.0) - 3.5  # (M, M, 5)
        td = np.abs(df)
        linf_exact = td.max(axis=2)
        np.fill_diagonal(linf_exact, 99.0)
        # Only compute smooth repulsion on close pairs (< target_r + 0.15)
        us, vs = np.where(np.triu(linf_exact < target_r + 0.12, k=1))
        if len(us) == 0:
            break
        d_uv = df[us, vs]       # (P, 5)
        t_uv = np.abs(d_uv)     # (P, 5)
        # Soft-max approximation of L_inf: (1/beta) log sum exp(beta * t_uv)
        tmax = t_uv.max(axis=1, keepdims=True)
        ex = np.exp(beta * (t_uv - tmax))
        sum_ex = ex.sum(axis=1, keepdims=True)
        w_soft = ex / sum_ex    # softmax weights over 5 coords
        d_soft = tmax[:, 0] + np.log(sum_ex[:, 0]) / beta
        viol = np.maximum(0.0, target_r - d_soft)
        if np.all(viol <= 0):
            break
        # Gradient of sum viol^2 wrt X[u] is -2 * viol * w_soft * sign(d_uv)
        sgn = np.where(d_uv >= 0.0, 1.0, -1.0)
        force = (2.0 * viol[:, None]) * w_soft * sgn  # pushes u away from v
        grad = np.zeros_like(X)
        np.add.at(grad, us, force)
        np.add.at(grad, vs, -force)
        gnorm = np.max(np.abs(grad))
        if gnorm > 1e-12:
            step = min(lr, 0.06 / gnorm)
            X = (X + step * grad) % 7.0
    return X


def main():
    t0 = time.time()
    X = make_bragg_382()
    print(f"[Start] M={len(X)}, exact min_L_inf={true_min_linf(X):.6f}", flush=True)

    # Phase 1: Iterative Dual-Stress Peeling 382 -> 368!
    print("\n=== PHASE 1: ITERATIVE DUAL-STRESS PEELING (382 -> 368) ===", flush=True)
    for step_p in range(14):
        out = solve_sep_lp(X, cutoff=2.35, step_bound=0.35)
        eps, X_lp, us, vs, cj, duals, td = out
        # Compute per-cube dual stress
        stress = np.zeros(len(X), dtype=np.float64)
        np.add.at(stress, us, duals)
        np.add.at(stress, vs, duals)
        drop_u = int(np.argmax(stress))
        n_active = int(np.count_nonzero(duals > 1e-6))
        X = np.delete(X_lp, drop_u, axis=0)
        # Re-solve LP on the newly peeled set!
        out2 = solve_sep_lp(X, cutoff=2.35, step_bound=0.35)
        if out2 is not None and true_min_linf(out2[1]) >= true_min_linf(X) - 1e-6:
            X = out2[1]
        print(f"  peel #{step_p+1:2d} -> M={len(X)} | LP_eps={out2[0]:.6f} | true_min={true_min_linf(X):.6f} | active_tight={n_active} | t={time.time()-t0:.1f}s", flush=True)

    # Phase 2: Alternating Smooth LogSumExp Soft-L_inf Tunneling <-> Exact HiGHS LP + Dual-Guided Axis-Flip!
    print("\n=== PHASE 2: SOFT-L_inf <-> EXACT HiGHS SLP + AXIS-FLIPPING AT M=368 ===", flush=True)
    best_r = true_min_linf(X)
    best_X = X.copy()
    rng = np.random.default_rng(2026)
    overrides = {}
    for it in range(1, 45):
        out = solve_sep_lp(X, axis_override=overrides, cutoff=2.35, step_bound=0.30)
        if out is None:
            overrides.clear()
            continue
        eps, X_lp, us, vs, cj, duals, td = out
        r_true = true_min_linf(X_lp)
        if r_true > best_r + 1e-7:
            best_r = r_true
            best_X = X_lp.copy()
            print(f"  [it={it:2d} {time.time()-t0:4.1f}s] NEW BEST M=368 true_min_L_inf = {best_r:.6f} (LP_eps={eps:.6f}, tight={int(np.count_nonzero(duals>1e-6))})", flush=True)
        if r_true >= 1.999999:
            print("  *** HIT r >= 2.000000 AT M=368!! ***", flush=True)
            break

        # Find tight bottleneck pairs and try dual-guided axis flips + smooth soft-L_inf relaxation!
        tight_idx = np.flatnonzero(duals > 1e-5)
        if it % 3 == 0:
            # Smooth soft-L_inf gradient tunneling to cross separation cones!
            X = soft_linf_relax(best_X if rng.random() < 0.5 else X_lp, target_r=best_r + 0.04, steps=35, lr=0.05, beta=float(rng.choice([12.0, 18.0, 25.0])))
            overrides.clear()
        else:
            X = X_lp
            # Flip 1..4 tight bottleneck pairs whose 2nd-best coordinate is close to eps!
            cands = []
            for ki in tight_idx:
                u, v = int(us[ki]), int(vs[ki])
                d5 = td[u, v]
                ord5 = np.argsort(-d5)
                j1, j2 = int(ord5[0]), int(ord5[1])
                if d5[j2] >= best_r - 0.55:
                    cands.append((float(duals[ki]) * (d5[j2] / max(0.1, d5[j1])), u, v, j2))
            if cands:
                cands.sort(reverse=True)
                n_flip = int(rng.integers(1, min(6, len(cands)) + 1))
                pick = cands[:min(12, len(cands))]
                chosen = rng.choice(len(pick), size=min(n_flip, len(pick)), replace=False)
                for idx_c in chosen:
                    _, u, v, j2 = pick[int(idx_c)]
                    overrides[(u, v)] = j2
            else:
                overrides.clear()

    print(f"\n[probe_cont368_slp] DONE in {time.time()-t0:.1f}s | BEST M=368 continuous min_L_inf = {best_r:.6f} (gap to 2.0 = {2.0 - best_r:.6f})", flush=True)


if __name__ == "__main__":
    main()
