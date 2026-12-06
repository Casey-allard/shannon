#!/usr/bin/env python3
"""Quick (<4s) check of non-block |B_bad|=1 (d=6) and |B_bad|=2 (d=8) punctured s(u) exact K=2,3 CP-SAT + greedy."""

import time
import numpy as np
from ortools.sat.python import cp_model


def canon_deltas(m):
    t = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T
    t = t[np.any(t != 0, axis=1)]
    fnz = np.argmax(t != 0, axis=1)
    return t[t[np.arange(len(t)), fnz] == 1]


def build_grid(m):
    return np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T


def main():
    t0 = time.time()
    rng = np.random.default_rng(77)
    for m, r, target_nb, target_M in [(4, 2, 5, 1109), (5, 3, 4, 12127)]:
        deltas = canon_deltas(m)
        A_found = None
        for _ in range(3000):
            A = rng.integers(0, 7, size=(m, r))
            if np.any(np.all(A == 0, axis=1)) or np.any(np.all(A == 0, axis=0)):
                continue
            y = (deltas @ A) % 7
            bad_idx = np.where(np.all((y <= 1) | (y == 6), axis=1))[0]
            if 0 < len(bad_idx) <= target_nb:
                wts = np.sum(deltas[bad_idx] != 0, axis=1) + np.sum(y[bad_idx] != 0, axis=1)
                if int(np.min(wts)) >= 3:  # non-degenerate, non-isolated
                    A_found = A.copy()
                    break
        if A_found is None:
            print(f"(m={m}, r={r}) no minwt>=3 found in 3000 trials")
            continue
        d_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T
        e_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * r), indexing="ij")).reshape(r, -1).T
        y_full = (d_full @ A_found) % 7
        pows_r = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
        E_s = np.bincount(((e_full[:, None, :] - y_full[None, :, :]) % 7).reshape(-1, r) @ pows_r, minlength=7 ** r)
        all_shifts_r = build_grid(r)
        top_s = all_shifts_r[np.argsort(E_s[1:])[:2] + 1]
        sh_pool = np.vstack([np.zeros((1, r), dtype=np.int64), top_s])
        # Exact K=2 CP-SAT on m=4,r=2 (2401*2 vars) or exact E(s) report
        print(f"(m={m}, r={r}) minwt>=3 |B_bad|={int((E_s[0]-1)//2)}, min_{{s!=0}}|E(s)|={int(np.min(E_s[1:]))}, zero_cos={int(np.sum(E_s[1:]==0))}")
        if m == 5:
            # Exact 2-color FFT Hoffman bound on 7^5 = 16,807 freqs!
            xi5 = build_grid(5)
            bad_full = d_full[np.all((y_full <= 1) | (y_full == 6), axis=1)]
            bad_nz = bad_full[np.any(bad_full != 0, axis=1)]
            s1 = top_s[0]
            e_s1 = d_full[np.all(((y_full + s1[None, :]) % 7 <= 1) | ((y_full + s1[None, :]) % 7 == 6), axis=1)]
            omega = np.exp(2j * np.pi / 7.0)
            lam_in = np.sum(np.cos(2.0 * np.pi * ((xi5 @ bad_nz.T) % 7) / 7.0), axis=1)
            lam_cr = np.sum(omega ** ((xi5 @ e_s1.T) % 7), axis=1)
            # Symmetric 2-block matrix with +1 at xi=0 and edge weights (-a on intra, -b on cross)
            # Wait: at xi!=0, max eig of [[ -a*lam_in, -b*lam_cr ], [ -b*conj(lam_cr), -a*lam_in ]] = -a*lam_in + b*|lam_cr|
            # Normalize so at xi=0, max eig of [[ 1-a*deg_in, 1-b*deg_cr ], [ 1-b*deg_cr, 1-a*deg_in ]] <= mu, wait simpler:
            # Use standard Hoffman for K=2: choose alpha=1, beta>0 minimizing max_{xi!=0} (-alpha*lam_in - beta*Re?)
            # Actually exact 2x2 Hermitian eigvalsh for parameter (a, b, d_disj)!
            from scipy.optimize import minimize
            e_cr_nz = e_s1[np.any(e_s1 != 0, axis=1)]
            has_0 = bool(np.any(np.all(e_s1 == 0, axis=1)))
            lam_cr_nz = np.sum(omega ** ((xi5 @ e_cr_nz.T) % 7), axis=1) if len(e_cr_nz) > 0 else np.zeros(len(xi5))
            def hoff_val(params):
                a, b, w0 = abs(params[0]), abs(params[1]), abs(params[2])
                d_in = -a * lam_in
                c_cr = -w0 - b * lam_cr_nz
                # max eig of 2x2 Hermitian [[d_in, c_cr], [conj(c_cr), d_in]] is d_in + |c_cr| (and at xi=0 add 2!)
                vals = d_in + np.abs(c_cr)
                vals[0] = 2.0 - a * len(bad_nz) - w0 - b * len(e_cr_nz)
                # wait: at xi=0, matrix is [[1 - a*deg_in, 1 - w0 - b*deg_cr], [1 - w0 - b*deg_cr, 1 - a*deg_in]]
                # whose max eig is 1 - a*deg_in + |1 - w0 - b*deg_cr|!
                vals[0] = (1.0 - a * len(bad_nz)) + abs(1.0 - w0 - b * len(e_cr_nz))
                return float(np.max(vals))
            res = minimize(hoff_val, [0.2, 0.2, 0.5], method="Powell")
            ub_cnt = res.fun * (7 ** 5)
            print(f"  d=8 K=2 exact FFT Hoffman UB = {ub_cnt:.1f} / 16807 ({res.fun:.4f}, vs {target_M})")
        if m == 4:
            u_coords = build_grid(m)
            pows = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
            for K_cp in [2, 3]:
                model = cp_model.CpModel()
                sh = sh_pool[:K_cp]
                x = [[model.NewBoolVar(f"x_{u}_{c}") for c in range(K_cp)] for u in range(7**m)]
                for u in range(7**m):
                    model.Add(sum(x[u][c] for c in range(K_cp)) <= 1)
                for c1 in range(K_cp):
                    for c2 in range(c1, K_cp):
                        sd = (sh[c2] - sh[c1]) % 7
                        bad_ds = d_full[np.all(((y_full + sd[None, :]) % 7 <= 1) | ((y_full + sd[None, :]) % 7 == 6), axis=1)]
                        for dd in bad_ds:
                            if np.all(dd == 0): continue
                            v_arr = ((u_coords + dd[None, :]) % 7) @ pows
                            for u in range(7**m):
                                v = int(v_arr[u])
                                if c1 == c2 and u >= v: continue
                                model.Add(x[u][c1] + x[v][c2] <= 1)
                model.Maximize(sum(x[u][c] for u in range(7**m) for c in range(K_cp)))
                solver = cp_model.CpSolver()
                solver.parameters.max_time_in_seconds = 1.5
                solver.parameters.num_search_workers = 8
                st = solver.Solve(model)
                print(f"  d=6 K={K_cp} CP-SAT: {solver.StatusName(st)} obj={solver.ObjectiveValue():.0f} ub={solver.BestObjectiveBound():.0f} (vs {target_M})")
    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
