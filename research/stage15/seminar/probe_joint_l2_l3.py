#!/usr/bin/env python3
"""Round 1 Deep Probe: Joint (A, Q) optimization, Kerdock coset unions, and Quadric/Cubic varieties."""

import json
import math
import time
import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26 = 3258840066218353.0 / 1e15


def build_grid(m):
    return np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T


def canon_deltas(m):
    t = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T
    t = t[np.any(t != 0, axis=1)]
    fnz = np.argmax(t != 0, axis=1)
    return t[t[np.arange(len(t)), fnz] == 1]


def count_total_edges_f(f_vals, u_coords, deltas, pows):
    """Exact total number of colliding edges (u, u+delta) in C_7^{m+r} for graph (u, f(u))."""
    edges = 0
    bad_dirs = 0
    for d in deltas:
        v_idx = ((u_coords + d[None, :]) % 7) @ pows
        df = (f_vals[v_idx] - f_vals) % 7
        c = int(np.sum(np.all((df <= 1) | (df == 6), axis=1)))
        if c > 0:
            bad_dirs += 1
            edges += c
    return edges, bad_dirs


def check_c7_indep_exact(pts):
    pts = np.asarray(pts, dtype=np.int8) % 7
    M, d = pts.shape
    if M <= 1:
        return True
    for i in range(0, M, 512):
        end = min(M, i + 512)
        blk = pts[i:end]
        rem = pts[i:]
        m = np.ones((end - i, len(rem)), dtype=bool)
        for ax in range(d):
            diff = np.abs(blk[:, None, ax] - rem[None, :, ax])
            m &= (diff <= 1) | (diff == 6)
            if not np.any(m):
                break
        for r in range(end - i):
            m[r, r] = False
        if np.any(m):
            return False
    return True


def spectral_audit(pts, d):
    pts = np.asarray(pts, dtype=np.int64) % 7
    M = len(pts)
    grid = np.zeros((7,) * d, dtype=np.float64)
    grid[tuple(pts.T)] = 1.0
    F = np.fft.fftn(grid)
    P = np.abs(F) ** 2
    P_ac = P.copy()
    P_ac[(0,) * d] = 0.0
    maxF_M = math.sqrt(float(np.max(P_ac))) / M
    coords = np.array(np.meshgrid(*([np.arange(7)] * d), indexing="ij")).reshape(d, -1).T
    hw = np.sum(coords != 0, axis=1)
    n3 = np.sum((coords == 3) | (coords == 4), axis=1)
    P_flat = P.ravel()
    ac_tot = (7.0 ** d) * M - M * M
    e_012 = float(np.sum(P_flat[(hw > 0) & (n3 == 0)]))
    e_12 = float(np.sum(P_flat[(hw == 1) | (hw == 2)]))
    lov = (THETA ** d) * M - M * M
    eff = ((7.0 ** d) * lov / e_012) ** (1.0 / d) if e_012 > 0 else 0.0
    return dict(M=M, rate=M ** (1.0 / d), maxF_M=maxF_M, ac1d2d=100.0 * e_12 / ac_tot, effMult=eff)


def main():
    t0 = time.time()
    rng = np.random.default_rng(2026)

    # 1. Joint (A, Q_3) SA on d=6 (m=4, r=2) and d=8 (m=5, r=3):
    # Can ANY nonlinear f(u) = A u + c * Q(u) (cubic or arbitrary 1D/2D table) beat linear's edge count?
    # Note: linear [6, 4]_7 min edges = 1 * 7^4 = 2,401 (bad_dirs=1).
    # linear [8, 5]_7 min edges = 2 * 7^5 = 33,614 (bad_dirs=2).
    print("--- Test 1: Joint (A, nonlinear Q) SA minimizing total conflict edges ---")
    for m, r, target_lin_edges in [(4, 2, 2401), (5, 3, 33614)]:
        N = 7 ** m
        u_coords = build_grid(m)
        pows = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
        deltas = canon_deltas(m)
        # Parameterize f(u) = (u @ A + phi(u) * v) mod 7 where phi(u) = P(w.u) or cubic form!
        # Wait: let's optimize (A, P(0..6), w, v) AND ALSO general cubic polynomial (A, c3) on m=4, r=2!
        # First: 1D-table shift (A, w, v, s[0..6]) minimizing total conflict edges!
        best_edges = 10 ** 9
        best_info = None
        for restart in range(25):
            A = rng.integers(0, 7, size=(m, r))
            w = rng.integers(0, 7, size=m)
            if np.all(w == 0):
                w[0] = 1
            v = rng.integers(0, 7, size=r)
            s = rng.integers(0, 7, size=7)
            s[0] = 0
            def eval_e(A, w, v, s):
                wu = (u_coords @ w) % 7
                f = (u_coords @ A + np.outer(s[wu], v)) % 7
                # Fast vectorized check across all deltas at once!
                # Wait: since s(wu) only depends on wu and wd = w.delta, we ONLY need to check 7 values of t for each delta!
                y = (deltas @ A) % 7  # (D, r)
                wd = (deltas @ w) % 7  # (D,)
                tot = 0
                for t in range(7):
                    ds = (s[(t + wd) % 7] - s[t])[:, None] * v[None, :]
                    yy = (y + ds) % 7
                    tot += int(np.sum(np.all((yy <= 1) | (yy == 6), axis=1)))
                return tot * (N // 7)
            cur_e = eval_e(A, w, v, s)
            for step in range(400):
                mode = int(rng.integers(0, 3))
                if mode == 0:
                    i, j = int(rng.integers(0, m)), int(rng.integers(0, r))
                    old = A[i, j]; A[i, j] = rng.integers(0, 7)
                    ne = eval_e(A, w, v, s)
                    if ne <= cur_e or rng.random() < 0.05: cur_e = ne
                    else: A[i, j] = old
                elif mode == 1:
                    t = int(rng.integers(1, 7))
                    old = s[t]; s[t] = rng.integers(0, 7)
                    ne = eval_e(A, w, v, s)
                    if ne <= cur_e or rng.random() < 0.05: cur_e = ne
                    else: s[t] = old
                else:
                    j = int(rng.integers(0, r))
                    old = v[j]; v[j] = rng.integers(0, 7)
                    ne = eval_e(A, w, v, s)
                    if ne <= cur_e or rng.random() < 0.05: cur_e = ne
                    else: v[j] = old
            if cur_e < best_edges:
                best_edges = cur_e
                best_info = (np.any(s != 0), s.tolist(), v.tolist())
        print(f"  (m={m}, r={r}) 1D-shift joint SA best_edges={best_edges} (vs linear={target_lin_edges}), nonzero_s={best_info}")

    # 2. Test full 2-coord / cubic polynomial f(u) = A u + Q_3(u) on d=6 (m=4, r=2) minimizing edges!
    # Wait: include ALL quadratic + cubic terms? Let's test 2-var polynomial s(w1.u, w2.u) + A u!
    m, r = 4, 2
    u4 = build_grid(4)
    d4 = canon_deltas(4)
    best_e_2d = 10 ** 9
    best_nonzero_2d = 10 ** 9
    for restart in range(20):
        A = rng.integers(0, 7, size=(4, 2))
        w1 = np.array([1, 0, 0, 0])
        w2 = np.array([0, 1, 0, 0])
        # s_tab: (7, 7, 2) table on (u0, u1)!
        s_tab = rng.integers(0, 7, size=(7, 7, 2))
        y4 = (d4 @ A) % 7
        d0 = d4[:, 0]; d1 = d4[:, 1]
        def eval_2d(y4_loc, s_loc):
            # sum over t0, t1 in 0..6 of colliding deltas (total * 49)
            tot = 0
            for t0 in range(7):
                for t1 in range(7):
                    ds = s_loc[(t0 + d0) % 7, (t1 + d1) % 7] - s_loc[t0, t1]
                    yy = (y4_loc + ds) % 7
                    tot += int(np.sum(np.all((yy <= 1) | (yy == 6), axis=1)))
            return tot * 49
        # Start from pure linear s=0 + linear SA, or small s perturbation
        s_tab[:] = 0
        cur_e = eval_2d(y4, s_tab)
        for step in range(450):
            if rng.random() < 0.4:
                i, j = int(rng.integers(0, 4)), int(rng.integers(0, 2))
                old = A[i, j]; A[i, j] = rng.integers(0, 7)
                ny = (d4 @ A) % 7
                ne = eval_2d(ny, s_tab)
                if ne <= cur_e or rng.random() < 0.05: cur_e, y4 = ne, ny
                else: A[i, j] = old
            else:
                t0_i, t1_i, c_i = int(rng.integers(0, 7)), int(rng.integers(0, 7)), int(rng.integers(0, 2))
                old = s_tab[t0_i, t1_i, c_i]; s_tab[t0_i, t1_i, c_i] = rng.integers(0, 7)
                ne = eval_2d(y4, s_tab)
                if ne <= cur_e or rng.random() < 0.05: cur_e = ne
                else: s_tab[t0_i, t1_i, c_i] = old
        is_nl = not np.all((s_tab - s_tab[0:1, :, :] - s_tab[:, 0:1, :] + s_tab[0:1, 0:1, :]) % 7 == 0)
        best_e_2d = min(best_e_2d, cur_e)
        if is_nl:
            best_nonzero_2d = min(best_nonzero_2d, cur_e)
    print(f"  (m=4, r=2) 2D-table (u0,u1) joint SA best_edges={best_e_2d} (nonlinear_best={best_nonzero_2d}, vs linear=2401)")

    # 3. Test Kerdock-style coset unions at d=8 (m=4 -> 2,401; m=3 -> 343) and d=6 (m=2 -> 49):
    print("\n--- Test 2: Linear & Nonlinear Kerdock Cosets of [8,4]_7 (2401) & [8,3]_7 (343) ---")
    # Find a bad=0 [8, 4]_7 code (A in F_7^{4x4})
    d4 = canon_deltas(4)
    A84 = None
    for _ in range(1000):
        cand = rng.integers(0, 7, size=(4, 4))
        y = (d4 @ cand) % 7
        if np.sum(np.all((y <= 1) | (y == 6), axis=1)) == 0:
            A84 = cand
            break
    print(f"  Found bad=0 [8,4]_7 code: {A84 is not None}")
    if A84 is not None:
        # Check how many rigid cosets L + s pack!
        # Wait: two cosets (0, s1) and (0, s2) collide iff (s2 - s1) in {e - A*d : d in {0,+-1}^4, e in {0,+-1}^4}!
        # Compute exact forbidden difference set in F_7^4 (size 2401)!
        b4 = np.array(np.meshgrid(*([np.array([0, 1, 6])] * 4), indexing="ij")).reshape(4, -1).T  # 81
        y_all = (b4 @ A84) % 7  # 81 x 4
        diffs = (b4[:, None, :] - y_all[None, :, :]) % 7  # 81 x 81 x 4
        pows4 = np.array([343, 49, 7, 1])
        forb = np.unique((diffs.reshape(-1, 4)) @ pows4)
        print(f"  [8,4]_7 coset quotient (N=2401): forbidden diff count = {len(forb)}/2401 (deg={len(forb)-1})")
        # Greedy MIS on this 2401-vertex Cayley graph (need >= 6 for 14,406 > 12,721!)
        forb_mask = np.zeros(2401, dtype=bool)
        forb_mask[forb] = True
        best_k = 0
        for _ in range(40):
            alive = np.ones(2401, dtype=bool)
            chosen = []
            for s_idx in rng.permutation(2401):
                if not alive[s_idx]:
                    continue
                chosen.append(int(s_idx))
                # mark s + forb
                s_vec = np.array([(s_idx // 343) % 7, (s_idx // 49) % 7, (s_idx // 7) % 7, s_idx % 7])
                bad_nb = ((diffs.reshape(-1, 4) + s_vec[None, :]) % 7) @ pows4
                alive[bad_nb] = False
            best_k = max(best_k, len(chosen))
        print(f"  [8,4]_7 max rigid cosets (greedy): K={best_k} -> M={best_k*2401} (need 6 = 14,406)")

    # 4. Test Quadratic/Cubic Hypersurface Varieties in F_7^6 (target > 1,109) and F_7^8 (target > 12,127)
    print("\n--- Test 3: Quadratic/Cubic Hypersurface Varieties {x in F_7^d : Q(x) in T} ---")
    u6 = build_grid(6)  # 117,649 x 6
    # Try quadric Q(x) = x0*x1 + x2*x3 + x4*x5 mod 7, or sum x_i^2, or cubic sum x_i^3 in {0, 1}
    q_hyper = (u6[:,0]*u6[:,1] + u6[:,2]*u6[:,3] + u6[:,4]*u6[:,5]) % 7
    c_cubic = np.sum(u6 ** 3, axis=1) % 7
    for lbl, sub_pts in [
        ("quad_hyper_0", u6[q_hyper == 0]),
        ("cubic_sum_0", u6[c_cubic == 0]),
    ]:
        # Sample degree in C_7^6
        # Check exact avg_deg on 1000 sample pts
        sub_set = set(map(tuple, sub_pts.tolist()))
        b6_small = build_grid(1)
        # Just check pairwise against sub_set using 3^6 = 729 offsets on 300 random vertices!
        offs = np.array(np.meshgrid(*([np.array([0, 1, 6])] * 6), indexing="ij")).reshape(6, -1).T
        offs = offs[np.any(offs != 0, axis=1)]
        degs = []
        for idx in rng.choice(len(sub_pts), size=300, replace=False):
            pt = sub_pts[idx]
            nbs = (pt[None, :] + offs) % 7
            cnt = sum(1 for nb in map(tuple, nbs.tolist()) if nb in sub_set)
            degs.append(cnt)
        mean_d = float(np.mean(degs))
        print(f"  d=6 [{lbl}] |V|={len(sub_pts)}, avg_deg_in_V={mean_d:.2f} (Caro-Wei ~ {len(sub_pts)/(mean_d+1):.1f} vs 1,109)")

    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
