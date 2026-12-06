#!/usr/bin/env python3
"""Round 2 Closures (<8s):
(i) Partial-domain / non-polynomial punctured s(u) on non-block-direct-sum [d, m]_7 bases (d=6,7,8).
(ii) Non-singleton FiberPhaseCode (|fiber(u)| > 1 with u-varying geometries) on d=6 (m=3,r=3), d=7 (m=4,r=3), d=8 (m=4,r=4).
"""

import math
import time
import numpy as np
from ortools.sat.python import cp_model

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WAVE26 = 3258840066218353.0 / 1e15


def build_grid(m):
    return np.array(np.meshgrid(*([np.arange(7, dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T


def canon_deltas(m):
    t = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T
    t = t[np.any(t != 0, axis=1)]
    fnz = np.argmax(t != 0, axis=1)
    return t[t[np.arange(len(t)), fnz] == 1]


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


def find_nonblock_minbad_A(m, r, n_trials, rng):
    """Find a full-rank, all-nonzero-rows A in F_7^{m x r} with minimum |B_bad| > 0 (and non-degenerate minwt)."""
    deltas = canon_deltas(m)
    best = None
    for _ in range(n_trials):
        A = rng.integers(0, 7, size=(m, r))
        if np.any(np.all(A == 0, axis=1)) or np.any(np.all(A == 0, axis=0)):
            continue
        y = (deltas @ A) % 7
        bad_idx = np.where(np.all((y <= 1) | (y == 6), axis=1))[0]
        nb = len(bad_idx)
        if nb == 0:
            continue
        wts = np.sum(deltas[bad_idx] != 0, axis=1) + np.sum(y[bad_idx] != 0, axis=1)
        min_wt = int(np.min(wts))
        score = (nb, -min_wt)
        if best is None or score < best[0]:
            best = (score, A.copy(), deltas[bad_idx], y[bad_idx])
    return best


def test_partial_punctured_s(m, r, A, target_M, rng):
    """Test arbitrary pointwise SA / greedy non-polynomial s(u) in F_7^r on partial U subset F_7^m
    AND test K-shift CP-SAT/FFT on non-block-direct-sum base A.
    """
    N = 7 ** m
    d = m + r
    u_coords = build_grid(m)
    pows = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    deltas = canon_deltas(m)
    d_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T
    e_full = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * r), indexing="ij")).reshape(r, -1).T
    y_full = (d_full @ A) % 7
    pows_r = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    E_s = np.bincount(((e_full[:, None, :] - y_full[None, :, :]) % 7).reshape(-1, r) @ pows_r, minlength=7 ** r)
    min_Es = int(np.min(E_s[1:]))
    zero_cos = int(np.sum(E_s[1:] == 0))

    # Pointwise non-polynomial greedy + SA on s: F_7^m -> F_7^r maximizing independent |U|!
    # Start from linear s = 0, then iteratively pick vertex u and assign shift s(u) minimizing conflicts,
    # and take MIS on the induced graph!
    f_lin = (u_coords @ A) % 7
    # Build neighbor table of F_7^m (each u has 3^m - 1 neighbors)
    nbr_offsets = d_full[np.any(d_full != 0, axis=1)]  # (3^m - 1, m)
    nbrs = np.zeros((N, len(nbr_offsets)), dtype=np.int32)
    for k_i, off in enumerate(nbr_offsets):
        nbrs[:, k_i] = ((u_coords + off[None, :]) % 7) @ pows

    # Fast greedy pointwise packing of (u, f(u)) across ALL 7^r shifts per u?
    # Actually: sequential greedy + 2 passes of 1-vertex recoloring!
    # Wait: For any vertex u, picking shift c in F_7^r is legal with already-placed neighbors iff
    # for all placed v = u + delta, (f_v - (f_lin[u] + c)) not in {0, 1, 6}^r!
    # We test 1) Best K-color shifts (top 4 lowest-E(s) shifts), 2) Unrestricted 7^r shifts!
    all_shifts_r = build_grid(r)
    top_s_idx = np.argsort(E_s[1:])[:min(6, 7 ** r - 1)] + 1
    cand_shifts = np.vstack([np.zeros((1, r), dtype=np.int64), all_shifts_r[top_s_idx]])

    best_U_k = 0
    best_pts = None
    for mode_name, shift_pool in [("top_K7_shifts", cand_shifts), ("all_Fr_shifts", all_shifts_r)]:
        if len(shift_pool) > 60:
            # sample 30 shifts + top 6 for speed when r=3 (343)
            shift_pool = np.vstack([cand_shifts, all_shifts_r[rng.choice(len(all_shifts_r), size=30, replace=False)]])
        # Build greedy independent set on (u, c) prioritizing E(0) shifts first, then recoloring unplaced u!
        placed = np.zeros(N, dtype=bool)
        chosen_f = np.zeros((N, r), dtype=np.int64)
        order = rng.permutation(N)
        for u in order:
            # check neighbors already placed
            nb_idx = nbrs[u]
            nb_pl = nb_idx[placed[nb_idx]]
            if len(nb_pl) == 0:
                chosen_f[u] = f_lin[u]
                placed[u] = True
                continue
            nb_f = chosen_f[nb_pl]  # (deg, r)
            # test shifts in shift_pool
            cands = (f_lin[u][None, :] + shift_pool) % 7  # (S, r)
            diffs = (nb_f[:, None, :] - cands[None, :, :]) % 7  # (deg, S, r)
            bad = np.any(np.all((diffs <= 1) | (diffs == 6), axis=2), axis=0)
            ok = np.where(~bad)[0]
            if len(ok) > 0:
                chosen_f[u] = cands[ok[0]]
                placed[u] = True
        M_cur = int(np.sum(placed))
        if M_cur > best_U_k:
            best_U_k = M_cur
            best_pts = np.hstack([u_coords[placed], chosen_f[placed]])

    # Also test exact CP-SAT on d=6 (N=2401) with top-2 shifts (K=2) or top-3 shifts (K=3)!
    cpsat_res = None
    if N == 2401:
        model = cp_model.CpModel()
        K_cp = 3
        sh_cp = cand_shifts[:K_cp]
        x = [[model.NewBoolVar(f"x_{u}_{c}") for c in range(K_cp)] for u in range(N)]
        for u in range(N):
            model.Add(sum(x[u][c] for c in range(K_cp)) <= 1)
        # Edges between (u, c1) and (v, c2)
        for c1 in range(K_cp):
            for c2 in range(c1, K_cp):
                s_diff = (sh_cp[c2] - sh_cp[c1]) % 7
                bad_ds = d_full[np.all(((y_full + s_diff[None, :]) % 7 <= 1) | ((y_full + s_diff[None, :]) % 7 == 6), axis=1)]
                for dd in bad_ds:
                    if np.all(dd == 0):
                        continue
                    v_arr = ((u_coords + dd[None, :]) % 7) @ pows
                    for u in range(N):
                        v = int(v_arr[u])
                        if c1 == c2 and u >= v:
                            continue
                        model.Add(x[u][c1] + x[v][c2] <= 1)
        model.Maximize(sum(x[u][c] for u in range(N) for c in range(K_cp)))
        solver = cp_model.CpSolver()
        solver.parameters.max_time_in_seconds = 2.0
        solver.parameters.num_search_workers = 8
        st = solver.Solve(model)
        cpsat_res = f"{solver.StatusName(st)}:{solver.ObjectiveValue():.0f}/{solver.BestObjectiveBound():.0f}"

    assert check_c7_indep_exact(best_pts)
    aud = spectral_audit(best_pts, d)
    return dict(min_Es=min_Es, zero_cos=zero_cos, best_greedy=best_U_k, cpsat_K3=cpsat_res, target=target_M, **aud)


def test_fiber_phase_code(m, r, target_M, rng):
    """Test non-singleton FiberPhaseCode (|fiber(u)| > 1 with u-varying geometries) on (m=3,r=3), (m=4,r=3), (m=4,r=4)."""
    d = m + r
    N_base = 7 ** m
    u_coords = build_grid(m)
    pows_m = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    d_m_nz = np.array(np.meshgrid(*([np.array([0, 1, 6], dtype=np.int64)] * m), indexing="ij")).reshape(m, -1).T
    d_m_nz = d_m_nz[np.any(d_m_nz != 0, axis=1)]

    # Build a pool of valid independent sets of size k_fib in C_7^r
    # Find one good A in F_7^{m x r} (or m x r with low |B_bad|), and test u-varying multi-point fibers
    # S(u) = A u + F_{type(u)} where F_0..F_{T-1} are distinct k-point independent sets in C_7^r!
    # Note: for r=3, alpha=33; size-4 independent sets exist abundantly; for r=4, alpha=108, size-6 sets exist!
    k_fib = 4 if r == 3 else 6
    # Generate 12 diverse random independent sets F_t of size k_fib in C_7^r (beyond D_7 rotations!)
    fibs = []
    for _ in range(80):
        pts_r = rng.integers(0, 7, size=(k_fib * 3, r))
        # greedy indep subset of size k_fib
        sel = []
        for pt in pts_r:
            ok = True
            for prev in sel:
                df = np.abs(pt - prev)
                if np.all((df <= 1) | (df == 6)):
                    ok = False; break
            if ok:
                sel.append(pt)
                if len(sel) == k_fib:
                    break
        if len(sel) == k_fib:
            fibs.append(np.array(sel, dtype=np.int64))
        if len(fibs) >= 12:
            break

    # Also test structured linear coset fiber: F_0 = k_fib-pt indep set, shifted linearly + u-varying choice!
    # Greedy packing: for each u in F_7^m, place as many points in C_7^r as compatible with already-placed fibers!
    # Compare 1) linear-base + u-varying multi-point fiber greedy, and 2) completely free u-varying fiber greedy!
    A_best = find_nonblock_minbad_A(m, r, 300, rng)[1]
    u_lin = (u_coords @ A_best) % 7
    r_grid = build_grid(r)  # 7^r x r
    N_r = len(r_grid)

    # Precompute C_7^r adjacency matrix (343x343 or 2401x2401)
    adj_r = np.ones((N_r, N_r), dtype=bool)
    for ax in range(r):
        df = np.abs(r_grid[:, None, ax] - r_grid[None, :, ax])
        adj_r &= (df <= 1) | (df == 6)

    # Greedy multi-point fiber packing across ALL u in F_7^m (u-varying fiber(u) subset C_7^r):
    # Track forbidden mask in r_grid per u? Actually 7^m x 7^r = 7^d (117,649 for d=6, 823k for d=7, 5.76M for d=8)!
    # Just pack directly in Z_7^d prioritizing fibers along A_best or random order!
    nbrs_m = np.zeros((N_base, len(d_m_nz)), dtype=np.int32)
    for k_i, off in enumerate(d_m_nz):
        nbrs_m[:, k_i] = ((u_coords + off[None, :]) % 7) @ pows_m

    # Test (a) u-varying random choice among F_t (k_fib points) + A_best*u, counting conflict rate & MIS!
    # And (b) full non-singleton FiberPhaseCode greedy saturation (max |fiber(u)| >= 2 where possible)!
    forb = np.zeros((N_base, N_r), dtype=bool)
    fibers_pts = [[] for _ in range(N_base)]
    pows_r = np.array([7 ** (r - 1 - i) for i in range(r)], dtype=np.int64)
    # Seed each u greedily in round-robin passes so |fiber(u)| grows > 1 across u!
    for round_i in range(6):
        order = rng.permutation(N_base)
        for u in order:
            # pick first unforbidden v in C_7^r (shifted by u_lin[u] to bias toward linear structure!)
            free_v = np.where(~forb[u])[0]
            if len(free_v) == 0:
                continue
            # Prefer v minimizing total neighbor eliminations or rotated by A_best
            v_pick = int(free_v[rng.integers(0, min(len(free_v), 12))])
            fibers_pts[u].append(r_grid[v_pick])
            # mark forb on u and all m-neighbors of u!
            bad_v_mask = adj_r[v_pick]
            forb[u] |= bad_v_mask
            for nb in nbrs_m[u]:
                forb[nb] |= bad_v_mask

    all_pts = []
    sizes = [len(f) for f in fibers_pts]
    for u in range(N_base):
        for v in fibers_pts[u]:
            all_pts.append(np.concatenate([u_coords[u], v]))
    pts = np.array(all_pts, dtype=np.int64)
    assert check_c7_indep_exact(pts)
    aud = spectral_audit(pts, d)
    return dict(
        avg_fib=float(np.mean(sizes)),
        max_fib=max(sizes),
        frac_gt1=float(np.mean(np.array(sizes) > 1)),
        target=target_M,
        **aud,
    )


def main():
    t0 = time.time()
    rng = np.random.default_rng(1515)

    print("=== Closure Test (i): Non-polynomial punctured s(u) on partial U subset F_7^m ===")
    for m, r, target_M in [(4, 2, 1109), (5, 2, 3686), (5, 3, 12127)]:
        best_res = find_nonblock_minbad_A(m, r, 1500, rng)
        (nb, neg_wt), A, bd, ybd = best_res
        res = test_partial_punctured_s(m, r, A, target_M, rng)
        print(f"  d={m+r} (m={m},r={r}) nonblock |B_bad|={nb}, minwt={-neg_wt}: {res}")

    print("\n=== Closure Test (ii): Non-singleton FiberPhaseCode (|fiber(u)| > 1) ===")
    for m, r, target_M in [(3, 3, 1109), (4, 3, 3686), (4, 4, 12127)]:
        res_f = test_fiber_phase_code(m, r, target_M, rng)
        print(f"  d={m+r} (m={m},r={r}) FiberPhaseCode: {res_f}")

    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
