#!/usr/bin/env python3
"""Round 1 Probe L2: Quadratic/Cubic Algebraic Phase Codes I = {(u, A u + Q(u)) : u in U <= F_7^m}."""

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


def spectral_audit_small(pts, d):
    """Exact FFT spectral audit for d <= 8 (7^d <= 5.76M)."""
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


def check_c7_indep_graph(U_idx, f_vals, m, r):
    """Check if {(u, f_vals[u]) : u in U_idx} is an independent set in C_7^{m+r}.
    Uses vectorized edge check on U_idx subset of F_7^m (valid when f is single-valued per u).
    """
    if len(U_idx) <= 1:
        return True
    pows = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    # Decode u
    U_coords = np.zeros((len(U_idx), m), dtype=np.int64)
    rem = U_idx.copy()
    for ax in range(m - 1, -1, -1):
        U_coords[:, ax] = rem % 7
        rem //= 7
    in_U = np.zeros(7 ** m, dtype=bool)
    in_U[U_idx] = True
    # For each nonzero delta in {0,+-1}^m, shift U and check if in U AND f diff in {0,+-1}^r
    deltas = canon_deltas(m)
    for d in deltas:
        V_coords = (U_coords + d[None, :]) % 7
        V_idx = V_coords @ pows
        mask = in_U[V_idx]
        if not np.any(mask):
            continue
        df = (f_vals[V_idx[mask]] - f_vals[U_idx[mask]]) % 7
        bad = np.all((df <= 1) | (df == 6), axis=1)
        if np.any(bad):
            return False
    return True


def eval_phase_map_conflicts(f_vals, m, r):
    """For f: F_7^m -> F_7^r, compute exact conflict degree per vertex u and total edges."""
    N = 7 ** m
    u_coords = build_grid(m)
    pows = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    deltas = canon_deltas(m)
    deg = np.zeros(N, dtype=np.int32)
    bad_dirs = 0
    zero_deg_edges = 0
    for d in deltas:
        v_idx = ((u_coords + d[None, :]) % 7) @ pows
        df = (f_vals[v_idx] - f_vals) % 7
        bad = np.all((df <= 1) | (df == 6), axis=1)
        cnt = int(np.sum(bad))
        if cnt > 0:
            bad_dirs += 1
            deg[bad] += 1
            deg[v_idx[bad]] += 1
    return deg, bad_dirs


def greedy_mis_from_f(f_vals, m, r, rng):
    """Fast randomized min-degree greedy MIS on the induced conflict graph on F_7^m."""
    N = 7 ** m
    u_coords = build_grid(m)
    pows = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    deltas = canon_deltas(m)
    # Build adjacency lists only for colliding pairs!
    adj = [[] for _ in range(N)]
    for d in deltas:
        v_idx = ((u_coords + d[None, :]) % 7) @ pows
        df = (f_vals[v_idx] - f_vals) % 7
        bad_u = np.where(np.all((df <= 1) | (df == 6), axis=1))[0]
        for u in bad_u:
            v = int(v_idx[u])
            adj[u].append(v)
            adj[v].append(int(u))
    # Greedy min-degree MIS (3 fast passes with tie breaking)
    best_U = []
    degs = np.array([len(a) for a in adj], dtype=np.int32)
    for trial in range(4):
        alive = np.ones(N, dtype=bool)
        cur_deg = degs.copy()
        chosen = []
        # bucket queue or priority order with slight noise
        order = np.argsort(cur_deg + rng.uniform(0, 0.4, size=N))
        for u in order:
            if not alive[u]:
                continue
            chosen.append(int(u))
            alive[u] = False
            for v in adj[u]:
                alive[v] = False
        if len(chosen) > len(best_U):
            best_U = chosen
    return np.array(best_U, dtype=np.int64), float(np.mean(degs))


def main():
    t0 = time.time()
    rng = np.random.default_rng(15)

    # 0. Verify Quadratic Full-Domain No-Go Lemma: Q(4*delta) - Q(3*delta) == 0 mod 7
    u_test = rng.integers(0, 7, size=(8,))
    M_test = rng.integers(0, 7, size=(5, 8, 8))
    M_test = (M_test + M_test.transpose(0, 2, 1)) % 7
    Q_fn = lambda x: np.array([int(x @ M_test[i] @ x) % 7 for i in range(5)])
    A_test = rng.integers(0, 7, size=(8, 5))
    d_test = np.array([1, 0, 6, 1, 0, 0, 1, 0])
    f_fn = lambda x: (x @ A_test + Q_fn(x)) % 7
    diff_3d = (f_fn((4 * d_test) % 7) - f_fn((3 * d_test) % 7)) % 7
    assert np.all(diff_3d == (d_test @ A_test) % 7)
    print("[LEMMA VERIFIED] For ANY quadratic Q over F_7^m: f(4*delta) - f(3*delta) == A*delta identically!")

    # 1. Load Gate LB-1 exact bad=1 matrices (d=13, m=8, r=5)
    with open("/home/callard/shannon/research/02_discovery_stages/stage14/stage3_gate_lb1/gate_lb1_summary.json") as f:
        lb1 = json.load(f)
    A_block = np.array(lb1["deep_candidates"][0]["A"], dtype=np.int64) % 7
    A_rand = np.array(lb1["best_by_seed_group"]["random"]["A"], dtype=np.int64) % 7

    # Explicit cubic polynomial pair (P1(t), P2(t)) whose finite diff is (t^2+2, (t-1)^2+2) mod 7
    P1 = np.zeros(7, dtype=np.int64)
    P2 = np.zeros(7, dtype=np.int64)
    for t in range(6):
        P1[t + 1] = (P1[t] + t * t + 2) % 7
        P2[t + 1] = (P2[t] + (t - 1) ** 2 + 2) % 7
    # Verify finite diff on full Z_7 cycle never hits {0, 1, 6}^2!
    for t in range(7):
        d1 = (P1[(t + 1) % 7] - P1[t]) % 7
        d2 = (P2[(t + 1) % 7] - P2[t]) % 7
        assert not ((d1 in (0, 1, 6)) and (d2 in (0, 1, 6))), f"Failed at t={t}"
    print(f"[CUBIC PAIR VERIFIED] P1={P1.tolist()}, P2={P2.tolist()} (zero {{0,+-1}}^2 steps around Z_7!)")

    # Test repairing Gate LB-1 A_rand (bad=1: bad_dir=[1,0,0,0,1,0,0,0], A*bad_dir=[0,0,0,1,0])
    # and A_block (bad=1) using cubic pair P1(w.u), P2(w.u) on ALL 3280 deltas -> exact surviving vertex fraction!
    # Wait: for any delta with w.delta = c:
    # We don't even need 5.76M points if s(u) only depends on t = w.u mod 7!
    # Wait: if s(u) depends on t = w.u mod 7, each delta bans a subset of t in Z_7! Let's check exact survival for w = e_0, e_4, etc., AND check 2D/multi-coord cubic forms on F_7^8!
    print("\n--- Test L2-A: Gate LB-1 (d=13, m=8, r=5, target > 81.103% of 7^8) ---")
    deltas8 = canon_deltas(8)
    for name, A_mat in [("GateLB1_idx4_block", A_block), ("GateLB1_idx26_rand", A_rand)]:
        y = (deltas8 @ A_mat) % 7
        b_idx = np.where(np.all((y <= 1) | (y == 6), axis=1))[0]
        bd = deltas8[b_idx[0]]
        print(f"  {name}: bad_dir={bd.tolist()}, A*bd={(bd @ A_mat % 7).tolist()}")
        # Try 1D cubic P1(w.u), P2(w.u) placed on two zero coords of A*bd
        y_bd = (bd @ A_mat) % 7
        zero_outs = [j for j in range(5) if y_bd[j] == 0]
        best_surv = 0.0
        for wi in range(8):
            if bd[wi] == 0:
                continue
            w = np.zeros(8, dtype=np.int64)
            w[wi] = pow(int(bd[wi]), 5, 7)  # w.bd = 1 mod 7
            # Check how many t in 0..6 are completely free, or how many deltas collide at each t
            wd = (deltas8 @ w) % 7
            # For fixed t in 0..6, delta collides at t iff (y[k] + dP(t, wd[k])) in {0,1,6}^5!
            j1, j2 = zero_outs[0], zero_outs[1]
            t_bad_deltas = [0] * 7
            for t in range(7):
                dp1 = (P1[(t + wd) % 7] - P1[t]) % 7
                dp2 = (P2[(t + wd) % 7] - P2[t]) % 7
                yy = y.copy()
                yy[:, j1] = (yy[:, j1] + dp1) % 7
                yy[:, j2] = (yy[:, j2] + dp2) % 7
                t_bad_deltas[t] = int(np.sum(np.all((yy <= 1) | (yy == 6), axis=1)))
            # Wait: notice if t_bad_deltas[t] > 0, does it ban ALL u with w.u = t? Only pairs (u, u+delta) where u in slice t and u+delta in slice t+wd!
            # Wait: if all 7 slices have bad_deltas > 0, let's see what t_bad_deltas looks like!
            print(f"    w=e_{wi}, outs=({j1},{j2}): bad_deltas per t={t_bad_deltas}")

    # Wait! What about FULL-SPACE cubic/quadratic repair on d=13 using full 7^8? Wait: 7^8 = 5.76M fits easily in 2s!
    # Let's test a 2-var or Trace cubic Q(u) on GateLB1_idx26_rand over ALL 5.76M points (Wait: check a sample of 200k points or exact)!
    # Actually let's test full 7^5 = 16,807 on d=8 (m=5, r=3) and d=7 (m=5, r=2) and d=6 (m=4, r=2) FIRST!
    print("\n--- Test L2-B: d=6 (m=4, r=2, N=2401, target > 1109 / 1198) ---")
    u4 = build_grid(4)
    # 1) Best linear [6, 4]_7 matrix (min |B_bad|) + quadratic / cubic Q(u) -> greedy MIS!
    best_bad4 = 999
    best_A4 = None
    d4 = canon_deltas(4)
    for _ in range(500):
        A4 = rng.integers(0, 7, size=(4, 2))
        y4 = (d4 @ A4) % 7
        nb = int(np.sum(np.all((y4 <= 1) | (y4 == 6), axis=1)))
        if nb < best_bad4:
            best_bad4, best_A4 = nb, A4
    print(f"  Best linear [6, 4]_7 has |B_bad| = {best_bad4}/40")
    for kind in ["linear_only", "best_A4+randQuad", "best_A4+diagQuad", "best_A4+cubicPair", "pure_TraceQuad_F7_4", "pure_Cubic_F7_4"]:
        if kind == "linear_only":
            f4 = (u4 @ best_A4) % 7
        elif kind == "best_A4+randQuad":
            M1 = rng.integers(0, 7, size=(4, 4)); M1 = (M1 + M1.T) % 7
            M2 = rng.integers(0, 7, size=(4, 4)); M2 = (M2 + M2.T) % 7
            q1 = np.sum((u4 @ M1) * u4, axis=1) % 7
            q2 = np.sum((u4 @ M2) * u4, axis=1) % 7
            f4 = ((u4 @ best_A4) + np.stack([q1, q2], axis=1)) % 7
        elif kind == "best_A4+diagQuad":
            c1 = rng.integers(0, 7, size=4)
            c2 = rng.integers(0, 7, size=4)
            q1 = ((u4 * u4) @ c1) % 7
            q2 = ((u4 * u4) @ c2) % 7
            f4 = ((u4 @ best_A4) + np.stack([q1, q2], axis=1)) % 7
        elif kind == "best_A4+cubicPair":
            # Add P1(u0), P2(u0) or P1(u0+u1)
            f4 = ((u4 @ best_A4) + np.stack([P1[u4[:, 0]], P2[u4[:, 0]]], axis=1)) % 7
        elif kind == "pure_TraceQuad_F7_4":
            # Trace form over F_{7^4} via symmetric matrices of rank 4
            M1 = np.array([[1,1,0,0],[1,2,1,0],[0,1,3,1],[0,0,1,4]], dtype=np.int64)
            M2 = np.array([[0,1,2,3],[1,0,1,2],[2,1,0,1],[3,2,1,0]], dtype=np.int64)
            f4 = np.stack([np.sum((u4 @ M1) * u4, axis=1) % 7, np.sum((u4 @ M2) * u4, axis=1) % 7], axis=1)
        elif kind == "pure_Cubic_F7_4":
            c1 = (u4[:,0]**3 + 2*u4[:,1]**3 + 3*u4[:,2]**3 + 4*u4[:,3]**3 + u4[:,0]*u4[:,1]*u4[:,2]) % 7
            c2 = (2*u4[:,0]**3 + 3*u4[:,1]**3 + u4[:,2]**3 + 5*u4[:,3]**3 + u4[:,1]*u4[:,2]*u4[:,3]) % 7
            f4 = np.stack([c1, c2], axis=1)
        U_sel, avg_deg = greedy_mis_from_f(f4, 4, 2, rng)
        assert check_c7_indep_graph(U_sel, f4, 4, 2)
        pts6 = np.hstack([u4[U_sel], f4[U_sel]])
        aud = spectral_audit_small(pts6, 6)
        print(f"  d=6 [{kind}] avg_deg={avg_deg:.2f}, MIS={len(U_sel)} (vs 1109), maxF/M={aud['maxF_M']:.4f}, 1D+2D={aud['ac1d2d']:.3f}%, effMult={aud['effMult']:.4f}")

    # 2. Test d=8 (m=5, r=3, N=16,807, target > 12,127 / 12,721)
    # Use a good bad=2 matrix A5 (5x3) + search rank-1/2 quadratic & cubic perturbations + greedy MIS!
    print("\n--- Test L2-C: d=8 (m=5, r=3, N=16,807, target > 12,127 / 12,721) ---")
    u5 = build_grid(5)
    d5 = canon_deltas(5)
    best_bad5 = 999
    best_A5 = None
    for _ in range(1500):
        A5 = rng.integers(0, 7, size=(5, 3))
        y5 = (d5 @ A5) % 7
        nb = int(np.sum(np.all((y5 <= 1) | (y5 == 6), axis=1)))
        if nb < best_bad5:
            best_bad5, best_A5 = nb, A5
    print(f"  Best linear [8, 5]_7 has |B_bad| = {best_bad5}/121")
    y5 = (d5 @ best_A5) % 7
    for k_idx in np.where(np.all((y5 <= 1) | (y5 == 6), axis=1))[0]:
        print(f"    bad delta={d5[k_idx].tolist()}, A*delta={y5[k_idx].tolist()}")

    # Test linear_only, A5 + cubicPair on zero coord / all coords, A5 + small-coeff quadratic Q(u)
    pows5 = np.array([2401, 343, 49, 7, 1], dtype=np.int64)
    for label, f5_gen in [
        ("linear_A5", lambda: (u5 @ best_A5) % 7),
        ("A5+cubic_w0", lambda: ((u5 @ best_A5) + np.stack([P1[u5[:,0]], P2[u5[:,0]], np.zeros(16807, dtype=np.int64)], axis=1)) % 7),
        ("A5+cubic_mix", lambda: ((u5 @ best_A5) + np.stack([P1[(u5[:,0]+u5[:,1])%7], P2[(u5[:,1]+u5[:,2])%7], P1[(u5[:,3]+u5[:,4])%7]], axis=1)) % 7),
        ("A5+quad_rank1", lambda: ((u5 @ best_A5) + np.stack([((u5[:,0]+u5[:,1])**2)%7, ((u5[:,0]+u5[:,1])**2*2)%7, ((u5[:,0]+u5[:,1])**2*3)%7], axis=1)) % 7),
        ("A5+quad_trace", lambda: ((u5 @ best_A5) + np.stack([
            (u5[:,0]*u5[:,1] + u5[:,2]*u5[:,3] + u5[:,4]**2) % 7,
            (u5[:,0]*u5[:,2] + u5[:,1]*u5[:,4] + u5[:,3]**2) % 7,
            (u5[:,0]*u5[:,3] + u5[:,1]*u5[:,2] + u5[:,0]**2) % 7,
        ], axis=1)) % 7),
    ]:
        f5 = f5_gen()
        U_sel, avg_deg = greedy_mis_from_f(f5, 5, 3, rng)
        assert check_c7_indep_graph(U_sel, f5, 5, 3)
        pts8 = np.hstack([u5[U_sel], f5[U_sel]])
        aud = spectral_audit_small(pts8, 8)
        print(f"  d=8 [{label}] avg_deg={avg_deg:.2f}, MIS={len(U_sel)} (vs 12,127 / 12,721), maxF/M={aud['maxF_M']:.4f}, 1D+2D={aud['ac1d2d']:.3f}%, effMult={aud['effMult']:.4f}")

    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
