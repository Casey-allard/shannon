#!/usr/bin/env python3
"""Reproduce and audit the 19,208-edge d=8 nonlinear shift, and test seeded Gate LB-1 d=13 repair."""

import json
import math
import time
import numpy as np

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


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


def check_c7_indep_graph(U_idx, f_vals, m, r):
    pows = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    U_coords = np.zeros((len(U_idx), m), dtype=np.int64)
    rem = U_idx.copy()
    for ax in range(m - 1, -1, -1):
        U_coords[:, ax] = rem % 7
        rem //= 7
    in_U = np.zeros(7 ** m, dtype=bool)
    in_U[U_idx] = True
    for d in canon_deltas(m):
        V_idx = ((U_coords + d[None, :]) % 7) @ pows
        mask = in_U[V_idx]
        if not np.any(mask):
            continue
        df = (f_vals[V_idx[mask]] - f_vals[U_idx[mask]]) % 7
        if np.any(np.all((df <= 1) | (df == 6), axis=1)):
            return False
    return True


def greedy_mis_from_f(f_vals, m, rng, trials=10):
    N = 7 ** m
    u_coords = build_grid(m)
    adj = [[] for _ in range(N)]
    pows = np.array([7 ** (m - 1 - i) for i in range(m)], dtype=np.int64)
    for d in canon_deltas(m):
        v_idx = ((u_coords + d[None, :]) % 7) @ pows
        df = (f_vals[v_idx] - f_vals) % 7
        bad_u = np.where(np.all((df <= 1) | (df == 6), axis=1))[0]
        for u in bad_u:
            v = int(v_idx[u])
            adj[u].append(v)
            adj[v].append(int(u))
    degs = np.array([len(a) for a in adj], dtype=np.int32)
    best_U = []
    for _ in range(trials):
        alive = np.ones(N, dtype=bool)
        order = np.argsort(degs + rng.uniform(0, 0.4, size=N))
        chosen = []
        for u in order:
            if not alive[u]:
                continue
            chosen.append(int(u))
            alive[u] = False
            for v in adj[u]:
                alive[v] = False
        if len(chosen) > len(best_U):
            best_U = chosen
    return np.array(best_U, dtype=np.int64), degs


def main():
    t0 = time.time()
    # Replay EXACTLY the rng sequence of probe_joint_l2_l3.py Test 1 to inspect the 19,208-edge d=8 config!
    rng = np.random.default_rng(2026)
    configs = []
    for m, r in [(4, 2), (5, 3)]:
        N = 7 ** m
        deltas = canon_deltas(m)
        best_edges = 10 ** 9
        best_cfg = None
        for restart in range(25):
            A = rng.integers(0, 7, size=(m, r))
            w = rng.integers(0, 7, size=m)
            if np.all(w == 0):
                w[0] = 1
            v = rng.integers(0, 7, size=r)
            s = rng.integers(0, 7, size=7)
            s[0] = 0
            def eval_e(A_l, w_l, v_l, s_l):
                y = (deltas @ A_l) % 7
                wd = (deltas @ w_l) % 7
                tot = 0
                for t in range(7):
                    ds = (s_l[(t + wd) % 7] - s_l[t])[:, None] * v_l[None, :]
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
                best_cfg = (A.copy(), w.copy(), v.copy(), s.copy())
        configs.append((m, r, best_edges, best_cfg))

    m, r, edges8, (A8, w8, v8, s8) = configs[1]
    print(f"[REPRODUCED d=8] edges={edges8}, w={w8.tolist()}, v={v8.tolist()}, s={s8.tolist()}")
    print("  A8 =\n", A8)
    d5 = canon_deltas(5)
    y8 = (d5 @ A8) % 7
    wd8 = (d5 @ w8) % 7
    print("  Linear |B_bad(A8)| =", int(np.sum(np.all((y8 <= 1) | (y8 == 6), axis=1))))
    for t in range(7):
        ds = (s8[(t + wd8) % 7] - s8[t])[:, None] * v8[None, :]
        yy = (y8 + ds) % 7
        bad_idx = np.where(np.all((yy <= 1) | (yy == 6), axis=1))[0]
        print(f"    t={t}: bad_count={len(bad_idx)}, deltas={d5[bad_idx].tolist()}")

    u5 = build_grid(5)
    f8 = (u5 @ A8 + np.outer(s8[(u5 @ w8) % 7], v8)) % 7
    U8, degs8 = greedy_mis_from_f(f8, 5, rng, trials=15)
    assert check_c7_indep_graph(U8, f8, 5, 3)
    pts8 = np.hstack([u5[U8], f8[U8]])
    aud8 = spectral_audit(pts8, 8)
    print(f"  deg_hist={dict(zip(*np.unique(degs8, return_counts=True)))}")
    print(f"  MIS={len(U8)} (={len(U8)/16807:.4f} of 7^5; vs 12,127 / 12,721), audit={aud8}")

    # Also test seeded Gate LB-1 d=13 with 1D shift optimization around bad=1 matrices!
    with open("/home/callard/shannon/research/02_discovery_stages/stage14/stage3_gate_lb1/gate_lb1_summary.json") as f:
        lb1 = json.load(f)
    A_rand = np.array(lb1["best_by_seed_group"]["random"]["A"], dtype=np.int64) % 7
    d8 = canon_deltas(8)
    y13 = (d8 @ A_rand) % 7
    # Try ALL vectors w in F_7^8 (sampled 200) and ALL v in F_7^5 (sampled) + s[0..6] (with s[2]=c, s[6]=c etc.)!
    best13 = 10**12
    best13_info = None
    for _ in range(300):
        w = rng.integers(0, 7, size=8)
        if np.all(w == 0): continue
        v = rng.integers(0, 7, size=5)
        if np.all(v == 0): continue
        s = np.zeros(7, dtype=np.int64)
        # try 2-slice pulse or random s
        if rng.random() < 0.5:
            idx1, idx2 = rng.choice(7, size=2, replace=False)
            val = int(rng.integers(1, 7))
            s[idx1] = val; s[idx2] = val
        else:
            s = rng.integers(0, 7, size=7)
        wd = (d8 @ w) % 7
        tot = 0
        for t in range(7):
            ds = (s[(t + wd) % 7] - s[t])[:, None] * v[None, :]
            yy = (y13 + ds) % 7
            tot += int(np.sum(np.all((yy <= 1) | (yy == 6), axis=1)))
        edges13 = tot * (7 ** 7)
        if edges13 < best13:
            best13 = edges13
            best13_info = (tot, w.tolist(), v.tolist(), s.tolist())
    print(f"\n[Gate LB-1 A_rand 1D-shift random probe] best tot_across_7_slices={best13_info[0]} (vs linear bad=1 => 7 slices * 1 = 7!), info={best13_info}")

    print(f"Elapsed: {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
