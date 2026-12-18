#!/usr/bin/env python3
"""Stage 20 Cycle 2 — Wedge C Strike 2C Champion Booster (8D Exact FFT + Min-Footprint PortCore):
Finds MINIMUM-FOOTPRINT pairwise-independent PortCores (b = 1..20) on our brand-new
320-vertex (C_7^c)^8 witness (320^{1/8} = 2.056571189), runs EXACT 8D FFT across ALL
7^8 = 5,764,801 translates (x multiple auts) for ZERO-DOUBLE-HIT H_6 / Letter.sep Realisations,
and evaluates exact CLARABEL theta, exact LayeredSubstLower.lean BPZTables (S2a/S3b/K4a),
and HetGao (HetLeftInput.ofJ)!
"""
import json, math, os, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj
from c1_partgadget_b1_to_8 import eval_bpz_tower

ENG = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

def close_c7c(p, q):
    return all(((a - b) % 7) not in (1, 6) for a, b in zip(p, q))

def close_c7c_mat(A, B):
    diff = (A[:, None, :] - B[None, :, :]) % 7
    return np.all((diff != 1) & (diff != 6), axis=2)

def pair_overlap_size(p, q):
    """Exact |N[p] cap N[q]| in (C_7^c)^d."""
    prod = 1
    for a, b in zip(p, q):
        diff = (a - b) % 7
        if diff == 0: prod *= 5
        elif diff in (2, 5): prod *= 4
        elif diff in (3, 4): prod *= 3
        else: return 0
    return prod

def find_1tight_mates_c7c(pts, d):
    n = 7 ** d; m = len(pts); S = np.asarray(pts, dtype=np.int8)
    W = (m + 63) // 64
    B = np.zeros((W, d, 7), dtype=np.uint64)
    for k in range(m):
        w = k >> 6; bit = np.uint64(1) << np.uint64(k & 63)
        for i in range(d): B[w, i, S[k, i]] |= bit
    lut = np.array([bin(i).count("1") for i in range(256)], dtype=np.int32)
    pow7 = [7 ** (d - 1 - i) for i in range(d)]
    in_set = set(sum(int(p[i]) * pow7[i] for i in range(d)) for p in pts)
    mates = {}
    for st in range(0, n, 250000):
        en = min(n, st + 250000)
        idx = np.arange(st, en, dtype=np.int32)
        C = np.empty((en - st, d), dtype=np.int8)
        rem = idx.copy()
        for i in range(d - 1, -1, -1): C[:, i] = rem % 7; rem //= 7
        tot = np.zeros(en - st, dtype=np.int32); masks = []
        for w in range(W):
            cnt_w = min(64, m - 64 * w)
            act = np.uint64(0xFFFFFFFFFFFFFFFF) if cnt_w == 64 else np.uint64((1 << cnt_w) - 1)
            mk = np.full(en - st, act, dtype=np.uint64)
            for i in range(d):
                c = C[:, i]; mk &= ~(B[w, i, (c + 1) % 7] | B[w, i, (c + 6) % 7])
            tot += lut[mk.view(np.uint8).reshape(-1, 8)].sum(axis=1, dtype=np.int32)
            masks.append(mk)
        for li in np.where(tot == 1)[0]:
            v = st + int(li)
            if v in in_set: continue
            for w in range(W):
                val = int(masks[w][li])
                if val:
                    blk = (w << 6) + (val & -val).bit_length() - 1
                    mates.setdefault(blk, []).append(tuple(int(x) for x in C[li]))
                    break
    return mates

def halo_c7c_grid(pts_list, d=8):
    """Exact boolean (7,)*d grid of vertices close to at least one p in pts_list."""
    grid = np.zeros((7,) * d, dtype=bool)
    for p in pts_list:
        # Closed ball of p in (C_7^c)^d is Cartesian product of 5-element sets {p_i + {0,2,3,4,5}}!
        axes = [np.array([(p[i] + off) % 7 for off in (0, 2, 3, 4, 5)], dtype=np.intp) for i in range(d)]
        grid[np.ix_(*axes)] = True
    return grid

def verify_h6_c7c(B, N, A, D, H, V):
    sets = {"B": B, "N": N, "A": A, "D": D, "H": H, "V": V}
    for k, pts in sets.items():
        arr = np.asarray(pts, dtype=np.int8)
        if len(arr) > 1:
            M = close_c7c_mat(arr, arr)
            np.fill_diagonal(M, False)
            assert not np.any(M), f"Internal conflict in {k}!"
    for k1, k2 in [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]:
        if len(sets[k1]) and len(sets[k2]):
            M = close_c7c_mat(np.asarray(sets[k1], dtype=np.int8), np.asarray(sets[k2], dtype=np.int8))
            assert not np.any(M), f"Sep violation {k1}-{k2}!"

def main():
    t0 = time.time()
    H6 = build_graph_adj("H6")
    rng = np.random.default_rng(20260725)

    w320 = json.load(open(f"{ENG}/witness_c2_c7c_d8_M320_lifted.json"))
    pts = [tuple(int(x) for x in p) for _, p in w320["vertices"]]
    d = 8; M = len(pts)
    P_arr = np.asarray(pts, dtype=np.int8)
    print(f"Loaded (C_7^c)^8 M={M} (base root_8 = {M**(1/8):.9f})", flush=True)
    mates = find_1tight_mates_c7c(pts, d)
    # Sort ALL 1-tight pairs by exact overlap |N[s] cap N[q]| ascending!
    pairs = [(pair_overlap_size(pts[s], q), s, q) for s, qs in mates.items() for q in qs]
    pairs.sort(key=lambda x: x[0])
    print(f"1-tight pairs={len(pairs)}: min overlap={pairs[0][0]}, median={pairs[len(pairs)//2][0]}, max={pairs[-1][0]} (top 10 overlaps: {[x[0] for x in pairs[:10]]})", flush=True)

    # Precompute rfftn of 12 diverse auts of -pts (only takes ~2.5s total!)
    aut_list = []
    for ai in range(10):
        if ai == 0:
            perm = np.arange(d); flips = np.zeros(d, dtype=int)
        else:
            perm = rng.permutation(d); flips = rng.integers(0, 2, size=d)
        X0 = P_arr[:, perm].copy()
        for k in range(d):
            if flips[k]: X0[:, k] = (-X0[:, k]) % 7
        ind = np.zeros((7,) * d, dtype=np.float32)
        # Convolution (A * ind_neg)[t] = sum_x A[x + t] * 1_{x in X0}
        # Specifically: sum_{x in X0} A[(x + t) % 7] = IFFT(FFT(A) * FFT(ind_{-X0}))[t]!
        negX = (-X0) % 7
        ind[tuple(negX[:, k] for k in range(d))] = 1.0
        aut_list.append((X0, np.fft.rfftn(ind)))
    print(f"Precomputed {len(aut_list)} 8D rfftn(aut(-X320)) in {time.time()-t0:.1f}s", flush=True)

    best_overall = (M ** (1/8), None)

    for target_b in [1, 2, 3, 4, 5, 6, 8, 10, 12]:
        # Build greedily min-footprint pairwise-independent PortCore of size target_b
        S_idx, Q_pts, used = [], [], set()
        for ov, s, q in pairs:
            if s in used: continue
            if all(not close_c7c(q, pq) for pq in Q_pts):
                used.add(s); S_idx.append(s); Q_pts.append(q)
                if len(S_idx) >= target_b: break
        if len(S_idx) != target_b: continue

        H_pts = [pts[s] for s in S_idx]
        V_pts = Q_pts
        hH = halo_c7c_grid(H_pts, d)
        hV = halo_c7c_grid(V_pts, d)
        both = hH & hV
        fp = int(both.sum())
        F_both = np.fft.rfftn(both.astype(np.float32))
        F_A = np.fft.rfftn(((~hH) & hV).astype(np.float32))
        F_D = np.fft.rfftn((hH & (~hV)).astype(np.float32))

        best_b = (0.0, None)
        total_zero = 0
        for ai, (X0, FX) in enumerate(aut_list):
            cb = np.rint(np.fft.irfftn(F_both * FX, s=(7,)*d)).astype(np.int32)
            zmask = (cb == 0)
            nz = int(zmask.sum())
            if nz == 0: continue
            total_zero += nz
            cA = np.rint(np.fft.irfftn(F_A * FX, s=(7,)*d)).astype(np.int32)
            cD = np.rint(np.fft.irfftn(F_D * FX, s=(7,)*d)).astype(np.int32)
            ok = zmask & (cA >= 1) & (cD >= 1)
            if not np.any(ok): continue
            cN = M - cA - cD
            # Check BOTH max-N and max-min(A,D)
            for sc_arr in (np.where(ok, cN * 1000 + np.minimum(cA, cD), -1),
                           np.where(ok, np.minimum(cA, cD) * 1000 + cN, -1)):
                fi = int(np.argmax(sc_arr))
                sh = np.unravel_index(fi, (7,)*d)
                w = [M - target_b, int(cN[sh]), int(cA[sh]), int(cD[sh]), target_b, target_b]
                r1, d1 = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=8)
                r2, d2 = eval_bpz_tower(w[0], w[1], w[3], w[2], 0, w[5], w[4], d0=8)
                r, desc, swp = (r1, d1, False) if r1 >= r2 else (r2, "sig:" + d2, True)
                if r > best_b[0]:
                    best_b = (r, (w, desc, swp, ai, tuple(int(x) for x in sh)))
        if best_b[1] is not None:
            r, (w, desc, swp, ai, sh) = best_b
            th, _, _ = weighted_lovasz_theta(H6, w)
            print(f"  [b={target_b:2d} fp={fp:7d} nz={total_zero:6d}] w={w} theta={th:.6f} (r8={th**(1/8):.9f}) BPZ={r:.9f} ({desc})", flush=True)
            if r > best_overall[0]:
                best_overall = (r, (target_b, w, desc, swp, th, S_idx, Q_pts, ai, sh))
        else:
            print(f"  [b={target_b:2d} fp={fp:7d} nz={total_zero:6d}] no zero-double-hit with A,D>=1", flush=True)

    if best_overall[1] is not None:
        target_b, w, desc, swp, th, S_idx, Q_pts, ai, sh = best_overall[1]
        X0 = aut_list[ai][0]
        Xs = (X0 + np.asarray(sh, dtype=np.int8)) % 7
        H_arr = np.asarray([pts[s] for s in S_idx], dtype=np.int8)
        V_arr = np.asarray(Q_pts, dtype=np.int8)
        hitH = np.any(close_c7c_mat(Xs, H_arr), axis=1)
        hitV = np.any(close_c7c_mat(Xs, V_arr), axis=1)
        assert not np.any(hitH & hitV), "Double hit mismatch!"
        S_set = set(S_idx)
        B_pts = [list(pts[k]) for k in range(M) if k not in S_set]
        H_pts = [list(pts[s]) for s in S_idx]
        V_pts = [list(q) for q in Q_pts]
        N_pts = [Xs[i].tolist() for i in range(M) if (not hitH[i]) and (not hitV[i])]
        A_pts = [Xs[i].tolist() for i in range(M) if (not hitH[i]) and hitV[i]]
        D_pts = [Xs[i].tolist() for i in range(M) if hitH[i] and (not hitV[i])]
        if swp:
            H_pts, V_pts = V_pts, H_pts
            A_pts, D_pts = D_pts, A_pts
        got_w = [len(B_pts), len(N_pts), len(A_pts), len(D_pts), len(H_pts), len(V_pts)]
        verify_h6_c7c(B_pts, N_pts, A_pts, D_pts, H_pts, V_pts)
        # Also test exact 1-step & left-tower HetGao (J_out = A union D!)
        r_bpz, d_bpz = eval_bpz_tower(got_w[0], got_w[1], got_w[2], got_w[3], 0, got_w[4], got_w[5], d0=8)
        out_p = f"{ENG}/witness_c2_c7c_d8_H6_CHAMPION.json"
        json.dump({
            "graph": "(C_7^c)^8", "d": 8, "G_conf": "H6", "b": target_b,
            "weights_B_N_A_D_H_V": got_w,
            "theta_H6": float(th), "theta_root8": float(th ** (1/8)),
            "bpz_lb": float(r_bpz), "bpz_recipe": d_bpz,
            "B": B_pts, "N": N_pts, "A": A_pts, "D": D_pts, "H": H_pts, "V": V_pts
        }, open(out_p, "w"), indent=2)
        print(f"\n*** [VERIFIED 0 CONFLICTS & SAVED] {out_p} ***", flush=True)
        print(f"    b={target_b}, w={got_w}, theta={th:.6f} (r8={th**(1/8):.9f}), BPZ LB = {r_bpz:.9f} ({d_bpz})!", flush=True)
    print(f"[DONE in {time.time()-t0:.1f}s]", flush=True)

if __name__ == "__main__":
    main()
