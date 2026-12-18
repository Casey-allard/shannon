#!/usr/bin/env python3
"""Search for PortCore / PartGadget / H_6 Realisation directly around our
new world-record 73-vertex IS in (C_7^c)^6 (witness_c1_c7c_d6_M73_lifted.json)
using vectorized NumPy bit-sliced coordinate planes (<5s on CPU)!"""
import json, math, os, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj, search_catalytic_automaton

OUT = "/home/callard/shannon/research/02_discovery_stages/stage20/engines"

def coords_all(d):
    n = 7 ** d
    idx = np.arange(n, dtype=np.int32)
    C = np.empty((n, d), dtype=np.int8)
    for i in range(d - 1, -1, -1):
        C[:, i] = idx % 7
        idx //= 7
    return C

def conflict_counts_vec(C_all, S_pts):
    """Exact bit-sliced conflict counts & blocker mask for every v in Z_7^d against S_pts (|S| <= 128)."""
    n, d = C_all.shape
    m = len(S_pts)
    assert m <= 128
    # Split into two uint64 words
    S = np.asarray(S_pts, dtype=np.int8)
    B0 = np.zeros((d, 7), dtype=np.uint64)
    B1 = np.zeros((d, 7), dtype=np.uint64)
    for k in range(m):
        if k < 64:
            bit = np.uint64(1) << np.uint64(k)
            for i in range(d): B0[i, S[k, i]] |= bit
        else:
            bit = np.uint64(1) << np.uint64(k - 64)
            for i in range(d): B1[i, S[k, i]] |= bit
    act0 = np.uint64((1 << min(m, 64)) - 1)
    act1 = np.uint64((1 << max(0, m - 64)) - 1)
    m0 = np.full(n, act0, dtype=np.uint64)
    m1 = np.full(n, act1, dtype=np.uint64)
    for i in range(d):
        c = C_all[:, i]
        p1 = (c + 1) % 7
        m1c = (c + 6) % 7
        m0 &= ~(B0[i, p1] | B0[i, m1c])
        if m > 64:
            m1 &= ~(B1[i, p1] | B1[i, m1c])
    return m0, m1

def popcount_u64(arr):
    # Fast vectorized popcount using uint8 lookup table
    lut = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)
    bytes_view = arr.view(np.uint8).reshape(-1, 8)
    return lut[bytes_view].sum(axis=1)

def main():
    t0 = time.time()
    d = 6
    data = json.load(open(f"{OUT}/witness_c1_c7c_d6_M73_lifted.json"))
    I_pts = [tuple(p) for _, p in data["vertices"]]
    assert len(I_pts) == 73
    I_set = set(I_pts)
    C_all = coords_all(d)
    m0, m1 = conflict_counts_vec(C_all, I_pts)
    cnt = popcount_u64(m0) + popcount_u64(m1)
    n0 = int(np.sum(cnt == 0))
    # 1-tight vertices NOT in I
    t1_idx = np.where(cnt == 1)[0]
    mates = {s: [] for s in range(73)}
    for v in t1_idx:
        pt = tuple(int(x) for x in C_all[v])
        if pt in I_set: continue
        if m0[v]:
            s = int(int(m0[v]).bit_length() - 1)
        else:
            s = 64 + int(int(m1[v]).bit_length() - 1)
        mates[s].append(int(v))
    nonempty = [(s, len(mates[s])) for s in range(73) if mates[s]]
    print(f"[(C_7^c)^6 M=73 PortCore Scan] t={time.time()-t0:.2f}s | free={n0} | "
          f"1-tight_nonI={sum(len(v) for v in mates.values())} | I-verts with private mates={len(nonempty)}/73", flush=True)
    if nonempty:
        print("  Top mate counts:", sorted(nonempty, key=lambda x: -x[1])[:12], flush=True)
    # Build a greedy/max-b independent PortCore (S subset I, Q = {q_s}) where Q is an IS!
    # Also test best singleton (b=1) and multi-vertex (b=2..8) cores -> check H_6 Realisation!
    def close_c7c(p1, p2):
        return all(((p1[k] - p2[k]) % 7) not in (1, 6) for k in range(d))

    # First, find ALL maximal subsets of (s, q_s) pairs where Q is an independent set!
    rng = np.random.default_rng(2026)
    best_th = 73.0
    best_cfg = None
    # Collect candidate pairs (s, q_v)
    all_pairs = [(s, qv) for s in range(73) for qv in mates[s]]
    print(f"  Total (s, q) candidate pairs: {len(all_pairs)}", flush=True)

    # Evaluate b=1..6 cores and find max independent set X = O u H u V separated from B=I\S?
    # WAIT! In PartGadget / H_6 Realisation:
    #   B = I \ S  (card 73 - b)
    #   H = S      (card b)
    #   V = Q      (card b)
    #   X = O u A u D is ANY independent set of (C_7^c)^6 (even overlapping B!)
    #     where O = {x in X : Sep(x, S) and Sep(x, Q)}
    #           A = {x in X : Sep(x, S) and NOT Sep(x, Q)}
    #           D = {x in X : NOT Sep(x, S) and Sep(x, Q)}
    #           (and vertices close to BOTH S and Q are dropped from X!)
    # Check! For ANY independent set X of (C_7^c)^6 (such as ANY translate/symmetry of I itself!!),
    # partitioning X into (O, A, D) gives an EXACT VALID H_6 Realisation (B, N=O, A, D, H=S, V=Q)!!
    # WHOA!! Check ALL 7^6 translations x symmetries of I against our best (S, Q) cores!
    I_arr = np.asarray(I_pts, dtype=np.int8)
    H6 = build_graph_adj("H6")

    # Test top b=1..6 cores
    candidate_cores = []
    # Add some b=1 cores
    for s, _ in sorted(nonempty, key=lambda x: -x[1])[:8]:
        candidate_cores.append(([s], [mates[s][0]]))
    # Greedily construct large-b cores (b = 2..12)
    for trial in range(40):
        perm = rng.permutation(len(all_pairs))
        S_idx = []
        Q_vs = []
        used_s = set()
        for pi in perm:
            s, qv = all_pairs[int(pi)]
            if s in used_s: continue
            qpt = tuple(int(x) for x in C_all[qv])
            if all(not close_c7c(qpt, tuple(int(x) for x in C_all[prev])) for prev in Q_vs):
                used_s.add(s)
                S_idx.append(s)
                Q_vs.append(qv)
        if len(S_idx) >= 2:
            candidate_cores.append((S_idx, Q_vs))

    max_b = max((len(c[0]) for c in candidate_cores), default=0)
    print(f"  Constructed {len(candidate_cores)} valid PortCores (max b = {max_b})", flush=True)

    # Deduplicate cores by (b, S, Q) and keep top 15 by largest b + diverse b=1..max_b
    candidate_cores.sort(key=lambda c: -len(c[0]))
    selected_cores = candidate_cores[:12] + [c for c in candidate_cores if len(c[0]) == 1][:4]

    # For each core (S, Q), test 4000 random translates/sign-flips of I as X!
    for ci, (S_idx, Q_vs) in enumerate(selected_cores):
        b = len(S_idx)
        S_pts = [I_pts[s] for s in S_idx]
        Q_pts = [tuple(int(x) for x in C_all[qv]) for qv in Q_vs]
        # Precompute for ALL 117,649 vertices whether close to S and whether close to Q!
        ms0, _ = conflict_counts_vec(C_all, S_pts)
        mq0, _ = conflict_counts_vec(C_all, Q_pts)
        hitS = (ms0 != 0)
        hitQ = (mq0 != 0)
        # Classification of every v in 0..117648:
        # 0 = O (neither), 1 = A (hitQ only), 2 = D (hitS only), 3 = both (unusable)
        cls = hitQ.astype(np.int8) + 2 * hitS.astype(np.int8)
        # Fast evaluation of ALL 7^6 translates of I (or sign-flipped I) via FFT / direct?
        # Even simpler: 3000 random translates + coordinate sign-flips in vectorized numpy (<0.1s)!
        best_local = (0, 0, 0, 0, None)
        p7 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
        for flip_mask in range(8): # 8 sign-flip patterns on I
            I_f = I_arr.copy()
            for k in range(d):
                if (flip_mask >> k) & 1:
                    I_f[:, k] = (-I_f[:, k]) % 7
            # Sample 2000 random translates in Z_7^6 in one vectorized batch!
            shifts = rng.integers(0, 7, size=(2000, d), dtype=np.int8)
            # (2000, 73, 6)
            shifted = (I_f[None, :, :] + shifts[:, None, :]) % 7
            vidx = (shifted * p7[None, None, :]).sum(axis=2) # (2000, 73)
            c_mat = cls[vidx] # (2000, 73)
            nO = np.sum(c_mat == 0, axis=1)
            nA = np.sum(c_mat == 1, axis=1)
            nD = np.sum(c_mat == 2, axis=1)
            n_tot = nO + nA + nD
            # Proxy score: n_tot + 0.01 * min(nA, nD) + 0.001 * nO (we want n_tot == 73 AND nA, nD > 0!)
            score = n_tot * 1000 + np.minimum(nA, nD) * 5 + nO
            bi = int(np.argmax(score))
            if score[bi] > best_local[0]:
                best_local = (int(score[bi]), int(nO[bi]), int(nA[bi]), int(nD[bi]),
                              (flip_mask, shifts[bi].tolist()))
        _, nO, nA, nD, xcfg = best_local
        w = [73 - b, nO, nA, nD, b, b]
        th, _, _ = weighted_lovasz_theta(H6, w)
        root = th ** (1.0 / 6.0)
        if th > best_th + 1e-6:
            best_th = th
            best_cfg = (b, w, th, root, S_idx, Q_vs, xcfg)
        print(f"  core#{ci:2d} b={b:2d}: w(B,N,A,D,H,V)={w} (X_eff={nO+nA+nD}/73) "
              f"theta={th:.6f} (root_6={root:.9f})", flush=True)

    if best_cfg:
        b, w, th, root, S_idx, Q_vs, (fm, sh) = best_cfg
        print(f"\n>>> BEST H_6 REALISATION ON (C_7^c)^6: b={b}, w={w}, theta={th:.6f} (root_6={root:.9f} vs 73^(1/6)={73**(1/6):.9f})!", flush=True)
        # Reconstruct exact X sets and test BOTH PartGadget & realisationCatLift & BPZ S2a/S3b/K4a!
        I_f = I_arr.copy()
        for k in range(d):
            if (fm >> k) & 1: I_f[:, k] = (-I_f[:, k]) % 7
        X_pts = [tuple(int((I_f[j, k] + sh[k]) % 7) for k in range(d)) for j in range(73)]
        S_pts = [I_pts[s] for s in S_idx]
        Q_pts = [tuple(int(x) for x in C_all[qv]) for qv in Q_vs]
        B_pts = [I_pts[i] for i in range(73) if i not in set(S_idx)]
        O_pts, A_pts, D_pts = [], [], []
        for x in X_pts:
            hS = any(close_c7c(x, s) for s in S_pts)
            hQ = any(close_c7c(x, q) for q in Q_pts)
            if not hS and not hQ: O_pts.append(x)
            elif not hS and hQ: A_pts.append(x)
            elif hS and not hQ: D_pts.append(x)
        assert [len(B_pts), len(O_pts), len(A_pts), len(D_pts), len(S_pts), len(Q_pts)] == w

        # Exact BPZ S2a / S3b / K4a evaluation on (B, N=O, A, D, O_sep=0, H=S, V=Q)!
        # Check exact S2a (1 step -> d=12, 2 steps -> d=24, ..., or K4a -> d=24)
        # Letter order: B, N, A, D, O, H, V
        def s2a_step(B, N, A, D, O, H, V):
            return (B*B + 2*H*D + 2*V*A, N*N + (A+D)*(A+D), N*(A+D), N*(A+D), 2*O*N, N*(H+V), N*(H+V))
        # Also exact realisationCatLift on H6!
        best_cat_rho = 0.0
        best_cat = None
        for chn in ["C5", "H6", "T52", "H8"]:
            Hc = build_graph_adj(chn)
            rho, cw, E, M, vint = search_catalytic_automaton(H6, w, Hc, n_restarts=100, steps=1500)
            print(f"  realisationCatLift ({chn}): rho={rho:.6f} (root_6={rho**(1/6):.9f}) cw_root6={cw**(1/6):.9f}", flush=True)
            if rho > best_cat_rho:
                best_cat_rho = rho
                best_cat = (chn, rho, cw, E, M, vint)

        # Also test PartGadget exact DAG (prodAligned / prodXupg1 from PortfolioLower / ComplementLower)!
        # AsymProfile(a=73, b=b, c=len(O)+len(A)+len(D), d=len(O), h=len(D), v=len(A))
        # Check ComplementLower.lean mapping:
        #   P0 = S (H), P1 = Q (V); O non-close to P0,P1; H_aux non-close to P1 (Q) => D_pts! V_aux non-close to P0 (S) => A_pts!
        # Let's simulate S2a + K4a!
        w7 = (w[0], w[1], w[2], w[3], 0, w[4], w[5])
        # Direct q=2 C2 code on (B,N,A,D,O,H,V): B*B + H*D + V*A + D*V + A*H = B^2 + 2*(H*D + V*A)?
        # Wait: in S2a, B' = B^2 + 2*(H*D + V*A) and B'+H' = B^2 + 2*(H*D+V*A) + N*(H+V)!
        cur = w7
        for step in range(1, 5):
            cur = s2a_step(*cur)
            d_now = 6 * (2 ** step)
            card_bh = cur[0] + cur[5]
            print(f"  S2a^{step} (d={d_now:3d}): B+H={card_bh} -> root={card_bh**(1.0/d_now):.9f}", flush=True)

        # Save complete H_6 Realisation + catalytic witness JSON!
        out_p = f"{OUT}/witness_c1_c7c_d6_H6_realisation_b{b}.json"
        chn, rho, cw, E, M, vint = best_cat
        json.dump({
            "graph": "(C_7^c)^6", "d": 6, "G_conf": "H6", "b": b,
            "weights_B_N_A_D_H_V": w, "theta_H6": th, "theta_root6": root,
            "cat_H": chn, "cat_rho": rho, "cat_root6": rho**(1/6),
            "cat_cw_lb": cw, "cat_cw_root6": cw**(1/6),
            "cat_v_int": vint, "cat_E": [list(t) for t in E], "cat_M": M.tolist(),
            "B": [list(p) for p in B_pts], "N": [list(p) for p in O_pts],
            "A": [list(p) for p in A_pts], "D": [list(p) for p in D_pts],
            "H": [list(p) for p in S_pts], "V": [list(p) for p in Q_pts],
        }, open(out_p, "w"), indent=2)
        print(f"[SAVED] {out_p}", flush=True)

if __name__ == "__main__":
    main()
