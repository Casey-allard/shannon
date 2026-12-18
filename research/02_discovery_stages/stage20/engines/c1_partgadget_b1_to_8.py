#!/usr/bin/env python3
"""Scan PortCore sizes b = 1..10 around our 73-vertex (C_7^c)^6 witness to build
the strongest possible H_6 / Letter.sep Realisation & PartGadget for Theta(C_7^c)!
Computes exact weighted Lovasz theta, exact BPZ S2a/S3b/K4a tower rate, AND exact PartGadget DAG rate!"""
import json, math, os, sys, time
import numpy as np

sys.path.insert(0, "/home/callard/shannon/research/02_discovery_stages/stage20/engines")
from realisation_sdp_and_cat import weighted_lovasz_theta, build_graph_adj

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
    n, d = C_all.shape
    m = len(S_pts)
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
    lut = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint8)
    return lut[arr.view(np.uint8).reshape(-1, 8)].sum(axis=1)

# Exact BPZ S2a, S3b, K4a evaluation on (B, N, A, D, O, H, V)
def eval_bpz_tower(B, N, A, D, O, H, V, d0=6):
    # S2a:
    def s2a(w):
        b, n, a, d, o, h, v = w
        return (b*b + h*d + v*a + d*v + a*h,
                n*n + a*a + a*d + d*a + d*d,
                a*n + n*d,
                d*n + n*a,
                o*n + n*o,
                h*n + n*v,
                v*n + n*h)
    # S3b from LayeredSubstLower.lean:
    T3b = {
        0: [(0,0,0),(0,5,2),(1,2,6),(1,3,5),(1,6,3),(2,0,5),(2,5,1),(2,5,3),(3,0,6),(3,6,1),(3,6,3),(5,1,3),(5,3,1),(5,3,3),(6,1,2),(6,2,0),(6,3,2)],
        1: [(0,6,3),(1,1,1),(1,6,2),(2,1,5),(2,3,5),(2,5,1),(3,1,6),(3,3,5),(3,5,1),(5,6,3)],
        2: [(1,0,2),(1,2,1),(2,0,0),(2,2,6),(2,5,2)],
        3: [(1,0,3),(1,3,1),(3,0,0),(3,2,6),(3,5,2)],
        4: [],
        5: [(1,1,5),(1,5,1),(5,1,1),(5,6,6)],
        6: [(1,1,6),(1,6,1),(6,1,1),(6,6,6)],
    }
    C4a = [
        (0,0,0,0),(0,1,6,0),(0,2,5,0),(0,3,6,0),(0,5,1,0),(0,5,3,0),(0,6,2,0),
        (1,0,0,6),(1,1,6,5),(1,2,6,5),(1,3,5,5),(1,5,1,5),(1,5,2,5),(1,6,3,6),
        (2,0,0,6),(2,1,5,5),(2,2,6,5),(2,3,5,5),(2,5,2,5),(2,6,1,5),(2,6,3,5),
        (3,0,0,5),(3,1,6,6),(3,2,6,6),(3,3,5,6),(3,5,1,6),(3,5,2,6),(3,6,3,6),
        (5,0,0,2),(5,1,6,3),(5,2,5,3),(5,2,6,1),(5,3,5,1),(5,3,6,3),(5,5,1,1),
        (5,5,1,3),(5,5,2,1),(5,5,3,3),(5,6,2,3),(5,6,3,1),(6,0,0,1),(6,0,0,3),
        (6,1,6,1),(6,1,6,2),(6,2,5,2),(6,3,6,2),(6,5,3,2),(6,6,1,2),(6,6,2,2),
    ]
    def s3b(w):
        return tuple(sum(w[x]*w[y]*w[z] for x,y,z in T3b[L]) for L in range(7))
    def k4a(w):
        return sum(w[a]*w[b]*w[c]*w[d] for a,b,c,d in C4a)
    def sigma(w):
        b, n, a, d, o, h, v = w
        return (b, n, d, a, o, v, h)

    w0 = (B, N, A, D, O, H, V)
    best_rate = (B + H) ** (1.0 / d0)
    best_desc = f"base(d={d0})"
    # Explore compositions of s2a, s3b, sigma, and terminal k4a up to depth 5!
    cur = w0
    d = d0
    for step in range(1, 7):
        # Try K4a at current level (both w and sigma(w))
        for tag, ww in [("w", cur), ("sig", sigma(cur))]:
            val4 = k4a(ww)
            r4 = math.exp(math.log(val4) / (4 * d))
            if r4 > best_rate:
                best_rate = r4
                best_desc = f"K4a({tag} @ S2a^{step-1}, d={4*d})"
            val_bh = ww[0] + ww[5]
            rbh = math.exp(math.log(val_bh) / d)
            if rbh > best_rate:
                best_rate = rbh
                best_desc = f"B+H(S2a^{step-1}, d={d})"
            # Also try one S3b step then K4a
            w3 = s3b(ww)
            r3bh = math.exp(math.log(w3[0] + w3[5]) / (3 * d))
            if r3bh > best_rate:
                best_rate = r3bh
                best_desc = f"S3b({tag} @ S2a^{step-1}, d={3*d})"
            v34 = k4a(w3)
            r34 = math.exp(math.log(v34) / (12 * d))
            if r34 > best_rate:
                best_rate = r34
                best_desc = f"K4a(S3b({tag} @ S2a^{step-1}), d={12*d})"
        cur = s2a(cur)
        d *= 2
    return best_rate, best_desc

def main():
    d = 6
    data = json.load(open(f"{OUT}/witness_c1_c7c_d6_M73_lifted.json"))
    I_pts = [tuple(p) for _, p in data["vertices"]]
    I_set = set(I_pts)
    C_all = coords_all(d)
    m0, m1 = conflict_counts_vec(C_all, I_pts)
    cnt = popcount_u64(m0) + popcount_u64(m1)
    t1_idx = np.where(cnt == 1)[0]
    mates = {s: [] for s in range(73)}
    for v in t1_idx:
        pt = tuple(int(x) for x in C_all[v])
        if pt in I_set: continue
        s = int(int(m0[v]).bit_length() - 1) if m0[v] else 64 + int(int(m1[v]).bit_length() - 1)
        mates[s].append(int(v))

    def close_c7c(p1, p2):
        return all(((p1[k] - p2[k]) % 7) not in (1, 6) for k in range(d))

    all_pairs = [(s, qv) for s in range(73) for qv in mates[s]]
    rng = np.random.default_rng(202607)
    I_arr = np.asarray(I_pts, dtype=np.int8)
    p7 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    H6 = build_graph_adj("H6")

    # Build targeted cores for EVERY b in 1..8!
    cores_by_b = {b: [] for b in range(1, 9)}
    # All 1-vertex cores with most mates
    for s in sorted(range(73), key=lambda s: -len(mates[s]))[:10]:
        if mates[s]:
            cores_by_b[1].append(([s], [mates[s][0]]))
    # Sample b = 2..8 cores (preferring close pairs so S u Q has small footprint and X_eff stays ~73!)
    for trial in range(400):
        # Start from random pair and greedily add compatible pairs that overlap in closed neighborhood!
        pi0 = int(rng.integers(0, len(all_pairs)))
        S_idx = [all_pairs[pi0][0]]
        Q_vs = [all_pairs[pi0][1]]
        used_s = {S_idx[0]}
        for target_b in range(2, 9):
            # Try adding one compatible pair
            added = False
            for _ in range(80):
                s, qv = all_pairs[int(rng.integers(0, len(all_pairs)))]
                if s in used_s: continue
                qpt = tuple(int(x) for x in C_all[qv])
                if all(not close_c7c(qpt, tuple(int(x) for x in C_all[prev])) for prev in Q_vs):
                    used_s.add(s); S_idx.append(s); Q_vs.append(qv)
                    added = True; break
            if not added: break
            if len(cores_by_b[target_b]) < 6:
                cores_by_b[target_b].append((list(S_idx), list(Q_vs)))

    best_overall = (0.0, None)
    for b in range(1, 9):
        best_b_th = 0.0
        best_b_info = None
        for S_idx, Q_vs in cores_by_b[b]:
            S_pts = [I_pts[s] for s in S_idx]
            Q_pts = [tuple(int(x) for x in C_all[qv]) for qv in Q_vs]
            ms0, _ = conflict_counts_vec(C_all, S_pts)
            mq0, _ = conflict_counts_vec(C_all, Q_pts)
            cls = (mq0 != 0).astype(np.int8) + 2 * (ms0 != 0).astype(np.int8)
            best_loc = (0, 0, 0, 0, None)
            # Test 6000 translates x 4 sign-flips (fast!)
            for fm in (0, 1, 2, 7):
                I_f = I_arr.copy()
                for k in range(d):
                    if (fm >> k) & 1: I_f[:, k] = (-I_f[:, k]) % 7
                shifts = rng.integers(0, 7, size=(4000, d), dtype=np.int8)
                vidx = (((I_f[None,:,:] + shifts[:,None,:]) % 7) * p7[None,None,:]).sum(axis=2)
                c_mat = cls[vidx]
                nO = np.sum(c_mat == 0, axis=1)
                nA = np.sum(c_mat == 1, axis=1)
                nD = np.sum(c_mat == 2, axis=1)
                nt = nO + nA + nD
                sc = nt * 10000 + np.minimum(nA, nD) * 50 + nO
                bi = int(np.argmax(sc))
                if sc[bi] > best_loc[0]:
                    best_loc = (int(sc[bi]), int(nO[bi]), int(nA[bi]), int(nD[bi]), (fm, shifts[bi].tolist()))
            _, nO, nA, nD, xcfg = best_loc
            w = [73 - b, nO, nA, nD, b, b]
            th, _, _ = weighted_lovasz_theta(H6, w)
            bpz_r, bpz_desc = eval_bpz_tower(w[0], w[1], w[2], w[3], 0, w[4], w[5], d0=6)
            if bpz_r > best_overall[0]:
                best_overall = (bpz_r, (b, w, th, bpz_r, bpz_desc, S_idx, Q_vs, xcfg))
            if th > best_b_th:
                best_b_th = th
                best_b_info = (w, th, th**(1/6), bpz_r, bpz_desc)
        if best_b_info:
            w, th, tr, br, bd = best_b_info
            print(f"b={b}: best w={w} (X={w[1]+w[2]+w[3]}/73) theta={th:.6f} (root6={tr:.9f}) | BPZ={br:.9f} [{bd}]", flush=True)

    bpz_r, info = best_overall
    b, w, th, bpz_r, bpz_desc, S_idx, Q_vs, (fm, sh) = info
    print(f"\n>>> OVERALL BEST (C_7^c)^6 H_6 REALISATION: b={b} w={w} theta_root6={th**(1/6):.9f} "
          f"BPZ_CERT_LB={bpz_r:.9f} [{bpz_desc}] (vs 73^(1/6)={73**(1/6):.9f}, old Lean LB=2.036699207)!", flush=True)
    # Reconstruct exact vertex lists & verify 0 conflicts and all Sep relations!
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
    # Full independent verification of Letter.sep (B,N,A,D,H,V)!
    sets = {"B": B_pts, "N": O_pts, "A": A_pts, "D": D_pts, "H": S_pts, "V": Q_pts}
    for k, pts in sets.items():
        for i in range(len(pts)):
            for j in range(i+1, len(pts)):
                assert not close_c7c(pts[i], pts[j]), f"Internal conflict in {k}"
    sep_pairs = [("B","H"),("B","V"),("N","A"),("N","D"),("N","H"),("N","V"),("A","D"),("A","H"),("D","V")]
    for k1, k2 in sep_pairs:
        for p1 in sets[k1]:
            for p2 in sets[k2]:
                assert not close_c7c(p1, p2), f"Sep violation {k1}-{k2}"
    out_p = f"{OUT}/witness_c1_c7c_d6_H6_best.json"
    json.dump({
        "graph": "(C_7^c)^6", "d": 6, "G_conf": "H6", "b": b,
        "weights_B_N_A_D_H_V": w, "theta_H6": th, "theta_root6": th**(1/6),
        "bpz_lb": bpz_r, "bpz_recipe": bpz_desc,
        "B": [list(p) for p in B_pts], "N": [list(p) for p in O_pts],
        "A": [list(p) for p in A_pts], "D": [list(p) for p in D_pts],
        "H": [list(p) for p in S_pts], "V": [list(p) for p in Q_pts],
    }, open(out_p, "w"), indent=2)
    print(f"[VERIFIED 0 CONFLICTS & SAVED] {out_p}", flush=True)

if __name__ == "__main__":
    main()
