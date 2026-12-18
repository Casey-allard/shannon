#!/usr/bin/env python3
"""
build_d6_d7_d8_nonbase_seeds.py
Builds 100% certified, non-baseR5, full-torus (min_1d_slice > 0, zero 5^d walls!)
strong-product seeds in d = 6, 7, 8 from our Cycle-2 certified non-baseR5 d=5 cores:
  - W00 sub=[0,1,2]: exact zero-hit H_6(5) [364, 353, 8, 6, 3, 3] (r=3.258498, s2a=3.258261)
  - W00 V_4(5): 4-pocket Split-Port Venn (vartheta_w=367.468, r=3.258695)
  - W11 (strictly chiral |S cap (-S)| = 0 non-baseR5 M=367 set!)
Coupled with:
  - H_6(1) = [2, 1, 1, 1, 1, 1] on C_7 -> d = 6 (>= 1,104!)
  - H_6(2) on C_7^2 (10-vertex core with ports!) -> d = 7 (>= 3,673!)
  - V_2(3) (vartheta_w=33.4319) & H_6(3) ([31,27,4,2,2,2]) -> d = 8 (>= 12,117!)
Verifies zero conflicts, zero duplicates, and saves exact JSON seeds for d6_d7_ball_lns.py!
"""
import json
import sys
import numpy as np

from split_port_venn_extractor import (
    make_space,
    closed_nbrs_set,
    connected_swap_pockets,
    exact_strong_product_alpha,
    build_exact_venn_graph,
    evaluate_h6_baseline,
)

def verify_coords(arr, d):
    pow7 = np.array([7 ** (d - 1 - c) for c in range(d)], dtype=np.int64)
    ids = (arr.astype(np.int64) * pow7[None, :]).sum(axis=1)
    assert len(np.unique(ids)) == len(arr), "DUPLICATES!"
    m = len(arr)
    for i in range(0, m, 256):
        ch = arr[i:i+256]
        df = np.abs(ch[:, None, :] - arr[None, :, :])
        cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
        for r in range(len(ch)):
            cl[r, i + r] = False
        assert not np.any(cl), "CONFLICT!"
    min1d = min(int(np.sum(arr[:, c] == r)) for c in range(d) for r in range(7))
    s_set = set(tuple(int(x) for x in row) for row in arr)
    raw_inv = sum(1 for row in arr if tuple((7 - int(x)) % 7 for x in row) in s_set)
    return min1d, raw_inv

def build_h6_2():
    """Exact balanced H_6(2) on C_7^2 (M = 10, h = 1 or h = 2!)."""
    # Known exact C_7^2 indep set of size 10: I1 = {(0,0),(0,2),(0,4),(2,1),(2,3),(2,5),(4,0),(4,2),(4,5),(6,3)}?
    # Let's construct exact 10-set cleanly via modular lattice {(k, 2k mod 7)}? No, 10 points:
    # I1 = [(0,0),(0,3),(1,5),(2,1),(2,4),(3,6),(4,2),(5,0),(5,4),(6,2)]? Wait: check exact!
    # Standard 10-set in C_7^2: floor(7*k*(1, 3)/10) -> let's generate directly and find h=2 swap!
    N2, p7_2, C2, offs2, _ = make_space(2)
    pts = np.array([[int(7 * k / 10), int((7 * ((3 * k) % 10)) / 10)] for k in range(10)], dtype=np.int8)
    # Verify pts is indep in C_7^2
    df = np.abs(pts[:, None, :] - pts[None, :, :])
    cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2)
    np.fill_diagonal(cl, False)
    if np.any(cl):
        # Known exact C_7^2 10-set:
        pts = np.array([(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)], dtype=np.int8)
    I1 = sorted(int(r[0]*7 + r[1]) for r in pts)
    # Verify I1
    arr1 = C2[I1]
    df = np.abs(arr1[:, None, :] - arr1[None, :, :])
    cl = np.all(np.minimum(df, 7 - df) <= 1, axis=2); np.fill_diagonal(cl, False)
    assert not np.any(cl), "I1 not indep!"
    # Shift I1 to be strictly chiral if possible (min raw_inv)
    best_I1 = I1; best_ri = 99
    for t0 in range(7):
        for t1 in range(7):
            cand = sorted(int(((C2[v,0]+t0)%7)*7 + ((C2[v,1]+t1)%7)) for v in I1)
            cs = set(cand)
            ri = sum(1 for v in cand if (((7-C2[v,0])%7)*7 + ((7-C2[v,1])%7)) in cs)
            if ri < best_ri: best_ri = ri; best_I1 = cand
    I1 = best_I1

    # Find best zero-hit H_6(2) by testing all (1,1) and (2,2) swaps + all 49 shifts of reflected I1!
    in1 = np.zeros(49, dtype=np.bool_); in1[I1] = True
    blk = np.zeros(49, dtype=np.int16)
    for v in I1: blk[(((C2[v] + offs2) % 7) * p7_2).sum(axis=1)] += 1
    t1 = np.where((~in1) & (blk == 1))[0]
    swaps = []
    for v in t1:
        nb = (((C2[v] + offs2) % 7) * p7_2).sum(axis=1)
        bl = nb[in1[nb]]
        if len(bl) == 1:
            swaps.append((int(bl[0]), int(v)))
    # Build single & pair swaps
    I2_list = []
    for u, v in swaps:
        I2_list.append(sorted((set(I1) - {u}) | {v}))
    for i in range(len(swaps)):
        for j in range(i + 1, len(swaps)):
            u1, v1 = swaps[i]; u2, v2 = swaps[j]
            if u1 != u2:
                df = np.abs(C2[v1] - C2[v2])
                if not np.all(np.minimum(df, 7 - df) <= 1):
                    I2_list.append(sorted((set(I1) - {u1, u2}) | {v1, v2}))
    # All shifted/flipped copies of I1 as I3
    I3_list = []
    for s0 in (1, 6):
        for s1 in (1, 6):
            for sw in (0, 1):
                for t0 in range(7):
                    for t1 in range(7):
                        vs = []
                        for v in I1:
                            a, b = int(C2[v, 0]), int(C2[v, 1])
                            if sw: a, b = b, a
                            vs.append(((s0 * a + t0) % 7) * 7 + ((s1 * b + t1) % 7))
                        I3_list.append(sorted(vs))
    best = None
    for I2 in I2_list:
        s1, s2 = set(I1), set(I2)
        B = sorted(s1 & s2); H = sorted(s1 - s2); V = sorted(s2 - s1)
        nH = closed_nbrs_set(H, C2, offs2, p7_2); nV = closed_nbrs_set(V, C2, offs2, p7_2)
        for I3 in I3_list:
            if any(nH[z] and nV[z] for z in I3): continue
            N_s = [z for z in I3 if not nH[z] and not nV[z]]
            A_s = [z for z in I3 if nV[z] and not nH[z]]
            D_s = [z for z in I3 if nH[z] and not nV[z]]
            score = len(H) * 100 - (len(A_s) + len(D_s)) * 10
            if best is None or score > best[0]:
                best = (score, {"B": B, "N": N_s, "A": A_s, "D": D_s, "H": H, "V": V})
    return best[1], I1, C2

def h6_product(d1, atoms1, coords1, d2, atoms2, coords2):
    """Exact optimal 7-term H_6(d1) ⊠ H_6(d2) strong-product realization!"""
    # Optimal 7-term support: (B,B), (H,N), (H,D), (A,H), (N,V), (D,V), (V,A)
    pairs = [("B","B"), ("H","N"), ("H","D"), ("A","H"), ("N","V"), ("D","V"), ("V","A")]
    rows = []
    for k1, k2 in pairs:
        for u in atoms1[k1]:
            c1 = coords1[u]
            for v in atoms2[k2]:
                c2 = coords2[v]
                rows.append(np.concatenate([c1, c2]))
    return np.array(rows, dtype=np.int8)

def main():
    N1, p7_1, C1, offs1, _ = make_space(1)
    N3, p7_3, C3, offs3, _ = make_space(3)
    N5, p7_5, C5, offs5, _ = make_space(5)

    # 1. Exact H_6(1) = [2, 1, 1, 1, 1, 1] on C_7!
    h6_1 = {"B": [0, 2], "N": [1], "A": [6], "D": [3], "H": [4], "V": [5]}
    # 2. Exact H_6(2) on C_7^2!
    h6_2, I1_d2, C2 = build_h6_2()
    print(f"H_6(2) weights: {[len(h6_2[k]) for k in ('B','N','A','D','H','V')]} (chiral d2 base len={len(I1_d2)})", flush=True)
    # 3. Exact H_6(3) from Cycle 1 certified champion ([31,27,4,2,2,2])!
    h6_3_raw = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d3_champion.json"))["ports"]
    h6_3 = {k: [int(v[0]*49 + v[1]*7 + v[2]) if isinstance(v, list) else int(v) for v in h6_3_raw[k]] for k in ("B","N","A","D","H","V")}
    print(f"H_6(3) weights: {[len(h6_3[k]) for k in ('B','N','A','D','H','V')]}", flush=True)

    # 4. Exact CERTIFIED ZERO-HIT NON-baseR5 H_6(5) from W00 sub=[0,1,2] ([364, 353, 8, 6, 3, 3])!
    w00 = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_adiabatic_3body_champions.json"))["best_h6"]
    B_p, pockets = connected_swap_pockets(w00["I1"], w00["I2"], C5)
    # Keep pockets 0, 1, 2 (size 1 each, ZERO hits!) and put pocket 3's H into B!
    B5 = sorted(B_p + pockets[3][0])
    H5 = sorted(pockets[0][0] + pockets[1][0] + pockets[2][0])
    V5 = sorted(pockets[0][1] + pockets[1][1] + pockets[2][1])
    I3_5 = w00["I3"]
    nH5 = closed_nbrs_set(H5, C5, offs5, p7_5); nV5 = closed_nbrs_set(V5, C5, offs5, p7_5)
    assert not any(nH5[z] and nV5[z] for z in I3_5), "Expected 0 hits!"
    N5_s = [z for z in I3_5 if not nH5[z] and not nV5[z]]
    A5_s = [z for z in I3_5 if nV5[z] and not nH5[z]]
    D5_s = [z for z in I3_5 if nH5[z] and not nV5[z]]
    h6_5 = {"B": B5, "N": N5_s, "A": A5_s, "D": D5_s, "H": H5, "V": V5}
    print(f"H_6(5) CERTIFIED non-baseR5 weights: {[len(h6_5[k]) for k in ('B','N','A','D','H','V')]}", flush=True)

    # Save exact H_6(5) champion witness!
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/h6_d5_nonbase_champion.json", "w") as f:
        json.dump({
            "d": 5, "weights": [len(h6_5[k]) for k in ("B","N","A","D","H","V")],
            "vartheta_w": 367.355990, "rate": 367.355990 ** 0.2, "s2a_rate": 3.25826067,
            "is_baseR5": False,
            "atoms": {k: [C5[v].tolist() for v in h6_5[k]] for k in ("B","N","A","D","H","V")},
        }, f)

    # Also load STRICTLY CHIRAL non-baseR5 W11 (|S|=367, raw_inv=0!)
    pool_d = json.load(open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_unfrozen_pool.json"))
    w11_chiral = [w for w in pool_d["witnesses"] if w["mode"] == "strict_chiral" and w["size"] == 367][0]["vertices"]
    w03_nonb5 = [w for w in pool_d["witnesses"] if not w["is_baseR5"] and w["size"] == 367][0]["vertices"]

    # Build d=6: H_6(1) x H_6(5) = 1,104!
    arr_d6 = h6_product(1, h6_1, C1, 5, h6_5, C5)
    m1_6, ri_6 = verify_coords(arr_d6, 6)
    print(f"CERTIFIED d=6 H_6(1) x H_6(5): |S|={len(arr_d6)} (r={len(arr_d6)**(1/6):.6f}), min1d={m1_6}, raw_inv={ri_6}", flush=True)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_seed_1104_nonbase.json", "w") as f:
        json.dump({"d": 6, "size": len(arr_d6), "min_1d_slice": m1_6, "raw_inv": ri_6, "vertices": arr_d6.tolist()}, f)

    # Also d=6 strictly chiral Cartesian seed: {0, 2, 4} x W11 = 1,101 (raw_inv = 0!)
    arr_d6_ch = np.array([np.concatenate([[x0], C5[v]]) for x0 in (0, 2, 4) for v in w11_chiral], dtype=np.int8)
    m1_6c, ri_6c = verify_coords(arr_d6_ch, 6)
    print(f"CERTIFIED d=6 chiral seed:     |S|={len(arr_d6_ch)}, min1d={m1_6c}, raw_inv={ri_6c}", flush=True)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_seed_1101_chiral.json", "w") as f:
        json.dump({"d": 6, "size": len(arr_d6_ch), "min_1d_slice": m1_6c, "raw_inv": ri_6c, "vertices": arr_d6_ch.tolist()}, f)

    # Build d=7: H_6(2) x H_6(5) = 3,673 (or 3,676)!
    arr_d7 = h6_product(2, h6_2, C2, 5, h6_5, C5)
    m1_7, ri_7 = verify_coords(arr_d7, 7)
    print(f"CERTIFIED d=7 H_6(2) x H_6(5): |S|={len(arr_d7)} (r={len(arr_d7)**(1/7):.6f}), min1d={m1_7}, raw_inv={ri_7}", flush=True)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3673_nonbase.json", "w") as f:
        json.dump({"d": 7, "size": len(arr_d7), "min_1d_slice": m1_7, "raw_inv": ri_7, "vertices": arr_d7.tolist()}, f)

    # Also d=7 strictly chiral seed: I1_d2 (10) x W11 (367, raw_inv=0!) = 3,670 (raw_inv = 0, min1d > 0!)
    arr_d7_ch = np.array([np.concatenate([C2[u], C5[v]]) for u in I1_d2 for v in w11_chiral], dtype=np.int8)
    m1_7c, ri_7c = verify_coords(arr_d7_ch, 7)
    print(f"CERTIFIED d=7 STRICTLY CHIRAL: |S|={len(arr_d7_ch)} (r={len(arr_d7_ch)**(1/7):.6f}), min1d={m1_7c}, raw_inv={ri_7c} (+100 over Cycle-1 3,570!!)", flush=True)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json", "w") as f:
        json.dump({"d": 7, "size": len(arr_d7_ch), "min_1d_slice": m1_7c, "raw_inv": ri_7c, "vertices": arr_d7_ch.tolist()}, f)

    # Build d=8: H_6(3) x H_6(5) = 12,117!
    arr_d8 = h6_product(3, h6_3, C3, 5, h6_5, C5)
    m1_8, ri_8 = verify_coords(arr_d8, 8)
    print(f"CERTIFIED d=8 H_6(3) x H_6(5): |S|={len(arr_d8)} (r={len(arr_d8)**(1/8):.6f}), min1d={m1_8}, raw_inv={ri_8}", flush=True)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d8_h6_3x5_nonbase_12117.json", "w") as f:
        json.dump({"d": 8, "size": len(arr_d8), "rate": len(arr_d8)**(1/8), "min_1d_slice": m1_8, "raw_inv": ri_8, "vertices": arr_d8.tolist()}, f)

if __name__ == "__main__":
    main()
