#!/usr/bin/env python3
"""
Inspect the exact mechanism of S_8 (C_5^{⊠8}, L_inf = 0.360000 = (3/5)^2)
and test whether Theorem C7-S1 iterates cleanly to S_16 (C_5^{⊠16}, L_inf <= (3/5)^3 = 0.216)
and gives a general inductive proof of L_inf -> 0 on C_5^{⊠2^k} (completely refuting Conj C6-B2!).

Zero-shared-code, CPU-only <= 4T.
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import List, Tuple

import numpy as np


def make_J4() -> List[Tuple[int, int, int, int]]:
    Lm = [(a, (3 * a) % 5) for a in range(5)]
    A1 = [(0, 0), (1, 2), (3, 1)]
    u1, u2 = (2, 4), (4, 3)
    def coset_Lm(u):
        return [((u[0] + v[0]) % 5, (u[1] + v[1]) % 5) for v in Lm if v != (0, 0)]
    pts = []
    for a in A1:
        for b in A1:
            pts.append(a + b)
    for w in coset_Lm(u1):
        pts.append(u1 + w)
    for w in coset_Lm(u2):
        pts.append(u2 + w)
    for z in coset_Lm(u2):
        pts.append(z + u1)
    for z in coset_Lm(u1):
        pts.append(z + u2)
    return pts


def fiber_switch_general(H1, C1, C2):
    H1_s, C1_s, C2_s = set(H1), set(C1), set(C2)
    U1 = sorted(H1_s & C1_s)
    U2 = sorted(H1_s & C2_s)
    assert len(U1) == len(U2) and len(U1) > 0
    assert not (set(U1) & set(U2))
    A1 = sorted(H1_s - set(U1) - set(U2))
    C1_rem = sorted(C1_s - set(U1))
    C2_rem = sorted(C2_s - set(U2))
    pts = []
    for a in A1:
        for b in A1:
            pts.append(a + b)
    for u in U1:
        for w in C1_rem:
            pts.append(u + w)
    for u in U2:
        for w in C2_rem:
            pts.append(u + w)
    for v in U1:
        for z in C2_rem:
            pts.append(z + v)
    for v in U2:
        for z in C1_rem:
            pts.append(z + v)
    return pts


def apply_aut(pts, perm, signs, shift):
    d = len(perm)
    return [tuple((signs[k] * p[perm[k]] + shift[k]) % 5 for k in range(d)) for p in pts]


def fft_nd(pts, d):
    arr = np.zeros((5,) * d, dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    return np.fft.fftn(arr)


def main():
    t0 = time.perf_counter()
    cfg = json.loads(Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/test_c5_8_linf_kill_out.json").read_text())
    J4 = make_J4()
    C1_4 = apply_aut(J4, (0, 2, 1, 3), (1, 4, 1, 4), tuple(cfg["C1_shift"]))
    C2_4 = apply_aut(J4, (0, 3, 1, 2), (1, 4, 1, 1), tuple(cfg["C2_shift"]))
    U1_4 = sorted(set(J4) & set(C1_4))
    U2_4 = sorted(set(J4) & set(C2_4))
    print(f"=== [1] ANATOMY OF S_8 (d=8, M=625, L_inf=0.360000 = (3/5)^2) ===", flush=True)
    print(f"  U1_4 ({len(U1_4)}): {U1_4}", flush=True)
    print(f"  U2_4 ({len(U2_4)}): {U2_4}", flush=True)
    S8 = fiber_switch_general(J4, C1_4, C2_4)
    assert len(S8) == 625 and len(set(S8)) == 625

    # Inspect peak frequencies of S8 (where |F(xi)|/625 >= 0.25)!
    F8 = fft_nd(S8, 8)
    absF8 = np.abs(F8) / 625.0
    absF8[(0,) * 8] = 0.0
    hi_idx = np.argwhere(absF8 >= 0.25)
    print(f"  Number of frequencies in S8 with |F|/625 >= 0.25: {len(hi_idx)}", flush=True)
    for ix in hi_idx[:12]:
        t = tuple(int(v) for v in ix)
        print(f"    xi={t}: |F|/625 = {absF8[t]:.6f}", flush=True)

    # Check: ALL peaks of S8 >= 0.25 are ONLY weight-2 frequencies on the 4 pairs (0,1), (2,3), (4,5), (6,7)!!
    # NOW TEST: What is the intersection size of S8 with coordinate-permuted S8 that mixes ALL 4 pairs?!
    # Take perm_a = (0, 2, 4, 6, 1, 3, 5, 7) and perm_b = (0, 4, 1, 5, 2, 6, 3, 7) (or several random pair-breaking perms)!
    # Notice: finding max shift intersection |S8 ∩ (sigma(S8) + sh)| takes ONLY 625*625 = 390,625 ops (~0.05s in numpy)!
    print("\n=== [2] TESTING S_8 -> S_16 (d=16, M=390,625) VIA THEOREM C7-S1 ===", flush=True)
    S8_arr = np.array(S8, dtype=np.int32)
    pow5 = np.array([5 ** k for k in range(8)], dtype=np.int32)

    # Wait: ALSO check if a SIMPLE tensor-lifted permutation works!
    # In S8, the 4 blocks are (0,1), (2,3), (4,5), (6,7).
    # What if we simply permute (0,2,1,3, 4,6,5,7)? Wait: (0,2) and (1,3) mix pairs 1&2, (4,6) and (5,7) mix pairs 3&4!
    # Better yet: perm1 = (0,4,1,5, 2,6,3,7) mixes halves!
    # Let's test 12 pair-destroying permutations + sign flips to see max intersection sizes s!
    perms_to_try = [
        ("p_half1", (0, 2, 1, 3, 4, 6, 5, 7), (1, 4, 1, 4, 1, 4, 1, 4)),
        ("p_half2", (0, 3, 1, 2, 4, 7, 5, 6), (1, 4, 1, 1, 1, 4, 1, 1)),
        ("p_cross1", (0, 4, 2, 6, 1, 5, 3, 7), (1, 1, 1, 1, 1, 1, 1, 1)),
        ("p_cross2", (0, 5, 2, 7, 1, 4, 3, 6), (1, 4, 1, 4, 1, 4, 1, 4)),
        ("p_rot1", (0, 2, 4, 6, 1, 3, 5, 7), (1, 4, 1, 1, 1, 4, 1, 1)),
        ("p_rot2", (0, 3, 5, 7, 1, 2, 4, 6), (1, 1, 1, 4, 1, 4, 1, 1)),
        ("p_cyc1", (0, 2, 3, 5, 4, 6, 7, 1), (1, 1, 1, 1, 1, 1, 1, 1)),
        ("p_cyc2", (0, 3, 2, 6, 4, 7, 5, 1), (1, 4, 1, 1, 1, 4, 1, 4)),
    ]
    cands_by_s = {}
    for pname, perm, signs in perms_to_try:
        P_arr = (S8_arr[:, list(perm)] * np.array(signs, dtype=np.int32)) % 5
        # Compute all 625*625 differences (S8[i] - P[j]) mod 5 encoded as base-5 int!
        diffs = (S8_arr[:, None, :] - P_arr[None, :, :]) % 5  # (625, 625, 8)
        codes = diffs @ pow5  # (625, 625)
        vals, cnts = np.unique(codes, return_counts=True)
        mx = int(np.max(cnts))
        top_s = sorted(set(int(c) for c in cnts if c >= 25), reverse=True)[:5]
        print(f"  {pname:10s}: max_s = {mx:3d} (top >=25: {top_s})", flush=True)
        # Store shifts with large s!
        for c_val in top_s[:3]:
            idxs = np.where(cnts == c_val)[0][:6]
            for idx_u in idxs:
                code = int(vals[idx_u])
                sh = tuple((code // (5 ** k)) % 5 for k in range(8))
                # Find hit indices in S8
                hit_i = np.where(np.any(codes == code, axis=1))[0]
                assert len(hit_i) == c_val
                cands_by_s.setdefault(c_val, []).append((pname, perm, signs, sh, frozenset(hit_i.tolist())))

    # Check best disjoint pair (C1, C2) for S_16!
    print("\n=== [3] EXACT S_16 (d=16, M=390,625) MARGINAL & FULL-16D MIXED BOUND ===", flush=True)
    best_s16 = 1.0
    best_info = None
    for s_val in sorted(cands_by_s.keys(), reverse=True):
        lst = cands_by_s[s_val]
        if len(lst) < 2:
            continue
        found_pair = False
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                if lst[i][4] & lst[j][4]:
                    continue
                found_pair = True
                # Compute EXACT marginal 8D FFT AND EXACT mixed-frequency upper bound on ALL 5^16 frequencies!!
                ni, pi, si, shi, hi = lst[i]
                nj, pj, sj, shj, hj = lst[j]
                C1 = apply_aut(S8, pi, si, shi)
                C2 = apply_aut(S8, pj, sj, shj)
                F_C1 = fft_nd(C1, 8)
                F_C2 = fft_nd(C2, 8)
                w0 = (625 - 2 * s_val) / 625.0
                w1 = s_val / 625.0
                F_marg = w0 * F8 + w1 * (F_C1 + F_C2)
                absM = np.abs(F_marg) / 625.0
                absM[(0,) * 8] = 0.0
                m_linf = float(np.max(absM))

                # Also compute RIGOROUS UPPER BOUND on ALL mixed frequencies (xi_1 != 0, xi_2 != 0) in 16D!
                # F_S(xi1, xi2) = F_A1(xi1)F_A1(xi2) + F_U1(xi1)F_{C1\U1}(xi2) + F_U2(xi1)F_{C2\U2}(xi2)
                #                 + F_{C2\U2}(xi1)F_U1(xi2) + F_{C1\U1}(xi1)F_U2(xi2)
                U1_pts = [S8[k] for k in hi]
                U2_pts = [S8[k] for k in hj]
                F_U1 = fft_nd(U1_pts, 8)
                F_U2 = fft_nd(U2_pts, 8)
                F_A1 = F8 - F_U1 - F_U2
                F_R1 = F_C1 - F_U1
                F_R2 = F_C2 - F_U2

                def max_nz(arr):
                    a = np.abs(arr)
                    a[(0,) * 8] = 0.0
                    return float(np.max(a))

                m_A1 = max_nz(F_A1)
                m_U1 = max_nz(F_U1)
                m_U2 = max_nz(F_U2)
                m_R1 = max_nz(F_R1)
                m_R2 = max_nz(F_R2)
                # Rigorous triangle-inequality upper bound over ALL (5^8 - 1)^2 mixed frequencies:
                mixed_ub = (m_A1 * m_A1 + 2.0 * m_U1 * m_R1 + 2.0 * m_U2 * m_R2) / (625.0 ** 2)
                # Wait: notice F_U1(xi1)F_R1(xi2) + F_R2(xi1)F_U1(xi2) -> exact cross terms are:
                mixed_ub_exact = (m_A1 * m_A1 + m_U1 * m_R1 + m_U2 * m_R2 + m_R2 * m_U1 + m_R1 * m_U2) / (625.0 ** 2)
                full_16d_ub = max(m_linf, mixed_ub_exact)
                print(
                    f"  s={s_val:3d} ({ni}+{nj}): marginal_L_inf={m_linf:.6f} | "
                    f"mixed_16D_UB={mixed_ub_exact:.6f} | FULL 16D L_inf <= {full_16d_ub:.6f}!",
                    flush=True,
                )
                if full_16d_ub < best_s16:
                    best_s16 = full_16d_ub
                    best_info = {
                        "s": s_val,
                        "C1": ni,
                        "C2": nj,
                        "marginal_L_inf": round(m_linf, 8),
                        "mixed_16D_UB": round(mixed_ub_exact, 8),
                        "full_16D_L_inf_UB": round(full_16d_ub, 8),
                    }
                break
            if found_pair:
                break

    print(f"\nDone in {time.perf_counter()-t0:.2f}s. Best FULL 16D (5^16 = 152B freqs) L_inf <= {best_s16:.6f}!", flush=True)
    if best_info:
        Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/check_c7_s1_induction_out.json").write_text(
            json.dumps(best_info, indent=2)
        )


if __name__ == "__main__":
    main()
