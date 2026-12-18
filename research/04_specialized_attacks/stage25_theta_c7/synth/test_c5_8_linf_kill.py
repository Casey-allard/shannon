#!/usr/bin/env python3
"""
5-second test of whether Theorem C7-S1 (Symmetric Fiber-Switch on C_5^{⊠4m})
breaks L_inf far below 0.55 on C_5^{⊠8} (625 pts, exact Lovász-optimal!)
by pairing H1 = J4 with shifted/permuted/chiral copies C1, C2 of J4 (or linear IS)
whose Fourier peaks are disjoint or cancel in phase!

Zero-shared-code, CPU-only <= 4T.
"""

from __future__ import annotations

import itertools
import json
import time
from pathlib import Path
from typing import List, Tuple

import numpy as np


def verify_is_c5(pts: List[Tuple[int, ...]], d: int) -> bool:
    arr = np.array(pts, dtype=np.int8)
    n = len(pts)
    for i in range(n):
        diffs = (arr[i + 1 :] - arr[i]) % 5
        if len(diffs) > 0:
            dist = np.minimum(diffs, 5 - diffs)
            if np.any(np.all(dist <= 1, axis=1)):
                return False
    return True


def fft_metrics_c5(pts: List[Tuple[int, ...]], d: int) -> dict:
    assert len(set(pts)) == len(pts), "DUPLICATE POINTS!"
    assert verify_is_c5(pts, d), f"EDGE DETECTED IN C_5^{d}!"
    M = len(pts)
    N = 5 ** d
    arr = np.zeros((5,) * d, dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    F = np.fft.fftn(arr)
    absF = np.abs(F)
    absF_nz = absF.copy()
    absF_nz[(0,) * d] = -1.0
    idx = tuple(int(v) for v in np.unravel_index(int(np.argmax(absF_nz)), absF_nz.shape))
    L_inf = float(absF_nz[idx]) / M
    E = float(np.sum(absF ** 4) / N)
    idx_grid = np.ix_(*([[0, 1, 4]] * d))
    act_sub = absF[idx_grid].copy()
    act_sub[(0,) * d] = 0.0
    max_act = float(np.max(act_sub))
    return {
        "d": d,
        "M": M,
        "zero_edges": True,
        "max_act": max_act,
        "L_inf": round(L_inf, 8),
        "argmax_xi": list(idx),
        "E_over_M3": round(E / (M ** 3), 8),
    }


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
    r"""
    Universal Theorem C7-S1:
    Given ANY 3 optimal M-element IS H1, C1, C2 in C_5^{⊠d} such that:
      U1 = H1 ∩ C1, U2 = H1 ∩ C2 satisfy |U1| == |U2| == s and U1 ∩ U2 == empty,
    return S = (A1 x A1) u (U1 x (C1\U1)) u (U2 x (C2\U2)) u ((C2\U2) x U1) u ((C1\U1) x U2)
    in C_5^{⊠2d} of exact size M^2 with ZERO edges!
    """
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


def fft_4d(pts):
    arr = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    return np.fft.fftn(arr)


def main():
    J4 = make_J4()
    J4_set = set(J4)
    F_H1 = fft_4d(J4)

    # Generate diverse pool of optimal 25-pt IS in C_5^4:
    # (a) Aut(C_5^4) orbits of J4 (perms & sign flips) shifted by all 625 shifts
    # (b) Linear IS (L+/- x L+/-) & permuted (0,2),(1,3) & (0,3),(1,2)
    base_families = []
    # Permute coordinates of J4 and flip signs
    for perm in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        for signs in [(1, 1, 1, 1), (1, 4, 1, 4), (1, 4, 1, 1), (1, 1, 1, 4)]:
            cand = [tuple((signs[k] * p[perm[k]]) % 5 for k in range(4)) for p in J4]
            base_families.append((f"J4_p{''.join(map(str,perm))}_s{''.join(map(str,signs))}", cand))
    # Also add linear subgroups (L- x L-) on all 3 pairings!
    Lm = [(a, (3 * a) % 5) for a in range(5)]
    H2 = [a + b for a in Lm for b in Lm]
    for perm in [(0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)]:
        for signs in [(1, 1, 1, 1), (1, 4, 1, 1), (1, 1, 1, 4), (1, 4, 1, 4)]:
            cand = [tuple((signs[k] * p[perm[k]]) % 5 for k in range(4)) for p in H2]
            base_families.append((f"Lin_p{''.join(map(str,perm))}_s{''.join(map(str,signs))}", cand))

    # For each base family, find shifts with intersection size s >= 3 with J4!
    print("=== SCANNING C1, C2 CANDIDATES FOR THEOREM C7-S1 ON C_5^{⊠8} ===", flush=True)
    by_s = {}
    for name, base in base_families:
        # Compute intersection sizes across all 625 shifts via difference counts!
        shift_hits = {}
        for p in J4:
            for q in base:
                sh = tuple((p[k] - q[k]) % 5 for k in range(4))
                shift_hits.setdefault(sh, []).append(p)
        for sh, hit_pts in shift_hits.items():
            s = len(hit_pts)
            if 3 <= s <= 12:
                C = [tuple((q[k] + sh[k]) % 5 for k in range(4)) for q in base]
                by_s.setdefault(s, []).append((name, sh, frozenset(hit_pts), C))

    for s in sorted(by_s.keys(), reverse=True):
        print(f"  s={s:2d}: {len(by_s[s])} candidate shifted IS found", flush=True)

    # Now pick the BEST disjoint pair (C1, C2) minimizing the EXACT marginal L_inf
    #   max_{xi != 0} | (1 - 2s/25) F_H1(xi) + (s/25) (F_C1(xi) + F_C2(xi)) | / 25!
    best_marg = 1.0
    best_cfg = None

    for s in sorted(by_s.keys(), reverse=True):
        cands = by_s[s]
        # Precompute FFTs for up to 120 diverse cands (deduplicate by hit set + family)
        dedup = []
        seen_k = set()
        for name, sh, hits, C in cands:
            key = (name, hits)
            if key not in seen_k:
                seen_k.add(key)
                dedup.append((name, sh, hits, C, fft_4d(C)))
            if len(dedup) >= 120:
                break
        n_d = len(dedup)
        w0 = (25 - 2 * s) / 25.0
        w1 = s / 25.0
        for i in range(n_d):
            ni, shi, hi, Ci, Fi = dedup[i]
            for j in range(i + 1, n_d):
                nj, shj, hj, Cj, Fj = dedup[j]
                if hi & hj:
                    continue
                F_marg = w0 * F_H1 + w1 * (Fi + Fj)
                absM = np.abs(F_marg)
                absM[0, 0, 0, 0] = 0.0
                m_linf = float(np.max(absM)) / 25.0
                if m_linf < best_marg - 1e-9:
                    best_marg = m_linf
                    best_cfg = (s, ni, shi, nj, shj, Ci, Cj, m_linf)
                    print(f"  NEW BEST MARGINAL L_inf = {m_linf:.6f} (s={s}: {ni} + {nj})", flush=True)

    # Verify FULL 8D FFT (390,625v!) of the best C_5^{⊠8} crystal!
    if best_cfg is not None:
        s, ni, shi, nj, shj, Ci, Cj, m_linf = best_cfg
        pts8 = fiber_switch_general(J4, Ci, Cj)
        m8 = fft_metrics_c5(pts8, 8)
        print(
            f"\n=== FULL 8D FFT OF BEST THEOREM C7-S1 CRYSTAL IN C_5^{{⊠8}} (625 pts, 390,625v) ===\n"
            f"  s={s} ({ni} + {nj})\n"
            f"  Marginal L_inf = {m_linf:.8f}\n"
            f"  EXACT FULL 8D L_inf = {m8['L_inf']:.8f} at xi={m8['argmax_xi']}\n"
            f"  E/M^3 = {m8['E_over_M3']:.8f} | zero_edges = {m8['zero_edges']} | max_act = {m8['max_act']:.2e}",
            flush=True,
        )
        out = {
            "s": s,
            "C1_family": ni,
            "C1_shift": list(shi),
            "C2_family": nj,
            "C2_shift": list(shj),
            "marginal_L_inf": round(m_linf, 8),
            "full_8d_metrics": m8,
        }
        Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/test_c5_8_linf_kill_out.json").write_text(
            json.dumps(out, indent=2)
        )


if __name__ == "__main__":
    main()
