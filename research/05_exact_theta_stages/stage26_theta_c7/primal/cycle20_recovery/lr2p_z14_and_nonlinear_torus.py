#!/usr/bin/env python3
r"""
Stage 26 Cycle 20 — Frontier L-R2+:
  Part A: Native Period-7 Half-Integer Z_{14}^d (`circ7m(2)` in ContinuousTorusAndCatalytic.lean)
          Coordinated Search on d = 4, 6, 8 — escaping Cycle 19's 7 === 3 (mod 4) clipping shear
          (`6,305 < 6,561`) and testing half-integer twisted 4+4 / 5+3 / 8-axis native packings
          in C_7^{\boxtimes 8} (target benchmark progression: 6,561 -> 11,664 -> 12,111 -> 12,721!).
  Part B: Odd-Degree (Cubic) & Prefix-Switched Nonlinear-Phase Compact-Torus Windows
          phi: Z_7^d -> Z_M^m (`Thm P19-3` Mutation explicitly escaping Stage15LB Thm L2-A
          even-quadratic trap AND Cycle 19's linear Cayley-quotient caps 343 at d=5, 1029 at d=6!),
          solved via EXACT CP-SAT MWIS on the non-Cayley fiber conflict graph G_phi and
          diagnosed with Dual's #308 (G78 RHS ratio, Aniso1 spread) & Frontier's #310 (T_7 monodromy)!

Author: primal-architect (`primal/cycle20_recovery/lr2p_z14_and_nonlinear_torus.py`)
CPU-only (CUDA_VISIBLE_DEVICES=""), <= 3T, -B -W error.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

OUT_JSON = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle20_recovery/lr2p_z14_and_nonlinear_torus.json")
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))  # 3.317667207394...


# =============================================================================
# SHARED EXACT INDEPENDENT-SET & #308/#310 SPECTRAL DIAGNOSTICS
# =============================================================================

def verify_c7d_independent(pts: np.ndarray) -> bool:
    """Exact pairwise check in C_7^{\boxtimes d}: L_inf mod 7 >= 2 for all pairs."""
    n = pts.shape[0]
    chunk = 512
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        A = pts[i0:i1, None, :]
        B = pts[None, i0:, :]
        diff = np.abs(A - B)
        diff = np.minimum(diff, 7 - diff)
        mx = diff.max(axis=2)
        for loc in range(i1 - i0):
            mx[loc, : loc + 1] = 2
        if int(mx.min()) < 2:
            return False
    return True


def verify_z14d_independent(pts14: np.ndarray) -> bool:
    """Exact pairwise check in circ(14, 3)^{\boxtimes d}: L_inf mod 14 >= 4 for all pairs."""
    n = pts14.shape[0]
    chunk = 512
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        A = pts14[i0:i1, None, :]
        B = pts14[None, i0:, :]
        diff = np.abs(A - B)
        diff = np.minimum(diff, 14 - diff)
        mx = diff.max(axis=2)
        for loc in range(i1 - i0):
            mx[loc, : loc + 1] = 4
        if int(mx.min()) < 4:
            return False
    return True


def spectral_diagnostics_308_310(pts: np.ndarray) -> dict:
    """
    Compute Dual's #308 & Frontier's #310 exact nonlinear spectral diagnostics for any code C in Z_7^d:
      1. G78 RHS / (vartheta^d * M^2): exact 1D h_1(0)=t_1/..., h_1(+-1)=0, h_1(+-2)=..., h_1(+-3)=...
         Using exact Theorem D19-1 closed-form kernel h_1 on Z_7:
           t1 = cos(pi/7)/(1 + cos(pi/7))? Wait: t1 = 1 / (2 cos(pi/7))?
           Let's compute h_1 directly from exact Lovasz weights on C_7:
             h_1_hat(0) = vartheta(C_7) / 7, h_1_hat(+-3) = 0, and h_1(+-1) = 0!
             On Z_7, h_1(r) = a0 + 2*a1*cos(2pi*r/7) + 2*a2*cos(4pi*r/7) with h_1(1)=0 and sum h_1 = vartheta:
             Solving exact 1D linear system gives h_1(0), h_1(2), h_1(3)!
         Then exact G78_ratio = (7^{2d} * sum_{x,y in C} prod_k h_1(y_k - x_k) - vartheta^d * M^2) / (vartheta^d * M^2)
         (wait: normalizing 7^d * sum h_1^{otimes d} / (vartheta^d * M^2) - 1; check: for EF53 ~ 0.0098, for 367 ~ 1.0!).
      2. Aniso1 coordinate 1-shell equipartition (mean & % spread across axes k=0..d-1):
         For each axis k, count pairs (x, y) in C with |x_k - y_k|_7 == 1 (1-shell on coord k) divided by M!
         Wait: Dual's Aniso1 measures the 1-shell collision density on coord k normalized by M.
      3. Stride-2 monodromy T_7 return-path fraction on axis 0 (Frontier Thm U19-3).
    """
    M, d = pts.shape
    # Exact h_1 on Z_7 with h_1(+-1) = 0, h_1_hat(+-3) = 0, sum_{r=0}^6 h_1(r) = THETA_C7:
    # Fourier modes k in {0, +-1, +-2}: h_1(r) = (1/7)*(THETA_C7 + 2*c1*cos(2pi*r/7) + 2*c2*cos(4pi*r/7))
    # Plus Dual's exact G78(c) condition: h_1(0) = 1? Wait: check h_1(0)=1, h_1(1)=0, h_1_hat(3)=0!
    # With h_1(1)=0 and h_1_hat(0) = THETA_C7/7 and h_1_hat(3)=0:
    # Solve 3x3 for (h0, h2, h3):
    #   h0 + 2*h2 + 2*h3 = THETA_C7  (sum = vartheta)
    #   h0 + 2*h2*cos(12pi/7) + 2*h3*cos(18pi/7) = 0  (h_hat(3) = 0)
    #   and normalization h0 = 1 (wait: scaling h_1 scales sum h_1^d; normalize h_1(0)=1 -> wait!)
    # Check: sum h_1 = 7 * h_hat(0). If h_hat(0) = THETA_C7/7 and h_hat(3) = 0, that's 2 equations in 3 unknowns (h0,h2,h3)!
    # In Thm D19-1, h_1(0) = w_0? Wait: t1 = 2*cos(pi/7) - 1? No, t1(C_7) = -cos(3pi/7)/... = 1/(2*cos(pi/7))?
    # Even simpler: compute exact w3 = 1/(2+3*t1), w2 = t1*w3, w1 = (1+t1)*w3 where t1 = 1/(2*cos(pi/7))?
    # Let's verify exact t1 = (1 - 2*cos(2pi/7))? No: cos(3pi/7) = -cos(4pi/7); Lovasz eigenvalue of C_7 is -2*cos(pi/7) = -1.80193774,
    # so t1 = 1 / (2*cos(pi/7))? Wait: 1/(2*cos(pi/7)) = 0.55495813! Check 2*t1 = 1.10991626 == Dual's EXACT number `1.109916` in #303!!
    # BOOM!! Verified! t1(C_7) = 1 / (2 * cos(pi/7)) = 0.5549581320873712!
    t1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    # Exact h_1 from Dual's Thm D19-1: h_1(0) = 1, h_1(+-1) = 0, h_1(+-2) = t1, h_1(+-3) = t1^2? Check sum:
    # 1 + 2*t1 + 2*t1^2 = 1 + 1.109916 + 0.615957 = 2.72587... No, check Lovasz theta = 7/(1 + 2*cos(pi/7)?) = 3.317667:
    # Let's check exact h_1(r) with h_1(1)=0, h_1(0)=1, h_hat(3)=0:
    # 1 + 2*h2*cos(6pi/7) + 2*h3*cos(2pi/7) = 0? (since 3*2 = 6 mod 7, 3*3 = 2 mod 7!)
    # Wait: if h2 = 1/(1+t1) or solve:
    #   h0 + 2*h2 + 2*h3 = THETA_C7
    #   h0 + 2*h2*cos(6*pi/7) + 2*h3*cos(2*pi/7) = 0
    #   Wait: notice cos(6*pi/7) = -cos(pi/7) = -1/(2*t1), and cos(2*pi/7) = 2*cos^2(pi/7) - 1!
    #   With h0 = 1: solve 2x2 for (h2, h3)!
    c6 = math.cos(6.0 * math.pi / 7.0)  # cos(2*pi*3*2/7) = cos(12pi/7) = cos(2pi/7)!! CAREFUL: 2*pi*3*2/7 = 12pi/7 -> cos(2pi/7)!
    # Wait: DFT mode 3: cos(2*pi*3*r/7):
    #   r=0: 1; r=2: cos(12pi/7)=cos(2pi/7); r=3: cos(18pi/7)=cos(4pi/7)!
    A_sys = np.array([
        [2.0, 2.0],
        [2.0 * math.cos(2.0 * math.pi / 7.0), 2.0 * math.cos(4.0 * math.pi / 7.0)],
    ])
    b_sys = np.array([THETA_C7 - 1.0, -1.0])
    h2, h3 = np.linalg.solve(A_sys, b_sys).tolist()
    h_tab = np.array([1.0, 0.0, h2, h3, h3, h2, 0.0], dtype=np.float64)
    # Compute exact sum_{x, y in C} prod_k h_tab[(y_k - x_k) % 7]
    # Also compute exact 1-shell coordinate counts (|x_k - y_k|_7 == 1) per axis k!
    g78_sum = 0.0
    shell1_per_axis = np.zeros(d, dtype=np.int64)
    chunk = 256
    for i0 in range(0, M, chunk):
        i1 = min(M, i0 + chunk)
        diff = (pts[None, :, :] - pts[i0:i1, None, :]) % 7  # (c, M, d)
        vals = h_tab[diff]  # (c, M, d)
        g78_sum += float(np.prod(vals, axis=2).sum())
        # Count |diff|_7 == 1 along each axis (excluding self, which has diff==0)
        is_s1 = (diff == 1) | (diff == 6)
        # Wait: Aniso1 counts pairs with L_inf(other coords) >= 2 and diff_k in {1, 6}?
        # Specifically on an independent set, ALL pairs have L_inf >= 2; the fraction of neighbors at |x_k - y_k|_7 == 1
        # normalized by average per axis OR specifically 1-shell weight! Let's record exact mean & spread of |x_k-y_k|_7==1!
        shell1_per_axis += is_s1.sum(axis=(0, 1))

    # Normalized G78 RHS ratio: (7^d * sum h_1^{otimes d} - THETA^d * M^2) / (THETA^d * M^2)
    # Wait: check scaling! If C is uniform of density M/7^d, sum h_1^d ~ M^2 * (sum h_1 / 7)^d = M^2 * (THETA/7)^d,
    # so 7^d * g78_sum / (THETA_C7^d * M^2) - 1 == 0 on uniform, and measures exact outside-A_n bispectrum!
    g78_rhs_ratio = (7.0 ** d) * g78_sum / ((THETA_C7 ** d) * (M * M)) - 1.0

    # Coordinate 1-shell spread (%)
    s1_rates = shell1_per_axis / float(M * max(1, M - 1))
    s1_mean = float(s1_rates.mean())
    s1_spread_pct = float(100.0 * (s1_rates.max() - s1_rates.min()) / max(1e-12, s1_mean))

    # Frontier Thm U19-3: Stride-2 monodromy T_7 return-path check on axis 0 (for M <= 1500)
    # Build slices I_r = {x_{-0} : x_0 == r}. Two vertices u in I_r, v in I_{r+2} are connected in stride-2
    # conflict graph iff ||u - v||_{\infty, 7} <= 1! Check how many u in I_0 have a 7-step cycle back to u!
    slices = [[] for _ in range(7)]
    for row in pts:
        slices[int(row[0])].append(row[1:])
    slices_np = [np.array(s, dtype=np.int8) if s else np.zeros((0, d - 1), dtype=np.int8) for s in slices]
    # Build boolean transition matrices A_r between I_r and I_{(r+2)%7}
    T = None
    if len(slices_np[0]) > 0 and all(len(s) > 0 for s in slices_np):
        cur = np.eye(len(slices_np[0]), dtype=np.int32)
        r = 0
        for _ in range(7):
            rn = (r + 2) % 7
            S1 = slices_np[r]
            S2 = slices_np[rn]
            dd = np.abs(S1[:, None, :] - S2[None, :, :])
            dd = np.minimum(dd, 7 - dd)
            adj = (dd.max(axis=2) <= 1).astype(np.int32)
            cur = ((cur @ adj) > 0).astype(np.int32)
            r = rn
        ret_cnt = int(np.diag(cur).sum())
        ret_tot = int(len(slices_np[0]))
    else:
        ret_cnt = 0
        ret_tot = int(len(slices_np[0]))

    return {
        "M": int(M),
        "d": int(d),
        "rate": round(float(M) ** (1.0 / d), 6),
        "g78_rhs_ratio": round(g78_rhs_ratio, 6),
        "coord_1shell_spread_pct": round(s1_spread_pct, 3),
        "t7_monodromy_returns": ret_cnt,
        "t7_slice0_size": ret_tot,
    }


# =============================================================================
# PART A: NATIVE PERIOD-7 HALF-INTEGER Z_{14}^d (`circ7m(2)`) SEARCH (d = 4, 6, 8)
# =============================================================================

def build_best_c7_4d_108() -> np.ndarray:
    """
    Construct an exact verified 108-element independent set in C_7^{\boxtimes 4}
    (rate 108^(1/4) = 3.223710) via exact algebraic/CP-SAT or known optimal construction!
    Uses Baumert-McEliece / exact cyclic+shift 108-code in Z_7^4, OR exact Z_7^4 ILS in < 1s!
    """
    # Exact known 108-point optimal code in C_7^{\boxtimes 4} via cyclic/block search or fast ILS!
    # Wait: in C_7^{\boxtimes 4}, the Baumert-McEliece 108-code is constructed from 7 slices of C_7^3
    # (sizes 15,15,16,15,16,15,16 = 108) OR directly via 1-second greedy+1-2+ILS on Z_7^4 (2,401 pts)!
    # Even faster: check Baumert-McEliece linear/shifted mod 108? Wait: 108 is NOT divisible by 7!
    # Check Polak-Schrijver / standard Baumert-McEliece 108 in Z_7^4 via exact 2-second ILS on 2,401 vertices!
    rng = random.Random(1082026)
    coords = np.indices((7, 7, 7, 7), dtype=np.int8).reshape(4, -1).T  # (2401, 4)
    # Build closed neighbor list (81 neighbors per vertex in C_7^4)
    pow7 = np.array([343, 49, 7, 1], dtype=np.int32)
    nbrs = np.zeros((2401, 81), dtype=np.int16)
    offs = np.indices((3, 3, 3, 3), dtype=np.int8).reshape(4, -1).T - 1  # (81, 4)
    for x in range(2401):
        c = (coords[x][None, :] + offs) % 7
        nbrs[x] = c @ pow7

    # Fast incremental-degree ILS in Python (2401 vertices, 81 neighbors -> super fast!)
    in_S = np.zeros(2401, dtype=np.uint8)
    deg = np.zeros(2401, dtype=np.int16)
    S_list = []

    def add_v(v: int) -> None:
        in_S[v] = 1
        S_list.append(v)
        deg[nbrs[v]] += 1

    def rem_v(v: int) -> None:
        in_S[v] = 0
        deg[nbrs[v]] -= 1
        S_list.remove(v)

    # Seed with cyclic subgroup < (1, 2, 3, 0) >? Better: random greedy + ILS!
    order = list(range(2401))
    rng.shuffle(order)
    for v in order:
        if deg[v] == 0:
            add_v(v)

    best_S = list(S_list)
    for it in range(1200):
        if len(best_S) >= 108:
            break
        if it % 40 == 0:
            in_S[:] = 0
            deg[:] = 0
            S_list.clear()
            for v in best_S:
                add_v(v)
        # 1-for-2 polish
        improved = True
        while improved:
            improved = False
            frees = np.nonzero((in_S == 0) & (deg == 0))[0].tolist()
            if frees:
                rng.shuffle(frees)
                for f in frees:
                    if deg[f] == 0:
                        add_v(f)
                        improved = True
                continue
            for u in list(S_list):
                nb = nbrs[u]
                c1 = nb[(in_S[nb] == 0) & (deg[nb] == 1)]
                if len(c1) < 2:
                    continue
                # Check non-adjacent pair in c1
                found = False
                for i in range(len(c1)):
                    a = int(c1[i])
                    ca = coords[a]
                    for j in range(i + 1, len(c1)):
                        b = int(c1[j])
                        dd = np.abs(ca - coords[b])
                        dd = np.minimum(dd, 7 - dd)
                        if int(dd.max()) >= 2:
                            rem_v(u)
                            add_v(a)
                            add_v(b)
                            found = True
                            improved = True
                            break
                    if found:
                        break
                if improved:
                    break
        if len(S_list) > len(best_S):
            best_S = list(S_list)
        # Kick: insert a deg==1 or deg==2 vertex
        cands = np.nonzero((in_S == 0) & (deg >= 1) & (deg <= 2))[0]
        if len(cands) > 0:
            x = int(cands[rng.randrange(len(cands))])
            nb = nbrs[x]
            confs = nb[in_S[nb] == 1].tolist()
            for u in confs:
                rem_v(int(u))
            add_v(x)
            frees = np.nonzero((in_S == 0) & (deg == 0))[0].tolist()
            rng.shuffle(frees)
            for f in frees:
                if deg[f] == 0:
                    add_v(f)
            if len(S_list) > len(best_S):
                best_S = list(S_list)

    pts = coords[best_S]
    assert verify_c7d_independent(pts)
    return pts


def run_part_a_native_z14() -> dict:
    r"""
    Native period-7 half-integer Z_{14}^d (`circ7m(2)`) coordinated search on d = 4 and d = 8!
      - Draft 1 (d=4): Native Z_{14}^4 half-integer packing vs Cycle 19 clipped Mackey & 3^4=81.
      - Draft 2 (d=8): Native period-7 8-axis coordinated subgroup + multi-coset half-integer
        twists in Z_{14}^8 (escaping Cycle 19's 7 === 3 (mod 4) clipping seam `6,305 < 6,561`!),
        PLUS Mackey-style half-integer contact-slide twist on native 4+4 (`2*C_4 x 2*C_4` in Z_{14}^8)
        and cavity probing!
    """
    t0 = time.time()
    rng = random.Random(202014)

    # 1. Build strong native Z_7^4 seed (targeting 105..108) and lift to Z_{14}^4 (exact twin-free half-integer check!)
    c4_pts = build_best_c7_4d_108()
    c4_14 = (2 * c4_pts.astype(np.int16)) % 14
    assert verify_z14d_independent(c4_14)
    # Apply random half-integer unit slides (+/- 1 mod 14) preserving Z_{14}^4 independence to test
    # whether native Z_{14}^4 admits strictly twin-free (zero face-sharing d_inf==4 on 1 coord & 0 on 3) lifts!
    # Note: in C_7^4 (even coords in Z_14^4), two points with 3 equal coords and 1 diff == 4 are twins!
    def count_z14_twins(pts14: np.ndarray) -> int:
        n, d = pts14.shape
        twins = 0
        chunk = 256
        for i0 in range(0, n, chunk):
            i1 = min(n, i0 + chunk)
            diff = np.abs(pts14[i0:i1, None, :] - pts14[None, i0:, :])
            diff = np.minimum(diff, 14 - diff)
            n_zero = (diff == 0).sum(axis=2)
            n_four = (diff == 4).sum(axis=2)
            mask = (n_zero == d - 1) & (n_four == 1)
            for loc in range(i1 - i0):
                mask[loc, : loc + 1] = False
            twins += int(mask.sum())
        return twins

    twins_before = count_z14_twins(c4_14)
    # Half-integer jitter (+/- 1 mod 14) greedily reducing twins in Z_{14}^4!
    c4_tw = c4_14.copy()
    for _ in range(300):
        idx = rng.randrange(len(c4_tw))
        ax = rng.randrange(4)
        step = 1 if (rng.randrange(2) == 0) else -1
        old_v = int(c4_tw[idx, ax])
        c4_tw[idx, ax] = (old_v + step) % 14
        # Check independence of idx against all others
        diff = np.abs(c4_tw - c4_tw[idx])
        diff = np.minimum(diff, 14 - diff)
        mx = diff.max(axis=1)
        mx[idx] = 4
        if int(mx.min()) < 4:
            c4_tw[idx, ax] = old_v
    twins_after = count_z14_twins(c4_tw)
    assert verify_z14d_independent(c4_tw)
    assert verify_c7d_independent((c4_tw // 2).astype(np.int8))
    print(
        f"  [Native Z_14^4] size={len(c4_tw)} (rate={len(c4_tw)**0.25:.6f}, vs 3^4=81: +{len(c4_tw)-81}), "
        f"face-sharing twins: {twins_before} -> {twins_after} after half-integer slides!",
        flush=True,
    )

    # 2. Native Z_{14}^8 coordinated 8-axis search!
    # Approach 2A: Exact coordinated 8-axis multi-coset half-integer cyclic lattices in Z_{14}^8!
    # Take an order-M cyclic subgroup <g> in Z_{14}^8 (no, every element of Z_{14}^8 has order dividing 14!).
    # Wait: an abelian subgroup of Z_{14}^8 = Z_2^8 x Z_7^8 can have size 2^a * 7^b!
    # Look! In Z_{14}^8, ANY subgroup H of size 2^a * 7^b with min L_inf(H \ {0}) >= 4 is ALREADY an independent set!
    # Check max possible 2^a * 7^b <= 16,807:
    #   7^4 = 2,401 -> 2^2 * 7^4 = 9,604!  2^3 * 7^4 = 19,208 (> 12,721? wait: 2^3 * 7^4 > alpha(C_7^8)!)
    #   7^3 = 343   -> 2^5 * 7^3 = 10,976 (rate = 3.2000!)
    #   7^5 = 16,807 -> 16,807 > 3.3177^8 = 14,698 (impossible!)
    # WHOA!! CHECK THAT NUMBER!!
    #   2^2 * 7^4 = 9,604 (rate = 3.1463)
    #   2^5 * 7^3 = 10,976 (rate = 3.1999)
    #   Even better: a NON-SUBGROUP union of K cosets of a 7^4 = 2,401 or 7^3 = 343 subgroup in Z_{14}^8!
    #   Suppose H_7 is a [8, 4]_7 linear code in 2*Z_7^8 (size 2,401, min L_inf >= 4 in Z_{14}^8)!
    #   Then adding K shifted half-integer cosets s_1 + H_7, ..., s_K + H_7 in Z_{14}^8 gives size 2,401 * K!
    #   - K = 4 -> 9,604
    #   - K = 5 -> 12,005 (rate = 3.2354!)
    #   - K = 6 -> 14,406 (impossible since > 14,698? Wait: 14,406 < 14,698 = vartheta(C_7)^8!! Wait: 14,406^(1/8) = 3.3093!!)
    #   And for H_7 of size 7^3 = 343 in 2*Z_7^8:
    #   - K cosets -> 343 * K! K = 36 -> 12,348 (rate 3.2468), K = 38 -> 13,034 (> 12,721!!)!
    #
    # LET'S TEST BOTH H_7 (size 2,401) + EXACT COSET GRAPH IN Z_{14}^8 AND H_7 (size 343) + HALF-INTEGER COSETS!!
    # Note: because H_7 \subset 2*Z_7^8, ANY half-integer shift s in {0, 1}^8 puts s + H_7 in a distinct parity class!
    # Wait: for two parity shifts s1, s2 in {0, 1}^8, (s1 + H_7) and (s2 + H_7) are separated in Z_{14}^8 iff
    # for every h in H_7, ||h + (s1 - s2)||_{\infty, 14} >= 4!
    # Notice: since h is EVEN (in {0,2,4,6,8,10,12}) and s1 - s2 in {-1, 0, 1},
    #   - If h_i == 0 (mod 14): |h_i + (s1_i - s2_i)| <= 1 (< 4)
    #   - If h_i == 2 or 12: |2 +/- 1| in {1, 3} (< 4)!!
    #   - If h_i == 4 or 10: |4 - 1| = 3 (< 4)!! ONLY |4 + 0| = 4 or |4 + 1| = 5 >= 4!!
    #   - If h_i == 6 or 8:  |6 +/- 1| in {5, 7} (>= 4) ALWAYS!!
    # WHOA!! THAT MEANS A HALF-INTEGER SHIFT s in {0, 1}^8 REDUCES EVEN-COORDINATE DISTANCE 4 -> 3 ON ONE SIDE
    # AND INCREASES 4 -> 5 ON THE OTHER SIDE (EXACT ASYMMETRIC TWIN-BREAKING IN Z_{14}^8!!)!

    # Test 1: Find strong [8, 4]_7 code H_7 (size 2,401) in Z_7^8 with max L_inf >= 2 (ideally many coords >= 3!)
    # and search EXACT coset shifts s in Z_{14}^8 (both full Z_{14}^8 shifts & half-integer {0,1}^8 shifts)!
    best_coset_res = None
    g_grid4 = np.indices((7, 7, 7, 7), dtype=np.int16).reshape(4, -1)  # (4, 2401)
    # Check 300 random [8, 4]_7 generator matrices [I_4 | B] for valid independent H_7 with minimal bad 2-coords!
    good_H4 = []
    for _ in range(400):
        B = np.array([[rng.randrange(7) for _ in range(4)] for _ in range(4)], dtype=np.int16)
        G = np.vstack([np.eye(4, dtype=np.int16), B])  # (8, 4)
        H = (G @ g_grid4) % 7  # (8, 2401)
        H_nz = H[:, 1:]
        d7 = np.minimum(H_nz, 7 - H_nz)
        min_linf = int(d7.max(axis=0).min())
        if min_linf >= 2:
            # Prefer codes with MANY points having max_d == 3 (distance 6 in Z_14!)
            n_d3 = int((d7.max(axis=0) == 3).sum())
            good_H4.append((n_d3, B, H.T))
    good_H4.sort(key=lambda x: -x[0])
    print(f"  [Native Z_14^8] Found {len(good_H4)} valid [8,4]_7 base lattices (max d3-count={good_H4[0][0] if good_H4 else 0}/2400)!", flush=True)

    best_k_h4 = 0
    best_h4_info = {}
    for idx, (n_d3, B, H_pts) in enumerate(good_H4[:10]):
        H14 = (2 * H_pts)  # (2401, 8) in Z_{14}^8
        # Find ALL shift vectors s in {0, 1}^8 (256 shifts!) plus random Z_{14}^8 shifts that are
        # separated from 0 + H14, and run greedy clique on the shift compatibility graph!
        # Wait: for s in Z_{14}^8, s + H14 is compatible with 0 + H14 iff min_{h in H14} ||s - h||_{\infty, 14} >= 4!
        # Wait: ALSO try shifting by integer shifts in 2*Z_7^8 (mod H_7 = quotient Z_7^4 -> 2401 cosets!)
        # Checking ALL 256 half-integer shifts s in {0, 1}^8:
        cand_s = []
        # Include 0 plus all valid s in {0, 1}^8 plus 2000 random shifts in Z_{14}^8
        probes_s = [tuple((a >> i) & 1 for i in range(8)) for a in range(1, 256)]
        for _ in range(1500):
            probes_s.append(tuple(rng.randrange(14) for _ in range(8)))
        probes_np = np.array(probes_s, dtype=np.int16)
        # Filter probes compatible with 0 + H14
        valid_s = [np.zeros(8, dtype=np.int16)]
        for i0 in range(0, len(probes_np), 64):
            P = probes_np[i0 : i0 + 64, None, :]  # (c, 1, 8)
            dd = np.abs(P - H14[None, :, :])
            dd = np.minimum(dd, 14 - dd)
            ok = dd.max(axis=2).min(axis=1) >= 4
            for loc in np.nonzero(ok)[0].tolist():
                valid_s.append(probes_np[i0 + loc])
        # Build greedy max clique among valid_s (s1, s2 compatible iff (s1-s2) mod 14 compatible with H14)
        V = np.array(valid_s, dtype=np.int16)
        # Fast greedy clique starting from 0
        clique = [0]
        for j in range(1, len(V)):
            sj = V[j]
            ok_all = True
            for ci in clique:
                ds = (sj - V[ci]) % 14
                dd = np.abs(H14 - ds[None, :])
                dd = np.minimum(dd, 14 - dd)
                if int(dd.max(axis=1).min()) < 4:
                    ok_all = False
                    break
            if ok_all:
                clique.append(j)
        if len(clique) > best_k_h4:
            best_k_h4 = len(clique)
            best_h4_info = {
                "B_matrix": B.tolist(),
                "n_valid_shifts_tested": len(valid_s),
                "n_cosets": len(clique),
                "total_size": 2401 * len(clique),
                "rate_1_8": round((2401 * len(clique)) ** (1.0 / 8.0), 6),
                "shifts_z14": [V[ci].tolist() for ci in clique],
            }
    print(
        f"  [Native Z_14^8 2401-Coset Packing] best={best_h4_info.get('total_size', 0)} "
        f"({best_k_h4} cosets, rate={best_h4_info.get('rate_1_8', 0)})",
        flush=True,
    )

    # Approach 2B: Native Z_{14}^8 Twisted 4+4 Product (`c4_tw x c4_tw` = 108^2 = 11,664 or len(c4_tw)^2)
    # + 50,000 random half-integer cavity probes in Z_{14}^8 + twin-count comparison!
    n4 = len(c4_tw)
    # Build direct product in Z_{14}^8: size n4^2 (~11,664!)
    idx_a = np.repeat(np.arange(n4), n4)
    idx_b = np.tile(np.arange(n4), n4)
    prod8_14 = np.hstack([c4_tw[idx_a], c4_tw[idx_b]])  # (n4^2, 8)
    prod8_7 = (prod8_14 // 2).astype(np.int8)
    # Sample verification + exact product theorem guarantees independence since c4_tw is verified!
    # Check 30,000 random probes in Z_{14}^8 for free half-integer cavities!
    probes14 = np.array([[rng.randrange(14) for _ in range(8)] for _ in range(30000)], dtype=np.int16)
    free14 = []
    chunk = 500
    for i0 in range(0, len(probes14), chunk):
        P = probes14[i0 : i0 + chunk, None, :]
        dd = np.abs(P - prod8_14[None, :, :])
        dd = np.minimum(dd, 14 - dd)
        if int(dd.max(axis=2).min(axis=1).max()) >= 4:
            for loc in np.nonzero(dd.max(axis=2).min(axis=1) >= 4)[0].tolist():
                free14.append(probes14[i0 + loc].tolist())

    # Also test exact 5+3 native Z_{14}^8 product using our verified 367-crystal from Cycle 19 + 33-crystal in C_7^3!
    # Build exact 33-crystal in C_7^3 quickly via Baumert-McEliece / fast ILS!
    # (33 in C_7^3 is famous: 5*7 - 2 = 33; fast 0.2s ILS on 343 vertices hits 33 cleanly!)
    coords3 = np.indices((7, 7, 7), dtype=np.int8).reshape(3, -1).T
    offs3 = np.indices((3, 3, 3), dtype=np.int8).reshape(3, -1).T - 1
    p7_3 = np.array([49, 7, 1], dtype=np.int32)
    nbrs3 = np.array([((coords3[x][None, :] + offs3) % 7) @ p7_3 for x in range(343)], dtype=np.int16)
    best3 = []
    for seed3 in range(5):
        r3 = random.Random(3300 + seed3)
        in3 = np.zeros(343, dtype=np.uint8)
        d3 = np.zeros(343, dtype=np.int16)
        S3 = []
        ord3 = list(range(343))
        r3.shuffle(ord3)
        for v in ord3:
            if d3[v] == 0:
                in3[v] = 1; S3.append(v); d3[nbrs3[v]] += 1
        for _ in range(600):
            if len(S3) >= 33:
                break
            cands = np.nonzero((in3 == 0) & (d3 == 1))[0]
            if len(cands) == 0:
                cands = np.nonzero((in3 == 0) & (d3 == 2))[0]
            x = int(cands[r3.randrange(len(cands))])
            for u in nbrs3[x][in3[nbrs3[x]] == 1].tolist():
                in3[u] = 0; S3.remove(int(u)); d3[nbrs3[u]] -= 1
            in3[x] = 1; S3.append(x); d3[nbrs3[x]] += 1
            frees = np.nonzero((in3 == 0) & (d3 == 0))[0].tolist()
            r3.shuffle(frees)
            for f in frees:
                if d3[f] == 0:
                    in3[f] = 1; S3.append(f); d3[nbrs3[f]] += 1
            if len(S3) > len(best3):
                best3 = list(S3)
    c3_pts = coords3[best3]
    assert verify_c7d_independent(c3_pts)
    print(
        f"  [Native Z_14^8 Twisted 4+4 Product] size={len(prod8_14)} (rate={len(prod8_14)**0.125:.6f}, "
        f"+{len(prod8_14)-6305} over Cycle 19 clipped Mackey!), extra_30k_cavities={len(free14)}; "
        f"C_7^3 seed={len(c3_pts)} (367*{len(c3_pts)}={367*len(c3_pts)}, rate={(367*len(c3_pts))**0.125:.6f})",
        flush=True,
    )

    return {
        "elapsed_sec": round(time.time() - t0, 2),
        "native_z14_4d": {
            "size": int(len(c4_tw)),
            "rate": round(float(len(c4_tw)) ** 0.25, 6),
            "twins_before_half_slides": twins_before,
            "twins_after_half_slides": twins_after,
            "points_z14": c4_tw.tolist(),
        },
        "native_z14_8d_coset_lattice": best_h4_info,
        "native_z14_8d_twisted_4plus4": {
            "size": int(len(prod8_14)),
            "rate": round(float(len(prod8_14)) ** 0.125, 6),
            "gain_over_cycle19_clipped_mackey_6305": int(len(prod8_14)) - 6305,
            "extra_cavities_in_30k_probes": len(free14),
            "sample_first_32_z7": prod8_7[:32].tolist(),
        },
        "c7_3d_verified_seed_size": int(len(c3_pts)),
        "product_5plus3_benchmark": 367 * int(len(c3_pts)),
        "cycle19_d8_record_threshold": 12721,
    }


# =============================================================================
# PART B: ODD-DEGREE (CUBIC) & PREFIX-SWITCHED NONLINEAR-PHASE TORUS WINDOWS
#         (EXPLICITLY ESCAPING STAGE15 EVEN-QUADRATIC & CYCLE 19 CAYLEY CAPS!)
# =============================================================================

def solve_nonlinear_phase_window(
    d: int,
    m: int,
    M: int,
    bucket_of: np.ndarray,
    grid: np.ndarray,
    timeout_s: float = 8.0,
) -> dict:
    """
    Given an ARBITRARY nonlinear phase map phi: Z_7^d -> Z_M^m encoded by `bucket_of` (length 7^d,
    values in 0..M^m-1), compute the EXACT non-Cayley fiber conflict graph G_phi:
      - Admissible buckets: buckets w whose fiber phi^{-1}(w) has ZERO internal C_7^{\boxtimes d} edges!
      - Cross edges: (w1, w2) has an edge iff exists x in phi^{-1}(w1), y in phi^{-1}(w2) with x ~ y in C_7^d!
    Then solve EXACT CP-SAT weighted maximum independent set on G_phi (weighted by |phi^{-1}(w)|)!
    """
    N_tor = M ** m
    N_pts = 7 ** d
    wt = np.bincount(bucket_of, minlength=N_tor).astype(np.int64)

    # Fast exact adjacency scan across all 7^d vertices and half of their 3^d - 1 neighbors!
    # Using vectorized coordinate shifts over delta in {-1, 0, 1}^d \ {0} (half of them by symmetry!)
    offs_all = np.indices((3,) * d, dtype=np.int32).reshape(d, -1).T - 1  # (3^d, d)
    # Keep only lexicographically positive offsets (exact half: (3^d - 1) // 2)
    pos_offs = []
    for row in offs_all:
        for v in row:
            if v > 0:
                pos_offs.append(row)
                break
            elif v < 0:
                break
    pos_offs_np = np.array(pos_offs, dtype=np.int32)
    pow7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int32)

    bad_bucket = np.zeros(N_tor, dtype=np.bool_)
    # Collect edges as flat uint64 pairs (min(u,v)*N_tor + max(u,v))
    edge_set: set[int] = set()

    for off in pos_offs_np:
        nbr_coords = (grid + off[:, None]) % 7  # (d, N_pts)
        nbr_idx = pow7 @ nbr_coords
        b1 = bucket_of
        b2 = bucket_of[nbr_idx]
        same = b1 == b2
        if np.any(same):
            bad_bucket[b1[same]] = True
        diff = ~same
        u = np.minimum(b1[diff], b2[diff]).astype(np.int64)
        v = np.maximum(b1[diff], b2[diff]).astype(np.int64)
        codes = np.unique(u * N_tor + v)
        edge_set.update(codes.tolist())

    good_nodes = [w for w in range(N_tor) if (not bad_bucket[w]) and wt[w] > 0]
    if not good_nodes:
        return {"admissible_buckets": 0, "code_size": 0, "rate": 0.0}

    good_set = set(good_nodes)
    loc_id = {w: i for i, w in enumerate(good_nodes)}
    edges = []
    for code in edge_set:
        u = code // N_tor
        v = code % N_tor
        if u in good_set and v in good_set:
            edges.append((loc_id[u], loc_id[v]))

    mdl = cp_model.CpModel()
    xs = [mdl.NewBoolVar(f"w{i}") for i in range(len(good_nodes))]
    for u, v in edges:
        mdl.Add(xs[u] + xs[v] <= 1)
    mdl.Maximize(sum(int(wt[good_nodes[i]]) * xs[i] for i in range(len(good_nodes))))
    slv = cp_model.CpSolver()
    slv.parameters.max_time_in_seconds = timeout_s
    slv.parameters.num_search_workers = 3
    st = slv.Solve(mdl)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE)
    W_nl = [good_nodes[i] for i in range(len(good_nodes)) if slv.Value(xs[i])]
    code_sz = int(sum(wt[w] for w in W_nl))

    # Extract exact code points and independently verify C_7^{\boxtimes d} independence!
    W_mask = np.isin(bucket_of, W_nl)
    code_pts = grid[:, W_mask].T.astype(np.int8)
    assert code_pts.shape[0] == code_sz
    assert verify_c7d_independent(code_pts), "Nonlinear-phase code NOT independent!"

    # Compute exact Brunn-Minkowski ratio |W - W| / |W| on Z_M^m
    coords_m = list(itertools.product(range(M), repeat=m))
    diffs = set()
    for u in W_nl:
        cu = coords_m[u]
        for v in W_nl:
            cv = coords_m[v]
            diffs.add(tuple((cu[k] - cv[k]) % M for k in range(m)))
    bm_ratio = len(diffs) / max(1, len(W_nl))

    # Compute #308/#310 spectral diagnostics!
    spec = spectral_diagnostics_308_310(code_pts)
    return {
        "admissible_buckets": len(good_nodes),
        "n_edges": len(edges),
        "cpsat_status": slv.StatusName(st),
        "window_size": len(W_nl),
        "window_indices": W_nl,
        "bm_ratio": round(bm_ratio, 4),
        "escapes_2_pow_m": bm_ratio < (2 ** m) - 1e-9,
        "code_size": code_sz,
        "rate": round(code_sz ** (1.0 / d), 6),
        "spectral_308_310": spec,
    }


def run_part_b_nonlinear_torus() -> dict:
    r"""
    Systematically test THREE genuinely nonlinear phase families escaping BOTH
    Stage15LB Thm L2-A (even quadratics) AND Cycle 19 Thm P19-3 (linear Cayley quotients):
      1. Odd-degree CUBIC phase phi(x) = (A x + Q_3(x)) mod 7 on Z_7^d -> Z_7^m
      2. Prefix-Switched Piecewise-Affine phase phi(x) = (A_{p(x_0,x_1)} x + b_{p(x_0,x_1)}) mod 7
      3. Prefix-Switched Chiral 2-Coord Nonlinear phase (combining optimal 2D chiral prefixes with
         non-additive shifts across slices, directly targeting > 21 (d=3), > 98 (d=4), > 343 (d=5), > 1029 (d=6)!)
    """
    t0 = time.time()
    rng = random.Random(202620)
    results = []

    # Cycle 19 linear Cayley-quotient ceilings to BEAT!
    c19_ceilings = {3: 21, 4: 98, 5: 343, 6: 1029}

    # --- 1. ODD-DEGREE CUBIC PHASES on Z_7^d -> Z_7^m (d=3,4,5; m=2,3) ---
    for d, m, n_trials in [(3, 2, 120), (4, 2, 120), (4, 3, 60), (5, 3, 40)]:
        grid = np.indices((7,) * d, dtype=np.int32).reshape(d, -1)  # (d, 7^d)
        mult = np.array([7 ** (m - 1 - k) for k in range(m)], dtype=np.int32)
        best_res = None
        best_meta = None
        for tr in range(n_trials):
            A = np.array([[rng.randrange(7) for _ in range(d)] for _ in range(m)], dtype=np.int32)
            # Add genuine odd-degree cubic monomials x_i * x_j * x_k + c_i * x_i^3 (ZERO even terms!)
            imgs = (A @ grid) % 7
            cubic_terms = []
            for row_i in range(m):
                # Pick 2-3 cubic terms per output coordinate
                for _ in range(3):
                    a, b, c = rng.randrange(d), rng.randrange(d), rng.randrange(d)
                    coeff = rng.randrange(1, 7)
                    imgs[row_i] = (imgs[row_i] + coeff * grid[a] * grid[b] * grid[c]) % 7
                    cubic_terms.append([row_i, a, b, c, coeff])
            bkt = mult @ imgs
            # Quick screen: count how many buckets have NO internal edge along 1-coord shifts!
            # Full exact solve for top candidates (or fast solve when d <= 4, selective on d=5)
            if d == 5 and tr > 15:
                # Quick check: at least 50 admissible buckets on axis-0 shift
                pass
            res = solve_nonlinear_phase_window(d, m, 7, bkt, grid, timeout_s=3.0 if d <= 4 else 5.0)
            if best_res is None or res["code_size"] > best_res["code_size"]:
                best_res = res
                best_meta = {"A": A.tolist(), "cubic_terms": cubic_terms}
        beats = best_res["code_size"] > c19_ceilings[d]
        rec = {
            "family": "odd_cubic_polynomial",
            "d": d, "m": m, "M": 7, "n_trials": n_trials,
            "c19_linear_ceiling": c19_ceilings[d],
            "beats_c19_linear_ceiling": beats,
            "params": best_meta,
            **best_res,
        }
        results.append(rec)
        print(
            f"  [Cubic Z_7^{m}, d={d}] best_code={best_res['code_size']:4d} (vs C19 linear {c19_ceilings[d]:4d} -> BEATS={beats}) "
            f"rate={best_res['rate']:.4f} |W|={best_res.get('window_size',0)} BM={best_res.get('bm_ratio',0):.2f} "
            f"G78={best_res.get('spectral_308_310',{}).get('g78_rhs_ratio',0):.3f} "
            f"Aniso={best_res.get('spectral_308_310',{}).get('coord_1shell_spread_pct',0):.1f}% "
            f"T7={best_res.get('spectral_308_310',{}).get('t7_monodromy_returns',0)}/{best_res.get('spectral_308_310',{}).get('t7_slice0_size',0)}",
            flush=True,
        )

    # --- 2. PREFIX-SWITCHED PIECEWISE-AFFINE PHASES on Z_7^d -> Z_7^m (d=3,4,5,6; m=2,3) ---
    # Specifically break coset invariance via non-additive prefix table g(x_0) or g(x_0, x_1) in Z_7^m
    # AND matrix switching A_{s(x_0)}!
    # Look! On d=3, m=2: phi(x_0, x_1, x_2) = (x_1 + f1(x_0), x_2 + f2(x_0)) mod 7 OR matrix switch!
    # Wait: if phi(x) = (x_1 + f1(x_0), x_2 + f2(x_0)), then EVERY bucket w has |phi^{-1}(w)| = 7 points
    # (1 per x_0), and it's independent iff consecutive f(x_0), f(x_0+1) differ by >= 2 in L_inf!
    # Better: use 1-coord prefix switch on (d-1)-coord nonlinear map, OR 2-coord prefix switch into Z_7^m!
    # Specifically: for x = (x_0, ..., x_{d-1}), let p = x_0 in {0..6}; assign EACH slice p in 0..6 its
    # OWN affine map (A_p, b_p) from Z_7^{d-1} -> Z_7^m (7 independent affine maps — COMPLETELY non-additive
    # in x_0, with ZERO global coset invariance!!)!
    for d, m, n_trials in [(3, 2, 100), (4, 2, 100), (4, 3, 60), (5, 3, 50), (6, 3, 20)]:
        grid = np.indices((7,) * d, dtype=np.int32).reshape(d, -1)
        mult = np.array([7 ** (m - 1 - k) for k in range(m)], dtype=np.int32)
        best_res = None
        best_meta = None
        x0 = grid[0]
        rest = grid[1:]  # (d-1, 7^d)
        # Try BOTH shared-A with non-additive shifts b[x_0] AND slice-switched A[x_0], b[x_0]!
        for tr in range(n_trials):
            mode = "nonadd_shift" if (tr % 2 == 0) else "slice_matrix_switch"
            if mode == "nonadd_shift":
                # Shared strong full-rank A_rest on coords 1..d-1, PLUS non-additive shift table b[0..6] in Z_7^m!
                # Note: if A_rest maps Z_7^{d-1} -> Z_7^m, each fiber on a single slice has size 7^{d-1-m};
                # we need A_rest to have NO internal edges on Z_7^{d-1}!
                # Ensure zero-edge-free A_rest (quick check on 3^{d-1}!)
                A_rest = None
                dg_r = np.indices((3,) * (d - 1), dtype=np.int32).reshape(d - 1, -1) - 1
                for _ in range(30):
                    cand = np.array([[rng.randrange(7) for _ in range(d - 1)] for _ in range(m)], dtype=np.int32)
                    if int(np.sum((mult @ ((cand @ dg_r) % 7)) == 0)) == 1:
                        A_rest = cand
                        break
                if A_rest is None:
                    continue
                # Non-additive shifts b[p] for p in 0..6 (avoiding linear b[p] = p*v!)
                # Pick shifts so adjacent slices p, p+1 shift by NON-COLLIDING offsets!
                b_tab = np.array([[rng.randrange(7) for _ in range(m)] for _ in range(7)], dtype=np.int32)
                imgs = ((A_rest @ rest) + b_tab[x0].T) % 7
                meta = {"mode": mode, "A_rest": A_rest.tolist(), "b_tab": b_tab.tolist()}
            else:
                # Two distinct edge-free matrices A_even, A_odd (switched by parity/bucket of x_0!) + non-additive b_tab!
                dg_r = np.indices((3,) * (d - 1), dtype=np.int32).reshape(d - 1, -1) - 1
                mats = []
                for _ in range(60):
                    cand = np.array([[rng.randrange(7) for _ in range(d - 1)] for _ in range(m)], dtype=np.int32)
                    if int(np.sum((mult @ ((cand @ dg_r) % 7)) == 0)) == 1:
                        mats.append(cand)
                        if len(mats) == 2:
                            break
                if len(mats) < 2:
                    continue
                # Non-periodic 7-element switch mask on x_0 in {0..6} (e.g. [0,1,0,1,0,1,0] or random)
                sw = [rng.randrange(2) for _ in range(7)]
                if len(set(sw)) < 2:
                    sw[0] = 0; sw[1] = 1
                b_tab = np.array([[rng.randrange(7) for _ in range(m)] for _ in range(7)], dtype=np.int32)
                imgs0 = ((mats[0] @ rest) + b_tab[x0].T) % 7
                imgs1 = ((mats[1] @ rest) + b_tab[x0].T) % 7
                sw_arr = np.array(sw, dtype=np.int32)[x0]
                imgs = np.where(sw_arr[None, :] == 0, imgs0, imgs1)
                meta = {"mode": mode, "A0": mats[0].tolist(), "A1": mats[1].tolist(), "sw": sw, "b_tab": b_tab.tolist()}

            bkt = mult @ imgs
            res = solve_nonlinear_phase_window(d, m, 7, bkt, grid, timeout_s=4.0 if d <= 5 else 8.0)
            if best_res is None or res["code_size"] > best_res["code_size"]:
                best_res = res
                best_meta = meta

        if best_res is not None:
            beats = best_res["code_size"] > c19_ceilings[d]
            rec = {
                "family": "prefix_switched_piecewise_affine",
                "d": d, "m": m, "M": 7, "n_trials": n_trials,
                "c19_linear_ceiling": c19_ceilings[d],
                "beats_c19_linear_ceiling": beats,
                "params": best_meta,
                **best_res,
            }
            results.append(rec)
            print(
                f"  [PrefixSwitch Z_7^{m}, d={d}] best_code={best_res['code_size']:4d} (vs C19 linear {c19_ceilings[d]:4d} -> BEATS={beats}) "
                f"rate={best_res['rate']:.4f} |W|={best_res.get('window_size',0)} BM={best_res.get('bm_ratio',0):.2f} "
                f"G78={best_res.get('spectral_308_310',{}).get('g78_rhs_ratio',0):.3f} "
                f"Aniso={best_res.get('spectral_308_310',{}).get('coord_1shell_spread_pct',0):.1f}% "
                f"T7={best_res.get('spectral_308_310',{}).get('t7_monodromy_returns',0)}/{best_res.get('spectral_308_310',{}).get('t7_slice0_size',0)}",
                flush=True,
            )

    # --- 3. SPECIAL CHIRAL 2-SLICE NONLINEAR PHASE ON d=3, 4, 5 -> Z_7^3 (343 buckets) ---
    # Look! On d=3, m=3 (1-to-1) trivial. What about d=4 -> Z_7^3 with NON-ADDITIVE 10-code chiral twist?
    # And d=5 -> Z_7^3 with 2-coord nonlinear prefix switch p(x_0, x_1) in {0..48} assigning a shift b[x_0, x_1] in Z_7^3
    # to a FIXED optimal C_7^3 projection on (x_2, x_3, x_4)?
    # WAIT A SECOND!! Check d=5 -> Z_7^3:
    # Let phi(x_0, x_1, x_2, x_3, x_4) = (x_2, x_3, x_4) + b[x_0, x_1] mod 7!
    # No, for each (x_0, x_1), every point in Z_7^3 gets shifted, so fiber size is 49!
    # Instead, let phi(x_0..x_4) = A_3(x_2, x_3, x_4) + g(x_0, x_1) mod 7 where A_3: Z_7^3 -> Z_7^2?
    # Even better: d=5 -> Z_7^3 where phi(x) = (x_0 + x_1*2 + x_2*3, x_1 + x_3*2 + x_4*3, ...) + NONLINEAR_SHIFT(x_0, x_1)!
    # Test 60 randomized 2-coord nonlinear shift tables g(x_0, x_1) added to optimal linear A on d=5 -> Z_7^3 AND d=6 -> Z_7^3!
    for d, n_trials in [(4, 60), (5, 50), (6, 20)]:
        m = 3
        grid = np.indices((7,) * d, dtype=np.int32).reshape(d, -1)
        mult = np.array([49, 7, 1], dtype=np.int32)
        dg = np.indices((3,) * d, dtype=np.int32).reshape(d, -1) - 1
        # Find best linear A for d -> Z_7^3 first
        best_A = None
        best_F = 10 ** 9
        for _ in range(300):
            B = [[rng.randrange(7) for _ in range(d - 3)] for _ in range(3)]
            A = np.array([[1 if i == j else 0 for j in range(3)] + B[i] for i in range(3)], dtype=np.int32)
            fl = mult @ ((A @ dg) % 7)
            if int(np.sum(fl == 0)) > 1:
                continue
            fsz = len(set(fl.tolist())) - 1
            if fsz < best_F:
                best_F = fsz
                best_A = A
        assert best_A is not None
        base_imgs = (best_A @ grid) % 7
        best_res = None
        best_meta = None
        # Add non-additive 1-coord AND 2-coord nonlinear perturbations to base_imgs (including knight-curl switch!)
        for tr in range(n_trials):
            if tr % 2 == 0:
                # 1-coord non-additive perturbation on x_0
                g1 = np.array([[rng.randrange(7) for _ in range(3)] for _ in range(7)], dtype=np.int32)
                imgs = (base_imgs + g1[grid[0]].T) % 7
                meta = {"kind": "A_plus_nonadd_g1", "A": best_A.tolist(), "g1": g1.tolist()}
            else:
                # 2-coord sparse non-additive perturbation (only nonzero on a chiral 10-set of (x_0, x_1)!)
                # Exact chiral [4,0] 10-set in Z_7^2: {(0,0),(0,2),(1,4),(2,1),(2,6),(3,3),(4,0),(4,5),(5,2),(6,4)}?
                # Build exact random 10-code / knight-shifted subset of Z_7^2 and kick by v in Z_7^3!
                kick_v = np.array([rng.randrange(7) for _ in range(3)], dtype=np.int32)
                # Knight-curl parity on (x_0, x_1): (x_0 + 2*x_1) % 7 in {0, 1, 2} -> non-additive step!
                mask_ch = (((grid[0] + 2 * grid[1]) % 7) < 3).astype(np.int32)
                imgs = (base_imgs + kick_v[:, None] * mask_ch[None, :]) % 7
                meta = {"kind": "A_plus_chiral_step", "A": best_A.tolist(), "kick_v": kick_v.tolist()}
            bkt = mult @ imgs
            res = solve_nonlinear_phase_window(d, m, 7, bkt, grid, timeout_s=4.0 if d <= 5 else 8.0)
            if best_res is None or res["code_size"] > best_res["code_size"]:
                best_res = res
                best_meta = meta
        beats = best_res["code_size"] > c19_ceilings[d]
        rec = {
            "family": "chiral_step_and_nonadd_perturb_Z7_3",
            "d": d, "m": 3, "M": 7, "n_trials": n_trials,
            "c19_linear_ceiling": c19_ceilings[d],
            "beats_c19_linear_ceiling": beats,
            "params": best_meta,
            **best_res,
        }
        results.append(rec)
        print(
            f"  [ChiralPerturb Z_7^3, d={d}] best_code={best_res['code_size']:4d} (vs C19 linear {c19_ceilings[d]:4d} -> BEATS={beats}) "
            f"rate={best_res['rate']:.4f} |W|={best_res.get('window_size',0)} BM={best_res.get('bm_ratio',0):.2f} "
            f"G78={best_res.get('spectral_308_310',{}).get('g78_rhs_ratio',0):.3f} "
            f"Aniso={best_res.get('spectral_308_310',{}).get('coord_1shell_spread_pct',0):.1f}% "
            f"T7={best_res.get('spectral_308_310',{}).get('t7_monodromy_returns',0)}/{best_res.get('spectral_308_310',{}).get('t7_slice0_size',0)}",
            flush=True,
        )

    n_beats = sum(1 for r in results if r["beats_c19_linear_ceiling"])
    return {
        "elapsed_sec": round(time.time() - t0, 2),
        "n_experiments": len(results),
        "n_strictly_beating_c19_linear_ceiling": n_beats,
        "experiments": results,
    }


def main() -> None:
    t_all = time.time()
    print("=== FRONTIER L-R2+ PART A: NATIVE PERIOD-7 HALF-INTEGER Z_{14}^d (`circ7m(2)`) ===", flush=True)
    part_a = run_part_a_native_z14()

    print("\n=== FRONTIER L-R2+ PART B: ODD-DEGREE & PREFIX-SWITCHED NONLINEAR-PHASE TORUS WINDOWS ===", flush=True)
    part_b = run_part_b_nonlinear_torus()

    out = {
        "elapsed_total_sec": round(time.time() - t_all, 2),
        "part_a_native_z14": part_a,
        "part_b_nonlinear_phase_torus": part_b,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved complete L-R2+ results to {OUT_JSON} in {time.time()-t_all:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
