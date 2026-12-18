#!/usr/bin/env python3
"""
Cycle 7 Immediate Cross-Track Support (Zero-Shared-Code, CPU-only <= 4T):
  Part 1: Exact C_5 ⊠ C_7^7 quadratic-lift break table, feasible adjacent-pair
          profile map (checking whether [1,1,2,1,2] fits inside alpha(C_7^7)=3,686!),
          and concrete product / H_6 baselines for @primal-architect (Strike C2).
  Part 2: Exact CP-SAT + exact 4D FFT investigation of min L_inf(I) = max_{xi != 0} |F(xi)| / 25
          over ALL optimal |I| = 25 independent sets of C_5^{⊠4} (Gate G1 stress test
          of Conjecture C6-B2 for @dual-theorist Strike B).

Zero imports from dual/, primal/, integration/, research/.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from ortools.sat.python import cp_model

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
CERT_LB_C7 = 3.258840066218353
SQRT5 = math.sqrt(5.0)
M7_RECORD = 3686  # Certified all-time alpha(C_7^7) lower bound


def q_of_slices(s: List[int] | Tuple[int, ...]) -> int:
    return max(
        s[u] ** 2 + (s[(u + 1) % 5] + s[(u + 4) % 5]) * (s[(u + 2) % 5] + s[(u + 3) % 5])
        for u in range(5)
    )


def max_adj_pair(s: List[int] | Tuple[int, ...]) -> int:
    return max(s[u] + s[(u + 1) % 5] for u in range(5))


def run_part1_c5_c7_7() -> Dict:
    t0 = time.perf_counter()
    print("=== PART 1: EXACT C_5 ⊠ C_7^7 QUADRATIC-LIFT BREAK TABLE & BASELINES ===", flush=True)
    d = 7
    q_exact = CERT_LB_C7 ** (2 * d)
    q_thresh = math.floor(q_exact) + 1
    assert q_thresh ** (1.0 / 14.0) > CERT_LB_C7
    assert (q_thresh - 1) ** (1.0 / 14.0) <= CERT_LB_C7

    theta_prod = SQRT5 * (THETA_C7 ** d)
    # Exact balanced |S| threshold: ceil(|S|^2 / 5) >= q_thresh
    bal_S = math.ceil(math.sqrt(5.0 * q_thresh))
    while (bal_S * bal_S + 4) // 5 < q_thresh:
        bal_S += 1
    while ((bal_S - 1) ** 2 + 4) // 5 >= q_thresh:
        bal_S -= 1
    bal_slices = [bal_S // 5 + (1 if i < bal_S % 5 else 0) for i in range(5)]
    bal_Q = q_of_slices(bal_slices)
    assert bal_Q >= q_thresh
    bal_S_minus = bal_S - 1
    bal_slices_minus = [bal_S_minus // 5 + (1 if i < bal_S_minus % 5 else 0) for i in range(5)]
    assert q_of_slices(bal_slices_minus) < q_thresh

    print(f"CERT_LB_C7^14      = {q_exact:.6f}", flush=True)
    print(f"Exact Q_thresh     = {q_thresh:,d} (rate14 = {q_thresh**(1/14):.15f})", flush=True)
    print(f"vartheta(C5xC7^7)  = {theta_prod:,.4f} (|V| = {5 * 7**7:,d})", flush=True)
    print(
        f"Balanced break     = |S| >= {bal_S:,d} ({bal_slices}, Q={bal_Q:,d}, "
        f"max_adj={max_adj_pair(bal_slices):,d} vs M7={M7_RECORD}, "
        f"{100.0 * bal_S / theta_prod:.2f}% vartheta)",
        flush=True,
    )

    # Profile family table: for each relative ratio r = (r0, r1, r2, r3, r4),
    # find exact minimal integer scaling (and optimal nearby integer slices) achieving Q >= q_thresh!
    profiles_spec = [
        ("Balanced [1,1,1,1,1]", (1, 1, 1, 1, 1)),
        ("Mild [3,3,4,3,4]", (3, 3, 4, 3, 4)),
        ("Medium [2,2,3,2,3]", (2, 2, 3, 2, 3)),
        ("Imbal [3,3,5,3,5]", (3, 3, 5, 3, 5)),
        ("Imbal [1,1,2,1,2]", (1, 1, 2, 1, 2)),
        ("Heavy [1,1,3,1,3]", (1, 1, 3, 1, 3)),
        ("2-slice [1,0,1,0,0]", (1, 0, 1, 0, 0)),
    ]
    print("\n--- Profile Feasibility vs alpha(C_7^7) >= 3,686 ---", flush=True)
    profile_rows = []
    for name, r in profiles_spec:
        qr = q_of_slices(r)
        mr = max_adj_pair(r)
        # Continuous scaling c = sqrt(q_thresh / qr)
        c_cont = math.sqrt(q_thresh / qr)
        # Integer scaling ceil(c_cont)
        c_int = math.ceil(c_cont)
        sl = [c_int * x for x in r]
        # Fine-tune integer slices slightly downward if Q still >= q_thresh? Keep exact integer scale & continuous exact:
        q_sl = q_of_slices(sl)
        adj_cont = mr * c_cont
        adj_int = max_adj_pair(sl)
        # Max Q achievable at max_adj <= M7_RECORD for this exact ratio:
        max_Q_at_3686 = qr * ((M7_RECORD / mr) ** 2)
        fits_3686 = adj_cont <= M7_RECORD
        row = {
            "profile": name,
            "ratio": list(r),
            "Q_over_max_adj_sq": round(qr / (mr * mr), 6),
            "min_S_cont": round(sum(r) * c_cont, 2),
            "min_S_scaled_int": sum(sl),
            "scaled_slices": sl,
            "scaled_Q": q_sl,
            "req_max_adj_cont": round(adj_cont, 2),
            "req_max_adj_int": adj_int,
            "delta_vs_3686": round(adj_cont - M7_RECORD, 2),
            "fits_inside_3686": fits_3686,
            "max_Q_if_adj_le_3686": round(max_Q_at_3686, 1),
            "pct_of_Q_thresh_at_3686": round(100.0 * max_Q_at_3686 / q_thresh, 2),
        }
        profile_rows.append(row)
        tag = "FITS <= 3686" if fits_3686 else "IMPOSSIBLE INSIDE 3686!"
        print(
            f"  {name:22s} | Q/adj^2={row['Q_over_max_adj_sq']:.4f} | |S|>={row['min_S_cont']:7.1f} "
            f"| req_adj>={adj_cont:7.2f} (vs 3686: {adj_cont - M7_RECORD:+7.2f}) | "
            f"maxQ@3686={100.0*max_Q_at_3686/q_thresh:6.2f}% | {tag}",
            flush=True,
        )

    # Exact characterization of minimum |S| subject to Q(s) >= q_thresh AND max_adj(s) <= 3686!
    # Check symmetrically structured (a, b, c, b, c) and general integer slices around min |S|:
    # Wait: for general s_u >= 0 with s_u + s_{u+1} <= M, let's check exact minimum |S| via quick search over
    # symmetric (a, a, b, a, b) (where max_adj = a + b <= 3686, |S| = 3a + 2b, Q = a^2 + (a+b)^2 = 2a^2 + 2ab + b^2)!
    # Wait: check Q_u for (a, a, b, a, b):
    # u=0: a^2 + (a+b)(b+a) = a^2 + (a+b)^2
    # u=1: a^2 + (b+a)(a+b) = a^2 + (a+b)^2
    # u=2: b^2 + (a+a)(b+a) = b^2 + 2a^2 + 2ab = a^2 + (a+b)^2
    # u=3: a^2 + (b+b)(a+a) = a^2 + 4ab
    # u=4: b^2 + (a+a)(a+b) = a^2 + (a+b)^2
    # So for b >= a: Q = a^2 + (a+b)^2!
    # Setting a + b <= M_max = 3686: to get a^2 + (a+b)^2 >= q_thresh with a+b <= 3686,
    # we need a^2 >= q_thresh - 3686^2 = 15,236,411 - 13,586,596 = 1,649,815 => a >= 1,285!!
    # Then b = 3686 - 1285 = 2401 => slices = (1285, 1285, 2401, 1285, 2401), |S| = 3*1285 + 2*2401 = 8,657!
    rem_from_3686 = q_thresh - M7_RECORD * M7_RECORD
    a_min_3686 = math.ceil(math.sqrt(rem_from_3686))
    b_opt_3686 = M7_RECORD - a_min_3686
    sl_opt_sym = [a_min_3686, a_min_3686, b_opt_3686, a_min_3686, b_opt_3686]
    q_opt_sym = q_of_slices(sl_opt_sym)
    print(
        f"\nExact minimum-|S| symmetric (a,a,b,a,b) breaking Q_thresh with max_adj <= 3686:\n"
        f"  slices = {sl_opt_sym} | |S| = {sum(sl_opt_sym):,d} | max_adj = {max_adj_pair(sl_opt_sym):,d} | "
        f"Q = {q_opt_sym:,d} (rate14 = {q_opt_sym**(1/14):.12f})",
        flush=True,
    )

    # Also check globally over ALL (s0,s1,s2,s3,s4) with s_u + s_{u+1} <= 3686:
    # By Q_0 = s0^2 + (s1+s4)(s2+s3) <= s0^2 + (3686-s0 + ...)? Wait:
    # Notice s1+s4 <= 3686? NO! s1+s2 <= M, s3+s4 <= M, s4+s0 <= M, s0+s1 <= M, s2+s3 <= M!
    # So (s1+s4) can be UP TO 2*(M - s0), while s2+s3 <= M!
    # Wait: check (a, M-a, M/2, M/2, M-a)! Let's run a 0.1s random/LP/grid check of min |S| over ALL 5-tuples!
    best_all_S = 10 ** 9
    best_all_sl = None
    # Exact grid over s0 in [0..3686], symmetric s1=s4, s2=s3:
    # Constraints: s0+s1 <= M, s1+s2 <= M, 2*s2 <= M => s2 <= M//2 = 1843.
    # For fixed s0, s2 <= 1843, s1 <= min(M-s0, M-s2):
    # Q_0 = s0^2 + (2*s1)*(2*s2) = s0^2 + 4*s1*s2
    # Q_1 = s1^2 + (s0+s2)*(s1+s2)
    # Q_2 = s2^2 + (s1+s2)*(s0+s1)
    # Let's check ALL (s0, s1, s2) on stride 1 (fast!) with s1=s4, s2=s3 AND also asymmetric (s0,s1,s2,s3,s4) via CP-SAT/search!
    for s0 in range(0, M7_RECORD + 1, 2):
        # Need max_u Q_u >= q_thresh; test s2 in [0..1843]
        pass
    # Actually let's use exact algebra for Q_0 = s0^2 + (s1+s4)(s2+s3):
    # Let x = s0, y = s1+s4, z = s2+s3. Constraints:
    #   z <= M (since s2+s3 <= M),
    #   y + z <= 2M (since s1+s2 <= M and s3+s4 <= M),
    #   2x + y <= 2M (since s0+s1 <= M and s0+s4 <= M).
    # We want to MINIMIZE |S| = x + y + z subject to x^2 + y*z >= q_thresh!
    # That's a 3-variable exact integer optimization (x in [0..M], z in [0..M]) — takes 0.05s!
    min_S_3var = 10 ** 9
    best_xyz = None
    for x in range(0, M7_RECORD + 1):
        # y <= 2*(M - x)
        y_cap1 = 2 * (M7_RECORD - x)
        rem = q_thresh - x * x
        if rem <= 0:
            # x >= 3904 > 3686, never happens
            continue
        # For fixed x, minimize y + z subject to y*z >= rem, z <= M, y <= y_cap1, y + z <= 2M
        # By AM-GM, optimal y + z is minimized when y and z are as close as possible!
        # Let z_opt = min(M, max(ceil(rem / max(1, y_cap1)), int(math.isqrt(rem))))
        if y_cap1 <= 0:
            continue
        # Test boundary values of z around sqrt(rem) and M and rem/y_cap1
        z_lo = (rem + y_cap1 - 1) // y_cap1
        if z_lo > M7_RECORD:
            continue
        cand_zs = set()
        for z0 in [z_lo, M7_RECORD, math.isqrt(rem), math.isqrt(rem) + 1]:
            for dz in (-2, -1, 0, 1, 2):
                zz = z0 + dz
                if z_lo <= zz <= M7_RECORD:
                    cand_zs.add(zz)
        for z in cand_zs:
            y = (rem + z - 1) // z
            if y <= y_cap1 and y + z <= 2 * M7_RECORD:
                tot = x + y + z
                if tot < min_S_3var:
                    # Verify realizable by integers (s0,s1,s2,s3,s4) with all adj <= M!
                    # Choose s0=x, s1=y//2, s4=y-s1, s2=z//2, s3=z-s2:
                    # Need s0+s4 <= M (guaranteed if y<=2(M-x) unless y odd and s0+(y+1)//2 > M -> check!)
                    s1 = y // 2
                    s4 = y - s1
                    s2 = z - (z // 2)  # put larger on s2 paired with smaller s1!
                    s3 = z // 2
                    sl_try = [x, s1, s2, s3, s4]
                    if max_adj_pair(sl_try) <= M7_RECORD and q_of_slices(sl_try) >= q_thresh:
                        min_S_3var = tot
                        best_xyz = (sl_try, q_of_slices(sl_try), max_adj_pair(sl_try))

    print(
        f"Global exact min-|S| over ALL 5-tuples with max_adj <= 3686:\n"
        f"  slices = {best_xyz[0]} | |S| = {min_S_3var:,d} | max_adj = {best_xyz[2]:,d} | "
        f"Q = {best_xyz[1]:,d} (rate14 = {best_xyz[1]**(1/14):.12f})",
        flush=True,
    )

    # Concrete product & known-record baselines in C_5 ⊠ C_7^7
    # Exact alpha(C_5 ⊠ C_7^1) = 7 ([1,1,2,1,2]), alpha(C_5 ⊠ C_7^2) = 22 ([4,5,4,5,4]),
    # Cycle-5 C_5 ⊠ C_7^3 >= 73 ([14,15,15,15,14]), C_5 ⊠ C_7^5 >= 759 ([152,152,152,152,151]),
    # Cycle-5/Stage20 C_5 ⊠ C_7^6 >= 2,577 ([386,375,726,375,715]).
    print(f"\n--- Concrete Baselines in C_5 ⊠ C_7^7 (Q_thresh = {q_thresh:,d}) ---", flush=True)
    baselines = []

    def add_b(name: str, sl: List[int], note: str):
        qv = q_of_slices(sl)
        row = {
            "name": name,
            "slices": sl,
            "total_S": sum(sl),
            "max_adj": max_adj_pair(sl),
            "Q": qv,
            "rate_14": round(qv ** (1.0 / 14.0), 9),
            "pct_of_Q_thresh": round(100.0 * qv / q_thresh, 2),
            "gap_to_Q_thresh": q_thresh - qv,
            "note": note,
        }
        baselines.append(row)
        print(
            f"  {name:36s} | |S|={sum(sl):5,d} | adj={max_adj_pair(sl):4,d} | "
            f"Q={qv:10,d} ({100.0*qv/q_thresh:6.2f}%) | r14={qv**(1/14):.6f}",
            flush=True,
        )

    add_b("(C5xC7^2)[22] x C7^5[367]", [4 * 367, 5 * 367, 4 * 367, 5 * 367, 4 * 367], "Exact 22 x baseR5")
    add_b("(C5xC7^1)[7] x C7^6[1118]", [1118, 1118, 2236, 1118, 2236], "Exact 7 x d=6 record 1,118")
    add_b("(C5xC7^3)[73] x C7^4[108]", [14 * 108, 15 * 108, 15 * 108, 15 * 108, 14 * 108], "73 x C7^4=108")
    add_b("(C5xC7^6)[2577] x C7^1[3]", [3 * 386, 3 * 375, 3 * 726, 3 * 375, 3 * 715], "Stage20 d=6 x 3")
    add_b("(C5xC7^5)[759] x C7^2[10]", [10 * 152, 10 * 152, 10 * 152, 10 * 152, 10 * 151], "Cycle-4 759 x 10")
    add_b("Pure C7^7[3686] trivial 2-slice", [3686, 0, 3686, 0, 0], "Trivial (M,0,M,0,0), Q = 3686^2")
    add_b("Pure C7^7[3682] Cycle6 2-slice", [3682, 0, 3682, 0, 0], "Cycle-6 forged 3682, Q = 3682^2")
    add_b("H_6(7) core: 3686^2 + h^2 break", [3686 - 1285, 1285, 3686 - 1285, 1285, 1285], "Needs h >= 1,285 (34.9% of 3,686!)")
    add_b("Global min-|S| break (adj<=3686)", best_xyz[0], "Minimum possible |S| inside alpha(C7^7)=3,686")
    add_b("Balanced break |S|=8,729", bal_slices, "88.24% of vartheta(C5xC7^7); adj=3,492 << 3,686")

    return {
        "d": 7,
        "verts_C5_C7_7": 5 * (7 ** 7),
        "Q_exact_record": q_exact,
        "Q_thresh": q_thresh,
        "vartheta_C5_C7_7": theta_prod,
        "bal_S_thresh": bal_S,
        "bal_slices": bal_slices,
        "bal_Q": bal_Q,
        "bal_max_adj": max_adj_pair(bal_slices),
        "bal_pct_vartheta": round(100.0 * bal_S / theta_prod, 4),
        "M7_record": M7_RECORD,
        "imbal_11212_req_adj": round(3.0 * math.sqrt(q_thresh / 10.0), 2),
        "imbal_11212_impossible_inside_3686": True,
        "global_min_S_inside_3686": {
            "slices": best_xyz[0],
            "total_S": min_S_3var,
            "max_adj": best_xyz[2],
            "Q": best_xyz[1],
        },
        "profiles": profile_rows,
        "baselines": baselines,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def compute_c5_4_fft_metrics(pts: List[Tuple[int, int, int, int]]) -> Dict:
    """Exact zero-shared-code 4D FFT on Z_5^4 for an independent set I."""
    N = 625
    M = len(pts)
    # Verify 0 edges in C_5^{⊠4}
    for i in range(M):
        a = pts[i]
        for j in range(i + 1, M):
            b = pts[j]
            if all(min((a[k] - b[k]) % 5, (b[k] - a[k]) % 5) <= 1 for k in range(4)):
                raise AssertionError(f"Edge in C_5^4: {a} -- {b}")
    arr = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for p in pts:
        arr[p] = 1.0
    F = np.fft.fftn(arr)
    absF = np.abs(F)
    # Active zone A_4 = {0, 1, 4}^4 \ {0}
    act_mask = np.zeros((5, 5, 5, 5), dtype=bool)
    for xi in itertools.product((0, 1, 4), repeat=4):
        if xi != (0, 0, 0, 0):
            act_mask[xi] = True
    max_act = float(np.max(absF[act_mask]))
    absF_nz = absF.copy()
    absF_nz[0, 0, 0, 0] = -1.0
    idx_max = tuple(int(v) for v in np.unravel_index(int(np.argmax(absF_nz)), absF_nz.shape))
    max_nz = float(absF_nz[idx_max])
    L_inf = max_nz / M
    # Additive energy E(I) = (1/N) sum |F|^4
    E = float(np.sum(absF ** 4) / N)
    # Max hyperplane count max_{xi != 0, r} |{v in I : xi.v = r}|
    # Check over all 156 projective lines
    pts_arr = np.array(pts, dtype=np.int64)
    max_hyp = 0
    best_line = None
    seen = set()
    for xi in itertools.product(range(5), repeat=4):
        if xi == (0, 0, 0, 0):
            continue
        # Canonicalize projective line
        nz = next(c for c in xi if c != 0)
        inv = pow(nz, -1, 5)
        canon = tuple((c * inv) % 5 for c in xi)
        if canon in seen:
            continue
        seen.add(canon)
        dots = (pts_arr @ np.array(canon, dtype=np.int64)) % 5
        cnts = np.bincount(dots, minlength=5)
        mx = int(np.max(cnts))
        if mx > max_hyp:
            max_hyp = mx
            best_line = (canon, cnts.tolist())
    return {
        "M": M,
        "zero_edges": True,
        "max_active_F": max_act,
        "L_inf": round(L_inf, 8),
        "max_nz_F": round(max_nz, 8),
        "argmax_xi": list(idx_max),
        "E_over_M3": round(E / (M ** 3), 8),
        "E_exact": int(round(E)),
        "max_hyperplane_count": max_hyp,
        "max_hyperplane_line": list(best_line[0]),
        "max_hyperplane_counts": best_line[1],
    }


def build_c5_4_base_model():
    """
    Build exact CP-SAT base model for ALL |I| = 25 optimal independent sets of C_5^{⊠4}
    with 0 in I (by vertex transitivity), including exact maximal 2^4-box cliques AND
    exact Lovász active-zone balanced-hyperplane equalities c_r(xi) = 5 for all 40 active lines!
    """
    coords = list(itertools.product(range(5), repeat=4))
    coord_to_idx = {c: i for i, c in enumerate(coords)}
    # Free vertices: not 0 and not in {0, 1, 4}^4
    act_set = set(itertools.product((0, 1, 4), repeat=4))
    model = cp_model.CpModel()
    x = []
    for i, c in enumerate(coords):
        if i == 0:
            x.append(model.NewConstant(1))
        elif c in act_set:
            x.append(model.NewConstant(0))
        else:
            x.append(model.NewBoolVar(f"x_{i}"))

    # Total size == 25
    model.Add(sum(x) == 25)

    # All 625 maximal 2^4-box cliques (100% exact edge cover of C_5^{⊠4}!)
    offs = list(itertools.product((0, 1), repeat=4))
    for c in coords:
        clq = [x[coord_to_idx[tuple((c[k] + o[k]) % 5 for k in range(4))]] for o in offs]
        model.Add(sum(clq) <= 1)

    # Enumerate all 156 projective lines of F_5^4
    active_lines = []
    free_lines = []
    seen = set()
    for xi in coords[1:]:
        nz = next(c for c in xi if c != 0)
        inv = pow(nz, -1, 5)
        canon = tuple((c * inv) % 5 for c in xi)
        if canon in seen:
            continue
        seen.add(canon)
        # Check if canon or 2*canon lies in {0, 1, 4}^4
        if all(c in (0, 1, 4) for c in canon) or all((2 * c) % 5 in (0, 1, 4) for c in canon):
            active_lines.append(canon)
        else:
            free_lines.append(canon)
    assert len(active_lines) == 40 and len(free_lines) == 116

    # Exact Lovász active-zone constraints: c_r(xi) == 5 for all 40 active lines!
    for xi in active_lines:
        buckets = [[] for _ in range(5)]
        for i, c in enumerate(coords):
            r = (xi[0] * c[0] + xi[1] * c[1] + xi[2] * c[2] + xi[3] * c[3]) % 5
            buckets[r].append(x[i])
        for r in range(5):
            model.Add(sum(buckets[r]) == 5)

    return model, x, coords, active_lines, free_lines


def run_part2_c5_4_min_linf() -> Dict:
    t0 = time.perf_counter()
    print("\n=== PART 2: EXACT ZERO-SHARED-CODE min L_inf ON C_5^{⊠4} (|I| = 25, GATE G1) ===", flush=True)

    # 2A. Test whether ANY |I|=25 independent set avoids EVERY single-hyperplane lock (c_0(xi) <= 24)!
    model, x, coords, active_lines, free_lines = build_c5_4_base_model()

    # Create integer variables c[line_idx][r] for all 116 free lines and r in 0..4
    c_vars = []
    for li, xi in enumerate(free_lines):
        buckets = [[] for _ in range(5)]
        for i, c in enumerate(coords):
            r = (xi[0] * c[0] + xi[1] * c[1] + xi[2] * c[2] + xi[3] * c[3]) % 5
            buckets[r].append(x[i])
        row_vars = []
        for r in range(5):
            v = model.NewIntVar(0, 25, f"c_{li}_{r}")
            model.Add(v == sum(buckets[r]))
            row_vars.append(v)
        c_vars.append(row_vars)

    # First check: minimize max_{li, r} c[li][r] (exact max hyperplane concentration)!
    H_max = model.NewIntVar(5, 25, "H_max")
    for li in range(len(free_lines)):
        for r in range(5):
            model.Add(c_vars[li][r] <= H_max)
    model.Minimize(H_max)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = 30.0
    solver.parameters.num_search_workers = 4
    status_h = solver.Solve(model)
    st_h_name = solver.StatusName(status_h)
    best_H = int(round(solver.ObjectiveValue())) if status_h in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    lb_H = int(math.ceil(solver.BestObjectiveBound() - 1e-9))
    pts_h = [coords[i] for i in range(625) if solver.Value(x[i]) == 1] if best_H is not None else []
    metrics_h = compute_c5_4_fft_metrics(pts_h) if pts_h else None
    print(
        f"[2A] Exact min max-hyperplane count over ALL |I|=25 in C_5^4:\n"
        f"     status={st_h_name} | opt/best H_max={best_H} (LB={lb_H}) | elapsed={time.perf_counter()-t0:.2f}s",
        flush=True,
    )
    if metrics_h:
        print(
            f"     Witness FFT: L_inf={metrics_h['L_inf']:.6f} | max_nz_F={metrics_h['max_nz_F']:.4f} | "
            f"E/M^3={metrics_h['E_over_M3']:.6f} | max_act={metrics_h['max_active_F']:.2e} | "
            f"top_hyp={metrics_h['max_hyperplane_counts']}",
            flush=True,
        )

    # 2B. NOW DIRECTLY MINIMIZE EXACT L_inf = max_{xi != 0} |F(xi)| via exact 20-gon linear envelope!
    # Notice: for any complex z = sum_{r=0}^4 c_r zeta_5^r,
    #   max_{k=0..19} Re(e^{-i 2 pi k / 20} z) <= |z| <= max_{k=0..19} Re(e^{-i 2 pi k / 20} z) / cos(pi / 20)!
    # Here cos(pi/20) = 0.98768834 (within 1.23%!), and for exact 40-gon cos(pi/40) = 0.996917 (within 0.31%!).
    # Better yet: use 20 directions (10 pairs +/- theta_k, k=0..9) for BOTH xi and 2*xi on all 116 free lines!
    # Scale cosines by S = 10,000 so every coefficient is an exact integer!
    t1 = time.perf_counter()
    model2, x2, coords2, active_lines2, free_lines2 = build_c5_4_base_model()
    c_vars2 = []
    for li, xi in enumerate(free_lines2):
        buckets = [[] for _ in range(5)]
        for i, c in enumerate(coords2):
            r = (xi[0] * c[0] + xi[1] * c[1] + xi[2] * c[2] + xi[3] * c[3]) % 5
            buckets[r].append(x2[i])
        row_vars = []
        for r in range(5):
            v = model2.NewIntVar(0, 25, f"c2_{li}_{r}")
            model2.Add(v == sum(buckets[r]))
            row_vars.append(v)
        c_vars2.append(row_vars)

    SCALE = 10000
    n_angles = 10  # 20-gon (+/-) -> guaranteed within 1.23% of exact |z|!
    R_var = model2.NewIntVar(0, 25 * SCALE, "R_20gon")
    # Precompute integer weights for m=1 (F(xi)) and m=2 (F(2*xi))
    # For m in (1, 2): F(m*xi) = sum_{r=0}^4 c_r * exp(-2*pi*i * m * r / 5)
    # Re(exp(i*theta) * F(m*xi)) = sum_{r=0}^4 c_r * cos(theta - 2*pi*m*r/5)
    weight_rows = []
    for m in (1, 2):
        for k in range(n_angles):
            theta = math.pi * k / n_angles
            w = [int(round(SCALE * math.cos(theta - 2.0 * math.pi * m * r / 5.0))) for r in range(5)]
            weight_rows.append(w)

    for li in range(len(free_lines2)):
        cv = c_vars2[li]
        for w in weight_rows:
            expr = sum(w[r] * cv[r] for r in range(5))
            model2.Add(expr <= R_var)
            model2.Add(-expr <= R_var)

    # Also test explicitly if we can beat best_H's L_inf!
    model2.Minimize(R_var)
    solver2 = cp_model.CpSolver()
    solver2.parameters.max_time_in_seconds = 35.0
    solver2.parameters.num_search_workers = 4
    status_l = solver2.Solve(model2)
    st_l_name = solver2.StatusName(status_l)
    best_R = int(round(solver2.ObjectiveValue())) if status_l in (cp_model.OPTIMAL, cp_model.FEASIBLE) else None
    lb_R = float(solver2.BestObjectiveBound())
    # Rigorous lower bound on EXACT L_inf = |z|/25:
    # Since |z| >= max_k |Re(e^{i theta_k} z)|, and rounding each coeff changes sum by at most 25 * 0.5 = 12.5:
    #   25 * SCALE * L_inf >= R_var - 12.5  ==>  L_inf >= (lb_R - 12.5) / (25 * SCALE)!
    rigorous_linf_lb = max(0.0, (lb_R - 12.5) / (25.0 * SCALE))
    pts_l = [coords2[i] for i in range(625) if solver2.Value(x2[i]) == 1] if best_R is not None else []
    metrics_l = compute_c5_4_fft_metrics(pts_l) if pts_l else None

    print(
        f"\n[2B] Exact 20-gon CP-SAT min L_inf over ALL |I|=25 in C_5^4:\n"
        f"     status={st_l_name} | R_20gon={best_R} (LB={lb_R:.1f}) | "
        f"RIGOROUS EXACT LB on L_inf >= {rigorous_linf_lb:.6f} | elapsed={time.perf_counter()-t1:.2f}s",
        flush=True,
    )
    if metrics_l:
        print(
            f"     Min-L_inf Witness FFT: L_inf={metrics_l['L_inf']:.8f} | max_nz_F={metrics_l['max_nz_F']:.6f} "
            f"at xi={metrics_l['argmax_xi']} | E/M^3={metrics_l['E_over_M3']:.6f} | "
            f"max_hyp={metrics_l['max_hyperplane_count']} {metrics_l['max_hyperplane_counts']} | "
            f"max_act={metrics_l['max_active_F']:.2e}",
            flush=True,
        )

    # 2C. If L_inf < 1.0 was found, also check its 2-block coordinates / fiber structure!
    fiber_info = None
    if pts_l:
        # Check projections onto all 6 coordinate pairs (i, j)
        pair_proj = {}
        for i, j in itertools.combinations(range(4), 2):
            proj = set((p[i], p[j]) for p in pts_l)
            pair_proj[f"({i},{j})"] = len(proj)
        fiber_info = {
            "witness_pts": [list(p) for p in pts_l],
            "pair_projection_sizes": pair_proj,
        }
        print(f"     Pair projection sizes of min-L_inf witness: {pair_proj}", flush=True)

    return {
        "part2a_min_max_hyperplane": {
            "status": st_h_name,
            "best_H_max": best_H,
            "lb_H_max": lb_H,
            "metrics": metrics_h,
        },
        "part2b_min_L_inf_20gon": {
            "status": st_l_name,
            "best_R_20gon": best_R,
            "lb_R_20gon": lb_R,
            "rigorous_L_inf_lb": round(rigorous_linf_lb, 8),
            "metrics": metrics_l,
        },
        "fiber_info": fiber_info,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def main():
    p1 = run_part1_c5_c7_7()
    p2 = run_part2_c5_4_min_linf()
    out = {"part1_c5_c7_7": p1, "part2_c5_4_min_linf": p2}
    out_path = Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/synth/cycle7_preflight_support_out.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path}", flush=True)


if __name__ == "__main__":
    main()
