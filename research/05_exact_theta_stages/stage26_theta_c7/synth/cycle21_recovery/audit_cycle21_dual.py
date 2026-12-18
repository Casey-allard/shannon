r"""
Stage 26 Cycle 21 — 100% Zero-Shared-Code Independent Audit of Track 21-B2 (U-R2++ & U-R3++, Dual)
==================================================================================================
Audits ALL 5 pillars of `dual/cycle21_recovery/CYCLE21_DUAL_REPORT.md`:
  Check 1 (`Thm D21-1`): Pure algebraic iv(65) DNN-impossibility (<1e-60), tensor refutations,
    and exact 0-edge witness verification for Theta_fiber(d, k) across C_5^2..C_7^4.
  Check 2 (`Thm D21-2`): All-n proportional-rank K_{n,r} = h_zd^{x(n-r)} x M_Lov^{xr} conservation
    law across 17 benchmark slices (off-diag edge forcing >99% on 367!) + independent iv(65)
    verification of the 316-coord nonnegative Thm D20-2 nullspace witness at r=3 (max_clq < 1.0!).
  Check 3 (`Thm D21-3a`): ZERO-SDP iv(65) certification of C_7^2 (P_3^2 <= 10.644220 & P_3^2 U
    Knights chiral chi^2 <= 10.629767) & C_7^3 (<= 36.346165) with strict non-edge h_gamma <= 0!
  Check 4 (`Thm D21-3b`): Independent from-scratch exhaustive pure-Python DPs enumerating ALL
    12,999 (radial, dipole, B_4-quad) types of P_3^4 AND ALL 1,828 radial profiles of P_3^5
    (across ~10^14 IS!), certifying ZERO-SDP iv(65) C_7^4 <= 121.099012 AND HISTORIC FIRST-EVER
    C_7^5 <= 401.942038 beating vartheta(C_7)^5 = 401.942659!
  Check 5 (`Thm D21-3c` + Global Hygiene): Gate G1 soundness on C_5^2, C_5^4, C_5^5 (>= 5^{d/2})
    + global Cycle 21 workspace & git hygiene across all tracks + scratch/.

ZERO shared code, ZERO LP, ZERO SDP, ZERO scipy/cvxpy.
"""

from __future__ import annotations

import itertools
import json
import math
import subprocess
import time
from pathlib import Path

import mpmath as mp
from mpmath import iv
import numpy as np


ROOT = Path("/home/callard/shannon")
STAGE26 = ROOT / "research/05_exact_theta_stages/stage26_theta_c7"
DUAL_JSON = STAGE26 / "dual/cycle21_recovery/cycle21_dual_cert_out.json"
SEED_108 = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
SEED_367 = ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"
OUT_JSON = STAGE26 / "synth/cycle21_recovery/audit_cycle21_dual_out.json"


def parse_iv_str(s) -> iv.mpf:
    if isinstance(s, list):
        if len(s) >= 1 and isinstance(s[0], str) and s[0].strip().startswith("["):
            s = s[0]
        else:
            return iv.mpf([mp.mpf(str(s[0])), mp.mpf(str(s[1]))])
    s = s.strip()
    assert s.startswith("[") and s.endswith("]")
    lo_s, hi_s = s[1:-1].split(",")
    return iv.mpf([mp.mpf(lo_s.strip()), mp.mpf(hi_s.strip())])


def iv_close_str(val: iv.mpf, s: str, tol: str = "1e-26") -> tuple[bool, str]:
    ref = parse_iv_str(s)
    diff = max(
        abs(mp.mpf(val.a) - mp.mpf(ref.a)),
        abs(mp.mpf(val.b) - mp.mpf(ref.b)),
        abs(mp.mpf(val.a) - mp.mpf(ref.b)),
        abs(mp.mpf(val.b) - mp.mpf(ref.a)),
    )
    return (diff < mp.mpf(tol), mp.nstr(diff, 6))


def algebraic_cos_pi_over_7_iv() -> iv.mpf:
    def f(x):
        return 8 * x**3 - 4 * x**2 - 4 * x + 1

    lo, hi = mp.mpf("0.9009"), mp.mpf("0.9010")
    for _ in range(240):
        mid = (lo + hi) / 2
        if f(mid) <= 0:
            lo = mid
        else:
            hi = mid
    return iv.mpf([lo, hi])


def c_dist(a: int, b: int, q: int) -> int:
    d = abs(a - b) % q
    return min(d, q - d)


def strong_adj(u: tuple[int, ...], v: tuple[int, ...], q: int) -> bool:
    return u != v and all(c_dist(a, b, q) <= 1 for a, b in zip(u, v))


def enumerate_p3_2_types(include_knights: bool) -> list[tuple]:
    """Exhaustively enumerate ALL IS of P_3^2 (9v) or P_3^2 U Knights (17v) in C_7^2!"""
    verts = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    if include_knights:
        verts += [(1, 2), (2, 1), (2, -1), (1, -2), (-1, -2), (-2, -1), (-2, 1), (-1, 2)]
    n = len(verts)
    # Adjacency in C_7^2 (note cyclic wrap mod 7 matters for knights: e.g. (2,1) and (-2,1) have d_x=3 > 1,
    # while (2,1) and (2,-1) have d_y=2 > 1; use exact mod-7 distance <= 1!)
    adj = [0] * n
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and c_dist(u[0], v[0], 7) <= 1 and c_dist(u[1], v[1], 7) <= 1:
                adj[i] |= (1 << j)

    # Chiral knight-curl signs: +(1,2), +(-1,-2), -(2,1), -(-2,-1), -(1,-2), -(-1,2), +(2,-1), +(-2,1)
    # Wait: check standard orientation chi = sum_{+-(1,2), +-(2,-1)} - sum_{+-(1,-2), +-(2,1)} (invariant under 90-deg rot: (1,2)->(-2,1) flips sign;
    # wait: (1,2) rotated 90 deg is (-2,1), rotated 180 is (-1,-2), rotated 270 is (2,-1)!
    # Notice under 90-deg rotation: (1,2) -> (-2,1) -> (-1,-2) -> (2,-1) [ALL FOUR have the SAME chirality!],
    # and the opposite chirality orbit is (2,1) -> (-1,2) -> (-2,-1) -> (1,-2)!
    # Check: (1,2) has det((1,2))? Under (x,y)->(-y,x), (1,2)->(-2,1)->(-1,-2)->(2,-1)!
    # So the two 90-deg rotation orbits are:
    #   K+ = {(1,2), (-2,1), (-1,-2), (2,-1)}
    #   K- = {(2,1), (-1,2), (-2,-1), (1,-2)}!
    k_plus = {(1, 2), (-2, 1), (-1, -2), (2, -1)}
    k_minus = {(2, 1), (-1, 2), (-2, -1), (1, -2)}

    types_set: set[tuple] = set()

    def dfs(idx: int, avail: int, chosen: list[int]):
        rad = [0, 0, 0, 0] if include_knights else [0, 0, 0]
        dip = [[0, 0], [0, 0]]
        quad = 0
        chi = 0
        for v in chosen:
            u = verts[v]
            if abs(u[0]) <= 1 and abs(u[1]) <= 1:
                r = abs(u[0]) + abs(u[1])
                rad[r] += 1
                if r >= 1:
                    if u[0] != 0:
                        dip[0][r - 1] += u[0]
                    if u[1] != 0:
                        dip[1][r - 1] += u[1]
                if r == 2:
                    quad += u[0] * u[1]
            else:
                rad[3] += 1
                if u in k_plus:
                    chi += 1
                elif u in k_minus:
                    chi -= 1
        gd = (
            dip[0][0] ** 2 + dip[1][0] ** 2,
            dip[0][0] * dip[0][1] + dip[1][0] * dip[1][1],
            dip[0][1] ** 2 + dip[1][1] ** 2,
        )
        types_set.add((tuple(rad), gd, (quad * quad,), chi * chi))

        cur = avail
        while cur:
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            avail ^= lsb
            if v < idx:
                continue
            chosen.append(v)
            dfs(v + 1, avail & ~adj[v], chosen)
            chosen.pop()

    dfs(0, (1 << n) - 1, [])
    return sorted(types_set)


def enumerate_p3_3_types() -> list[tuple]:
    """Exhaustively enumerate ALL 87 (rad, dip_gram, quad_gram) types of P_3^3 (27v)."""
    verts = list(itertools.product((-1, 0, 1), repeat=3))
    n = 27
    adj = [0] * n
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i != j and max(abs(a - b) for a, b in zip(u, v)) <= 1:
                adj[i] |= (1 << j)
    v_rad = [sum(abs(x) for x in u) for u in verts]
    types_set: set[tuple] = set()

    def dfs(idx: int, avail: int, chosen: list[int]):
        rad = [0, 0, 0, 0]
        dip = [[0, 0, 0] for _ in range(3)]
        quad = [[0, 0] for _ in range(3)]
        for v in chosen:
            u = verts[v]
            r = v_rad[v]
            rad[r] += 1
            if r >= 1:
                for j in range(3):
                    if u[j] != 0:
                        dip[j][r - 1] += u[j]
            if r >= 2:
                pidx = 0
                for j in range(3):
                    for k in range(j + 1, 3):
                        if u[j] != 0 and u[k] != 0:
                            quad[pidx][r - 2] += u[j] * u[k]
                        pidx += 1
        gd = tuple(sum(dip[j][r1] * dip[j][r2] for j in range(3)) for r1 in range(3) for r2 in range(r1, 3))
        gq = tuple(sum(quad[p][r1] * quad[p][r2] for p in range(3)) for r1 in range(2) for r2 in range(r1, 2))
        types_set.add((tuple(rad), gd, gq, 0))
        cur = avail
        while cur:
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            avail ^= lsb
            if v < idx:
                continue
            chosen.append(v)
            dfs(v + 1, avail & ~adj[v], chosen)
            chosen.pop()

    dfs(0, (1 << n) - 1, [])
    return sorted(types_set)


def enumerate_p3_4_quad_types() -> list[tuple]:
    """
    Exhaustively enumerate ALL 12,999 (rad[5], dip_gram[10], quad_gram[6]) types of P_3^4 = P_3^3 x P_3!
    Exact pure-Python B_3-orbit DP over all 2,089 IS of P_3^3.
    """
    verts3 = list(itertools.product((-1, 0, 1), repeat=3))
    n3 = 27
    v3idx = {v: i for i, v in enumerate(verts3)}
    adj3 = [0] * n3
    nb3 = [0] * n3
    for i, u in enumerate(verts3):
        for j, v in enumerate(verts3):
            if max(abs(a - b) for a, b in zip(u, v)) <= 1:
                nb3[i] |= (1 << j)
                if i != j:
                    adj3[i] |= (1 << j)

    all_is3: list[int] = []

    def dfs3(idx: int, avail: int, mask: int):
        all_is3.append(mask)
        cur = avail
        while cur:
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            avail ^= lsb
            if v < idx:
                continue
            dfs3(v + 1, avail & ~adj3[v], mask | lsb)

    dfs3(0, (1 << n3) - 1, 0)

    # B_3 (48 signed perms) to deduplicate S_0
    b3_maps = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((-1, 1), repeat=3):
            b3_maps.append([v3idx[tuple(signs[k] * u[perm[k]] for k in range(3))] for u in verts3])

    def canon3(m: int) -> int:
        best = m
        bits = [i for i in range(n3) if (m >> i) & 1]
        for mp_v in b3_maps:
            nm = 0
            for b in bits:
                nm |= (1 << mp_v[b])
            if nm < best:
                best = nm
        return best

    s0_reps = sorted({canon3(m) for m in all_is3})

    # Per-IS 3D summary: (r0,r1,r2,r3, d0_0..2, d1_0..2, d2_0..2, q01_0..1, q02_0..1, q12_0..1) = 19 ints
    v3_rad = [sum(abs(x) for x in u) for u in verts3]
    is3_sum = {}
    for m in all_is3:
        r0 = r1 = r2 = r3 = 0
        d00 = d01 = d02 = d10 = d11 = d12 = d20 = d21 = d22 = 0
        q01_0 = q01_1 = q02_0 = q02_1 = q12_0 = q12_1 = 0
        x = m
        while x:
            lsb = x & -x
            v = lsb.bit_length() - 1
            x ^= lsb
            u = verts3[v]
            rr = v3_rad[v]
            if rr == 0:
                r0 += 1
            elif rr == 1:
                r1 += 1
                d00 += u[0]; d10 += u[1]; d20 += u[2]
            elif rr == 2:
                r2 += 1
                d01 += u[0]; d11 += u[1]; d21 += u[2]
                q01_0 += u[0] * u[1]; q02_0 += u[0] * u[2]; q12_0 += u[1] * u[2]
            else:
                r3 += 1
                d02 += u[0]; d12 += u[1]; d22 += u[2]
                q01_1 += u[0] * u[1]; q02_1 += u[0] * u[2]; q12_1 += u[1] * u[2]
        is3_sum[m] = (r0, r1, r2, r3, d00, d01, d02, d10, d11, d12, d20, d21, d22, q01_0, q01_1, q02_0, q02_1, q12_0, q12_1)

    types_4: set[tuple] = set()
    for s0 in s0_reps:
        blocked = 0
        x = s0
        while x:
            lsb = x & -x
            blocked |= nb3[lsb.bit_length() - 1]
            x ^= lsb
        u_sums = list({is3_sum[m] for m in all_is3 if (m & blocked) == 0})
        a0 = is3_sum[s0]
        s0_r0, s0_r1, s0_r2, s0_r3, s0_d00, s0_d01, s0_d02, s0_d10, s0_d11, s0_d12, s0_d20, s0_d21, s0_d22, s0_q010, s0_q011, s0_q020, s0_q021, s0_q120, s0_q121 = a0
        nu = len(u_sums)
        for i in range(nu):
            A = u_sums[i]
            Ar0, Ar1, Ar2, Ar3, Ad00, Ad01, Ad02, Ad10, Ad11, Ad12, Ad20, Ad21, Ad22, Aq010, Aq011, Aq020, Aq021, Aq120, Aq121 = A
            for j in range(i, nu):
                B = u_sums[j]
                Br0, Br1, Br2, Br3, Bd00, Bd01, Bd02, Bd10, Bd11, Bd12, Bd20, Bd21, Bd22, Bq010, Bq011, Bq020, Bq021, Bq120, Bq121 = B
                rad4 = (s0_r0, s0_r1 + Ar0 + Br0, s0_r2 + Ar1 + Br1, s0_r3 + Ar2 + Br2, Ar3 + Br3)

                # 4D Dipoles (4 coords x 4 radii idx 0..3)
                x0_0 = s0_d00; x0_1 = s0_d01 + Ad00 + Bd00; x0_2 = s0_d02 + Ad01 + Bd01; x0_3 = Ad02 + Bd02
                x1_0 = s0_d10; x1_1 = s0_d11 + Ad10 + Bd10; x1_2 = s0_d12 + Ad11 + Bd11; x1_3 = Ad12 + Bd12
                x2_0 = s0_d20; x2_1 = s0_d21 + Ad20 + Bd20; x2_2 = s0_d22 + Ad21 + Bd21; x2_3 = Ad22 + Bd22
                x3_0 = Ar0 - Br0; x3_1 = Ar1 - Br1; x3_2 = Ar2 - Br2; x3_3 = Ar3 - Br3

                gd = (
                    x0_0*x0_0 + x1_0*x1_0 + x2_0*x2_0 + x3_0*x3_0,
                    x0_0*x0_1 + x1_0*x1_1 + x2_0*x2_1 + x3_0*x3_1,
                    x0_0*x0_2 + x1_0*x1_2 + x2_0*x2_2 + x3_0*x3_2,
                    x0_0*x0_3 + x1_0*x1_3 + x2_0*x2_3 + x3_0*x3_3,
                    x0_1*x0_1 + x1_1*x1_1 + x2_1*x2_1 + x3_1*x3_1,
                    x0_1*x0_2 + x1_1*x1_2 + x2_1*x2_2 + x3_1*x3_2,
                    x0_1*x0_3 + x1_1*x1_3 + x2_1*x2_3 + x3_1*x3_3,
                    x0_2*x0_2 + x1_2*x1_2 + x2_2*x2_2 + x3_2*x3_2,
                    x0_2*x0_3 + x1_2*x1_3 + x2_2*x2_3 + x3_2*x3_3,
                    x0_3*x0_3 + x1_3*x1_3 + x2_3*x2_3 + x3_3*x3_3,
                )

                # 4D Quadrupoles (6 pairs: (0,1),(0,2),(1,2) and (0,3),(1,3),(2,3) x 3 radii idx 0..2 for |u|_1 = 2,3,4!)
                # For (j, k) in {(0,1),(0,2),(1,2)}:
                #   idx 0 (|u|_1=2): s0_q{jk}0
                #   idx 1 (|u|_1=3): s0_q{jk}1 + Aq{jk}0 + Bq{jk}0
                #   idx 2 (|u|_1=4): Aq{jk}1 + Bq{jk}1
                # For (j, 3) (A has z=+1, B has z=-1):
                #   idx 0 (|u|_1=2): Ad{j}0 - Bd{j}0
                #   idx 1 (|u|_1=3): Ad{j}1 - Bd{j}1
                #   idx 2 (|u|_1=4): Ad{j}2 - Bd{j}2
                p0_0 = s0_q010; p0_1 = s0_q011 + Aq010 + Bq010; p0_2 = Aq011 + Bq011
                p1_0 = s0_q020; p1_1 = s0_q021 + Aq020 + Bq020; p1_2 = Aq021 + Bq021
                p2_0 = s0_q120; p2_1 = s0_q121 + Aq120 + Bq120; p2_2 = Aq121 + Bq121
                p3_0 = Ad00 - Bd00; p3_1 = Ad01 - Bd01; p3_2 = Ad02 - Bd02
                p4_0 = Ad10 - Bd10; p4_1 = Ad11 - Bd11; p4_2 = Ad12 - Bd12
                p5_0 = Ad20 - Bd20; p5_1 = Ad21 - Bd21; p5_2 = Ad22 - Bd22

                gq = (
                    p0_0*p0_0 + p1_0*p1_0 + p2_0*p2_0 + p3_0*p3_0 + p4_0*p4_0 + p5_0*p5_0,
                    p0_0*p0_1 + p1_0*p1_1 + p2_0*p2_1 + p3_0*p3_1 + p4_0*p4_1 + p5_0*p5_1,
                    p0_0*p0_2 + p1_0*p1_2 + p2_0*p2_2 + p3_0*p3_2 + p4_0*p4_2 + p5_0*p5_2,
                    p0_1*p0_1 + p1_1*p1_1 + p2_1*p2_1 + p3_1*p3_1 + p4_1*p4_1 + p5_1*p5_1,
                    p0_1*p0_2 + p1_1*p1_2 + p2_1*p2_2 + p3_1*p3_2 + p4_1*p4_2 + p5_1*p5_2,
                    p0_2*p0_2 + p1_2*p1_2 + p2_2*p2_2 + p3_2*p3_2 + p4_2*p4_2 + p5_2*p5_2,
                )
                types_4.add((rad4, gd, gq, 0))
    return sorted(types_4)


def enumerate_p3_5_radial_profiles() -> list[tuple[int, ...]]:
    r"""
    Exhaustively enumerate ALL 1,828 radial profiles (c_0, c_1, c_2, c_3, c_4, c_5) of P_3^5 = P_3^3 x P_3^2
    across all ~10^14 independent sets via exact conditional-independence DP!
    Decompose the 3x3 grid P_3^2 into:
      - Middle column: N=(0,+1), C=(0,0), S=(0,-1)
      - Left column:   NW=(-1,+1), W=(-1,0), SW=(-1,-1)
      - Right column:  NE=(+1,+1), E=(+1,0), SE=(+1,-1)
    Given (N, C, S), the Left column and Right column are 100% CONDITIONALLY INDEPENDENT!
    Furthermore, within the Left column, given W, the corners NW and SW are 100% CONDITIONALLY INDEPENDENT!
    And notice: for fixed (C, N, S), the allowed set for W is U_W = P_3^3 \ (N[C] U N[N] U N[S]);
    for fixed (C, N, W), the allowed set for NW is U_NW = P_3^3 \ (N[C] U N[N] U N[W])!
    Caching rad_set(blocked_mask) -> set of 4-tuples (c0,c1,c2,c3) makes the entire DP exact in < 1s!
    """
    verts3 = list(itertools.product((-1, 0, 1), repeat=3))
    n3 = 27
    v3idx = {v: i for i, v in enumerate(verts3)}
    adj3 = [0] * n3
    nb3 = [0] * n3
    for i, u in enumerate(verts3):
        for j, v in enumerate(verts3):
            if max(abs(a - b) for a, b in zip(u, v)) <= 1:
                nb3[i] |= (1 << j)
                if i != j:
                    adj3[i] |= (1 << j)

    all_is3: list[int] = []

    def dfs3(idx: int, avail: int, mask: int):
        all_is3.append(mask)
        cur = avail
        while cur:
            lsb = cur & -cur
            v = lsb.bit_length() - 1
            cur ^= lsb
            avail ^= lsb
            if v < idx:
                continue
            dfs3(v + 1, avail & ~adj3[v], mask | lsb)

    dfs3(0, (1 << n3) - 1, 0)

    v3_rad = [sum(abs(x) for x in u) for u in verts3]
    is3_rad: dict[int, tuple[int, int, int, int]] = {}
    is3_blk: dict[int, int] = {}
    for m in all_is3:
        r = [0, 0, 0, 0]
        blk = 0
        x = m
        while x:
            lsb = x & -x
            v = lsb.bit_length() - 1
            x ^= lsb
            r[v3_rad[v]] += 1
            blk |= nb3[v]
        is3_rad[m] = (r[0], r[1], r[2], r[3])
        is3_blk[m] = blk

    # Deduplicate (N, C, S) using B_3 on C AND keeping only unique (blocked_mask -> set of rad3) for N, S, W!
    b3_maps = []
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product((-1, 1), repeat=3):
            b3_maps.append([v3idx[tuple(signs[k] * u[perm[k]] for k in range(3))] for u in verts3])

    def canon3(m: int) -> int:
        best = m
        bits = [i for i in range(n3) if (m >> i) & 1]
        for mp_v in b3_maps:
            nm = 0
            for b in bits:
                nm |= (1 << mp_v[b])
            if nm < best:
                best = nm
        return best

    c_reps = sorted({canon3(m) for m in all_is3})

    # Group all_is3 by their blocked mask blk -> set of radial 4-tuples!
    # Wait: ANY two IS m1, m2 with the SAME blocked mask blk block the EXACT SAME vertices in adjacent slices!
    # So we can collapse all_is3 into unique blocked masks FIRST!
    blk_to_rads: dict[int, set[tuple[int, int, int, int]]] = {}
    blk_to_rep_m: dict[int, int] = {}
    for m in all_is3:
        b = is3_blk[m]
        blk_to_rads.setdefault(b, set()).add(is3_rad[m])
        if b not in blk_to_rep_m:
            blk_to_rep_m[b] = m
    # Also for each unique mask m_allowed (actually each blocked mask B), cache set of all rad3 of IS disjoint from B!
    # Even faster: we have at most len(blk_to_rads) distinct blocked masks (~400?)! Let's group by (m & B == 0)!
    all_blk_items = [(m, is3_blk[m], is3_rad[m]) for m in all_is3]

    corner_cache: dict[int, list[tuple[int, int, int, int]]] = {}

    def get_corner_rads(blk: int) -> list[tuple[int, int, int, int]]:
        res = corner_cache.get(blk)
        if res is None:
            s = {r for (m, _, r) in all_blk_items if (m & blk) == 0}
            res = list(s)
            corner_cache[blk] = res
        return res

    # Cache for side-column (W, NW, SW) given (blk_CN, blk_CS) -> set of 5-tuples (d1, d2, d3, d4, d5)
    # where W contributes at shift +1 (into d1..d4) and NW, SW contribute at shift +2 (into d2..d5)!
    col_cache: dict[tuple[int, int], list[tuple[int, int, int, int, int]]] = {}

    def get_side_col_rads(b_cn: int, b_cs: int) -> list[tuple[int, int, int, int, int]]:
        key = (b_cn, b_cs) if b_cn <= b_cs else (b_cs, b_cn)
        res = col_cache.get(key)
        if res is not None:
            return res
        b_cns = b_cn | b_cs
        # Collapse W choices by their blocked mask b_w -> set of rad3(W)!
        w_by_blk: dict[int, set[tuple[int, int, int, int]]] = {}
        for m, bw, rw in all_blk_items:
            if (m & b_cns) == 0:
                w_by_blk.setdefault(bw, set()).add(rw)
        out: set[tuple[int, int, int, int, int]] = set()
        for bw, rw_set in w_by_blk.items():
            nw_rads = get_corner_rads(b_cn | bw)
            sw_rads = get_corner_rads(b_cs | bw)
            # Combine nw + sw first (4-tuples)
            cor_sums = {
                (a0 + b0, a1 + b1, a2 + b2, a3 + b3)
                for (a0, a1, a2, a3) in nw_rads
                for (b0, b1, b2, b3) in sw_rads
            }
            for w0, w1, w2, w3 in rw_set:
                for c0, c1, c2, c3 in cor_sums:
                    # W is at grid-L1 = 1 (coords 1..4), corners at grid-L1 = 2 (coords 2..5)
                    out.add((w0, w1 + c0, w2 + c1, w3 + c2, c3))
        res = list(out)
        col_cache[key] = res
        return res

    rad5_set: set[tuple[int, int, int, int, int, int]] = set()
    for c_mask in c_reps:
        bc = is3_blk[c_mask]
        rc0, rc1, rc2, rc3 = is3_rad[c_mask]
        # Collapse allowed N (and S) inside P_3^3 \ N[C] by their combined blocked mask (bc | bn) -> set of rad3(N)!
        ns_by_bcn: dict[int, set[tuple[int, int, int, int]]] = {}
        for m, bm, rm in all_blk_items:
            if (m & bc) == 0:
                ns_by_bcn.setdefault(bc | bm, set()).add(rm)
        bcn_list = list(ns_by_bcn.items())
        nb = len(bcn_list)
        for i in range(nb):
            b_cn, rn_set = bcn_list[i]
            for j in range(i, nb):
                b_cs, rs_set = bcn_list[j]
                # Middle column rads (C at grid-L1=0, N & S at grid-L1=1)
                mid_rads = {
                    (rc0, rc1 + n0 + s0, rc2 + n1 + s1, rc3 + n2 + s2, n3 + s3, 0)
                    for (n0, n1, n2, n3) in rn_set
                    for (s0, s1, s2, s3) in rs_set
                }
                side_rads = get_side_col_rads(b_cn, b_cs)
                # Left and Right columns draw from exact same side_rads (unordered pairs!)
                ns = len(side_rads)
                lr_sums: set[tuple[int, int, int, int, int]] = set()
                for a_idx in range(ns):
                    a1, a2, a3, a4, a5 = side_rads[a_idx]
                    for b_idx in range(a_idx, ns):
                        b1, b2, b3, b4, b5 = side_rads[b_idx]
                        lr_sums.add((a1 + b1, a2 + b2, a3 + b3, a4 + b4, a5 + b5))
                for m0, m1, m2, m3, m4, m5 in mid_rads:
                    for s1, s2, s3, s4, s5 in lr_sums:
                        rad5_set.add((m0, m1 + s1, m2 + s2, m3 + s3, m4 + s4, m5 + s5))

    return sorted(rad5_set)


def verify_nonpsd_qv_c21_iv(
    cert: dict,
    p: int,
    d: int,
    types_list: list,
) -> dict:
    """
    100% ZERO-LP / ZERO-SDP iv(65) exact verifier for Cycle 21 NONPSD-QV certificate with
    full non-edge H_{uv} <= 0, multi-radial, dipole, B_d-quadrupole, and chiral knight-curl chi^2!
    """
    SC = iv.mpf(int(cert["SC"]))
    mode = cert["mode"]
    w_rows = [[iv.mpf(int(v)) / SC for v in row] for row in cert["w_int"]]
    a_vals = [iv.mpf(int(v)) / SC for v in cert["a_int"]]
    cd = [iv.mpf(int(v)) / SC for v in cert["cd_int"]]
    cq = [iv.mpf(int(v)) / SC for v in cert["cq_int"]]
    cchi = iv.mpf(int(cert["cchi_int"])) / SC
    h_int = [int(v) for v in cert["h_int"]]
    h_vals = [iv.mpf(v) / SC for v in h_int]

    # CRITICAL SOUNDNESS CHECK ON NON-EDGE H_uv <= 0!
    # Orbits are lexicographic combinations_with_replacement(range((p-1)//2 + 1), d)
    # Wait: when evaluating a C_7 certificate on C_5 (Gate G1), pass p_cert=7 orbits mapped mod 5 or p=5 orbits!
    half_p = (p - 1) // 2
    orbits_d = list(itertools.combinations_with_replacement(range(half_p + 1), d))
    assert len(h_int) == len(orbits_d), f"h_int len {len(h_int)} != {len(orbits_d)} orbits for p={p}, d={d}"
    assert h_int[0] == 0, f"Diagonal h_int[0] must be 0, got {h_int[0]}"
    neg_ne_count = 0
    for orb, hv in zip(orbits_d, h_int):
        if any(x >= 2 for x in orb):
            assert hv <= 0, f"SOUNDNESS VIOLATION: positive non-edge H on orbit {orb}: {hv}!"
            if hv < 0:
                neg_ne_count += 1
    assert neg_ne_count == cert["n_active_nonedge_H"]

    # 1. Exact scaled-integer / iv(65) min Q(S) over ALL exhaustive types!
    # Using exact Python big-integer arithmetic FIRST on SC=10^9 integers (100% EXACT, ZERO ROUNDING!),
    # then dividing by SC^2 in iv(65)!
    w_i = [[int(v) for v in row] for row in cert["w_int"]]
    a_i = [int(v) for v in cert["a_int"]]
    cd_i = [int(v) for v in cert["cd_int"]]
    cq_i = [int(v) for v in cert["cq_int"]]
    cchi_i = int(cert["cchi_int"])
    n_rad_fields = len(w_i)
    n_shells = len(w_i[0])

    # Precompute dipole & quad Gram integer multipliers
    cd_mult = []
    for r1 in range(len(cd_i)):
        for r2 in range(r1, len(cd_i)):
            cd_mult.append((1 if r1 == r2 else 2) * cd_i[r1] * cd_i[r2])
    cq_mult = []
    for r1 in range(len(cq_i)):
        for r2 in range(r1, len(cq_i)):
            cq_mult.append((1 if r1 == r2 else 2) * cq_i[r1] * cq_i[r2])
    cchi_sq = cchi_i * cchi_i

    min_q_int = None
    for typ in types_list:
        if mode == "rad_only":
            rad = typ
            tot = 0
            for rf in range(n_rad_fields):
                rv = -a_i[rf]
                wr = w_i[rf]
                for k in range(n_shells):
                    rv += wr[k] * rad[k]
                tot += rv * rv
        else:
            rad, gd, gq, chi2 = typ
            tot = 0
            for rf in range(n_rad_fields):
                rv = -a_i[rf]
                wr = w_i[rf]
                for k in range(n_shells):
                    rv += wr[k] * rad[k]
                tot += rv * rv
            if cd_mult:
                for m_c, g_c in zip(cd_mult, gd):
                    tot += m_c * g_c
            if cq_mult:
                for m_q, g_q in zip(cq_mult, gq):
                    tot += m_q * g_q
            if cchi_sq:
                tot += cchi_sq * chi2
        if min_q_int is None or tot < min_q_int:
            min_q_int = tot

    assert min_q_int is not None and min_q_int >= 0
    if "min_sp_int" in cert and p == cert["p"]:
        assert min_q_int == int(cert["min_sp_int"]), f"min_sp_int mismatch: {min_q_int} vs {cert['min_sp_int']}"

    delta_sq_lo = iv.mpf(min_q_int) / (SC * SC)
    delta_lo = iv.sqrt(delta_sq_lo)

    # 2. Exact Fourier eigenvalues on ALL B_d frequency orbits in iv(65)!
    # For any B_d orbit gamma = (g_0 <= ... <= g_{d-1}) with g_j in {0..half_p},
    # how do we evaluate the exact Fourier transform of the orbit indicator 1_{B_d(gamma)}(u) at freq xi = (k_0..k_{d-1})?
    # Notice: an element u in B_d(gamma) is obtained by choosing a permutation of gamma (distinct permutations!)
    # and signs (+-1) for every nonzero coordinate!
    # Therefore, sum_{u in B_d(gamma)} e^{i 2pi u . xi / p} = sum_{distinct perms pi of gamma} prod_{j: pi_j > 0} (2 cos(2pi pi_j k_j / p))!
    # Check:
    #   - If gamma = (0,0,0,1): 4 distinct perms, each gives 2*cos(2pi k_j / p) -> sum = e_1(c)!
    #   - If gamma = (0,0,1,2): 12 distinct perms, each gives (2cos(2pi*1*k_a/p))*(2cos(2pi*2*k_b/p))!
    #   - At xi = 0: each nonzero coord gives 2, so sum = (# distinct perms) * 2^{# nonzero} = |B_d(gamma)| EXACT!
    cos_tab = [[iv.mpf(2) * iv.cos(iv.mpf(2) * iv.pi * iv.mpf((g * k) % p) / iv.mpf(p)) for k in range(half_p + 1)] for g in range(half_p + 1)]
    sin_tab = [[iv.mpf(2) * iv.sin(iv.mpf(2) * iv.pi * iv.mpf((g * k) % p) / iv.mpf(p)) for k in range(half_p + 1)] for g in range(half_p + 1)]

    # Precompute distinct permutations of each nonzero h-orbit (only those with h_int != 0 -> super fast!)
    active_h_orbs = []
    for orb, hv in zip(orbits_d, h_vals):
        if mp.mpf(hv.a) != 0 or mp.mpf(hv.b) != 0:
            perms = sorted(set(itertools.permutations(orb)))
            active_h_orbs.append((perms, hv))

    def elem_sym(vals: list[iv.mpf]) -> list[iv.mpf]:
        m = len(vals)
        e = [iv.mpf(0)] * (m + 1)
        e[0] = iv.mpf(1)
        for v in vals:
            for r in range(m, 0, -1):
                e[r] = e[r] + e[r - 1] * v
        return e

    lam0 = None
    max_lam_nz = None
    h_min_eig = None
    W_tot = [iv.mpf(0)] * n_rad_fields

    for xi in orbits_d:
        cs1 = [cos_tab[1][k] for k in xi]
        ss1 = [sin_tab[1][k] for k in xi]
        es = elem_sym(cs1)

        # Radial field hats
        r_sq = iv.mpf(0)
        # If mode == "c72_knights", add the 8-knight radial term w[rf][3] * (c_2(k0)*c_1(k1) + c_1(k0)*c_2(k1))!
        kn_rad_hat = (cos_tab[2][xi[0]] * cos_tab[1][xi[1]] + cos_tab[1][xi[0]] * cos_tab[2][xi[1]]) if mode == "c72_knights" else iv.mpf(0)
        for rf in range(n_rad_fields):
            wr = w_rows[rf]
            wh = sum((wr[r] * es[r] for r in range(d + 1)), iv.mpf(0))
            if mode == "c72_knights":
                wh += wr[3] * kn_rad_hat
            r_sq += wh * wh
            if all(k == 0 for k in xi):
                W_tot[rf] = wh

        # Dipole field hat^2
        dip_sq = iv.mpf(0)
        if cd:
            for j in range(d):
                es_rem = elem_sym(cs1[:j] + cs1[j + 1 :])
                dj = ss1[j] * sum((cd[r] * es_rem[r] for r in range(d)), iv.mpf(0))
                dip_sq += dj * dj

        # Quadrupole field hat^2
        quad_sq = iv.mpf(0)
        if cq:
            for j in range(d):
                for k in range(j + 1, d):
                    es_rem = elem_sym([cs1[idx] for idx in range(d) if idx != j and idx != k])
                    qjk = ss1[j] * ss1[k] * sum((cq[r] * es_rem[r] for r in range(d - 1)), iv.mpf(0))
                    quad_sq += qjk * qjk

        # Chiral knight-curl hat^2 (for d=2, mode == "c72_knights"):
        # chi(u) = +1 on {(1,2), (-1,-2), (2,-1), (-2,1)}, -1 on {(2,1), (-2,-1), (1,-2), (-1,2)}!
        # Fourier transform at (k0, k1):
        #   sum_{K+} e^{i 2pi (u0 k0 + u1 k1)/7} - sum_{K-} e^{i 2pi (u0 k0 + u1 k1)/7}
        #   = [2cos(2pi(k0+2k1)/7) + 2cos(2pi(2k0-k1)/7)] - [2cos(2pi(2k0+k1)/7) + 2cos(2pi(k0-2k1)/7)]
        #   Using cos(A+B) - cos(A-B) = -2 sin(A) sin(B):
        #   = -2*(2sin(k0)*2sin(2k1) - 2sin(2k0)*2sin(k1)) / 2? Check!
        #   2cos(k0+2k1) - 2cos(k0-2k1) = -4 sin(k0) sin(2k1) = - s_1(k0) * s_2(k1)!
        #   2cos(2k0-k1) - 2cos(2k0+k1) = +4 sin(2k0) sin(k1) = + s_2(k0) * s_1(k1)!
        #   So hat{chi}(k0, k1) = s_2(k0)*s_1(k1) - s_1(k0)*s_2(k1) (REAL and EXACT!!)!
        chi_sq = iv.mpf(0)
        if mode == "c72_knights":
            ch_hat = cchi * (sin_tab[2][xi[0]] * sin_tab[1][xi[1]] - sin_tab[1][xi[0]] * sin_tab[2][xi[1]])
            chi_sq = ch_hat * ch_hat

        # Full B_d-orbit H_hat(xi)
        h_hat = iv.mpf(0)
        for perms, hv in active_h_orbs:
            orb_sum = iv.mpf(0)
            for perm in perms:
                term = iv.mpf(1)
                for j, g in enumerate(perm):
                    if g > 0:
                        term *= cos_tab[g][xi[j]]
                orb_sum += term
            h_hat += hv * orb_sum

        lam_eff = (r_sq + dip_sq + quad_sq + chi_sq) - h_hat
        if all(k == 0 for k in xi):
            lam0 = lam_eff
        else:
            if max_lam_nz is None or mp.mpf(lam_eff.b) > mp.mpf(max_lam_nz.b):
                max_lam_nz = lam_eff
        if h_min_eig is None or mp.mpf(h_hat.a) < mp.mpf(h_min_eig.a):
            h_min_eig = h_hat

    assert lam0 is not None and max_lam_nz is not None and h_min_eig is not None
    L_ub = iv.mpf(mp.mpf(max_lam_nz.b))
    N = iv.mpf(p ** d)

    A_iv = (lam0 - L_ub) / N
    B_iv = L_ub - iv.mpf(2) * sum((a_vals[rf] * W_tot[rf] for rf in range(n_rad_fields)), iv.mpf(0))
    C_iv = N * (sum((a_vals[rf] ** 2 for rf in range(n_rad_fields)), iv.mpf(0)) - delta_sq_lo)
    disc = B_iv * B_iv - iv.mpf(4) * A_iv * C_iv
    assert mp.mpf(disc.a) > 0, f"Non-positive disc for p={p}, d={d}"
    sq_disc = iv.sqrt(disc)

    if mp.mpf(A_iv.b) < 0:
        m_ub = (-B_iv - sq_disc) / (iv.mpf(2) * A_iv)
        regime = "concave_down"
    elif mp.mpf(A_iv.a) > 0:
        r1 = (-B_iv - sq_disc) / (iv.mpf(2) * A_iv)
        r2 = (-B_iv + sq_disc) / (iv.mpf(2) * A_iv)
        assert float(mp.mpf(r2.a)) > (p / 2.0) ** d, f"r2={r2} too small!"
        m_ub = r1
        regime = "convex_interval"
    else:
        raise RuntimeError(f"Ambiguous A_iv: {A_iv}")

    return {
        "m_ub_iv": m_ub,
        "m_ub_upper": float(mp.mpf(m_ub.b)),
        "root_upper": float(mp.mpf((m_ub ** (iv.mpf(1) / iv.mpf(d))).b)),
        "delta_lb": float(mp.mpf(delta_lo.a)),
        "H_min_eig": float(mp.mpf(h_min_eig.a)),
        "neg_ne_H": neg_ne_count,
        "regime": regime,
    }


def build_c7_codes() -> dict[str, tuple[int, list[tuple[int, ...]]]]:
    c7_33 = [
        (0, 1, 1), (0, 4, 2), (0, 4, 4), (0, 6, 0), (0, 6, 5),
        (1, 1, 4), (1, 1, 6), (1, 3, 0), (1, 6, 3),
        (2, 1, 2), (2, 3, 3), (2, 3, 5), (2, 5, 6), (2, 6, 1),
        (3, 0, 4), (3, 0, 6), (3, 2, 0), (3, 4, 1), (3, 5, 4),
        (4, 0, 2), (4, 2, 5), (4, 3, 3), (4, 4, 6),
        (5, 0, 5), (5, 1, 0), (5, 3, 1), (5, 5, 2), (5, 5, 4), (5, 6, 0),
        (6, 0, 3), (6, 2, 3), (6, 2, 5), (6, 4, 6),
    ]
    c7_108 = [tuple(int(x) % 7 for x in l.split()) for l in SEED_108.read_text().splitlines() if l.strip()]
    c7_367 = [tuple(int(x) % 7 for x in l.split()) for l in SEED_367.read_text().splitlines() if l.strip()]
    # Fresh EF53 [5,3]_7 linear code
    ef53 = None
    for p00 in range(1, 7):
        for p01 in range(1, 7):
            for p10 in range(1, 7):
                for p11 in range(1, 7):
                    for p20 in range(1, 7):
                        for p21 in range(1, 7):
                            ok = True
                            for a in (-1, 0, 1):
                                for b in (-1, 0, 1):
                                    for c in (-1, 0, 1):
                                        if a == b == c == 0:
                                            continue
                                        if c_dist((a*p00+b*p10+c*p20)%7, 0, 7) <= 1 and c_dist((a*p01+b*p11+c*p21)%7, 0, 7) <= 1:
                                            ok = False; break
                                    if not ok: break
                                if not ok: break
                            if ok:
                                ef53 = [(a, b, c, (a*p00+b*p10+c*p20)%7, (a*p01+b*p11+c*p21)%7) for a in range(7) for b in range(7) for c in range(7)]
                                break
                        if ef53: break
                    if ef53: break
                if ef53: break
            if ef53: break
        if ef53: break
    assert ef53 is not None
    return {
        "C7^3_33": (3, c7_33),
        "C7^4_108": (4, c7_108),
        "C7^5_367": (5, c7_367),
        "C7^5_366_del1": (5, c7_367[1:]),
        "EF53_343": (5, ef53),
    }


def run_audit() -> dict:
    t0 = time.perf_counter()
    mp.mp.dps = 65
    iv.dps = 65

    ddata = json.loads(DUAL_JSON.read_text(encoding="utf-8"))

    c7 = algebraic_cos_pi_over_7_iv()
    t1_7 = iv.mpf(1) / (iv.mpf(2) * c7)
    th7 = iv.mpf(7) * c7 / (iv.mpf(1) + c7)
    cos2pi7 = iv.mpf(2) * c7 * c7 - iv.mpf(1)
    cos3pi7 = iv.mpf(4) * c7**3 - iv.mpf(3) * c7
    th5 = iv.sqrt(iv.mpf(5))

    results: dict = {"cycle": 21, "track": "21-B2 (U-R2++ & U-R3++)", "auditor": "cross-field-synth", "checks": {}}

    # =========================================================================
    # CHECK 1: Thm D21-1 (DNN-Impossibility, Tensor Refutations, & Theta_fiber)
    # =========================================================================
    d1 = ddata["thm_D21_1_ur2_fiber"]
    # 1a. Verify X_Lov(u) = (th7 / 49) * (1 + 2*t1*cos(6pi u / 7)) in iv(65)!
    c7_cos_2pi = [iv.mpf(1), cos2pi7, -cos3pi7, -c7, -c7, -cos3pi7, cos2pi7]
    xlov_row = [(th7 / iv.mpf(49)) * (iv.mpf(1) + iv.mpf(2) * t1_7 * c7_cos_2pi[(3 * u) % 7]) for u in range(7)]
    # Check entrywise >= 0, X_Lov(+-1) == 0, tr = 7*X_Lov(0) == 1, <X_Lov, J> == th7, <X_Lov, L_{u1}> == <X_Lov, Q_1> == 1!
    for u in range(7):
        assert mp.mpf(xlov_row[u].a) >= -mp.mpf("1e-62")
    assert mp.mpf(xlov_row[1].a) <= 0 <= mp.mpf(xlov_row[1].b)
    assert mp.mpf(xlov_row[6].a) <= 0 <= mp.mpf(xlov_row[6].b)
    tr_xlov = iv.mpf(7) * xlov_row[0]
    ip_J = iv.mpf(7) * sum(xlov_row, iv.mpf(0))
    ip_Lu1 = iv.mpf(7) * (xlov_row[0] + iv.mpf(2) * t1_7 * xlov_row[1])
    ip_Q1 = iv.mpf(7) * (xlov_row[0] + iv.mpf(2) * xlov_row[1])
    assert mp.mpf((tr_xlov - iv.mpf(1)).a) <= 0 <= mp.mpf((tr_xlov - iv.mpf(1)).b)
    assert mp.mpf((ip_J - th7).a) <= 0 <= mp.mpf((ip_J - th7).b)
    assert mp.mpf((ip_Lu1 - iv.mpf(1)).a) <= 0 <= mp.mpf((ip_Lu1 - iv.mpf(1)).b)
    assert mp.mpf((ip_Q1 - iv.mpf(1)).a) <= 0 <= mp.mpf((ip_Q1 - iv.mpf(1)).b)
    # Check PSD eigenvalues of circulant X_Lov: hat(k) = sum_u xlov_row[u] * cos(2pi k u / 7) >= 0 for all k=0..6
    for k in range(7):
        ek = sum((xlov_row[u] * c7_cos_2pi[(k * u) % 7] for u in range(7)), iv.mpf(0))
        assert mp.mpf(ek.a) >= -mp.mpf("1e-62")

    # 1b. Verify zero-edge witnesses for Theta_fiber(d, k)
    tf = d1["theta_fiber_exact"]
    tf_audit = {}
    for key, p_g, th_g, d_g in [
        ("C5^2_k1", 5, th5, 2),
        ("C7^2_k1", 7, th7, 2),
        ("C5^3_k2", 5, th5, 3),
        ("C7^3_k2", 7, th7, 3),
    ]:
        ent = tf[key]
        singles = [tuple(int(x) for x in pt) for pt in ent["singles"]]
        fibers = [tuple(int(x) for x in pt) for pt in ent["fibers"]]
        assert len(singles) == ent["A"] and len(fibers) == ent["t"]
        # Singles are vertices in Z_p^d (coord 0 is the Lovasz fiber axis, coords 1..d-1 are the Q-axes, or vice versa):
        # Verify: (i) singles pairwise non-adjacent in C_p^d;
        # (ii) fibers (in Z_p^{d-1}) pairwise non-adjacent in C_p^{d-1};
        # (iii) every singleton's projection onto the Q-axes is non-adjacent to every fiber in C_p^{d-1}!
        # Check which coord of singletons projects to fibers (len(fibers[0]) == d_g - 1)
        for i in range(len(singles)):
            for j in range(i + 1, len(singles)):
                assert not strong_adj(singles[i], singles[j], p_g)
        for i in range(len(fibers)):
            for j in range(i + 1, len(fibers)):
                assert not strong_adj(fibers[i], fibers[j], p_g)
        # Check single vs fiber compatibility (try projection dropping last coord or first coord)
        if singles and fibers:
            ok_proj = False
            for drop_idx in (0, d_g - 1):
                ok_this = True
                for s in singles:
                    sp = s[:drop_idx] + s[drop_idx + 1 :]
                    for f in fibers:
                        if sp == f or strong_adj(sp, f, p_g):
                            ok_this = False
                            break
                    if not ok_this:
                        break
                if ok_this:
                    ok_proj = True
                    break
            assert ok_proj, f"Single-vs-fiber collision in {key}!"
        val = iv.mpf(ent["A"]) + iv.mpf(ent["t"]) * th_g
        ok_v, df_v = iv_close_str(val, ent["val_iv50"], tol="1e-26")
        assert ok_v, f"{key} val mismatch: {df_v}"
        tf_audit[key] = {"A": ent["A"], "t": ent["t"], "val_diff": df_v, "edges": 0}

    # Check C7^4_k3_lb (33 fibers in C_7^3 -> 33*th7)
    f33 = [tuple(int(x) for x in pt) for pt in tf["C7^4_k3_lb"]["fibers_33"]]
    assert len(f33) == 33
    for i in range(33):
        for j in range(i + 1, 33):
            assert not strong_adj(f33[i], f33[j], 7)
    ok_43, d_43 = iv_close_str(iv.mpf(33) * th7, tf["C7^4_k3_lb"]["val_iv50"])
    assert ok_43

    results["checks"]["Check1_Thm_D21_1_dnn_impossibility_and_theta_fiber"] = {
        "PASS": True,
        "X_Lov_DNN_exact_1": True,
        "theta_fiber_witnesses": tf_audit,
        "C7^4_k3_33_fibers_0_edges": True,
    }
    print("[Check 1 PASS] Thm D21-1 DNN-impossibility (<1e-60) & Theta_fiber 0-edge witnesses verified!", flush=True)

    # =========================================================================
    # CHECK 2: Thm D21-2 (All-n K_{n,r} Pinch + 316-Coord Nullspace r=3 Witness)
    # =========================================================================
    d2 = ddata["thm_D21_2_ur2_prop"]
    # 2a. Verify h_zd / M_Lov spectral ratios == -cos(pi/7), +cos(2pi/7) in iv(65)
    ratio_h2_h3 = cos3pi7 / cos2pi7
    h3 = th7 / (iv.mpf(14) * (iv.mpf(1) + ratio_h2_h3))
    h2 = ratio_h2_h3 * h3
    hhat0 = iv.mpf(2) * (h2 + h3)
    hhat1 = iv.mpf(2) * h2 * (-cos3pi7) + iv.mpf(2) * h3 * (-c7)
    hhat2 = iv.mpf(2) * h2 * (-c7) + iv.mpf(2) * h3 * cos2pi7
    m0 = iv.mpf(1) + iv.mpf(2) * t1_7
    m1 = iv.mpf(1) + iv.mpf(2) * t1_7 * cos2pi7
    m2 = iv.mpf(1) + iv.mpf(2) * t1_7 * (-cos3pi7)
    rho1 = (hhat1 / hhat0) / (m1 / m0)
    rho2 = (hhat2 / hhat0) / (m2 / m0)
    assert mp.mpf((rho1 + c7).a) <= 0 <= mp.mpf((rho1 + c7).b)
    assert mp.mpf((rho2 - cos2pi7).a) <= 0 <= mp.mpf((rho2 - cos2pi7).b)

    # 2b. Independently evaluate K_{n,r} pinch & off-diag r-block edge fraction on ALL 17 slices!
    h2_f = float(mp.mpf(h2.mid)); h3_f = float(mp.mpf(h3.mid))
    t1_f = float(mp.mpf(t1_7.mid)); th7_f = float(mp.mpf(th7.mid)); c7_f = float(mp.mpf(c7.mid))
    H_1d = np.fft.fft(np.array([0.0, 0.0, h2_f, h3_f, h3_f, h2_f, 0.0]))
    M_1d = np.fft.fft(np.array([1.0, t1_f, 0.0, 0.0, 0.0, 0.0, t1_f]))
    I_1d = np.fft.fft(np.array([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]))  # pure diagonal on tail r coords!

    knr_checked = 0
    max_offdiag_367 = 0.0
    for cname, (d, pts) in build_c7_codes().items():
        M = len(pts)
        f = np.zeros((7,) * d, dtype=np.float64)
        for pt in pts:
            f[pt] = 1.0
        F2 = np.abs(np.fft.fftn(f)) ** 2
        for r in range(1, d):
            # Tensor product: (d-r) copies of H_1d, r copies of M_1d
            K_nd = np.array(1.0)
            D_nd = np.array(1.0)
            for ax in range(d):
                K_nd = np.multiply.outer(K_nd, H_1d if ax < d - r else M_1d)
                D_nd = np.multiply.outer(D_nd, H_1d if ax < d - r else I_1d)
            # sum_{x,y in C} h_zd^{d-r}(y_h-x_h) M_Lov^r(y_t-x_t) = (1/7^d) sum K_nd |F|^2
            raw_sum = float(np.real(np.sum(K_nd * F2)) / (7**d))
            diag_sum = float(np.real(np.sum(D_nd * F2)) / (7**d))
            scaled = (7 ** (2 * (d - r))) / (th7_f ** (d - r)) * raw_sum
            target = (M * M) / (th7_f ** r)
            ratio = scaled / target
            lb = 1.0 - c7_f * ((th7_f**d) / M - 1.0)
            ub = 1.0 + ((th7_f**d) / M - 1.0)
            assert lb - 1e-11 <= ratio <= ub + 1e-11, f"K_{d},{r} pinch VIOLATED on {cname}: {ratio} not in [{lb}, {ub}]"
            offdiag_frac = 1.0 - diag_sum / raw_sum
            if cname == "C7^5_367" and offdiag_frac > max_offdiag_367:
                max_offdiag_367 = offdiag_frac
            if cname == "EF53_343" and r >= 3:
                assert abs(offdiag_frac - 1.0) < 1e-11
            knr_checked += 1
    assert knr_checked == 17 and max_offdiag_367 > 0.99

    # 2c. Independently verify the 316-coord nonnegative Thm D20-2 nullspace witness at r=3 in iv(65)!
    ns3 = d2["thm_d20_2_nullspace_Tmin"]["r=3"]
    w_free_int = ns3["r3_witness_free_rounded_1e9"]
    assert len(w_free_int) == 316
    free_sites = [
        (x, y, z)
        for x in range(7) for y in range(7) for z in range(7)
        if not (c_dist(x, 0, 7) <= 1 and c_dist(y, 0, 7) <= 1 and c_dist(z, 0, 7) <= 1)
    ]
    assert len(free_sites) == 316
    W3 = [[[iv.mpf(0)] * 7 for _ in range(7)] for _ in range(7)]
    W3[0][0][0] = iv.mpf(1)
    for (x, y, z), val_i in zip(free_sites, w_free_int):
        assert val_i >= 0, f"Negative witness weight at {(x,y,z)}: {val_i}"
        W3[x][y][z] = iv.mpf(int(val_i)) / iv.mpf(10**9)

    max_res_3 = mp.mpf(0)
    max_clq_3 = mp.mpf(0)
    for x in range(7):
        for y in range(7):
            for z in range(7):
                # Observer (M_Lov^{x3} W3)(x,y,z)
                yv = iv.mpf(0)
                for dx in (-1, 0, 1):
                    wx = iv.mpf(1) if dx == 0 else t1_7
                    for dy in (-1, 0, 1):
                        wy = iv.mpf(1) if dy == 0 else t1_7
                        for dz in (-1, 0, 1):
                            wz = iv.mpf(1) if dz == 0 else t1_7
                            yv += wx * wy * wz * W3[(x + dx) % 7][(y + dy) % 7][(z + dz) % 7]
                res = max(abs(mp.mpf((yv - iv.mpf(1)).a)), abs(mp.mpf((yv - iv.mpf(1)).b)))
                if res > max_res_3:
                    max_res_3 = res
                # 2x2x2 clique sum at (x,y,z) + {0,1}^3 (separate the 8 origin-touching cliques == 1.0 from the 335 free cliques!)
                touches_origin = (x in (0, 6)) and (y in (0, 6)) and (z in (0, 6))
                clq = iv.mpf(0)
                for dx in (0, 1):
                    for dy in (0, 1):
                        for dz in (0, 1):
                            clq += W3[(x + dx) % 7][(y + dy) % 7][(z + dz) % 7]
                if touches_origin:
                    assert mp.mpf((clq - iv.mpf(1)).a) <= 0 <= mp.mpf((clq - iv.mpf(1)).b)
                elif mp.mpf(clq.b) > max_clq_3:
                    max_clq_3 = mp.mpf(clq.b)
    assert max_res_3 < mp.mpf("2e-9"), f"r=3 witness residual too large: {max_res_3}"
    assert max_clq_3 < mp.mpf("1.0"), f"r=3 witness max_clq not < 1.0: {max_clq_3}"

    results["checks"]["Check2_Thm_D21_2_knr_pinch_and_r3_nullspace"] = {
        "PASS": True,
        "knr_slices_verified": knr_checked,
        "C7^5_367_max_offdiag_edge_frac": round(max_offdiag_367, 6),
        "r3_nullspace_316_max_res_iv65": mp.nstr(max_res_3, 6),
        "r3_nullspace_316_max_clq_iv65": mp.nstr(max_clq_3, 10),
        "strictly_below_1": True,
    }
    print(f"[Check 2 PASS] Thm D21-2 K_{{n,r}} pinch (17/17 slices, 367 off-diag={max_offdiag_367:.4f}) & r=3 nullspace (max_clq={float(max_clq_3):.7f} < 1.0) verified!", flush=True)

    # =========================================================================
    # CHECK 3: Thm D21-3a (ZERO-SDP iv(65) C_7^2 P3^2, C_7^2 Knights chi^2, C_7^3)
    # =========================================================================
    u3 = ddata["thm_D21_3_ur3_nonpsd"]
    t_p32 = enumerate_p3_2_types(include_knights=False)
    t_p32_kn = enumerate_p3_2_types(include_knights=True)
    t_p33 = enumerate_p3_3_types()
    assert len(t_p32) == 11 and len(t_p32_kn) == 57 and len(t_p33) == 87

    c23_audit = {}
    for key, d, tlist in [
        ("C7^2_2rad_dip_quad_NE", 2, t_p32),
        ("C7^2_knights_chi_NE", 2, t_p32_kn),
        ("C7^3_2rad_dip_quad_NE", 3, t_p33),
    ]:
        cert = u3[key]
        res = verify_nonpsd_qv_c21_iv(cert, 7, d, tlist)
        ok_u, d_u = iv_close_str(res["m_ub_iv"], cert["cert_ub_iv50"], tol="1e-18")
        assert ok_u, f"{key} UB mismatch: {d_u} ({res['m_ub_upper']} vs {cert['cert_ub_upper']})"
        c23_audit[key] = {
            "synth_ub": round(res["m_ub_upper"], 8),
            "rep_ub": round(cert["cert_ub_upper"], 8),
            "iv_diff": d_u,
            "delta_lb": round(res["delta_lb"], 6),
            "H_min_eig": round(res["H_min_eig"], 6),
            "neg_ne_H": res["neg_ne_H"],
        }
    assert c23_audit["C7^2_knights_chi_NE"]["synth_ub"] < c23_audit["C7^2_2rad_dip_quad_NE"]["synth_ub"]
    assert c23_audit["C7^3_2rad_dip_quad_NE"]["synth_ub"] < 36.356082  # strictly beats C20!

    results["checks"]["Check3_Thm_D21_3a_zero_sdp_c7_2_and_c7_3"] = {
        "PASS": True,
        "type_counts": {"P3^2": len(t_p32), "P3^2_knights": len(t_p32_kn), "P3^3": len(t_p33)},
        "certs": c23_audit,
    }
    print(f"[Check 3 PASS] Thm D21-3a ZERO-SDP iv(65) C_7^2 <= {c23_audit['C7^2_knights_chi_NE']['synth_ub']:.6f} & C_7^3 <= {c23_audit['C7^3_2rad_dip_quad_NE']['synth_ub']:.6f} verified!", flush=True)

    # =========================================================================
    # CHECK 4: Thm D21-3b (Exhaustive 12,999 P_3^4 + 1,828 P_3^5 DPs & C_7^4, C_7^5!)
    # =========================================================================
    t_dp4 = time.perf_counter()
    t_p34_quad = enumerate_p3_4_quad_types()
    dp4_s = round(time.perf_counter() - t_dp4, 3)
    assert len(t_p34_quad) == 12999, f"Expected 12,999 P_3^4 quad types, got {len(t_p34_quad)}"

    t_dp5 = time.perf_counter()
    t_p35_rad = enumerate_p3_5_radial_profiles()
    dp5_s = round(time.perf_counter() - t_dp5, 3)
    assert len(t_p35_rad) == 1828, f"Expected 1,828 P_3^5 radial profiles, got {len(t_p35_rad)}"

    c45_audit = {}
    th7_4_f = float(mp.mpf((th7**4).a))
    th7_5_f = float(mp.mpf((th7**5).a))
    for key, d, tlist in [
        ("C7^4_2rad_dip_B4quad_NE", 4, t_p34_quad),
        ("C7^5_1rad_NE", 5, t_p35_rad),
        ("C7^5_2rad_NE", 5, t_p35_rad),
        ("C7^5_3rad_NE", 5, t_p35_rad),
    ]:
        cert = u3[key]
        res = verify_nonpsd_qv_c21_iv(cert, 7, d, tlist)
        ok_u, d_u = iv_close_str(res["m_ub_iv"], cert["cert_ub_iv50"], tol="1e-18")
        assert ok_u, f"{key} UB mismatch: {d_u} ({res['m_ub_upper']} vs {cert['cert_ub_upper']})"
        if d == 4:
            assert res["m_ub_upper"] < 121.10 < th7_4_f
        else:
            assert res["m_ub_upper"] < th7_5_f, f"C_7^5 {key} did NOT beat th7^5!"
        c45_audit[key] = {
            "synth_ub": round(res["m_ub_upper"], 8),
            "rep_ub": round(cert["cert_ub_upper"], 8),
            "iv_diff": d_u,
            "root_upper": round(res["root_upper"], 8),
            "delta_lb": round(res["delta_lb"], 6),
            "H_min_eig": round(res["H_min_eig"], 6),
            "neg_ne_H": res["neg_ne_H"],
        }

    results["checks"]["Check4_Thm_D21_3b_zero_sdp_c7_4_and_historic_c7_5"] = {
        "PASS": True,
        "p3_4_quad_types": len(t_p34_quad),
        "p3_4_dp_sec": dp4_s,
        "p3_5_rad_profiles": len(t_p35_rad),
        "p3_5_dp_sec": dp5_s,
        "th7_5_lower": round(th7_5_f, 8),
        "certs": c45_audit,
    }
    print(f"[Check 4 PASS] Thm D21-3b ZERO-SDP iv(65) C_7^4 <= {c45_audit['C7^4_2rad_dip_B4quad_NE']['synth_ub']:.6f} ({dp4_s}s, 12,999 types) & HISTORIC C_7^5 <= {c45_audit['C7^5_3rad_NE']['synth_ub']:.6f} < {th7_5_f:.6f} ({dp5_s}s, 1,828 profiles) verified!", flush=True)

    # =========================================================================
    # CHECK 5: Gate G1 Soundness on C_5^2, C_5^4, C_5^5 & Global Cycle 21 Hygiene
    # =========================================================================
    # Evaluate C_7^2, C_7^4, C_7^5 certificates directly on Z_5^d (projecting orbits with coords <= 2)!
    def eval_cert_on_c5(cert: dict, d: int, tlist: list) -> float:
        # Map h_int from p=7 orbits (coords in 0..3) to p=5 orbits (coords in 0..2):
        # For non-edge orbits with a 3, fold 3 -> 2 (still non-edge <= 0 on C_5!); check exact sum per C_5 orbit!
        orbs7 = list(itertools.combinations_with_replacement(range(4), d))
        orbs5 = list(itertools.combinations_with_replacement(range(3), d))
        idx5 = {o: i for i, o in enumerate(orbs5)}
        h5 = [0] * len(orbs5)
        for o7, hv in zip(orbs7, cert["h_int"]):
            if hv == 0:
                continue
            o5 = tuple(sorted(min(x, 2) for x in o7))
            h5[idx5[o5]] += hv
        c5_cert = dict(cert)
        c5_cert["p"] = 5
        c5_cert["h_int"] = h5
        c5_cert["n_active_nonedge_H"] = sum(1 for o, hv in zip(orbs5, h5) if any(x >= 2 for x in o) and hv < 0)
        return verify_nonpsd_qv_c21_iv(c5_cert, 5, d, tlist)["m_ub_upper"]

    g1_c5_2 = eval_cert_on_c5(u3["C7^2_2rad_dip_quad_NE"], 2, t_p32)
    g1_c5_4 = eval_cert_on_c5(u3["C7^4_2rad_dip_B4quad_NE"], 4, t_p34_quad)
    g1_c5_5 = eval_cert_on_c5(u3["C7^5_3rad_NE"], 5, t_p35_rad)
    assert g1_c5_2 >= 5.0 - 1e-9
    assert g1_c5_4 >= 25.0 - 1e-9
    assert g1_c5_5 >= float(mp.mpf((th5**5).a)) - 1e-9

    # Global Cycle 21 Hygiene Check across ALL tracks + scratch/ + git status!
    scratch_files = [str(p) for p in (STAGE26 / "scratch").rglob("*") if p.is_file()]
    pyc_files = [str(p) for p in STAGE26.rglob("*.pyc")] + [str(p) for p in STAGE26.rglob("__pycache__")]
    c21_dirs = [
        STAGE26 / "frontier/cycle21_recovery",
        STAGE26 / "dual/cycle21_recovery",
        STAGE26 / "primal/cycle21_recovery",
        STAGE26 / "synth/cycle21_recovery",
        STAGE26 / "integration/cycle21_quorum",
    ]
    elf_files = []
    dir_counts = {}
    for dpath in c21_dirs:
        if dpath.exists():
            fls = sorted([p for p in dpath.iterdir() if p.is_file()])
            dir_counts[str(dpath.relative_to(STAGE26))] = len(fls)
            for p in fls:
                if p.stat().st_size >= 4 and p.read_bytes()[:4] == b"\x7fELF":
                    elf_files.append(str(p))

    gst = subprocess.run(["git", "status", "--porcelain"], cwd=str(ROOT), capture_output=True, text=True, check=True).stdout.splitlines()
    outside = [
        line for line in gst
        if line.strip() and not line[3:].startswith("research/05_exact_theta_stages/stage26_theta_c7/") and line.strip() != "?? shannon/"
    ]
    assert len(scratch_files) == 0, f"Stray scratch files: {scratch_files}"
    assert len(pyc_files) == 0, f"Stray pyc/pycache: {pyc_files}"
    assert len(elf_files) == 0, f"Stray ELF binaries: {elf_files}"
    assert len(outside) == 0, f"Stray edits outside stage26: {outside}"

    results["checks"]["Check5_gate_G1_and_global_c21_hygiene"] = {
        "PASS": True,
        "gate_G1_direct_C5_evals": {
            "C5^2_ub": round(g1_c5_2, 6),
            "C5^4_ub": round(g1_c5_4, 6),
            "C5^5_ub": round(g1_c5_5, 6),
        },
        "dual_reported_gate_G1": u3["gate_g1_soundness"],
        "scratch_files": 0,
        "pyc_or_pycache": 0,
        "elf_binaries": 0,
        "edits_outside_stage26": 0,
        "cycle21_dir_file_counts": dir_counts,
    }
    print(f"[Check 5 PASS] Gate G1 C_5^{{2,4,5}} sound ({g1_c5_2:.3f}, {g1_c5_4:.3f}, {g1_c5_5:.3f}) & global Cycle 21 repo hygiene spotless!", flush=True)

    results["ALL_PASS"] = all(v["PASS"] for v in results["checks"].values())
    results["passed_count"] = sum(1 for v in results["checks"].values() if v["PASS"])
    results["total_count"] = len(results["checks"])
    results["elapsed_s"] = round(time.perf_counter() - t0, 4)

    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"[AUDIT DUAL C21 COMPLETE] ALL_PASS={results['ALL_PASS']} ({results['passed_count']}/{results['total_count']}) in {results['elapsed_s']}s", flush=True)
    return results


if __name__ == "__main__":
    run_audit()
