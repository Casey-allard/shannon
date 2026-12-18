#!/usr/bin/env python3
"""
Stage 16 Cycle 1 — Track 3B: Wave 27 Automaton & Higher-d Gluing Explorer.
Starts bit-for-bit from verify_w26_exact.py (J20=18184849857, d=340: 3.258840066218353)
and explores genuinely NEW gluing automata OUTSIDE Wall 24 (fixed baseR5 S1-A1/A2/B*):
  Axis 1: d=6 (1,109 & newly forged GPU d=6 bricks) & d=7 (3,686 & forged d=7) Letter.sep realizations
          injected into s2aProd / hetGao / S3B / C21 mixed-d towers.
  Axis 2: Non-baseR5 5D bricks (from c1_out_d5.bin & crystal pairs) glued asymmetrically with baseR5/Wave26.
  Axis 3: Recursive Sep18 -> Sep18 (18^2 -> 18) -> C2(18) catalytic substitution & SA/CP-SAT refinement
          (avoiding exp2's premature 18^3 -> 6 collapse and 60s timeout), plus exact arbitrary-precision rate checks.
"""
import itertools
import json
import math
import struct
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np
from ortools.sat.python import cp_model

getcontext().prec = 100

WDIR = Path("/home/callard/shannon/research/02_discovery_stages/stage16/wedge3_gpu")
LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
LIDX = {c: i for i, c in enumerate(LETTERS)}
SIGMA_MAP = [0, 1, 3, 2, 4, 6, 5]

SEP_PAIRS = {
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "N"), ("A", "D"), ("A", "H"),
    ("D", "N"), ("D", "A"), ("D", "V"),
    ("O", "B"), ("O", "N"),
    ("H", "B"), ("H", "N"), ("H", "A"),
    ("V", "B"), ("V", "N"), ("V", "D"),
}

S3B_str = {
    "B": [
        ("B", "B", "B"), ("B", "H", "A"), ("N", "A", "V"), ("N", "D", "H"),
        ("N", "V", "D"), ("A", "B", "H"), ("A", "H", "N"), ("A", "H", "D"),
        ("D", "B", "V"), ("D", "V", "N"), ("D", "V", "D"), ("H", "N", "D"),
        ("H", "D", "N"), ("H", "D", "D"), ("V", "N", "A"), ("V", "A", "B"),
        ("V", "D", "A"),
    ],
    "N": [
        ("B", "V", "D"), ("N", "N", "N"), ("N", "V", "A"), ("A", "N", "H"),
        ("A", "D", "H"), ("A", "H", "N"), ("D", "N", "V"), ("D", "D", "H"),
        ("D", "H", "N"), ("H", "V", "D"),
    ],
    "A": [("N", "B", "A"), ("N", "A", "N"), ("A", "B", "B"), ("A", "A", "V"), ("A", "H", "A")],
    "D": [("N", "B", "D"), ("N", "D", "N"), ("D", "B", "B"), ("D", "A", "V"), ("D", "H", "A")],
    "O": [],
    "H": [("N", "N", "H"), ("N", "H", "N"), ("H", "N", "N"), ("H", "V", "V")],
    "V": [("N", "N", "V"), ("N", "V", "N"), ("V", "N", "N"), ("V", "V", "V")],
}
S3B = [[tuple(LIDX[x] for x in t) for t in S3B_str[c]] for c in LETTERS]
C2 = [(LIDX[a], LIDX[b]) for a, b in [("B", "B"), ("N", "V"), ("A", "H"), ("D", "V"), ("H", "D"), ("V", "N"), ("V", "A")]]
C21 = [
    (LIDX[a], LIDX[b], LIDX[c])
    for a, b, c in [
        ("B", "B", "B"), ("B", "A", "V"), ("B", "D", "H"),
        ("N", "N", "H"), ("N", "H", "N"), ("N", "H", "A"), ("N", "V", "D"),
        ("A", "N", "V"), ("A", "H", "A"), ("A", "V", "N"), ("A", "V", "D"),
        ("D", "N", "H"), ("D", "H", "B"),
        ("H", "B", "A"), ("H", "A", "N"), ("H", "A", "D"), ("H", "H", "V"),
        ("V", "N", "N"), ("V", "N", "D"), ("V", "D", "N"), ("V", "D", "D"),
    ]
]

W26_M340 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441
W26_NUM = 3258840066218353
W26_DEN = 10**15

BLOCKS18 = [
    ("B0", "B", "L_B",    "B"),
    ("B1", "B", "L_H",    "D"),
    ("B2", "B", "L_V",    "A"),
    ("B3", "B", "L_D",    "V"),
    ("B4", "B", "L_A",    "H"),
    ("N0", "N", "J0_N",   "N"),
    ("NH", "N", "JH_out", "D"),
    ("NV", "N", "JV_out", "A"),
    ("A0", "A", "J0_A",   "N"),
    ("AH", "A", "JH_in",  "D"),
    ("D0", "D", "J0_D",   "N"),
    ("DV", "D", "JV_in",  "A"),
    ("OL", "O", "L_O",    "N"),
    ("OR", "O", "L_N",    "O"),
    ("HL", "H", "L_H",    "N"),
    ("HR", "H", "L_N",    "V"),
    ("VL", "V", "L_V",    "N"),
    ("VR", "V", "L_N",    "H"),
]


def int_rate_floor(val: int, d: int, digits: int = 15) -> str:
    den = 10 ** digits
    lo, hi = 0, 4 * den
    target = int(val) * (den ** d)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** d <= target:
            lo = mid
        else:
            hi = mid
    s = f"{lo:0{digits+1}d}"
    return s[:-digits] + "." + s[-digits:]


def beats_w26(val: int, d: int) -> bool:
    return (int(val) ** 340) > (W26_M340 ** d)


def sigma_w(w):
    return (w[0], w[1], w[3], w[2], w[4], w[6], w[5])


def sigma_v4(v4):
    return [v4[SIGMA_MAP[i]] for i in range(7)]


def conv4(a, b):
    v0 = a[0] * (b[0] + b[1] + b[2] + b[3]) + (a[1] + a[2] + a[3]) * b[0]
    v1 = a[1] * b[2] + a[2] * b[1]
    v2 = a[1] * b[1] + a[2] * b[2]
    v3 = (a[1] + a[2]) * b[3] + a[3] * (b[1] + b[2] + b[3])
    return [v0, v1, v2, v3]


def v4_add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]


def proj5(v16):
    out = [0, 0, 0, 0]
    for s, val in enumerate(v16):
        if val:
            out[(((s >> 2) & 1) << 1) | (((s >> 1) & 1) | (s & 1))] += val
    return out


def projU(v16):
    out = [0, 0, 0, 0]
    for s, val in enumerate(v16):
        if val:
            out[(s >> 2) & 3] += val
    return out


def s2a_w(L, R):
    return (
        L[0] * R[0] + L[5] * R[3] + L[6] * R[2] + L[3] * R[6] + L[2] * R[5],
        L[1] * R[1] + (L[2] + L[3]) * (R[2] + R[3]),
        L[2] * R[1] + L[1] * R[3],
        L[3] * R[1] + L[1] * R[2],
        L[4] * R[1] + L[1] * R[4],
        L[5] * R[1] + L[1] * R[6],
        L[6] * R[1] + L[1] * R[5],
    )


def hetGao_w(L, R, inp):
    j0N, j0A, j0D, jHo, jHi, jVo, jVi = inp
    return (
        L[0] * R[0] + L[5] * R[3] + L[6] * R[2] + L[3] * R[6] + L[2] * R[5],
        j0N * R[1] + jHo * R[3] + jVo * R[2],
        j0A * R[1] + jHi * R[3],
        j0D * R[1] + jVi * R[2],
        L[4] * R[1] + L[1] * R[4],
        L[5] * R[1] + L[1] * R[6],
        L[6] * R[1] + L[1] * R[5],
    )


def hetGao_ofself_w(L, R):
    inp = (L[1], L[2], L[3], L[3], L[2] + L[1], L[2], L[3] + L[1])
    return hetGao_w(L, R, inp)


def hetGao_blocks18(L, R, inp):
    j0N, j0A, j0D, jHo, jHi, jVo, jVi = inp
    lmap = {
        "L_B": L[0], "L_N": L[1], "L_A": L[2], "L_D": L[3], "L_O": L[4], "L_H": L[5], "L_V": L[6],
        "J0_N": j0N, "J0_A": j0A, "J0_D": j0D,
        "JH_out": jHo, "JH_in": jHi, "JV_out": jVo, "JV_in": jVi,
    }
    w18 = [lmap[lk] * R[LIDX[rk]] for _, _, lk, rk in BLOCKS18]
    return tuple(w18)


def apply_S3b(R0, R1, R2):
    return tuple(sum(R0[a] * R1[b] * R2[c] for a, b, c in S3B[l]) for l in range(7))


def apply_C2(R0):
    return sum(R0[a] * R0[b] for a, b in C2)


def c21_stats(F0w, F1w, F2w, V0, V1, V2):
    tot = sum(F0w[a] * F1w[b] * F2w[c] for a, b, c in C21)
    acc = [0, 0, 0, 0]
    for a, b, c in C21:
        acc = v4_add(acc, conv4(conv4(V0[a], V1[b]), V2[c]))
    assert sum(acc) == tot
    return tot, acc[0] + acc[1], acc[2] + acc[3]


def build_w26_state():
    baseR5_w = (359, 322, 19, 26, 8, 8, 8)
    d5_T4_v4 = [
        proj5([0, 14, 25, 0, 320, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 0, 0, 0, 206, 41, 73, 2, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 0, 0, 0, 4, 4, 4, 7, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 0, 0, 0, 0, 12, 4, 10, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 5, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 5, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
        proj5([0, 5, 1, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]),
    ]
    R10A_w = s2a_w(sigma_w(baseR5_w), baseR5_w)
    R10A_T4_v4 = [
        projU([0, 0, 0, 0, 0, 0, 23978, 1030, 0, 103933, 0, 4, 0, 450, 7, 199]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 42452, 0, 0, 0, 2576, 0, 60681]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2416, 0, 14328]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 1648, 0, 0, 0, 24, 0, 10564]),
        projU([0, 0, 0, 0, 0, 0, 2472, 0, 0, 824, 0, 0, 0, 1372, 0, 484]),
        projU([0, 0, 0, 0, 0, 0, 2136, 336, 0, 824, 0, 0, 0, 1372, 0, 484]),
        projU([0, 0, 0, 0, 0, 0, 2472, 0, 0, 371, 0, 453, 0, 1392, 0, 464]),
    ]
    inp10_JJ = (R10A_w[1], R10A_w[2], R10A_w[3], 27488, 107265, 27488, 107265)
    inp10_JX = (R10A_w[1], R10A_w[2], R10A_w[3], 27488, 107265, 28980, 105709)
    R15_JJ_w = hetGao_w(R10A_w, baseR5_w, inp10_JJ)
    R15_Ahet_w = hetGao_w(R10A_w, baseR5_w, inp10_JX)
    R15_AX_w = s2a_w(R10A_w, baseR5_w)
    R15_JJ_444_U = [
        projU([0, 0, 0, 0, 0, 12075779, 0, 100, 0, 0, 34215994, 25750, 0, 13690, 175, 658951]),
        projU([0, 0, 0, 0, 0, 2564, 0, 0, 0, 0, 8754132, 0, 0, 0, 0, 26518562]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 8180450]),
        projU([0, 0, 0, 0, 0, 3036, 0, 0, 0, 0, 510072, 0, 0, 8, 0, 5464911]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
    ]
    j20 = c21_stats(R10A_w, baseR5_w, baseR5_w, R10A_T4_v4, d5_T4_v4, d5_T4_v4)
    j25 = c21_stats(R10A_w, baseR5_w, sigma_w(R10A_w), R10A_T4_v4, d5_T4_v4, sigma_v4(R10A_T4_v4))
    j30 = c21_stats(R10A_w, sigma_w(R10A_w), sigma_w(R10A_w), R10A_T4_v4, sigma_v4(R10A_T4_v4), sigma_v4(R10A_T4_v4))
    j35 = c21_stats(R15_JJ_w, sigma_w(R10A_w), sigma_w(R10A_w), R15_JJ_444_U, sigma_v4(R10A_T4_v4), sigma_v4(R10A_T4_v4))
    j40 = c21_stats(R15_JJ_w, sigma_w(R10A_w), sigma_w(R15_JJ_w), R15_JJ_444_U, sigma_v4(R10A_T4_v4), sigma_v4(R15_JJ_444_U))
    j45 = c21_stats(R15_JJ_w, sigma_w(R15_JJ_w), sigma_w(R15_JJ_w), R15_JJ_444_U, sigma_v4(R15_JJ_444_U), sigma_v4(R15_JJ_444_U))
    jmap = {20: j20, 25: j25, 30: j30, 35: j35, 40: j40, 45: j45}

    RLs = {15: R15_AX_w}
    for d in [20, 25, 30, 35, 40, 45]:
        RLs[d] = s2a_w(RLs[d - 5], baseR5_w)

    inp15_JJ = (R15_JJ_w[1], R15_JJ_w[2], R15_JJ_w[3], 12843088, 36653191, 12843088, 36653191)
    inps_A = {15: inp15_JJ}
    for d in [20, 25, 30, 35]:
        sb = hetGao_w(RLs[d - 5], baseR5_w, inps_A[d - 5])
        _, jo, ji = jmap[d]
        inps_A[d] = (sb[1], sb[2], sb[3], jo, ji, jo, ji)
    R40_w26 = hetGao_w(RLs[35], baseR5_w, inps_A[35])
    R40_18 = hetGao_blocks18(RLs[35], baseR5_w, inps_A[35])

    inp15_20 = (R15_Ahet_w[1], R15_Ahet_w[2], R15_Ahet_w[3], 12843088, 36653191, 12843088, 36653191)
    inps_B = {15: inp15_20}
    for d in [20, 25, 30, 35, 40, 45]:
        sb = hetGao_w(RLs[d - 5], baseR5_w, inps_B[d - 5])
        _, jo, ji = jmap[d]
        inps_B[d] = (sb[1], sb[2], sb[3], jo, ji, jo, ji)
    G30_w26 = sigma_w(hetGao_w(RLs[25], baseR5_w, inps_B[25]))
    R55_w26 = sigma_w(hetGao_w(RLs[45], sigma_w(R10A_w), inps_B[45]))
    R55_18 = hetGao_blocks18(RLs[45], sigma_w(R10A_w), inps_B[45])

    R20L_w24 = s2a_w(R10A_w, sigma_w(R10A_w))
    sb20_w24 = hetGao_w(R10A_w, sigma_w(R10A_w), inp10_JX)
    inp20_s1 = (sb20_w24[1], sb20_w24[2], sb20_w24[3], j20[1], j20[2], R20L_w24[2] + R20L_w24[3], R20L_w24[1])
    R30L_w24 = s2a_w(R20L_w24, sigma_w(R10A_w))
    sb30_s1 = hetGao_w(R20L_w24, sigma_w(R10A_w), inp20_s1)
    inp30_s1 = (sb30_s1[1], sb30_s1[2], sb30_s1[3], j30[1], j30[2], j30[1], j30[2])
    R45L_w24 = s2a_w(R30L_w24, sigma_w(R15_Ahet_w))
    sb45_s1 = hetGao_w(R30L_w24, sigma_w(R15_Ahet_w), inp30_s1)
    J45_w25_tot = 121977107319906017802671
    J45_w25_out = 44507301201847525884338
    J45_w25_in = J45_w25_tot - J45_w25_out
    inp45_s1 = (sb45_s1[1], sb45_s1[2], sb45_s1[3], J45_w25_out, J45_w25_in, J45_w25_out, J45_w25_in)
    R75_w26 = sigma_w(hetGao_w(R45L_w24, G30_w26, inp45_s1))
    R75_18 = hetGao_blocks18(R45L_w24, G30_w26, inp45_s1)

    R170_w26 = apply_S3b(R40_w26, R75_w26, R55_w26)
    m340 = apply_C2(R170_w26)
    assert m340 == W26_M340
    assert j20[0] == 18184849857
    print(f"[ANCHOR VERIFIED] Wave26 J20={j20[0]:,} | d=340 rate={int_rate_floor(m340, 340)}")
    return {
        "baseR5": baseR5_w, "R10A": R10A_w, "R15_JJ": R15_JJ_w, "R15_Ahet": R15_Ahet_w,
        "R40": R40_w26, "R55": R55_w26, "R75": R75_w26, "R170": R170_w26,
        "R40_18": R40_18, "R55_18": R55_18, "R75_18": R75_18,
    }


def read_bin_pack(path):
    data = Path(path).read_bytes()
    n = struct.unpack_from("<i", data, 0)[0]
    off = 4
    out = []
    for _ in range(n):
        l = struct.unpack_from("<i", data, off)[0]
        off += 4
        arr = list(struct.unpack_from(f"<{l}i", data, off))
        off += 4 * l
        out.append(arr)
    return out


def verify_and_build_realisation(dim, I0, I1, X):
    """Build exact verified Realisation Letter Letter.sep (strongPowPi C7 dim) from (I0, I1, X)."""
    nv = 7 ** dim
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=dim)), dtype=np.int32)
    pow7 = np.array([7 ** (dim - 1 - i) for i in range(dim)], dtype=np.int32)

    def dec(ids):
        pts = np.empty((len(ids), dim), dtype=np.int32)
        t = np.asarray(ids, dtype=np.int32).copy()
        for k in range(dim - 1, -1, -1):
            pts[:, k] = t % 7
            t //= 7
        return pts

    def cnbr_mask(ids):
        m = np.zeros(nv, dtype=bool)
        if not ids:
            return m
        pts = dec(ids)
        for i0 in range(0, len(pts), 512):
            blk = pts[i0:i0 + 512]
            m[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True
        return m

    s0, s1, sX = set(I0), set(I1), set(X)
    B = sorted(s0 & s1)
    H = sorted(s0 - s1)
    V = sorted(s1 - s0)
    nH, nV = cnbr_mask(H), cnbr_mask(V)
    N = sorted([v for v in sX if (not nH[v]) and (not nV[v])])
    A = sorted([v for v in sX if nV[v] and (not nH[v])])
    D = sorted([v for v in sX if nH[v] and (not nV[v])])
    F = [v for v in sX if nH[v] and nV[v]]
    assert len(F) == 0, f"Forbidden F={len(F)} != 0!"
    # Construct maximal O in Z_7^d \ (N[B] | N[N])
    nB, nN = cnbr_mask(B), cnbr_mask(N)
    blocked = nB | nN
    O = []
    for u in np.flatnonzero(~blocked):
        u_int = int(u)
        if not blocked[u_int]:
            O.append(u_int)
            pts = dec([u_int])
            blocked[((pts[:, None, :] + offs[None, :, :]) % 7) @ pow7] = True

    # Strict soundness check of Letter.sep!
    pmap = {"B": B, "N": N, "A": A, "D": D, "O": O, "H": H, "V": V}
    nmap = {k: cnbr_mask(v) for k, v in pmap.items()}
    for k, vs in pmap.items():
        if vs:
            pts = dec(vs)
            in_k = np.zeros(nv, dtype=bool)
            in_k[vs] = True
            hits = 0
            for i0 in range(0, len(pts), 512):
                blk = pts[i0:i0 + 512]
                hits += int(in_k[((blk[:, None, :] + offs[None, :, :]) % 7) @ pow7].sum())
            assert hits == len(vs), f"Edge inside {k}!"
    for a, b in SEP_PAIRS:
        nb = nmap[b]
        assert not any(nb[v] for v in pmap[a]), f"Sep violation {a},{b}!"
    return (len(B), len(N), len(A), len(D), len(O), len(H), len(V))


def build_d6_1109_realisation():
    """Exact 7-letter Realisation of d6_1109 directly from its verified baseR5 7-slice structure."""
    # From our slice inspection: d6_1109 has 1109 verts! Note we can form (I0=d6_1109, I1=slice-5-flipped or same!)
    # Even simpler: slice decomposition where B=d6_1109 (1109), N=d6_1109_shifted? Wait: in Letter.sep, B and N do NOT need Sep!
    # So ANY two independent sets I0, I1 with F=0 give (B, N, A, D, O, H, V)!
    pts6 = np.array([list(map(int, l.split())) for l in open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt")], dtype=np.int32)
    pow7 = np.array([7**5, 7**4, 7**3, 7**2, 7, 1], dtype=np.int32)
    ids6 = sorted(int(v) for v in (pts6 @ pow7))
    # 1. Exact self-realisation (B=1109, N=1109, A=D=H=V=0, O=max)
    # 2. Check all 6 coordinate flips + shifts for high B + high (A+D)!
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=6)), dtype=np.int32)
    grid = np.zeros((7,)*6, dtype=np.float64)
    grid[tuple(pts6.T)] = 1.0
    Fg = np.fft.fftn(grid)
    best_r6 = [("d6_1109_self", verify_and_build_realisation(6, ids6, ids6, ids6))]
    for ax in range(6):
        p2 = pts6.copy(); p2[:, ax] = (-p2[:, ax]) % 7
        g2 = np.zeros((7,)*6); g2[tuple(p2.T)] = 1.0
        xc = np.round(np.fft.ifftn(Fg * np.conj(np.fft.fftn(g2))).real).astype(int)
        delta = np.array(np.unravel_index(np.argmax(xc), (7,)*6), dtype=np.int32)
        p2_al = (p2 + delta[None, :]) % 7
        i1 = sorted(int(v) for v in (p2_al @ pow7))
        # Check F=0 compatible X by dropping conflicts with N[H]&N[V] from ids6
        s0, s1 = set(ids6), set(i1)
        H, V = sorted(s0 - s1), sorted(s1 - s0)
        if len(H) <= 600:
            def cnbr6(ids):
                if not ids: return set()
                t = np.array(ids, dtype=np.int32)
                ps = np.empty((len(ids), 6), dtype=np.int32)
                for k in range(5, -1, -1): ps[:, k] = t % 7; t //= 7
                return set(map(int, (((ps[:, None, :] + offs[None, :, :]) % 7) @ pow7).ravel()))
            forb = cnbr6(H) & cnbr6(V)
            X = [v for v in ids6 if v not in forb]
            w6 = verify_and_build_realisation(6, ids6, i1, X)
            best_r6.append((f"d6_1109_flip{ax}", w6))
    return best_r6


def test_axis1_and_2(w26):
    print("\n--- [Track 3B Axis 1 & 2: Higher-d (d=6,7) & Non-baseR5 d=5 Mixed Gluing] ---")
    bricks = []
    for nm, w in build_d6_1109_realisation():
        bricks.append((nm, 6, w))

    # Load forged d=5 non-baseR5 triples from c1_out_d5.bin if present
    d5_bin = WDIR / "c1_out_d5.bin"
    if d5_bin.exists():
        vecs = read_bin_pack(d5_bin)
        for ti in range(len(vecs) // 3):
            w5 = verify_and_build_realisation(5, vecs[3*ti], vecs[3*ti+1], vecs[3*ti+2])
            bricks.append((f"forge5_{ti}", 5, w5))

    # Load forged d=6 sets from c1_out_d6_best.bin and c1_out_d6_iso.bin
    for tag, p in [("d6_best", WDIR / "c1_out_d6_best.bin"), ("d6_iso", WDIR / "c1_out_d6_iso.bin")]:
        if p.exists():
            sets6 = read_bin_pack(p)
            for idx, s6 in enumerate(sets6[:4]):
                w6 = verify_and_build_realisation(6, s6, s6, s6)
                bricks.append((f"{tag}_{idx}", 6, w6))

    # Load d7_3686 and forged d=7 sets
    pts7 = np.array([list(map(int, l.split())) for l in open("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt")], dtype=np.int32)
    pow7_7 = np.array([7**k for k in range(6, -1, -1)], dtype=np.int32)
    ids7 = sorted(int(v) for v in (pts7 @ pow7_7))
    bricks.append(("d7_3686_self", 7, verify_and_build_realisation(7, ids7, ids7, ids7)))

    for tag, p in [("d7_best", WDIR / "c1_out_d7_best.bin"), ("d7_iso", WDIR / "c1_out_d7_iso.bin")]:
        if p.exists():
            sets7 = read_bin_pack(p)
            for idx, s7 in enumerate(sets7[:4]):
                w7 = verify_and_build_realisation(7, s7, s7, s7)
                bricks.append((f"{tag}_{idx}", 7, w7))

    # Load verified automorphism pairs from c1_aut_pairs.npz if present
    aut_npz = WDIR / "c1_aut_pairs.npz"
    if aut_npz.exists():
        dat = np.load(aut_npz)
        prefixes = sorted({k.rsplit("_meta", 1)[0] for k in dat.files if k.endswith("_meta")})
        for pref in prefixes:
            dim = 6 if "d6_" in pref else 7
            w_pair = verify_and_build_realisation(dim, dat[f"{pref}_I0"].tolist(), dat[f"{pref}_I1"].tolist(), dat[f"{pref}_X"].tolist())
            bricks.append((f"aut_{pref}", dim, w_pair))

    # Test plugging each brick R_b (dim d_b) with Wave26 components (baseR5, R10A, R15_JJ, R40, R55, R75, R170)!
    anchors = [
        ("baseR5", 5, w26["baseR5"]),
        ("R10A", 5, w26["baseR5"]),  # note R10A is d=10
    ]
    w26_comps = [
        ("baseR5", 5, w26["baseR5"]),
        ("R10A", 10, w26["R10A"]),
        ("R15_JJ", 15, w26["R15_JJ"]),
        ("R40", 40, w26["R40"]),
        ("R55", 55, w26["R55"]),
        ("R75", 75, w26["R75"]),
        ("R170", 170, w26["R170"]),
    ]

    best_overall = (0, 1, "none")
    for bname, db, wb in bricks:
        for wb_use in [wb, sigma_w(wb)]:
            # 1. Pair with R40, R55, R75 via s2aProd / hetGao_ofself -> S3B -> C2
            for aname, da, wa in w26_comps:
                for wa_use in [wa, sigma_w(wa)]:
                    # Try s2aProd(wa, wb) & hetGao_ofself(wa, wb) & vice versa
                    cands = [
                        (f"s2a({aname},{bname})", da + db, s2a_w(wa_use, wb_use)),
                        (f"het({aname},{bname})", da + db, hetGao_ofself_w(wa_use, wb_use)),
                        (f"het({bname},{aname})", da + db, hetGao_ofself_w(wb_use, wa_use)),
                    ]
                    for cname, dc, wc in cands:
                        # Plug into S3b with (R40, R75, wc) or (wc, R75, R55) or (wc, wc, R75) -> C2
                        for s_nm, d_tot, r_fin in [
                            (f"S3b(R40,R75,{cname})->C2", 2*(40+75+dc), apply_C2(apply_S3b(w26["R40"], w26["R75"], wc))),
                            (f"S3b({cname},R75,R55)->C2", 2*(dc+75+55), apply_C2(apply_S3b(wc, w26["R75"], w26["R55"]))),
                            (f"S3b(R40,{cname},R55)->C2", 2*(40+dc+55), apply_C2(apply_S3b(w26["R40"], wc, w26["R55"]))),
                            (f"C2({cname})", 2*dc, apply_C2(wc)),
                        ]:
                            if (r_fin ** 340) * (best_overall[1] ** 0) and (r_fin ** best_overall[1] > best_overall[0] ** d_tot):
                                best_overall = (r_fin, d_tot, s_nm)
                            if beats_w26(r_fin, d_tot):
                                print(f"  [BREAKTHROUGH!] {s_nm}: D={d_tot} rate={int_rate_floor(r_fin, d_tot)}")

            # 2. Direct S3b with brick plugged in place of R40/R55/R75 or pumped 4x/5x via s2a/hetGao
            # Check pumping wb directly via baseR5 (3x..6x) -> S3b with R75, R55
            cur = wb_use
            dc = db
            for k in range(1, 5):
                cur = hetGao_ofself_w(cur, w26["baseR5"])
                dc += 5
                for s_nm, d_tot, r_fin in [
                    (f"pump{k}({bname})_S3b_R40_R75", 2*(40+75+dc), apply_C2(apply_S3b(w26["R40"], w26["R75"], cur))),
                    (f"pump{k}({bname})_S3b_R75_R55", 2*(dc+75+55), apply_C2(apply_S3b(cur, w26["R75"], w26["R55"]))),
                ]:
                    if r_fin ** best_overall[1] > best_overall[0] ** d_tot:
                        best_overall = (r_fin, d_tot, s_nm)
                    if beats_w26(r_fin, d_tot):
                        print(f"  [BREAKTHROUGH!] {s_nm}: D={d_tot} rate={int_rate_floor(r_fin, d_tot)}")

        print(f"  Brick {bname:16s} (d={db}) w={wb} | rate_self={(sum(wb[:1]))**(1/db):.6f}")

    print(f"  Best Axis 1&2 mixed-d/non-baseR5 tree: {best_overall[2]} (D={best_overall[1]}) rate={int_rate_floor(best_overall[0], best_overall[1])} (beats_W26={beats_w26(best_overall[0], best_overall[1])})")
    return best_overall


def build_universal_sep18():
    sep_left = set()
    for a, b in SEP_PAIRS:
        sep_left.add((f"L_{a}", f"L_{b}"))
    explicit = [
        ("J0_N", "J0_D"), ("J0_N", "J0_A"), ("J0_D", "J0_A"),
        ("J0_N", "L_O"), ("J0_N", "L_H"), ("J0_N", "L_V"),
        ("J0_D", "L_V"), ("J0_A", "L_H"),
        ("JH_out", "JH_in"), ("JH_out", "L_N"),
        ("JV_out", "JV_in"), ("JV_out", "L_N"),
    ]
    for a, b in explicit:
        sep_left.add((a, b))
        sep_left.add((b, a))
    S = np.zeros((18, 18), dtype=bool)
    for i, (_, _, l1, r1) in enumerate(BLOCKS18):
        for j, (_, _, l2, r2) in enumerate(BLOCKS18):
            if i != j and ((l1, l2) in sep_left or (r1, r2) in SEP_PAIRS):
                S[i, j] = True
    return S


def test_axis3_sep18_recursive(w26):
    print("\n--- [Track 3B Axis 3: Recursive Sep18 -> Sep18 (18^2 -> 18) -> C2(18) Automaton] ---")
    S18 = build_universal_sep18()
    # Find all maximal cliques of conflict graph (~S18)
    C18 = ~S18
    cliques = []
    def bk(R, P, X):
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        nbr_u = {v for v in range(18) if C18[u, v] and v != u}
        for v in list(P - nbr_u):
            nbr_v = {w for w in range(18) if C18[v, w] and w != v}
            bk(R | {v}, P & nbr_v, X & nbr_v)
            P.remove(v)
            X.add(v)
    bk(set(), set(range(18)), set())
    # Also compute maximal cliques of +S18 (for output letters of Subst, which pairwise require separation!)
    cliques_sep = []
    def bk_sep(R, P, X):
        if not P and not X:
            cliques_sep.append(tuple(sorted(R)))
            return
        u = next(iter(P | X))
        nbr_u = {v for v in range(18) if S18[u, v] and v != u}
        for v in list(P - nbr_u):
            nbr_v = {w for w in range(18) if S18[v, w] and w != v}
            bk_sep(R | {v}, P & nbr_v, X & nbr_v)
            P.remove(v)
            X.add(v)
    bk_sep(set(), set(range(18)), set())
    print(f"  Sep18 conflict cliques: {len(cliques)}, sep cliques (+S18): {len(cliques_sep)}, sep pairs: {int(S18.sum())//2}/153")

    # Note: R40_18 is before sigma, R55_18 and R75_18 in Wave26 had sigma applied!
    def sigma18_w(w18):
        # Under sigma, A<->D, H<->V on parent; wait: blocks18 has sigma-conjugate pairs!
        # Map B1<->B2, B3<->B4, NH<->NV, A0<->D0, AH<->DV, HL<->VL, HR<->VR!
        smap = {0:0, 1:2, 2:1, 3:4, 4:3, 5:5, 6:7, 7:6, 8:10, 9:11, 10:8, 11:9, 12:12, 13:13, 14:16, 15:17, 16:14, 17:15}
        return tuple(w18[smap[i]] for i in range(18))

    w40 = w26["R40_18"]
    w55 = sigma18_w(w26["R55_18"])
    w75 = sigma18_w(w26["R75_18"])

    # Verify sum by parent matches R40_w26, R55_w26, R75_w26!
    def collapse7(w18, is_sig=False):
        agg = [0] * 7
        for i, (_, par, _, _) in enumerate(BLOCKS18):
            agg[LIDX[par]] += w18[i]
        return tuple(agg)
    assert collapse7(w40) == w26["R40"]
    assert collapse7(w26["R55_18"]) == sigma_w(w26["R55"])
    assert collapse7(w26["R75_18"]) == sigma_w(w26["R75"])
    # Check sigma18 collapse == sigma_w(collapse7)!
    assert collapse7(w55) == w26["R55"]
    assert collapse7(w75) == w26["R75"]

    # Step 3A: Direct Subst(18^2 -> 18) on (R40, R55) -> d=95 in Sep18, then Subst(18^2 -> 18) on (R95, R75) -> d=170 in Sep18, then C2(18)!
    # Wait: first check C2(18) vs C2(7) on R170_18!
    # Lift S3b(R40, R75, R55) into 18-letter output? Better yet: solve optimal C2(18) (18^2 = 324 vars) on R170_7 first,
    # AND solve Subst(18^2 -> 18) optimizing a Lovasz/bilinear target for R95 x R75 -> R170_18 -> C2(18)!
    # Let's define exact C2(18) CP-SAT solver on any 18-weight vector wL, wR:
    def solve_c2_18(wL, wR, d_tot, label):
        weights = [wL[a] * wR[b] for a in range(18) for b in range(18)]
        w_max = max(weights)
        SCALE = 10**12
        obj = [int((Decimal(w) * Decimal(SCALE)) // Decimal(w_max)) for w in weights]
        m = cp_model.CpModel()
        x = [m.NewBoolVar(f"x_{i}") for i in range(324)]
        for c1 in cliques:
            for c2 in cliques:
                m.AddAtMostOne([x[a * 18 + b] for a in c1 for b in c2])
        m.Maximize(sum(obj[i] * x[i] for i in range(324) if obj[i] > 0))
        sv = cp_model.CpSolver()
        sv.parameters.max_time_in_seconds = 10.0
        st = sv.Solve(m)
        chosen = [i for i in range(324) if sv.Value(x[i]) == 1]
        words = [(i // 18, i % 18) for i in chosen]
        for p in range(len(words)):
            for q in range(p + 1, len(words)):
                assert S18[words[p][0], words[q][0]] or S18[words[p][1], words[q][1]]
        card = sum(weights[i] for i in chosen)
        print(f"  C2(18) [{label}] D={d_tot}: words={len(chosen)}, rate={int_rate_floor(card, d_tot)} (beats_W26={beats_w26(card, d_tot)})")
        return card

    # Test C2(18) directly on (R75_18, R75_18), (R40_18, R75_18), (R55_18, R75_18)
    solve_c2_18(w75, w75, 150, "R75xR75")
    solve_c2_18(w40, w75, 115, "R40xR75")

    # Step 3B: Build 2-stage Subst(18^2 -> 18) on (R40_18, R55_18) -> R95_18, then Subst(18^2 -> 18) on (R95_18, R75_18) -> R170_18 -> C2(18)!
    # Notice: any 7-letter Subst(7^2 -> 7) lifts cleanly as a warm start!
    # Wait: s2a_w(L, R) is a valid 7^2 -> 7 Subst!
    # Let's check exact clique count of Subst(18^2 -> 18): 21^2 * 21 = 9,261 cliques, 324 * 18 = 5,832 vars!
    def optimize_subst_18x18(wA, wB, grad18, time_s=20.0):
        pair_w = [wA[a] * wB[b] for a in range(18) for b in range(18)]
        pw_max = max(pair_w)
        g_max = max(grad18) if max(grad18) > 0 else 1
        SCALE = 10**8
        coef = [[int((Decimal(pair_w[t]) * Decimal(grad18[l]) * Decimal(SCALE)) // (Decimal(pw_max) * Decimal(g_max)))
                 for l in range(18)] for t in range(324)]
        m = cp_model.CpModel()
        y = [[m.NewBoolVar(f"y_{t}_{l}") for l in range(18)] for t in range(324)]
        for ca in cliques:
            for cb in cliques:
                ts = [a * 18 + b for a in ca for b in cb]
                for cl in cliques_sep:
                    m.AddAtMostOne([y[t][l] for t in ts for l in cl])
        m.Maximize(sum(coef[t][l] * y[t][l] for t in range(324) for l in range(18) if coef[t][l] > 0))
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 8
        sv.parameters.max_time_in_seconds = time_s
        st = sv.Solve(m)
        w_out = [0] * 18
        chosen_pairs = []
        for t in range(324):
            for l in range(18):
                if sv.Value(y[t][l]) == 1:
                    w_out[l] += pair_w[t]
                    chosen_pairs.append((t // 18, t % 18, l))
        # Exact pairwise verification of Subst(18^2 -> 18) validity!
        req_sep = ~S18  # l1 == l2 OR ~S18[l1, l2]? Wait: in Subst, output sep iff l1 == l2 or ~S18[l1, l2]!
        # Wait: CAREFUL! In Realisation, output l1, l2 MUST be separated whenever S18[l1, l2] == True!
        # Wait: NO! Same letter l1 == l2 must be an INDEP SET (so distinct pairs in T[l] must be separated), AND distinct letters l1 != l2 with S18[l1, l2] == True must have Sep(T[l1], T[l2])!
        # That is ALREADY enforced by the clique constraints (cliques of ~S18 have pairwise ~S18, meaning two vertices NOT in a common ~S18 clique ARE separated by S18, and same vertex l is in at least one clique)!
        for i in range(len(chosen_pairs)):
            a1, b1, l1 = chosen_pairs[i]
            for j in range(i + 1, len(chosen_pairs)):
                a2, b2, l2 = chosen_pairs[j]
                if l1 == l2 or S18[l1, l2]:
                    assert S18[a1, a2] or S18[b1, b2], f"Subst18 bug: {(a1,b1,l1)} vs {(a2,b2,l2)}"
        return tuple(w_out), chosen_pairs

    # Initialize grad18 from a 7-letter s2a / S3b gradient or Lovasz dual weights!
    # Try multiple target gradients on (R40, R55) -> R95_18, then (R95_18, R75) -> R170_18 -> C2(18)!
    # Also try direct Subst(18^2 -> 18) on (R75, R75) -> R150_18 -> C2(18) (D=300)!
    # Warm-start w75-aligned gradient: lift C2_s3b gradient from R170_w26 onto 18 blocks!
    grad7_w26 = [0] * 7
    for a, b in C2:
        grad7_w26[a] += w26["R170"][b]
        grad7_w26[b] += w26["R170"][a]
    # Also compute S3b Jacobian around (R40, R75, R55) -> R170 -> C2!
    # Even simpler: try (1) uniform parent-weighted grad, (2) R170-lifted grad, (3) Frank-Wolfe iteration on Subst(18^2 -> 18) -> C2(18) at D=190 (R40xR55 -> R95 -> C2(18)) & D=300 (R75xR75 -> R150 -> C2(18)) & D=340!
    best_18 = (0, 1, "none")
    for name_pair, wL, dL, wR, dR in [
        ("R75xR75", w75, 75, w75, 75),
        ("R40xR55", w40, 40, w55, 55),
    ]:
        # Initialize w_cur from simple s2a-lifted 18-vector or uniform
        # Note: s2a_w(L, R) uses 7-letter rules; let's iterate FW 3 times starting from parent-lifted grad!
        grad = [grad7_w26[LIDX[BLOCKS18[l][1]]] for l in range(18)]
        for it in range(4):
            w_out, _ = optimize_subst_18x18(wL, wR, grad, time_s=15.0)
            c2_card = solve_c2_18(w_out, w_out, 2 * (dL + dR), f"{name_pair}_fw{it}")
            if c2_card ** best_18[1] > best_18[0] ** (2 * (dL + dR)):
                best_18 = (c2_card, 2 * (dL + dR), f"{name_pair}_fw{it}")
            # Update grad from C2(18) active pairs!
            # Solve C2(18) dual / active set gradient:
            weights = [w_out[a] * w_out[b] for a in range(18) for b in range(18)]
            w_max = max(weights)
            obj = [int((Decimal(w) * Decimal(10**12)) // Decimal(w_max)) for w in weights]
            m = cp_model.CpModel()
            x = [m.NewBoolVar(f"x_{i}") for i in range(324)]
            for c1 in cliques:
                for c2 in cliques:
                    m.AddAtMostOne([x[a * 18 + b] for a in c1 for b in c2])
            m.Maximize(sum(obj[i] * x[i] for i in range(324) if obj[i] > 0))
            sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = 5.0; sv.Solve(m)
            new_grad = [0] * 18
            for i in range(324):
                if sv.Value(x[i]) == 1:
                    a, b = i // 18, i % 18
                    new_grad[a] += w_out[b]
                    new_grad[b] += w_out[a]
            grad = new_grad

        # Also compose w_out (from R40xR55 -> R95_18) with R75 -> R170_18 -> C2(18) (D=340)!
        if name_pair == "R40xR55":
            grad2 = [grad7_w26[LIDX[BLOCKS18[l][1]]] for l in range(18)]
            for it in range(3):
                w170, _ = optimize_subst_18x18(w_out, w75, grad2, time_s=15.0)
                c2_340 = solve_c2_18(w170, w170, 340, f"R95xR75_d340_fw{it}")
                if c2_340 ** best_18[1] > best_18[0] ** 340:
                    best_18 = (c2_340, 340, f"R95xR75_d340_fw{it}")
                weights = [w170[a] * w170[b] for a in range(18) for b in range(18)]
                w_max = max(weights)
                obj = [int((Decimal(w) * Decimal(10**12)) // Decimal(w_max)) for w in weights]
                m = cp_model.CpModel()
                x = [m.NewBoolVar(f"x_{i}") for i in range(324)]
                for c1 in cliques:
                    for c2 in cliques:
                        m.AddAtMostOne([x[a * 18 + b] for a in c1 for b in c2])
                m.Maximize(sum(obj[i] * x[i] for i in range(324) if obj[i] > 0))
                sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = 5.0; sv.Solve(m)
                new_grad = [0] * 18
                for i in range(324):
                    if sv.Value(x[i]) == 1:
                        a, b = i // 18, i % 18
                        new_grad[a] += w170[b]
                        new_grad[b] += w170[a]
                grad2 = new_grad

    print(f"  Best Axis 3 recursive Sep18: {best_18[2]} (D={best_18[1]}) rate={int_rate_floor(best_18[0], best_18[1])} (beats_W26={beats_w26(best_18[0], best_18[1])})")
    return best_18


def main():
    t0 = time.time()
    w26 = build_w26_state()
    b12 = test_axis1_and_2(w26)
    b3 = test_axis3_sep18_recursive(w26)
    print(f"\n[WAVE 27 EXPLORER DONE in {time.time()-t0:.2f}s]")


if __name__ == "__main__":
    main()
