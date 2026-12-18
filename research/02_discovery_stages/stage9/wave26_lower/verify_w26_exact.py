#!/usr/bin/env python3
"""
Exact arbitrary-precision integer verification for Wave 26 (d = 340, plus d = 20
record 18,184,849,857) matching ShannonC7/Wave26Lower.lean bit-for-bit.
Zero float dependence for any bound or sharpness inequality.
"""

from pathlib import Path
import sys

LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
LIDX = {c: i for i, c in enumerate(LETTERS)}
SIGMA_MAP = [0, 1, 3, 2, 4, 6, 5]


def sigma_w(w):
    return (w[0], w[1], w[3], w[2], w[4], w[6], w[5])


def sigma_v4(v4):
    return [v4[SIGMA_MAP[i]] for i in range(7)]


def idx30Of4(u, v):
    uN, uA = (u >> 1) & 1, u & 1
    vN, vA = (v >> 1) & 1, v & 1
    return (((uN & vN) | (uA & vA)) << 1) | ((uN & vA) | (uA & vN))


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
    out = acc[0] + acc[1]
    inn = acc[2] + acc[3]
    return tot, out, inn


def main():
    # Base realisations verified against Wave18Data / W2BLower / Wave24Lower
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
    assert R15_JJ_w == (46990439, 35275258, 8180458, 5978027, 2504616, 2504616, 2504616)
    assert R15_Ahet_w == (46990439, 35303606, 8180458, 5948463, 2504616, 2504616, 2504616)

    R15_JJ_444_U = [
        projU([0, 0, 0, 0, 0, 12075779, 0, 100, 0, 0, 34215994, 25750, 0, 13690, 175, 658951]),
        projU([0, 0, 0, 0, 0, 2564, 0, 0, 0, 0, 8754132, 0, 0, 0, 0, 26518562]),
        projU([0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 8180450]),
        projU([0, 0, 0, 0, 0, 3036, 0, 0, 0, 0, 510072, 0, 0, 8, 0, 5464911]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
        projU([0, 0, 0, 0, 0, 763944, 0, 0, 0, 0, 254648, 0, 0, 2576, 0, 1483448]),
    ]

    # J_d computations
    j20 = c21_stats(R10A_w, baseR5_w, baseR5_w, R10A_T4_v4, d5_T4_v4, d5_T4_v4)
    j25 = c21_stats(R10A_w, baseR5_w, sigma_w(R10A_w), R10A_T4_v4, d5_T4_v4, sigma_v4(R10A_T4_v4))
    j30 = c21_stats(R10A_w, sigma_w(R10A_w), sigma_w(R10A_w), R10A_T4_v4, sigma_v4(R10A_T4_v4), sigma_v4(R10A_T4_v4))
    j35 = c21_stats(R15_JJ_w, sigma_w(R10A_w), sigma_w(R10A_w), R15_JJ_444_U, sigma_v4(R10A_T4_v4), sigma_v4(R10A_T4_v4))
    j40 = c21_stats(R15_JJ_w, sigma_w(R10A_w), sigma_w(R15_JJ_w), R15_JJ_444_U, sigma_v4(R10A_T4_v4), sigma_v4(R15_JJ_444_U))
    j45 = c21_stats(R15_JJ_w, sigma_w(R15_JJ_w), sigma_w(R15_JJ_w), R15_JJ_444_U, sigma_v4(R15_JJ_444_U), sigma_v4(R15_JJ_444_U))

    assert j20 == (18184849857, 5417458344, 12767391513)
    assert j20[0] > 18184254657
    assert j25 == (6682409489071, 2168581262535, 4513828226536)
    assert j30 == (2455957572166433, 841392805134096, 1614564767032337)
    assert j35 == (902702618694905167, 319815425606940743, 582887193087964424)
    assert j40 == (331817978848716312193, 119862784795595905616, 211955194053120406577)
    assert j45 == (121977107319906017802671, 44469199701243452198295, 77507907618662565604376)

    # Pumping targets R20_p .. R45_p
    RLs = {15: R15_AX_w}
    for d in [20, 25, 30, 35, 40, 45]:
        RLs[d] = s2a_w(RLs[d - 5], baseR5_w)

    # Chain A: inp15_JJ_JJ_w2b -> R40_w26 (d = 40)
    inp15_JJ = (R15_JJ_w[1], R15_JJ_w[2], R15_JJ_w[3], 12843088, 36653191, 12843088, 36653191)
    jmap = {20: j20, 25: j25, 30: j30, 35: j35, 40: j40, 45: j45}
    inps_A = {15: inp15_JJ}
    sbs_A = {}
    for d in [20, 25, 30, 35]:
        sbs_A[d] = hetGao_w(RLs[d - 5], baseR5_w, inps_A[d - 5])
        _, jo, ji = jmap[d]
        inps_A[d] = (sbs_A[d][1], sbs_A[d][2], sbs_A[d][3], jo, ji, jo, ji)
    R40_w26 = hetGao_w(RLs[35], baseR5_w, inps_A[35])

    # Chain B: inp15_20_w2b -> G30_w26 (d = 30), R55_w26 (d = 55)
    inp15_20 = (R15_Ahet_w[1], R15_Ahet_w[2], R15_Ahet_w[3], 12843088, 36653191, 12843088, 36653191)
    inps_B = {15: inp15_20}
    sbs_B = {}
    for d in [20, 25, 30, 35, 40, 45]:
        sbs_B[d] = hetGao_w(RLs[d - 5], baseR5_w, inps_B[d - 5])
        _, jo, ji = jmap[d]
        inps_B[d] = (sbs_B[d][1], sbs_B[d][2], sbs_B[d][3], jo, ji, jo, ji)
    G30_w26 = sigma_w(hetGao_w(RLs[25], baseR5_w, inps_B[25]))
    R55_w26 = sigma_w(hetGao_w(RLs[45], sigma_w(R10A_w), inps_B[45]))

    # Slot 1: R20L_w24 -> R30L_w24 -> R45L_w24 with JV = X20 at d=20, J30_w24, J45_w25, G30_w26 -> R75_w26 (d = 75)
    R20L_w24 = s2a_w(R10A_w, sigma_w(R10A_w))
    sb20_w24 = hetGao_w(R10A_w, sigma_w(R10A_w), inp10_JX)
    assert sb20_w24 == (17095029121, 11989251033, 3566036656, 2586910648, 1089225536, 1089225536, 1089225536)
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

    R170_w26 = apply_S3b(R40_w26, R75_w26, R55_w26)
    m340Card_w26 = apply_C2(R170_w26)

    expected_m340 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441
    assert m340Card_w26 == expected_m340

    num = 3258840066218353
    den = 1000000000000000
    assert num ** 340 <= (den ** 340) * m340Card_w26
    assert (den ** 340) * m340Card_w26 < (num + 1) ** 340
    assert 3258839180620259 < num

    if "--print-lean" in sys.argv:
        def fmt_w(nm, w):
            print(f"-- {nm}: B={w[0]}, N={w[1]}, A={w[2]}, D={w[3]}, O={w[4]}, H={w[5]}, V={w[6]}")
        for d in [20, 25, 30, 35, 40, 45]:
            fmt_w(f"R{d}_p", RLs[d])
        for d in [20, 25, 30, 35]:
            fmt_w(f"sb{d}_A", sbs_A[d])
        fmt_w("R40_w26", R40_w26)
        for d in [20, 25, 30, 35, 40, 45]:
            fmt_w(f"sb{d}_B", sbs_B[d])
        fmt_w("G30_w26", G30_w26)
        fmt_w("R55_w26", R55_w26)
        fmt_w("R20L_w24", R20L_w24)
        fmt_w("sb30_s1_w26", sb30_s1)
        fmt_w("sb45_s1_w26", sb45_s1)
        fmt_w("R75_w26", R75_w26)
        fmt_w("R170_w26", R170_w26)
        print(f"-- J20_w26: tot={j20[0]}, out={j20[1]}, in={j20[2]}")
        print(f"-- J25_w26: tot={j25[0]}, out={j25[1]}, in={j25[2]}")
        print(f"-- J35_w26: tot={j35[0]}, out={j35[1]}, in={j35[2]}")
        print(f"-- J40_w26: tot={j40[0]}, out={j40[1]}, in={j40[2]}")
        print(f"-- J45_p_w26: tot={j45[0]}, out={j45[1]}, in={j45[2]}")
        print(f"-- m340Card_w26: {m340Card_w26}")
    else:
        print(f"OK: J20_w26 = {j20[0]} (+{j20[0] - 18184254657:,} over Pow20Lower)")
        print(f"OK: c7_lower_num_w26 = {num} / {den} (+{num - 3258839180620259}e-15 over Wave 25)")


if __name__ == "__main__":
    main()
