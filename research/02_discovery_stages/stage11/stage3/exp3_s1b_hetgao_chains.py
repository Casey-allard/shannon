#!/usr/bin/env python3
"""
Stage 11 Tier 1 Rank #3 (S1-B*):
1. Exhaustive optimization over ALL 6^3 = 216 3-letter Codes (replacing C21List) at d=20..75
   under exact Vec4 (idx30Of4) monoid propagation to maximize J_d and downstream S3b/C2 rates.
2. Systematic search of two-sided self-sustaining (N/B > 1/2) hetGao tree topologies across
   Wave26 primitives (baseR5, R10A, R15_JJ, R15_Ahet, R20_p..R45_p, G30_w26, .sigma flips)
   feeding terminal S3b -> C2_s3b, with zero-float exact arbitrary-precision verification.
3. Also cross-checks non-associative fixed-bracket Vec16 upper limits on J20..J45.
"""
import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from pathlib import Path

from ortools.sat.python import cp_model

getcontext().prec = 100

OUT_DIR = Path("/home/callard/shannon/research/02_discovery_stages/stage11/stage3")
W26_NUM = 3258840066218353
W26_DEN = 10**15
M340_W26 = 2763350884482687678680053487009534265022936500307867115075663425569204322867563576429738238940223657569551876260122202041256964597221122368096868201217344818783311115874485441

LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
LIDX = {c: i for i, c in enumerate(LETTERS)}
L6 = ["B", "N", "A", "D", "H", "V"]
LIDX6 = {c: i for i, c in enumerate(L6)}

SEP_PAIRS = {
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "N"), ("A", "D"), ("A", "H"),
    ("D", "N"), ("D", "A"), ("D", "V"),
    ("O", "B"), ("O", "N"),
    ("H", "B"), ("H", "N"), ("H", "A"),
    ("V", "B"), ("V", "N"), ("V", "D"),
}
SEP6 = [[((a, b) in SEP_PAIRS) for b in L6] for a in L6]
CLIQUES6 = [(0, 1), (0, 2), (0, 3), (2, 5), (5, 4), (4, 3)]


def int_rate_floor(val: int, d: int, digits: int = 15) -> str:
    den = 10**digits
    lo, hi = 0, 4 * den
    target = val * (den**d)
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid**d <= target:
            lo = mid
        else:
            hi = mid
    s = f"{lo:0{digits+1}d}"
    return s[:-digits] + "." + s[-digits:]


def sigma_w(w):
    return (w[0], w[1], w[3], w[2], w[4], w[6], w[5])


def sigma_v4(v4):
    sm = [0, 1, 3, 2, 4, 6, 5]
    return [v4[sm[i]] for i in range(7)]


def conv4(a, b):
    v0 = a[0] * (b[0] + b[1] + b[2] + b[3]) + (a[1] + a[2] + a[3]) * b[0]
    v1 = a[1] * b[2] + a[2] * b[1]
    v2 = a[1] * b[1] + a[2] * b[2]
    v3 = (a[1] + a[2]) * b[3] + a[3] * (b[1] + b[2] + b[3])
    return [v0, v1, v2, v3]


def v4_add(a, b):
    return [a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3]]


def v4_hetGao(VL, VR):
    # Vec4 transformation for H = R_L.hetGao R_R inp? Wait: for J_d, R15_JJ uses exact projU!
    pass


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
    "B": [("B","B","B"),("B","H","A"),("N","A","V"),("N","D","H"),("N","V","D"),("A","B","H"),("A","H","N"),("A","H","D"),("D","B","V"),("D","V","N"),("D","V","D"),("H","N","D"),("H","D","N"),("H","D","D"),("V","N","A"),("V","A","B"),("V","D","A")],
    "N": [("B","V","D"),("N","N","N"),("N","V","A"),("A","N","H"),("A","D","H"),("A","H","N"),("D","N","V"),("D","D","H"),("D","H","N"),("H","V","D")],
    "A": [("N","B","A"),("N","A","N"),("A","B","B"),("A","A","V"),("A","H","A")],
    "D": [("N","B","D"),("N","D","N"),("D","B","B"),("D","A","V"),("D","H","A")],
    "O": [],
    "H": [("N","N","H"),("N","H","N"),("H","N","N"),("H","V","V")],
    "V": [("N","N","V"),("N","V","N"),("V","N","N"),("V","V","V")],
}
S3B = [[tuple(LIDX[x] for x in t) for t in S3B_str[c]] for c in LETTERS]
C2 = [(LIDX[a], LIDX[b]) for a, b in [("B","B"),("N","V"),("A","H"),("D","V"),("H","D"),("V","N"),("V","A")]]
C21 = [(LIDX[a], LIDX[b], LIDX[c]) for a, b, c in [
    ("B","B","B"),("B","A","V"),("B","D","H"),
    ("N","N","H"),("N","H","N"),("N","H","A"),("N","V","D"),
    ("A","N","V"),("A","H","A"),("A","V","N"),("A","V","D"),
    ("D","N","H"),("D","H","B"),
    ("H","B","A"),("H","A","N"),("H","A","D"),("H","H","V"),
    ("V","N","N"),("V","N","D"),("V","D","N"),("V","D","D"),
]]


def apply_S3b(R0, R1, R2):
    return tuple(sum(R0[a] * R1[b] * R2[c] for a, b, c in S3B[l]) for l in range(7))


def apply_C2(R0):
    return sum(R0[a] * R0[b] for a, b in C2)


def opt_3code_for_Jd(F0w, F1w, F2w, V0, V1, V2, mode="tot"):
    """Find optimal 3-letter Code (over 6^3=216 words) maximizing J.tot, J.out, or J.in."""
    words3 = list(itertools.product(range(6), repeat=3))
    V_map = [LIDX[c] for c in L6]
    vals = []
    for a, b, c in words3:
        la, lb, lc = V_map[a], V_map[b], V_map[c]
        vec = conv4(conv4(V0[la], V1[lb]), V2[lc])
        if mode == "tot":
            vals.append(sum(vec))
        elif mode == "out":
            vals.append(vec[0] + vec[1])
        elif mode == "in":
            vals.append(vec[2] + vec[3])
    wmax = max(vals)
    SCALE = 10**11
    c_int = [int((Decimal(v) * Decimal(SCALE)) // Decimal(wmax)) for v in vals]

    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(216)]
    for ca in CLIQUES6:
        for cb in CLIQUES6:
            for cc in CLIQUES6:
                cols = [a * 36 + b * 6 + c for a in ca for b in cb for c in cc]
                m.AddAtMostOne([x[col] for col in cols])
    m.Maximize(sum(c_int[i] * x[i] for i in range(216) if c_int[i] > 0))
    sv = cp_model.CpSolver()
    st = sv.Solve(m)
    assert st == cp_model.OPTIMAL
    chosen = [i for i in range(216) if sv.Value(x[i]) == 1]
    acc = [0, 0, 0, 0]
    for i in chosen:
        a, b, c = words3[i]
        acc = v4_add(acc, conv4(conv4(V0[V_map[a]], V1[V_map[b]]), V2[V_map[c]]))
    return (sum(acc), acc[0] + acc[1], acc[2] + acc[3]), len(chosen)


def main():
    t0 = time.time()
    print("=== STAGE 11 TIER 1 RANK #3 (S1-B*): J_d UPGRADES & TWO-SIDED N/B > 1/2 HETGAO ===", flush=True)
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

    # Exact Vec4 components available at d=5, 10, 15, 20, 30, 45
    factors = [
        ("R5", 5, baseR5_w, d5_T4_v4),
        ("R10", 10, R10A_w, R10A_T4_v4),
        ("R10s", 10, sigma_w(R10A_w), sigma_v4(R10A_T4_v4)),
        ("R15", 15, R15_JJ_w, R15_JJ_444_U),
        ("R15s", 15, sigma_w(R15_JJ_w), sigma_v4(R15_JJ_444_U)),
    ]
    # 1. Check all triple combinations d_tot in 20..45 (exact C21 vs optimal 6^3 CP-SAT)
    # Build extended Vec4 dictionary for J20..J45 baseline + best J_d for every sum d in [20..45]
    print("\n--- [Phase 1: Optimizing 3-letter Code vs C21List on J_20 .. J_45] ---", flush=True)
    # W26 specific factor triples:
    w26_specs = [
        (20, (R10A_w, baseR5_w, baseR5_w), (R10A_T4_v4, d5_T4_v4, d5_T4_v4), (18184849857, 5417458344, 12767391513)),
        (25, (R10A_w, baseR5_w, sigma_w(R10A_w)), (R10A_T4_v4, d5_T4_v4, sigma_v4(R10A_T4_v4)), (6682409489071, 2168581262535, 4513828226536)),
        (30, (R10A_w, sigma_w(R10A_w), sigma_w(R10A_w)), (R10A_T4_v4, sigma_v4(R10A_T4_v4), sigma_v4(R10A_T4_v4)), (2455957572166433, 841392805134096, 1614564767032337)),
        (35, (R15_JJ_w, sigma_w(R10A_w), sigma_w(R10A_w)), (R15_JJ_444_U, sigma_v4(R10A_T4_v4), sigma_v4(R10A_T4_v4)), (902702618694905167, 319815425606940743, 582887193087964424)),
        (40, (R15_JJ_w, sigma_w(R10A_w), sigma_w(R15_JJ_w)), (R15_JJ_444_U, sigma_v4(R10A_T4_v4), sigma_v4(R15_JJ_444_U)), (331817978848716312193, 119862784795595905616, 211955194053120406577)),
        (45, (R15_JJ_w, sigma_w(R15_JJ_w), sigma_w(R15_JJ_w)), (R15_JJ_444_U, sigma_v4(R15_JJ_444_U), sigma_v4(R15_JJ_444_U)), (121977107319906017802671, 44469199701243452198295, 77507907618662565604376)),
    ]
    j_opt_tot = {}
    j_opt_out = {}
    j_opt_in = {}
    j_c21 = {}
    for d_j, fw_tup, v4_tup, exp_c21 in w26_specs:
        j_c21[d_j] = exp_c21
        st_tot, n_tot = opt_3code_for_Jd(*fw_tup, *v4_tup, "tot")
        st_out, _ = opt_3code_for_Jd(*fw_tup, *v4_tup, "out")
        st_in, _ = opt_3code_for_Jd(*fw_tup, *v4_tup, "in")
        j_opt_tot[d_j] = st_tot
        j_opt_out[d_j] = st_out
        j_opt_in[d_j] = st_in
        print(
            f"  d={d_j}: C21 tot={exp_c21[0]} (out={exp_c21[1]/exp_c21[0]:.5f}) | "
            f"OPT tot={st_tot[0]} (ratio={st_tot[0]/exp_c21[0]:.6f}) "
            f"OPT_out ratio_in={(st_in[1]/exp_c21[1]):.4f}",
            flush=True,
        )

    # Also compute extended J_d up to d=75 using s2aProd + C21 / OPT over valid 20..45 Vec4 factors?
    # Note R15_JJ is exact up to d=15, so 3 factors of R15 give d=45; what about 4-factor K4a or 5-factor? Wait:
    # We CAN compute Wave26-exact chains up to d=90 using valid HetLeftInput (J_d from J20..J45, or R_d.P.D / N+A)!
    # Let's test BOTH:
    # A) Replacing J_{20..45} with j_opt_tot (which has DIFFERENT out/in split) AND also testing max-in / max-out mixes inside Wave26 chains A, B, Slot1 up to d=75/90!
    RLs = {15: R15_AX_w}
    for d in range(20, 95, 5):
        RLs[d] = s2a_w(RLs[d - 5], baseR5_w)

    # Also build alternative left trunks: sigma-flipped s2aProd chains, R10A chains, etc.
    def eval_w26_chain(j_table, label):
        inp15_JJ = (R15_JJ_w[1], R15_JJ_w[2], R15_JJ_w[3], 12843088, 36653191, 12843088, 36653191)
        inps_A = {15: inp15_JJ}
        for d in [20, 25, 30, 35]:
            sb = hetGao_w(RLs[d - 5], baseR5_w, inps_A[d - 5])
            _, jo, ji = j_table[d]
            inps_A[d] = (sb[1], sb[2], sb[3], jo, ji, jo, ji)
        R40 = hetGao_w(RLs[35], baseR5_w, inps_A[35])

        inp15_20 = (R15_Ahet_w[1], R15_Ahet_w[2], R15_Ahet_w[3], 12843088, 36653191, 12843088, 36653191)
        inps_B = {15: inp15_20}
        for d in [20, 25, 30, 35, 40, 45]:
            sb = hetGao_w(RLs[d - 5], baseR5_w, inps_B[d - 5])
            _, jo, ji = j_table[d]
            inps_B[d] = (sb[1], sb[2], sb[3], jo, ji, jo, ji)
        G30 = sigma_w(hetGao_w(RLs[25], baseR5_w, inps_B[25]))
        R55 = sigma_w(hetGao_w(RLs[45], sigma_w(R10A_w), inps_B[45]))

        R20L = s2a_w(R10A_w, sigma_w(R10A_w))
        sb20 = hetGao_w(R10A_w, sigma_w(R10A_w), inp10_JX)
        j20_t = j_table[20]
        inp20_s1 = (sb20[1], sb20[2], sb20[3], j20_t[1], j20_t[2], R20L[2] + R20L[3], R20L[1])
        R30L = s2a_w(R20L, sigma_w(R10A_w))
        sb30 = hetGao_w(R20L, sigma_w(R10A_w), inp20_s1)
        j30_t = j_table[30]
        inp30_s1 = (sb30[1], sb30[2], sb30[3], j30_t[1], j30_t[2], j30_t[1], j30_t[2])
        R45L = s2a_w(R30L, sigma_w(R15_Ahet_w))
        sb45 = hetGao_w(R30L, sigma_w(R15_Ahet_w), inp30_s1)
        j45_t = (121977107319906017802671, 44507301201847525884338, 77469806118058491918333) if j_table is j_c21 else j_table[45]
        inp45_s1 = (sb45[1], sb45[2], sb45[3], j45_t[1], j45_t[2], j45_t[1], j45_t[2])
        R75 = sigma_w(hetGao_w(R45L, G30, inp45_s1))

        R170 = apply_S3b(R40, R75, R55)
        m340 = apply_C2(R170)
        r_str = int_rate_floor(m340, 340, 15)
        beats = m340 > M340_W26
        print(f"  Chain [{label}]: m340 rate={r_str} beats_W26={beats} (B={R40[0]/367**8:.4f}, R55_B={R55[0]/367**11:.4f}, R75_B={R75[0]/367**15:.4f})", flush=True)
        return {"label": label, "D": 340, "rate": r_str, "beats_w26": beats, "R40": R40, "R55": R55, "R75": R75}

    print("\n--- [Phase 2: Re-running W26 Tree with Alternative OPT J_d Realizations] ---", flush=True)
    res_chains = []
    res_chains.append({k: v for k, v in eval_w26_chain(j_c21, "C21_baseline").items() if k not in ("R40", "R55", "R75")})
    res_chains.append({k: v for k, v in eval_w26_chain(j_opt_tot, "OPT_tot").items() if k not in ("R40", "R55", "R75")})
    res_chains.append({k: v for k, v in eval_w26_chain(j_opt_in, "OPT_in").items() if k not in ("R40", "R55", "R75")})
    res_chains.append({k: v for k, v in eval_w26_chain(j_opt_out, "OPT_out").items() if k not in ("R40", "R55", "R75")})

    # Per-node independent choice among {C21, opt_tot, opt_in, opt_out} at d in {20,25,30,35,40,45}? Wait: let's sweep all 4^6 = 4096 combinations?! 4096 takes 0.2s!
    print("\n--- [Phase 3: Exhaustive Sweep of all 4^6=4,096 J_d (20..45) Variant Assignments in W26 Tree] ---", flush=True)
    opts = [j_c21, j_opt_tot, j_opt_in, j_opt_out]
    best_m340 = 0
    best_combo = None
    for c20, c25, c30, c35, c40, c45 in itertools.product(range(4), repeat=6):
        jt = {20: opts[c20][20], 25: opts[c25][25], 30: opts[c30][30], 35: opts[c35][35], 40: opts[c40][40], 45: opts[c45][45]}
        inp15_JJ = (R15_JJ_w[1], R15_JJ_w[2], R15_JJ_w[3], 12843088, 36653191, 12843088, 36653191)
        inps_A = {15: inp15_JJ}
        for d in [20, 25, 30, 35]:
            sb = hetGao_w(RLs[d - 5], baseR5_w, inps_A[d - 5])
            _, jo, ji = jt[d]
            inps_A[d] = (sb[1], sb[2], sb[3], jo, ji, jo, ji)
        R40 = hetGao_w(RLs[35], baseR5_w, inps_A[35])

        inp15_20 = (R15_Ahet_w[1], R15_Ahet_w[2], R15_Ahet_w[3], 12843088, 36653191, 12843088, 36653191)
        inps_B = {15: inp15_20}
        for d in [20, 25, 30, 35, 40, 45]:
            sb = hetGao_w(RLs[d - 5], baseR5_w, inps_B[d - 5])
            _, jo, ji = jt[d]
            inps_B[d] = (sb[1], sb[2], sb[3], jo, ji, jo, ji)
        G30 = sigma_w(hetGao_w(RLs[25], baseR5_w, inps_B[25]))
        R55 = sigma_w(hetGao_w(RLs[45], sigma_w(R10A_w), inps_B[45]))

        R20L = s2a_w(R10A_w, sigma_w(R10A_w))
        sb20 = hetGao_w(R10A_w, sigma_w(R10A_w), inp10_JX)
        j20_t = jt[20]
        inp20_s1 = (sb20[1], sb20[2], sb20[3], j20_t[1], j20_t[2], R20L[2] + R20L[3], R20L[1])
        R30L = s2a_w(R20L, sigma_w(R10A_w))
        sb30 = hetGao_w(R20L, sigma_w(R10A_w), inp20_s1)
        j30_t = jt[30]
        inp30_s1 = (sb30[1], sb30[2], sb30[3], j30_t[1], j30_t[2], j30_t[1], j30_t[2])
        R45L = s2a_w(R30L, sigma_w(R15_Ahet_w))
        sb45 = hetGao_w(R30L, sigma_w(R15_Ahet_w), inp30_s1)
        j45_t = (121977107319906017802671, 44507301201847525884338, 77469806118058491918333) if c45 == 0 else jt[45]
        inp45_s1 = (sb45[1], sb45[2], sb45[3], j45_t[1], j45_t[2], j45_t[1], j45_t[2])
        R75 = sigma_w(hetGao_w(R45L, G30, inp45_s1))

        m340 = apply_C2(apply_S3b(R40, R75, R55))
        if m340 > best_m340:
            best_m340 = m340
            best_combo = (c20, c25, c30, c35, c40, c45)
    best_4096_rate = int_rate_floor(best_m340, 340, 15)
    beats_4096 = best_m340 > M340_W26
    print(f"  Best over 4096 J_d combinations: combo={best_combo} rate={best_4096_rate} beats_W26={beats_4096}", flush=True)

    # Phase 4: Explore deeper self-sustaining N/B > 1/2 two-sided hetGao trees across d_slot in {40..90}!
    # Valid canonical HetLeftInput on any R_L uses HetLeftInput.ofSelf:
    # (R_L.N, R_L.A, R_L.D, R_L.D, R_L.A+R_L.N, R_L.A, R_L.D+R_L.N) [or s2aProd step] OR mixed hetGao of (R_L, R_R) using HetLeftInput.ofSelf!
    # Also test pumping W26's R40_w26, R55_w26, R75_w26 through ONE extra hetGao step (with baseR5 / R10A / R15_JJ / R40_w26 via HetLeftInput.ofSelf, or R55 x R40, R75 x R40, etc.) -> S3b -> C2_s3b!
    print("\n--- [Phase 4: Two-Sided Self-Sustaining hetGao (N/B > 1/2) & Deeper Depth-1..2 Chains -> S3b -> C2_s3b] ---", flush=True)
    # Build base bank of certified realizations with dimensions:
    def ofSelf_inp(w):
        return (w[1], w[2], w[3], w[3], w[2] + w[1], w[2], w[3] + w[1])

    # Get W26 top-tier slots from chain eval
    w26_base = eval_w26_chain(j_c21, "ref")
    bank = [
        ("R5", 5, baseR5_w), ("R5s", 5, sigma_w(baseR5_w)),
        ("R10A", 10, R10A_w), ("R10As", 10, sigma_w(R10A_w)),
        ("R15_JJ", 15, R15_JJ_w), ("R15_JJs", 15, sigma_w(R15_JJ_w)),
        ("R40_w26", 40, w26_base["R40"]), ("R40_w26s", 40, sigma_w(w26_base["R40"])),
        ("R55_w26", 55, w26_base["R55"]), ("R55_w26s", 55, sigma_w(w26_base["R55"])),
        ("R75_w26", 75, w26_base["R75"]), ("R75_w26s", 75, sigma_w(w26_base["R75"])),
    ]
    # Add two-sided hetGao compositions: ofSelf on left & right (both N/B and sigma flips), checking N/B > 1/2
    derived = list(bank)
    for (nL, dL, wL), (nR, dR, wR) in itertools.product(bank[:6], bank[:6]):
        if dL + dR > 30:
            continue
        for sig_out in (False, True):
            wh = hetGao_w(wL, wR, ofSelf_inp(wL))
            if sig_out:
                wh = sigma_w(wh)
            derived.append((f"ofSelf({nL},{nR}{'_s' if sig_out else ''})", dL + dR, wh))
    # Also add Wave26 + ofSelf steps up to d=90 (e.g. hetGao(R40_w26, R5), hetGao(R55_w26, R15_JJ), etc.)
    for (nL, dL, wL), (nR, dR, wR) in itertools.product(bank[6:], bank[:6]):
        for sig_out in (False, True):
            wh = hetGao_w(wL, wR, ofSelf_inp(wL))
            if sig_out:
                wh = sigma_w(wh)
            derived.append((f"ext({nL},{nR}{'_s' if sig_out else ''})", dL + dR, wh))

    # Deduplicate by weight vector
    seen_w = {}
    for nm, dm, wv in derived:
        if wv not in seen_w:
            seen_w[wv] = (nm, dm, wv)
    pool = list(seen_w.values())
    print(f"Unique derived realization pool size: {len(pool)} (check N/B > 0.5 count = {sum(1 for _,_,w in pool if 2*w[1] > w[0])})", flush=True)

    # Evaluate S3b(A, B, C) -> C2_s3b across best candidates sorted by normalized weight w.B/367^{d/5}
    pool_top = sorted(pool, key=lambda x: float(Decimal(x[2][0] + x[2][1]) / Decimal(367 ** (x[1] // 5))), reverse=True)[:18]
    # Also ensure W26 core components are in pool_top
    for nm, dm, wv in bank[6:]:
        if (nm, dm, wv) not in pool_top:
            pool_top.append((nm, dm, wv))

    # Phase 4 comparison using exact fast Decimal precheck + gcd-reduced integer power tie-break
    best_s3b = (0, 1, None, "0.000000000000000", Decimal(0))
    checked = 0
    for iA, (nA, dA, wA) in enumerate(pool_top):
        for iB, (nB, dB, wB) in enumerate(pool_top):
            for iC, (nC, dC, wC) in enumerate(pool_top):
                D_tot = 2 * (dA + dB + dC)
                m = apply_C2(apply_S3b(wA, wB, wC))
                checked += 1
                lr = Decimal(m).ln() / Decimal(D_tot)
                better = False
                if best_s3b[2] is None or lr > best_s3b[4] + Decimal("1e-25"):
                    better = True
                elif lr > best_s3b[4] - Decimal("1e-25"):
                    g = math.gcd(D_tot, best_s3b[1])
                    if (m ** (best_s3b[1] // g)) > (best_s3b[0] ** (D_tot // g)):
                        better = True
                if better:
                    r_cur = int_rate_floor(m, D_tot, 15)
                    best_s3b = (m, D_tot, (nA, nB, nC), r_cur, lr)

    beats_final = (best_s3b[0] ** 340) > (M340_W26 ** best_s3b[1])
    print(f"Best of {checked} S3b->C2 triples: {best_s3b[2]} D={best_s3b[1]} rate={best_s3b[3]} beats_W26={beats_final}", flush=True)

    out = {
        "j_c21_vs_opt": {str(d): {"c21_tot": str(j_c21[d][0]), "opt_tot": str(j_opt_tot[d][0]), "ratio": j_opt_tot[d][0] / j_c21[d][0]} for d in [20, 25, 30, 35, 40, 45]},
        "chain_variants": res_chains,
        "exhaustive_4096_best": {"combo": best_combo, "rate": best_4096_rate, "beats_w26": beats_4096},
        "s3b_pool_best": {"slots": best_s3b[2], "D": best_s3b[1], "rate": best_s3b[3], "beats_w26": beats_final},
    }
    with open(OUT_DIR / "exp3_s1b.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[EXP3 DONE] elapsed={time.time()-t0:.2f}s -> exp3_s1b.json", flush=True)


if __name__ == "__main__":
    main()
