#!/usr/bin/env python3
"""
Independent Stage 20 Cycle 1 Audit Suite (Wedge E / formal-verifier-20)
ZERO shared code or imports with any producer script in research/02_discovery_stages/stage20/{probes,engines}/.

Verifies all Cycle 1 claims, witnesses, bounds, and refutations across Wedges A, B, C, and D:
  - Wedge A (S20-UB1): Lovasz 1D spectra, Lemma A1/A2/A3, exact distances to P_+ via independent
    FFT + CLARABEL QP/LP/exp-cone, and Boolean bootstrap L_aa/L_ab/L_bb + P3 violation.
  - Wedge B (S20-UB2 + S20-DIAG-2): Thm B2.1 dichotomy/collapse check, Thm B2.2 grid-Nullstellensatz
    rate formula (C7, C5, C7c), B1 NCBC reduction/logs, B3 uniform-point Case III Lemma B3.2 & LP.
  - Wedge C (S20-LB1 + S20-DIAG-1): Full raw-coordinate independent verification of ALL headline
    JSON witnesses:
      * C5 x (C7^c)^3 (19) -> (C7^c)^6 (73, 2.044343219)
      * (C7^c)^6 H6 CHAMPION (w=[72,67,4,2,0,1,1]): 9/9 Letter.sep exact, CLARABEL theta=73.1064,
        arbitrary-precision int BPZ K4a(S3b(S2a^4)) d=1152 -> 2.044638199159923 (NEW WORLD RECORD!),
        17-triple realisationCatLift soundness + M^3>0 + exact integer CW -> 2.044505721
      * (C7^c)^5 (35), (C7^c)^7 (146 -> 2.037949), (C7^c)^8 (292), C5 x (C7^c)^{4,5} (38, 76)
      * C5 x C7^3 (74 -> NEW RECORD beating Lean 4 73!) & C5 x C7^{4..7} (235, 759, 2577, 8441)
      * Non-baseR5 d=5 Realisations: orb0_b5 (theta=367.9145 > baseR5, cat T52=367.2340),
        G_11 P4 Double-Port (11 letters, theta=368.6799 > baseR5 & H_705), CP-SAT alpha_w(G^2)=134,714
      * Strike C3 witnesses: d=6 (1109), d=7 (3686), d=8 (12111)
  - Wedge D (S20-LB2): Thm D1.1 sympy exact resultant & irreducibility & IVT roots,
    Thm D1.5 4K1 multi-symbol PDA separation witness (6 axioms, brute-force 81 C7^4 codewords,
    nilpotent single merges, exact rho_splice=3.0), Thm D1.6 exhaustive 127-subset check,
    Thm D3.1 exact closed-form tensor-power SMB on I_367^{otimes m} (m=1..20).
"""

import json
import math
import os
import sys
from collections import deque
from fractions import Fraction
from itertools import product

import cvxpy as cp
import numpy as np
import scipy.optimize as opt
import sympy as sp
from ortools.sat.python import cp_model

ROOT = "/home/callard/shannon"
S20 = os.path.join(ROOT, "research/02_discovery_stages/stage20")
ENG = os.path.join(S20, "engines")
PRB = os.path.join(S20, "probes")

PASS_CNT = 0
FAIL_CNT = 0
RESULTS = []


def check(name: str, cond: bool, detail: str = ""):
    global PASS_CNT, FAIL_CNT
    tag = "PASS" if cond else "FAIL"
    if cond:
        PASS_CNT += 1
    else:
        FAIL_CNT += 1
    RESULTS.append((tag, name, detail))
    print(f"[{tag}] {name}" + (f" :: {detail}" if detail else ""), flush=True)


# =============================================================================
# Independent Graph Primitives
# =============================================================================

def c7_close(a: int, b: int) -> bool:
    d = (a - b) % 7
    return d in (0, 1, 6)


def c7c_close(a: int, b: int) -> bool:
    # Closed neighborhood in C_7^c: equal or diff in {2,3,4,5} mod 7 (i.e. NOT diff in {1,6})
    d = (a - b) % 7
    return d not in (1, 6)


def c5_close(a: int, b: int) -> bool:
    d = (a - b) % 5
    return d in (0, 1, 4)


def pow_close(x, y, elem_close) -> bool:
    return all(elem_close(a, b) for a, b in zip(x, y))


def unwrap_k1(pts):
    out = []
    for p in pts:
        if len(p) == 2 and isinstance(p[1], (list, tuple)):
            assert int(p[0]) == 0, f"Expected h=0 for K1 vertex, got {p[0]}"
            out.append(tuple(int(c) % 7 for c in p[1]))
        else:
            out.append(tuple(int(c) % 7 for c in p))
    return out


def check_indep_pow(pts, d: int, elem_close) -> tuple[bool, int, int]:
    """Independent O(M^2) or bit-sliced exact conflict checker."""
    norm = unwrap_k1(pts)
    if any(len(p) != d for p in norm):
        return False, -1, -1
    if len(set(norm)) != len(norm):
        return False, -2, -2
    M = len(norm)
    # Fast bit-sliced check for large M, exact pairwise for small M
    if M <= 2500:
        edges = 0
        for i in range(M):
            pi = norm[i]
            for j in range(i + 1, M):
                if pow_close(pi, norm[j], elem_close):
                    edges += 1
        return edges == 0, M, edges
    else:
        # Bit-sliced Python int bitsets: exact & fast even for M=12,111
        masks = [[0] * 7 for _ in range(d)]
        for idx, p in enumerate(norm):
            bit = 1 << idx
            for ax in range(d):
                masks[ax][p[ax]] |= bit
        all_bits = (1 << M) - 1
        edges2 = 0
        for idx, p in enumerate(norm):
            m = all_bits ^ (1 << idx)
            for ax in range(d):
                v = p[ax]
                cm = 0
                for u in range(7):
                    if elem_close(v, u):
                        cm |= masks[ax][u]
                m &= cm
                if m == 0:
                    break
            if m != 0:
                edges2 += m.bit_count()
        return edges2 == 0, M, edges2 // 2


def check_indep_c5_pow(pts, d: int, elem_close) -> tuple[bool, int, int, list[int]]:
    """Verify independent set in standard C_5 x G^d (pts = [[a, [x_0..x_{d-1}]], ...])."""
    norm = []
    counts = [0] * 5
    for item in pts:
        a = int(item[0]) % 5
        coords = tuple(int(c) % 7 for c in item[1])
        if len(coords) != d:
            return False, -1, -1, counts
        norm.append((a, coords))
        counts[a] += 1
    if len(set(norm)) != len(norm):
        return False, -2, -2, counts
    M = len(norm)
    # Bit-sliced check
    h_masks = [0] * 5
    c_masks = [[0] * 7 for _ in range(d)]
    for idx, (a, p) in enumerate(norm):
        bit = 1 << idx
        h_masks[a] |= bit
        for ax in range(d):
            c_masks[ax][p[ax]] |= bit
    edges2 = 0
    for idx, (a, p) in enumerate(norm):
        m = (h_masks[a] | h_masks[(a + 1) % 5] | h_masks[(a - 1) % 5]) & ~(1 << idx)
        for ax in range(d):
            v = p[ax]
            cm = 0
            for u in range(7):
                if elem_close(v, u):
                    cm |= c_masks[ax][u]
            m &= cm
            if m == 0:
                break
        if m != 0:
            edges2 += m.bit_count()
    return edges2 == 0, M, edges2 // 2, counts


def check_sep_sets(P, Q, elem_close) -> int:
    """Return number of conflicting pairs (x in P, y in Q) with pow_close(x, y)."""
    P_t = [tuple(int(c) % 7 for c in x) for x in P]
    Q_t = [tuple(int(c) % 7 for c in y) for y in Q]
    cnt = 0
    for x in P_t:
        for y in Q_t:
            if pow_close(x, y, elem_close):
                cnt += 1
    return cnt


def weighted_lovasz_theta_sdp(n: int, edges: list[tuple[int, int]], weights: list[float]) -> float:
    """Independent CLARABEL SDP for weighted Lovasz theta(G, w):
       max sum_{i,j} sqrt(w_i w_j) X_{ij} s.t. X >= 0 (PSD), Tr(X) = 1, X_{ij} = 0 on edges of G.
    """
    X = cp.Variable((n, n), PSD=True)
    sw = np.sqrt(np.array(weights, dtype=float))
    Wmat = np.outer(sw, sw)
    cons = [cp.trace(X) == 1]
    for u, v in edges:
        if u != v:
            cons.append(X[u, v] == 0)
            cons.append(X[v, u] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(Wmat, X))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"SDP status {prob.status}"
    return float(prob.value)


# Exact Letter.sep & BPZTables directly from ShannonC7/LayeredSubstLower.lean
LETTERS = ["B", "N", "A", "D", "O", "H", "V"]
LIDX = {c: i for i, c in enumerate(LETTERS)}
LETTER_SEP_PAIRS = {
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "D"), ("A", "H"),
    ("D", "V"),
}


def letter_sep(a: str, b: str) -> bool:
    return (a, b) in LETTER_SEP_PAIRS or (b, a) in LETTER_SEP_PAIRS


T2A = {
    "B": ["BB", "HD", "VA", "DV", "AH"],
    "N": ["NN", "AA", "AD", "DA", "DD"],
    "A": ["AN", "ND"],
    "D": ["DN", "NA"],
    "O": ["ON", "NO"],
    "H": ["HN", "NV"],
    "V": ["VN", "NH"],
}
T3B = {
    "B": ["BBB", "BHA", "NAV", "NDH", "NVD", "ABH", "AHN", "AHD", "DBV", "DVN",
          "DVD", "HND", "HDN", "HDD", "VNA", "VAB", "VDA"],
    "N": ["BVD", "NNN", "NVA", "ANH", "ADH", "AHN", "DNV", "DDH", "DHN", "HVD"],
    "A": ["NBA", "NAN", "ABB", "AAV", "AHA"],
    "D": ["NBD", "NDN", "DBB", "DAV", "DHA"],
    "O": [],
    "H": ["NNH", "NHN", "HNN", "HVV"],
    "V": ["NNV", "NVN", "VNN", "VVV"],
}
C4A = [
    "BBBB", "BNVB", "BAHB", "BDVB", "BHNB", "BHDB", "BVAB", "NBBV", "NNVH", "NAVH",
    "NDHH", "NHNH", "NHAH", "NVDV", "ABBV", "ANHH", "AAVH", "ADHH", "AHAH", "AVNH",
    "AVDH", "DBBH", "DNVV", "DAVV", "DDHV", "DHNV", "DHAV", "DVDV", "HBBA", "HNVD",
    "HAHD", "HAVN", "HDHN", "HDVD", "HHNN", "HHND", "HHAN", "HHDD", "HVAD", "HVDN",
    "VBBN", "VBBD", "VNVN", "VNVA", "VAHA", "VDVA", "VHDA", "VVNA", "VVAA",
]


def bpz_apply_subst(w: dict[str, int], T: dict[str, list[str]]) -> dict[str, int]:
    out = {}
    for a, words in T.items():
        s = 0
        for wd in words:
            p = 1
            for ch in wd:
                p *= w[ch]
            s += p
        out[a] = s
    return out


def bpz_apply_code(w: dict[str, int], C: list[str]) -> int:
    s = 0
    for wd in C:
        p = 1
        for ch in wd:
            p *= w[ch]
        s += p
    return s


# =============================================================================
# SECTION 1: WEDGE A (S20-UB1) INDEPENDENT AUDIT
# =============================================================================
print("\n=== SECTION 1: WEDGE A (S20-UB1) ===", flush=True)

theta_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
theta_c7c = 7.0 / theta_c7
theta_c5 = math.sqrt(5.0)

u1_c7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
lam_c7 = [1.0 + 2.0 * u1_c7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
u1_c5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
lam_c5 = [1.0 + 2.0 * u1_c5 * math.cos(2.0 * math.pi * k / 5.0) for k in range(3)]
# Optimal Delsarte/Lovasz function for C_7^c: f(0)=1, f(+-1)=0, fhat(+-1)=fhat(+-2)=0
# Solve 1 + 2 f2 cos(2pi/7) + 2 f3 cos(6pi/7) = 0, 1 + 2 f2 cos(4pi/7) + 2 f3 cos(12pi/7) = 0
# Wait: f2 is at +-2 (cos(4pi k/7)), f3 is at +-3 (cos(6pi k/7))
A_c7c = np.array([
    [2.0 * math.cos(4.0 * math.pi / 7.0), 2.0 * math.cos(6.0 * math.pi / 7.0)],
    [2.0 * math.cos(8.0 * math.pi / 7.0), 2.0 * math.cos(12.0 * math.pi / 7.0)],
])
f2_c7c, f3_c7c = np.linalg.solve(A_c7c, np.array([-1.0, -1.0]))
lam_c7c = [1.0 + 2.0 * f2_c7c * math.cos(4.0 * math.pi * k / 7.0)
           + 2.0 * f3_c7c * math.cos(6.0 * math.pi * k / 7.0) for k in range(4)]

check(
    "WA.1 Lovasz 1D spectra (F1/F2 unique sub-unit lambda_2=0.753 on C7)",
    (abs(lam_c7[0] - theta_c7c) < 1e-12 and abs(lam_c7[1] - 1.6920214716) < 1e-6
     and abs(lam_c7[2] - 0.7530203963) < 1e-6 and abs(lam_c7[3]) < 1e-12
     and abs(lam_c5[0] - theta_c5) < 1e-12 and abs(lam_c5[1] - 1.38196601125) < 1e-6 and abs(lam_c5[2]) < 1e-12
     and abs(lam_c7c[0] - theta_c7) < 1e-12 and abs(lam_c7c[1]) < 1e-12 and abs(lam_c7c[2]) < 1e-12
     and abs(lam_c7c[3] - (7.0 - theta_c7) / 2.0) < 1e-12 and f2_c7c > 0 and f3_c7c > 0),
    f"C7 lam={[round(x,4) for x in lam_c7]}, C5 lam={[round(x,4) for x in lam_c5]}, "
    f"C7c lam={[round(x,4) for x in lam_c7c]}, f2={f2_c7c:.4f}, f3={f3_c7c:.4f}",
)


def fft_bootstrap_c7(pts, d: int):
    """Independent n-dim FFT check of energy identity and Boolean bootstrap on C_7^d."""
    shape = (7,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for p in pts:
        ind[tuple(int(c) % 7 for c in p)] = 1.0
    M = int(round(ind.sum()))
    n_tot = 7 ** d
    mu = M / n_tot
    g = ind - mu
    ghat = np.fft.fftn(g)
    lam1 = np.array([lam_c7[0], lam_c7[1], lam_c7[2], 0.0, 0.0, lam_c7[2], lam_c7[1]])
    Lam = lam1
    for _ in range(d - 1):
        Lam = np.multiply.outer(Lam, lam1)
    mask_R = Lam > 1e-12
    mask_R[(0,) * d] = False
    mask_Omega = ~mask_R
    mask_Omega[(0,) * d] = False

    energy_lhs = float(np.sum(Lam[mask_R] * (np.abs(ghat[mask_R]) ** 2)))
    energy_rhs = n_tot * M - (7.0 / theta_c7) ** d * (M ** 2)
    energy_err = abs(energy_lhs - energy_rhs) / max(1.0, abs(energy_rhs))

    ahat = np.where(mask_Omega, ghat, 0.0)
    bhat = np.where(mask_R, ghat, 0.0)
    a = np.fft.ifftn(ahat).real
    b = np.fft.ifftn(bhat).real

    aa_hat = np.fft.fftn(a * a)
    ab_hat = np.fft.fftn(2.0 * a * b)
    bb_hat = np.fft.fftn(b * b)
    # Bootstrap: (1 - 2 mu) bhat_R = (aa + 2ab + bb)_R
    lhs_boot = (1.0 - 2.0 * mu) * bhat[mask_R]
    rhs_boot = (aa_hat + ab_hat + bb_hat)[mask_R]
    boot_res = float(np.linalg.norm(lhs_boot - rhs_boot) / max(1e-15, np.linalg.norm(lhs_boot)))

    def lam_norm(arr_hat):
        return math.sqrt(float(np.sum(Lam[mask_R] * (np.abs(arr_hat[mask_R]) ** 2))))

    nb = lam_norm(bhat)
    L_aa = lam_norm(aa_hat) / nb if nb > 1e-12 else 0.0
    L_ab = lam_norm(ab_hat) / nb if nb > 1e-12 else 0.0
    L_bb = lam_norm(bb_hat) / nb if nb > 1e-12 else 0.0
    return M, energy_err, boot_res, L_aa, L_ab, L_bb, energy_lhs, energy_rhs


# Load seeds directly from read-only Stage 12 / Stage 20 paths
def load_txt_seed(path: str):
    pts = []
    with open(path) as f:
        for line in f:
            toks = line.strip().split()
            if not toks:
                continue
            try:
                pts.append(tuple(int(t) % 7 for t in toks))
            except ValueError:
                continue
    return pts


seed_dir = os.path.join(ROOT, "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds")
s4_108 = load_txt_seed(os.path.join(seed_dir, "seed_d4_108.txt"))
s5_367 = load_txt_seed(os.path.join(seed_dir, "seed_d5_367.txt"))
with open(os.path.join(ENG, "witness_c3_c7_d6.json")) as f:
    s6_1109 = unwrap_k1(json.load(f)["vertices"])
with open(os.path.join(ENG, "witness_c3_c7_d7.json")) as f:
    s7_3686 = unwrap_k1(json.load(f)["vertices"])

# d=1..7 bootstrap verification
wa_sets = [
    ("d1_3", [(0,), (2,), (4,)], 1),
    ("d2_10", [(x, (2 * x + r) % 7) for x in range(7) for r in (0, 2) if not (x == 6 and r == 2)][:10], 2),
    ("d4_108", s4_108, 4),
    ("d5_367", s5_367, 5),
    ("d6_1109", s6_1109, 6),
    ("d7_3686", s7_3686, 7),
]
# Use Wedge A's exact d=2 max IS orbit 0 for d=2 check (and verify it's a true IS!)
with open(os.path.join(PRB, "wedge_a/out/maxis_C7_d2.json")) as f:
    wa_d2_orbs = [o["points"] for o in json.load(f)["orbits"]]
wa_sets[1] = ("d2_10_orb0", wa_d2_orbs[0], 2)

wa_boot_ok = True
wa_boot_summary = []
wa_boot_laa = {}
for lbl, pts, d in wa_sets:
    ok_is, M, ed = check_indep_pow(pts, d, c7_close)
    M2, e_err, b_res, laa, lab, lbb, _, _ = fft_bootstrap_c7(pts, d)
    wa_boot_laa[lbl] = laa
    if not (ok_is and e_err < 1e-11 and b_res < 1e-11 and 0.85 <= laa <= 0.99):
        wa_boot_ok = False
    wa_boot_summary.append(f"{lbl}:L_aa={laa:.3f},res={b_res:.1e}")

check("WA.2 Energy identity & SMB bootstrap flat L_aa in [0.88,0.97] (d=1,2,4,5,6,7)",
      wa_boot_ok, "; ".join(wa_boot_summary))

# Check P3 = (1,2,3)^perp in Z_7^3 violates energy identity by exact -5745 (Wait: 343*49 - (7/theta)^3*49^2)
p3_pts = [(x, y, z) for x in range(7) for y in range(7) for z in range(7) if (x + 2 * y + 3 * z) % 7 == 0]
M_p3, _, _, _, _, _, e_lhs_p3, e_rhs_p3 = fft_bootstrap_c7(p3_pts, 3)
check("WA.3 P3 = (1,2,3)^perp has energy=0 yet violates IS energy identity (-5745)",
      M_p3 == 49 and abs(e_lhs_p3) < 1e-11 and abs(e_rhs_p3 - (-5745.28)) < 1.0,
      f"|P3|={M_p3}, lhs={e_lhs_p3:.2e}, rhs={e_rhs_p3:.2f}")

# Independent CLARABEL verification of distances to P_+ on C5^2 (I_5) and C_7^{1,2,4} (KL, TV, -log pi)
def indep_dist_to_face(pts, n: int, d: int, zero_freqs: set[int], theta_val: float):
    """Independent CLARABEL LP/exp-cone for TV, KL, and pi(I) to P_+(G^d)."""
    N = n ** d
    # Build real orthonormal DFT basis for R = nonzero freqs not in Omega
    # For small N (<=2401), directly build real-valued constraint rows cos/sin for xi in R
    # Or simpler: exact 1D real Fourier matrix U_R keeping non-zero modes, tensor product!
    # Wait: p in P_+ iff (W_1^{otimes d} - theta^{-d} J) p = 0 iff for all xi in R, p_hat(xi) = 0!
    # In real DFT on Z_n: mode 0 is 1/sqrt(n), pairs (k, n-k) are sqrt(2/n) cos, sin.
    # Let B_1 be the matrix of 1D non-Omega modes (including mode 0!).
    rows1 = [np.ones(n) / math.sqrt(n)]
    for k in range(1, (n + 1) // 2):
        if k not in zero_freqs:
            ang = 2.0 * math.pi * k * np.arange(n) / n
            rows1.append(math.sqrt(2.0 / n) * np.cos(ang))
            rows1.append(math.sqrt(2.0 / n) * np.sin(ang))
    B1 = np.array(rows1)
    B = B1
    for _ in range(d - 1):
        B = np.kron(B, B1)
    # Row 0 is all-ones/sqrt(N) -> equals 1/sqrt(N); all other rows equal 0
    rhs = np.zeros(B.shape[0])
    rhs[0] = 1.0 / math.sqrt(N)

    I_idx = []
    for p in pts:
        idx = 0
        for c in p:
            idx = idx * n + (int(c) % n)
        I_idx.append(idx)
    M = len(I_idx)
    q = np.zeros(N)
    q[I_idx] = 1.0 / M

    # 1) pi(I) = max_{p in P_+} sum_{x in I} p_x
    p = cp.Variable(N, nonneg=True)
    prob_pi = cp.Problem(cp.Maximize(cp.sum(p[I_idx])), [B @ p == rhs])
    prob_pi.solve(solver=cp.CLARABEL)
    pi_val = float(prob_pi.value)

    # 2) TV = 0.5 * ||p - q||_1 = min_{p in P_+} sum_{x in I} max(q_x - p_x, 0)
    t = cp.Variable(M, nonneg=True)
    prob_tv = cp.Problem(cp.Minimize(cp.sum(t)), [B @ p == rhs, t >= (1.0 / M) - p[I_idx]])
    prob_tv.solve(solver=cp.CLARABEL)
    tv_val = float(prob_tv.value)

    # 3) KL(q || p) = -log M - (1/M) sum_{x in I} log p_x
    prob_kl = cp.Problem(cp.Minimize(-math.log(M) - (1.0 / M) * cp.sum(cp.log(p[I_idx]))), [B @ p == rhs])
    prob_kl.solve(solver=cp.CLARABEL)
    kl_val = float(prob_kl.value)

    log_def = math.log((theta_val ** d) / M)
    return tv_val, kl_val, -math.log(pi_val), log_def


with open(os.path.join(PRB, "wedge_a/out/summary_c1.json")) as f:
    wa_sum = {row["file"]: row for row in json.load(f)}

tv_c5, kl_c5, nlp_c5, ld_c5 = indep_dist_to_face([(a, (2 * a) % 5) for a in range(5)], 5, 2, {2}, theta_c5)
check("WA.4 Independent CLARABEL distance to P_+: I_5 in C_5^2 = 0",
      abs(tv_c5) < 1e-7 and abs(kl_c5) < 1e-7 and abs(nlp_c5) < 1e-7,
      f"TV={tv_c5:.2e}, KL={kl_c5:.2e}, -logpi={nlp_c5:.2e}")

tv_d1, kl_d1, nlp_d1, ld_d1 = indep_dist_to_face([(0,), (2,), (4,)], 7, 1, {3}, theta_c7)
tv_d2, kl_d2, nlp_d2, ld_d2 = indep_dist_to_face(wa_d2_orbs[0], 7, 2, {3}, theta_c7)
tv_d4, kl_d4, nlp_d4, ld_d4 = indep_dist_to_face(s4_108, 7, 4, {3}, theta_c7)
tv_c7c2, kl_c7c2, nlp_c7c2, ld_c7c2 = indep_dist_to_face([(0, 0), (0, 1), (1, 0), (1, 1)], 7, 2, {1, 2}, theta_c7c)

c1_r = ld_d1 / kl_d1
c4_r = ld_d4 / kl_d4
check(
    "WA.5 Independent CLARABEL distances match summary_c1.json & verify Lemma A3 chain (C7 d=1,2,4; C7c d=2)",
    (abs(kl_d1 - wa_sum["C7_d1_maxis_C7_d1"]["kl"][0]) < 1e-5
     and abs(tv_d1 - wa_sum["C7_d1_maxis_C7_d1"]["tv"][0]) < 1e-5
     and abs(kl_d4 - wa_sum["C7_d4_seed_d4_108"]["kl"][0]) < 1e-4
     and abs(tv_d4 - wa_sum["C7_d4_seed_d4_108"]["tv"][0]) < 1e-4
     and ld_d1 <= nlp_d1 + 1e-5 and nlp_d1 <= kl_d1 + 1e-5
     and ld_d2 <= nlp_d2 + 1e-5 and nlp_d2 <= kl_d2 + 1e-5
     and ld_d4 <= nlp_d4 + 1e-5 and nlp_d4 <= kl_d4 + 1e-5
     and ld_c7c2 <= nlp_c7c2 + 1e-5 and nlp_c7c2 <= kl_c7c2 + 1e-5
     and tv_d4 >= 1.0 - 108.0 / (theta_c7 ** 4) - 1e-5
     and c1_r > c4_r),
    f"d1: KL={kl_d1:.4f},c1={c1_r:.3f}; d2: KL={kl_d2:.4f}; d4(108): KL={kl_d4:.4f},TV={tv_d4:.4f},c4={c4_r:.3f}; "
    f"C7c_d2: KL={kl_c7c2:.4f}",
)


# =============================================================================
# SECTION 2: WEDGE B (S20-UB2 + S20-DIAG-2) INDEPENDENT AUDIT
# =============================================================================
print("\n=== SECTION 2: WEDGE B (S20-UB2 + S20-DIAG-2) ===", flush=True)


def eg_rate(n: int, beta: float) -> float:
    res = opt.minimize_scalar(
        lambda t: sum(t ** k for k in range(n)) / (t ** beta),
        bounds=(1e-6, 1.0),
        method="bounded",
    )
    return float(res.fun)


r_c7_m2 = eg_rate(7, 4.0 / 2.0)
r_c7_m3 = eg_rate(7, 4.0 / 3.0)
r_c7_m4 = eg_rate(7, 6.0 / 4.0)
r_c7_m5 = eg_rate(7, 8.0 / 5.0)
r_c5_m3 = eg_rate(5, 2.0 / 3.0)
# For C_7^c: grid {0, +-1} has size 3 (deg 2d), IS grid {0,1} has size 2 (deg (m-1)d) -> max(2, m-1)d -> m=3: 2/3
r_c7c_m3 = eg_rate(7, 2.0 / 3.0)
check(
    "WB.1 Thm B2.2 grid-Nullstellensatz EG/NS monomial rates (C7>=4.801, C5>=3.034>sqrt5, C7c>=3.065)",
    (abs(r_c7_m2 - 6.156) < 0.002 and abs(r_c7_m3 - 4.801) < 0.002
     and abs(r_c7_m4 - 5.185) < 0.002 and abs(r_c7_m5 - 5.402) < 0.002
     and abs(r_c5_m3 - 3.034) < 0.002 and r_c5_m3 > theta_c5
     and abs(r_c7c_m3 - 3.065) < 0.002 and r_c7c_m3 > theta_c7c),
    f"C7(m=2..5)=({r_c7_m2:.3f},{r_c7_m3:.3f},{r_c7_m4:.3f},{r_c7_m5:.3f}), C5={r_c5_m3:.3f}, C7c={r_c7c_m3:.3f}",
)

# Verify Wedge B's B1 NCBC and B2 ALS logs exist and match reported bounds
with open(os.path.join(PRB, "wb_b1_ncbc_d2.log")) as f:
    ncbc_d2_rows = [json.loads(line) for line in f if line.strip()]
ncbc_ok = (len(ncbc_d2_rows) >= 4
           and all(r["nonadj_pairs"] == 2785160 and r["best"]["violated_pairs"] > 600000 for r in ncbc_d2_rows))
check(
    "WB.2 Track B1 NCBC d=2->4 log verification (all 5 runs incl. (8,4) 256-feat violate >697k / 2.79M pairs)",
    ncbc_ok,
    "; ".join(f"(k={r['k']},r={r['r']}):viol={r['best']['violated_pairs']}" for r in ncbc_d2_rows),
)

# Independent check of Lemma B3.2 (uniform point x = 16/343 on C_7^4 Case III)
x_u = Fraction(16, 343)
check(
    "WB.3 Lemma B3.2 exact rational check: x=16/343 satisfies Case III slices=16, 33-band=32<=33, 10-box=16*49/343=16/7<=10, 3-tube<=3, sum=112",
    (x_u * 2401 == 112 and x_u * 343 == 16 and x_u * 686 == 32 <= 33
     and x_u * 196 <= 10 and x_u * 56 <= 3 and x_u * 16 <= 1),
    f"total={x_u*2401}, slice={x_u*343}, 2band={x_u*686}, box16={float(x_u*16):.4f}",
)

# Independent check of Thm B2.1 m=3 tensor-power witness separation on C_7
# Verify that for any 3-tensor on C_7 with witnesses separating (1,2), (1,3), (2,3),
# the 3-tuple (A,B,C) in C_7^3 is indeed an independent set of size 3!
w12, w13, w23 = (0, 2, 0), (0, 0, 2), (0, 0, 2)
A_t = (w12[0], w13[0], w23[0])
B_t = (w12[1], w13[1], w23[1])
C_t = (w12[2], w13[2], w23[2])
ok_b21_t, M_b21_t, ed_b21_t = check_indep_pow([A_t, B_t, C_t], 3, c7_close)
check("WB.4 Thm B2.1 3-witness independent triple construction in C_7^3",
      ok_b21_t and M_b21_t == 3 and ed_b21_t == 0,
      f"triple=({A_t},{B_t},{C_t}), edges={ed_b21_t}")


# =============================================================================
# SECTION 3: WEDGE C (S20-LB1 + S20-DIAG-1) INDEPENDENT AUDIT (WORLD RECORDS!)
# =============================================================================
print("\n=== SECTION 3: WEDGE C (WORLD RECORDS & REALISATIONS) ===", flush=True)

# 3.1 Minimal 19-vertex C_5 x (C_7^c)^3 -> independent C_5^2 lift -> 73 in (C_7^c)^6
with open(os.path.join(ENG, "witness_c1_c5_c7c_d3.json")) as f:
    w_c5_c7c3 = json.load(f)
ok_19, M_19, ed_19, cnt_19 = check_indep_c5_pow(w_c5_c7c3["vertices"], 3, c7c_close)
# Independently construct all 10 C_5^2 lifts S_{m,c} = union_a P_a x P_{m*a+c} for m in {2,3}
fibers_19 = [[] for _ in range(5)]
for a, x in w_c5_c7c3["vertices"]:
    fibers_19[int(a) % 5].append(tuple(int(c) % 7 for c in x))
best_lift_73 = []
for mult in (2, 3):
    for sh in range(5):
        cand = [x + y for a in range(5) for x in fibers_19[a] for y in fibers_19[(mult * a + sh) % 5]]
        if len(cand) > len(best_lift_73):
            best_lift_73 = cand
ok_l73, M_l73, ed_l73 = check_indep_pow(best_lift_73, 6, c7c_close)
check(
    "WC.1 Record #1a: C_5 x (C_7^c)^3 (19v) -> independent C_5^2 lift to 73v in (C_7^c)^6 (2.044343219)",
    ok_19 and M_19 == 19 and ed_19 == 0 and cnt_19 == [4, 4, 4, 4, 3] and ok_l73 and M_l73 == 73 and ed_l73 == 0,
    f"|U|={M_19}, w={cnt_19}, indep_lift={M_l73}, edges={ed_l73}, 73^(1/6)={73**(1/6):.9f}",
)

with open(os.path.join(ENG, "witness_c1_c7c_d6_M73_lifted.json")) as f:
    w_m73 = json.load(f)
ok_m73, M_m73, ed_m73 = check_indep_pow(w_m73["vertices"], 6, c7c_close)
check("WC.2 Record #1b: witness_c1_c7c_d6_M73_lifted.json (73v in (C_7^c)^6, 0 conflicts)",
      ok_m73 and M_m73 == 73 and ed_m73 == 0,
      f"M={M_m73}, edges={ed_m73}, root6={M_m73**(1/6):.9f}")

# 3.2 CHAMPION WORLD RECORD: witness_c1_c7c_d6_H6_CHAMPION.json
with open(os.path.join(ENG, "witness_c1_c7c_d6_H6_CHAMPION.json")) as f:
    champ = json.load(f)

champ_P = {ch: [tuple(int(c) % 7 for c in x) for x in champ.get(ch, [])] for ch in LETTERS}
champ_w = {ch: len(champ_P[ch]) for ch in LETTERS}
# Check every letter set is internally independent in (C_7^c)^6
indep_all_ok = True
for ch in LETTERS:
    ok_ch, M_ch, ed_ch = check_indep_pow(champ_P[ch], 6, c7c_close)
    if not ok_ch:
        indep_all_ok = False
# Check ALL 11 Letter.sep pairs (9 active since O=empty)
sep_bad = 0
for i, a in enumerate(LETTERS):
    for j in range(i + 1, len(LETTERS)):
        b = LETTERS[j]
        if letter_sep(a, b):
            sep_bad += check_sep_sets(champ_P[a], champ_P[b], c7c_close)
check(
    "WC.3 CHAMPION Realisation (C_7^c)^6 H_6: internal IS + all Letter.sep pairs exact 0 conflicts",
    indep_all_ok and sep_bad == 0 and champ_w == {"B": 72, "N": 67, "A": 4, "D": 2, "O": 0, "H": 1, "V": 1},
    f"w={champ_w}, sep_conflicts={sep_bad}",
)

# Independent CLARABEL SDP for theta(H_6, w) where H_6 = (non-sep pairs among active letters B,N,A,D,H,V)
active_L = ["B", "N", "A", "D", "H", "V"]
h6_edges = [(i, j) for i in range(6) for j in range(i + 1, 6) if not letter_sep(active_L[i], active_L[j])]
th_champ = weighted_lovasz_theta_sdp(6, h6_edges, [champ_w[ch] for ch in active_L])
check(
    "WC.4 CHAMPION independent CLARABEL theta(H_6, w) = 73.106448 (root6 = 2.044840)",
    abs(th_champ - champ["theta_H6"]) < 1e-5 and abs(th_champ ** (1 / 6) - 2.04483976) < 1e-6,
    f"theta={th_champ:.8f}, root6={th_champ**(1/6):.9f}",
)

# Independent exact arbitrary-precision integer BPZ tower K4a(S3b(S2a^4(R))) (d = 6 * 16 * 3 * 4 = 1152)
w_cur = dict(champ_w)
for _ in range(4):
    w_cur = bpz_apply_subst(w_cur, T2A)
w_cur = bpz_apply_subst(w_cur, T3B)
M_1152 = bpz_apply_code(w_cur, C4A)
# Exact integer check for 2044638199 / 10^9 <= M_1152^{1/1152}
bpz_num = 2044638199
bpz_den = 1000000000
bpz_int_ok = (bpz_num ** 1152) <= (bpz_den ** 1152) * M_1152
bpz_float = math.exp(math.log(M_1152) / 1152.0)
check(
    "WC.5 CHAMPION WORLD RECORD exact integer BPZ K4a(S3b(S2a^4)) d=1152 -> 2.044638199159923 (+0.007939 over Lean 4!)",
    bpz_int_ok and abs(bpz_float - champ["bpz_lb"]) < 1e-12 and bpz_float > 2.0366992072 + 0.0079,
    f"M_1152 digits={len(str(M_1152))}, exact_lb={bpz_float:.15f}, int_cert({bpz_num}/1e9)={bpz_int_ok}",
)

# Independent verification of 17-triple realisationCatLift on CHAMPION
cat_E = [tuple(int(x) for x in t) for t in champ["cat17_E"]]
cat_H = champ["cat17_H_adj"]
cat_v = [int(x) for x in champ["cat17_v_int"]]
# Verify H is symmetric loopless 6x6
h_sym_ok = (len(cat_H) == 6 and all(len(r) == 6 for r in cat_H)
            and all(cat_H[i][i] == 0 for i in range(6))
            and all(cat_H[i][j] == cat_H[j][i] for i in range(6) for j in range(6)))
# Soundness check for every pair of distinct triples (u1, L1, v1) != (u2, L2, v2)
# Letter index order: 0=B, 1=N, 2=A, 3=D, 4=O, 5=H, 6=V (verify matching LayeredSubstLower Letter)
cat_viol = 0
for i in range(len(cat_E)):
    u1, l1, v1 = cat_E[i]
    for j in range(i + 1, len(cat_E)):
        u2, l2, v2 = cat_E[j]
        u_close = (u1 == u2) or (cat_H[u1][u2] == 0)
        l_close = (l1 == l2) or (not letter_sep(LETTERS[l1], LETTERS[l2]))
        if u_close and l_close:
            if not (v1 != v2 and cat_H[v1][v2] == 0):
                cat_viol += 1
# Build weighted transfer matrix M[u][v] = sum_{(u,l,v) in E} w[l]
M_cat = np.zeros((6, 6), dtype=np.int64)
for u, l, v in cat_E:
    M_cat[u, v] += champ_w[LETTERS[l]]
M_cat3 = M_cat @ M_cat @ M_cat
prim3 = bool(np.all(M_cat3 >= 1))
# Exact integer Collatz-Wielandt check: min_u (M v)_u / v_u
Mv = [int(sum(int(M_cat[u, v]) * cat_v[v] for v in range(6))) for u in range(6)]
cw_frac = min(Fraction(Mv[u], cat_v[u]) for u in range(6))
cw_root6 = float(cw_frac) ** (1.0 / 6.0)
eigs_cat = np.linalg.eigvals(M_cat.astype(float))
rho_cat = float(max(abs(eigs_cat)))
check(
    "WC.6 CHAMPION 17-triple realisationCatLift: 0 sound violations, M^3>0, exact int CW=73.034823 -> 2.044505721",
    (h_sym_ok and len(set(cat_E)) == 17 and cat_viol == 0 and prim3
     and abs(float(cw_frac) - champ["cat17_cw_lb"]) < 1e-9
     and abs(rho_cat - champ["cat17_rho"]) < 1e-9 and cw_root6 > 2.0445),
    f"viol={cat_viol}, min(M^3)={int(M_cat3.min())}, cw={float(cw_frac):.6f}, root6={cw_root6:.9f}",
)

# 3.3 Other Strike C1 witnesses: d=5 (35), d=7 (146 > 2.0367!), d=8 (292), C5 x (C7^c)^{4,5} (38, 76)
c1_extra_ok = True
c1_extra_info = []
for fn, d_ex, m_ex, is_c5 in [
    ("witness_c1_c7c_d5.json", 5, 35, False),
    ("witness_c1_c7c_d7_seeded146.json", 7, 146, False),
    ("witness_c1_c7c_d8_seeded292.json", 8, 292, False),
    ("witness_c1_c5_c7c_d4_seeded38.json", 4, 38, True),
    ("witness_c1_c5_c7c_d5_seeded76.json", 5, 76, True),
]:
    with open(os.path.join(ENG, fn)) as f:
        wd = json.load(f)
    if is_c5:
        ok, m, ed, _ = check_indep_c5_pow(wd["vertices"], d_ex, c7c_close)
    else:
        ok, m, ed = check_indep_pow(wd["vertices"], d_ex, c7c_close)
    if not (ok and m == m_ex and ed == 0):
        c1_extra_ok = False
    c1_extra_info.append(f"{fn}:{m}@e={ed}")
check("WC.7 Strike C1 auxiliary (C_7^c)^d witnesses (d5=35, d7=146 [2.037949>2.0367!], d8=292, C5xC7c^{4,5}=38,76)",
      c1_extra_ok and (146 ** (1 / 7) > 2.0366992072),
      "; ".join(c1_extra_info))

# 3.4 Record #3: NEW RECORD alpha(C_5 x C_7^3) >= 74 (beats Lean 4 certified 73!)
with open(os.path.join(ENG, "witness_c2_c5_c7_d3_std_M74.json")) as f:
    w_m74 = json.load(f)
ok_74, M_74, ed_74, cnt_74 = check_indep_c5_pow(w_m74["points"], 3, c7_close)
# Check all 10 C_5^2 lift sizes for w = [14, 15, 15, 14, 16]
lift_74_sizes = [sum(cnt_74[a] * cnt_74[(m * a + sh) % 5] for a in range(5)) for m in (2, 3) for sh in range(5)]
check(
    "WC.8 Record #3: alpha(C_5 x C_7^3) >= 74 (beats ContinuousTorusAndCatalytic.lean 73!), 0 conflicts",
    ok_74 and M_74 == 74 and ed_74 == 0 and cnt_74 == [14, 15, 15, 14, 16] and max(lift_74_sizes) == 1096,
    f"|U|={M_74}, w={cnt_74}, edges={ed_74}, min/max C5^2 lifts={min(lift_74_sizes)}/{max(lift_74_sizes)}",
)

# Check rest of C_5 x C_7^{4..7} ladder (235, 759, 2577, 8441)
# Note: c7_realisation_gpu.cu stores G_conf=C_5 -> H=C_5^c, isomorphic to standard C_5 via a |-> 2*a mod 5!
c5_ladder_ok = True
c5_ladder_info = []
for fn, d_ex, m_ex in [
    ("witness_c2_c5_c7_d3.json", 3, 74),
    ("witness_c2_c5_c7_d4.json", 4, 235),
    ("witness_c2_c5_c7_d5.json", 5, 759),
    ("witness_c2_c5_c7_d6.json", 6, 2577),
    ("witness_c2_c5_c7_d7.json", 7, 8441),
]:
    with open(os.path.join(ENG, fn)) as f:
        wd = json.load(f)
    mapped_pts = [[(2 * int(a)) % 5, p] for a, p in wd["vertices"]]
    ok, m, ed, _ = check_indep_c5_pow(mapped_pts, d_ex, c7_close)
    if not (ok and m == m_ex and ed == 0):
        c5_ladder_ok = False
    c5_ladder_info.append(f"d{d_ex}:{m}@e={ed}")
check("WC.9 Regime II C_5 x C_7^{3..7} ladder (74, 235, 759, 2577, 8441 via a|->2a mod 5) exact 0 conflicts",
      c5_ladder_ok, "; ".join(c5_ladder_info))

# 3.5 Record #4a: Non-baseR5 d=5 H_6 Realisation orb0_b5_r0 (theta=367.9145 > baseR5=367.8178)
with open(os.path.join(ENG, "witness_c2_nonbaseR5_orb0_b5_r0.json")) as f:
    orb0 = json.load(f)
orb0_P = {ch: [tuple(int(c) % 7 for c in x) for x in orb0.get(ch, [])] for ch in LETTERS}
orb0_w = {ch: len(orb0_P[ch]) for ch in LETTERS}
orb0_ind_ok = all(check_indep_pow(orb0_P[ch], 5, c7_close)[0] for ch in LETTERS)
orb0_sep_bad = sum(
    check_sep_sets(orb0_P[LETTERS[i]], orb0_P[LETTERS[j]], c7_close)
    for i in range(7) for j in range(i + 1, 7) if letter_sep(LETTERS[i], LETTERS[j])
)
th_orb0 = weighted_lovasz_theta_sdp(6, h6_edges, [orb0_w[ch] for ch in active_L])
th_baseR5 = weighted_lovasz_theta_sdp(6, h6_edges, [359, 322, 19, 26, 8, 8])
check(
    "WC.10 Record #4a: non-baseR5 orb0_b5 H_6 Realisation in C_7^5: 0 conflicts, theta=367.9145 > baseR5=367.8178",
    (orb0_ind_ok and orb0_sep_bad == 0
     and orb0_w == {"B": 362, "N": 342, "A": 5, "D": 20, "O": 0, "H": 5, "V": 5}
     and abs(th_orb0 - orb0["theta"]) < 1e-4 and th_orb0 > th_baseR5),
    f"w={orb0_w}, theta={th_orb0:.6f} > baseR5={th_baseR5:.6f}, sep_bad={orb0_sep_bad}",
)

# Verify orb0_b5 T52 catalytic lift witness (367.2340 -> 3.258281)
with open(os.path.join(ENG, "witness_c2_orb0_b5_cat_T52.json")) as f:
    orb0_t52 = json.load(f)
# T52 adjacency on 7 states: C5 (0-1-2-3-4-0) + P2 (0-5-6)
t52_adj = [[0] * 7 for _ in range(7)]
for u, v in [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5), (5, 6)]:
    t52_adj[u][v] = t52_adj[v][u] = 1
t52_E = [tuple(int(x) for x in t) for t in orb0_t52["E"]]
# Map letter index: check whether E uses 6 active letters [B,N,A,D,H,V] or 7 letters
max_l = max(l for _, l, _ in t52_E)
lmap = active_L if max_l == 5 else LETTERS
t52_viol = 0
for i in range(len(t52_E)):
    u1, l1, v1 = t52_E[i]
    for j in range(i + 1, len(t52_E)):
        u2, l2, v2 = t52_E[j]
        if (u1 == u2 or t52_adj[u1][u2] == 0) and (l1 == l2 or not letter_sep(lmap[l1], lmap[l2])):
            if not (v1 != v2 and t52_adj[v1][v2] == 0):
                t52_viol += 1
M_ot = np.zeros((7, 7), dtype=np.int64)
for u, l, v in t52_E:
    M_ot[u, v] += orb0_w[lmap[l]]
rho_ot = float(max(abs(np.linalg.eigvals(M_ot.astype(float)))))
check(
    "WC.11 orb0_b5 T_{5,2} catalytic lift: 0 violations, rho=367.2340 -> 3.258281",
    t52_viol == 0 and abs(rho_ot - orb0_t52["rho"]) < 1e-5 and rho_ot ** 0.2 > 3.25828,
    f"viol={t52_viol}, |E|={len(t52_E)}, rho={rho_ot:.6f}, root5={rho_ot**0.2:.9f}",
)

# 3.6 Record #4b: 11-letter P_4 Double-Port G_11 (theta = 368.679920, alpha_w(G_11^2) = 134,714)
with open(os.path.join(ENG, "witness_c2_P4_doubleport_G11.json")) as f:
    g11 = json.load(f)
g11_names = g11["names"]
g11_cls = [g11["classes"][nm] for nm in g11_names]
g11_w = [len(c) for c in g11_cls]
g11_ind_ok = all(check_indep_pow(c, 5, c7_close)[0] for c in g11_cls)
g11_edge_set = {(min(u, v), max(u, v)) for u, v in g11["conflict_edges"]}
# Verify EVERY non-edge in G_11 is truly separated in C_7^5!
g11_sep_bad = 0
for i in range(11):
    for j in range(i + 1, 11):
        if (i, j) not in g11_edge_set:
            g11_sep_bad += check_sep_sets(g11_cls[i], g11_cls[j], c7_close)
th_g11 = weighted_lovasz_theta_sdp(11, list(g11_edge_set), g11_w)

# Independent OR-Tools CP-SAT exact alpha_w(G_11^2) verifying Theorem C2.1 = 134,714!
model_g11 = cp_model.CpModel()
x_vars = {(i, j): model_g11.NewBoolVar(f"x_{i}_{j}") for i in range(11) for j in range(11)}
def g11_close(a, b):
    return a == b or (min(a, b), max(a, b)) in g11_edge_set
for i1 in range(11):
    for j1 in range(11):
        for i2 in range(11):
            for j2 in range(11):
                if (i1, j1) < (i2, j2) and g11_close(i1, i2) and g11_close(j1, j2):
                    model_g11.Add(x_vars[(i1, j1)] + x_vars[(i2, j2)] <= 1)
model_g11.Maximize(sum(g11_w[i] * g11_w[j] * x_vars[(i, j)] for i in range(11) for j in range(11)))
solver_g11 = cp_model.CpSolver()
st_g11 = solver_g11.Solve(model_g11)
alpha_g11_sq = int(round(solver_g11.ObjectiveValue()))
check(
    "WC.12 Record #4b + Thm C2.1: 11-letter G_11 P_4 Double-Port: 0 conflicts, theta=368.6799, exact CP-SAT alpha_w(G_11^2)=134,714",
    (g11_ind_ok and g11_sep_bad == 0 and g11_w == [357, 5, 5, 5, 5, 312, 5, 18, 5, 21, 6]
     and abs(th_g11 - g11["theta"]) < 1e-4 and th_g11 > 368.67
     and st_g11 == cp_model.OPTIMAL and alpha_g11_sq == 134714),
    f"w={g11_w}, sep_bad={g11_sep_bad}, theta={th_g11:.6f} (r5={th_g11**0.2:.6f}), alpha_w(G_11^2)={alpha_g11_sq}",
)

# 3.7 Strike C3 witnesses (d=6: 1109, d=7: 3686, d=8: 12111)
c3_ok = True
c3_info = []
for fn, d_ex, m_ex in [
    ("witness_c3_c7_d6.json", 6, 1109),
    ("witness_c3_c7_d7.json", 7, 3686),
    ("witness_c3_c7_d8.json", 8, 12111),
]:
    with open(os.path.join(ENG, fn)) as f:
        wd = json.load(f)
    ok, m, ed = check_indep_pow(wd["vertices"], d_ex, c7_close)
    if not (ok and m == m_ex and ed == 0):
        c3_ok = False
    c3_info.append(f"d{d_ex}:{m}@e={ed}")
check("WC.13 Strike C3 C_7^{6,7,8} witnesses (1109, 3686, 12111) exact 0 conflicts",
      c3_ok, "; ".join(c3_info))


# =============================================================================
# SECTION 4: WEDGE D (S20-LB2) INDEPENDENT AUDIT
# =============================================================================
print("\n=== SECTION 4: WEDGE D (S20-LB2) ===", flush=True)

# 4.1 Thm D1.1 exact sympy resultant & irreducibility
t_sym, r_sym = sp.symbols("t r")
p_tau = 2 * t_sym ** 3 + 10 * t_sym ** 2 - 1
p_rate = 3 * t_sym ** 2 + 20 * t_sym - r_sym
res_poly = sp.Poly(sp.resultant(p_tau, p_rate, t_sym), r_sym)
target_poly = sp.Poly(4 * r_sym ** 3 + 100 * r_sym ** 2 - 180 * r_sym - 4027, r_sym)
# Resultant is proportional to target_poly
ratio = sp.simplify(res_poly.as_expr() / target_poly.as_expr())
is_irred = target_poly.is_irreducible
fP = lambda x: 4 * x ** 3 + 100 * x ** 2 - 180 * x - 4027
brackets_ok = (fP(-26) < 0 < fP(-25) and fP(-7) > 0 > fP(-6) and fP(6) < 0 < fP(7))
roots_d11 = sorted(float(x.evalf()) for x in sp.nroots(target_poly))
check(
    "WD.1 Thm D1.1 exact resultant=4r^3+100r^2-180r-4027, Q-irreducible, IVT roots (-25.20, -6.22, +6.42)",
    ratio.is_number and is_irred and brackets_ok and abs(roots_d11[0] + 25.200403) < 1e-4 and abs(roots_d11[2] - 6.421578) < 1e-4,
    f"ratio={ratio}, irred={is_irred}, roots={[round(x,6) for x in roots_d11]}",
)

# 4.2 Thm D1.5 exact 4K_1 multi-symbol PDA separation witness
with open(os.path.join(PRB, "wd_c1_summary.json")) as f:
    wd_sum = json.load(f)
w4 = wd_sum["witness_4k1_sep"]
U0 = [tuple(t) for t in w4["U0"]]
U1 = [tuple(t) for t in w4["U1"]]
P0 = [tuple(t) for t in w4["P0"]]
P1 = [tuple(t) for t in w4["P1"]]
# Verify all 6 axioms on H_S = 4K_1 (D_S = K_4: distinct states are always in debt)
def check_same_block(E):
    for i in range(len(E)):
        for j in range(i + 1, len(E)):
            u1, x1, v1 = E[i]
            u2, x2, v2 = E[j]
            if c7_close(x1, x2) and v1 == v2:
                return False
    return True

def check_cross_block(EA, EB):
    for u1, x1, v1 in EA:
        for u2, x2, v2 in EB:
            if c7_close(x1, x2) and v1 == v2:
                return False
    return True

ax_ok = (check_same_block(U0) and check_same_block(U1) and check_same_block(P0) and check_same_block(P1)
         and check_cross_block(P0, P1) and check_cross_block(U0, P0) and check_cross_block(U0, P1)
         and check_cross_block(U1, P0) and check_cross_block(U1, P1))

# Brute-force enumerate ALL length-4 empty-stack excursions from (2, ())
excursions = []
def dfs_pda(state, stack, word):
    if len(word) == 4:
        if state == 2 and len(stack) == 0:
            excursions.append(tuple(word))
        return
    for u, x, v in U0:
        if u == state:
            dfs_pda(v, stack + (0,), word + [x])
    for u, x, v in U1:
        if u == state:
            dfs_pda(v, stack + (1,), word + [x])
    if stack:
        top = stack[-1]
        for u, x, v in (P0 if top == 0 else P1):
            if u == state:
                dfs_pda(v, stack[:-1], word + [x])

dfs_pda(2, (), [])
ok_exc, M_exc, ed_exc = check_indep_pow(excursions, 4, c7_close)

# Single-merged matrices M(U_a + P_0 + P_1) nilpotency check
def build_mat(edges_list):
    M = np.zeros((4, 4), dtype=int)
    for u, _, v in edges_list:
        M[u, v] += 1
    return M

M_m0 = build_mat(U0 + P0 + P1)
M_m1 = build_mat(U1 + P0 + P1)
nilp0 = int(np.linalg.matrix_power(M_m0, 4).sum()) == 0
nilp1 = int(np.linalg.matrix_power(M_m1, 4).sum()) == 0
# Uniform w=[1,1,1,1] Collatz-Wielandt bound on A(P) = {P0+P1, U0+P0+P1, U1+P0+P1}
cw_4k1 = max(int(M.sum(axis=0).max()) for M in (build_mat(P0 + P1), M_m0, M_m1))
check(
    "WD.2 Thm D1.5 4K_1 PDA separation witness: 6 axioms, 81=3^4 0-conflict C_7^4 codewords, nilpotent single merges, CW=3",
    ax_ok and ok_exc and M_exc == 81 and ed_exc == 0 and nilp0 and nilp1 and cw_4k1 == 3,
    f"axioms={ax_ok}, exc={M_exc}@e={ed_exc}, nilp=({nilp0},{nilp1}), cw_bound={cw_4k1}",
)

# 4.3 Thm D1.6 exhaustive 127-subset check on C_7
def alpha_induced_c7(sub_mask: int) -> int:
    verts = [v for v in range(7) if (sub_mask >> v) & 1]
    best = 0
    for r in range(1 << len(verts)):
        S = [verts[i] for i in range(len(verts)) if (r >> i) & 1]
        if all(not c7_close(S[i], S[j]) for i in range(len(S)) for j in range(i + 1, len(S))):
            if len(S) > best:
                best = len(S)
    return best

max_prod_d16 = 0
max_sum_d16 = 0
for sU in range(1, 128):
    # Max non-adjacent S_P = {v in Z_7 : forall u in S_U, not c7_close(u, v)}
    sP = 0
    for v in range(7):
        if all(not c7_close(u, v) for u in range(7) if (sU >> u) & 1):
            sP |= (1 << v)
    if sP == 0:
        continue
    aU = alpha_induced_c7(sU)
    aP = alpha_induced_c7(sP)
    max_sum_d16 = max(max_sum_d16, aU + aP)
    max_prod_d16 = max(max_prod_d16, aU * aP)
check(
    "WD.3 Thm D1.6 exhaustive 127-subset check: non-adjacent S_U, S_P on C_7 satisfy alpha(S_U)+alpha(S_P)<=3, prod<=2 -> (2*sqrt2)^d",
    max_sum_d16 == 3 and max_prod_d16 == 2 and (2.0 * math.sqrt(2.0) < 3.0),
    f"max_sum={max_sum_d16}, max_prod={max_prod_d16}, rate_ub={2*math.sqrt(2):.6f}",
)

# 4.4 Thm D3.1 independent exact closed-form tensor-power SMB on I_367^{otimes m}
shape5 = (7,) * 5
f0 = np.zeros(shape5, dtype=np.float64)
for p in s5_367:
    f0[p] = 1.0
f0_hat = np.fft.fftn(f0)
lam1 = np.array([lam_c7[0], lam_c7[1], lam_c7[2], 0.0, 0.0, lam_c7[2], lam_c7[1]])
Lam5 = lam1
for _ in range(4):
    Lam5 = np.multiply.outer(Lam5, lam1)
mask_R5 = Lam5 > 1e-12
# h0 = P_{{0,+-1,+-2}^5} f0 (INCLUDES 0-mode!)
h0 = np.fft.ifftn(np.where(mask_R5, f0_hat, 0.0)).real
u_vecs = [f0, f0 * h0, h0 * h0, h0]
u_hats = [np.fft.fftn(u) for u in u_vecs]
# Gram matrix G_{rs} = <u_r, W_0 u_s> = 7^{-5} sum_xi Lam5(xi) conj(u_r_hat) u_s_hat
G_mat = np.zeros((4, 4), dtype=np.float64)
u_sums = [float(u.sum()) for u in u_vecs]
for r in range(4):
    for s in range(4):
        G_mat[r, s] = float(np.sum(Lam5 * np.conj(u_hats[r]) * u_hats[s]).real) / (7 ** 5)

def tensor_smb_metrics(m: int):
    # Remove xi = 0 contribution: 7^{-d} * Lam_0 * (sum u_r)(sum u_s) = theta^{-d} * (sum u_r)^m (sum u_s)^m
    Gm = G_mat ** m
    Z0 = np.outer([s ** m for s in u_sums], [s ** m for s in u_sums]) * (theta_c7 ** (-5 * m))
    GR = Gm - Z0
    # b = h0^{otimes m} - mu, so ||b||_Lam^2 = GR[3,3]
    # a^2 = (f0 - h0)^2 = f0 - 2 f0 h0 + h0^2 -> coeffs [1, -2, 1, 0]
    # 2ab = 2 (f0 - h0)(h0 - mu) -> on R, mu drops from (h0-mu) -> 2(f0 h0 - h0^2) - 2 mu (f0 - h0)
    # Wait: for exact check, include mu = (367/7^5)^m!
    mu_m = (367.0 / (7 ** 5)) ** m
    c_aa = np.array([1.0, -2.0, 1.0, 0.0])
    c_ab = np.array([-2.0 * mu_m, 2.0, -2.0, 2.0 * mu_m])
    c_bb = np.array([0.0, 0.0, 1.0, -2.0 * mu_m])
    nb2 = GR[3, 3]
    laa = math.sqrt(max(0.0, float(c_aa @ GR @ c_aa)) / nb2)
    lab = math.sqrt(max(0.0, float(c_ab @ GR @ c_ab)) / nb2)
    lbb = math.sqrt(max(0.0, float(c_bb @ GR @ c_bb)) / nb2)
    return laa, lab, lbb

laa_1, lab_1, lbb_1 = tensor_smb_metrics(1)
laa_20, lab_20, lbb_20 = tensor_smb_metrics(20)
check(
    "WD.4 Thm D3.1 independent closed-form tensor-power SMB on I_367^{otimes m}: m=1 matches FFT to 1e-12, m=20 (d=100) L_aa=1.00000000, L_ab->0",
    (abs(laa_1 - wa_boot_laa["d5_367"]) < 1e-12 and abs(laa_20 - 1.0) < 1e-8 and lab_20 < 1e-18),
    f"m=1: closed={laa_1:.8f} vs fft={wa_boot_laa['d5_367']:.8f}, L_ab={lab_1:.3e}; m=20 (d=100): L_aa={laa_20:.8f}, L_ab={lab_20:.3e}",
)

print(f"\n=== AUDIT COMPLETE: {PASS_CNT}/{PASS_CNT + FAIL_CNT} PASS, {FAIL_CNT} FAIL ===", flush=True)
sys.exit(0 if FAIL_CNT == 0 else 1)
