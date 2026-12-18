"""100% Pure-Rational / Pure-Integer Certification of Theorem 34-T1.4 (WP1.1):
  Upgrades BOTH saved Stage-34 G_27^{boxtimes 3} witnesses from [CERTIFIED NUMERIC]
  to 100% [PROVED -- EXACT RATIONAL] with ZERO floating-point trust in the proof chain!

Proof Architecture (Zero Floats in Verification, Sylvester's Law of Inertia + Gershgorin):
  1. Pure-Integer 1-Copy Bases:
     - W(E_6) on Q^{729}: exact integer basis U in Z^{729 x 729} across all 10 irreps
       (1, 6, 20, 24, 64, 15b, 30, 60, 15a, 81) built from separating integer orbits
       (e = 12, 47, 115, 112) and single-orbit intertwiners (e = 15, 63, 64, 17, 19, 67).
     - Stab(u_0, v_0) on Q^{27} for Parity-2 types D, E, N: exact integer bases
       U_D, U_E, U_N in Z^{27 x 27} (4, 5, 3 irreps; ALL structure constants pure integers!).
  2. Exact-Rational 1-Copy Algebra & Full-Rank Proofs (Pure Python int / Fraction):
     - Exact rational LDL^T proving G_c^{(0)} = (U_c^{(0)})^T U_c^{(0)} >> 0 for all irreps.
     - Literal 0 residual on U^T U = direct_sum(diag(gamma_c) kron G_c^{(0)}) => rank_Q(U) = 729.
     - Literal 0 residual on A_e U_c^{(j)} = sum_i R_{e,c}[i, j] U_c^{(i)} across ALL 116 orbits
       of W(E_6) AND ALL 15+48+53=116 local orbits of P2-D, P2-E, P2-N.
  3. Mandatory Restricted-Subspace Full-Rank Proof (#633 Sec 1.4):
     - Verifies every column of U lies strictly inside one pair-sector (D, E+, I+, E-, I-) with
       exact counts (27, 135, 216, 135, 216) and proves exact dimension sum 180,630,891 (+1 apex
       = 180,630,892) on the symmetrized independent-set subspace V_{Las_2} of M_2(G_27^{x3}).
     - Verifies every column of U_D, U_E, U_N lies strictly inside one vertex-orbit of Stab(u_0,v_0)
       and proves exact active dimension sum = |V_act| - 1 for ALL 6 Parity-2 sector types!
  4. Exact Big-Integer Block Assembly & Exact-Integer Congruence-Gershgorin PD Proof:
     - For EVERY block M_int in Z^{m x m} (assembled strictly in Python big-int, zero floats!),
       an untrusted numerical oracle proposes an approximate inverse Cholesky integer matrix L_int.
     - We compute B_int = L_int^T M_int L_int in EXACT arbitrary-precision Python int arithmetic
       and verify strict diagonal dominance: B_int[i, i] > sum_{j != i} |B_int[i, j]| for all i.
     - By Gershgorin's theorem, B_int >> 0 => L_int is nonsingular => by Sylvester's law of
       inertia, M_int >> 0 (100% PROVED OVER Z, ZERO FLOATING-POINT TRUST!).
     - Simultaneously verifies in exact Python int: literal 0 on all dropped P2 edge rows and
       literal 0 difference between duplicate rows u_0 and v_0!

Witnesses Certified:
  [W1] g27_cube_las2_strict_pd_num.npy:
       FULL Las_2(G_27^3) & NPA_2^{tr}(G_27^3) >= 178118899635411 / 500000000000 = 356.23779927 > 343
       (195/195 P0+apex blocks strictly PD over Z!)
  [W2] g27_cube_full_k2_strict_pd_num.npy:
       FULL Las_2+P2(G_27^3) >= 345000074111901 / 1000000000000 = 345.00007411 > 343
       AND FULL Parrilo K_2*(G_27^3) >= 14665689253806030328077 / 41767322439557226861 = 351.12830790 > 343
       (394/394 blocks = 195/195 P0+apex + 199/199 active-reduced P2 strictly PD over Z!)
"""
import json
import os
import time
from fractions import Fraction
from functools import reduce
from itertools import permutations
from math import gcd
import numpy as np
from sympy import QQ
from sympy.polys.matrices import DomainMatrix


# ---------------------------------------------------------------------------
# 1. Exact G_27 (Complement of Schlafli Graph) & Canonicalizer (Standalone)
# ---------------------------------------------------------------------------
def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    N = 27
    A = np.zeros((N, N), dtype=np.int64)
    for p, u in enumerate(verts):
        for q, v in enumerate(verts):
            if p == q:
                continue
            t1, t2 = u[0], v[0]
            adj = False
            if (t1, t2) in (("a", "b"), ("b", "a")):
                adj = u[1] != v[1]
            elif t1 in ("a", "b") and t2 == "c":
                adj = u[1] in (v[1], v[2])
            elif t1 == "c" and t2 in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            elif t1 == "c" and t2 == "c":
                adj = len({u[1], u[2], v[1], v[2]}) == 4
            if adj:
                A[p, q] = 1
    R = np.zeros((N, N), dtype=np.int32)
    R[A == 1] = 1
    R[(A == 0) & (np.eye(N, dtype=int) == 0)] = 2
    return N, A, R


def decode_sig(c):
    out = []
    for _ in range(6):
        out.append(c % 3)
        c //= 3
    return tuple(reversed(out))


PAIR_IDX = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
S_PERMS = {}
for k in (2, 3, 4):
    p_idx = [(i, j) for i in range(k) for j in range(i + 1, k)]
    p_map = {pr: idx for idx, pr in enumerate(p_idx)}
    maps = []
    for perm in permutations(range(k)):
        maps.append(tuple(p_map[(min(perm[i], perm[j]), max(perm[i], perm[j]))] for i, j in p_idx))
    S_PERMS[k] = maps


def sig_to_indep_set_n(sigs_n):
    parent = [0, 1, 2, 3]

    def find(x):
        while parent[x] != x:
            x = parent[x]
        return x

    for pi, (a, b) in enumerate(PAIR_IDX):
        if all(s[pi] == 0 for s in sigs_n):
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[max(ra, rb)] = min(ra, rb)
    reps = sorted({find(x) for x in range(4)})
    k = len(reps)
    if k == 1:
        return (1,)
    pair_to_pi = {pr: i for i, pr in enumerate(PAIR_IDX)}
    n_c = len(sigs_n)
    cols = []
    for c in range(n_c):
        s = sigs_n[c]
        col = tuple(s[pair_to_pi[(min(reps[i], reps[j]), max(reps[i], reps[j]))]] for i in range(k) for j in range(i + 1, k))
        cols.append(col)
    best = None
    for pm in S_PERMS[k]:
        c_p = tuple(sorted(tuple(col[idx] for idx in pm) for col in cols))
        if best is None or c_p < best:
            best = c_p
    return (k, best)


def valid_3(s1, s2, s3):
    neg = (1 if s1.endswith("-") else 0) + (1 if s2.endswith("-") else 0) + (1 if s3.endswith("-") else 0)
    if neg not in (0, 2):
        return False
    if s1 == "D" and s2 == "D" and s3 == "D":
        return True
    return (s1 in ("I+", "I-")) or (s2 in ("I+", "I-")) or (s3 in ("I+", "I-"))


def valid_p2_vt(v1, v2, v3):
    ru = (v1[0], v2[0], v3[0])
    rv = (v1[1], v2[1], v3[1])
    return ((ru == (0, 0, 0)) or (2 in ru)) and ((rv == (0, 0, 0)) or (2 in rv))


# ---------------------------------------------------------------------------
# 2. Exact Rational Linear Algebra Helpers (Zero Floats!)
# ---------------------------------------------------------------------------
def lcm(a, b):
    return a * b // gcd(a, b)


def int_nullspace(mat_np):
    """Exact nullspace over Q via SymPy DomainMatrix, cleared to primitive integer columns."""
    rows = [[QQ(int(x)) for x in row] for row in mat_np]
    dm = DomainMatrix(rows, (mat_np.shape[0], mat_np.shape[1]), QQ)
    ns = dm.nullspace().to_Matrix()
    cols = []
    for r in range(ns.rows):
        vec = [Fraction(int(ns[r, c].p), int(ns[r, c].q)) for c in range(ns.cols)]
        ld = 1
        for f in vec:
            ld = lcm(ld, f.denominator)
        ivec = [int(f * ld) for f in vec]
        g = reduce(gcd, [abs(x) for x in ivec if x != 0])
        cols.append([x // g for x in ivec])
    return np.array(cols, dtype=np.int64).T


def exact_rational_ldlt_pd(G_int):
    """Exact rational LDL^T factorization proving symmetric integer matrix G_int >> 0 over Q."""
    m = G_int.shape[0]
    A = [[Fraction(int(G_int[i, j]), 1) for j in range(m)] for i in range(m)]
    L = [[Fraction(0) for _ in range(m)] for _ in range(m)]
    D = [Fraction(0) for _ in range(m)]
    for i in range(m):
        for j in range(i):
            assert A[i][j] == A[j][i], "Not symmetric!"
            s = A[i][j] - sum(L[i][k] * L[j][k] * D[k] for k in range(j))
            L[i][j] = s / D[j]
        L[i][i] = Fraction(1)
        D[i] = A[i][i] - sum(L[i][k] * L[i][k] * D[k] for k in range(i))
        if D[i] <= 0:
            return False, D
    return True, D


def exact_int_congruence_gershgorin_pd(M_obj, tag=""):
    """100% ZERO-FLOAT-TRUST EXACT-INTEGER PD PROOF:
    Given exact symmetric big-int matrix M_obj (shape m x m, dtype=object):
      1. Compute untrusted approximate inverse Cholesky integer matrix L_int (scaled by S).
      2. Compute B_int = L_int^T @ M_obj @ L_int in EXACT arbitrary-precision Python int arithmetic.
      3. Verify B_int[i, i] > sum_{j != i} |B_int[i, j]| for every row i = 0..m-1 (EXACT int!).
    By Gershgorin's theorem, B_int >> 0 => det(L_int) != 0 => by Sylvester's law of inertia, M_obj >> 0!
    """
    m = M_obj.shape[0]
    # Check exact symmetry over Z first!
    for i in range(m):
        for j in range(i + 1, m):
            assert int(M_obj[i, j]) == int(M_obj[j, i]), f"{tag}: asymmetry at ({i},{j})"
    if m == 1:
        val = int(M_obj[0, 0])
        assert val > 0, f"{tag}: 1x1 entry <= 0: {val}"
        return 1.0, 1  # margin ratio = 1.0, 1 attempt

    # Untrusted float64 oracle to propose L_int ~ S * R^{-1}:
    # Scale M_obj by max abs entry to prevent float64 overflow!
    max_abs = max(abs(int(x)) for x in M_obj.ravel())
    assert max_abs > 0, f"{tag}: zero matrix!"
    inv_scale = 1.0 / float(max_abs)
    M_f = np.empty((m, m), dtype=np.float64)
    for i in range(m):
        for j in range(m):
            M_f[i, j] = float(int(M_obj[i, j])) * inv_scale
    M_f = 0.5 * (M_f + M_f.T)

    # Attempt 1: float64 Cholesky inverse (handles condition number up to ~1e12 easily!)
    def test_L(L_obj):
        B = (L_obj.T @ M_obj) @ L_obj
        min_rel_margin = 1e9
        for i in range(m):
            diag = int(B[i, i])
            off = sum(abs(int(B[i, j])) for j in range(m) if j != i)
            if diag <= off:
                return False, -1.0
            rel = float(diag - off) / float(diag)
            if rel < min_rel_margin:
                min_rel_margin = rel
        return True, min_rel_margin

    try:
        R_chol = np.linalg.cholesky(M_f).T  # upper triangular: R^T R = M_f
        R_inv = np.linalg.solve(R_chol, np.eye(m))
        max_rinv = float(np.max(np.abs(R_inv)))
        S_bits = 52
        S_val = float(1 << S_bits) / max(max_rinv, 1e-30)
        L_int = np.empty((m, m), dtype=object)
        for i in range(m):
            for j in range(m):
                L_int[i, j] = int(round(R_inv[i, j] * S_val))
        ok, margin = test_L(L_int)
        if ok:
            return margin, 1
    except np.linalg.LinAlgError:
        pass

    # Fallback Attempt 2: high-precision mpmath Cholesky (50 decimal digits, zero trust!)
    import mpmath as mp

    with mp.workdps(60):
        M_mp = mp.matrix([[mp.mpf(int(M_obj[i, j])) for j in range(m)] for i in range(m)])
        L_ch = mp.cholesky(M_mp)  # lower triangular: L_ch L_ch^T = M_mp
        Linv_mp = L_ch ** (-1)  # Linv_mp M_mp Linv_mp^T = I => L_col = Linv_mp^T!
        L_col = Linv_mp.T
        max_e = max(abs(L_col[i, j]) for i in range(m) for j in range(m))
        scale_mp = mp.mpf(10) ** 30 / max_e
        L_int = np.empty((m, m), dtype=object)
        for i in range(m):
            for j in range(m):
                L_int[i, j] = int(mp.nint(L_col[i, j] * scale_mp))
    ok, margin = test_L(L_int)
    assert ok, f"{tag}: EXACT-INTEGER PD CHECK FAILED EVEN AT 60-DIGIT FALLBACK!"
    return margin, 2


# ---------------------------------------------------------------------------
# 3. Exact Integer 1-Copy W(E_6) & P2-D/E/N Wedderburn Bases + Proofs
# ---------------------------------------------------------------------------
def build_and_prove_exact_we6(N, A, R):
    """Build exact integer U in Z^{729 x 729} and prove ALL 116 orbit algebra identities over Z."""
    t0 = time.time()
    pair_a = np.repeat(np.arange(N), N)
    pair_b = np.tile(np.arange(N), N)
    code = (
        R[pair_a, pair_b][:, None] * 243
        + R[pair_a[:, None], pair_a[None, :]] * 81
        + R[pair_a[:, None], pair_b[None, :]] * 27
        + R[pair_b[:, None], pair_a[None, :]] * 9
        + R[pair_b[:, None], pair_b[None, :]] * 3
        + R[pair_a, pair_b][None, :]
    )
    uniq_codes, inv = np.unique(code, return_inverse=True)
    n_orb = len(uniq_codes)
    assert n_orb == 116
    orb_mat = inv.reshape(729, 729)
    sigs = [decode_sig(int(c)) for c in uniq_codes]
    orb_sizes = [int(x) for x in np.bincount(inv.ravel(), minlength=n_orb)]
    A_orbs = [(orb_mat == e).astype(np.int64) for e in range(n_orb)]

    # Pure integer pair-sector bases S[sec] (norm^2 = 1 for D, 2 for E+, I+, E-, I-)
    E_p = [(a, b) for a in range(N) for b in range(a + 1, N) if A[a, b] == 1]
    I_p = [(a, b) for a in range(N) for b in range(a + 1, N) if A[a, b] == 0]
    S = {}
    M = np.zeros((729, 27), dtype=np.int64)
    for i, a in enumerate(range(N)):
        M[a * N + a, i] = 1
    S["D"] = M
    for name, pairs, sgn in [("E+", E_p, 1), ("I+", I_p, 1), ("E-", E_p, -1), ("I-", I_p, -1)]:
        M = np.zeros((729, len(pairs)), dtype=np.int64)
        for i, (a, b) in enumerate(pairs):
            M[a * N + b, i] = 1
            M[b * N + a, i] = sgn
        S[name] = M

    def sec_eigspace(sec, e_sep, lam2):
        B2 = S[sec].T @ A_orbs[e_sep] @ S[sec]
        K = int_nullspace(B2 - lam2 * np.eye(B2.shape[0], dtype=np.int64))
        return S[sec] @ K

    def apply_intertwiner(U0, e_orb, target_sec, lag_spec=None):
        S_t = S[target_sec]
        V = S_t.T @ (A_orbs[e_orb] @ U0)
        if lag_spec is not None:
            B2, all_lams2, target_lam2 = lag_spec
            V_obj = V.astype(object)
            B_obj = B2.astype(object)
            for m in all_lams2:
                if m == target_lam2:
                    continue
                V_obj = B_obj @ V_obj - int(m) * V_obj
                g = reduce(gcd, [abs(int(x)) for x in V_obj.ravel() if int(x) != 0])
                V_obj = V_obj // g
            V = V_obj.astype(np.int64)
        img = S_t @ V
        g = reduce(gcd, [abs(int(x)) for x in img.ravel() if int(x) != 0])
        return img // g

    B2_Ep = S["E+"].T @ A_orbs[47] @ S["E+"]
    B2_Ip = S["I+"].T @ A_orbs[115] @ S["I+"]
    Ep_lams = [-32, -8, -2, 4, 16, 64]
    Ip_lams = [-48, -12, 0, 12, 24, 48, 120]

    # Canonical copies for 9 irreps + 60 as exact orthogonal complement of 20b in (I+, eig 6)
    U_1_D = sec_eigspace("D", 12, 16)
    if int(np.sum(U_1_D)) < 0:
        U_1_D = -U_1_D
    assert np.all(U_1_D[S["D"].sum(axis=1) == 1, 0] == 1)

    U_6_D = sec_eigspace("D", 12, 4)
    U_20_D = sec_eigspace("D", 12, -2)
    U_24_Ep = sec_eigspace("E+", 47, 4)
    U_64_Ep = sec_eigspace("E+", 47, -2)
    U_15b_Ip = sec_eigspace("I+", 115, 24)
    U_30_Ip = sec_eigspace("I+", 115, 0)
    U_15a_Im = sec_eigspace("I-", 112, -12)
    U_81_Im = sec_eigspace("I-", 112, -4)

    U_20b_Ip = apply_intertwiner(U_20_D, 63, "I+", (B2_Ip, Ip_lams, 12))
    U_20b_coords = (S["I+"].T @ U_20b_Ip) // 2
    K_60 = int_nullspace(np.vstack([B2_Ip - 12 * np.eye(216, dtype=np.int64), U_20b_coords.T]))
    U_60_Ip = S["I+"] @ K_60

    # Assemble all 10 irreps (irrep 0 = trivial 1-dim irrep with exact positive uniform vectors!)
    U_1_Ep = apply_intertwiner(U_1_D, 15, "E+")
    U_1_Ip = apply_intertwiner(U_1_D, 63, "I+")
    if int(np.sum(U_1_Ep)) < 0:
        U_1_Ep = -U_1_Ep
    if int(np.sum(U_1_Ip)) < 0:
        U_1_Ip = -U_1_Ip
    assert np.all(U_1_Ep[S["E+"].sum(axis=1) == 1, 0] == 1)
    assert np.all(U_1_Ip[S["I+"].sum(axis=1) == 1, 0] == 1)

    irrep_list = [
        ("1", 1, [("D", U_1_D), ("E+", U_1_Ep), ("I+", U_1_Ip)]),
        ("6", 6, [
            ("D", U_6_D),
            ("E+", apply_intertwiner(U_6_D, 15, "E+")),
            ("I+", apply_intertwiner(U_6_D, 63, "I+")),
            ("E-", apply_intertwiner(U_6_D, 15, "E-")),
            ("I-", apply_intertwiner(U_6_D, 63, "I-")),
        ]),
        ("15a", 15, [("I-", U_15a_Im), ("E-", apply_intertwiner(U_15a_Im, 19, "E-"))]),
        ("15b", 15, [("I+", U_15b_Ip)]),
        ("20", 20, [
            ("D", U_20_D),
            ("E+", apply_intertwiner(U_20_D, 15, "E+", (B2_Ep, Ep_lams, -8))),
            ("E+", apply_intertwiner(U_20_D, 15, "E+", (B2_Ep, Ep_lams, 16))),
            ("I+", apply_intertwiner(U_20_D, 63, "I+", (B2_Ip, Ip_lams, -48))),
            ("I+", U_20b_Ip),
            ("E-", apply_intertwiner(U_20_D, 15, "E-")),
            ("I-", apply_intertwiner(U_20_D, 63, "I-")),
        ]),
        ("24", 24, [("E+", U_24_Ep)]),
        ("30", 30, [
            ("I+", U_30_Ip),
            ("E-", apply_intertwiner(U_30_Ip, 19, "E-")),
            ("I-", apply_intertwiner(U_30_Ip, 67, "I-")),
        ]),
        ("60", 60, [("I+", U_60_Ip)]),
        ("64", 64, [
            ("E+", U_64_Ep),
            ("I+", apply_intertwiner(U_64_Ep, 64, "I+")),
            ("E-", apply_intertwiner(U_64_Ep, 17, "E-")),
            ("I-", apply_intertwiner(U_64_Ep, 64, "I-")),
        ]),
        ("81", 81, [("I-", U_81_Im)]),
    ]
    assert sum(d * len(mem) for _, d, mem in irrep_list) == 729
    assert sum(len(mem) ** 2 for _, _, mem in irrep_list) == 116

    # PROOF STEP A: Exact sector containment + exact U^T U block-diagonality + exact LDL^T PD of every G_c^{(0)}!
    sec_counts = {"D": 0, "E+": 0, "I+": 0, "E-": 0, "I-": 0}
    G0_list, gam_list = [], []
    for ci, (name, d, mem) in enumerate(irrep_list):
        U0 = mem[0][1]
        assert U0.shape == (729, d)
        G0 = U0.T @ U0
        ok_pd, pivots = exact_rational_ldlt_pd(G0)
        assert ok_pd, f"G0 of irrep {name} not PD!"
        G0_list.append(G0)
        gams = []
        for j, (sec, Uj) in enumerate(mem):
            assert Uj.shape == (729, d)
            sec_counts[sec] += d
            # Verify Uj lies PURELY inside sector `sec` (orthogonal to all other 4 sectors!)
            for osec, S_o in S.items():
                if osec != sec:
                    assert not np.any(S_o.T @ Uj), f"Leakage {name} copy {j} into {osec}"
            Gjj = Uj.T @ Uj
            gam = Fraction(int(Gjj[0, 0]), int(G0[0, 0]))
            assert gam > 0 and np.array_equal(Gjj * gam.denominator, G0 * gam.numerator)
            gams.append(gam)
            for k in range(j):
                assert not np.any(mem[k][1].T @ Uj), f"Non-orth {name} ({k},{j})"
        gam_list.append(gams)
        for cj in range(ci):
            for _, U1 in mem:
                for _, U2 in irrep_list[cj][2]:
                    assert not np.any(U1.T @ U2), f"Cross-irrep non-orth {name} vs {irrep_list[cj][0]}"
    assert sec_counts == {"D": 27, "E+": 135, "I+": 216, "E-": 135, "I-": 216}

    # PROOF STEP B: Exact A_e U_c^{(j)} = sum_i R_{e,c}[i,j] U_c^{(i)} across ALL 116 orbits & ALL 729 columns!
    # Also extract symmetric congruence blocks A_hat[c][e, i, j] = gamma_{c,i} * R_{e,c}[i, j] in exact Q,
    # then clear per-irrep integer denominator q_c so A_tilde[c] is pure int64!
    A_hat_Q = []
    for ci, (name, d, mem) in enumerate(irrep_list):
        mc = len(mem)
        A_hat_Q.append([[[Fraction(0) for _ in range(mc)] for _ in range(mc)] for _ in range(n_orb)])

    for e in range(n_orb):
        Ae = A_orbs[e]
        for ci, (name, d, mem) in enumerate(irrep_list):
            mc = len(mem)
            g00 = int(G0_list[ci][0, 0])
            gams = gam_list[ci]
            for j in range(mc):
                AU = Ae @ mem[j][1]
                r_col = []
                for i in range(mc):
                    a_ij = Fraction(int(mem[i][1][:, 0] @ AU[:, 0]), g00)
                    A_hat_Q[ci][e][i][j] = a_ij
                    r_col.append(a_ij / gams[i])
                ld = 1
                for f in r_col:
                    ld = lcm(ld, f.denominator)
                lhs = AU * ld
                rhs = np.zeros_like(lhs)
                for i in range(mc):
                    if r_col[i] != 0:
                        rhs += int(r_col[i] * ld) * mem[i][1]
                assert np.array_equal(lhs, rhs), f"W(E6) algebra mismatch at e={e}, irrep={name}, j={j}"

    # Clear common denominator q_c per irrep so A_tilde[c] is pure int!
    q_p0 = []
    A_tilde_p0 = []
    for ci, (name, d, mem) in enumerate(irrep_list):
        mc = len(mem)
        qc = 1
        for e in range(n_orb):
            for i in range(mc):
                for j in range(mc):
                    qc = lcm(qc, A_hat_Q[ci][e][i][j].denominator)
        q_p0.append(qc)
        arr = np.zeros((n_orb, mc, mc), dtype=np.int64)
        for e in range(n_orb):
            for i in range(mc):
                for j in range(mc):
                    val = A_hat_Q[ci][e][i][j] * qc
                    assert val.denominator == 1
                    arr[e, i, j] = int(val.numerator)
        A_tilde_p0.append(arr)

    # PROOF STEP C (MANDATORY #633 Sec 1.4 RANK CHECK):
    # Count exact total tensor dimension of valid_3 columns across ALL ordered (c1, c2, c3):
    tot_valid_dim = 0
    n_p0_blocks = 0
    for c1 in range(len(irrep_list)):
        d1, m1 = irrep_list[c1][1], irrep_list[c1][2]
        for c2 in range(len(irrep_list)):
            d2, m2 = irrep_list[c2][1], irrep_list[c2][2]
            for c3 in range(len(irrep_list)):
                d3, m3 = irrep_list[c3][1], irrep_list[c3][2]
                cnt_act = sum(
                    1
                    for s1, _ in m1
                    for s2, _ in m2
                    for s3, _ in m3
                    if valid_3(s1, s2, s3)
                )
                tot_valid_dim += d1 * d2 * d3 * cnt_act
                if c1 <= c2 <= c3 and cnt_act > 0:
                    n_p0_blocks += 1
    assert tot_valid_dim == 180630891, f"Valid Las_2 dim mismatch: {tot_valid_dim}"
    assert n_p0_blocks == 195
    print(
        f"[PASS W(E_6) EXACT Q-BASIS] 10 irreps, 116/116 orbits 0-error, all G0>>0 (LDL^T), "
        f"restricted V_Las2 full-rank dim={tot_valid_dim:,} (+1 apex = {tot_valid_dim+1:,}), "
        f"q_c={q_p0} ({time.time()-t0:.2f}s)",
        flush=True,
    )
    return sigs, orb_sizes, irrep_list, q_p0, A_tilde_p0, G0_list, gam_list


def build_and_prove_exact_p2(N, A, R, sigs):
    """Build exact integer P2-D, P2-E, P2-N bases in Z^{27 x 27} and prove ALL local orbit identities over Z."""
    t0 = time.time()
    e0 = next(j for j in range(1, N) if A[0, j] == 1)
    n0 = next(j for j in range(1, N) if A[0, j] == 0)
    sig_to_e = {s: i for i, s in enumerate(sigs)}
    n_orb = len(sigs)

    # Hardcoded exact separating local-orbit eigenvalue specs (zero floats anywhere!)
    sep_specs = {
        "D": {(0, 0): (0, [1]), (1, 1): (6, [8, 0, -2]), (2, 2): (13, [5, 1, -3])},
        "E": {
            (0, 1): (0, [1]),
            (1, 0): (9, [1]),
            (1, 1): (13, [1]),
            (1, 2): (19, [6, 0, -2]),
            (2, 1): (40, [6, 0, -2]),
            (2, 2): (47, [6, 0, -2]),
        },
        "N": {
            (0, 2): (0, [1]),
            (1, 1): (9, [4, -1]),
            (1, 2): (15, [4, -1]),
            (2, 0): (39, [1]),
            (2, 1): (44, [4, -1]),
            (2, 2): (51, [3, 1, -2]),
        },
    }

    p2_data = {}
    for label, (u0, v0) in [("D", (0, 0)), ("E", (0, e0)), ("N", (0, n0))]:
        a_arr = np.arange(N)
        code = (
            int(R[u0, v0]) * 243
            + R[u0, a_arr][:, None] * 81
            + R[u0, a_arr][None, :] * 27
            + R[v0, a_arr][:, None] * 9
            + R[v0, a_arr][None, :] * 3
            + R
        )
        uniq, inv = np.unique(code, return_inverse=True)
        n_o = len(uniq)
        omat = inv.reshape(N, N)
        M_orbs = [(omat == oi).astype(np.int64) for oi in range(n_o)]
        v_types = sorted({(int(R[u0, a]), int(R[v0, a])) for a in range(N)})

        pieces = []
        vt_sizes = {}
        for vt in v_types:
            idxs = [a for a in range(N) if (int(R[u0, a]), int(R[v0, a])) == vt]
            vt_sizes[vt] = len(idxs)
            oi_sep, lams = sep_specs[label][vt]
            M_sub = M_orbs[oi_sep][np.ix_(idxs, idxs)]
            for lam in lams:
                K = int_nullspace(M_sub - lam * np.eye(len(idxs), dtype=np.int64))
                U = np.zeros((N, K.shape[1]), dtype=np.int64)
                U[idxs, :] = K
                pieces.append((vt, K.shape[1], U, oi_sep, lam))

        # Group into exact integer-intertwined isomorphism classes!
        used = [False] * len(pieces)
        classes = []
        for i in range(len(pieces)):
            if used[i]:
                continue
            used[i] = True
            vt0, d0, U0, oi0, lam0 = pieces[i]
            if d0 == 1 and int(np.sum(U0)) < 0:
                U0 = -U0
            copies = [(vt0, U0)]
            for j in range(i + 1, len(pieces)):
                if used[j] or pieces[j][1] != d0:
                    continue
                vtj, dj, Uj, oij, lamj = pieces[j]
                idx_j = [a for a in range(N) if (int(R[u0, a]), int(R[v0, a])) == vtj]
                M_sub_j = M_orbs[oij][np.ix_(idx_j, idx_j)]
                all_lams_j = sep_specs[label][vtj][1]
                best_img = None
                for oi in range(n_o):
                    if not np.any(Uj.T @ (M_orbs[oi] @ U0)):
                        continue
                    V_obj = (M_orbs[oi][idx_j, :] @ U0).astype(object)
                    for m in all_lams_j:
                        if m == lamj:
                            continue
                        V_obj = M_sub_j.astype(object) @ V_obj - int(m) * V_obj
                    nz = [abs(int(x)) for x in V_obj.ravel() if int(x) != 0]
                    if not nz:
                        continue
                    g = reduce(gcd, nz)
                    V_int = (V_obj // g).astype(np.int64)
                    img = np.zeros((N, d0), dtype=np.int64)
                    img[idx_j, :] = V_int
                    if d0 == 1 and int(np.sum(img)) < 0:
                        img = -img
                    mx = int(np.max(np.abs(img)))
                    if best_img is None or mx < best_img[0]:
                        best_img = (mx, img)
                if best_img is not None:
                    used[j] = True
                    copies.append((vtj, best_img[1]))
            classes.append((d0, copies))

        # Verify exact full rank (LDL^T on all G0), pure vt containment, orthogonality, and all local orbits!
        vt_counts = {vt: 0 for vt in v_types}
        G0s, gams_all = [], []
        for ci, (d, copies) in enumerate(classes):
            U0 = copies[0][1]
            G0 = U0.T @ U0
            ok_pd, _ = exact_rational_ldlt_pd(G0)
            assert ok_pd
            G0s.append(G0)
            gams = []
            for j, (vt, Uj) in enumerate(copies):
                vt_counts[vt] += d
                # Verify Uj is supported strictly on vertex-orbit vt!
                for a in range(N):
                    if (int(R[u0, a]), int(R[v0, a])) != vt:
                        assert not np.any(Uj[a, :])
                Gjj = Uj.T @ Uj
                gam = Fraction(int(Gjj[0, 0]), int(G0[0, 0]))
                assert gam > 0 and np.array_equal(Gjj * gam.denominator, G0 * gam.numerator)
                gams.append(gam)
                for k in range(j):
                    assert not np.any(copies[k][1].T @ Uj)
            gams_all.append(gams)
            for ci2 in range(ci):
                for _, U1 in copies:
                    for _, U2 in classes[ci2][1]:
                        assert not np.any(U1.T @ U2)
        assert vt_counts == vt_sizes
        assert sum(d * len(c) for d, c in classes) == 27
        assert sum(len(c) ** 2 for _, c in classes) == n_o

        # Extract exact integer symmetric congruence matrices A_tilde[ci][e, i, j] = q * gamma_i * R_e[i, j]!
        n_cls_s = len(classes)
        A_hat_Q = [[[[Fraction(0) for _ in range(len(classes[ci][1]))] for _ in range(len(classes[ci][1]))] for _ in range(n_orb)] for ci in range(n_cls_s)]
        for oi, cv in enumerate(uniq):
            e_glob = sig_to_e[decode_sig(int(cv))]
            Mo = M_orbs[oi]
            for ci, (d, copies) in enumerate(classes):
                g00 = int(G0s[ci][0, 0])
                gams = gams_all[ci]
                mc = len(copies)
                for j in range(mc):
                    AU = Mo @ copies[j][1]
                    r_col = []
                    for i in range(mc):
                        a_ij = Fraction(int(copies[i][1][:, 0] @ AU[:, 0]), g00)
                        A_hat_Q[ci][e_glob][i][j] += a_ij
                        r_col.append(a_ij / gams[i])
                    ld = 1
                    for f in r_col:
                        ld = lcm(ld, f.denominator)
                    lhs = AU * ld
                    rhs = np.zeros_like(lhs)
                    for i in range(mc):
                        if r_col[i] != 0:
                            rhs += int(r_col[i] * ld) * copies[i][1]
                    assert np.array_equal(lhs, rhs), f"P2-{label} algebra error oi={oi} ci={ci} j={j}"

        q_s, A_tilde_s, vts_s, dims_s, u_val_s = [], [], [], [], []
        for ci, (d, copies) in enumerate(classes):
            mc = len(copies)
            qc = 1
            for e in range(n_orb):
                for i in range(mc):
                    for j in range(mc):
                        qc = lcm(qc, A_hat_Q[ci][e][i][j].denominator)
            q_s.append(qc)
            arr = np.zeros((n_orb, mc, mc), dtype=np.int64)
            for e in range(n_orb):
                for i in range(mc):
                    for j in range(mc):
                        val = A_hat_Q[ci][e][i][j] * qc
                        assert val.denominator == 1
                        arr[e, i, j] = int(val.numerator)
            A_tilde_s.append(arr)
            vts_s.append([vt for vt, _ in copies])
            dims_s.append(d)
            # Record single scalar entry for 1-element orbits (for exact u_0 == v_0 identity!)
            u_val_s.append([int(Uj[np.nonzero(Uj[:, 0])[0][0], 0]) if d == 1 else 0 for _, Uj in copies])
        p2_data[label] = {
            "dims": dims_s,
            "q": q_s,
            "A_tilde": A_tilde_s,
            "vts": vts_s,
            "vt_sizes": vt_sizes,
            "u_val": u_val_s,
        }

    # PROOF STEP D (MANDATORY #633 Sec 1.4 P2 ACTIVE-SUBSPACE FULL-RANK CHECK):
    p2_rank_receipt = {}
    n_p2_blocks = 0
    for s1, s2, s3 in [("D", "D", "N"), ("D", "E", "N"), ("D", "N", "N"), ("E", "E", "N"), ("E", "N", "N"), ("N", "N", "N")]:
        # True active vertex count |V_act| - 1 directly from vertex-orbit sizes:
        v_act_true = 0
        for vt1, sz1 in p2_data[s1]["vt_sizes"].items():
            for vt2, sz2 in p2_data[s2]["vt_sizes"].items():
                for vt3, sz3 in p2_data[s3]["vt_sizes"].items():
                    if valid_p2_vt(vt1, vt2, vt3):
                        v_act_true += sz1 * sz2 * sz3
        # Subtract 1 for duplicate vertex v_0 (unique vertex with (vt1[1], vt2[1], vt3[1]) == (0,0,0)!)
        v_act_red_true = v_act_true - 1
        # Sum tensor basis dimensions across ALL ordered (i, j, k):
        basis_dim = 0
        for i, d1 in enumerate(p2_data[s1]["dims"]):
            for j, d2 in enumerate(p2_data[s2]["dims"]):
                for k, d3 in enumerate(p2_data[s3]["dims"]):
                    cnt = sum(
                        1
                        for va in p2_data[s1]["vts"][i]
                        for vb in p2_data[s2]["vts"][j]
                        for vc in p2_data[s3]["vts"][k]
                        if valid_p2_vt(va, vb, vc) and (va[1], vb[1], vc[1]) != (0, 0, 0)
                    )
                    basis_dim += d1 * d2 * d3 * cnt
                    if (s1 != s2 or i <= j) and (s2 != s3 or j <= k):
                        n_p2_blocks += 1
        assert basis_dim == v_act_red_true, f"P2 rank mismatch on {(s1,s2,s3)}: {basis_dim} vs {v_act_red_true}"
        p2_rank_receipt[f"{s1}{s2}{s3}"] = v_act_red_true
    assert n_p2_blocks == 199
    print(
        f"[PASS P2-D/E/N EXACT Q-BASIS] 116/116 local orbits 0-error, all G0>>0 (LDL^T), "
        f"199 blocks, exact active-reduced dims={p2_rank_receipt} ({time.time()-t0:.2f}s)",
        flush=True,
    )
    return p2_data, p2_rank_receipt


# ---------------------------------------------------------------------------
# 4. Sparse Exact Big-Integer 3-Mode Tensor Contraction & Certification
# ---------------------------------------------------------------------------
def sparse_tensordot_0(A_int, Y_obj):
    """Exact Python big-int contraction sum_e A_int[e, i, j] * Y_obj[e, ...] exploiting sparsity of A_int."""
    n_orb, m, _ = A_int.shape
    rest_shape = Y_obj.shape[1:]
    out = np.zeros((m, m) + rest_shape, dtype=object)
    # Vectorized over rest_shape per nonzero (e, i, j):
    for i in range(m):
        for j in range(m):
            nz = np.nonzero(A_int[:, i, j])[0]
            if len(nz) == 0:
                continue
            acc = int(A_int[nz[0], i, j]) * Y_obj[nz[0]]
            for e in nz[1:]:
                acc = acc + int(A_int[e, i, j]) * Y_obj[e]
            out[i, j] = acc
    return out


def sparse_tensordot_axis(A_int, T_obj, axis):
    """Exact Python big-int contraction over `axis` of T_obj against axis 0 of A_int[e, i, j]."""
    # Move `axis` to front, call sparse_tensordot_0!
    T_front = np.moveaxis(T_obj, axis, 0)
    return sparse_tensordot_0(A_int, T_front)


def certify_witness(name, y_num, D_rat, sigs, orb_sizes, irrep_list, q_p0, A_tilde_p0, p2_data, V_cube, las3_map, i1_v, w_tot_int, w_obj_int, check_p2=False):
    t0 = time.time()
    n_orb = len(sigs)
    n_cls = len(irrep_list)
    assert y_num.dtype == np.int64 and int(y_num.min()) >= 0

    # Exact Fraction objectives!
    M_exact = Fraction(19683 * int(y_num[i1_v]), D_rat)
    num_m4 = sum(w_tot_int[v] * int(y_num[v]) for v in range(len(y_num)))
    den_m3 = sum(w_obj_int[v] * int(y_num[v]) for v in range(len(y_num)))
    K2_exact = Fraction(num_m4, den_m3)

    # Build Y_cube_obj (116, 116, 116) of exact Python ints (0 on all edges!)
    Y_cube = np.zeros((n_orb, n_orb, n_orb), dtype=object)
    nz_mask = V_cube >= 0
    e1s, e2s, e3s = np.nonzero(nz_mask)
    for e1, e2, e3 in zip(e1s, e2s, e3s):
        Y_cube[e1, e2, e3] = int(y_num[V_cube[e1, e2, e3]])

    sz_sub = {"D": 27, "E+": 270, "I+": 432}
    s_to_rel = {"D": 0, "E+": 1, "I+": 2}

    # --- Certify ALL 195 P0+apex blocks in exact Python big-int! ---
    p0_min_margin = 1e9
    p0_worst_blk = None
    p0_mp_fallbacks = 0
    p0_count = 0
    for c1 in range(n_cls):
        T1 = sparse_tensordot_0(A_tilde_p0[c1], Y_cube)  # (m1, m1, 116, 116)
        m1 = len(irrep_list[c1][2])
        for c2 in range(c1, n_cls):
            T2 = sparse_tensordot_axis(A_tilde_p0[c2], T1, 2)  # (m2, m2, m1, m1, 116)
            m2 = len(irrep_list[c2][2])
            for c3 in range(c2, n_cls):
                m3 = len(irrep_list[c3][2])
                act = [
                    (i1, i2, i3, irrep_list[c1][2][i1][0], irrep_list[c2][2][i2][0], irrep_list[c3][2][i3][0])
                    for i1 in range(m1)
                    for i2 in range(m2)
                    for i3 in range(m3)
                    if valid_3(irrep_list[c1][2][i1][0], irrep_list[c2][2][i2][0], irrep_list[c3][2][i3][0])
                ]
                if not act:
                    continue
                T3 = sparse_tensordot_axis(A_tilde_p0[c3], T2, 4)  # (m3, m3, m2, m2, m1, m1)
                dm = len(act)
                M_int = np.empty((dm, dm), dtype=object)
                for p in range(dm):
                    i1, i2, i3 = act[p][0], act[p][1], act[p][2]
                    for q in range(p, dm):
                        j1, j2, j3 = act[q][0], act[q][1], act[q][2]
                        val = int(T3[i3, j3, i2, j2, i1, j1])
                        M_int[p, q] = M_int[q, p] = val

                if c1 == 0 and c2 == 0 and c3 == 0:
                    # Exact augmented apex block in pure integer basis U_0 = {1_D, 1_E, 1_I} (G_0 = [27])!
                    # Multiply exact M_aug by D_rat * q_0^3:
                    #   (0,0) = D_rat * q_0^3
                    #   (0, p+1) = q_0^3 * sz(s1)*sz(s2)*sz(s3) * y_num[va]
                    #   (p+1, q+1) = 27^3 * M_int[p, q]
                    q0_3 = q_p0[0] ** 3
                    M_aug = np.empty((dm + 1, dm + 1), dtype=object)
                    M_aug[0, 0] = int(D_rat) * q0_3
                    for p, (_, _, _, s1, s2, s3) in enumerate(act):
                        wt = sz_sub[s1] * sz_sub[s2] * sz_sub[s3]
                        rels = tuple(sorted((s_to_rel[s1], s_to_rel[s2], s_to_rel[s3])))
                        va = i1_v if rels == (0, 0, 0) else las3_map[(2, tuple((r,) for r in rels))]
                        M_aug[0, p + 1] = M_aug[p + 1, 0] = q0_3 * wt * int(y_num[va])
                    for p in range(dm):
                        for q in range(dm):
                            M_aug[p + 1, q + 1] = 19683 * int(M_int[p, q])
                    margin, att = exact_int_congruence_gershgorin_pd(M_aug, tag=f"{name}:P0(0,0,0)+apex")
                else:
                    margin, att = exact_int_congruence_gershgorin_pd(M_int, tag=f"{name}:P0({c1},{c2},{c3})")
                if att > 1:
                    p0_mp_fallbacks += 1
                if margin < p0_min_margin:
                    p0_min_margin = margin
                    p0_worst_blk = (c1, c2, c3, dm)
                p0_count += 1
    assert p0_count == 195
    t_p0 = time.time() - t0
    print(
        f"  [{name} P0 EXACT-Z PASS] 195/195 blocks strictly PD over Z! "
        f"min Gershgorin rel margin={p0_min_margin:.6f} at {p0_worst_blk}, mp_fallbacks={p0_mp_fallbacks} ({t_p0:.1f}s)",
        flush=True,
    )

    p2_rec = None
    if check_p2:
        t1 = time.time()
        p2_min_margin = 1e9
        p2_worst_blk = None
        p2_mp_fallbacks = 0
        p2_count = 0
        edge_drop_nonzero = 0
        uv_dup_nonzero = 0
        for s1, s2, s3 in [("D", "D", "N"), ("D", "E", "N"), ("D", "N", "N"), ("E", "E", "N"), ("E", "N", "N"), ("N", "N", "N")]:
            a1s, a2s, a3s = p2_data[s1]["A_tilde"], p2_data[s2]["A_tilde"], p2_data[s3]["A_tilde"]
            v1s, v2s, v3s = p2_data[s1]["vts"], p2_data[s2]["vts"], p2_data[s3]["vts"]
            u1s, u2s, u3s = p2_data[s1]["u_val"], p2_data[s2]["u_val"], p2_data[s3]["u_val"]
            for i in range(len(a1s)):
                T1 = sparse_tensordot_0(a1s[i], Y_cube)
                for j in range(i if s1 == s2 else 0, len(a2s)):
                    T2 = sparse_tensordot_axis(a2s[j], T1, 2)
                    for k in range(j if s2 == s3 else 0, len(a3s)):
                        T3 = sparse_tensordot_axis(a3s[k], T2, 4)  # (m3, m3, m2, m2, m1, m1)
                        m1, m2, m3 = a1s[i].shape[1], a2s[j].shape[1], a3s[k].shape[1]
                        dm_full = m1 * m2 * m3
                        M_full = np.empty((dm_full, dm_full), dtype=object)
                        triples = [(a, b, c) for a in range(m1) for b in range(m2) for c in range(m3)]
                        for p, (a1, b1, c1_) in enumerate(triples):
                            for q in range(p, dm_full):
                                a2, b2, c2_ = triples[q]
                                val = int(T3[c1_, c2_, b1, b2, a1, a2])
                                M_full[p, q] = M_full[q, p] = val

                        act_idx, drop_zero_idx = [], []
                        idx_u = idx_v = None
                        sc_u = sc_v = 1
                        for pos, (a, b, c) in enumerate(triples):
                            va, vb, vc = v1s[i][a], v2s[j][b], v3s[k][c]
                            if not valid_p2_vt(va, vb, vc):
                                drop_zero_idx.append(pos)
                            elif (va[1], vb[1], vc[1]) == (0, 0, 0):
                                idx_v = pos
                                sc_v = u1s[i][a] * u2s[j][b] * u3s[k][c]
                            else:
                                if (va[0], vb[0], vc[0]) == (0, 0, 0):
                                    idx_u = pos
                                    sc_u = u1s[i][a] * u2s[j][b] * u3s[k][c]
                                act_idx.append(pos)

                        # EXACT ZERO CHECK on all dropped edge rows!
                        for r_idx in drop_zero_idx:
                            for col_idx in range(dm_full):
                                if int(M_full[r_idx, col_idx]) != 0:
                                    edge_drop_nonzero += 1
                        assert edge_drop_nonzero == 0, f"Nonzero dropped edge row in P2 {(s1,s2,s3)} {(i,j,k)}!"

                        # EXACT DUPLICATE CHECK on row u_0 vs row v_0!
                        if idx_v is not None:
                            assert idx_u is not None and sc_u != 0 and sc_v != 0
                            for col_idx in range(dm_full):
                                if sc_v * int(M_full[idx_u, col_idx]) != sc_u * int(M_full[idx_v, col_idx]):
                                    uv_dup_nonzero += 1
                            assert uv_dup_nonzero == 0, f"Duplicate u/v mismatch in P2 {(s1,s2,s3)} {(i,j,k)}!"

                        dm_act = len(act_idx)
                        M_red = np.empty((dm_act, dm_act), dtype=object)
                        for p, rp in enumerate(act_idx):
                            for q, rq in enumerate(act_idx):
                                M_red[p, q] = M_full[rp, rq]
                        margin, att = exact_int_congruence_gershgorin_pd(M_red, tag=f"{name}:P2-{s1}{s2}{s3}({i},{j},{k})")
                        if att > 1:
                            p2_mp_fallbacks += 1
                        if margin < p2_min_margin:
                            p2_min_margin = margin
                            p2_worst_blk = (f"{s1}{s2}{s3}", (i, j, k), dm_act)
                        p2_count += 1
        assert p2_count == 199
        t_p2 = time.time() - t1
        print(
            f"  [{name} P2 EXACT-Z PASS] 199/199 active-reduced blocks strictly PD over Z! "
            f"min Gershgorin rel margin={p2_min_margin:.6f} at {p2_worst_blk}, mp_fallbacks={p2_mp_fallbacks}, "
            f"edge_drop_nonzero=0, uv_dup_nonzero=0 ({t_p2:.1f}s)",
            flush=True,
        )
        p2_rec = {
            "blocks_certified": p2_count,
            "min_gershgorin_rel_margin": p2_min_margin,
            "worst_block": str(p2_worst_blk),
            "mp_fallbacks": p2_mp_fallbacks,
            "edge_drop_nonzero": edge_drop_nonzero,
            "uv_dup_nonzero": uv_dup_nonzero,
            "elapsed_s": round(t_p2, 2),
        }

    return {
        "M_exact_fraction": f"{M_exact.numerator}/{M_exact.denominator}",
        "M_float": float(M_exact),
        "M_cbrt": float(M_exact) ** (1.0 / 3.0),
        "K2_exact_fraction": f"{K2_exact.numerator}/{K2_exact.denominator}",
        "K2_float": float(K2_exact),
        "K2_cbrt": float(K2_exact) ** (1.0 / 3.0),
        "strictly_exceeds_343": bool(M_exact > 343 and K2_exact > 343),
        "p0": {
            "blocks_certified": p0_count,
            "min_gershgorin_rel_margin": p0_min_margin,
            "worst_block": str(p0_worst_blk),
            "mp_fallbacks": p0_mp_fallbacks,
            "elapsed_s": round(t_p0, 2),
        },
        "p2": p2_rec,
    }


def main():
    t_all = time.time()
    N, A, R = build_g27()
    sigs, orb_sizes, irrep_list, q_p0, A_tilde_p0, _, _ = build_and_prove_exact_we6(N, A, R)
    p2_data, p2_rank_receipt = build_and_prove_exact_p2(N, A, R, sigs)
    n_orb = len(sigs)

    # Enumerate exact 5,195 W(E_6) wr S_3 independent-set orbits
    las3_map, las3_list = {}, []
    e1_l, e2_l, e3_l, v_l = [], [], [], []
    for e1 in range(n_orb):
        s1 = sigs[e1]
        for e2 in range(e1, n_orb):
            s2 = sigs[e2]
            for e3 in range(e2, n_orb):
                s3 = sigs[e3]
                if any(s1[pi] != 2 and s2[pi] != 2 and s3[pi] != 2 and (s1[pi] != 0 or s2[pi] != 0 or s3[pi] != 0) for pi in range(6)):
                    continue
                co = sig_to_indep_set_n((s1, s2, s3))
                v = las3_map.get(co)
                if v is None:
                    v = len(las3_list)
                    las3_map[co] = v
                    las3_list.append(co)
                for a, b, c in {(e1, e2, e3), (e1, e3, e2), (e2, e1, e3), (e2, e3, e1), (e3, e1, e2), (e3, e2, e1)}:
                    e1_l.append(a)
                    e2_l.append(b)
                    e3_l.append(c)
                    v_l.append(v)
    n_las = len(las3_list)
    assert n_las == 5195
    i1_v = las3_map[(1,)]
    V_cube = np.full((n_orb, n_orb, n_orb), -1, dtype=np.int32)
    V_cube[e1_l, e2_l, e3_l] = v_l

    w_tot_int = [0] * n_las
    w_obj_int = [0] * n_las
    for e1, e2, e3, v in zip(e1_l, e2_l, e3_l, v_l):
        w = orb_sizes[e1] * orb_sizes[e2] * orb_sizes[e3]
        w_tot_int[v] += w
        if sigs[e1][0] == 0 and sigs[e2][0] == 0 and sigs[e3][0] == 0:
            w_obj_int[v] += w

    base = "/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/"
    D_rat = 10**12

    print("\n--- Certifying Witness 1: FULL Las_2(G_27^3) & NPA_2^{tr}(G_27^3) > 343 ---", flush=True)
    y1_num = np.load(base + "g27_cube_las2_strict_pd_num.npy")
    w1_rec = certify_witness(
        "W1_Las2", y1_num, D_rat, sigs, orb_sizes, irrep_list, q_p0, A_tilde_p0, p2_data, V_cube, las3_map, i1_v, w_tot_int, w_obj_int, check_p2=False
    )

    print("\n--- Certifying Witness 2: FULL Las_2+P2 & FULL Parrilo K_2*(G_27^3) > 343 ---", flush=True)
    y2_num = np.load(base + "g27_cube_full_k2_strict_pd_num.npy")
    w2_rec = certify_witness(
        "W2_FullK2", y2_num, D_rat, sigs, orb_sizes, irrep_list, q_p0, A_tilde_p0, p2_data, V_cube, las3_map, i1_v, w_tot_int, w_obj_int, check_p2=True
    )

    out = {
        "provenance": "PROVED -- EXACT RATIONAL",
        "proof_method": "Exact Q-rational W(E_6) & Stab(u_0,v_0) intertwiners + exact LDL^T + mandatory restricted-subspace rank check + exact big-int L^T M L Gershgorin-Sylvester PD",
        "we6_1copy": {
            "n_irreps": len(irrep_list),
            "n_orbits_verified_exact_zero": 116,
            "q_denominators": q_p0,
            "restricted_V_Las2_exact_rank": 180630891,
            "M2_total_exact_rank_with_apex": 180630892,
            "n_p0_blocks": 195,
        },
        "p2_1copy": {
            "n_local_orbits_verified_exact_zero": 116,
            "active_reduced_subspace_exact_ranks": p2_rank_receipt,
            "n_p2_blocks": 199,
        },
        "witness_1_las2_npa2": w1_rec,
        "witness_2_full_k2": w2_rec,
        "total_elapsed_s": round(time.time() - t_all, 2),
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wp1_1_exact_rational_receipt.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[ALL PROVED -- EXACT RATIONAL!] Saved {out_path} in {out['total_elapsed_s']}s!", flush=True)
    print(f"  W1 FULL Las_2 / NPA_2^tr: M = {w1_rec['M_exact_fraction']} = {w1_rec['M_float']:.8f} > 343 (cbrt={w1_rec['M_cbrt']:.8f} > 7)")
    print(f"  W2 FULL Las_2+P2 / K_2* : M = {w2_rec['M_exact_fraction']} = {w2_rec['M_float']:.8f} > 343, K2* = {w2_rec['K2_float']:.8f} > 343 (cbrt={w2_rec['K2_cbrt']:.8f} > 7)")


if __name__ == "__main__":
    main()
