"""100% Pure-Integer Rump Cholesky + Gershgorin Exact Certificate for Thm 34-T1.3(2).

Upgrades the explicit 16-rational 3-point Terwilliger witness on G_27^{x2} (M = 51.5234601 > 49)
from [CERTIFIED NUMERIC] to [PROVED — EXACT RATIONAL] using zero floating-point assumptions in
the verification step:
  Given exact integer symmetric matrix M_int (D = 10^9 times rational moment matrix), integer
  shift delta > 0, and integer factor Q (scale K = 10^4), computes
      E := K^2 * (M_int - delta * I) - Q @ Q.T
  in exact arbitrary-precision integer arithmetic (2-limb base 2^15 int64 split with zero
  overflow, verified in Python int) and checks strictly diagonally dominant Gershgorin margin:
      max_i sum_j |E_{ij}| < K^2 * delta  ==>  M_int >> 0 strictly positive definite!
"""
import json
import time
from fractions import Fraction
from itertools import permutations
import numpy as np


def build_g27_ordered():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    N = 27
    A = np.zeros((N, N), dtype=int)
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
    B = 1 - np.eye(N, dtype=int) - A
    S0 = [0]
    S1 = [u for u in range(1, N) if A[0, u] == 1]
    S2 = [u for u in range(1, N) if A[0, u] == 0]
    order = S0 + S1 + S2
    A_ord, B_ord = A[np.ix_(order, order)], B[np.ix_(order, order)]
    R1 = np.zeros((N, N), dtype=int)
    R1[A_ord == 1] = 1
    R1[B_ord == 1] = 2
    return N, A_ord, R1


def canon2(ks):
    def pair_rel_n(col):
        if all(x == 0 for x in col):
            return 0
        if any(x == 2 for x in col):
            return 2
        return 1

    cols = [tuple(ks[t][j] for t in range(2)) for j in range(3)]
    prs = [pair_rel_n(c) for c in cols]
    if 1 in prs:
        return None
    if prs == [0, 0, 0]:
        return ("I1",)
    if 0 in prs:
        for j, pr in enumerate(prs):
            if pr == 2:
                return ("I2", tuple(sorted(cols[j])))
    best = None
    for p in permutations((0, 1, 2)):
        rows = tuple(sorted((ks[t][p[0]], ks[t][p[1]], ks[t][p[2]]) for t in range(2)))
        if best is None or rows < best:
            best = rows
    return ("I3", best)


def certify_exact_integer_pd(M_int, name, delta_int, K=10**4):
    t1 = time.time()
    m = M_int.shape[0]
    assert np.array_equal(M_int, M_int.T), f"{name} not symmetric!"
    M_shift = M_int.astype(np.float64) - float(delta_int) * np.eye(m)
    L_f = np.linalg.cholesky(M_shift)
    Q = np.round(L_f * float(K)).astype(np.int64)

    B_limb = 1 << 15
    Q1 = Q // B_limb
    Q0 = Q - Q1 * B_limb
    assert np.max(np.abs(Q0)) < B_limb and np.max(np.abs(Q1)) < (1 << 16)
    # Overflow bound: m * (2^16)^2 <= 730 * 4.3e9 = 3.1e12 << 9.22e18 (int64 max)
    P00 = Q0 @ Q0.T
    P01 = Q0 @ Q1.T
    P11 = Q1 @ Q1.T

    K2 = K * K
    B2 = B_limb * B_limb
    K2_delta = K2 * delta_int
    max_row_l1 = 0
    for i in range(m):
        row_l1 = 0
        m_row = M_int[i]
        p00_r = P00[i]
        p01_r = P01[i]
        p10_r = P01[:, i]
        p11_r = P11[i]
        for j in range(m):
            target = K2 * (int(m_row[j]) - (delta_int if i == j else 0))
            got = int(p00_r[j]) + B_limb * (int(p01_r[j]) + int(p10_r[j])) + B2 * int(p11_r[j])
            row_l1 += abs(target - got)
        if row_l1 > max_row_l1:
            max_row_l1 = row_l1
    ok = max_row_l1 < K2_delta
    assert ok, f"Exact integer certification failed for {name}!"
    print(
        f"  [{name:16s}] dim={m:3d} delta={delta_int:8d} K={K} | "
        f"max_row_L1(E)={max_row_l1:16d} < K^2*delta={K2_delta:16d} | "
        f"ratio={max_row_l1/K2_delta:.5f} | EXACT_INT_PD=True ({time.time()-t1:.2f}s)"
    )
    return {
        "name": name,
        "dim": m,
        "delta_int": delta_int,
        "K": K,
        "max_row_L1_E": int(max_row_l1),
        "K2_delta": int(K2_delta),
        "margin_ratio": float(max_row_l1 / K2_delta),
        "exact_int_pd": True,
    }


def main():
    t0 = time.time()
    N, A_ord, R1 = build_g27_ordered()
    D = 10**9
    num_map = {
        ("I1",): 70676900,
        ("I2", (0, 2)): 13452468,
        ("I2", (1, 2)): 6239673,
        ("I2", (2, 2)): 5946815,
        ("I3", ((0, 0, 0), (2, 2, 2))): 3565897,
        ("I3", ((0, 1, 1), (2, 2, 2))): 1566403,
        ("I3", ((0, 2, 2), (2, 0, 2))): 2068181,
        ("I3", ((0, 2, 2), (2, 1, 1))): 1785057,
        ("I3", ((0, 2, 2), (2, 1, 2))): 1013377,
        ("I3", ((0, 2, 2), (2, 2, 2))): 1109670,
        ("I3", ((1, 1, 1), (2, 2, 2))): 0,
        ("I3", ((1, 1, 2), (2, 2, 1))): 800799,
        ("I3", ((1, 1, 2), (2, 2, 2))): 516268,
        ("I3", ((1, 2, 2), (2, 1, 2))): 430819,
        ("I3", ((1, 2, 2), (2, 2, 2))): 633337,
        ("I3", ((2, 2, 2), (2, 2, 2))): 647067,
    }
    # Verify ALL 8 exact integer Boole-Frechet inequalities on every I3 orbit!
    y1_int = num_map[("I1",)]
    min_bf_int = 10**18
    for o, n3 in num_map.items():
        if o[0] != "I3":
            continue
        pvals = [num_map[("I2", tuple(sorted(o[1][t][j] for t in range(2))))] for j in range(3)]
        atoms = [
            n3,  # P(1,1,1)
            pvals[0] - n3, pvals[1] - n3, pvals[2] - n3,  # P(1,1,0), P(1,0,1), P(0,1,1)
            y1_int - pvals[0] - pvals[1] + n3,
            y1_int - pvals[0] - pvals[2] + n3,
            y1_int - pvals[1] - pvals[2] + n3,
            D - 3 * y1_int + sum(pvals) - n3,  # P(0,0,0)
        ]
        min_bf_int = min(min_bf_int, min(atoms))
    assert min_bf_int >= 0, f"BF failed: {min_bf_int}"

    L0_int = np.zeros((729, 729), dtype=np.int64)
    P2_int = np.zeros((729, 729), dtype=np.int64)
    for u1 in range(N):
        for u2 in range(N):
            iu = u1 * N + u2
            for v1 in range(N):
                for v2 in range(N):
                    iv = v1 * N + v2
                    k1 = (int(R1[0, u1]), int(R1[0, v1]), int(R1[u1, v1]))
                    k2 = (int(R1[0, u2]), int(R1[0, v2]), int(R1[u2, v2]))
                    ct = canon2((k1, k2))
                    if ct is not None:
                        L0_int[iu, iv] = num_map[ct]
                    c1, c2 = k1[2], k2[2]
                    if c1 == 0 and c2 == 0:
                        P2_int[iu, iv] = y1_int
                    elif c1 == 2 or c2 == 2:
                        P2_int[iu, iv] = num_map[("I2", tuple(sorted((c1, c2))))]

    # Verify exact zero on ALL edges of G_27^2!
    adj2 = np.kron(A_ord + np.eye(27, dtype=int), A_ord + np.eye(27, dtype=int)) - np.eye(729, dtype=int)
    assert np.all(P2_int[adj2 > 0] == 0) and np.all(L0_int[adj2 > 0] == 0)

    M1_int = np.zeros((730, 730), dtype=np.int64)
    M1_int[0, 0] = D
    M1_int[0, 1:] = M1_int[1:, 0] = y1_int
    M1_int[1:, 1:] = P2_int

    supp0 = [i for i in range(729) if P2_int[0, i] > 0 or i == 0]
    L0_sub = L0_int[np.ix_(supp0, supp0)]

    L0b_full = np.zeros((730, 730), dtype=np.int64)
    L0b_full[0, 0] = D - y1_int
    v_ap = y1_int - P2_int[0, :]
    L0b_full[0, 1:] = L0b_full[1:, 0] = v_ap
    L0b_full[1:, 1:] = P2_int - L0_int
    supp0b = [0] + list(range(2, 730))
    L0b_sub = L0b_full[np.ix_(supp0b, supp0b)]

    print("=== PURE-INTEGER CHOLESKY + GERSHGORIN PROOF OF THM 34-T1.3(2) [3-PT TERWILLIGER, M=51.5234601] ===")
    c_m1 = certify_exact_integer_pd(M1_int, "D * M_1", delta_int=10000000, K=10**4)
    c_l0 = certify_exact_integer_pd(L0_sub, "D * L0|_supp0", delta_int=150, K=10**4)
    c_l0b = certify_exact_integer_pd(L0b_sub, "D * L0b|_supp0b", delta_int=5000000, K=10**4)
    M_frac = Fraction(729 * y1_int, D)
    print(f"EXACT RATIONAL MASS M = {M_frac} = {float(M_frac):.9f} > 49 (sqrt = {float(M_frac)**0.5:.6f} > 7)!")
    print(f"EXACT INTEGER min_BF_atom = {min_bf_int} >= 0, all edges === 0.")

    # =====================================================================
    # PART B: EXACT PURE-INTEGER PROOF FOR THM F13 FIXED-SIZE LOCAL_LIFTS (M = 52 > 49)!
    # =====================================================================
    D_f13 = 8748000000
    M_f13 = 52
    f13_map = {
        ("I1",): 624000000,
        ("I2", (0, 2)): 99570000,
        ("I2", (1, 2)): 50355600,
        ("I2", (2, 2)): 48921750,
        ("I3", ((0, 0, 0), (2, 2, 2))): 26332800,
        ("I3", ((0, 1, 1), (2, 2, 2))): 9404904,
        ("I3", ((0, 2, 2), (2, 0, 2))): 9862800,
        ("I3", ((0, 2, 2), (2, 1, 2))): 8682000,
        ("I3", ((0, 2, 2), (2, 1, 1))): 12468000,
        ("I3", ((0, 2, 2), (2, 2, 2))): 6703200,
        ("I3", ((1, 1, 2), (2, 2, 2))): 4410000,
        ("I3", ((1, 1, 2), (2, 2, 1))): 4466516,
        ("I3", ((1, 1, 1), (2, 2, 2))): 4410000,
        ("I3", ((1, 2, 2), (2, 1, 2))): 4410000,
        ("I3", ((1, 2, 2), (2, 2, 2))): 4410000,
        ("I3", ((2, 2, 2), (2, 2, 2))): 4410939,
    }
    y1_f13 = f13_map[("I1",)]
    assert 729 * y1_f13 == M_f13 * D_f13
    min_bf_f13 = 10**18
    for o, n3 in f13_map.items():
        if o[0] != "I3":
            continue
        pvals = [f13_map[("I2", tuple(sorted(o[1][t][j] for t in range(2))))] for j in range(3)]
        atoms = [
            n3, pvals[0] - n3, pvals[1] - n3, pvals[2] - n3,
            y1_f13 - pvals[0] - pvals[1] + n3, y1_f13 - pvals[0] - pvals[2] + n3,
            y1_f13 - pvals[1] - pvals[2] + n3, D_f13 - 3 * y1_f13 + sum(pvals) - n3,
        ]
        min_bf_f13 = min(min_bf_f13, min(atoms))
    assert min_bf_f13 > 0

    L0_f13 = np.zeros((729, 729), dtype=np.int64)
    P2_f13 = np.zeros((729, 729), dtype=np.int64)
    for u1 in range(N):
        for u2 in range(N):
            iu = u1 * N + u2
            for v1 in range(N):
                for v2 in range(N):
                    iv = v1 * N + v2
                    k1 = (int(R1[0, u1]), int(R1[0, v1]), int(R1[u1, v1]))
                    k2 = (int(R1[0, u2]), int(R1[0, v2]), int(R1[u2, v2]))
                    ct = canon2((k1, k2))
                    if ct is not None:
                        L0_f13[iu, iv] = f13_map[ct]
                    c1, c2 = k1[2], k2[2]
                    if c1 == 0 and c2 == 0:
                        P2_f13[iu, iv] = y1_f13
                    elif c1 == 2 or c2 == 2:
                        P2_f13[iu, iv] = f13_map[("I2", tuple(sorted((c1, c2))))]
    assert np.all(P2_f13[adj2 > 0] == 0) and np.all(L0_f13[adj2 > 0] == 0)
    # Verify ALL fixed-size LOCAL_LIFTS row sums identically 0!
    assert np.all(P2_f13.sum(axis=1) == M_f13 * y1_f13), "F13 P2 row sum != M*y1!"
    assert np.all(L0_f13.sum(axis=1) == M_f13 * P2_f13[0, :]), "F13 L0 row sum != M*P2[0,:]!"
    # By exact congruence identities for fixed-size moments:
    #   M_1 = B1^T P2 B1, L0|_supp0 = B2^T L0|_{supp0\{0}} B2, L0b|_supp0b = B3^T (P2-L0)|_{V\{0}} B3,
    # so strict PD of the 3 reduced matrices proves exact PSD of M_1, L^{(0)}, and L^{(\bar{0})}!
    supp0_no0 = [i for i in range(1, 729) if P2_f13[0, i] > 0]
    L0_f13_red = L0_f13[np.ix_(supp0_no0, supp0_no0)]
    L0b_f13_red = (P2_f13 - L0_f13)[1:, 1:]

    print("\n=== PURE-INTEGER CHOLESKY + GERSHGORIN PROOF OF THM F13 FIXED-SIZE LOCAL_LIFTS [M = 52 > 49] ===")
    f_p2 = certify_exact_integer_pd(P2_f13, "F13 D*P2", delta_int=94541999, K=10**4)
    f_l0 = certify_exact_integer_pd(L0_f13_red, "F13 D*L0_no0", delta_int=2191799, K=10**4)
    f_l0b = certify_exact_integer_pd(L0b_f13_red, "F13 D*L0b_no0", delta_int=74684854, K=10**4)
    print(f"EXACT RATIONAL MASS M = {M_f13} > 49 (sqrt = {M_f13**0.5:.6f} > 7), ALL LOCAL_LIFTS row sums === 0!")
    print(f"EXACT INTEGER min_BF_atom = {min_bf_f13} > 0 (rel = {min_bf_f13/D_f13:.3e}), elapsed = {time.time()-t0:.2f}s.")
    res = {
        "terwilliger_3pt_M51_523": {
            "D": D, "M_exact_frac": str(M_frac), "M_float": float(M_frac),
            "M_sqrt": float(M_frac) ** 0.5, "min_bf_int": int(min_bf_int), "certs": [c_m1, c_l0, c_l0b],
        },
        "f13_local_lifts_M52": {
            "D": D_f13, "M_exact_int": M_f13, "M_sqrt": float(M_f13 ** 0.5),
            "min_bf_int": int(min_bf_f13), "local_lifts_max_err": 0, "certs": [f_p2, f_l0, f_l0b],
            "numerators": {str(k): int(v) for k, v in f13_map.items()},
        },
    }
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage34_k2_hoc_spectral/phase2_track1/g27_sq_3pt_f13_exact_int_receipt.json", "w") as f:
        json.dump(res, f, indent=2)
    return res


if __name__ == "__main__":
    main()
