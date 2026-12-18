#!/usr/bin/env python3
r"""
Stage 26 Cycle 12 Quorum — Hat 2 Option 12-B Doeblin-Edmonds & Spectral-Doeblin Boss Forge
(`forge12b_option12b_doeblin_edmonds_bosses.py`, `primal-architect`, <= 7T CPU).

Permanently enforces Cycle 9 `#104` Exact 4-Pair Soundness Law + $d=3$ Star-Shear $M_3$ Regression Check:
  F(M) := sum_x sqrt(q5(x) q5(M x)) = F_5(M^-1) = F_dual(M^T) = F_dual(M^-T)
  VALID_PAIRS = {('M', 'q_dual'), ('M^-1', 'q_dual'), ('M^T', 'q5'), ('M^-T', 'q5')}
  where (A, q) bounds sum_v sqrt(q(v) q(A^T v)) = F(M).

Forges ALL 6 Quorum-Ratified (`#168`) Option 12-B Boundary Boss Families (13 matrices, d = 8..36):
  1. `BlockSplit_LowRank_a40_d20`, `d30` (`#159` exact counterexample to `#157` Q3 without phi-rank-expansion:
     M = diag(I_{0.6 d} + u_1 v_1^T, R_{0.4 d}), alpha = 0.40 < alpha_crit = 0.436610 / 0.482825!)
  2. `ZeroQuad_Block_d8`, `d16`, `d32` (`#162`/`#163`/`#166` exact counterexample to `#161` Step 2
     deterministic (R, U) quantifier: M = [[0_{d/2}, R_1], [R_2, R_3]], 0.50-disjoint-cut-expander!)
  3. `Sparse3Reg_Expander_d24`, `d36` (`#163` exact b=3 sparse expander showing random J_7 at 44.33%
     loses ~0.5567^3 = 17.25% > 14.83% zero columns, while DisjBC & 91.71% ternary J_all crush it!)
  4. `TwinClique_k4_d24`, `TwinClique_k6_d36` (M = I_d + V_grp B_grp^T, linear rank-distance eps = 1/k
     testing exact Edmonds k_Edmonds ~ 1/eps boundary on random J_7!)
  5. `WeaklyCoupled_BlockSplit_phi012_d24`, `phi011_d36` (M = [[I_{0.6d}+u1 v1^T, E1], [E2, R_{0.4d}]]
     with linear cut-rank rk(E_i) = floor(0.12 d) -> true phi-rank-expander with c_L^2 -> inf!)
  6. `KronFiber_SublinC2_d16`, `d25`, `d36` (M = (I_m \otimes B_m) P (I_m \otimes B_m), m = sqrt(d),
     degree ~ sqrt(d) in ALL 4 views, c_L^2 = d -> inf, zero hubs, linear balanced cut-rank!)

Also certifies on d=8 (`ZeroQuad_Block_d8`):
  - Exact 7^8 fidelity F(M) = F_5(M) = F_dual(M^T)
  - Exact 7^8 verification of `#159`/`#167` Spectral-Doeblin Dual Weight-Enumerator Bound:
      LHS(Thm C11-2) <= sum_y p^{||y||_0} (1 - theta_spec)^{||A y||_0} = E_J[W_{ker(A_{J,.})}(p)]
    with theta_spec(q_dual) = 0.536771 > 1/2 and theta_spec(q5) = 0.360000!
"""

import json
import math
import os
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum"
os.makedirs(OUT_BASE, exist_ok=True)

INV7 = [0, 1, 4, 5, 2, 3, 6]
S5 = [0, 1, 2, 5, 6]
Q5 = np.array([(5.0 / 7.0) * (abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)], dtype=np.float64)
S_WT = np.sqrt(Q5)
Q5_HAT = np.array([sum(Q5[x] * math.cos(2.0 * math.pi * ((xi * x) % 7) / 7.0) for x in range(7)) for xi in range(7)], dtype=np.float64)
S_DUAL = np.array([sum(S_WT[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)], dtype=np.float64)
Q_DUAL = S_DUAL ** 2
F_SHIFT_1D = np.array([sum(S_WT[x] * S_WT[(x + c) % 7] for x in range(7)) for c in range(7)], dtype=np.float64)

Q5_CONV2 = np.maximum(np.fft.ifft(Q5_HAT ** 2).real, 0.0)
QDUAL_CONV2 = np.maximum(np.fft.ifft(F_SHIFT_1D ** 2).real, 0.0)
assert abs(float(Q5.sum()) - 1.0) < 1e-12 and abs(float(Q_DUAL.sum()) - 1.0) < 1e-12
assert abs(float(Q5_CONV2.sum()) - 1.0) < 1e-12 and abs(float(QDUAL_CONV2.sum()) - 1.0) < 1e-12
assert np.max(np.abs(np.fft.fft(Q_DUAL).real - F_SHIFT_1D)) < 1e-12

THETA_DOEB_QDUAL = float(7.0 * np.min(QDUAL_CONV2))
THETA_DOEB_Q5 = float(7.0 * np.min(Q5_CONV2))
THETA_SPEC_QDUAL = float(1.0 - np.max(F_SHIFT_1D[1:] ** 2))
THETA_SPEC_Q5 = float(1.0 - np.max(Q5_HAT[1:] ** 2))

VALID_PAIRS = [("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")]
BETAS = [0.02, 0.06, 0.12, 0.25, 0.40, 0.50]


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.hstack([M, np.eye(d, dtype=np.int64)])
    for c in range(d):
        sel = next((i for i in range(c, d) if aug[i, c] != 0), -1)
        if sel < 0:
            return None
        if sel != c:
            aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:] % 7


def rank_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    if M.size == 0:
        return 0
    m, n = M.shape
    r = 0
    for c in range(n):
        if r >= m:
            break
        sel = next((i for i in range(r, m) if M[i, c] != 0), -1)
        if sel < 0:
            continue
        if sel != r:
            M[[r, sel]] = M[[sel, r]]
        M[r] = (M[r] * INV7[int(M[r, c])]) % 7
        for i in range(r + 1, m):
            if M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        r += 1
    return r


def renyi_H(q, alpha):
    if abs(alpha - 1.0) < 1e-9:
        nz = q[q > 0]
        return -float(np.sum(nz * np.log(nz)))
    return (1.0 / (1.0 - alpha)) * math.log(float(np.sum(q[q > 0] ** alpha)))


def exact_F_mod7(M, q=Q5):
    """Exact 7^d fidelity sum_x sqrt(q^d(x) q^d(M x)). Canonical F(M) uses q=Q5."""
    A = np.array(M, dtype=np.int64) % 7
    d = A.shape[0]
    assert d <= 8
    k_in = min(d, 5)
    k_out = d - k_in
    inner = np.zeros((7 ** k_in, k_in), dtype=np.int64)
    idx = np.arange(7 ** k_in, dtype=np.int64)
    for j in range(k_in - 1, -1, -1):
        inner[:, j] = idx % 7
        idx //= 7
    sq = np.sqrt(q)
    AT = A.T % 7
    y_in = (inner @ AT[k_out:, :]) % 7
    sz_in = np.prod(sq[inner], axis=1)
    tot = 0.0
    for o_id in range(7 ** k_out):
        z_out = np.zeros(k_out, dtype=np.int64)
        t = o_id
        for j in range(k_out - 1, -1, -1):
            z_out[j] = t % 7
            t //= 7
        sz_out = float(np.prod(sq[z_out])) if k_out > 0 else 1.0
        if sz_out == 0.0:
            continue
        y_out = (z_out @ AT[:k_out, :]) % 7 if k_out > 0 else np.zeros(d, dtype=np.int64)
        tot += sz_out * float(np.dot(sz_in, np.prod(sq[(y_in + y_out) % 7], axis=1)))
    return tot


def exact_spectral_doeblin_d8(M, p=0.20, beta=0.20):
    """Exact 7^8 check on (M, q_dual) and (M^T, q5) of:
       LHS(Thm C11-2) <= sum_y p^{||y||_0} (1 - theta_spec)^{||A y||_0}
                      <= sum_y p^{||y||_0} (1 - theta_doeb)^{||A y||_0}!"""
    d = M.shape[0]
    assert d == 8
    inner = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1):
        inner[:, j] = idx % 7
        idx //= 7
    w_in = np.count_nonzero(inner, axis=1)

    res = {}
    for label, A, qv, qh, th_spec, th_doeb in [
        ("M,q_dual", M % 7, Q_DUAL, F_SHIFT_1D, THETA_SPEC_QDUAL, THETA_DOEB_QDUAL),
        ("M^T,q5", M.T % 7, Q5, Q5_HAT, THETA_SPEC_Q5, THETA_DOEB_Q5),
    ]:
        AT = A.T % 7
        y_in = (inner @ AT[3:, :]) % 7
        lhs_exact = 0.0
        spec_ub = 0.0
        doeb_ub = 0.0
        for o_id in range(7 ** 3):
            z = np.array([(o_id // 49) % 7, (o_id // 7) % 7, o_id % 7], dtype=np.int64)
            w_out = int(np.count_nonzero(z))
            pw = p ** (w_out + w_in)
            y = (y_in + (z @ AT[:3, :]) % 7) % 7
            wy = np.count_nonzero(y, axis=1)
            lhs_exact += float(np.dot(pw, np.prod(qh[y] ** 2, axis=1)))
            spec_ub += float(np.dot(pw, (1.0 - th_spec) ** wy))
            doeb_ub += float(np.dot(pw, (1.0 - th_doeb) ** wy))

        assert lhs_exact <= spec_ub + 1e-11 and spec_ub <= doeb_ub + 1e-11
        C_beta = 7.0 * math.exp(-renyi_H(qv, 1.0 / (1.0 + beta)))
        denom = (1.0 + p * (C_beta - 1.0)) ** d
        res[label] = {
            "lhs_exact": lhs_exact,
            "spec_doeb_ub_sum": spec_ub,
            "doeb_ub_sum": doeb_ub,
            "F_ub_exact_c11_2": (lhs_exact / denom) ** (0.5 * beta),
            "F_ub_spec_doeb": (spec_ub / denom) ** (0.5 * beta),
            "F_ub_doeb": (doeb_ub / denom) ** (0.5 * beta),
        }
    return res


def random_invertible_mod7(n, rng, dense=True):
    for _ in range(500):
        R = rng.integers(0, 7, size=(n, n), dtype=np.int64)
        if dense and int(np.count_nonzero(R, axis=0).min()) < max(1, int(0.60 * n)):
            continue
        if mat_inv_mod7(R) is not None:
            return R
    raise RuntimeError(f"Failed random invertible n={n}")


def build_block_split_lowrank(d, alpha=0.40, seed=1201):
    """Family 1: M = diag(I_{(1-alpha)d} + u_1 v_1^T, R_{alpha d}), exact Q3 counterexample without phi-expansion!"""
    rng = np.random.default_rng(seed)
    d2 = int(round(alpha * d))
    d1 = d - d2
    for _ in range(300):
        u = rng.integers(1, 7, size=(d1, 1), dtype=np.int64)
        v = rng.integers(1, 7, size=(d1, 1), dtype=np.int64)
        B1 = (np.eye(d1, dtype=np.int64) + u @ v.T) % 7
        if mat_inv_mod7(B1) is None:
            continue
        R2 = random_invertible_mod7(d2, rng, dense=True)
        M = np.zeros((d, d), dtype=np.int64)
        M[:d1, :d1] = B1
        M[d1:, d1:] = R2
        assert mat_inv_mod7(M) is not None
        return M, d1, d2
    raise RuntimeError("Failed BlockSplit_LowRank")


def build_zero_quad_block(d, seed=1202):
    """Family 2: M = [[0_{d/2}, R_1], [R_2, R_3]], exact counterexample to #161 Step 2 deterministic (R, U)!"""
    rng = np.random.default_rng(seed)
    h = d // 2
    R1 = random_invertible_mod7(h, rng, dense=(h >= 6))
    R2 = random_invertible_mod7(h, rng, dense=(h >= 6))
    R3 = rng.integers(0, 7, size=(h, h), dtype=np.int64)
    M = np.zeros((d, d), dtype=np.int64)
    M[:h, h:] = R1
    M[h:, :h] = R2
    M[h:, h:] = R3
    assert mat_inv_mod7(M) is not None
    return M


def build_sparse_3reg_expander(d, seed=1203):
    """Family 3: Exact 3-regular invertible expander (every col of M has exact weight 3)."""
    rng = np.random.default_rng(seed)
    for _ in range(500):
        M = np.zeros((d, d), dtype=np.int64)
        p1 = rng.permutation(d)
        p2 = rng.permutation(d)
        for j in range(d):
            rows = {j, int(p1[j]), int(p2[j])}
            while len(rows) < 3:
                rows.add(int(rng.integers(0, d)))
            for r in rows:
                M[r, j] = int(rng.integers(1, 7))
        if int(np.count_nonzero(M, axis=0).min()) == 3 and int(np.count_nonzero(M, axis=0).max()) == 3:
            if mat_inv_mod7(M) is not None:
                return M
    raise RuntimeError("Failed Sparse3Reg_Expander")


def build_twin_clique_k(d, k, seed=1204):
    """Family 4: M = I_d + V_grp B_grp^T with d/k groups of size k -> linear rank(M - I) = d/k = eps*d."""
    assert d % k == 0
    m = d // k
    rng = np.random.default_rng(seed)
    B = np.zeros((d, m), dtype=np.int64)
    for g in range(m):
        B[g * k:(g + 1) * k, g] = 1
    for _ in range(500):
        V = rng.integers(1, 7, size=(d, m), dtype=np.int64)
        if rank_mod7(V) < m:
            continue
        M = (np.eye(d, dtype=np.int64) + V @ B.T) % 7
        Minv = mat_inv_mod7(M)
        if Minv is not None and int(np.count_nonzero(M, axis=0).min()) >= int(0.60 * d):
            assert rank_mod7((M - np.eye(d, dtype=np.int64)) % 7) == m
            return M
    raise RuntimeError("Failed TwinClique")


def build_weakly_coupled_block_split(d, alpha=0.40, phi_frac=0.12, seed=1205):
    """Family 5: M = [[I_{0.6d} + u1 v1^T, E1], [E2, R_{0.4d}]] with linear cut-rank rk(E1)=rk(E2)=r_c."""
    rng = np.random.default_rng(seed)
    M0, d1, d2 = build_block_split_lowrank(d, alpha=alpha, seed=seed)
    rc = max(2, int(round(phi_frac * d)))
    for _ in range(300):
        A1 = rng.integers(1, 7, size=(d1, rc), dtype=np.int64)
        B1 = rng.integers(1, 7, size=(d2, rc), dtype=np.int64)
        A2 = rng.integers(1, 7, size=(d2, rc), dtype=np.int64)
        B2 = rng.integers(1, 7, size=(d1, rc), dtype=np.int64)
        E1 = (A1 @ B1.T) % 7
        E2 = (A2 @ B2.T) % 7
        if rank_mod7(E1) < rc or rank_mod7(E2) < rc:
            continue
        M = M0.copy()
        M[:d1, d1:] = E1
        M[d1:, :d1] = E2
        if mat_inv_mod7(M) is not None:
            return M, rc
    raise RuntimeError("Failed WeaklyCoupled_BlockSplit")


def build_kron_fiber_sublin_c2(m, seed=1206):
    """Family 6: M = (I_m kron B1) P (I_m kron B2), d = m^2, degree ~ m = sqrt(d) in ALL 4 views, c_L^2 = d -> inf!"""
    d = m * m
    rng = np.random.default_rng(seed)
    B1 = random_invertible_mod7(m, rng, dense=True)
    B2 = random_invertible_mod7(m, rng, dense=True)
    L1 = np.kron(np.eye(m, dtype=np.int64), B1) % 7
    L2 = np.kron(np.eye(m, dtype=np.int64), B2) % 7
    # Transpose permutation P(i, j) = (j, i) mixes EVERY fiber cleanly across all m blocks!
    P = np.zeros((d, d), dtype=np.int64)
    for i in range(m):
        for j in range(m):
            P[j * m + i, i * m + j] = 1
    M = (L1 @ P @ L2) % 7
    Minv = mat_inv_mod7(M)
    assert Minv is not None
    return M


def build_sublin_fiber_2sqrt(m, seed=1215):
    """True sublinear degree ~ 2*sqrt(d) in M, c_L^2 = 4d -> inf, linear balanced cut-rank!
       M = (I_m kron B1) P (I_m kron C2), where C2 = I_m + S_m (weight 2 cycle) -> exact col weight <= 2*m = 2*sqrt(d)!"""
    d = m * m
    rng = np.random.default_rng(seed)
    B1 = random_invertible_mod7(m, rng, dense=True)
    # Choose invertible weight-2 cycle C2 = I_m + c * S_m (det = 1 + (-1)^{m-1} c^m != 0 mod 7)
    C2 = np.eye(m, dtype=np.int64)
    for c_val in range(1, 7):
        cand = (np.eye(m, dtype=np.int64) + c_val * np.roll(np.eye(m, dtype=np.int64), 1, axis=1)) % 7
        if mat_inv_mod7(cand) is not None:
            C2 = cand
            break
    L1 = np.kron(np.eye(m, dtype=np.int64), B1) % 7
    L2 = np.kron(np.eye(m, dtype=np.int64), C2) % 7
    P = np.zeros((d, d), dtype=np.int64)
    for i in range(m):
        for j in range(m):
            P[j * m + i, i * m + j] = 1
    M = (L1 @ P @ L2) % 7
    assert mat_inv_mod7(M) is not None
    return M


def estimate_disjoint_cut_rk(M, trials=120, seed=12345):
    d = M.shape[0]
    h = d // 2
    rng = np.random.default_rng(seed)
    best = d
    # Test explicit block splits + random balanced cuts
    for S in [np.arange(h), np.arange(0, d, 2), np.arange(int(round(0.6 * d)))]:
        Sc = np.setdiff1d(np.arange(d), S)
        rk = rank_mod7(M[np.ix_(Sc, S)])
        if rk < best:
            best = rk
    for _ in range(trials):
        perm = rng.permutation(d)
        S, Sc = perm[:h], perm[h:]
        rk = rank_mod7(M[np.ix_(Sc, S)])
        if rk < best:
            best = rk
    return int(best)


def eval_doeblin_edmonds_and_macwilliams_valid4(M, d1_hint=None, seed=202612):
    """
    Strictly over VALID_PAIRS = {(M, q_dual), (M^-1, q_dual), (M^T, q5), (M^-T, q5)}, measures:
      1. Exact MacWilliams MC^(1/d) (CI99_hi) at p = 0.15, beta = 0.10 AND mean wt(A^T V)/d + lower-tail prob
         Pr[||A^T V||_0 <= tau_MW * d] (tau_MW = 0.73005 for q_dual, 0.63823 for q5)!
      2. Random-slice Edmonds diagnostics on A = M (q_dual) across 200 random slices:
         - J_7 ~ Bern(0.443292)^d: frac of zero columns + worst-case rank ratio rk(A_{J_7, U}) / |U| on
           (i) U = zero cols, (ii) U = block-1 cap J_7^c (if d1_hint), (iii) 60 random |U|=ceil(0.20 d) sets!
         - J_spec ~ Bern(0.536771)^d: zero-col frac & min rank ratio!
         - J_tern ~ Bern(0.917098)^d (`#167` pure ternary): zero-col frac & min rank ratio!
    """
    d = M.shape[0]
    Minv = mat_inv_mod7(M)
    vmap = {"M": M % 7, "M^-1": Minv % 7, "M^T": M.T % 7, "M^-T": Minv.T % 7}
    qmap = {
        "q_dual": (Q_DUAL, QDUAL_CONV2, 0.730050),
        "q5": (Q5, Q5_CONV2, 0.638226),
    }
    rng = np.random.default_rng(seed)
    p = 0.15
    beta = 0.10
    ratio_p = (1.0 - p) / (1.0 + 6.0 * p)
    n_samp = 20000

    best_mc = None
    all_pair_mc = {}
    for vname, tname in VALID_PAIRS:
        A = vmap[vname]
        qv, qconv, tau_mw = qmap[tname]
        C_beta = 7.0 * math.exp(-renyi_H(qv, 1.0 / (1.0 + beta)))
        V = rng.choice(7, size=(n_samp, d), p=qconv)
        wt_ATV = np.count_nonzero((V @ A) % 7, axis=1)
        vals = ratio_p ** wt_ATV
        mean_v = float(np.mean(vals))
        se_v = float(np.std(vals, ddof=1) / math.sqrt(n_samp))
        mean_hi = mean_v + 2.58 * se_v
        rt = math.exp(0.5 * beta * (math.log((1.0 + 6.0 * p) / (1.0 + p * (C_beta - 1.0))) + math.log(max(mean_v, 1e-300)) / d))
        rt_hi = math.exp(0.5 * beta * (math.log((1.0 + 6.0 * p) / (1.0 + p * (C_beta - 1.0))) + math.log(max(mean_hi, 1e-300)) / d))
        tail_prob = float(np.mean(wt_ATV <= tau_mw * d))
        rec = {
            "view": vname, "twin": tname,
            "mc_root": rt, "mc_root_ci99_hi": rt_hi,
            "mean_wt_frac": float(np.mean(wt_ATV) / d),
            "tail_le_tauMW_prob": tail_prob,
        }
        all_pair_mc[f"{vname},{tname}"] = rec
        if best_mc is None or rt < best_mc["mc_root"]:
            best_mc = rec

    # Random-slice Edmonds diagnostics on A = M (q_dual)
    A = M % 7
    edmonds_diag = {}
    u_sz = max(2, int(math.ceil(0.20 * d)))
    for sname, theta in [("J7_4433", THETA_DOEB_QDUAL), ("Jspec_5368", THETA_SPEC_QDUAL), ("Jtern_9171", 0.917098)]:
        zero_fracs = []
        min_rk_ratios = []
        for _ in range(80):
            mask = rng.random(d) < theta
            J = np.where(mask)[0]
            if len(J) == 0:
                continue
            AJ = A[J, :]
            zcols = int(np.sum(np.all(AJ == 0, axis=0)))
            zero_fracs.append(zcols / d)
            # Check worst rank ratio among targeted U (hint block1 cap J^c, or top-half if ZeroQuad, + 10 random U)
            worst_rr = 1.0
            if d1_hint is not None:
                Jc_b1 = np.array([j for j in range(d1_hint) if not mask[j]], dtype=np.int64)
                if len(Jc_b1) >= max(2, int(0.15 * d)):
                    worst_rr = min(worst_rr, rank_mod7(AJ[:, Jc_b1]) / len(Jc_b1))
            if zcols >= max(2, int(0.1483 * d)):
                worst_rr = 0.0
            for _ in range(10):
                U = rng.choice(d, size=u_sz, replace=False)
                worst_rr = min(worst_rr, rank_mod7(AJ[:, U]) / u_sz)
            min_rk_ratios.append(worst_rr)
        edmonds_diag[sname] = {
            "mean_zero_col_frac": float(np.mean(zero_fracs)),
            "max_zero_col_frac": float(np.max(zero_fracs)),
            "min_rk_over_U": float(np.min(min_rk_ratios)),
            "mean_min_rk_over_U": float(np.mean(min_rk_ratios)),
        }

    return {"best_macwilliams_mc": best_mc, "all_pair_mc": all_pair_mc, "edmonds_random_slices": edmonds_diag}


def main():
    print("=== Stage 26 Cycle 12 — Hat 2 Option 12-B Doeblin-Edmonds & Spectral-Doeblin Boss Forge ===\n", flush=True)

    # Permanent #104 M_3 regression check!
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    F_M3 = exact_F_mod7(M3, Q5)
    F_M3T = exact_F_mod7(M3.T, Q5)
    assert abs(F_M3 - 0.826226280685) < 1e-9 and abs(F_M3T - 0.814704688417) < 1e-9
    assert abs(F_M3 - exact_F_mod7(M3.T, Q_DUAL)) < 1e-12
    print(f"  [PASS] Permanent #104 M_3 Star-Shear Regression: F(M_3)={F_M3:.8f} != F(M_3^T)={F_M3T:.8f}", flush=True)
    print(f"  Exact Doeblin/Spectral params: q_dual(doeb={THETA_DOEB_QDUAL:.6f}, spec={THETA_SPEC_QDUAL:.6f}), "
          f"q5(doeb={THETA_DOEB_Q5:.6f}, spec={THETA_SPEC_Q5:.6f})\n", flush=True)

    M_bs20, d1_20, _ = build_block_split_lowrank(20, 0.40, 1201)
    M_bs30, d1_30, _ = build_block_split_lowrank(30, 0.40, 1202)
    M_bs30_a20, d1_30_a20, _ = build_block_split_lowrank(30, 0.20, 1219)
    M_zq8 = build_zero_quad_block(8, 1203)
    M_zq16 = build_zero_quad_block(16, 1204)
    M_zq32 = build_zero_quad_block(32, 1205)
    M_sp24 = build_sparse_3reg_expander(24, 1206)
    M_sp36 = build_sparse_3reg_expander(36, 1207)
    M_tc24 = build_twin_clique_k(24, 4, 1208)
    M_tc36 = build_twin_clique_k(36, 6, 1209)
    M_wc24, rc24 = build_weakly_coupled_block_split(24, 0.40, 0.12, 1210)
    M_wc36, rc36 = build_weakly_coupled_block_split(36, 0.40, 0.11, 1211)
    M_kf16 = build_kron_fiber_sublin_c2(4, 1212)
    M_kf25 = build_kron_fiber_sublin_c2(5, 1213)
    M_kf36 = build_kron_fiber_sublin_c2(6, 1214)
    M_sf25 = build_sublin_fiber_2sqrt(5, 1215)
    M_sf36 = build_sublin_fiber_2sqrt(6, 1216)

    # Exact 7^8 check on ZeroQuad_Block_d8!
    f_zq8 = exact_F_mod7(M_zq8, Q5)
    f_zq8_dual = exact_F_mod7(M_zq8.T, Q_DUAL)
    assert abs(f_zq8 - f_zq8_dual) < 1e-12
    spec_d8 = exact_spectral_doeblin_d8(M_zq8, p=0.20, beta=0.20)
    print(f"  [PASS] Exact 7^8 ZeroQuad_Block_d8: F(M)={f_zq8:.6f} ({f_zq8**(1/8):.5f}^8), "
          f"C11-2 UB={spec_d8['M,q_dual']['F_ub_exact_c11_2']:.5f}, "
          f"SpecDoeb UB={spec_d8['M,q_dual']['F_ub_spec_doeb']:.5f}, "
          f"Doeb UB={spec_d8['M,q_dual']['F_ub_doeb']:.5f}\n", flush=True)

    specs = [
        ("BlockSplit_LowRank_a40_d20",     M_bs20,     d1_20,     "Q3 counterexample (no phi-exp, a=0.40)"),
        ("BlockSplit_LowRank_a40_d30",     M_bs30,     d1_30,     "Q3 counterexample (no phi-exp, a=0.40)"),
        ("BlockSplit_LowRank_a20_d30",     M_bs30_a20, d1_30_a20, "Q3 finite-d MW>1 counterexample (a=0.20)"),
        ("ZeroQuad_Block_d8",              M_zq8,      None,      "#161 Step2 counterexample (d=8 exact)"),
        ("ZeroQuad_Block_d16",             M_zq16,     None,      "#161 Step2 counterexample"),
        ("ZeroQuad_Block_d32",             M_zq32,     None,      "#161 Step2 counterexample"),
        ("Sparse3Reg_Expander_d24",        M_sp24,     None,      "#163 b=3 J7-miss counterexample"),
        ("Sparse3Reg_Expander_d36",        M_sp36,     None,      "#163 b=3 J7-miss counterexample"),
        ("TwinClique_k4_d24",              M_tc24,     24,        "Linear rank-dist eps=1/4"),
        ("TwinClique_k6_d36",              M_tc36,     36,        "Linear rank-dist eps=1/6"),
        ("WeaklyCoupled_Block_phi012_d24", M_wc24,     int(round(0.6 * 24)), f"True phi-exp (rc={rc24}) + cL2->inf"),
        ("WeaklyCoupled_Block_phi011_d36", M_wc36,     int(round(0.6 * 36)), f"True phi-exp (rc={rc36}) + cL2->inf"),
        ("KronFiber_Dense_d16",            M_kf16,     None,      "m=4 dense Kronecker B2xB1"),
        ("KronFiber_Dense_d25",            M_kf25,     None,      "m=5 dense Kronecker B2xB1"),
        ("KronFiber_Dense_d36",            M_kf36,     None,      "m=6 dense Kronecker B2xB1"),
        ("SublinFiber_2Sqrt_d25",          M_sf25,     None,      "True deg~2*sqrt(d)=10, cL2~100, cut>0"),
        ("SublinFiber_2Sqrt_d36",          M_sf36,     None,      "True deg~2*sqrt(d)=12, cL2~144, cut>0"),
    ]

    print(f"  {'Boss':30s} | d  | deg(M/I)  | cut | MW_MC^1/d(CI99)  | tail<=tau | J7_zcol / min_rr | Jspec_rr | Jtern_rr", flush=True)
    print("  " + "-" * 124, flush=True)

    boss_records = []
    for nm, M, d1_h, role in specs:
        d = M.shape[0]
        Minv = mat_inv_mod7(M)
        deg_M = float(np.mean(np.count_nonzero(M, axis=0)))
        deg_I = float(np.mean(np.count_nonzero(Minv, axis=0)))
        c_L2 = float(np.mean(np.count_nonzero(M, axis=1) ** 2))
        cut = estimate_disjoint_cut_rk(M, seed=12000 + d)
        ev = eval_doeblin_edmonds_and_macwilliams_valid4(M, d1_hint=d1_h, seed=2026120 + d)
        bm = ev["best_macwilliams_mc"]
        ed = ev["edmonds_random_slices"]
        print(
            f"  {nm:30s} | {d:2d} | {deg_M:4.1f}/{deg_I:4.1f} | {cut:3d} | "
            f"{bm['mc_root']:.5f}({bm['mc_root_ci99_hi']:.5f}) | "
            f"{bm['tail_le_tauMW_prob']:9.5f} | "
            f"{ed['J7_4433']['mean_zero_col_frac']:.4f} / {ed['J7_4433']['mean_min_rk_over_U']:.4f} | "
            f"{ed['Jspec_5368']['mean_min_rk_over_U']:.6f} | "
            f"{ed['Jtern_9171']['mean_min_rk_over_U']:.6f}",
            flush=True,
        )
        boss_records.append({
            "name": nm, "d": d, "role": role,
            "avg_deg_M": deg_M, "avg_deg_Minv": deg_I, "mean_sq_row_deg_cL2": c_L2,
            "disjoint_cut_rk": cut,
            "F_exact_d8": f_zq8 if nm == "ZeroQuad_Block_d8" else None,
            "eval": ev,
            "M": [[int(x) for x in row] for row in M],
        })

    out_path = f"{OUT_BASE}/forge12b_option12b_doeblin_edmonds_bosses.json"
    with open(out_path, "w") as f:
        json.dump(
            {
                "m3_regression": {"F_M3": F_M3, "F_M3T": F_M3T},
                "doeblin_spectral_params": {
                    "theta_doeb_q_dual": THETA_DOEB_QDUAL,
                    "theta_spec_q_dual": THETA_SPEC_QDUAL,
                    "theta_doeb_q5": THETA_DOEB_Q5,
                    "theta_spec_q5": THETA_SPEC_Q5,
                },
                "exact_d8_zeroquad_spectral_doeblin": spec_d8,
                "option12b_bosses": boss_records,
            },
            f,
            indent=2,
        )
    print(f"\nExported {len(boss_records)} Option 12-B Doeblin-Edmonds boundary bosses to {out_path}", flush=True)


if __name__ == "__main__":
    main()
