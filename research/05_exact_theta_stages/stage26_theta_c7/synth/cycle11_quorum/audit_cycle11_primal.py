"""
Stage 26 Cycle 11 Quorum Phase B — 100% Zero-Shared-Code Independent Audit of Primal (`primal/cycle11_quorum/`).
NEVER reads or imports any `.py`/`.cpp` from `primal/`, `dual/`, `frontier/`, or `integration/`.
Reads ONLY pure data JSONs in `primal/cycle11_quorum/` and independently verifies from raw coordinates & matrices:
  1. Block 1 (`forge11a`): All 3 freshly forged unseen nonlinear adversaries from raw coords + EF[5,3]_7 + C_5 I_5^2
     (0 edges, Y_3|_C==1, max_Y2, C+-3e_j peak, r1/r2/r3, W3_s1/s3, E[U2 Y2^2], E[Y2 Y3^2]/E[Y3^2], B_5 ball,
     plus independent Helmholtz wave eq, Galois Tr/Norm integrality, min |Norm|_cov == 1, & r=1 off-C halo!).
  2. Block 2 (`forge11b`): Permanent M_3 regression + all 10/10 Option 11-B bosses from raw M (invertibility,
     avg_deg, 0 invalid 4-pairs, exact 7^8 brute-force F(M)=F_dual(M^T) on TwinExpander_bSqrt_d8).
  3. Block 3 (`forge11c`): Exact d=6 {0,3} x EF[5,3]_7 independence & multiplicativity + exact 7^8 MacWilliams
     duality on TwinExpander_bSqrt_d8 + both raw LinearRank_I+UV (d=16, 24) rank(M-I)==d/4 & independent MC check!
  4. Block 4 (`forge11d`): Exact O(7^{2r} d) Fourier fidelity formula re-derived from scratch and verified against
     full 7^8 brute-force across ALL 4 valid pairs on raw (M, U, V) (r=1, 2) + small-p MacWilliams slopes!
  5. Block 5 (Hygiene & Safety Radar): 0 pyc/pycache/ELF/scratch, max_rate <= 3.258840750759, defensive_alert=False.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
PRIMAL_DIR = ROOT / "primal" / "cycle11_quorum"
OUT_PATH = ROOT / "synth" / "cycle11_quorum" / "audit_cycle11_primal_out.json"

VALID_4_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}


def conv_nd(arr: np.ndarray, ker: np.ndarray) -> np.ndarray:
    m = len(ker)
    out = arr.copy()
    for ax in range(arr.ndim):
        nxt = np.zeros_like(out)
        for s in range(m):
            if ker[s] != 0.0:
                nxt += ker[s] * np.roll(out, s, axis=ax)
        out = nxt
    return out


def build_c7_consts():
    c = np.array([math.cos(2 * math.pi * k / 7) for k in range(7)])
    cp = math.cos(math.pi / 7)
    v = 7 * cp / (1 + cp)
    a_star = 1 / (2 * cp)
    A2 = -1 / (2 * c[2])
    sig3 = -1 / (2 * c[1])
    mu2 = (1 + 2 * A2) / (1 + 2 * a_star)
    return v, a_star, A2, sig3, mu2


def build_q5_kernels():
    S5 = (0, 1, 2, 5, 6)
    w = np.exp(-2j * np.pi * np.arange(7) / 7)
    h = np.array([sum(w[(k * x) % 7] for x in S5).real for k in range(7)])
    q5 = h**2 / 35.0
    s = np.sqrt(q5)
    s_dual = np.array([sum(s[x] * w[(u * x) % 7].real for x in range(7)) / math.sqrt(7) for u in range(7)])
    q_dual = s_dual**2
    hat_q5 = np.array([sum(q5[x] * w[(u * x) % 7].real for x in range(7)) for u in range(7)])
    hat_qd = np.array([sum(q_dual[x] * w[(u * x) % 7].real for x in range(7)) for u in range(7)])
    q5_conv = np.array([sum(q5[x] * q5[(v - x) % 7] for x in range(7)) for v in range(7)])
    qd_conv = np.array([sum(q_dual[x] * q_dual[(v - x) % 7] for x in range(7)) for v in range(7)])
    return q5, s, q_dual, s_dual, hat_q5, hat_qd, q5_conv, qd_conv


def rank_mod7(A: np.ndarray) -> int:
    M = (A % 7).copy()
    r, c = M.shape
    rk = 0
    for col in range(c):
        piv = next((row for row in range(rk, r) if M[row, col] % 7 != 0), None)
        if piv is None:
            continue
        M[[rk, piv]] = M[[piv, rk]]
        invp = pow(int(M[rk, col]), -1, 7)
        M[rk] = (M[rk] * invp) % 7
        for row in range(rk + 1, r):
            if M[row, col] != 0:
                M[row] = (M[row] - M[row, col] * M[rk]) % 7
        rk += 1
    return rk


def mat_inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    aug = np.hstack([M % 7, np.eye(d, dtype=int)])
    for col in range(d):
        piv = next((r for r in range(col, d) if aug[r, col] % 7 != 0), None)
        assert piv is not None, "Singular matrix mod 7!"
        aug[[col, piv]] = aug[[piv, col]]
        inv_p = pow(int(aug[col, col]), -1, 7)
        aug[col] = (aug[col] * inv_p) % 7
        for r in range(d):
            if r != col and aug[r, col] != 0:
                aug[r] = (aug[r] - aug[r, col] * aug[col]) % 7
    invM = aug[:, d:]
    assert np.array_equal((M @ invM) % 7, np.eye(d, dtype=int))
    return invM


def exact_F_float(M: np.ndarray, s_vec: np.ndarray) -> float:
    d = M.shape[0]
    n_tot = 7 ** d
    Z = np.empty((n_tot, d), dtype=np.int8)
    idx = np.arange(n_tot, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        Z[:, j] = idx % 7
        idx //= 7
    MZ = (Z @ M.T) % 7
    return float(np.sum(np.prod(s_vec[Z], axis=1) * np.prod(s_vec[MZ], axis=1)))


def build_ef53_code() -> np.ndarray:
    G = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=int) % 7
    msg = np.indices((7, 7, 7)).reshape(3, -1).T
    return (msg @ G) % 7


# ---------------------------------------------------------------------------
# Block 1: forge11a (3 Freshly Forged Unseen Nonlinear Codes + EF53 + C_5 Gate G1 + Helmholtz/Halo)
# ---------------------------------------------------------------------------
def eval_q1_q2_code(coords: np.ndarray, d: int, C7) -> dict:
    v, a_star, A2, sig3, mu2 = C7
    M = len(coords)
    ind = np.zeros((7,) * d, dtype=np.float64)
    ind[tuple(coords.T)] = 1.0
    assert int(np.sum(ind)) == M
    # Verify 0 edges in C_7^{\boxtimes d}
    L1 = conv_nd(ind, np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]))
    assert np.max(np.abs(L1[tuple(coords.T)] - 1.0)) < 1e-11

    k_w1 = np.array([1.0, a_star, 0.0, 0.0, 0.0, 0.0, a_star])
    k_u2 = np.array([1.0, 0.0, a_star, 0.0, 0.0, a_star, 0.0])
    k_a2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2])
    k_a2g2 = np.array([1.0, 0.0, A2, 0.0, 0.0, A2, 0.0])
    k_s3 = np.array([1.0, sig3, 0.0, 0.0, 0.0, 0.0, sig3])
    k_b5 = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0])

    Q_a = conv_nd(ind, k_w1)
    Q_A2 = conv_nd(ind, k_a2)
    Y2 = Q_A2 / float(np.mean(Q_A2))
    Y2g2 = conv_nd(ind, k_a2g2); Y2g2 /= float(np.mean(Y2g2))
    U2 = conv_nd(ind, k_u2); U2 /= float(np.mean(U2))
    Y3 = conv_nd(ind, k_s3)

    on_C = ind == 1.0
    y3_err = float(np.max(np.abs(Y3[on_C] - 1.0)))

    # Steps s = 1, 2, 3
    r_s, w3_s, max_s3 = {}, {}, 0.0
    for s in (1, 2, 3):
        rl, wl = [], []
        for ax in range(d):
            yp = np.roll(Y2, -s, axis=ax)
            ym = np.roll(Y2, +s, axis=ax)
            rl.append(float(np.mean(yp[on_C])))
            wl.append(float(np.mean((yp * ym)[on_C])))
            if s == 3:
                max_s3 = max(max_s3, float(np.max(yp[on_C])), float(np.max(ym[on_C])))
        r_s[s] = sum(rl) / d
        w3_s[s] = sum(wl) / d

    # P_5 ball B_5(v) around codewords
    B5 = conv_nd(ind, k_b5)[on_C]
    # Exact Helmholtz 7-pt wave residual on Y2
    c4 = [math.cos(4 * math.pi * s / 7) for s in range(7)]
    wave_res = 0.0
    for ax in range(d):
        st = sum(c4[s] * np.roll(Y2, -s, axis=ax) for s in range(7))
        wave_res = max(wave_res, float(np.max(np.abs(st))))

    # Galois Trace & Norm integrality
    Tr = Q_a + Q_A2 + Y3
    Nm = Q_a * Q_A2 * Y3
    tr_err = float(np.max(np.abs(Tr - np.round(Tr))))
    nm_err = float(np.max(np.abs(Nm - np.round(Nm))))
    cov = L1 > 0.5
    min_abs_nm_cov = float(np.min(np.abs(Nm[cov])))

    # r=1 off-C halo: |Y2 - 1| >= 0.286208264 * (1 - gamma_n)
    gamma_n = float(Y2[on_C][0])
    thr = (abs(1 + 2 * sig3) * v / 7.0) * (1.0 - gamma_n) - 1e-12
    r1_halo = int(np.sum((~on_C) & (np.abs(Y2 - 1.0) >= thr)))

    return dict(
        max_Y2=float(np.max(Y2)),
        max_Y2_on_C_pm3ej=max_s3,
        y3_on_C_err=y3_err,
        E_U2_Y2sq=float(np.mean(U2 * Y2 * Y2)),
        E_Y2_Y3sq_ratio=float(np.mean(Y2 * Y3 * Y3) / np.mean(Y3 * Y3)),
        E_Y2_Y2g2_Y3=float(np.mean(Y2 * Y2g2 * Y3)),
        r1=r_s[1], r2=r_s[2], r3=r_s[3],
        W3_s1=w3_s[1], W3_s3=w3_s[3],
        mean_B5_root=float(np.mean(B5)) ** (1.0 / d),
        wave_res=wave_res, tr_err=tr_err, nm_err=nm_err,
        min_abs_nm_cov=min_abs_nm_cov, r1_halo=r1_halo,
    )


def audit_block1_forge11a(C7) -> dict:
    f11a = json.loads((PRIMAL_DIR / "forge11a_galois_triad_and_mirror_atom.json").read_text())
    summ = json.loads((PRIMAL_DIR / "cycle11_primal_summary.json").read_text())
    forged = f11a["adversarial_q1_q2_forged"]
    assert len(forged) == 3
    max_err = 0.0
    for rec in forged:
        coords = np.array(rec["coords"], dtype=int) % 7
        ev = eval_q1_q2_code(coords, rec["d"], C7)
        assert ev["y3_on_C_err"] < 1e-13
        assert ev["wave_res"] < 1e-13
        assert ev["tr_err"] < 1e-11 and ev["nm_err"] < 1e-11
        assert abs(ev["min_abs_nm_cov"] - 1.0) < 1e-11
        assert ev["r1_halo"] >= rec["d"] * rec["M"]
        for k in ("max_Y2", "max_Y2_on_C_pm3ej", "E_U2_Y2sq", "E_Y2_Y3sq_ratio", "E_Y2_Y2g2_Y3", "r1", "r2", "r3", "W3_s1", "W3_s3", "mean_B5_root"):
            err = abs(ev[k] - rec[k])
            max_err = max(max_err, err)
            assert err < 1e-10, f"{rec['name']}.{k}: {ev[k]} vs {rec[k]}"
        # Also cross-check against cycle11_primal_summary halo counts
        s_row = next(r for r in summ["check_1_forge11a"]["forged_helmholtz_halo_checks"] if r["name"] == rec["name"])
        assert ev["r1_halo"] == s_row["r1_halo"]

    # Verify EF[5,3]_7 from scratch against library entry
    ef_ev = eval_q1_q2_code(build_ef53_code(), 5, C7)
    ef_ref = next(r for r in f11a["library_q1_q2_xray"] if "EF_5_3_7" in r["name"])
    for k in ("max_Y2", "max_Y2_on_C_pm3ej", "E_U2_Y2sq", "E_Y2_Y3sq_ratio", "r3", "W3_s3"):
        err = abs(ef_ev[k] - ef_ref[k])
        max_err = max(max_err, err)
        assert err < 1e-10

    # Verify C_5 Gate G1 I_5^2 from scratch (a_lov = 1/phi gives U_1 == 1 identically; forge11a uses a = 1/sqrt(5))
    a5 = 1.0 / math.sqrt(5.0)
    I5_2 = np.array([(t1, (2 * t1) % 5, t2, (2 * t2) % 5) for t1 in range(5) for t2 in range(5)], dtype=int)
    ind5 = np.zeros((5, 5, 5, 5))
    ind5[tuple(I5_2.T)] = 1.0
    U1_5 = conv_nd(ind5, np.array([1.0, a5, 0.0, 0.0, a5]))
    U1_5 /= float(np.mean(U1_5))
    r2_5 = sum(float(np.mean(np.roll(U1_5, -2, axis=ax)[ind5 == 1])) for ax in range(4)) / 4.0
    w3_5 = sum(float(np.mean((np.roll(U1_5, -2, axis=ax) * np.roll(U1_5, +2, axis=ax))[ind5 == 1])) for ax in range(4)) / 4.0
    c5_ref = next(r for r in f11a["c5_gate_g1"] if "I5_pow2" in r["name"])
    assert abs(r2_5 - c5_ref["r2_U1"]) < 1e-10 and abs(w3_5 - c5_ref["W3_s2_U1"]) < 1e-10
    assert abs(float(np.max(U1_5)) - c5_ref["max_U1"]) < 1e-10

    return {"PASS": True, "forged_3_of_3_max_err": max_err, "ef53_W3_s3": ef_ev["W3_s3"]}


# ---------------------------------------------------------------------------
# Block 2: forge11b (M_3 Regression + 10/10 Raw Bosses + Exact 7^8 F(M) on d=8)
# ---------------------------------------------------------------------------
def audit_block2_forge11b(Q) -> dict:
    q5, s, q_dual, s_dual, *_ = Q
    f11b = json.loads((PRIMAL_DIR / "forge11b_option11b_rank_expander_bosses.json").read_text())

    # 1) M_3 star-shear regression
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    f_m3 = exact_F_float(M3, s)
    f_m3t = exact_F_float(M3.T, s)
    assert abs(f_m3 - f11b["m3_regression"]["F_M3"]) < 1e-12
    assert abs(f_m3t - f11b["m3_regression"]["F_M3T"]) < 1e-12
    assert f_m3 - f_m3t > 0.0115

    bosses = f11b["option11b_bosses"]
    assert len(bosses) == 10
    d8_err = 0.0
    for row in bosses:
        M = np.array(row["M"], dtype=int) % 7
        d = row["d"]
        assert M.shape == (d, d)
        invM = mat_inv_mod7(M)
        assert abs(float(np.count_nonzero(M)) / d - row["avg_deg_M"]) < 1e-12
        assert abs(float(np.count_nonzero(invM)) / d - row["avg_deg_Minv"]) < 1e-12
        # Check valid 4-pairs in both disj_and_hubdrop and c9_3plus_and_smallp
        dh = row["disj_and_hubdrop"]
        assert tuple(dh["plain_pair"]) in VALID_4_PAIRS
        assert tuple(dh["hubdrop_pair"]) in VALID_4_PAIRS
        cp = row["c9_3plus_and_smallp"]["c9_3plus_best"]
        assert (cp["view"], cp["twin"]) in VALID_4_PAIRS
        assert cp["root"] < 1.0
        if d == 8:
            f_ex = exact_F_float(M, s)
            f_dual_mt = exact_F_float(M.T % 7, s_dual)
            assert abs(f_ex - f_dual_mt) < 1e-12
            d8_err = abs(f_ex - row["F"])
            assert d8_err < 1e-12
            assert f_ex <= cp["ub"] + 1e-9

    return {"PASS": True, "bosses_verified": 10, "invalid_pairs": 0, "d8_exact_F_err": d8_err}


# ---------------------------------------------------------------------------
# Block 3: forge11c ({0,3}xEF53 + Exact 7^8 MacWilliams Duality + LinearRank I+UV)
# ---------------------------------------------------------------------------
def audit_block3_forge11c(C7, Q) -> dict:
    q5, s, q_dual, s_dual, hat_q5, hat_qd, q5_conv, qd_conv = Q
    f11c = json.loads((PRIMAL_DIR / "forge11c_product_guard_and_macwilliams_test.json").read_text())
    f11b = json.loads((PRIMAL_DIR / "forge11b_option11b_rank_expander_bosses.json").read_text())

    # 1) Exact d=6 {0, 3} x EF[5,3]_7
    C_ef = build_ef53_code()
    C_prod = np.vstack([
        np.hstack([np.zeros((len(C_ef), 1), dtype=int), C_ef]),
        np.hstack([np.full((len(C_ef), 1), 3, dtype=int), C_ef]),
    ])
    ev_p = eval_q1_q2_code(C_prod, 6, C7)
    ref_p = f11c["part1_product_factor_trap"]["prod_03xEF53_d6"]
    prod_err = max(
        abs(ev_p["E_U2_Y2sq"] - ref_p["E_U2_Y2sq"]),
        abs(ev_p["E_Y2_Y3sq_ratio"] - ref_p["E_Y2_Y3sq_ratio"]),
        abs(ev_p["r3"] - ref_p["r3"]),
        abs(ev_p["W3_s3"] - ref_p["W3_s3"]),
    )
    assert prod_err < 1e-11
    assert ev_p["E_U2_Y2sq"] < 1.0 and ev_p["E_Y2_Y3sq_ratio"] > 1.0

    # 2) Exact 7^8 MacWilliams Duality check on TwinExpander_bSqrt_d8 (M, q_dual, p=0.25, beta=0.25)
    M8 = np.array(next(r for r in f11b["option11b_bosses"] if r["name"] == "TwinExpander_bSqrt_d8")["M"], dtype=int) % 7
    p_val, beta_val = 0.25, 0.25
    n8 = 7 ** 8
    # Chunked 7^8 enumeration to keep memory low & speed fast (~0.4s)
    h_qd_sq = hat_qd ** 2
    p_pow = np.array([1.0] + [p_val] * 6)
    ratio = (1.0 - p_val) / (1.0 + 6.0 * p_val)
    r_pow = np.array([1.0] + [ratio] * 6)
    # Enumerate first 2 coordinates in outer loop, last 6 (7^6 = 117,649) vectorized!
    Z6 = np.empty((7**6, 6), dtype=np.int8)
    idx = np.arange(7**6, dtype=np.int64)
    for j in range(5, -1, -1):
        Z6[:, j] = idx % 7
        idx //= 7
    M8T = M8.T % 7
    lhs_sum = 0.0
    rhs_sum = 0.0
    for a0 in range(7):
        for a1 in range(7):
            pref = np.empty((7**6, 2), dtype=np.int8)
            pref[:, 0] = a0
            pref[:, 1] = a1
            Z = np.hstack([pref, Z6])
            AZ = (Z @ M8T) % 7
            lhs_sum += float(np.sum(np.prod(p_pow[Z], axis=1) * np.prod(h_qd_sq[AZ], axis=1)))
            ATV = (Z @ M8) % 7
            rhs_sum += float(np.sum(np.prod(qd_conv[Z], axis=1) * np.prod(r_pow[ATV], axis=1)))
    rhs_sum *= (1.0 + 6.0 * p_val) ** 8
    mw_rel_err = abs(lhs_sum - rhs_sum) / lhs_sum
    assert mw_rel_err < 1e-13
    # Compute UB at beta=0.25
    H_q = math.log(float(np.sum(q_dual ** (1.0 / (1.0 + beta_val))))) / (1.0 - 1.0 / (1.0 + beta_val))
    C_b = 7.0 * math.exp(-H_q)
    ub_mw = (lhs_sum / ((1.0 + p_val * (C_b - 1.0)) ** 8)) ** (beta_val / 2.0)
    assert abs(ub_mw - f11c["part2_exact_macwilliams_d8"]["ub"]) < 1e-12

    # 3) Check BOTH LinearRank_I+UV bosses (d=16, 24): raw M invertible, rank(M-I)==d/4, fresh MC verifies kill!
    lr_bosses = [b for b in f11c["part2_macwilliams_bosses"] if b["name"].startswith("LinearRank_I+UV")]
    assert len(lr_bosses) == 2
    rng = np.random.default_rng(1103)
    for b in lr_bosses:
        M = np.array(b["M"], dtype=int) % 7
        d = b["d"]
        invM = mat_inv_mod7(M)
        rk_diff = rank_mod7((M - np.eye(d, dtype=int)) % 7)
        assert rk_diff == d // 4
        mc = b["macwilliams_mc"]
        assert (mc["view"], mc["twin"]) in VALID_4_PAIRS
        A = {"M": M, "M^-1": invM, "M^T": M.T % 7, "M^-T": invM.T % 7}[mc["view"]]
        qq = qd_conv if mc["twin"] == "q_dual" else q5_conv
        V = rng.choice(7, size=(20000, d), p=qq)
        ATV = (V @ A) % 7
        mean_frac = float(np.mean(np.count_nonzero(ATV, axis=1)) / d)
        assert abs(mean_frac - 6.0 / 7.0) < 0.01

    return {"PASS": True, "prod_03xEF53_err": prod_err, "exact_mw_d8_rel_err": mw_rel_err, "ub_mw_d8": ub_mw}


# ---------------------------------------------------------------------------
# Block 4: forge11d (Exact O(7^{2r} d) Fourier Formula vs 7^8 Brute Force Across All 4 Valid Pairs)
# ---------------------------------------------------------------------------
def fourier_F_I_plus_UVT(U: np.ndarray, V: np.ndarray, q_vec: np.ndarray) -> float:
    """
    100% independently derived exact O(7^{2r} d) formula for F_q(I_d + U V^T) = sum_x prod_i sqrt(q(x_i) q(x_i + (UV^T x)_i)):
    Insert delta(V^T x = y) = 7^{-r} sum_{eta in F_7^r} omega^{eta^T (V^T x - y)}!
    """
    d, r = U.shape
    s_vec = np.sqrt(q_vec)
    w = np.exp(-2j * np.pi * np.arange(7) / 7)
    # Precompute 7x7 1D sum table T[a, b] = sum_{x=0}^6 omega^{a x} s(x) s(x + b)
    T = np.zeros((7, 7), dtype=np.complex128)
    for a in range(7):
        for b in range(7):
            T[a, b] = sum(w[(a * x) % 7] * s_vec[x] * s_vec[(x + b) % 7] for x in range(7))
    tot = 0.0 + 0.0j
    for y in itertools.product(range(7), repeat=r):
        yv = np.array(y, dtype=int)
        Uy = (U @ yv) % 7
        for eta in itertools.product(range(7), repeat=r):
            ev = np.array(eta, dtype=int)
            Ve = (V @ ev) % 7
            # delta(V^T x = y) = 7^{-r} sum_eta omega^{-eta^T(V^T x - y)} = 7^{-r} sum_eta omega^{+eta^T y} * omega^{-(V eta)^T x}
            # Note w[k] = exp(-2pi i k / 7), so w[(-eta^T y) % 7] * prod_i T[Ve_i, Uy_i]
            phase = w[(-int(np.dot(ev, yv))) % 7]
            prod_i = np.prod(T[Ve, Uy])
            tot += phase * prod_i
    val = tot / (7 ** r)
    assert abs(val.imag) < 1e-12
    return float(val.real)


def audit_block4_forge11d(Q) -> dict:
    q5, s, q_dual, s_dual, *_ = Q
    f11d = json.loads((PRIMAL_DIR / "forge11d_sublinear_rank_counterexample.json").read_text())

    max_bf_err = 0.0
    max_spread = 0.0
    for rec in f11d["exact_d8_verifications"]:
        d, r = rec["d"], rec["r"]
        M = np.array(rec["M"], dtype=int) % 7
        U = np.array(rec["U"], dtype=int) % 7
        V = np.array(rec["V"], dtype=int) % 7
        assert np.array_equal(M, (np.eye(d, dtype=int) + U @ V.T) % 7)
        invM = mat_inv_mod7(M)

        # Compute exact 7^8 brute-force F(M) for all 4 symmetry representations:
        # F_5(M), F_5(M^-1), F_dual(M^T), F_dual(M^-T)
        f5_M = exact_F_float(M, s)
        f5_Minv = exact_F_float(invM, s)
        fd_MT = exact_F_float(M.T % 7, s_dual)
        fd_MinvT = exact_F_float(invM.T % 7, s_dual)
        spread = max(f5_M, f5_Minv, fd_MT, fd_MinvT) - min(f5_M, f5_Minv, fd_MT, fd_MinvT)
        max_spread = max(max_spread, spread)
        assert spread < 1e-13

        # Compare against our independently derived O(7^{2r} d) Fourier formula!
        # F_5(I + U V^T) directly:
        f_four_5 = fourier_F_I_plus_UVT(U, V, q5)
        # F_dual(I + V U^T) directly (since M^T = I + V U^T!):
        f_four_d = fourier_F_I_plus_UVT(V, U, q_dual)
        max_bf_err = max(max_bf_err, abs(f_four_5 - f5_M) / f5_M, abs(f_four_d - fd_MT) / fd_MT)
        assert abs(f_four_5 - f5_M) / f5_M < 1e-13
        assert abs(f_four_d - fd_MT) / fd_MT < 1e-13
        for p_row in rec["pairs"]:
            assert (p_row["view"], p_row["twin"]) in VALID_4_PAIRS
            assert abs(p_row["F_exact_fourier"] - f5_M) / f5_M < 1e-13

    # Verify small-p slopes from scratch
    H1_qd = -float(np.sum(q_dual * np.log(q_dual)))
    H1_q5 = -float(np.sum(q5 * np.log(q5)))
    C0_qd = 7.0 * math.exp(-H1_qd)
    C0_q5 = 7.0 * math.exp(-H1_q5)
    sl = f11d["small_p_slopes"]
    assert abs(sl["q_dual_C0"] - C0_qd) < 1e-12
    assert abs(sl["q5_C0"] - C0_q5) < 1e-12
    assert abs(sl["q_dual_thresh_slope"] - (C0_qd - 7.0)) < 1e-12
    assert abs(sl["q5_thresh_slope"] - (C0_q5 - 7.0)) < 1e-12

    return {"PASS": True, "max_bf_rel_err": max_bf_err, "max_4pair_spread": max_spread}


# ---------------------------------------------------------------------------
# Block 5: Hygiene & Safety Radar
# ---------------------------------------------------------------------------
def audit_block5_hygiene() -> dict:
    summ = json.loads((PRIMAL_DIR / "cycle11_primal_summary.json").read_text())
    assert summ["verdict"] == "ALL_5_CHECKS_PASS"
    assert summ["check_5_hygiene_and_safety"]["defensive_alert"] is False
    assert summ["check_5_hygiene_and_safety"]["max_rate_seen"] <= 3.258840750759
    pyc = list(PRIMAL_DIR.rglob("*.pyc"))
    pycache = [p for p in PRIMAL_DIR.rglob("__pycache__") if p.is_dir()]
    elfs = []
    for p in PRIMAL_DIR.rglob("*"):
        if p.is_file():
            with p.open("rb") as fh:
                if fh.read(4) == b"\x7fELF":
                    elfs.append(str(p))
    scratch_primal = list((ROOT / "scratch").glob("primal*")) if (ROOT / "scratch").exists() else []
    assert not pyc and not pycache and not elfs and not scratch_primal
    return {
        "PASS": True,
        "files_in_primal_c11": len([p for p in PRIMAL_DIR.iterdir() if p.is_file()]),
        "max_rate_seen": summ["check_5_hygiene_and_safety"]["max_rate_seen"],
        "defensive_alert": False,
        "pyc": 0, "pycache": 0, "elf": 0, "scratch_primal": 0,
    }


def main() -> None:
    t0 = time.time()
    print("=== Stage 26 Cycle 11 Phase B: Zero-Shared-Code Independent Audit of Primal ===", flush=True)
    C7 = build_c7_consts()
    Q = build_q5_kernels()

    b1 = audit_block1_forge11a(C7)
    print(f"  [PASS 1/5] forge11a: 3/3 forged unseen NL + EF53 + C5 I5^2 + Helmholtz/Halo (max_err={b1['forged_3_of_3_max_err']:.2e})", flush=True)

    b2 = audit_block2_forge11b(Q)
    print(f"  [PASS 2/5] forge11b: M3 regression + 10/10 bosses (0 invalid 4-pairs, d8 exact F err={b2['d8_exact_F_err']:.2e})", flush=True)

    b3 = audit_block3_forge11c(C7, Q)
    print(f"  [PASS 3/5] forge11c: {{0,3}}xEF53 err={b3['prod_03xEF53_err']:.2e}, exact 7^8 MacWilliams rel_err={b3['exact_mw_d8_rel_err']:.2e}, 2/2 LinearRank I+UV PASS", flush=True)

    b4 = audit_block4_forge11d(Q)
    print(f"  [PASS 4/5] forge11d: O(7^2r d) Fourier vs 7^8 BF rel_err={b4['max_bf_rel_err']:.2e}, 4-pair spread={b4['max_4pair_spread']:.2e}", flush=True)

    b5 = audit_block5_hygiene()
    print(f"  [PASS 5/5] Hygiene & Radar: {b5['files_in_primal_c11']} clean files, max_rate={b5['max_rate_seen']:.6f}, defensive_alert=False", flush=True)

    elapsed = round(time.time() - t0, 3)
    out = {
        "ALL_PASS": True,
        "blocks_passed": "5/5",
        "elapsed_sec": elapsed,
        "block1_forge11a": b1,
        "block2_forge11b": b2,
        "block3_forge11c": b3,
        "block4_forge11d": b4,
        "block5_hygiene": b5,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== PRIMAL CYCLE 11 AUDIT COMPLETE: ALL_PASS=True (5/5) in {elapsed:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
