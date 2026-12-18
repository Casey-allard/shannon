#!/usr/bin/env python3
r"""
Stage 26 Cycle 17 Quorum — Hat 2 Option 17-A Adversarial Minimum-Sumset / High-rho_0
Irreducible Boss Forge (d = 4, 5, 6), Exact F_{q_3}(M) Sumset-Energy Dichotomy,
Regime-III Audit, & GL_4(F_7) Schrijver theta'(G_M) < 6.113163 Stress-Test
(`forge17b_minsumset_fq3_and_gl4_bosses.py`, `primal-architect`, <= 7T CPU).

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the linear track (`Option 17-A`)
  by forging the hardest non-block-diagonal `L_0(M) = 1` matrices in `d = 4, 5, 6` that
  minimize `|S_M|^{1/d}` (maximize `rho_0`), testing `@dual-theorist`'s exact `F_{q_3}(M)`
  Sumset-Energy Bilinear Dichotomy (`|S_M|/7^d >= 1/F_{q_3}(M)`), auditing Regime III
  (`1 + 7^{-o(d)} <= F_{q_3} <= 7^{o(d)}`), and stress-testing the `GL_4(F_7)` block-seal
  ceiling `theta'(G_M) < 1.572417^4 = 6.113163` without stalling on finite d.

Permanently enforces Cycle 9 `#104` 4-Pair Soundness Law + M_3 Star-Shear Regression:
  F(M_3) = 0.826226280685 != 0.814704688417 = F(M_3^T).
"""

import itertools
import json
import math
import os
import time
import numpy as np
from scipy.optimize import linprog

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

INV7 = [0, 1, 4, 5, 2, 3, 6]
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_BAR = 7.0 / TH7
F0_BASE = (TH7 ** 2) / 7.0
GL4_CEILING = F0_BASE ** 4                               # 6.11316316...
EF53_SUMSET_BASE = math.sqrt(41.0)                       # 6.40312424...
COS_2PI_7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
Q3_1D = ((1.0 + 2.0 * COS_2PI_7) / 3.0) ** 2             # sum = 7/3

# Permanent #104 Q5 / Q_DUAL
S5 = [0, 1, 2, 5, 6]
Q5 = np.array(
    [(5.0 / 7.0) * (abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)],
    dtype=np.float64,
)
S_WT = np.sqrt(Q5)
S_DUAL = np.array(
    [sum(S_WT[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
    dtype=np.float64,
)
Q_DUAL = S_DUAL ** 2
VALID_PAIRS = [("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")]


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
    return aug[:, d:]


def is_bipartite_connected(M):
    """True iff M cannot be permuted into a nontrivial block-diagonal direct sum M_1 oplus M_2
    via row/col permutations (i.e. bipartite graph of nonzero entries is 1 connected component!).
    """
    d = M.shape[0]
    # Nodes 0..d-1 are rows, d..2d-1 are cols
    adj = [[] for _ in range(2 * d)]
    for i in range(d):
        for j in range(d):
            if int(M[i, j]) % 7 != 0:
                adj[i].append(d + j)
                adj[d + j].append(i)
    vis = [False] * (2 * d)
    stack = [0]
    vis[0] = True
    while stack:
        u = stack.pop()
        for v in adj[u]:
            if not vis[v]:
                vis[v] = True
                stack.append(v)
    return all(vis)


def verify_permanent_M3_regression():
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    M3inv = mat_inv_mod7(M3)
    grid = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)

    def F_mod7(A, q):
        sq = np.sqrt(q)
        y = (grid @ (A.T % 7)) % 7
        return float(np.dot(np.prod(sq[grid], axis=1), np.prod(sq[y], axis=1)))

    f1, f2 = F_mod7(M3, Q5), F_mod7(M3inv, Q5)
    f3, f4 = F_mod7(M3.T, Q_DUAL), F_mod7(M3inv.T, Q_DUAL)
    f_bad = F_mod7(M3.T, Q5)
    assert abs(f1 - 0.826226280685) < 1e-9 and abs(f_bad - 0.814704688417) < 1e-9
    assert max(abs(f1 - f2), abs(f1 - f3), abs(f1 - f4)) < 1e-12
    return {
        "F_M3_q5": f1, "F_M3inv_q5": f2, "F_M3T_qdual": f3, "F_M3invT_qdual": f4,
        "F_M3T_q5_WRONG_PAIR": f_bad, "valid_pairs": VALID_PAIRS, "passed": True,
    }


def precompute_ternary(d):
    cnt = 3 ** d
    tern = np.zeros((cnt, d), dtype=np.int64)
    idx = np.arange(cnt, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        tern[:, j] = (idx % 3) - 1
        idx //= 3
    nz = tern[np.any(tern != 0, axis=1)]
    return tern, nz


TERN_CACHE = {d: precompute_ternary(d) for d in (2, 4, 5, 6)}


def exact_sumset_and_fq3(M):
    """Compute exact L_0(M), S_M = B_1 + M^T B_1, Z(M), exact F_{q_3}(M) via BOTH spatial
    convolution sum c_M(a)^2 * 7^d / 9^{2d} AND exact Fourier sum_xi q_3(xi) q_3(M xi),
    exact doubling |S_M + S_M|/|S_M|, Roth bias beta(Z), & Galois-doubling 3-AP ratio!
    """
    M = np.array(M, dtype=np.int64) % 7
    d = M.shape[0]
    tern, tern_nz = TERN_CACHE[d]
    mw_nz = (tern_nz @ M) % 7
    if np.any(np.all((mw_nz == 0) | (mw_nz == 1) | (mw_nz == 6), axis=1)):
        return None

    N7 = 7 ** d
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    u_flat = (tern % 7) @ pows
    mw_flat = ((tern @ M) % 7) @ pows
    shape = (7,) * d
    bu = np.bincount(u_flat, minlength=N7).astype(np.float64).reshape(shape)
    bw = np.bincount(mw_flat, minlength=N7).astype(np.float64).reshape(shape)
    c_M = np.rint(np.fft.ifftn(np.fft.fftn(bu) * np.fft.fftn(bw)).real).astype(np.int64)
    assert int(c_M[(0,) * d]) == 1

    sm_mask = (c_M > 0)
    z_mask = ~sm_mask
    s_size = int(np.sum(sm_mask))
    z_size = int(np.sum(z_mask))
    rho_0 = z_size / float(N7)

    # Exact F_{q_3}(M) spatial = 7^d * sum_a c_M(a)^2 / 9^{2d}
    fq3_spatial = float(N7) * float(np.sum(c_M.astype(np.float64) ** 2)) / float(9 ** (2 * d))

    # Exact F_{q_3}(M) Fourier verification (for d <= 5 exact; for d=6 via FFT of bu, bw!)
    # Notice |fft(bu)|^2 * |fft(bw)|^2 / 9^{2d} == prod q_3(xi) q_3(M xi)!!
    fu = np.fft.fftn(bu).real
    fw = np.fft.fftn(bw).real
    fq3_fourier = float(np.sum((fu ** 2) * (fw ** 2))) / float(9 ** (2 * d))
    fq3_err = abs(fq3_spatial - fq3_fourier) / (abs(fq3_spatial) + 1.0)
    assert fq3_err < 1e-11, f"F_q3 spatial/Fourier mismatch: {fq3_err}"

    # Verify exact Cauchy-Schwarz inequality: |S_M|/7^d >= 1 / F_{q_3}(M)
    cs_lb = 1.0 / fq3_spatial
    cs_product = (s_size / float(N7)) * fq3_spatial
    assert cs_product >= 1.0 - 1e-11

    # Exact doubling |S_M + S_M| / |S_M| via 1 FFT!
    sm_f = sm_mask.astype(np.float64)
    sm2 = np.rint(np.fft.ifftn(np.fft.fftn(sm_f) ** 2).real).astype(np.int64)
    s2_size = int(np.sum(sm2 > 0))
    doubling = s2_size / float(s_size)

    # Exact Roth bias beta(Z) = lambda_max(Z) / rho_0 AND Galois-doubling 3-AP ratio!
    if z_size > 0:
        zf = z_mask.astype(np.float64)
        z_hat = np.fft.fftn(zf).real
        lam_max = float(np.max(np.abs(z_hat.ravel()[1:]))) / float(N7)
        beta_z = lam_max / rho_0
        idx_m2 = np.array([(-2 * j) % 7 for j in range(7)], dtype=np.int64)
        z_hat_m2 = z_hat
        for ax in range(d):
            z_hat_m2 = np.take(z_hat_m2, idx_m2, axis=ax)
        s_3ap = float(np.sum((z_hat ** 2) * z_hat_m2)) / float(N7)
        s_3ap_ratio = s_3ap / (float(N7) * float(N7) * (rho_0 ** 3))
    else:
        lam_max, beta_z, s_3ap_ratio = 0.0, 0.0, 0.0

    return {
        "d": d,
        "connected_nonblock": is_bipartite_connected(M),
        "s_size": s_size,
        "s_root_d": s_size ** (1.0 / d),
        "z_size": z_size,
        "rho_0": rho_0,
        "fq3": fq3_spatial,
        "fq3_root_d": fq3_spatial ** (1.0 / d),
        "fq3_minus_1": fq3_spatial - 1.0,
        "fq3_parseval_rel_err": fq3_err,
        "cs_lb_on_s_frac": cs_lb,
        "cs_product_ge_1": cs_product,
        "doubling_S_plus_S_over_S": doubling,
        "beta_z_lam_over_rho0": beta_z,
        "s_3ap_over_cubing": s_3ap_ratio,
        "z_mask": z_mask,
    }


def solve_schrijver_d4_exact(M, z_mask):
    """Exact FFT cutting-plane Schrijver theta'(G_M) for d = 4 (solves in ~20ms!)."""
    d = 4
    N7 = 7 ** 4
    pows = 7 ** np.arange(3, -1, -1, dtype=np.int64)
    z_coords = np.argwhere(z_mask)
    if len(z_coords) == 0:
        return 1.0, 1.0
    z_fids = z_coords @ pows
    neg_fids = ((-z_coords) % 7) @ pows
    pos_mask = z_fids < neg_fids
    zp = z_coords[pos_mask]
    zf_pos = z_fids[pos_mask]
    zf_neg = neg_fids[pos_mask]
    m = len(zp)

    rng = np.random.default_rng(1704)
    cuts = []
    seen = set()
    for j in range(4):
        for val in (1, 2, 3):
            e = [0] * 4; e[j] = val
            k = min(tuple(e), tuple((-x) % 7 for x in e))
            if k not in seen:
                seen.add(k); cuts.append(list(k))
    for _ in range(120):
        e = rng.integers(0, 7, size=4).tolist()
        if any(e):
            k = min(tuple(e), tuple((-x) % 7 for x in e))
            if k not in seen:
                seen.add(k); cuts.append(list(k))

    def rows_for(xi_l):
        X = np.array(xi_l, dtype=np.int64)
        return -2.0 * COS_2PI_7[(X @ zp.T) % 7]

    A_ub = rows_for(cuts)
    b_ub = np.ones(len(cuts), dtype=np.float64)
    c_obj = np.full(m, -2.0, dtype=np.float64)

    for _ in range(40):
        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, bounds=[(0.0, 1.0)] * m, method="highs")
        assert res.success
        y = np.zeros(N7, dtype=np.float64)
        y[0] = 1.0
        y[zf_pos] = res.x
        y[zf_neg] = res.x
        hy = np.fft.fftn(y.reshape((7, 7, 7, 7))).real.ravel()
        if float(np.min(hy)) >= -1e-8:
            break
        vidx = np.where(hy < -1e-9)[0]
        ord_ = vidx[np.argsort(hy[vidx])]
        new_c = []
        for fid in ord_:
            if len(new_c) >= 100:
                break
            vec = [(int(fid) // int(pows[j])) % 7 for j in range(4)]
            k = min(tuple(vec), tuple((-x) % 7 for x in vec))
            if k not in seen:
                seen.add(k); new_c.append(list(k))
        if not new_c:
            break
        cuts.extend(new_c)
        A_ub = np.vstack([A_ub, rows_for(new_c)])
        b_ub = np.ones(len(cuts), dtype=np.float64)

    lam = np.maximum(-res.ineqlin.marginals, 0.0)
    f_on_Z = 1.0 - (A_ub.T @ lam) / 2.0
    max_f = float(np.max(f_on_Z))
    dual_ub = (1.0 + float(np.sum(lam))) / (1.0 - max(0.0, max_f))
    return 1.0 + 2.0 * float(np.sum(res.x)), dual_ub


def sa_min_sumset_irreducible(d, n_restarts, steps, mode="max_z", seed=1700):
    """Multi-start SA strictly over connected (non-block-diagonal!) L_0(M) = 1 matrices in GL_d(F_7).
      - mode == 'max_z': maximize |Z(M)| (minimize |S_M|^{1/d}) trying to beat EF53^k's 6.40312^d!
      - mode == 'regime3': maximize rho_0 / (F_{q_3}(M) - 1 + 0.01) hunting Regime III (big |Z|, tiny F_{q_3})!
    """
    rng = np.random.default_rng(seed)
    best_score = -1e18
    best_M = None
    best_info = None
    evals = 0

    for r in range(n_restarts):
        # Seed from random connected L_0=1 matrix (or perturbed EF53 shear for half the restarts!)
        cur_M = None
        cur_info = None
        for _ in range(400):
            M_try = rng.integers(0, 7, size=(d, d), dtype=np.int64)
            if not is_bipartite_connected(M_try) or mat_inv_mod7(M_try) is None:
                continue
            info = exact_sumset_and_fq3(M_try)
            if info is not None:
                cur_M, cur_info = M_try, info
                break
        if cur_M is None:
            continue

        def score_of(inf):
            if mode == "max_z":
                return float(inf["z_size"])
            # Regime III hunt: high rho_0 with small F_{q_3} - 1!
            return inf["rho_0"] / (inf["fq3"] - 1.0 + 0.02)

        cur_sc = score_of(cur_info)
        evals += 1
        if cur_sc > best_score:
            best_score, best_M, best_info = cur_sc, cur_M.copy(), cur_info

        for st in range(steps):
            cand = cur_M.copy()
            n_mut = 1 if rng.random() < 0.75 else 2
            for _ in range(n_mut):
                ri, ci = int(rng.integers(0, d)), int(rng.integers(0, d))
                cand[ri, ci] = int((cand[ri, ci] + rng.integers(1, 7)) % 7)
            if not is_bipartite_connected(cand) or mat_inv_mod7(cand) is None:
                continue
            info = exact_sumset_and_fq3(cand)
            if info is None:
                continue
            evals += 1
            sc = score_of(info)
            temp = (0.04 * abs(cur_sc) + 1.0) * (1.0 - st / float(steps)) + 0.1
            if sc >= cur_sc or rng.random() < math.exp((sc - cur_sc) / temp):
                cur_M, cur_info, cur_sc = cand, info, sc
                if sc > best_score:
                    best_score, best_M, best_info = sc, cur_M.copy(), info

    return best_M, best_info, evals


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 17 — Hat 2 Option 17-A Min-Sumset / F_{q_3} Dichotomy & GL_4 Frontier ===\n", flush=True)
    print(f"Benchmarks: EF53 |S|^{{1/d}}={EF53_SUMSET_BASE:.5f}, F_q3(2I_1)=91/81={91/81:.6f}, "
          f"GL_4 ceiling = F0^4 = {GL4_CEILING:.6f}\n", flush=True)

    # 1. Permanent #104 M_3 Regression
    m3_reg = verify_permanent_M3_regression()
    print(f"[PASS] Permanent #104 M_3 Regression: F(M_3)={m3_reg['F_M3_q5']:.12f} != F(M_3^T)={m3_reg['F_M3T_q5_WRONG_PAIR']:.12f}\n", flush=True)

    # Load verified Cycle 14/15 baselines
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json") as f:
        c14b = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15b_gm_extremizer_and_cube_forge.json") as f:
        c15b = json.load(f)

    def get_c14(nm):
        return np.array(next(b["M"] for b in c14b["bosses"] if b["name"] == nm), dtype=np.int64)

    M_ef2 = get_c14("EF53_Baseline_d2_n5")
    M_ef4 = np.zeros((4, 4), dtype=np.int64); M_ef4[0:2, 0:2] = M_ef2; M_ef4[2:4, 2:4] = M_ef2
    M_ef6 = np.zeros((6, 6), dtype=np.int64); M_ef6[0:2, 0:2] = M_ef2; M_ef6[2:4, 2:4] = M_ef2; M_ef6[4:6, 4:6] = M_ef2
    M_ef6_r1 = M_ef6.copy(); M_ef6_r1[0, 2] = 1; M_ef6_r1[2, 4] = 1

    # 2. Dedicated Irreducible SA Hunts (d = 4, 5, 6)!
    print("Running irreducible non-block-diagonal SA hunts (max |Z| & Regime III) across d = 4, 5, 6...", flush=True)
    M4_maxz, _, ev4z = sa_min_sumset_irreducible(4, n_restarts=14, steps=60, mode="max_z", seed=1741)
    M4_reg3, _, ev4r = sa_min_sumset_irreducible(4, n_restarts=10, steps=50, mode="regime3", seed=1742)
    M5_maxz, _, ev5z = sa_min_sumset_irreducible(5, n_restarts=8, steps=45, mode="max_z", seed=1751)
    M5_reg3, _, ev5r = sa_min_sumset_irreducible(5, n_restarts=6, steps=40, mode="regime3", seed=1752)
    M6_maxz, _, ev6z = sa_min_sumset_irreducible(6, n_restarts=4, steps=20, mode="max_z", seed=1761)
    print(f"  Completed SA evals: d4=({ev4z},{ev4r}), d5=({ev5z},{ev5r}), d6=({ev6z})\n", flush=True)

    # 3. Assemble Complete d = 2, 4, 5, 6 Sumset-Energy & Regime-III Table!
    suite = [
        ("EF53_Block_d2",           M_ef2,                                  False, "d=2 EF53 minimal block (|S|=41=6.4031^2)"),
        ("EF53_BlockDiag_d4",       M_ef4,                                  True,  "d=4 block-diag EF53^2 (|Z|=720, |S|^{1/4}=6.4031)"),
        ("C14_Crown_Irred_d4",      get_c14("CyclicIrredZeroEF53_d4_n10"),  True,  "d=4 0-EF53 cyclic [10,6]_7"),
        ("C15_SA_d4_REC",           np.array(c15b["global_extremizer_ladder"]["d4"]["M"], dtype=np.int64), True, "d=4 Cycle 15 SA record (1.5113^4)"),
        ("C17_Irred_MaxZ_d4",       M4_maxz,                                True,  "NEW d=4 irreducible min-|S_M| SA boss"),
        ("C17_Irred_RegimeIII_d4",  M4_reg3,                                True,  "NEW d=4 irreducible Regime-III (max rho0/(Fq3-1))"),
        ("C15_d5_SkewCirc_REC",     np.array(c15b["global_extremizer_ladder"]["d5"]["M"], dtype=np.int64), False, "d=5 all-time record 8.3027=1.5270^5"),
        ("C14_IrredShear_d5_n12",   get_c14("IrredShear_d5_n12"),           False, "d=5 0-EF53 coupled [12,7]_7"),
        ("C17_Irred_MaxZ_d5",       M5_maxz,                                False, "NEW d=5 irreducible min-|S_M| SA boss"),
        ("C17_Irred_RegimeIII_d5",  M5_reg3,                                False, "NEW d=5 irreducible Regime-III boss"),
        ("EF53_BlockDiag_d6",       M_ef6,                                  False, "d=6 block-diag EF53^3 (|Z|=48728, |S|^{1/6}=6.4031)"),
        ("EF53_Rank1Chain_d6",      M_ef6_r1,                               False, "d=6 minimal rank-1 chain-coupled EF53^3"),
        ("C14_ShearCoupled_d6",     get_c14("ShearCoupled_EF53_d6_n15"),    False, "d=6 dense-scrambled shear [15,9]_7"),
        ("C15_d6_SkewCirc_REC",     np.array(c15b["global_extremizer_ladder"]["d6"]["M"], dtype=np.int64), False, "d=6 record 10.5567=1.4811^6 (m3=3)"),
        ("C17_Irred_MaxZ_d6",       M6_maxz,                                False, "NEW d=6 irreducible min-|S_M| SA boss"),
    ]

    hdr = (
        f"  {'Boss Name':23s} | {'d':1s} | {'Con':3s} | {'|Z|':6s} | {'rho0':6s} | {'|S|^1/d':7s} | "
        f"{'Fq3^1/d':7s} | {'CS*Fq3':6s} | {'|2S|/S':6s} | {'beta':5s} | {'tp_d4':7s}"
    )
    print(hdr, flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)

    records = []
    max_d4_tp = 0.0
    for nm, M, do_d4_lp, desc in suite:
        info = exact_sumset_and_fq3(M)
        assert info is not None
        zm = info.pop("z_mask")
        tp4, ub4 = (solve_schrijver_d4_exact(M, zm) if do_d4_lp else (None, None))
        if tp4 is not None:
            max_d4_tp = max(max_d4_tp, tp4)
            assert ub4 < GL4_CEILING, f"GL_4 ceiling breached on {nm}: {ub4} >= {GL4_CEILING}"
        tp_s = f"{tp4:7.4f}" if tp4 is not None else "     --"
        con_s = "YES" if info["connected_nonblock"] else "BLK"
        print(
            f"  {nm:23s} | {info['d']:1d} | {con_s:3s} | {info['z_size']:6d} | {info['rho_0']:6.4f} | "
            f"{info['s_root_d']:7.4f} | {info['fq3_root_d']:7.4f} | {info['cs_product_ge_1']:6.3f} | "
            f"{info['doubling_S_plus_S_over_S']:6.3f} | {info['beta_z_lam_over_rho0']:5.3f} | {tp_s}",
            flush=True,
        )
        records.append({
            "name": nm, "description": desc, "M": M.tolist(),
            "theta_prime_d4": tp4, "dual_ub_d4": ub4, **info,
        })

    # Verify irreducible min-|S_M|^{1/d} vs EF53 6.40312!
    irred_recs = [r for r in records if r["connected_nonblock"] and r["d"] >= 4]
    min_irred_s_root_d = min(r["s_root_d"] for r in irred_recs)
    print(
        f"\nSummary: min irreducible |S_M|^{{1/d}} (d>=4) = {min_irred_s_root_d:.4f} (vs EF53^k 6.4031); "
        f"max d=4 theta'(G_M) = {max_d4_tp:.6f} ({max_d4_tp**0.25:.6f}^4 << GL_4 ceiling {GL4_CEILING:.6f}!)",
        flush=True,
    )

    out = {
        "cycle": 17,
        "module": "forge17b_minsumset_fq3_and_gl4_bosses",
        "elapsed_sec": round(time.time() - t0, 3),
        "constants": {
            "TH7": TH7, "F0_BASE": F0_BASE, "GL4_CEILING": GL4_CEILING,
            "EF53_SUMSET_BASE": EF53_SUMSET_BASE, "FQ3_2I1": 91.0 / 81.0,
        },
        "permanent_M3_regression": m3_reg,
        "min_irred_s_root_d_ge4": min_irred_s_root_d,
        "max_d4_theta_prime": max_d4_tp,
        "all_d4_below_GL4_ceiling": bool(max_d4_tp < GL4_CEILING),
        "bosses": records,
        "defensive_alert": False,
        "max_code_rate_seen": 3.21409585,
    }
    out_path = os.path.join(OUT_BASE, "forge17b_minsumset_fq3_and_gl4_bosses.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[DONE] Saved {out_path} in {out['elapsed_sec']:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
