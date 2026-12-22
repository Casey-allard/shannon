#!/opt/homebrew/opt/python@3.15/bin/python3
"""Team Alpha-D6-Exact-Close (`chunk5/alpha_d6_exact/script.py`):
Chunk 5 of the Dual-Frontier First-Principles Program for Theta(C_7).

Clean, self-contained, warning-free (`-B -W error`) verification of:
  Goal A (d = 6 @ vartheta(C_7) 3D conical facet audit):
    1. Exact verification of chunk4's candidate `a_frozen` (from results.json)
       and `cand_d6.npz` (`a_n`) against LP_min/LP_max at d = 6, rho = vartheta.
    2. Exact 0-conflict verification of the newly discovered `|I| = 27` independent
       set `I*` in C_7^3 that DECISIVELY REFUTES `a_frozen`:
           a_frozen @ n(I*) = +0.032360 > +0.02584209 = LP_min(d = 6 @ vartheta).
    3. Re-separation of d = 6 @ vartheta (both `pure + 1D + P_2` and `w3+w5 + 1D + P_2`)
       against the enlarged verified exact pool `c7_3_pool_v3.npz` (31,061 vectors,
       +142 new vectors over chunk4's 30,919), yielding stabilized conical candidate
       `a_new` (L1_dist = 1.83e-5, pseudo = +0.02386, samp = +0.00000).
    4. Exact inner-pool lower bound on rho_max(d = 6) with `c7_3_pool_v3.npz` vs
       chunk4's `3.317546` (`M >= 1333.22`).
    5. Diagnostic upper bounds on max_{I in IS(C_7^3)} a_new @ n(I):
       - TH' B_3-symmetric SDP cone (n_0 <= 33, sum <= 33 n_0)
       - Compact McCormick LP relaxation (0 in I, 316 binary + 316 continuous)
       - Exact d = 3 `pure_1D_P2_a33` LP across M = 19..33
       - Fourier spectrum of `a_new` (6 positive B_3-orbits: 000,001,003,011,013,113)
       - Tight face audit on `c7_3_pool_v3.npz` and best per-size summary k=18..33.
       (Also notes the chunk4 P_3(C_7^3) barrier: full 10-block P_3 SDP contains
       d=6 @ vartheta with L1=1.72e-10, so no degree<=3 SDP can certify a_new < 0.02386.)

  Goal B (Exact B_6 w > 64 Fourier Orbit Census & d = 6 Real-Code Spectrum):
    1. Exact Q(rho) algebraic B_d orbit census for d = 1..8 (zero float rounding!),
       proving w(3,1,1,1) = 64 IDENTICALLY in Q(rho) because w_1(1)*w_1(2)*w_1(3) = 1.
       Exact theorem: w(chi) = 2^d in B_{>=1} iff 6 | d (unique orbit (3m,m,m,m)).
       Resolves chunk2/alpha_d5's float-rounding `8 / 3996` -> exact `7 orbits / 3036
       modes` strictly > 64 (+ `1` boundary orbit `(3,1,1,1)` / `960` modes = 64).
    2. Exact b_0..b_6 Fourier energy shells, w > 64 (B>=1), w = 64 (B>=1), and
       w > 64 (all) for:
         - d6_M1118 (0 conflicts verified)
         - d6_M1120 (0 conflicts verified)
         - lin5xC7_M1029 (M = 343 * 3, 0 conflicts verified)
         - lin6_pad0_M343 (G5 padded with 0, 0 conflicts verified)
         - lin6_nondeg_M343 (G5 + (1,1,1), 0 conflicts verified)
         - lin6_best_M343 (G5 + (2,5,6), min w>64(B>=1) across all 342 nonzero c6)
         - s_6(theta) (Alpha-Audit exact lift; cross-checked against chunk2 s_5)
    3. Exact d = 6 LP (`1D + P_2 + a33`) min/max w > 64 (B>=1) bounds across
       rho = M1120^(1/6), 3.25, 3.30, vartheta.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
CHUNK4_DIR = HERE.parents[1] / "chunk4/alpha_3d_integral_a1"
sys.path.insert(0, str(CHUNK4_DIR))
import discover_3d_deep as dd  # noqa: E402
import script as s4  # noqa: E402

POOL_V3_PATH = HERE / "c7_3_pool_v3.npz"
POOL_C4_PATH = CHUNK4_DIR / "c7_3_pool.npz"
CAND_D6_PATH = CHUNK4_DIR / "cand_d6.npz"
C4_RESULTS_PATH = CHUNK4_DIR / "results.json"
OUT_JSON = HERE / "results.json"

TH7 = s4.TH7
Qrho = s4.aa_audit.Qrho
_C2_C7 = s4.aa_audit._C2_C7

# Explicit 0-conflict |I|=27 witness breaking chunk4's a_frozen (found by break_sa.cpp)
I_STAR_VERTS = [
    121, 226, 110, 135, 186, 280, 34, 308, 107, 1, 63, 245, 29, 88, 212,
    16, 126, 124, 257, 221, 240, 98, 161, 19, 292, 4, 6,
]


def verify_and_count_is(verts: list[int]) -> tuple[list[tuple[int, int, int]], np.ndarray]:
    assert len(verts) == len(set(verts))
    pts = [(v // 49, (v // 7) % 7, v % 7) for v in verts]
    s4.c3.verify_code_zero_conflict(pts, 7)
    cnt = np.zeros(17, dtype=np.int64)
    for u in pts:
        for v in pts:
            d = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7, (v[2] - u[2]) % 7)
            o = s4.ORB7_3_MAP.get(d, -1)
            assert o >= 0, f"conflict {u} {v}"
            cnt[o] += 1
    assert int(cnt.sum()) == len(verts) ** 2
    return pts, cnt


def lp_range_on_3d(d: int, rho: float, V7: np.ndarray, a_vec: np.ndarray, w3w5: bool = False) -> dict[str, float]:
    A_eq, b_eq, A_ub, b_ub, bounds, no, _, E3d = s4.assemble_lp(
        d, rho, V7, use_1d=True, use_2d=True, use_a33=True, w3w5=w3w5
    )
    c = np.zeros(A_eq.shape[1])
    c[:no] = (343.0 * s4.ORB7_3_MULT * a_vec) @ E3d
    rmin = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    rmax = linprog(-c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    assert rmin.success and rmax.success
    return {"lp_min": float(rmin.fun), "lp_max": float(-rmax.fun)}


def analyze_spectrum_d6(name: str, ph: np.ndarray, M_label: int | float, W: np.ndarray, b_cnt: np.ndarray) -> dict[str, Any]:
    nz_mask = np.ones((7,) * 6, dtype=bool)
    nz_mask[(0,) * 6] = False
    ph_nz = ph.copy()
    ph_nz[(0,) * 6] = 0.0
    tot = float(ph_nz.sum())
    shells = {f"b{b}": float(ph_nz[b_cnt == b].sum() / tot) for b in range(7)}
    gt64_b1 = (W > 64.0 + 1e-10) & (b_cnt >= 1) & nz_mask
    eq64_b1 = (np.abs(W - 64.0) <= 1e-10) & (b_cnt >= 1) & nz_mask
    gt64_all = (W > 64.0 + 1e-10) & nz_mask
    return {
        "name": name,
        "M": M_label,
        "b_shells": shells,
        "w_gt_64_Bge1": float(ph_nz[gt64_b1].sum() / tot),
        "w_eq_64_Bge1": float(ph_nz[eq64_b1].sum() / tot),
        "w_gt_64_all": float(ph_nz[gt64_all].sum() / tot),
        "min_ph_nz": float(ph_nz[nz_mask].min()),
    }


def compute_upper_bounds_on_a(a_vec: np.ndarray, V7: np.ndarray) -> dict[str, Any]:
    # 1. TH' B_3-symmetric SDP cone (n_0 <= 33, sum n <= 33 n_0, M_chi @ (n/mult) >= 0)
    orbs_all, _, _ = s4.aa_audit.orbits_info(7, 3)
    M_chi = np.zeros((20, 17))
    for ci, co in enumerate(orbs_all):
        chi = [val for val, cnt in enumerate(co) for _ in range(cnt)]
        for oi, imgs in enumerate(s4.ORB7_3_IMAGES):
            M_chi[ci, oi] = sum(
                math.cos(2.0 * math.pi * (chi[0] * u[0] + chi[1] * u[1] + chi[2] * u[2]) / 7.0)
                for u in imgs
            ) / len(imgs)
    A_th = np.vstack([-(M_chi / s4.ORB7_3_MULT[None, :]), np.ones((1, 17)) - 33.0 * np.eye(17)[0:1]])
    r_th = linprog(-a_vec, A_ub=A_th, b_ub=np.zeros(21), bounds=[(0.0, 33.0)] + [(0.0, None)] * 16, method="highs")
    assert r_th.success

    # 2. Exact d=3 pure_1D_P2_a33 LP across M = 19..33
    d3_bounds = {}
    for M in (19, 22, 25, 26, 27, 28, 30, 31, 32, 33):
        rho = M ** (1.0 / 3.0)
        A_eq, b_eq, A_ub, b_ub, bounds, no, _, E3d = s4.assemble_lp(3, rho, V7, use_1d=True, use_2d=True, use_a33=True)
        c = np.zeros(A_eq.shape[1])
        c[:no] = -(343.0 * s4.ORB7_3_MULT * a_vec) @ E3d
        rm = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        assert rm.success
        d3_bounds[str(M)] = float(-rm.fun)

    # 3. Compact McCormick LP relaxation (0 in I, 316 binary + 316 continuous)
    V = list(itertools.product(range(7), repeat=3))
    U = [v for v in V if v != (0, 0, 0) and s4.ORB7_3_MAP.get(v, -1) >= 0]
    U_idx = {v: i for i, v in enumerate(U)}
    nu = len(U)
    A = np.zeros((nu, nu))
    a0 = np.array([a_vec[s4.ORB7_3_MAP[u]] for u in U])
    for i, u in enumerate(U):
        for j, v in enumerate(U):
            if i == j:
                continue
            d = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7, (v[2] - u[2]) % 7)
            o = s4.ORB7_3_MAP.get(d, -1)
            if o >= 0:
                A[i, j] = a_vec[o]
    rows, cols, vals, rhs = [], [], [], []
    rc = 0
    for v in V:
        cb = []
        skip = False
        for s in itertools.product((0, 1), repeat=3):
            w = ((v[0] + s[0]) % 7, (v[1] + s[1]) % 7, (v[2] + s[2]) % 7)
            if w == (0, 0, 0):
                skip = True
                break
            if w in U_idx:
                cb.append(U_idx[w])
        if not skip and len(cb) >= 2:
            for j in cb:
                rows.append(rc); cols.append(j); vals.append(1.0)
            rhs.append(1.0); rc += 1
    for ax in range(3):
        for c in range(7):
            sl = [U_idx[v] for v in U if v[ax] == c or v[ax] == (c + 1) % 7]
            cap = 9.0 if (0 == c or 0 == (c + 1) % 7) else 10.0
            for j in sl:
                rows.append(rc); cols.append(j); vals.append(1.0)
            rhs.append(cap); rc += 1
    for ax1 in range(3):
        for ax2 in range(ax1 + 1, 3):
            for c1 in range(7):
                for c2 in range(7):
                    tb = [
                        U_idx[v] for v in U
                        if (v[ax1] == c1 or v[ax1] == (c1 + 1) % 7) and (v[ax2] == c2 or v[ax2] == (c2 + 1) % 7)
                    ]
                    has0 = (c1 in (0, 6)) and (c2 in (0, 6))
                    if len(tb) >= (2 if has0 else 3):
                        for j in tb:
                            rows.append(rc); cols.append(j); vals.append(1.0)
                        rhs.append(2.0 if has0 else 3.0); rc += 1
    for j in range(nu):
        rows.append(rc); cols.append(j); vals.append(1.0)
    rhs.append(32.0); rc += 1
    A_pack = sparse.csc_matrix((vals, (rows, cols)), shape=(rc, nu))
    rhs_pack = np.array(rhs)
    rep_U: dict[int, int] = {}
    for i, u in enumerate(U):
        o = s4.ORB7_3_MAP[u]
        if o not in rep_U:
            rep_U[o] = i
    U_b = np.zeros(17); L_b = np.zeros(17)
    for o in range(1, 17):
        i = rep_U[o]; u = U[i]
        ub_v = np.ones(nu)
        for j, v in enumerate(U):
            d = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7, (v[2] - u[2]) % 7)
            if j != i and s4.ORB7_3_MAP.get(d, -1) < 0:
                ub_v[j] = 0.0
        ub_v[i] = 0.0
        rmax = linprog(-A[i], A_ub=A_pack, b_ub=rhs_pack, bounds=[(0.0, float(x)) for x in ub_v], method="highs")
        rmin = linprog(A[i], A_ub=A_pack, b_ub=rhs_pack, bounds=[(0.0, float(x)) for x in ub_v], method="highs")
        assert rmax.success and rmin.success
        U_b[o] = -rmax.fun; L_b[o] = rmin.fun
    oi_arr = np.array([s4.ORB7_3_MAP[u] for u in U])
    Ui, Li = U_b[oi_arr], L_b[oi_arr]
    A_all = sparse.vstack([
        sparse.hstack([A_pack, sparse.csc_matrix((rc, nu))], format="csc"),
        sparse.hstack([sparse.diags(-Ui), sparse.eye(nu)], format="csc"),
        sparse.hstack([sparse.csc_matrix(-A) - sparse.diags(Li), sparse.eye(nu)], format="csc"),
    ], format="csc")
    b_all = np.concatenate([rhs_pack, np.zeros(nu), -Li])
    c_obj = -np.concatenate([2.0 * a0 + a_vec[0], np.ones(nu)])
    rlp = linprog(c_obj, A_ub=A_all, b_ub=b_all, bounds=[(0.0, 1.0)] * nu + [(None, None)] * nu, method="highs")
    assert rlp.success

    # 4. Fourier spectrum of a_vec on Z_7^3
    K = np.zeros((7, 7, 7))
    for i, imgs in enumerate(s4.ORB7_3_IMAGES):
        for pt in imgs:
            K[pt] = a_vec[i]
    Kh = np.fft.fftn(K).real
    pos_orbs = sorted(
        [(float(Kh[i, j, k]), [i, j, k]) for i in range(4) for j in range(i, 4) for k in range(j, 4) if Kh[i, j, k] > 0],
        reverse=True,
    )
    return {
        "TH_prime_B3_max": float(-r_th.fun),
        "compact_McCormick_root_LP": float(-rlp.fun + a_vec[0]),
        "U_b_range": [float(U_b[1:].min()), float(U_b[1:].max())],
        "L_b_range": [float(L_b[1:].min()), float(L_b[1:].max())],
        "d3_pure_1D_P2_a33_max_by_M": d3_bounds,
        "Kh_max": float(Kh.max()),
        "Kh_min": float(Kh.min()),
        "n_positive_freqs_out_of_343": int(np.sum(Kh > 0)),
        "positive_B3_freq_orbits": [{"freq": t, "Kh": v} for v, t in pos_orbs],
    }


def main() -> int:
    t0 = time.perf_counter()
    _, V7, _ = s4.c3.enum_p2_c7sq()
    with C4_RESULTS_PATH.open("r", encoding="utf-8") as f:
        c4_res = json.load(f)
    a_frozen = np.array(c4_res["recorded_exact_results_summary"]["d6_conical_candidate_OPEN_NOT_PROVED"]["a_n"], dtype=np.float64)
    cand = np.load(CAND_D6_PATH)
    a_cand = np.asarray(cand["a_n"], dtype=np.float64)
    pool_c4 = np.load(POOL_C4_PATH)["samp"]
    pool_v3 = np.load(POOL_V3_PATH)["samp"]

    # =========================================================================
    # GOAL A: Audit a_frozen, verify refutation witness I*, re-separate d=6@th
    # =========================================================================
    print("=== GOAL A: a_frozen REFUTATION & d = 6 @ vartheta RE-SEPARATION ===", flush=True)
    pts_star, cnt_star = verify_and_count_is(I_STAR_VERTS)
    af_star_val = float(cnt_star @ a_frozen)
    af_lp_pure = lp_range_on_3d(6, TH7, V7, a_frozen, w3w5=False)
    af_lp_w3w5 = lp_range_on_3d(6, TH7, V7, a_frozen, w3w5=True)
    cand_lp_pure = lp_range_on_3d(6, TH7, V7, a_cand, w3w5=False)
    assert af_star_val > af_lp_pure["lp_min"] and af_star_val > af_lp_w3w5["lp_min"]
    print(f"  I* (|I|=27, 0 conflicts): a_frozen @ cnt = {af_star_val:+.6f}  >  LP_min = {af_lp_pure['lp_min']:+.6f}  (REFUTED by +{af_star_val - af_lp_pure['lp_min']:.6f}!)", flush=True)
    print(f"  cand_d6 a_n: LP_min = {cand_lp_pure['lp_min']:+.6f}, pool_v3_max = {float((pool_v3 @ a_cand).max()):+.6f}", flush=True)

    # Re-separate d=6 @ vartheta on enlarged verified pool_v3 (31,061 vectors)
    sep_pure = dd.min_l1_mode("pure", 6, TH7, V7, pool_v3)
    sep_w3w5 = dd.min_l1_mode("w3w5", 6, TH7, V7, pool_v3)
    dist_p, a_new, b_p, pval_p, nopt_p = sep_pure
    dist_w, a_new_w, b_w, pval_w, nopt_w = sep_w3w5
    anew_lp_pure = lp_range_on_3d(6, TH7, V7, a_new, w3w5=False)
    print(f"  pool_v3 ({len(pool_v3)} vecs, +{len(pool_v3)-len(pool_c4)} vs chunk4):", flush=True)
    print(f"    pure d=6@th: L1={dist_p:.6e}, b_n={b_p:+.6f}, pseudo={pval_p:+.6f}, LP_min={anew_lp_pure['lp_min']:+.6f}", flush=True)
    print(f"    w3w5 d=6@th: L1={dist_w:.6e}, b_n={b_w:+.6f}, pseudo={pval_w:+.6f}", flush=True)

    # Tight face & per-size profile on pool_v3
    vals_v3 = pool_v3 @ a_new
    tight_mask = np.abs(vals_v3) < 1e-4
    tight_vecs = pool_v3[tight_mask]
    per_size = {}
    for k in range(18, 34):
        sub = pool_v3[pool_v3[:, 0] == k]
        if len(sub):
            per_size[str(k)] = {"count": int(len(sub)), "max_val": float((sub @ a_new).max())}

    # Updated d=6 inner-pool rho_max lower bound (pure_1D_P2_a33 + pool_v3)
    V3_v3 = pool_v3 / (343.0 * s4.ORB7_3_MULT[None, :])
    lo, hi = 3.310, TH7
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        ok, _ = s4.solve_feas_or_obj(6, mid, V7, use_1d=True, use_2d=True, use_a33=True, V3_pool=V3_v3, w3w5=False)
        if ok:
            lo = mid
        else:
            hi = mid
    rho_max_d6_lb = lo
    print(f"  d=6 inner-pool LB (pool_v3={len(pool_v3)}): rho_max >= {rho_max_d6_lb:.6f} (M >= {rho_max_d6_lb**6:.2f}; chunk4 was 3.317546 / 1333.22)", flush=True)

    # Upper-bound diagnostics on a_new
    ub_diag = compute_upper_bounds_on_a(a_new, V7)
    print(f"  a_new upper bounds: TH'={ub_diag['TH_prime_B3_max']:.2f}, McCormick_LP={ub_diag['compact_McCormick_root_LP']:.2f}, d3_M27={ub_diag['d3_pure_1D_P2_a33_max_by_M']['27']:.3f}", flush=True)

    # Real code evaluations on a_new and a_frozen
    real_evals = {
        rec["name"]: {
            "a_frozen_val": float(np.asarray(rec["n3d"]) @ a_frozen),
            "a_new_val": float(np.asarray(rec["n3d"]) @ a_new),
        }
        for rec in c4_res["real_code_audits"]
    }

    # =========================================================================
    # GOAL B: Exact Q(rho) B_1..B_8 Orbit Census & d = 6 Real-Code Spectra
    # =========================================================================
    print("\n=== GOAL B: EXACT Q(rho) B_1..B_8 CENSUS & d = 6 SPECTRA ===", flush=True)
    w1_q = [Qrho(2) + _C2_C7[k] for k in range(4)]
    prod_123_zero = (w1_q[1] * w1_q[2] * w1_q[3] - Qrho(1)).is_zero()
    w3111_eq_64 = (w1_q[0].pow_int(3) * w1_q[1] * w1_q[2] * w1_q[3] - Qrho(64)).is_zero()
    assert prod_123_zero and w3111_eq_64

    w1_f = [2.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) for k in range(4)]
    census_d1_d8 = []
    b6_gt64_orbits = []
    for d in range(1, 9):
        orbs, _, sizes = s4.aa_audit.orbits_info(7, d)
        assert sum(sizes) == 7 ** d
        thresh_q = Qrho(2 ** d)
        gt_b1_o = gt_b1_m = eq_b1_o = eq_b1_m = gt_b0_o = gt_b0_m = 0
        for o, sz in zip(orbs, sizes):
            if o == (d, 0, 0, 0):
                continue
            wq = Qrho(1)
            for k in range(4):
                for _ in range(o[k]):
                    wq = wq * w1_q[k]
            sg, _, _ = (wq - thresh_q).sign_cert()
            if o[3] > 0:
                if sg > 0:
                    gt_b1_o += 1; gt_b1_m += sz
                    if d == 6:
                        wf = math.prod(w1_f[k] ** o[k] for k in range(4))
                        b6_gt64_orbits.append({"orbit": list(o), "modes": int(sz), "w": float(wf), "ratio_to_64": float(wf / 64.0)})
                elif sg == 0:
                    eq_b1_o += 1; eq_b1_m += sz
            elif sg > 0:
                gt_b0_o += 1; gt_b0_m += sz
        census_d1_d8.append({
            "d": d,
            "total_orbs": int(len(orbs)),
            "nz_orbs": int(len(orbs) - 1),
            "Bge1_w_gt_2d_orbs": gt_b1_o,
            "Bge1_w_gt_2d_modes": gt_b1_m,
            "Bge1_w_gt_2d_frac_nz": float(gt_b1_m / (7 ** d - 1)),
            "Bge1_w_eq_2d_orbs": eq_b1_o,
            "Bge1_w_eq_2d_modes": eq_b1_m,
            "B0_w_gt_2d_orbs": gt_b0_o,
            "B0_w_gt_2d_modes": gt_b0_m,
        })
        print(
            f"  d={d}: orbs={len(orbs):3d} | B>=1 w>2^d: {gt_b1_o:2d} orbs / {gt_b1_m:6d} modes | "
            f"w=2^d: {eq_b1_o}/{eq_b1_m:3d} | B0 w>2^d: {gt_b0_o:2d}/{gt_b0_m:6d}",
            flush=True,
        )
    b6_gt64_orbits.sort(key=lambda x: -x["w"])

    # Precompute 6D W and b_cnt
    idx_1d = np.array([min(k, 7 - k) for k in range(7)], dtype=np.int32)
    w1_arr = np.array([w1_f[idx_1d[k]] for k in range(7)], dtype=np.float64)
    W6 = np.ones((7,) * 6, dtype=np.float64)
    b6_cnt = np.zeros((7,) * 6, dtype=np.int32)
    for ax in range(6):
        sh = [1] * 6; sh[ax] = 7
        W6 *= w1_arr.reshape(sh)
        b6_cnt += (idx_1d.reshape(sh) == 3)

    spectra = []
    # Real nonlinear codes d6_M1118 and d6_M1120
    for nm, path in [("d6_M1118", s4.SEEDS1 / "d6_M1118.txt"), ("d6_M1120", s4.SEEDS2 / "d6_M1120.json")]:
        pts = s4.c3.load_code_pts(path)
        s4.c3.verify_code_zero_conflict(pts, 7)
        arr = np.asarray(pts, dtype=np.int32)
        x = np.zeros((7,) * 6); x[tuple(arr.T)] = 1.0
        spectra.append(analyze_spectrum_d6(nm, (np.abs(np.fft.fftn(x)) ** 2) / len(pts), len(pts), W6, b6_cnt))

    # Linear codes (343 = F_7^3, max linear size in C_7^6 since 7^4 = 2401 > vartheta^6) and lin5 x C_7 (1029)
    G5 = np.array([[1, 0, 0, 1, 2], [0, 1, 0, 1, 4], [0, 0, 1, 3, 1]], dtype=np.int32)
    X3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int32)
    pts5 = (X3 @ G5) % 7
    s4.c3.verify_code_zero_conflict([tuple(int(v) for v in r) for r in pts5], 7)

    # Scan all 342 nonzero 6th-column extensions G5 + c6 for min/max w>64(B>=1)
    best_c6_min = (1.0, None)
    best_c6_max = (-1.0, None)
    for c6 in itertools.product(range(7), repeat=3):
        if c6 == (0, 0, 0):
            continue
        t = X3
        y0 = (-(t[:, 0] + 2 * t[:, 1] + c6[0] * t[:, 2])) % 7
        y1 = (-(t[:, 0] + 4 * t[:, 1] + c6[1] * t[:, 2])) % 7
        y2 = (-(3 * t[:, 0] + t[:, 1] + c6[2] * t[:, 2])) % 7
        Y = np.stack([y0, y1, y2, t[:, 0], t[:, 1], t[:, 2]], axis=1)[1:]
        d_abs = np.minimum(Y, 7 - Y)
        bc = np.sum(d_abs == 3, axis=1)
        Wv = np.ones(len(Y))
        for k in range(4):
            Wv *= np.where(d_abs == k, w1_f[k], 1.0).prod(axis=1)
        f_gt = float(np.sum((Wv > 64.0 + 1e-10) & (bc >= 1)) / 342.0)
        if f_gt < best_c6_min[0]:
            best_c6_min = (f_gt, list(c6))
        if f_gt > best_c6_max[0]:
            best_c6_max = (f_gt, list(c6))

    for nm, pts_arr in [
        ("lin5xC7_M1029", np.vstack([np.hstack([pts5, np.full((343, 1), z, dtype=np.int32)]) for z in (0, 2, 4)])),
        ("lin6_pad0_M343", np.hstack([pts5, np.zeros((343, 1), dtype=np.int32)])),
        ("lin6_nondeg_M343", np.hstack([pts5, ((X3 @ np.array([1, 1, 1])) % 7)[:, None]])),
        ("lin6_best_c6_256_M343", np.hstack([pts5, ((X3 @ np.array([2, 5, 6])) % 7)[:, None]])),
    ]:
        s4.c3.verify_code_zero_conflict([tuple(int(v) for v in r) for r in pts_arr], 7)
        x = np.zeros((7,) * 6); x[tuple(pts_arr.T)] = 1.0
        spectra.append(analyze_spectrum_d6(nm, (np.abs(np.fft.fftn(x)) ** 2) / len(pts_arr), len(pts_arr), W6, b6_cnt))

    # Alpha-Audit exact s_6(theta)
    rho_c = 2.0 * math.cos(math.pi / 7.0)
    r2 = -1.0 + rho_c
    r3 = 2.0 * rho_c - rho_c * rho_c
    a1 = TH7 / 7.0
    s1 = np.array([1.0, 0.0, r2, r3, r3, r2, 0.0])
    g1 = 1.0 - s1 / a1; g1[0] = 1.0
    g1h = np.fft.fft(g1).real
    G6h = np.ones((7,) * 6)
    for ax in range(6):
        sh = [1] * 6; sh[ax] = 7
        G6h *= g1h.reshape(sh)
    s6h = 1.0 - (a1 ** 6) * G6h
    s6h[(0,) * 6] = TH7 ** 6
    spectra.append(analyze_spectrum_d6("s_6(theta)", s6h, round(TH7 ** 6, 4), W6, b6_cnt))

    # Cross-verify s_5(theta) matches chunk2/alpha_d5 (w>32 = 0.03704)
    G5h = np.ones((7,) * 5); W5 = np.ones((7,) * 5); b5 = np.zeros((7,) * 5, dtype=np.int32)
    for ax in range(5):
        sh = [1] * 5; sh[ax] = 7
        G5h *= g1h.reshape(sh); W5 *= w1_arr.reshape(sh); b5 += (idx_1d.reshape(sh) == 3)
    s5h = 1.0 - (a1 ** 5) * G5h; s5h[(0,) * 5] = 0.0
    s5_w_gt32 = float(s5h[(W5 > 32.0 + 1e-10) & (b5 >= 1)].sum() / s5h.sum())
    assert abs(s5_w_gt32 - 0.03704) < 1e-4

    # d=6 LP (`1D + P_2 + a33`) min/max w>64(B>=1)
    orbs6, orb6_idx, sizes6 = s4.aa_audit.orbits_info(7, 6)
    sizes6_f = np.array(sizes6, dtype=float)
    w_orb6 = np.array([math.prod(w1_f[k] ** o[k] for k in range(4)) for o in orbs6])
    gt64_b1_6 = (w_orb6 > 64.0 + 1e-10) & (np.array([o[3] for o in orbs6]) >= 1)
    lp_w64_bounds = []
    for lbl, rho in [("M1120", 1120.0 ** (1.0 / 6.0)), ("3.250", 3.25), ("3.300", 3.30), ("vartheta", TH7)]:
        sd = s4.build_pure_2pt_lp(6, rho)
        gt_row = (sizes6_f[gt64_b1_6, None] * sd["K_f"][gt64_b1_6]).sum(axis=0) / (sd["N"] - sd["sigma"])
        A_eq, b_eq, A_ub, b_ub, bounds, no, b0_row, _ = s4.assemble_lp(6, rho, V7, use_1d=True, use_2d=True, use_a33=True)
        c = np.zeros(A_eq.shape[1]); c[:no] = gt_row
        rmin = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        rmax = linprog(-c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
        assert rmin.success and rmax.success
        lp_w64_bounds.append({
            "rho_label": lbl, "rho": float(rho),
            "min_w_gt_64_Bge1": float(rmin.fun),
            "max_w_gt_64_Bge1": float(-rmax.fun),
            "b0_at_min": float(b0_row @ rmin.x[:no]),
        })

    for sp in spectra:
        print(
            f"  {sp['name']:22s} M={str(sp['M']):>8s}: b0={sp['b_shells']['b0']:.5f}  "
            f"b1={sp['b_shells']['b1']:.4f}  w>64(B>=1)={sp['w_gt_64_Bge1']:.5f}  w=64={sp['w_eq_64_Bge1']:.5f}",
            flush=True,
        )

    out = {
        "vartheta_C7": TH7,
        "goal_a": {
            "a_frozen_verdict": "REFUTED",
            "a_frozen": a_frozen.tolist(),
            "a_frozen_d6_th_LP_pure": af_lp_pure,
            "a_frozen_d6_th_LP_w3w5": af_lp_w3w5,
            "refutation_witness_I_star": {
                "size": 27,
                "zero_conflicts_verified": True,
                "verts": I_STAR_VERTS,
                "coords": [list(p) for p in pts_star],
                "counts": cnt_star.tolist(),
                "a_frozen_val": af_star_val,
                "margin_over_LP_min": float(af_star_val - af_lp_pure["lp_min"]),
            },
            "cand_d6_a_n_audit": {
                "a_n": a_cand.tolist(),
                "d6_th_LP_pure": cand_lp_pure,
                "pool_v3_max": float((pool_v3 @ a_cand).max()),
            },
            "pool_v3_stats": {
                "n_unique_vectors": int(len(pool_v3)),
                "n_added_over_chunk4": int(len(pool_v3) - len(pool_c4)),
                "d6_rho_max_inner_pool_LB": float(rho_max_d6_lb),
                "d6_M_max_inner_pool_LB": float(rho_max_d6_lb ** 6),
                "chunk4_d6_rho_max_LB": 3.3175456141348447,
            },
            "new_stabilized_candidate_a_new": {
                "status": "OPEN_NOT_EXACTLY_PROVED",
                "orbits": s4.ORB7_3_NAMES,
                "a_new_pure": a_new.tolist(),
                "a_new_w3w5": a_new_w.tolist(),
                "pure_L1_dist": float(dist_p),
                "pure_pool_max": float(b_p),
                "pure_pseudo_val": float(pval_p),
                "w3w5_L1_dist": float(dist_w),
                "w3w5_pool_max": float(b_w),
                "w3w5_pseudo_val": float(pval_w),
                "d6_th_LP_pure": anew_lp_pure,
                "n_tight_vecs_pool_v3": int(len(tight_vecs)),
                "tight_face_rank": int(np.linalg.matrix_rank(tight_vecs)),
                "tight_vecs": tight_vecs.tolist(),
                "per_size_max_pool_v3": per_size,
                "upper_bound_diagnostics": ub_diag,
            },
            "real_code_evals": real_evals,
            "P3_C7_3_barrier_note": (
                "From chunk4: full 10-block P_3(C_7^3) SDP contains d=6 @ vartheta "
                "(L1 = 1.72e-10), so no degree<=3 Lasserre SDP can prove a_new < 0.02386."
            ),
        },
        "goal_b": {
            "exact_Qrho_w1_123_eq_1": prod_123_zero,
            "exact_Qrho_w3111_eq_64": w3111_eq_64,
            "exact_boundary_theorem": (
                "By Gal(Q(rho)/Q) = Z_3 permuting {w_1(1), w_1(2), w_1(3)} transitively "
                "and w_1(1)*w_1(2)*w_1(3) = 1, w(o) in Q iff o_1=o_2=o_3=m, giving "
                "w(o) = 4^{d-3m} = 2^{2d-6m}. Thus w(chi) = 2^d in B_{>=1} iff 6 | d, "
                "with unique boundary orbit (3m, m, m, m)."
            ),
            "chunk2_discrepancy_resolution": (
                "chunk2/alpha_d5/REPORT.md reported 8 orbits / 3,996 modes at d=6 because "
                "float64 computed w(3,1,1,1) = 64 + 5.68e-14. Exact Q(rho) gives 7 orbits / "
                "3,036 modes strictly > 64, plus 1 exact boundary orbit (3,1,1,1) / 960 modes with w = 64."
            ),
            "B_d_exact_census_d1_to_d8": census_d1_d8,
            "B6_w_gt_64_orbits": b6_gt64_orbits,
            "G5_c6_extension_scan_M343": {
                "G5": G5.tolist(),
                "n_nonzero_c6_scanned": 342,
                "min_w_gt_64_Bge1": best_c6_min[0],
                "best_c6_min": best_c6_min[1],
                "max_w_gt_64_Bge1": best_c6_max[0],
                "best_c6_max": best_c6_max[1],
            },
            "s5_theta_w_gt_32_crosscheck": s5_w_gt32,
            "d6_spectra": spectra,
            "d6_LP_1D_P2_a33_w_gt_64_bounds": lp_w64_bounds,
        },
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nWrote {OUT_JSON} in {out['elapsed_s']:.2f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
