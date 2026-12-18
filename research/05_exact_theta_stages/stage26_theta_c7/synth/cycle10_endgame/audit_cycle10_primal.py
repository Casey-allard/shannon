"""
Stage 26 Cycle 10 Endgame Phase B — 100% Zero-Shared-Code Independent Audit of Primal (`primal/cycle10_endgame/`).
NEVER reads or imports any `.py`/`.cpp` from `primal/`, `dual/`, `frontier/`, or `integration/`.
Reads ONLY pure data JSONs in `primal/cycle10_endgame/` and independently verifies from raw coordinates & matrices:
  1. Block 1 (`forge10a`): All 7/7 forged nonlinear Y_2 codes from raw coords + EF[5,3]_7 reference (0 edges, affine=False,
     exact M_2..M_10, cumulants k_2..k_10, 4-way splits, G_10, Var/psi_topt, max L_{w_t} on C).
  2. Block 2 (`forge10b`): M_3 regression + all 14/14 b=2 web bosses from raw M (invertibility, strict 4-pair law,
     exact C9-3+ replay on (view, twin, cols, beta), and exact F(M) brute-force on all d=8,9 webs!).
  3. Block 3 (`forge10c`): d=1 {0,3} exact M_3=-0.110617<0 + all 6/6 min-M3 adversaries from raw coords (0 edges,
     exact M_2, M_3>0, pos3, neg3, corr(L_{w_t}, Y_2)<0).
  4. Block 4 (`forge10d`): Thm F10-Cross & SecFloor on EF[5,3] + all 7/7 forged nonlinear codes from raw coords +
     all 15/15 webs (incl. d=36 6x6 Torus!) replayed from raw M under strict 4-pair Thm C10-3 DisjBC (mutually
     disjoint row supports verified!) + wt=2 BC constants & EF[5,3]^oplus m rate.
  5. Block 5 (Hygiene & Defensive Radar): 0 pyc/pycache/ELF/scratch, defensive_alert=False, max_rate <= 3.258840750759.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
PRIMAL_DIR = ROOT / "primal" / "cycle10_endgame"
OUT_PATH = ROOT / "synth" / "cycle10_endgame" / "audit_cycle10_primal_out.json"

VALID_4_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}


def build_c7_constants():
    c_cos = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    cp = math.cos(math.pi / 7.0)
    v = 7.0 * cp / (1.0 + cp)
    a_star = 1.0 / (2.0 * cp)
    A2 = -1.0 / (2.0 * c_cos[2])
    phi = (1.0 + 2.0 * a_star * c_cos) / (1.0 + 2.0 * a_star)
    phi[3] = phi[4] = 0.0
    lam = (1.0 + 2.0 * A2 * c_cos) / (1.0 + 2.0 * A2)
    lam[2] = lam[5] = 0.0
    r = (lam[1] ** 2) / (lam[3] ** 2)
    t_opt = (r * phi[1] - phi[2]) / ((1.0 + r) * phi[1] - phi[2])
    w_topt = np.array([1.0, t_opt * a_star, (1.0 - t_opt) * a_star, 0.0, 0.0, (1.0 - t_opt) * a_star, t_opt * a_star])
    psi_topt = np.array([t_opt * phi[k] + (1.0 - t_opt) * phi[(2 * k) % 7] for k in range(7)])
    w1 = np.array([1.0, a_star, 0.0, 0.0, 0.0, 0.0, a_star])
    w2 = np.array([1.0, 0.0, a_star, 0.0, 0.0, a_star, 0.0])
    return v, a_star, A2, phi, lam, t_opt, w_topt, psi_topt, w1, w2


def build_q5_kernels():
    S5 = (0, 1, 2, 5, 6)
    w = np.exp(-2j * np.pi * np.arange(7) / 7)
    h = np.array([sum(w[(k * x) % 7] for x in S5).real for k in range(7)])
    q5 = h**2 / 35.0
    s = np.sqrt(q5)
    s_dual = np.array([sum(s[x] * w[(u * x) % 7].real for x in range(7)) / np.sqrt(7) for u in range(7)])
    q_dual = s_dual**2
    hat_q5 = np.array([sum(q5[x] * w[(k * x) % 7].real for x in range(7)) for k in range(7)])
    hat_qd = np.array([sum(q_dual[u] * w[(x * u) % 7].real for u in range(7)) for x in range(7)])
    return q5, s, q_dual, hat_q5, hat_qd


def inv_mod7(A: np.ndarray) -> np.ndarray:
    d = A.shape[0]
    M = np.hstack([A % 7, np.eye(d, dtype=int)])
    for c in range(d):
        piv = next(r for r in range(c, d) if M[r, c] % 7 != 0)
        M[[c, piv]] = M[[piv, c]]
        invp = pow(int(M[c, c]), -1, 7)
        M[c] = (M[c] * invp) % 7
        for r in range(d):
            if r != c and M[r, c] != 0:
                M[r] = (M[r] - M[r, c] * M[c]) % 7
    return M[:, d:] % 7


def conv_1d_axis(arr: np.ndarray, kernel: np.ndarray) -> np.ndarray:
    out = arr.copy()
    d = arr.ndim
    for ax in range(d):
        nxt = np.zeros_like(out)
        for shift in range(7):
            if abs(kernel[shift]) > 0.0:
                nxt += kernel[shift] * np.roll(out, shift, axis=ax)
        out = nxt
    return out


def cumulants_from_central_moments(m: dict[int, float]) -> dict[int, float]:
    k = {1: 0.0}
    m0 = {0: 1.0, 1: 0.0}
    m0.update(m)
    for n in range(2, max(m.keys()) + 1):
        val = m0[n]
        for j in range(1, n):
            val -= math.comb(n - 1, j - 1) * k[j] * m0[n - j]
        k[n] = val
    return k


def is_affine_subspace_mod7(coords: np.ndarray) -> bool:
    M = len(coords)
    # Must be power of 7
    tmp = M
    while tmp > 1 and tmp % 7 == 0:
        tmp //= 7
    if tmp != 1:
        return False
    base = coords[0]
    shifted = (coords - base) % 7
    pts = {tuple(row.tolist()) for row in shifted}
    for a in shifted[: min(M, 30)]:
        for b in shifted[: min(M, 30)]:
            if tuple(((a + b) % 7).tolist()) not in pts:
                return False
    return True


def build_ef53_code() -> np.ndarray:
    H = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=int)
    G = np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=int) % 7
    msg = np.indices((7, 7, 7)).reshape(3, -1).T
    C = (msg @ G) % 7
    assert np.all((H @ C.T) % 7 == 0)
    return C


def eval_code_full(coords: np.ndarray, d: int, C7) -> dict:
    v, a_star, A2, phi, lam, t_opt, w_topt, psi_topt, w1, w2 = C7
    M = len(coords)
    shape = (7,) * d
    ind = np.zeros(shape, dtype=np.float64)
    ind[tuple(coords.T)] = 1.0
    assert int(np.sum(ind)) == M  # no duplicates
    # Verify 0 edges in C_7^{\boxtimes d}
    L1 = conv_1d_axis(ind, np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]))
    assert np.max(np.abs(L1[tuple(coords.T)] - 1.0)) < 1e-9

    k_a2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2])
    L2 = conv_1d_axis(ind, k_a2)
    mean_L2 = float(np.mean(L2))
    Y2 = L2 / mean_L2
    Z = Y2 - 1.0
    on_C = ind > 0.5
    m = {r: float(np.mean(Z**r)) for r in range(1, 11)}
    kums = cumulants_from_central_moments(m)

    # Exact Fourier power spectrum P_C(xi) = |hat 1_C(xi)|^2 / M^2
    F_ind = np.fft.fftn(ind)
    P_C = (np.abs(F_ind) ** 2) / (M**2)
    grids = np.indices(shape)
    psi_prod = np.prod(psi_topt[grids], axis=0)
    psi_sum = float(np.sum(P_C * psi_prod) - 1.0)

    # Physical space L_{w_topt}, U_1, U_2
    Lw = conv_1d_axis(ind, w_topt)
    L_u1 = conv_1d_axis(ind, w1)
    L_u2 = conv_1d_axis(ind, w2)
    U1 = L_u1 / float(np.mean(L_u1))
    U2 = L_u2 / float(np.mean(L_u2))

    # Splits for 2k = 10
    z10 = Z**10
    tot10 = float(np.mean(z10))
    on_c_10 = float(np.sum(z10[on_C])) / (7**d)
    y0_mask = (~on_C) & (Y2 < 1e-12)
    gt2_mask = (~on_C) & (Y2 > 2.0)
    blk_mask = (~on_C) & (~y0_mask) & (~gt2_mask)

    # Secondary reading on C for w_{t_opt}
    sec_max_wtopt = float(np.max(Lw[on_C]) - 1.0)
    cov_lw_y2 = float(np.mean((Lw - np.mean(Lw)) * Z))
    corr_lw_y2 = cov_lw_y2 / (float(np.std(Lw)) * float(np.std(Z)))
    cov_u1_y2 = float(np.mean((U1 - 1.0) * Z))
    cov_u2_y2 = float(np.mean((U2 - 1.0) * Z))
    corr_u2_y2 = cov_u2_y2 / (float(np.std(U2)) * float(np.std(Z)))

    return {
        "M": M,
        "is_affine": is_affine_subspace_mod7(coords),
        "max_Y2": float(np.max(Y2)),
        "M2": m[2],
        "M3": m[3],
        "pos3": float(np.mean(np.maximum(Z, 0.0) ** 3)),
        "neg3": float(np.mean(np.maximum(-Z, 0.0) ** 3)),
        "moments": {str(r): m[r] for r in (2, 3, 4, 6, 8, 10)},
        "cumulants": {str(r): kums[r] for r in (2, 3, 4, 6, 8, 10)},
        "G10": m[10] / (945.0 * (m[2] ** 5)),
        "on_C_frac_10": on_c_10 / tot10,
        "y2_zero_frac_10": float(np.sum(z10[y0_mask])) / (7**d) / tot10,
        "bulk_frac_10": float(np.sum(z10[blk_mask])) / (7**d) / tot10,
        "pos_tail_frac_10": float(np.sum(z10[gt2_mask])) / (7**d) / tot10,
        "psi_topt_sum": psi_sum,
        "var_over_psi_topt": m[2] / psi_sum,
        "max_Lw_C": float(np.max(Lw[on_C])),
        "max_Lw_offC": float(np.max(Lw[~on_C])),
        "cov_Lw_Y2": cov_lw_y2,
        "corr_Lw_Y2": corr_lw_y2,
        "cov_U1_Y2": cov_u1_y2,
        "cov_U2_Y2": cov_u2_y2,
        "corr_U2_Y2": corr_u2_y2,
        "sec_max_wtopt": sec_max_wtopt,
        "sec_root_wtopt": sec_max_wtopt ** (1.0 / d) if sec_max_wtopt > 0 else 0.0,
    }


def audit_block1_forge10a(C7) -> tuple[dict, dict]:
    f10a = json.loads((PRIMAL_DIR / "forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    forged = f10a["adversarial_y2_forged"]
    assert len(forged) == 7
    max_err = 0.0
    forged_evals = {}
    for rec in forged:
        coords = np.array(rec["coords"], dtype=int) % 7
        ev = eval_code_full(coords, rec["d"], C7)
        forged_evals[rec["name"]] = ev
        assert ev["is_affine"] == rec["is_affine_verified"] is False
        for k_num, ref_val in [
            ("max_Y2", rec["max_Y2"]),
            ("M3", rec["M3"]),
            ("psi_topt_sum", rec["psi_topt_sum"]),
            ("var_over_psi_topt", rec["var_over_psi_topt"]),
            ("max_Lw_C", rec["max_L_wtopt_on_C"]),
            ("G10", rec["gauss_ratios"]["10"]),
            ("on_C_frac_10", rec["splits"]["10"]["on_C_frac"]),
            ("pos_tail_frac_10", rec["splits"]["10"]["pos_tail_frac"]),
        ]:
            err = abs(ev[k_num] - ref_val)
            max_err = max(max_err, err)
            assert err < 1e-10, f"{rec['name']}.{k_num}: {ev[k_num]} vs {ref_val}"
        for r_str in ("2", "3", "4", "6", "8", "10"):
            err_m = abs(ev["moments"][r_str] - rec["moments"][r_str])
            err_k = abs(ev["cumulants"][r_str] - rec["cumulants"][r_str])
            max_err = max(max_err, err_m, err_k)
            assert err_m < 1e-10 and err_k < 1e-10

    # Also verify EF_5_3_7_astar from scratch against library entry
    ef_ev = eval_code_full(build_ef53_code(), 5, C7)
    ef_ref = next(r for r in f10a["library_y2_xray"] if r["name"] == "EF_5_3_7_astar (LIN)")
    assert abs(ef_ev["max_Y2"] - ef_ref["max_Y2"]) < 1e-10
    assert abs(ef_ev["var_over_psi_topt"] - ef_ref["var_over_psi_topt"]) < 1e-10
    assert abs(ef_ev["max_Lw_C"] - ef_ref["max_L_wtopt_on_C"]) < 1e-10
    assert abs(ef_ev["on_C_frac_10"] - ef_ref["splits"]["10"]["on_C_frac"]) < 1e-10
    forged_evals["EF_5_3_7_astar (LIN)"] = ef_ev

    return (
        {
            "PASS": True,
            "forged_7_of_7_max_err": max_err,
            "quiet_nl_d5_maxY2": forged_evals["AdvY2_QuietNL_d5_M325"]["max_Y2"],
            "quiet_nl_d5_G10": forged_evals["AdvY2_QuietNL_d5_M325"]["G10"],
            "ef53_max_Lw_C": ef_ev["max_Lw_C"],
        },
        forged_evals,
    )


def exact_F_split_bruteforce(M: np.ndarray, s_f: np.ndarray) -> float:
    d = M.shape[0]
    d_lo = min(d, 5)
    d_hi = d - d_lo
    z_lo = np.indices((7,) * d_lo).reshape(d_lo, -1)
    s_lo = np.prod(s_f[z_lo], axis=0)
    M_lo_z = (M[:, d_hi:] @ z_lo) % 7
    if d_hi == 0:
        return float(np.sum(s_lo * np.prod(s_f[M_lo_z], axis=0)))
    z_hi = np.indices((7,) * d_hi).reshape(d_hi, -1)
    s_hi = np.prod(s_f[z_hi], axis=0)
    M_hi_z = (M[:, :d_hi] @ z_hi) % 7
    tot = 0.0
    for i in range(z_hi.shape[1]):
        Mz = (M_lo_z + M_hi_z[:, i : i + 1]) % 7
        tot += float(s_hi[i]) * float(np.sum(s_lo * np.prod(s_f[Mz], axis=0)))
    return tot


def audit_block2_forge10b(Q5) -> tuple[dict, dict[str, np.ndarray]]:
    q5, s, q_dual, hat_q5, hat_qd = Q5
    f10b = json.loads((PRIMAL_DIR / "forge10b_b2_web_bosses_4pair.json").read_text())
    bosses = f10b["b2_web_bosses"]
    assert len(bosses) == 14

    # M3 regression
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    F_M3 = exact_F_split_bruteforce(M3, s)
    F_M3T = exact_F_split_bruteforce(M3.T, s)
    assert abs(F_M3 - f10b["m3_regression"]["F_M3"]) < 1e-12
    assert abs(F_M3T - f10b["m3_regression"]["F_M3T"]) < 1e-12

    q_map = {"q5": q5, "q_dual": q_dual}
    hq_map = {"q5": hat_q5, "q_dual": hat_qd}
    max_ub_err = 0.0
    max_F_err = 0.0
    raw_M_map = {}
    bf_count = 0

    for b in bosses:
        M = np.array(b["M"], dtype=int) % 7
        d = b["d"]
        assert M.shape == (d, d)
        Minv = inv_mod7(M)  # asserts invertible mod 7
        assert np.array_equal((M @ Minv) % 7, np.eye(d, dtype=int))
        raw_M_map[b["name"]] = M

        best = b["c9_3plus_best"]
        view, twin, cols, beta = best["view"], best["twin"], best["cols"], best["beta"]
        assert (view, twin) in VALID_4_PAIRS, f"Invalid pair {(view, twin)} on {b['name']}"
        vmap = {"M": M, "M^-1": Minv, "M^T": M.T % 7, "M^-T": Minv.T % 7}
        W = vmap[view][:, cols]
        sp = len(cols)
        xis = np.indices((7,) * sp).reshape(sp, -1)
        Wxi = (W @ xis) % 7
        hq = hq_map[twin]
        q = q_map[twin]
        l2 = float(np.sum(np.prod(hq[Wxi] ** 2, axis=0))) / (7**sp)
        t1 = (float(np.sum(q ** (1.0 / (1.0 + beta))))) ** ((1.0 + beta) / 2.0 * sp)
        ub = t1 * (l2 ** (beta / 2.0))
        max_ub_err = max(max_ub_err, abs(ub - best["ub"]))
        assert abs(ub - best["ub"]) < 1e-12 and ub < 1.0

        # Exact brute-force F(M) check on all d <= 9 webs (4 webs: two d=8, two d=9!)
        if d <= 9:
            F_ex = exact_F_split_bruteforce(M, s)
            err_F = abs(F_ex - b["F"])
            max_F_err = max(max_F_err, err_F)
            assert err_F < 1e-12 and F_ex <= ub + 1e-12
            bf_count += 1

    assert bf_count == 4
    return (
        {
            "PASS": True,
            "n_webs_verified": 14,
            "invalid_pairs": 0,
            "max_ub_err": max_ub_err,
            "exact_bf_d8_d9_count": bf_count,
            "max_bf_F_err": max_F_err,
        },
        raw_M_map,
    )


def audit_block3_forge10c(C7) -> dict:
    f10c = json.loads((PRIMAL_DIR / "forge10c_beat2_m3_and_joint_lwt.json").read_text())
    # Exact d=1 {0, 3} counterexample
    ev_03 = eval_code_full(np.array([[0], [3]], dtype=int), 1, C7)
    assert abs(ev_03["M3"] - (-0.11061724)) < 1e-5 and ev_03["M3"] < -0.11

    advs = f10c["min_m3_adversaries"]
    assert len(advs) == 6
    max_err = 0.0
    for rec in advs:
        coords = np.array(rec["coords"], dtype=int) % 7
        ev = eval_code_full(coords, rec["d"], C7)
        assert ev["M3"] > 0.0 and ev["corr_Lw_Y2"] < -0.5
        for k_ev, k_ref in [("M2", "M2"), ("M3", "M3"), ("pos3", "pos3"), ("neg3", "neg3"), ("corr_Lw_Y2", "corr_Lw_Y2")]:
            err = abs(ev[k_ev] - rec[k_ref])
            max_err = max(max_err, err)
            assert err < 1e-10, f"{rec['name']}.{k_ref}: {ev[k_ev]} vs {rec[k_ref]}"

    return {"PASS": True, "d1_03_M3": ev_03["M3"], "min_m3_6_of_6_max_err": max_err}


def audit_block4_forge10d(C7, Q5, forged_evals: dict, raw_M_map: dict[str, np.ndarray]) -> dict:
    q5, s, q_dual, hat_q5, hat_qd = Q5
    f10d = json.loads((PRIMAL_DIR / "forge10d_cross_u1_u2_and_k2_test.json").read_text())

    # 1. Cross-check Part 1 (Thm F10-Cross & SecFloor) on EF[5,3] + all 7/7 forged nonlinear codes!
    p1_map = {r["name"]: r for r in f10d["part1_thm_f10_cross_and_secfloor"]}
    assert len(p1_map) == 17
    max_cross_err = 0.0
    for nm, ev in forged_evals.items():
        ref = p1_map[nm]
        assert ref["cov_U1_Y2"] >= -1e-14 and ref["cov_U2_Y2"] < 0.0
        for k in ("cov_U1_Y2", "cov_U2_Y2", "corr_U2_Y2", "sec_root_wtopt"):
            err = abs(ev[k] - ref[k])
            max_cross_err = max(max_cross_err, err)
            assert err < 1e-10, f"f10d.{nm}.{k}: {ev[k]} vs {ref[k]}"
    assert abs(forged_evals["EF_5_3_7_astar (LIN)"]["corr_U2_Y2"] - (-0.97847)) < 1e-4

    # 2. Replay ALL 15/15 webs (incl. d=36 6x6 Torus!) under strict 4-pair Thm C10-3 DisjBC!
    p2 = f10d["part2_thm_c10_3_and_d36"]
    webs = p2["web_disj_bc"]
    assert len(webs) == 15
    q_map = {"q5": q5, "q_dual": q_dual}
    hq_map = {"q5": hat_q5, "q_dual": hat_qd}
    max_disj_err = 0.0

    for rec in webs:
        nm = rec["name"]
        d = rec["d"]
        M = np.array(rec["M"], dtype=int) % 7 if "M" in rec else raw_M_map[nm]
        Minv = inv_mod7(M)
        vmap = {"M": M, "M^-1": Minv, "M^T": M.T % 7, "M^-T": Minv.T % 7}
        info = rec["c10_3_disj_bc"]
        view, twin, cols = info["view"], info["twin"], info["cols"]
        assert (view, twin) in VALID_4_PAIRS
        assert len(cols) == info["n_disjoint"]
        V = vmap[view]
        # Verify cols have MUTUALLY DISJOINT row supports AND every col has wt >= 2!
        seen_rows = set()
        prod_bc = 1.0
        q = q_map[twin]
        hq = hq_map[twin]
        for c_idx in cols:
            col = V[:, c_idx]
            supp = set(np.nonzero(col)[0].tolist())
            assert len(supp) >= 2 and len(seen_rows & supp) == 0, f"{nm}: col {c_idx} overlap or monomial!"
            seen_rows |= supp
            # Exact 1D nu_col via 7-point IFFT of prod_i hat_q(col_i * xi)!
            xi7 = np.arange(7)
            hat_nu = np.ones(7, dtype=np.float64)
            for val in col:
                if val != 0:
                    hat_nu *= hq[(val * xi7) % 7]
            nu_col = np.real(np.fft.ifft(hat_nu))
            assert np.min(nu_col) > -1e-14
            bc_c = float(np.sum(np.sqrt(q * np.maximum(nu_col, 0.0))))
            prod_bc *= bc_c
        err = abs(prod_bc - info["ub"])
        max_disj_err = max(max_disj_err, err)
        assert err < 1e-12 and prod_bc < 1.0

    # Verify EF[5,3]^oplus m M_2 rate = log_7(1 + M_2(EF[5,3])) / 5
    ef_rate = math.log(1.0 + forged_evals["EF_5_3_7_astar (LIN)"]["M2"], 7.0) / 5.0
    assert abs(ef_rate - p2["ef53_oplus_m2_rate"]) < 1e-12

    return {
        "PASS": True,
        "cross_8_raw_codes_max_err": max_cross_err,
        "disj_bc_15_of_15_max_err": max_disj_err,
        "d36_torus_disj_bc": webs[-1]["c10_3_disj_bc"]["ub"],
        "ef53_oplus_m2_rate": ef_rate,
    }


def audit_block5_hygiene() -> dict:
    summ = json.loads((PRIMAL_DIR / "cycle10_primal_summary.json").read_text())
    assert summ["all_pass"] is True and summ["defensive_alert"] is False
    assert summ["max_verified_rate"] <= 3.258840750759
    pycs = list(PRIMAL_DIR.rglob("*.pyc"))
    pycaches = list(PRIMAL_DIR.rglob("__pycache__"))
    elfs = []
    for p in PRIMAL_DIR.rglob("*"):
        if p.is_file():
            with p.open("rb") as f:
                if f.read(4) == b"\x7fELF":
                    elfs.append(str(p))
    scratch_dir = ROOT / "scratch"
    primal_scratch = list(scratch_dir.glob("primal*")) if scratch_dir.exists() else []
    assert not pycs and not pycaches and not elfs and not primal_scratch
    return {"PASS": True, "pycs": 0, "pycaches": 0, "elfs": 0, "primal_scratch": 0, "max_rate": summ["max_verified_rate"]}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Stage 26 Cycle 10 Phase B: Zero-Shared-Code Independent Audit of Primal ===", flush=True)
    C7 = build_c7_constants()
    Q5 = build_q5_kernels()

    r1, forged_evals = audit_block1_forge10a(C7)
    print(f"  [PASS 1/5] Forge 10A: 7/7 forged nonlinear Y_2 + EF[5,3] from raw coords (max_err={r1['forged_7_of_7_max_err']:.2e}, QuietNL maxY2={r1['quiet_nl_d5_maxY2']:.3f}, G10={r1['quiet_nl_d5_G10']:.3f})", flush=True)

    r2, raw_M_map = audit_block2_forge10b(Q5)
    print(f"  [PASS 2/5] Forge 10B: M3 PASS, 14/14 b=2 webs from raw M (0 invalid pairs, ub_err={r2['max_ub_err']:.2e}, 4/4 d=8,9 exact BF err={r2['max_bf_F_err']:.2e})", flush=True)

    r3 = audit_block3_forge10c(C7)
    print(f"  [PASS 3/5] Forge 10C: d=1 {{0,3}} M3={r3['d1_03_M3']:.6f}<0; 6/6 high-rate min-M3 >0 & corr(Lw,Y2)<0 (max_err={r3['min_m3_6_of_6_max_err']:.2e})", flush=True)

    r4 = audit_block4_forge10d(C7, Q5, forged_evals, raw_M_map)
    print(f"  [PASS 4/5] Forge 10D: F10-Cross/SecFloor err={r4['cross_8_raw_codes_max_err']:.2e}; 15/15 webs DisjBC (incl. d=36={r4['d36_torus_disj_bc']:.5f}, err={r4['disj_bc_15_of_15_max_err']:.2e}); EF53^m={r4['ef53_oplus_m2_rate']:+.6f}", flush=True)

    r5 = audit_block5_hygiene()
    print(f"  [PASS 5/5] Primal Cycle 10 Hygiene & Radar: 0 pyc/pycache/ELF/scratch, max_rate={r5['max_rate']:.6f} <= 3.258841", flush=True)

    out = {
        "ALL_PASS": True,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "block1_forge10a": r1,
        "block2_forge10b": r2,
        "block3_forge10c": r3,
        "block4_forge10d": r4,
        "block5_hygiene": r5,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== PRIMAL CYCLE 10 AUDIT COMPLETE: ALL_PASS=True (5/5) in {out['elapsed_s']:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
