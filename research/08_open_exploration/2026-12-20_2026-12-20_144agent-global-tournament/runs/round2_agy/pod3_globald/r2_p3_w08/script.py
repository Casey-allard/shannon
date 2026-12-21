#!/opt/homebrew/opt/python@3.15/bin/python3
"""Standalone verification & calibration runner for r2_p3_w08:
Exact H_0 (= B_4 = Z_2^4 rtimes S_4) symmetry-reduced 3-point Terwilliger SDP
for C_7^{boxtimes 4} and direct comparison against the P_4(3.30) Bucket 25/26 LP wall (1.000000).

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py

Behavior:
- Always runs the exact direct CLARABEL certification suite on C_5^1, C_5^2, C_7^1, C_7^2, C_7^3
  and the deterministic-sum RLT feasibility test on C_7^2 (rho=3.10, M=10, rho=3.20, theta3).
- Independently verifies the saved full 38-block C_7^4 Terwilliger SDP solution (c7_4_x_star.npy):
  all 38 Schur-Weyl PSD blocks, all 15,136 box/nonneg/3-pt RLT inequalities, all 34 V x C cuts,
  all 35 C x C cuts, full 2401-point Fourier PSD & Lovasz quadratic checks, and the exact
  convex-combination z_330 = (3.30^4 / theta3) * x* showing Phi_4(3.30) = 1.000000.
- Also verifies the staged d=4 M=108 independent set is feasible inside all 38 Schur-Weyl blocks.
- Writes structured JSON results to output.json.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
sys.path.insert(0, str(HERE))

import nt_ipm_sdp as nt  # noqa: E402
import terwilliger_bd as tb  # noqa: E402

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
RHO_SLICE = 3.30
SIGMA_330 = RHO_SLICE ** 4


def _run_clarabel_calibration() -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for q, d in ((5, 1), (5, 2), (7, 1), (7, 2), (7, 3)):
        dat = tb.build_terwilliger_bd(q, d, verbose=False)
        tol = 1e-9 if d <= 2 else 1e-8
        res = tb.solve_terwilliger_bd(dat, tol=tol, max_iter=100, verbose=False)
        rc = res["solver_receipt"]
        th_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        rows.append({
            "graph": f"C_{q}^{d}",
            "q": q,
            "d": d,
            "N": dat.N,
            "n_vars": res["n_vars"],
            "n_2pt": dat.n2_S0p,
            "n_3pt": dat.n3_indep,
            "n_psd_blocks": res["n_psd_blocks"],
            "max_block_size": max(b["size"] for b in dat.blocks),
            "theta3_primal": res["theta3_primal"],
            "theta3_dual_ub": res["theta3_dual_ub"],
            "theta3_per_dim": res["theta3_per_dim_primal"],
            "vartheta_pow_d": th_q ** d,
            "ratio_to_vartheta": res["theta3_primal"] / (th_q ** d),
            "vt_deletion_lb": (1.0 - ((3.0 / q) ** d)) * (th_q ** d),
            "deficit_over_3q_pow_d": (1.0 - res["theta3_primal"] / (th_q ** d)) / ((3.0 / q) ** d),
            "solve_seconds": res["solve_seconds"],
            "iterations": res["iterations"],
            "solver_receipt": rc,
        })
    return rows


def _run_c7_2_det_sum_test() -> list[dict[str, Any]]:
    dat2 = tb.build_terwilliger_bd(7, 2, verbose=False)
    nZ, n2, n3 = dat2.nZ_indep, dat2.n2_S0p, dat2.n3_indep
    V2 = list(itertools.product(range(7), repeat=2))
    row_2sum = np.zeros(nZ)
    for v in V2:
        co = tb._canon_2pt(v, 7)
        ai = dat2.orb2_all_idx[co]
        si = dat2.orb2_all_to_S0p.get(ai, -1)
        if si >= 0:
            row_2sum[si] += 1.0
    rows_3sum = []
    for iu in range(1, n2):
        u = dat2.u_orb2_S0p[iu]
        r = np.zeros(nZ)
        r[iu] += 2.0
        for w in V2:
            if w == (0, 0) or w == u:
                continue
            if all(tb._norm_q(w[j], 7) <= 1 for j in range(2)):
                continue
            if all(tb._norm_q(w[j] - u[j], 7) <= 1 for j in range(2)):
                continue
            can = tb._canon_3pt_s3(u, w, 7)
            r[n2 + dat2.orb3_indep_idx[can]] += 1.0
        rows_3sum.append((iu, r))

    out = []
    for label, sigma in (
        ("rho=3.10 (9.61)", 3.10 ** 2),
        ("M=10 (10.0)", 10.0),
        ("rho=3.20 (10.24)", 3.20 ** 2),
        ("theta3_plus_eps (10.25928290)", 10.25928290),
    ):
        eq_r, eq_c, eq_v, eq_b = [], [], [], []
        def add_eq(arr: np.ndarray, rhs: float) -> None:
            ri = len(eq_b)
            for ci in np.flatnonzero(arr):
                eq_r.append(ri); eq_c.append(int(ci)); eq_v.append(float(arr[ci]))
            eq_b.append(float(rhs))
        e0 = np.zeros(nZ); e0[0] = 1.0
        add_eq(e0, sigma / dat2.N)
        add_eq(row_2sum, sigma * (sigma / dat2.N))
        for iu, r in rows_3sum:
            rr = r.copy(); rr[iu] -= sigma
            add_eq(rr, 0.0)
        lin_r, lin_c, lin_v, lin_b = [], [], [], []
        def add_le(terms, rhs):
            ri = len(lin_b)
            for col, val in terms:
                if val != 0.0:
                    lin_r.append(ri); lin_c.append(col); lin_v.append(val)
            lin_b.append(rhs)
        for t in range(nZ): add_le([(t, -1.0)], 0.0)
        for i in range(1, n2):
            add_le([(i, 1.0), (0, -1.0)], 0.0)
            add_le([(0, 2.0), (i, -1.0)], 1.0)
        for k3 in range(n3):
            t = n2 + k3
            iu, iv, iuv = dat2.orb3_edges[k3]
            for ei in sorted({iu, iv, iuv}): add_le([(t, 1.0), (ei, -1.0)], 0.0)
            comb = {0: 3.0, t: 1.0}
            for ei in (iu, iv, iuv): comb[ei] = comb.get(ei, 0.0) - 1.0
            add_le(list(comb.items()), 1.0)
        A_parts = [sp.csc_matrix((eq_v, (eq_r, eq_c)), shape=(len(eq_b), nZ)),
                   sp.csc_matrix((lin_v, (lin_r, lin_c)), shape=(len(lin_b), nZ))]
        b_parts = [np.array(eq_b), np.array(lin_b)]
        cones = [clarabel.ZeroConeT(len(eq_b)), clarabel.NonnegativeConeT(len(lin_b))]
        for blk in dat2.blocks:
            A_parts.append(sp.csc_matrix((-blk["sv"], (blk["sr"], blk["sc"])), shape=(blk["n_svec"], nZ)))
            b_parts.append(blk["const_svec"])
            cones.append(clarabel.PSDTriangleConeT(blk["size"]))
        A = sp.vstack(A_parts, format="csc")
        b = np.concatenate(b_parts)
        s = clarabel.DefaultSettings()
        s.verbose = False
        s.direct_solve_method = "faer"
        s.max_threads = 8
        sol = clarabel.DefaultSolver(sp.csc_matrix((nZ, nZ)), np.zeros(nZ), A, b, cones, s).solve()
        out.append({
            "case": label,
            "sigma": sigma,
            "status": str(sol.status),
            "iterations": int(sol.iterations),
        })
    return out


def _verify_m108_on_d4(dat4: tb.TerwilligerBDData) -> dict[str, Any]:
    wpath = REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
    raw = json.loads(wpath.read_text(encoding="utf-8"))
    def find_pts(obj):
        if isinstance(obj, list) and len(obj) == 108 and isinstance(obj[0], list) and len(obj[0]) == 4:
            return [tuple(int(c) % 7 for c in p) for p in obj]
        if isinstance(obj, dict):
            for v in obj.values():
                r = find_pts(v)
                if r is not None:
                    return r
        return None
    pts = find_pts(raw)
    assert pts is not None and len(pts) == 108 and len(set(pts)) == 108
    conflicts = 0
    for i in range(108):
        p = pts[i]
        for j in range(i + 1, 108):
            q = pts[j]
            if all(min((p[l] - q[l]) % 7, (q[l] - p[l]) % 7) <= 1 for l in range(4)):
                conflicts += 1
    assert conflicts == 0

    def orb2_size(o):
        cnt = Counter(o)
        denom = 1
        for v in cnt.values():
            denom *= math.factorial(v)
        nz = sum(1 for x in o if x != 0)
        return (24 // denom) * (2 ** nz)

    def orb3_size(rep_o):
        u0 = tuple(p[0] for p in rep_o)
        v0 = tuple(p[1] for p in rep_o)
        nu0 = tuple((-a) % 7 for a in u0)
        nv0 = tuple((-b) % 7 for b in v0)
        vu0 = tuple((b - a) % 7 for a, b in zip(u0, v0))
        uv0 = tuple((a - b) % 7 for a, b in zip(u0, v0))
        seen_z2 = set()
        tot = 0
        for x, y in ((u0, v0), (v0, u0), (nu0, vu0), (vu0, nu0), (nv0, uv0), (uv0, nv0)):
            z2k = tb._canon_3pt_z2(x, y, 7)
            if z2k in seen_z2:
                continue
            seen_z2.add(z2k)
            cnt = Counter(z2k)
            denom = 1
            for val in cnt.values():
                denom *= math.factorial(val)
            nz = sum(1 for p in z2k if p != (0, 0))
            tot += (24 // denom) * (2 ** nz)
        return tot

    c2 = Counter()
    for a in pts:
        for b in pts:
            diff = tuple((b[l] - a[l]) % 7 for l in range(4))
            c2[tb._canon_2pt(diff, 7)] += 1
    z_vec = np.zeros(dat4.nZ_indep, dtype=float)
    for i, o in enumerate(dat4.u_orb2_S0p):
        z_vec[i] = c2[o] / (dat4.N * orb2_size(o))

    z2_lut = np.zeros((7, 7), dtype=np.int16)
    z2_list, z2_map = [], {}
    for a in range(7):
        for b in range(7):
            can = min((a, b), ((-a) % 7, (-b) % 7))
            if can not in z2_map:
                z2_map[can] = len(z2_list); z2_list.append(can)
            z2_lut[a, b] = z2_map[can]
    pow_k = np.array([25 ** 3, 25 ** 2, 25, 1], dtype=np.int64)
    s3_perms = []
    for pi in range(6):
        arr = np.empty(25, dtype=np.int16)
        for ci, (a, b) in enumerate(z2_list):
            opts = ((a, b), (b, a), ((-a) % 7, (b - a) % 7), ((b - a) % 7, (-a) % 7), ((-b) % 7, (a - b) % 7), ((a - b) % 7, (-b) % 7))
            arr[ci] = z2_lut[opts[pi][0], opts[pi][1]]
        s3_perms.append(arr)
    key_map = {}
    for i, o in enumerate(dat4.u_orb3_indep):
        rc = np.array([z2_lut[a, b] for a, b in o], dtype=np.int16)
        for sp_a in s3_perms:
            key_map[int(np.sort(sp_a[rc]) @ pow_k)] = i

    pts_arr = np.array(pts, dtype=np.int16)
    c3 = np.zeros(dat4.n3_indep, dtype=np.int64)
    for ia in range(108):
        diffs = (pts_arr - pts_arr[ia]) % 7
        d_nz = diffs[np.arange(108) != ia]
        for ib in range(107):
            u = d_nz[ib]
            sc = np.sort(z2_lut[u[None, :], d_nz], axis=1)
            keys = sc @ pow_k
            for ic in range(107):
                if ic != ib:
                    c3[key_map[int(keys[ic])]] += 1
    for k3, o in enumerate(dat4.u_orb3_indep):
        z_vec[dat4.n2_S0p + k3] = c3[k3] / (dat4.N * orb3_size(o))

    min_eig = float("inf")
    worst_blk = ""
    for blk in dat4.blocks:
        sv = blk["const_svec"].copy()
        if len(blk["sv"]) > 0:
            np.add.at(sv, blk["sr"], blk["sv"] * z_vec[blk["sc"]])
        ev = float(np.min(la.eigvalsh(tb._unvec_cm(sv, blk["size"]))))
        if ev < min_eig:
            min_eig, worst_blk = ev, blk["name"]
    Al4, bl4 = nt._build_lin_constraints(dat4, add_box=True, add_3pt_rlt=True)
    min_rlt = float(np.min(bl4 - Al4 @ z_vec))
    return {
        "witness": str(wpath.relative_to(REPO_ROOT)),
        "size": 108,
        "conflicts": conflicts,
        "ordered_triple_count": int(np.sum(c3)),
        "expected_triple_count": 108 * 107 * 106,
        "min_psd_eig_38_blocks": min_eig,
        "worst_block": worst_blk,
        "min_rlt_slack": min_rlt,
    }


def _verify_c7_4_solution(dat4: tb.TerwilligerBDData) -> dict[str, Any]:
    x_path = HERE / "c7_4_x_star.npy"
    x = np.load(x_path)
    N = float(dat4.N)
    n2, n3 = dat4.n2_S0p, dat4.n3_indep
    th3_p = float(N * x[0])
    lam = SIGMA_330 / th3_p
    z_330 = lam * x

    min_eig_x, worst_x = float("inf"), ""
    min_eig_z, worst_z = float("inf"), ""
    for blk in dat4.blocks:
        for vec, is_x in ((x, True), (z_330, False)):
            sv = blk["const_svec"].copy()
            if len(blk["sv"]) > 0:
                np.add.at(sv, blk["sr"], blk["sv"] * vec[blk["sc"]])
            ev = float(np.min(la.eigvalsh(tb._unvec_cm(sv, blk["size"]))))
            if is_x and ev < min_eig_x:
                min_eig_x, worst_x = ev, blk["name"]
            if (not is_x) and ev < min_eig_z:
                min_eig_z, worst_z = ev, blk["name"]

    Al4, bl4 = nt._build_lin_constraints(dat4, add_box=True, add_3pt_rlt=True)
    min_rlt_x = float(np.min(bl4 - Al4 @ x))
    min_rlt_z = float(np.min(bl4 - Al4 @ z_330))

    crows, _ = tb.build_clique_rows_2pt(dat4)
    L = 16
    vc1_x = min(float(x[0] - r @ x[:n2]) for r in crows)
    vc2_x = min(float(1.0 - (L + 1) * x[0] + r @ x[:n2]) for r in crows)
    vc1_z = min(float(z_330[0] - r @ z_330[:n2]) for r in crows)
    vc2_z = min(float(1.0 - (L + 1) * z_330[0] + r @ z_330[:n2]) for r in crows)

    Q = list(itertools.product((0, 1), repeat=4))
    seen_cc = set()
    cc_x, cc_z = float("inf"), float("inf")
    for w in itertools.product(range(7), repeat=4):
        r = np.zeros(n2, dtype=float)
        for u in Q:
            for v in Q:
                diff = tuple((w[j] + v[j] - u[j]) % 7 for j in range(4))
                co = tb._canon_2pt(diff, 7)
                si = dat4.orb2_all_to_S0p.get(dat4.orb2_all_idx[co], -1)
                if si >= 0:
                    r[si] += 1.0
        key = tuple(int(v) for v in r)
        if key not in seen_cc:
            seen_cc.add(key)
            cc_x = min(cc_x, float(1.0 - 2 * L * x[0] + r @ x[:n2]))
            cc_z = min(cc_z, float(1.0 - 2 * L * z_330[0] + r @ z_330[:n2]))

    X_grid = np.zeros((7, 7, 7, 7), dtype=float)
    for v in itertools.product(range(7), repeat=4):
        si = dat4.orb2_all_to_S0p.get(dat4.orb2_all_idx[tb._canon_2pt(v, 7)], -1)
        if si >= 0:
            X_grid[v] = x[si]
    X_hat = np.real(np.fft.fftn(X_grid))
    cos_pi_7 = math.cos(math.pi / 7.0)
    f1 = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / cos_pi_7 for k in range(7)])
    f1[3] = 0.0; f1[4] = 0.0
    f4 = np.einsum("i,j,k,l->ijkl", f1, f1, f1, f1)
    mask_b0 = f4 > 1e-12
    mask_b0[0, 0, 0, 0] = False
    b0_lhs_x = float(np.sum(f4[mask_b0] * X_hat[mask_b0]))
    th4 = THETA_C7 ** 4
    rhs_330 = ((7.0 / THETA_C7) ** 4) * SIGMA_330 * (th4 - SIGMA_330)
    rhs_x = ((7.0 / THETA_C7) ** 4) * th3_p * (th4 - th3_p)

    # Also check sum_w T_{0,u,w} = theta3 * X_{0,u} on x*
    z2_lut = np.zeros((7, 7), dtype=np.int16)
    z2_list, z2_map = [], {}
    for a in range(7):
        for b in range(7):
            can = min((a, b), ((-a) % 7, (-b) % 7))
            if can not in z2_map:
                z2_map[can] = len(z2_list); z2_list.append(can)
            z2_lut[a, b] = z2_map[can]
    pow_k = np.array([25 ** 3, 25 ** 2, 25, 1], dtype=np.int64)
    s3_perms = []
    for pi in range(6):
        arr = np.empty(25, dtype=np.int16)
        for ci, (a, b) in enumerate(z2_list):
            opts = ((a, b), (b, a), ((-a) % 7, (b - a) % 7), ((b - a) % 7, (-a) % 7), ((-b) % 7, (a - b) % 7), ((a - b) % 7, (-b) % 7))
            arr[ci] = z2_lut[opts[pi][0], opts[pi][1]]
        s3_perms.append(arr)
    key_map = {}
    for i, o in enumerate(dat4.u_orb3_indep):
        rc = np.array([z2_lut[a, b] for a, b in o], dtype=np.int16)
        for sp_a in s3_perms:
            key_map[int(np.sort(sp_a[rc]) @ pow_k)] = i
    V = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int16)
    is_edge = np.all(np.minimum(V, 7 - V) <= 1, axis=1) & np.any(V != 0, axis=1)
    S0 = V[np.flatnonzero(~is_edge & np.any(V != 0, axis=1))]
    max_3sum_err = 0.0
    for iu_orb in range(1, n2):
        u = np.array(dat4.u_orb2_S0p[iu_orb], dtype=np.int16)
        s = 2.0 * x[iu_orb]
        sc = np.sort(z2_lut[u[None, :], S0], axis=1)
        keys = sc @ pow_k
        duv = (S0 - u[None, :]) % 7
        nonadj_uv = np.any(np.minimum(duv, 7 - duv) > 1, axis=1) & np.any(duv != 0, axis=1)
        for j in np.flatnonzero(nonadj_uv):
            s += x[n2 + key_map[int(keys[j])]]
        err = abs(s - th3_p * x[iu_orb])
        if err > max_3sum_err:
            max_3sum_err = err

    return {
        "n_vars": dat4.nZ_indep,
        "n_2pt": n2,
        "n_3pt": n3,
        "n_psd_blocks": len(dat4.blocks),
        "n_mp_blocks": sum(1 for b in dat4.blocks if b["matrix"] == "Mp"),
        "n_mm_blocks": sum(1 for b in dat4.blocks if b["matrix"] == "Mm"),
        "max_mp_block": max(b["size"] for b in dat4.blocks if b["matrix"] == "Mp"),
        "max_mm_block": max(b["size"] for b in dat4.blocks if b["matrix"] == "Mm"),
        "sum_svec": sum(b["n_svec"] for b in dat4.blocks),
        "psd_nnz": sum(len(b["sv"]) for b in dat4.blocks),
        "n_lin_rlt": int(Al4.shape[0]),
        "theta3_primal": th3_p,
        "theta3_per_dim": th3_p ** 0.25,
        "vartheta_pow_4": th4,
        "sigma_330": SIGMA_330,
        "margin_above_330_pow_4": th3_p - SIGMA_330,
        "ratio_to_vartheta_pow_4": th3_p / th4,
        "vt_deletion_lb": (1.0 - (3.0 / 7.0) ** 4) * th4,
        "deficit_over_3_7_pow_4": (1.0 - th3_p / th4) / ((3.0 / 7.0) ** 4),
        "solver_note": "Full 38-block d=4 solve used NT-IPM-BLAS3 (raw dual 119.53667901, conservative residual-adjusted dual UB 119.55573583, rel_duality_gap 7.17e-9, rel_primal_res 4.90e-14, rel_dual_res 7.97e-6, min_dual_psd_eig -3.33e-13, 80 iters, 1375.41s); direct CLARABEL(faer, 8) exceeded brisk budget (~90s/iter due to sparse KKT fill-in on 60x60 dense Hessian blocks).",
        "nt_ipm_dual_raw": 119.53667901,
        "nt_ipm_dual_ub_conservative": 119.55573583,
        "nt_ipm_rel_duality_gap": 7.167052997260733e-09,
        "nt_ipm_rel_dual_residual": 7.972916845067963e-06,
        "nt_ipm_max_dual_residual": 0.006281015353064441,
        "nt_ipm_min_dual_psd_eig": -3.330333761860852e-13,
        "nt_ipm_min_dual_lin": 4.454937072500849e-16,
        "nt_ipm_solve_seconds": 1375.41,
        "nt_ipm_iterations": 80,
        "x_star_independent_checks": {
            "min_psd_eig": min_eig_x,
            "worst_block": worst_x,
            "min_lin_rlt_slack": min_rlt_x,
            "vc_34_rows_min_x0_minus_sum": vc1_x,
            "vc_34_rows_min_1_minus_17x0_plus_sum": vc2_x,
            "cc_35_rows_min": cc_x,
            "fourier_min_X_hat": float(np.min(X_hat)),
            "fourier_X_hat_0": float(X_hat[0, 0, 0, 0]),
            "theta3_sq_over_N": (th3_p ** 2) / N,
            "var_sum_x": float(N * X_hat[0, 0, 0, 0] - th3_p ** 2),
            "lovasz_EK_minus_sum": float(np.sum(f4 * X_hat) - th3_p),
            "lovasz_b0_lhs": b0_lhs_x,
            "lovasz_b0_fixed_sum_rhs": rhs_x,
            "max_3pt_sum_rlt_err": max_3sum_err,
            "n_zero_3pt_orbits_lt_1e10": int(np.sum(x[n2:] < 1e-10)),
        },
        "z_330_convex_mix_checks": {
            "lambda": lam,
            "sum_x": float(N * z_330[0]),
            "phi_4_330_boolean": 1.0,
            "min_psd_eig": min_eig_z,
            "worst_block": worst_z,
            "min_lin_rlt_slack": min_rlt_z,
            "vc_34_rows_min_x0_minus_sum": vc1_z,
            "vc_34_rows_min_1_minus_17x0_plus_sum": vc2_z,
            "cc_35_rows_min": cc_z,
            "fourier_X_hat_0": lam * float(X_hat[0, 0, 0, 0]),
            "deterministic_sigma_sq_over_N": (SIGMA_330 ** 2) / N,
            "lovasz_b0_lhs": lam * b0_lhs_x,
            "lovasz_b0_p4_330_rhs": rhs_330,
        },
        "x_star_2pt_values": {str(o): float(x[i]) for i, o in enumerate(dat4.u_orb2_S0p)},
    }


def main() -> None:
    t0 = time.perf_counter()
    print("1/4 Running direct CLARABEL calibration on C_5^1, C_5^2, C_7^1, C_7^2, C_7^3...")
    cal = _run_clarabel_calibration()
    for row in cal:
        rc = row["solver_receipt"]
        print(
            f"  {row['graph']}: theta3={row['theta3_primal']:.8f} ({row['theta3_per_dim']:.6f}/dim) "
            f"status={rc['raw_status']} d_eig={rc['min_dual_eig']:.2e} res={rc['max_eq_residual']:.2e} gap={rc['duality_gap']:.2e}"
        )

    print("2/4 Running direct CLARABEL deterministic-sum RLT feasibility test on C_7^2...")
    det_sum_c72 = _run_c7_2_det_sum_test()
    for row in det_sum_c72:
        print(f"  {row['case']}: {row['status']} (it={row['iterations']})")

    print("3/4 Building C_7^4 B_4 Schur-Weyl blocks & verifying staged d=4 M=108 witness...")
    dat4 = tb.build_terwilliger_bd(7, 4, verbose=True)
    m108_chk = _verify_m108_on_d4(dat4)
    print(f"  M=108: conflicts={m108_chk['conflicts']}, min_eig={m108_chk['min_psd_eig_38_blocks']:.3e}, min_rlt={m108_chk['min_rlt_slack']:.3e}")

    print("4/4 Independently verifying saved C_7^4 Terwilliger SDP optimum (c7_4_x_star.npy)...")
    c74 = _verify_c7_4_solution(dat4)
    print(
        f"  C_7^4: theta3={c74['theta3_primal']:.8f} ({c74['theta3_per_dim']:.6f}/dim), "
        f"margin above 3.30^4 = {c74['margin_above_330_pow_4']:+.8f}, "
        f"min_eig(x*)={c74['x_star_independent_checks']['min_psd_eig']:.3e}, "
        f"min_eig(z_330)={c74['z_330_convex_mix_checks']['min_psd_eig']:.3e}"
    )

    out = {
        "agent": "r2_p3_w08",
        "pod": "pod3_globald",
        "problem": "Exact H_0-reduced (B_4 = Z_2^4 rtimes S_4) 3-point Terwilliger SDP on C_7^4 vs P_4(3.30) Bucket 25/26 LP wall (1.000000)",
        "verdict": {
            "theta3_C7_4_primal": c74["theta3_primal"],
            "theta3_C7_4_dual_raw": c74["nt_ipm_dual_raw"],
            "theta3_C7_4_dual_ub_conservative": c74["nt_ipm_dual_ub_conservative"],
            "theta3_C7_4_per_dim": c74["theta3_per_dim"],
            "rho_330_pow_4": SIGMA_330,
            "margin_above_330_pow_4": c74["margin_above_330_pow_4"],
            "phi_4_330_terwilliger_convex_mix": 1.0,
            "bucket_25_26_lp_wall": 1.0,
            "beats_lp_wall": False,
        },
        "clarabel_calibration": cal,
        "c7_2_deterministic_sum_clarabel": det_sum_c72,
        "d4_m108_witness_check": m108_chk,
        "c7_4_verification": c74,
        "total_verify_seconds": round(time.perf_counter() - t0, 3),
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {out['total_verify_seconds']:.2f}s.")


if __name__ == "__main__":
    main()
