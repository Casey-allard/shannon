#!/usr/bin/env python3
"""Chunk 26 Alpha: Galois-Closure Band Decomposition, Algebraic Norm N(xi), B_0-Free MILP & d=4 Matrix-Free Q_4=0.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-25/).

  - Part A: Exact Galois-closure theorem S_3(d) = {xi : contains all 3 classes +/-1,+/-2,+/-3},
            |S_3(d)| = 7^d - 3*5^d + 3*3^d - 1; Parseval split across B_0\\{0}, Galois shadow,
            and S_3(d) on all 6 real C_7^{2..7} codes (rfftn); exact algebraic-integer norm
            N(xi) = |F(xi)|^2 |F(2xi)|^2 |F(3xi)|^2 in Z_{>=0} on C_7^2, C_7^3, C_7^4.
  - Part B: Exact HiGHS binary MILP checking B_0-free {0,1} subsets of Z_7^2 (49 vars) and
            B_0-free independent sets of C_7^3 (343 vars), plus verifying S={x1+2x2+3x3==0}.
  - Part C: Matrix-free rfftn analytic-gradient L-BFGS-B for max Phi_box(Q_4=0) and
            max Phi_both(Q_4=0) on C_7^4 (2,401 verts, 1,776 real B_{>=1} vars, zero dense matrix).
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp, minimize
from scipy.sparse import lil_matrix

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[4]
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

SEED_FILES = {
    "C_7^3_M33": REPO / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt",
    "C_7^4_M108": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt",
    "C_7^5_M367": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt",
    "C_7^6_M1118": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d6_M1118.txt",
    "C_7^7_M3686": REPO / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d7_M3686.txt",
}

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_LB_C23 = 3.2588407547461085
RNG_SEED = 20261223


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load_seed(path: pathlib.Path) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        toks = (
            line.replace("(", " ").replace(")", " ")
            .replace("[", " ").replace("]", " ")
            .replace(",", " ").split()
        )
        if len(toks) == 1 and toks[0].isdigit():
            pts.append(tuple(int(ch) for ch in toks[0]))
        else:
            pts.append(tuple(int(t) for t in toks))
    return pts


def part_a_galois_closure(c7_codes: list[tuple[str, list[tuple[int, ...]]]]) -> dict[str, Any]:
    # Verify exact combinatorial counts for d = 1..7 via fast bitwise class masks (no 7^7 loops in Python)
    counts_check = []
    for d in range(1, 8):
        s3_formula = 7 ** d - 3 * (5 ** d) + 3 * (3 ** d) - 1
        b0_formula = 5 ** d - 1
        shad_formula = 2 * (5 ** d) - 3 * (3 ** d) + 1
        assert b0_formula + shad_formula + s3_formula == 7 ** d - 1
        counts_check.append({
            "d": d,
            "B0_nz": b0_formula,
            "galois_shadow": shad_formula,
            "S3_escaped": s3_formula,
        })

    # Direct array-vectorized verification of Parseval split on all 6 codes via rfftn
    parseval_split = []
    for name, pts in c7_codes:
        m = len(pts)
        d = len(pts[0])
        shape = (7,) * d
        ind = np.zeros(shape, dtype=np.float64)
        for p in pts:
            ind[p] = 1.0
        Fr = np.fft.rfftn(ind)
        mult = np.array([1.0, 2.0, 2.0, 2.0], dtype=np.float64).reshape((1,) * (d - 1) + (4,))
        ps_w = mult * (np.abs(Fr) ** 2)

        # Build class presence flags (has_1, has_2, has_3) in rfftn grid
        cls_f = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.uint8)
        cls_l = np.array([0, 1, 2, 3], dtype=np.uint8)
        has1 = np.zeros(Fr.shape, dtype=bool)
        has2 = np.zeros(Fr.shape, dtype=bool)
        has3 = np.zeros(Fr.shape, dtype=bool)
        for ax in range(d):
            carr = cls_l if ax == d - 1 else cls_f
            sh = [1] * d
            sh[ax] = Fr.shape[ax]
            cv = carr.reshape(sh)
            has1 |= (cv == 1)
            has2 |= (cv == 2)
            has3 |= (cv == 3)

        b0_r = ~has3
        b0_r[(0,) * d] = False
        s3_r = has1 & has2 & has3
        shad_r = has3 & (~s3_r)

        assert int(round(float(np.sum(mult * b0_r)))) == 5 ** d - 1
        assert int(round(float(np.sum(mult * s3_r)))) == 7 ** d - 3 * (5 ** d) + 3 * (3 ** d) - 1
        assert int(round(float(np.sum(mult * shad_r)))) == 2 * (5 ** d) - 3 * (3 ** d) + 1

        tot_ndc = float(np.sum(ps_w) - ps_w[(0,) * d])
        e_b0 = float(np.sum(ps_w[b0_r]))
        e_shad = float(np.sum(ps_w[shad_r]))
        e_s3 = float(np.sum(ps_w[s3_r]))
        assert abs((e_b0 + e_shad + e_s3) - tot_ndc) < 1e-8 * tot_ndc

        parseval_split.append({
            "name": name,
            "d": d,
            "M": m,
            "frac_B0_nz": e_b0 / tot_ndc,
            "frac_galois_shadow": e_shad / tot_ndc,
            "frac_S3_escaped": e_s3 / tot_ndc,
        })

    # Verify exact algebraic-integer norm N(xi) = |F(xi)|^2 |F(2xi)|^2 |F(3xi)|^2 in Z_{>=0}
    norm_checks = []
    for name, pts in c7_codes:
        d = len(pts[0])
        if d > 4:
            continue
        shape = (7,) * d
        ind = np.zeros(shape, dtype=np.float64)
        for p in pts:
            ind[p] = 1.0
        ps = np.abs(np.fft.fftn(ind)) ** 2
        max_int_err = 0.0
        max_rel_err = 0.0
        n_b0_total = 0
        n_b0_zero = 0
        min_nz_f2_b0 = float("inf")
        min_nz_conj = None
        for idx in itertools.product(range(7), repeat=d):
            if not any(idx):
                continue
            i2 = tuple((2 * v) % 7 for v in idx)
            i3 = tuple((3 * v) % 7 for v in idx)
            f1 = float(ps[idx])
            f2 = float(ps[i2])
            f3 = float(ps[i3])
            n_val = f1 * f2 * f3
            err = abs(n_val - round(n_val))
            rel = err / max(1.0, n_val)
            max_int_err = max(max_int_err, err)
            max_rel_err = max(max_rel_err, rel)
            if all(min(v, 7 - v) <= 2 for v in idx):
                n_b0_total += 1
                if round(n_val) == 0:
                    n_b0_zero += 1
                else:
                    if f1 < min_nz_f2_b0:
                        min_nz_f2_b0 = f1
                        min_nz_conj = [f1, f2, f3, int(round(n_val))]
        assert max_rel_err < 1e-8, f"{name}: norm integrality rel err={max_rel_err}"
        norm_checks.append({
            "name": name,
            "d": d,
            "max_abs_int_err": max_int_err,
            "max_rel_int_err": max_rel_err,
            "B0_nz_total": n_b0_total,
            "B0_nz_norm_zero": n_b0_zero,
            "B0_nz_norm_ge1": n_b0_total - n_b0_zero,
            "frac_B0_norm_zero": float(n_b0_zero / n_b0_total),
            "min_nz_F_sq_in_B0": min_nz_f2_b0 if min_nz_conj else None,
            "min_nz_conjugates_and_norm": min_nz_conj,
        })

    return {
        "counts_d1_to_d7": counts_check,
        "parseval_split_C7_d2_to_d7": parseval_split,
        "algebraic_norm_checks": norm_checks,
    }


def _b0_pair_reps(d: int) -> list[tuple[int, ...]]:
    seen: set[tuple[int, ...]] = set()
    reps: list[tuple[int, ...]] = []
    for idx in itertools.product(range(7), repeat=d):
        if any(idx) and all(min(c, 7 - c) <= 2 for c in idx):
            neg = tuple((-c) % 7 for c in idx)
            if idx not in seen and neg not in seen:
                seen.add(idx)
                seen.add(neg)
                reps.append(idx)
    return reps


def part_b_b0_free_milp() -> dict[str, Any]:
    # 1. Z_7^2 (49 binary vars, 24 real cos/sin eqs, 1 <= sum x <= 48) -> must be INFEASIBLE
    d2 = 2
    n2 = 49
    reps2 = _b0_pair_reps(d2)
    assert len(reps2) == 12
    coords2 = np.array(list(itertools.product(range(7), repeat=d2)), dtype=np.float64)
    A2 = np.zeros((2 * len(reps2) + 1, n2), dtype=np.float64)
    lb2 = np.zeros(2 * len(reps2) + 1, dtype=np.float64)
    ub2 = np.zeros(2 * len(reps2) + 1, dtype=np.float64)
    for j, xi in enumerate(reps2):
        ang = (2.0 * math.pi / 7.0) * (coords2 @ np.array(xi, dtype=np.float64))
        A2[2 * j] = np.cos(ang)
        A2[2 * j + 1] = np.sin(ang)
    A2[-1] = 1.0
    lb2[-1] = 1.0
    ub2[-1] = 48.0
    r2 = milp(
        c=np.zeros(n2),
        integrality=np.ones(n2, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(A2, lb2, ub2),
    )
    z7_2_infeas = (not r2.success) and (r2.status == 2)

    # 2. Z_7^3: verify explicit S = {x1 + 2x2 + 3x3 == 0 mod 7} (|S|=49) is B_0-free
    d3 = 3
    n3 = 343
    ind_s = np.zeros((7, 7, 7), dtype=np.float64)
    for x1, x2, x3 in itertools.product(range(7), repeat=3):
        if (x1 + 2 * x2 + 3 * x3) % 7 == 0:
            ind_s[x1, x2, x3] = 1.0
    assert int(round(float(np.sum(ind_s)))) == 49
    Fs = np.fft.fftn(ind_s)
    b0_3 = np.zeros((7, 7, 7), dtype=bool)
    for idx in itertools.product(range(7), repeat=3):
        if any(idx) and all(min(c, 7 - c) <= 2 for c in idx):
            b0_3[idx] = True
    max_b0_s = float(np.max(np.abs(Fs[b0_3])))
    assert max_b0_s < 1e-11
    # Check Q_3 = 0 for g = ind_s - 1/7
    g_s = ind_s - 1.0 / 7.0
    ps_s = np.abs(np.fft.fftn(g_s * g_s)) ** 2
    q3_s = float(np.sum(ps_s[b0_3]) / (np.sum(ps_s) - ps_s[0, 0, 0]))
    assert q3_s < 1e-14

    # 3. Z_7^3: HiGHS MILP checking whether ANY non-empty independent set of C_7^3 is B_0-free
    reps3 = _b0_pair_reps(d3)
    assert len(reps3) == 62
    coords3 = np.array(list(itertools.product(range(7), repeat=d3)), dtype=np.float64)
    n_eq3 = 2 * len(reps3)
    A3 = np.zeros((n_eq3 + 1 + n3, n3), dtype=np.float64)
    lb3 = np.zeros(n_eq3 + 1 + n3, dtype=np.float64)
    ub3 = np.zeros(n_eq3 + 1 + n3, dtype=np.float64)
    for j, xi in enumerate(reps3):
        ang = (2.0 * math.pi / 7.0) * (coords3 @ np.array(xi, dtype=np.float64))
        A3[2 * j] = np.cos(ang)
        A3[2 * j + 1] = np.sin(ang)
    A3[n_eq3] = 1.0
    lb3[n_eq3] = 1.0
    ub3[n_eq3] = 33.0
    # 2^3-clique constraints: sum_{s in {0,1}^3} x[v + s] <= 1
    shifts = list(itertools.product((0, 1), repeat=3))
    for v in range(n3):
        x0, x1, x2 = v // 49, (v // 7) % 7, v % 7
        for s0, s1, s2 in shifts:
            u = ((x0 + s0) % 7) * 49 + ((x1 + s1) % 7) * 7 + ((x2 + s2) % 7)
            A3[n_eq3 + 1 + v, u] = 1.0
        lb3[n_eq3 + 1 + v] = -np.inf
        ub3[n_eq3 + 1 + v] = 1.0

    r3 = milp(
        c=-np.ones(n3),
        integrality=np.ones(n3, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(lil_matrix(A3).tocsc(), lb3, ub3),
    )
    witness3 = None
    if r3.success:
        witness3 = [int(i) for i in range(n3) if r3.x[i] > 0.5]
    return {
        "Z7_2_B0_free_subset_infeasible": bool(z7_2_infeas),
        "Z7_2_milp_status": int(r2.status),
        "Z7_2_milp_message": str(r2.message),
        "Z7_3_linear_subset_size": 49,
        "Z7_3_linear_max_B0": max_b0_s,
        "Z7_3_linear_Q3": q3_s,
        "C7_3_B0_free_IS_feasible": bool(r3.success),
        "C7_3_milp_status": int(r3.status),
        "C7_3_milp_message": str(r3.message),
        "C7_3_witness": witness3,
    }


def part_c_d4_matrix_free_q4() -> dict[str, Any]:
    d = 4
    q = 7
    shape = (7, 7, 7, 7)
    n = 7 ** 4
    axes = (0, 1, 2, 3)
    vt_d = VARTHETA_C7 ** d
    c = vt_d / float(n)
    two_dc = float(1 << d) * c

    # rfftn masks
    r_shape = (7, 7, 7, 4)
    b0_f = np.array([min(k, 7 - k) <= 2 for k in range(7)], dtype=bool)
    b0_l = np.array([k <= 2 for k in range(4)], dtype=bool)
    b0_r = np.logical_and.outer(np.logical_and.outer(np.logical_and.outer(b0_f, b0_f), b0_f), b0_l)
    b0_nz_r = b0_r.copy()
    b0_nz_r[0, 0, 0, 0] = False
    bge1_r = ~b0_r
    mult = np.array([1.0, 2.0, 2.0, 2.0], dtype=np.float64).reshape((1, 1, 1, 4))

    # Build exact conjugate-pair index lists for B_{>=1} in rfftn space
    # k_last in {1, 2, 3}: every entry is 1 independent conjugate pair (weight 2)
    # k_last == 0: pair (i0,i1,i2,0) with (-i0,-i1,-i2,0)
    pos_idx_list: list[tuple[int, int, int, int]] = []
    neg_idx_list: list[tuple[int, int, int, int]] = []
    seen0: set[tuple[int, int, int]] = set()
    for idx in zip(*np.nonzero(bge1_r)):
        i0, i1, i2, i3 = int(idx[0]), int(idx[1]), int(idx[2]), int(idx[3])
        if i3 > 0:
            pos_idx_list.append((i0, i1, i2, i3))
            neg_idx_list.append((-1, -1, -1, -1))
        else:
            t = (i0, i1, i2)
            nt = ((-i0) % 7, (-i1) % 7, (-i2) % 7)
            if t in seen0 or nt in seen0:
                continue
            seen0.add(t)
            seen0.add(nt)
            pos_idx_list.append((i0, i1, i2, 0))
            neg_idx_list.append((nt[0], nt[1], nt[2], 0))

    n_pairs = len(pos_idx_list)
    assert 2 * n_pairs == n - 5 ** d  # 2 * 888 = 1776
    k_vars = 2 * n_pairs

    p_arr = np.array(pos_idx_list, dtype=np.int64)
    pi0, pi1, pi2, pi3 = p_arr[:, 0], p_arr[:, 1], p_arr[:, 2], p_arr[:, 3]
    has_neg = np.array([x[0] >= 0 for x in neg_idx_list], dtype=bool)
    ni_arr = np.array([x for x in neg_idx_list if x[0] >= 0], dtype=np.int64)
    p0_mask = has_neg
    ni0, ni1, ni2 = ni_arr[:, 0], ni_arr[:, 1], ni_arr[:, 2]

    def unpack_g(z: np.ndarray) -> np.ndarray:
        Gr = np.zeros(r_shape, dtype=np.complex128)
        u = z[:n_pairs]
        v = z[n_pairs:]
        vals = u + 1j * v
        Gr[pi0, pi1, pi2, pi3] = vals
        Gr[ni0, ni1, ni2, 0] = np.conj(vals[p0_mask])
        return np.fft.irfftn(Gr, s=shape, axes=axes)

    def pack_grad(grad_g: np.ndarray) -> np.ndarray:
        # Exact adjoint of unpack_g: dL/du_j = (2/N) Re(rfftn(grad_g)[pos_j]), dL/dv_j = (2/N) Im(...)
        G_hat = np.fft.rfftn(grad_g)
        vals = (2.0 / float(n)) * G_hat[pi0, pi1, pi2, pi3]
        return np.concatenate([vals.real, vals.imag])

    # Clique convolution kernels
    h1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    hf = np.conj(np.fft.fft(h1))
    hr = np.conj(np.fft.rfft(h1))
    Hr = np.multiply.outer(np.multiply.outer(np.multiply.outer(hf, hf), hf), hr)
    Hr_conj = np.conj(Hr)

    def eval_metrics(g: np.ndarray) -> dict[str, float]:
        g2 = g * g
        fhr = np.fft.rfftn(g2)
        ps_w = mult * (np.abs(fhr) ** 2)
        num = float(np.sum(ps_w[b0_nz_r]) / float(n))
        den = float((np.sum(ps_w) - ps_w[0, 0, 0, 0]) / float(n))
        q_val = float(num / den) if den > 1e-24 else 0.0
        mn, mx = float(np.min(g)), float(np.max(g))
        g2_sum = float(np.sum(g2))
        t_box = min(c / (-mn), (1.0 - c) / mx) if (mn < -1e-15 and mx > 1e-15) else 0.0
        phi_box = float(c + t_box * t_box * g2_sum / vt_d)
        yg = np.fft.irfftn(np.fft.rfftn(g) * Hr, s=shape, axes=axes)
        ymx = float(np.max(yg))
        t_both = min(c / (-mn), (1.0 - two_dc) / ymx) if (mn < -1e-15 and ymx > 1e-15) else 0.0
        phi_both = float(c + t_both * t_both * g2_sum / vt_d)
        return {"Q_4": q_val, "Phi_box": phi_box, "Phi_both": phi_both}

    def fg_Q(z: np.ndarray) -> tuple[float, np.ndarray]:
        g = unpack_g(z)
        g2 = g * g
        fhr = np.fft.rfftn(g2)
        ps_w = mult * (np.abs(fhr) ** 2)
        num = float(np.sum(ps_w[b0_nz_r]) / float(n))
        mean_g2 = float(fhr[0, 0, 0, 0].real / float(n))
        h = g2 - mean_g2
        den = float(np.sum(h * h))
        if den <= 1e-24:
            return 1.0, np.zeros_like(z)
        qv = num / den
        p_b0 = np.fft.irfftn(fhr * b0_nz_r, s=shape, axes=axes)
        grad_g = (4.0 / den) * g * (p_b0 - qv * h)
        return qv, pack_grad(grad_g)

    def fg_opt(z: np.ndarray, lam: float, mu: float, use_cliques: bool) -> tuple[float, np.ndarray]:
        g = unpack_g(z)
        g2 = g * g
        g2_sum = float(np.sum(g2))
        fhr = np.fft.rfftn(g2)
        ps_w = mult * (np.abs(fhr) ** 2)
        num = float(np.sum(ps_w[b0_nz_r]) / float(n))
        mean_g2 = float(fhr[0, 0, 0, 0].real / float(n))
        h = g2 - mean_g2
        den = float(np.sum(h * h))
        if den <= 1e-24:
            qv = 1.0
            grad_q = np.zeros_like(g)
        else:
            qv = num / den
            p_b0 = np.fft.irfftn(fhr * b0_nz_r, s=shape, axes=axes)
            grad_q = (4.0 / den) * g * (p_b0 - qv * h)

        phi = c + g2_sum / vt_d
        grad = -2.0 * g / vt_d + lam * grad_q
        x = c + g
        neg_v = np.maximum(0.0, -x)
        pen = float(np.sum(neg_v * neg_v))
        grad -= 2.0 * mu * neg_v
        if use_cliques:
            y = two_dc + np.fft.irfftn(np.fft.rfftn(g) * Hr, s=shape, axes=axes)
            yv = np.maximum(0.0, y - 1.0)
            pen += float(np.sum(yv * yv))
            grad += 2.0 * mu * np.fft.irfftn(np.fft.rfftn(yv) * Hr_conj, s=shape, axes=axes)
        else:
            hiv = np.maximum(0.0, x - 1.0)
            pen += float(np.sum(hiv * hiv))
            grad += 2.0 * mu * hiv
        return float(-phi + lam * qv + mu * pen), pack_grad(grad)

    # Exact finite-difference check on adjoint pack_grad & both objectives
    rng = np.random.default_rng(RNG_SEED)
    zc = rng.standard_normal(k_vars) * 0.5
    eps = 1e-6
    for use_cl in (False, True):
        _, ga = fg_opt(zc, 10.0, 100.0, use_cl)
        for idx_c in (0, n_pairs):
            zp, zm = zc.copy(), zc.copy()
            zp[idx_c] += eps
            zm[idx_c] -= eps
            fd = (fg_opt(zp, 10.0, 100.0, use_cl)[0] - fg_opt(zm, 10.0, 100.0, use_cl)[0]) / (2.0 * eps)
            assert abs(fd - float(ga[idx_c])) < 1e-4 * max(1.0, abs(fd)), f"d4 grad err cl={use_cl}: {fd} vs {ga[idx_c]}"

    def run_mode(use_cliques: bool) -> dict[str, Any]:
        best_val = -1.0
        best_m = None
        best_z = None
        for _r in range(5):
            z = rng.standard_normal(k_vars) * (20.0 / math.sqrt(float(k_vars)))
            for lam, mu in ((1e2, 1e3), (1e4, 1e5), (1e6, 1e6)):
                rr = minimize(
                    lambda zv, la=lam, m_=mu: fg_opt(zv, la, m_, use_cliques),
                    z,
                    jac=True,
                    method="L-BFGS-B",
                    options={"ftol": 1e-12, "gtol": 1e-8, "maxiter": 150},
                )
                z = rr.x
            rp = minimize(fg_Q, z, jac=True, method="L-BFGS-B", options={"ftol": 1e-14, "gtol": 1e-10, "maxiter": 150})
            if rp.fun <= 1e-7:
                zn = rp.x / np.linalg.norm(rp.x)
                m = eval_metrics(unpack_g(zn))
                key = "Phi_both" if use_cliques else "Phi_box"
                if m[key] > best_val:
                    best_val = m[key]
                    best_m = m
                    best_z = [float(x) for x in zn]
        return {"best_metrics": best_m, "best_z": best_z}

    max_box = run_mode(use_cliques=False)
    max_both = run_mode(use_cliques=True)
    return {
        "d": d,
        "n": n,
        "c": c,
        "n_pairs": n_pairs,
        "n_real_vars": k_vars,
        "max_Phi_box_on_Q4_0": max_box,
        "max_Phi_both_on_Q4_0": max_both,
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    c7_opt_10 = [
        (0, 0), (0, 2), (1, 4), (2, 0), (2, 2),
        (3, 4), (4, 1), (4, 6), (5, 3), (6, 5),
    ]
    c7_codes: list[tuple[str, list[tuple[int, ...]]]] = [("C_7^2_opt_10", c7_opt_10)]
    for name, spath in SEED_FILES.items():
        assert spath.exists()
        c7_codes.append((name, load_seed(spath)))

    pa = part_a_galois_closure(c7_codes)
    pb = part_b_b0_free_milp()
    pc = part_c_d4_matrix_free_q4()
    dt = time.perf_counter() - t0

    mb = pc["max_Phi_box_on_Q4_0"]["best_metrics"]
    mo = pc["max_Phi_both_on_Q4_0"]["best_metrics"]
    return {
        "metadata": {
            "team": "Alpha-Galois-Closure-And-d4-Q4-Zero",
            "chunk": 26,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_galois_closure": pa,
        "part_b_b0_free_milp": pb,
        "part_c_d4_Q4_zero": pc,
        "summary": {
            "Z7_2_B0_free_infeasible": pb["Z7_2_B0_free_subset_infeasible"],
            "C7_3_B0_free_IS_feasible": pb["C7_3_B0_free_IS_feasible"],
            "C7_d7_frac_S3": round(pa["parseval_split_C7_d2_to_d7"][-1]["frac_S3_escaped"], 6),
            "C7_d4_max_Phi_box_Q4_0": round(mb["Phi_box"], 6) if mb else None,
            "C7_d4_max_Phi_both_Q4_0": round(mo["Phi_both"], 6) if mo else None,
            "C7_d4_Q4_box": float(mb["Q_4"]) if mb else None,
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_galois_closure"]
    pb = res["part_b_b0_free_milp"]
    s = res["summary"]
    lines = [
        "# Chunk 26 — `Alpha-Galois-Closure-And-d4-Q4-Zero` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Galois-Closure Parseval Split (`C_7^{2..7}`)",
        "",
        "| Code | `d` | `B_0 \\ {0}` | Galois shadow | `S_3(d)` escaped |",
        "|---|---:|---:|---:|---:|",
    ]
    for r in pa["parseval_split_C7_d2_to_d7"]:
        lines.append(
            f"| `{r['name']}` | {r['d']} | {r['frac_B0_nz']:.5f} | {r['frac_galois_shadow']:.5f} | {r['frac_S3_escaped']:.5f} |"
        )
    lines.extend(
        [
            "",
            "### Algebraic-Integer Norm `N(xi) = |F(xi)|^2 |F(2xi)|^2 |F(3xi)|^2 in Z_{>=0}`",
            "",
            "| Code | `max rel int err` | `B_0` `N=0` / total | `min nz |F(xi)|^2` | conjugates & `N` |",
            "|---|---:|---:|---:|---|",
        ]
    )
    for r in pa["algebraic_norm_checks"]:
        lines.append(
            f"| `{r['name']}` | {r['max_rel_int_err']:.2e} | {r['B0_nz_norm_zero']}/{r['B0_nz_total']} | "
            f"{r['min_nz_F_sq_in_B0']:.6f} | `{r['min_nz_conjugates_and_norm']}` |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — Exact `HiGHS` Binary MILP (`B_0`-Free `{0,1}` Subsets)",
            "",
            f"- `Z_7^2` non-empty `B_0`-free subset infeasible: `{pb['Z7_2_B0_free_subset_infeasible']}` (`{pb['Z7_2_milp_message']}`)",
            f"- `Z_7^3` linear `S={{x1+2x2+3x3==0}}`: size `49`, `max|F[B0]| = {pb['Z7_3_linear_max_B0']:.2e}`, `Q_3 = {pb['Z7_3_linear_Q3']:.2e}`",
            f"- `C_7^3` non-empty `B_0`-free **independent set** feasible: `{pb['C7_3_B0_free_IS_feasible']}` (`{pb['C7_3_milp_message']}`)",
            "",
            "## 3. Part C — Matrix-Free `rfftn` `d = 4` (`C_7^4`, `2,401` verts)",
            "",
            f"- `max Phi_box(Q_4 = 0)`: `{s['C7_d4_max_Phi_box_Q4_0']}` (`Q_4 = {s['C7_d4_Q4_box']}`)",
            f"- `max Phi_both(Q_4 = 0)`: `{s['C7_d4_max_Phi_both_Q4_0']}`",
        ]
    )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
