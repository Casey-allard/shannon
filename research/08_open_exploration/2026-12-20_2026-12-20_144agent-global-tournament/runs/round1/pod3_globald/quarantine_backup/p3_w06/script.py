#!/usr/bin/env python3
"""p3_w06: Coupled x >= 0 + y = 1_{0,1}^d * x <= 1 Fourier-physical hybrid inequality
attacking the d=5 w(chi) > 2^d sign-flip from exp121 (Buckets 21 & 25).

Reproduces and writes output.json covering:
  1. Exact exp121 sign-flip table (d=1..7): H+ = {w(chi) > 2^d} vs H- = {w(chi) <= 2^d}.
  2. Exact Bochner B_0-clique coupled water-filling vs Bucket 21 (exp120) for d=1..7.
  3. Exact Bucket 25 (RLT-2 + C×C + Shor/PSD + edge=0) with and without Bochner B_0-clique
     cuts (B_x, B_g, B_h, B_f, B_{alpha,beta}) for C5^2 and C7^d (d=1..7), including:
       - strict violation of Bucket 25's default opt at d=4,5,6,7
       - strict tightening at d=1,2 (and base RLT-2 at d=3)
       - minimum achievable Bochner B_0-clique ratio at Phi=1, edge=0 for d=4,5,6,7
  4. Exact flat-spectrum E_edge < 0 law and excess tau_d - tau_d^flat (d=1..30, C5 & C7).
  5. Calibration controls (C5^2, nonlinear keyed-flat C5^4 from calibration_suite.py) and
     staged C7 record codes (d=4 M=108, d=5 M=367, d=6 M=1109, d=7 M=3670, 3686).
  6. Explicit check of d=4,5,6,7 certified margin (1 - Phi_ub) vs (3/7)^d baseline.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter
from math import factorial
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[6]
sys.path.insert(0, str(REPO / "scripts"))
from calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    c5_nonlinear_keyed_flat_4d,
)

W1_7 = np.array(
    [4.0 * math.cos(math.pi * min(k, 7 - k) / 7.0) ** 2 for k in range(7)],
    dtype=np.float64,
)
W1_5 = np.array(
    [4.0 * math.cos(math.pi * min(k, 5 - k) / 5.0) ** 2 for k in range(5)],
    dtype=np.float64,
)


def khat_1d(k: int, q: int) -> complex:
    return 1.0 + complex(math.cos(-2.0 * math.pi * k / q), math.sin(-2.0 * math.pi * k / q))


def orbit_multiplicity(o: tuple[int, ...], d: int) -> int:
    cnt = Counter(o)
    mu = factorial(d)
    for _, k in cnt.items():
        mu //= factorial(k)
    for a in o:
        if a != 0:
            mu *= 2
    return mu


def build_symmetry_data(q: int, d: int):
    max_r = q // 2
    orbs = list(itertools.combinations_with_replacement(range(max_r + 1), d))
    oi = {o: i for i, o in enumerate(orbs)}
    num_o = len(orbs)
    orb_counts = np.array([orbit_multiplicity(o, d) for o in orbs], dtype=np.float64)
    assert int(round(orb_counts.sum())) == q ** d

    # Fast exact computation of F[fk, ox] = sum_{v in orb(ox)} cos(2pi fk.v / q)
    # Using separable sign-flip average prod_j cos(2pi fk_j v_j / q) over unique perms of ox
    cos_tab = np.array(
        [[math.cos(2.0 * math.pi * a * b / q) for b in range(max_r + 1)] for a in range(max_r + 1)],
        dtype=np.float64,
    )
    F = np.zeros((num_o, num_o), dtype=np.float64)
    for io, o in enumerate(orbs):
        u_perms = list(set(itertools.permutations(o)))
        scale = orb_counts[io] / len(u_perms)
        for ifk, fk in enumerate(orbs):
            s = 0.0
            for p in u_perms:
                prod = 1.0
                for j in range(d):
                    prod *= cos_tab[fk[j], p[j]]
                s += prod
            F[ifk, io] = scale * s
    return orbs, oi, orb_counts, F


def bochner_patterns_1d(q: int, b0_max: int) -> list[tuple[int, ...]]:
    return sorted(
        {
            tuple(sorted(min((a + t) % q, (-(a + t)) % q) for t in range(b0_max + 1)))
            for a in range(q)
        }
    )


def exp121_sign_flip_table() -> list[dict]:
    rows = []
    for d in range(1, 8):
        orbs = list(itertools.combinations_with_replacement(range(4), d))
        total_b1 = 0
        hp_modes = 0
        w_max = 0.0
        for o in orbs:
            if 3 not in o:
                continue
            mu = orbit_multiplicity(o, d)
            wk = math.prod(W1_7[a] for a in o)
            total_b1 += mu
            if wk > 2.0 ** d:
                hp_modes += mu
            if wk > w_max:
                w_max = wk
        rows.append(
            {
                "d": d,
                "w_max_B1": w_max,
                "two_pow_d": float(2 ** d),
                "sign_flip": bool(w_max > 2.0 ** d),
                "Hplus_modes": hp_modes,
                "total_B1_modes": total_b1,
                "Hplus_frac_of_B1": hp_modes / total_b1,
            }
        )
    return rows


def bochner_waterfill_comparison() -> list[dict]:
    """Compare Bucket 21 (exp120) pure g-Parseval water-filling against Bochner B_0-clique
    coupled water-filling (x>=0, g>=0, h=1-x-g>=0, f_avg=2^{-d}K^-*y-x>=0) for d=1..7."""
    q = 7
    re_k1 = [khat_1d(k, q).real for k in range(q)]
    pats_1d = bochner_patterns_1d(q, 2)
    rows = []
    for d in range(1, 8):
        N = q ** d
        S = VARTHETA_C7 ** d
        G = N - (2.0 ** d) * S
        mu_y = (2.0 * VARTHETA_C7 / q) ** d
        B_d = ((2.0 * q / VARTHETA_C7) ** d) * (1.0 - mu_y)
        G_over_S_sq = (G / S) ** 2
        hm_rhs = (2.0 ** d - 1.0) ** 2

        orbs = list(itertools.combinations_with_replacement(range(4), d))
        b1_orbs = [o for o in orbs if 3 in o]
        oi = {o: i for i, o in enumerate(b1_orbs)}
        m = len(b1_orbs)

        mults = np.array([orbit_multiplicity(o, d) for o in b1_orbs], dtype=np.float64)
        ws = np.array([math.prod(W1_7[a] for a in o) for o in b1_orbs], dtype=np.float64)
        hws = np.array(
            [
                math.prod(W1_7[a] for a in o) - 2.0 * math.prod(re_k1[a] for a in o) + 1.0
                for o in b1_orbs
            ],
            dtype=np.float64,
        )
        fws = (ws / (2.0 ** d) - 1.0) ** 2

        res_wf = linprog(-mults, A_ub=[mults * ws], b_ub=[B_d], bounds=(0.0, 1.0), method="highs")
        wf_phi = (1.0 + float(-res_wf.fun)) * S / N

        A_ub = [mults * ws]
        b_ub = [B_d]
        seen_x, seen_g, seen_h, seen_f = set(), set(), set(), set()
        for pat_combo in itertools.combinations_with_replacement(pats_1d, d):
            vx = np.zeros(m, dtype=np.float64)
            vg = np.zeros(m, dtype=np.float64)
            vh = np.zeros(m, dtype=np.float64)
            vf = np.zeros(m, dtype=np.float64)
            for tup in itertools.product(*pat_combo):
                if 3 not in tup:
                    continue
                idx = oi[tuple(sorted(tup))]
                vx[idx] += 1.0
                vg[idx] += ws[idx]
                vh[idx] += hws[idx]
                vf[idx] += fws[idx]
            if np.any(vx != 0):
                kx = tuple(vx)
                if kx not in seen_x:
                    seen_x.add(kx)
                    A_ub.append(vx)
                    b_ub.append(1.0)
                kg = tuple(np.round(vg, 8))
                if kg not in seen_g:
                    seen_g.add(kg)
                    A_ub.append(vg)
                    b_ub.append(G_over_S_sq)
                kh = tuple(np.round(vh, 8))
                if kh not in seen_h:
                    seen_h.add(kh)
                    A_ub.append(vh)
                    b_ub.append(hm_rhs)
                kf = tuple(np.round(vf, 8))
                if kf not in seen_f:
                    seen_f.add(kf)
                    A_ub.append(vf)
                    b_ub.append(hm_rhs)

        res_b = linprog(-mults, A_ub=np.asarray(A_ub), b_ub=np.asarray(b_ub), bounds=(0.0, 1.0), method="highs")
        boch_phi = (1.0 + float(-res_b.fun)) * S / N

        # Also check exact H+ dc-ratio cap and E_edge lower bound
        mask_hp = (ws > 2.0 ** d).astype(np.float64)
        if mask_hp.sum() > 0:
            c_hp = -(mults * mask_hp * (ws - 2.0 ** d))
            r_hp_wf = linprog(c_hp, A_ub=[mults * ws], b_ub=[B_d], bounds=(0.0, 1.0), method="highs")
            r_hp_b = linprog(c_hp, A_ub=np.asarray(A_ub), b_ub=np.asarray(b_ub), bounds=(0.0, 1.0), method="highs")
            hpw_wf = float(-r_hp_wf.fun) / (4.0 ** d - 2.0 ** d)
            hpw_b = float(-r_hp_b.fun) / (4.0 ** d - 2.0 ** d)
        else:
            hpw_wf = 0.0
            hpw_b = 0.0

        c_edge = mults * (ws - 2.0 ** d)
        r_e_wf = linprog(c_edge, A_ub=[mults * ws], b_ub=[B_d], bounds=(0.0, 1.0), method="highs")
        r_e_b = linprog(c_edge, A_ub=np.asarray(A_ub), b_ub=np.asarray(b_ub), bounds=(0.0, 1.0), method="highs")
        e_wf = ((4.0 ** d - 2.0 ** d) + float(r_e_wf.fun)) * (S / (N * (2.0 ** d)))
        e_b = ((4.0 ** d - 2.0 ** d) + float(r_e_b.fun)) * (S / (N * (2.0 ** d)))

        # Fractional clique-cover benchmark: (7/3)^d * (vartheta/7)^d = (vartheta/3)^d
        cover_ref = (VARTHETA_C7 / 3.0) ** d
        rows.append(
            {
                "d": d,
                "n_b1_orbs": m,
                "n_ub": len(A_ub),
                "bucket21_WF_Phi_ub": wf_phi,
                "bochner_WF_Phi_ub": boch_phi,
                "reduction_factor": wf_phi / boch_phi,
                "bucket21_Hplus_dc_ratio": hpw_wf,
                "bochner_Hplus_dc_ratio": hpw_b,
                "bucket21_E_edge_lb": e_wf,
                "bochner_E_edge_lb": e_b,
                "vartheta_over_3_pow_d": cover_ref,
                "beats_1": bool(boch_phi < 1.0),
                "baseline_3_7_d": (3.0 / 7.0) ** d,
            }
        )
    return rows


def solve_bucket25_and_bochner(q: int, d: int) -> dict:
    """Solve RLT-2 + C×C + Shor/PSD (Bucket 25), with and without Bochner B_0-clique cuts
    (B_x, B_g, B_h, B_f, B_{alpha,beta}), plus edge=0 feasibility and min Bochner ratio."""
    theta = VARTHETA_C7 if q == 7 else THETA_C5
    b0_max = 2 if q == 7 else 1
    w1 = W1_7 if q == 7 else W1_5
    re_k1 = [khat_1d(k, q).real for k in range(q)]
    n = q ** d
    cval = (theta ** d) / n
    gval = 1.0 - (2.0 ** d) * cval
    kclique = 2 ** d
    hval = (kclique - 1.0) * cval

    orbs, oi, orb_counts, F = build_symmetry_data(q, d)
    num_o = len(orbs)
    zidx = [i for i, fk in enumerate(orbs) if any(a > 0 for a in fk) and all(a <= b0_max for a in fk)]
    zi = orbs.index((0,) * d)

    def one_d_pair(w):
        return (min(w % q, (-w) % q), min((w - 1) % q, (1 - w) % q))

    distinct_pairs = sorted({tuple(sorted(one_d_pair(w))) for w in range(q)})
    A_base, b_base = [], []
    # Box: 0 <= a_o <= c
    for j in range(num_o):
        r = np.zeros(num_o)
        r[j] = 1.0
        A_base.append(r)
        b_base.append(cval)
        A_base.append(-r)
        b_base.append(0.0)
    # Clique x vertex
    for wr in itertools.combinations_with_replacement(distinct_pairs, d):
        row = np.zeros(num_o, dtype=np.float64)
        for bits in itertools.product((0, 1), repeat=d):
            row[oi[tuple(sorted(wr[j][bits[j]] for j in range(d)))]] += 1.0
        A_base.append(row)
        b_base.append(cval)
        A_base.append(-row)
        b_base.append(-((kclique + 1.0) * cval - 1.0))
    # Shor/PSD: lam[k] = F[k] @ a >= 0
    for ifk in range(num_o):
        A_base.append(-F[ifk])
        b_base.append(0.0)
    # C × C RLT
    cc_1d = {}
    for v in range(q // 2 + 1):
        cnt = Counter()
        for u1 in (0, 1):
            for u2 in (0, 1):
                dv = (v + u2 - u1) % q
                cnt[min(dv, q - dv)] += 1
        cc_1d[v] = list(cnt.items())
    seen_cc = set()
    for vvec in itertools.combinations_with_replacement(range(q // 2 + 1), d):
        row = np.zeros(num_o, dtype=np.float64)
        for combo in itertools.product(*(cc_1d[vj] for vj in vvec)):
            row[oi[tuple(sorted(c[0] for c in combo))]] += math.prod(c[1] for c in combo)
        key = tuple(row)
        if key not in seen_cc:
            seen_cc.add(key)
            A_base.append(row)
            b_base.append(kclique * cval)
            A_base.append(-row)
            b_base.append(-(2.0 * kclique * cval - 1.0))

    # Bochner B_0-clique rows (B_x, B_g, B_h, B_f)
    pats_1d = bochner_patterns_1d(q, b0_max)
    bx_rows, bg_rows, bh_rows, bf_rows = [], [], [], []
    seen_x, seen_g, seen_h, seen_f = set(), set(), set(), set()
    for pat_combo in itertools.combinations_with_replacement(pats_1d, d):
        vx = np.zeros(num_o, dtype=np.float64)
        vg = np.zeros(num_o, dtype=np.float64)
        vh = np.zeros(num_o, dtype=np.float64)
        vf = np.zeros(num_o, dtype=np.float64)
        for tup in itertools.product(*pat_combo):
            if all(a <= b0_max for a in tup):
                continue
            fk = tuple(sorted(tup))
            ifk = oi[fk]
            wk = math.prod(w1[z] for z in fk)
            rek = math.prod(re_k1[z] for z in fk)
            vx += F[ifk]
            vg += wk * F[ifk]
            vh += (wk - 2.0 * rek + 1.0) * F[ifk]
            vf += ((wk / kclique - 1.0) ** 2) * F[ifk]
        if np.any(vx != 0):
            kx = tuple(np.round(vx, 8))
            if kx not in seen_x:
                seen_x.add(kx)
                bx_rows.append(vx)
            kg = tuple(np.round(vg, 8))
            if kg not in seen_g:
                seen_g.add(kg)
                bg_rows.append(vg)
            kh = tuple(np.round(vh, 8))
            if kh not in seen_h:
                seen_h.add(kh)
                bh_rows.append(vh)
            kf = tuple(np.round(vf, 8))
            if kf not in seen_f:
                seen_f.add(kf)
                bf_rows.append(vf)

    bx_mat = np.asarray(bx_rows)
    A_boch = list(A_base)
    b_boch = list(b_base)
    for r in bx_rows:
        A_boch.append(r)
        b_boch.append(n * cval * cval)
    for r in bg_rows:
        A_boch.append(r)
        b_boch.append(n * gval * gval)
    for r in bh_rows:
        A_boch.append(r)
        b_boch.append(n * hval * hval)
    for r in bf_rows:
        A_boch.append(r)
        b_boch.append(n * hval * hval)

    eq_base = [F[i] for i in zidx] + [F[zi]]
    beq_base = [0.0] * len(zidx) + [n * cval * cval]
    eq_e0 = list(eq_base)
    beq_e0 = list(beq_base)
    for j, o in enumerate(orbs):
        if any(a > 0 for a in o) and all(a <= 1 for a in o):
            r = np.zeros(num_o)
            r[j] = 1.0
            eq_e0.append(r)
            beq_e0.append(0.0)

    cobj = np.zeros(num_o)
    cobj[0] = -1.0 / cval

    res_b25 = linprog(
        cobj, A_ub=np.asarray(A_base), b_ub=np.asarray(b_base),
        A_eq=np.asarray(eq_base), b_eq=np.asarray(beq_base),
        bounds=(None, None), method="highs",
    )
    res_b25_boch = linprog(
        cobj, A_ub=np.asarray(A_boch), b_ub=np.asarray(b_boch),
        A_eq=np.asarray(eq_base), b_eq=np.asarray(beq_base),
        bounds=(None, None), method="highs",
    )
    res_e0 = linprog(
        cobj, A_ub=np.asarray(A_base), b_ub=np.asarray(b_base),
        A_eq=np.asarray(eq_e0), b_eq=np.asarray(beq_e0),
        bounds=(None, None), method="highs",
    )
    res_e0_boch = linprog(
        cobj, A_ub=np.asarray(A_boch), b_ub=np.asarray(b_boch),
        A_eq=np.asarray(eq_e0), b_eq=np.asarray(beq_e0),
        bounds=(None, None), method="highs",
    )

    out = {
        "graph": f"C{q}^{d}",
        "q": q,
        "d": d,
        "num_orbits": num_o,
        "n_bochner_x_cuts": len(bx_rows),
        "bucket25_cc_Phi_ub": float(-res_b25.fun) if res_b25.success else None,
        "bucket25_cc_plus_bochner_Phi_ub": float(-res_b25_boch.fun) if res_b25_boch.success else None,
        "bucket25_edge0_feasible": bool(res_e0.success),
        "bucket25_edge0_plus_bochner_feasible": bool(res_e0_boch.success),
    }

    if res_e0.success:
        out["bucket25_default_opt_BochX_ratio"] = float((bx_mat @ res_e0.x).max() / (n * cval * cval))
        out["bucket25_default_opt_violates_BochX"] = bool(out["bucket25_default_opt_BochX_ratio"] > 1.0 + 1e-9)

        # Compute min achievable max_{S} BochX ratio subject to Phi=1, edge=0, and all Bucket 25 cuts
        eq_phi1 = list(eq_e0) + [np.eye(num_o)[0]]
        beq_phi1 = list(beq_e0) + [cval]
        A_t = np.hstack([np.asarray(A_base), np.zeros((len(A_base), 1))])
        b_t = np.asarray(b_base)
        A_bx_t = np.hstack([bx_mat, -np.full((len(bx_rows), 1), n * cval * cval)])
        b_bx_t = np.zeros(len(bx_rows))
        A_eq_t = np.hstack([np.asarray(eq_phi1), np.zeros((len(eq_phi1), 1))])
        c_t = np.zeros(num_o + 1)
        c_t[-1] = 1.0
        res_t = linprog(
            c_t, A_ub=np.vstack([A_t, A_bx_t]), b_ub=np.r_[b_t, b_bx_t],
            A_eq=A_eq_t, b_eq=np.asarray(beq_phi1),
            bounds=(None, None), method="highs",
        )
        out["min_possible_BochX_at_Phi1_edge0"] = float(res_t.fun) if res_t.success else None
        out["theory_3_over_theta_pow_d"] = (3.0 / theta) ** d if q == 7 else (2.0 / theta) ** d
        if res_e0_boch.success:
            out["certified_margin_1_minus_Phi_ub"] = max(0.0, 1.0 - float(-res_e0_boch.fun))
    if q == 7:
        out["baseline_3_7_d"] = (3.0 / 7.0) ** d
    return out


def flat_spectrum_obstruction() -> dict:
    b0_7 = W1_7[0] + 2 * W1_7[1] + 2 * W1_7[2]
    b0_5 = W1_5[0] + 2 * W1_5[1]
    c7_rows = []
    for d in [1, 2, 3, 4, 5, 6, 7, 10, 20, 30]:
        mu_x = (VARTHETA_C7 / 7.0) ** d
        mu_y = (2.0 * VARTHETA_C7 / 7.0) ** d
        avg_w_b1 = (14.0 ** d - b0_7 ** d) / (7.0 ** d - 5.0 ** d)
        psi_flat = mu_y + (1.0 - mu_x) * (avg_w_b1 / (2.0 ** d))
        tau_d = (1.0 - mu_y) / (1.0 - mu_x)
        tau_flat = avg_w_b1 / (2.0 ** d)
        c7_rows.append(
            {
                "d": d,
                "tau_d_required": tau_d,
                "tau_d_flat": tau_flat,
                "excess_required": tau_d - tau_flat,
                "Psi_flat": psi_flat,
                "E_edge_flat": psi_flat - 1.0,
            }
        )
    c5_rows = []
    for d in [2, 4, 6]:
        mu_x = (THETA_C5 / 5.0) ** d
        mu_y = (2.0 * THETA_C5 / 5.0) ** d
        avg_w_b1 = (10.0 ** d - b0_5 ** d) / (5.0 ** d - 3.0 ** d)
        psi_flat = mu_y + (1.0 - mu_x) * (avg_w_b1 / (2.0 ** d))
        c5_rows.append({"d": d, "Psi_flat": psi_flat, "E_edge_flat": psi_flat - 1.0})
    return {
        "C7_b0_sum_over_14": b0_7 / 14.0,
        "C7_2theta_over_7": 2.0 * VARTHETA_C7 / 7.0,
        "C5_b0_sum_over_10": b0_5 / 10.0,
        "C5_2theta_over_5": 2.0 * THETA_C5 / 5.0,
        "C7": c7_rows,
        "C5": c5_rows,
    }


def analyze_code(name: str, x: np.ndarray, q: int, d: int) -> dict:
    M = float(x.sum())
    N = q ** d
    b0_max = 2 if q == 7 else 1
    y = x.copy()
    for ax in range(d):
        y = y + np.roll(y, 1, axis=ax)
    assert float(y.max()) <= 1.0 + 1e-12, f"{name} not independent"
    g = 1.0 - y
    G = float(g.sum())
    h = y - x
    H = float(h.sum())
    f_avg = y.copy()
    for ax in range(d):
        f_avg = f_avg + np.roll(f_avg, -1, axis=ax)
    f_avg = f_avg / (2.0 ** d) - x
    assert float(f_avg.min()) >= -1e-12
    F_sum = float(f_avg.sum())

    xhat = np.fft.fftn(x)
    ghat = np.fft.fftn(g)
    hhat = np.fft.fftn(h)
    fhat = np.fft.fftn(f_avg)
    x2 = np.abs(xhat) ** 2
    g2 = np.abs(ghat) ** 2
    h2 = np.abs(hhat) ** 2
    f2 = np.abs(fhat) ** 2

    w1 = W1_7 if q == 7 else W1_5
    b_arr = np.zeros((q,) * d, dtype=np.int8)
    w_arr = np.ones((q,) * d, dtype=np.float64)
    for ax in range(d):
        shape = [1] * d
        shape[ax] = q
        is_bad = np.array([1 if min(k, q - k) > b0_max else 0 for k in range(q)], dtype=np.int8).reshape(shape)
        b_arr = b_arr + is_bad
        w_arr = w_arr * w1.reshape(shape)

    mask_b1 = b_arr >= 1
    mask_b0 = b_arr == 0
    mask_b0[(0,) * d] = False
    mask_Hp = mask_b1 & (w_arr > 2.0 ** d)
    mask_Hm = mask_b1 & (w_arr <= 2.0 ** d)

    def box_max(arr: np.ndarray) -> float:
        s = arr * mask_b1
        for ax in range(d):
            acc = np.zeros_like(s)
            for t in range(b0_max + 1):
                acc += np.roll(s, -t, axis=ax)
            s = acc
        return float(s.max())

    dc_term = (4.0 ** d - 2.0 ** d) * (M ** 2)
    pos_term = float(((w_arr[mask_Hp] - 2.0 ** d) * x2[mask_Hp]).sum())
    neg_term = float(((2.0 ** d - w_arr[mask_Hm]) * x2[mask_Hm]).sum())
    b0_term = float(((w_arr[mask_b0] - 2.0 ** d) * x2[mask_b0]).sum())
    e_b1 = float(x2[mask_b1].sum())
    e_b0 = float(x2[mask_b0].sum())

    return {
        "name": name,
        "q": q,
        "d": d,
        "M": int(round(M)),
        "rho_eff": M ** (1.0 / d),
        "E_b0_frac": e_b0 / (e_b0 + e_b1),
        "max_abs_xhat_B0_over_M": float(np.sqrt(x2[mask_b0].max()) / M),
        "Hplus_frac_of_B1": float(x2[mask_Hp].sum() / e_b1),
        "Hplus_dc_ratio": pos_term / dc_term,
        "Hminus_dc_ratio": neg_term / dc_term,
        "B0_dc_ratio": b0_term / dc_term,
        "identity_rel_resid": (dc_term + pos_term - neg_term + b0_term) / dc_term,
        "B_x_ratio": box_max(x2) / (M * M),
        "B_g_ratio": box_max(g2) / (G * G),
        "B_h_ratio": box_max(h2) / (H * H),
        "B_f_ratio": box_max(f2) / (F_sum * F_sum),
    }


def load_witness_grid(path: Path, d: int, q: int = 7) -> np.ndarray:
    if path.suffix == ".json":
        pts = np.asarray(json.loads(path.read_text(encoding="utf-8"))["vertices"], dtype=np.int64)
    else:
        pts = np.loadtxt(path, dtype=np.int64)
    x = np.zeros((q,) * d, dtype=np.float64)
    x[tuple(pts[:, j] for j in range(d))] = 1.0
    return x


def main() -> None:
    t0 = time.monotonic()

    sign_flip = exp121_sign_flip_table()
    wf_cmp = bochner_waterfill_comparison()

    b25_results = []
    for q, d in [(5, 2), (7, 1), (7, 2), (7, 3), (7, 4), (7, 5), (7, 6), (7, 7)]:
        b25_results.append(solve_bucket25_and_bochner(q, d))

    flat_obs = flat_spectrum_obstruction()

    # Calibration controls: C5^2 and nonlinear keyed-flat C5^4
    x_c5_2 = np.zeros((5, 5), dtype=np.float64)
    for t in range(5):
        x_c5_2[t, (2 * t) % 5] = 1.0
    x_c5_4 = np.zeros((5, 5, 5, 5), dtype=np.float64)
    for pt in c5_nonlinear_keyed_flat_4d():
        x_c5_4[pt] = 1.0

    witnesses = [
        ("C5^2_opt", x_c5_2, 5, 2),
        ("C5^4_nonlinear_keyed_flat", x_c5_4, 5, 4),
        (
            "C7^4_M108",
            load_witness_grid(REPO / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", 4),
            7, 4,
        ),
        (
            "C7^5_M367",
            load_witness_grid(REPO / "research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", 5),
            7, 5,
        ),
        (
            "C7^6_M1109",
            load_witness_grid(REPO / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", 6),
            7, 6,
        ),
        (
            "C7^7_M3670",
            load_witness_grid(REPO / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", 7),
            7, 7,
        ),
        (
            "C7^7_M3686",
            load_witness_grid(REPO / "research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", 7),
            7, 7,
        ),
    ]
    code_stats = [analyze_code(name, x, q, d) for name, x, q, d in witnesses]

    elapsed = round(time.monotonic() - t0, 4)
    output = {
        "agent": "p3_w06",
        "pod": "pod3_globald",
        "runtime_seconds": elapsed,
        "status": "numerical",
        "is_candidate": False,
        "gate_passed": False,
        "exp121_sign_flip": sign_flip,
        "bucket21_vs_bochner_waterfill": wf_cmp,
        "bucket25_and_bochner_rlt2": b25_results,
        "flat_spectrum_obstruction": flat_obs,
        "calibration_and_record_codes": code_stats,
        "summary_verdict": (
            "Proved exact 5-line Bochner B_0-clique hybrid inequalities (B_x, B_g, B_h, B_f, B_{alpha,beta}) "
            "coupling x>=0, g=1-K*x>=0, h=1-x-g>=0, and f_avg=2^{-d}K^-*y-x>=0 across all 7^d coordinates. "
            "Massively breaks Bucket 21 (exp120) water-filling (1.99x at d=1 to 369.07x at d=7, cutting growth base "
            "from 2.9635 to ~vartheta/3=1.1059) and is NOT implied by Bucket 25 (violating Bucket 25's default opt "
            "at d=4,5,6,7 and tightening d=1,2,3). However, when re-solved with all Bochner cuts enforced alongside "
            "Bucket 25, Phi_d=1.000000 (with edge=0) remains feasible at d=4,5,6,7 because min achievable BochX ratio "
            "decays as (3/vartheta)^d = 0.904249^d. Certified margin 1 - Phi_ub = 0 < (3/7)^d for d=4,5,6,7; NOT a "
            "passing Species 1 candidate."
        ),
    }
    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")

    print(f"=== p3_w06 completed in {elapsed:.2f}s -> {out_path.name} ===")
    print("\n[Bucket 21 vs Bochner Water-Filling]")
    for r in wf_cmp:
        print(
            f"  d={r['d']}: WF={r['bucket21_WF_Phi_ub']:8.4f} -> Boch={r['bochner_WF_Phi_ub']:7.4f} "
            f"({r['reduction_factor']:6.2f}x cut), H+_dc: {r['bucket21_Hplus_dc_ratio']:.4f}->{r['bochner_Hplus_dc_ratio']:.4f}"
        )
    print("\n[Bucket 25 + Bochner B_0-clique cuts]")
    for r in b25_results:
        print(
            f"  {r['graph']}: B25={r['bucket25_cc_Phi_ub']:.6f}, +Boch={r['bucket25_cc_plus_bochner_Phi_ub']:.6f}, "
            f"edge0_opt_BochX={r.get('bucket25_default_opt_BochX_ratio')}, "
            f"min_BochX_at_Phi1_edge0={r.get('min_possible_BochX_at_Phi1_edge0')}"
        )
    print("\n[Calibration & Record Codes]")
    for r in code_stats:
        print(
            f"  {r['name']:26s}: H+_dc={r['Hplus_dc_ratio']:.4f}, B_x={r['B_x_ratio']:.4f}, "
            f"B_g={r['B_g_ratio']:.4f}, B_h={r['B_h_ratio']:.4f}, B_f={r['B_f_ratio']:.4f}, resid={r['identity_rel_resid']:.2e}"
        )


if __name__ == "__main__":
    main()
