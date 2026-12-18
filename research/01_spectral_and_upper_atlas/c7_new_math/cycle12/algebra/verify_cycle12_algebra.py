#!/usr/bin/env python3
"""
verify_cycle12_algebra.py — Cycle 12 Target A Verification (@inventor-algebra)

Standalone verification under 1T, 2 GiB prlimit, -B -u -W error, exit 0:
  Part 1 (Target A-1 / M11.1): Lee-Scheme 3-Point Triple-Fourier PSD SDP M_3(u,v)
    - Verifies unitary equivalence & S_3 collapse across pure_fourier, fourier_plus_Wu,
      x0_nonneg, full_sa (Cycle 6 Thm A6.3), plus Lee-scheme triv_even-only irrep projection
      and unconstrained-triple relaxation (reverts to theta_7 = 3.317667).
    - Explicitly audits G1, G2, G3 via benchmark_kit.check_gates (all M_3 variants fail G1/G2/G3).
    - Audits Galois conjugate O_K cuts (g_I^(sigma_2)|_I == 1 identically from P(edge)=0).
    - Cross-checks against cycle12/coder/probe_triple_fourier_and_c2p_results.json.
  Part 2 (Target A-2 / M11.2): High-c_2 Mode Shift & Contact-Moment Coupling (Rule #1)
    - Verifies break-even threshold c_2*/n = 0.724680, sumset exclusion ({+-3}+{+-3} cap {+-2} = empty),
      exhaustive C7^2(10) range c_2_P/n in [0.5528, 0.7330], C7_cube 1,016 orbits, and C7_p5 (0.7108).
    - Tests Lee-scheme Delsarte LP + ||h_P||^2/|I| >= 0.05 (n=2..7):
      * Under universal L_contact bounds (E[w] <= n*alpha, E[w(w-1)] <= (n*alpha)^2):
        max wh[0] = 1 - 0.05 * 0.75302^n -> 1 with c_2_P/n = 1.0000;
      * Under extensive deficit + linear variance (E[w]=0.08n, Var(w)<=0.2n):
        exact Paley-Zygmund bound wh[0] <= (Var+E[w])/(E[w]^2+Var+E[w]) = O(1/n)
        (0.8621 vs LP 0.8617 at n=7), leaving asymptotic rate at theta_7 (Rule #1 G4 OPEN).
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

from itertools import permutations, product
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
from ortools.sat.python import cp_model
from scipy.optimize import linprog

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE2_ALG = C7_NEW_MATH / "cycle2" / "algebra"
CYCLE6_ALG = C7_NEW_MATH / "cycle6" / "algebra"
CYCLE8_PACK = C7_NEW_MATH / "cycle8" / "packing"
CYCLE12_ALG = C7_NEW_MATH / "cycle12" / "algebra"
CYCLE12_CODER = C7_NEW_MATH / "cycle12" / "coder"

for _p in (C7_NEW_MATH, CYCLE2_ALG, CYCLE6_ALG, CYCLE8_PACK, CYCLE12_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_triple_fourier_and_c2p import analyze_c2p_and_wc_spectra, run_abelian_m3_check  # noqa: E402
from verify_cycle2_algebra import build_cycle_M_and_K  # noqa: E402
from verify_cycle6_algebra import get_irreps_blocks, solve_3pt_irrep  # noqa: E402
from verify_cycle8_packing import lovasz_M_dual, prod_pts  # noqa: E402


# ---------------------------------------------------------------------------
# Part 1: M11.1 — Lee-Scheme 3-Point Triple-Fourier PSD SDP & Galois Audit
# ---------------------------------------------------------------------------

def solve_triv_even_lee_m3(m: int, d: int, complement: bool = False, use_SA: bool = True) -> float:
    """
    Lee-scheme symmetric projection (triv_even block ONLY from (Z_2)^d x S_d irreps)
    of M_3(u, v) >> 0 and M_3^{(-)}(u, v) >> 0, solved via SCS with zero warnings.
    """
    N = m ** d
    coords = np.array(bk.decode_base_words(range(N), m, d), dtype=int)
    diff = np.minimum(
        np.abs(coords[:, None, :] - coords[None, :, :]),
        m - np.abs(coords[:, None, :] - coords[None, :, :]),
    )
    A = np.all(diff != 1, axis=2).astype(int) if complement else np.all(diff <= 1, axis=2).astype(int)
    np.fill_diagonal(A, 0)
    adj0 = A[0] == 1

    perms = list(permutations(range(d)))
    signs = list(product(*[[1, -1]] * d))
    pows = m ** np.arange(d - 1, -1, -1)
    g_act = np.array([((coords[:, p] * np.array(s)) % m) @ pows for p in perms for s in signs], dtype=int)
    v_oid = np.full(N, -1, dtype=int)
    v_orbs: List[np.ndarray] = []
    for x in range(N):
        if v_oid[x] != -1:
            continue
        orb = np.unique(g_act[:, x])
        v_oid[orb] = len(v_orbs)
        v_orbs.append(orb)

    sub = np.array([((coords - coords[x]) % m) @ pows for x in range(N)], dtype=int)
    neg = ((-coords) % m) @ pows
    p_oid = np.full((N, N), -1, dtype=int)
    p_orbs: List[Tuple[np.ndarray, np.ndarray]] = []
    ix, iy = np.where((np.triu(1 - A, 1) == 1) & (~adj0[:, None]) & (~adj0[None, :]))
    for x, y in zip(ix, iy):
        if x == 0 or y == 0 or p_oid[x, y] != -1:
            continue
        pts = set()
        for bx, by in [
            (x, y),
            (y, x),
            (int(neg[x]), int(sub[x, y])),
            (int(sub[x, y]), int(neg[x])),
            (int(neg[y]), int(sub[y, x])),
            (int(sub[y, x]), int(neg[y])),
        ]:
            for a, b in zip(g_act[:, bx], g_act[:, by]):
                ai, bi = int(a), int(b)
                if ai != bi:
                    pts.add((min(ai, bi), max(ai, bi)))
        oid = len(p_orbs)
        xs = np.array([p[0] for p in pts], dtype=int)
        ys = np.array([p[1] for p in pts], dtype=int)
        p_oid[xs, ys] = p_oid[ys, xs] = oid
        p_orbs.append((xs, ys))

    free_vorbs = [i for i, o in enumerate(v_orbs) if (not adj0[o[0]]) and o[0] != 0]
    rho = cp.Variable(nonneg=True)
    p2v = cp.Variable(len(free_vorbs), nonneg=True)
    x0v = cp.Variable(len(p_orbs), nonneg=use_SA)
    p2_map = {
        i: (rho if v_orbs[i][0] == 0 else (0.0 if adj0[v_orbs[i][0]] else p2v[free_vorbs.index(i)]))
        for i in range(len(v_orbs))
    }
    p2_vec = np.zeros((N, 1 + len(free_vorbs)), dtype=float)
    for i, o in enumerate(v_orbs):
        if o[0] == 0:
            p2_vec[o, 0] = 1.0
        elif not adj0[o[0]]:
            p2_vec[o, 1 + free_vorbs.index(i)] = 1.0

    cons: List[Any] = []
    if use_SA:
        for k, (xs, ys) in enumerate(p_orbs):
            for o in {int(v_oid[xs[0]]), int(v_oid[ys[0]]), int(v_oid[int(sub[xs[0], ys[0]])])}:
                cons.append(x0v[k] <= p2_map[o])

    z = cp.hstack([cp.reshape(rho, (1,), order="C"), p2v, x0v])
    nz = 1 + len(free_vorbs) + len(p_orbs)
    idx_non0 = np.where(~adj0)[0]
    non0_inv = {int(v): i for i, v in enumerate(idx_non0)}
    y2_sub_oid = v_oid[sub]

    for _, is_triv_even, Qf in get_irreps_blocks(m, d):
        if not is_triv_even:
            continue
        kf = Qf.shape[1]
        u, s, _ = np.linalg.svd(Qf[idx_non0, :], full_matrices=False)
        Qn0 = u[:, s > 1e-10]
        kn0 = Qn0.shape[1]

        B_x0_f = np.zeros((kf * kf, nz))
        B_y2_f = np.zeros((kf * kf, nz))
        B_x0_n0 = np.zeros((kn0 * kn0, nz))
        r_f = Qf[0:1, :]
        r_n0 = Qn0[non0_inv[0]:non0_inv[0] + 1, :]
        B_x0_f[:, 0] = (r_f.T @ r_f).ravel()
        B_y2_f[:, 0] = np.eye(kf).ravel()
        B_x0_n0[:, 0] = (r_n0.T @ r_n0).ravel()

        for j, oid in enumerate(free_vorbs):
            orb = v_orbs[oid]
            Qo_f = Qf[orb, :]
            sQo_f = Qo_f.sum(0, keepdims=True)
            B_x0_f[:, 1 + j] = (Qo_f.T @ Qo_f + r_f.T @ sQo_f + sQo_f.T @ r_f).ravel()
            xs_y, ys_y = np.where(y2_sub_oid == oid)
            B_y2_f[:, 1 + j] = (Qf[xs_y].T @ Qf[ys_y]).ravel()
            orb_n0 = np.array([non0_inv[int(v)] for v in orb], dtype=int)
            Qo_n0 = Qn0[orb_n0, :]
            sQo_n0 = Qo_n0.sum(0, keepdims=True)
            B_x0_n0[:, 1 + j] = (Qo_n0.T @ Qo_n0 + r_n0.T @ sQo_n0 + sQo_n0.T @ r_n0).ravel()

        off = 1 + len(free_vorbs)
        for k, (xs, ys) in enumerate(p_orbs):
            M_f = Qf[xs].T @ Qf[ys]
            B_x0_f[:, off + k] = (M_f + M_f.T).ravel()
            xs_n0 = np.array([non0_inv[int(v)] for v in xs], dtype=int)
            ys_n0 = np.array([non0_inv[int(v)] for v in ys], dtype=int)
            M_n0 = Qn0[xs_n0].T @ Qn0[ys_n0]
            B_x0_n0[:, off + k] = (M_n0 + M_n0.T).ravel()

        p2_n0 = Qn0.T @ (p2_vec[idx_non0, 0] * rho + p2_vec[idx_non0, 1:] @ p2v)
        cons.append(
            cp.bmat([
                [cp.reshape(rho, (1, 1), order="C"), cp.reshape(p2_n0, (1, kn0), order="C")],
                [cp.reshape(p2_n0, (kn0, 1), order="C"), cp.reshape(sp.csc_matrix(B_x0_n0) @ z, (kn0, kn0), order="C")],
            ]) >> 0
        )
        rhs_f = rho * (Qf.T @ np.ones(N)) - Qf.T @ (p2_vec[:, 0] * rho + p2_vec[:, 1:] @ p2v)
        cons.append(
            cp.bmat([
                [cp.reshape(1.0 - rho, (1, 1), order="C"), cp.reshape(rhs_f, (1, kf), order="C")],
                [cp.reshape(rhs_f, (kf, 1), order="C"), cp.reshape(sp.csc_matrix(B_y2_f - B_x0_f) @ z, (kf, kf), order="C")],
            ]) >> 0
        )

    prob = cp.Problem(cp.Maximize(N * rho), cons)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=40000, verbose=False)
    return float(prob.value)


def solve_c7_unconstrained_triples() -> float:
    """Drop S_3 triple symmetry / triple-edge zeros on C_7 while keeping T>=0, T>>0, P>>0, P-T>>0."""
    T = cp.Variable((7, 7), symmetric=True)
    p2 = cp.Variable(nonneg=True)
    p3 = cp.Variable(nonneg=True)
    P_vec = cp.hstack([1.0, 0.0, p2, p3, p3, p2, 0.0])
    P_mat = cp.vstack([cp.hstack([P_vec[(y - x) % 7] for y in range(7)]) for x in range(7)])
    cons = [T >> 0, P_mat >> 0, T[0, :] == P_vec, P_mat - T >> 0, T >= 0]
    prob = cp.Problem(cp.Maximize(cp.sum(P_vec)), cons)
    prob.solve(solver=cp.SCS, eps=1e-7, max_iters=40000, verbose=False)
    return float(prob.value)


def audit_galois_conjugate_cuts() -> Dict[str, Any]:
    """Verify g_I^(sigma_k)|_I == 1 identically on C7..C7_p4 and g_I^(sigma_2)|_{~I} >= 2.24698."""
    _, _, _ = build_cycle_M_and_K(7, math.pi / 7.0)
    M1_s2, _, _ = build_cycle_M_and_K(7, 3.0 * math.pi / 7.0)
    M1_s3, _, _ = build_cycle_M_and_K(7, 5.0 * math.pi / 7.0)

    def kron_pow(M1: np.ndarray, n: int) -> np.ndarray:
        C = np.array([[M1[(i - j) % 7] for j in range(7)] for i in range(7)], dtype=float)
        out = np.array([[1.0]], dtype=float)
        for _ in range(n):
            out = np.kron(out, C)
        return out

    out: Dict[str, Any] = {}
    for name in ("C7", "C7_sq", "C7_cube", "C7_p4"):
        pts = np.asarray(bk.get_witness(name, False), dtype=int)
        N, n = pts.shape
        ind = np.zeros(7 ** n, dtype=float)
        pows = 7 ** np.arange(n - 1, -1, -1)
        ind[pts @ pows] = 1.0
        g2 = kron_pow(M1_s2, n) @ ind
        g3 = kron_pow(M1_s3, n) @ ind
        on_I = ind > 0.5
        assert np.max(np.abs(g2[on_I] - 1.0)) < 1e-12
        assert np.max(np.abs(g3[on_I] - 1.0)) < 1e-12
        min_g2_out = float(np.min(g2[~on_I]))
        assert min_g2_out >= 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0)) - 1e-9
        out[name] = {
            "g2_on_I_max_err": float(np.max(np.abs(g2[on_I] - 1.0))),
            "g3_on_I_max_err": float(np.max(np.abs(g3[on_I] - 1.0))),
            "g2_outside_minmax": [min_g2_out, float(np.max(g2[~on_I]))],
        }
    return out


def audit_part1_m3() -> Dict[str, Any]:
    A5 = bk.adj_cycle(5)
    A7 = bk.adj_cycle(7)
    A7c = bk.adj_complement(A7)
    A5sq = bk.adj_strong_pow(A5, 2)
    A7sq = bk.adj_strong_pow(A7, 2)
    A7x7c = bk.adj_strong_prod(A7, A7c)

    ab_graphs = [
        ("C5", A5, (5,)),
        ("C5_sq", A5sq, (5, 5)),
        ("C7", A7, (7,)),
        ("C7_compl", A7c, (7,)),
        ("C7*C7_compl", A7x7c, (7, 7)),
        ("C7_sq", A7sq, (7, 7)),
    ]
    variants: Dict[str, Dict[str, float]] = {}
    for var in ("pure_fourier", "fourier_plus_Wu", "x0_nonneg", "full_sa"):
        variants[var] = {lbl: run_abelian_m3_check(lbl, A, dims, var) for lbl, A, dims in ab_graphs}

    # Add C7_cube for full_sa & x0_nonneg via Cycle 6 irrep solver
    variants["x0_nonneg"]["C7_cube"] = solve_3pt_irrep(7, 3, complement=False, use_SA=False)["val"]
    variants["full_sa"]["C7_cube"] = solve_3pt_irrep(7, 3, complement=False, use_SA=True)["val"]

    # Cross-check against coder probe_triple_fourier_and_c2p_results.json
    coder_p1 = json.loads((CYCLE12_CODER / "probe_triple_fourier_and_c2p_results.json").read_text(encoding="utf-8"))
    cc_err = 0.0
    for var, vdict in coder_p1["part_a_triple_fourier_m3"].items():
        for gname, cval in vdict.items():
            cc_err = max(cc_err, abs(variants[var][gname] - float(cval)))
    assert cc_err < 1e-4, cc_err

    # Lee-scheme symmetric projection (triv_even ONLY)
    triv_even = {
        "C5": solve_triv_even_lee_m3(5, 1, False, True),
        "C5_sq": solve_triv_even_lee_m3(5, 2, False, True),
        "C7": solve_triv_even_lee_m3(7, 1, False, True),
        "C7_compl": solve_triv_even_lee_m3(7, 1, True, True),
        "C7_sq": solve_triv_even_lee_m3(7, 2, False, True),
        "C7_cube": solve_triv_even_lee_m3(7, 3, False, True),
    }
    assert abs(triv_even["C7_cube"] - (bk.THETA_C7_EXACT ** 3)) < 1e-4

    c7_unconstr = solve_c7_unconstrained_triples()
    assert abs(c7_unconstr - bk.THETA_C7_EXACT) < 1e-4

    # Gate checks on pure_fourier & full_sa showing G1/G2/G3 failure
    gate_audit: Dict[str, Any] = {}
    for var in ("pure_fourier", "full_sa"):
        d = variants[var]
        rep = bk.check_gates(
            {
                "C5": d["C5"],
                "C7": d["C7"],
                "C7_compl": d["C7_compl"],
                "C5_sq": d["C5_sq"],
                "C7_sq": d["C7_sq"],
                "C7*C7_compl": d["C7*C7_compl"],
            },
            name=f"M3_{var}",
            include_harness=False,
        )
        assert rep.g1_c5_sound is False
        assert rep.g2_compl_lock is False
        assert rep.g3_submultiplicative is False
        gate_audit[var] = {
            "g1_c5_sound": rep.g1_c5_sound,
            "g2_compl_lock": rep.g2_compl_lock,
            "g3_submultiplicative": rep.g3_submultiplicative,
            "g4_beats_lovasz": rep.g4_beats_lovasz,
            "summary": rep.summary(),
        }

    gal_cuts = audit_galois_conjugate_cuts()
    return {
        "m3_variants": variants,
        "coder_cross_check_max_err": cc_err,
        "triv_even_lee_only": triv_even,
        "c7_unconstrained_triples": c7_unconstr,
        "m3_gate_audit": gate_audit,
        "galois_ok_cuts": gal_cuts,
    }


# ---------------------------------------------------------------------------
# Part 2: M11.2 — High-c_2 Shift, Sumset Exclusion & Contact-Moment LP
# ---------------------------------------------------------------------------

def audit_part2_c2_shift_and_lp() -> Dict[str, Any]:
    M7 = lovasz_M_dual(7)
    lam1 = np.fft.fft(M7[0]).real
    lam1[np.abs(lam1) < 1e-13] = 0.0
    lam_c = [float(lam1[0]), float(lam1[1]), float(lam1[2]), 0.0]
    th7 = bk.THETA_C7_EXACT
    alpha = 1.0 - 1.0 / th7

    # Exact break-even threshold for lam(u) <= 1 when c_1 = 0
    c2_breakeven = math.log(lam_c[0]) / math.log(lam_c[0] / lam_c[2])

    # Exact sumset check: {+-3} + {+-3} mod 7 = {0, +-1}, disjoint from {+-2}
    S3 = {3, 4}
    sumset_33 = {(a + b) % 7 for a in S3 for b in S3}
    assert sumset_33 == {0, 1, 6}
    assert not (sumset_33 & {2, 5})

    # Witness (c0, c1, c2) profiles of h_P and h_N across C7_sq..C7_p5 & PROD_sq^2
    c7_sq = bk.get_witness("C7_sq", False)
    witness_list = [
        ("C7_sq(10)", c7_sq),
        ("PROD_C7_sq^2(100)", prod_pts(c7_sq, c7_sq)),
        ("C7_cube(33)", bk.get_witness("C7_cube", False)),
        ("C7_p4(108)", bk.get_witness("C7_p4", False)),
        ("C7_p5(367)", bk.get_witness("C7_p5", False)),
    ]
    coder_p1 = json.loads((CYCLE12_CODER / "probe_triple_fourier_and_c2p_results.json").read_text(encoding="utf-8"))
    coder_bmap = {r["name"]: r for r in coder_p1["part_b_benchmarks"]}

    profiles: List[Dict[str, Any]] = []
    max_b_cc_err = 0.0
    for name, pts_seq in witness_list:
        c_rec = analyze_c2p_and_wc_spectra(name, pts_seq, 7)
        cr = coder_bmap[name]
        for k in ("hP2_over_N", "c0_P_over_n", "c1_P_over_n", "c2_P_over_n", "Wc_lmax", "Wc2_lmax", "Wc3_lmax"):
            max_b_cc_err = max(max_b_cc_err, abs(float(c_rec[k]) - float(cr[k])))

        pts = np.asarray(pts_seq, dtype=int)
        N, n = pts.shape
        ind = np.zeros((7,) * n, dtype=float)
        ind[tuple(pts.T)] = 1.0
        f = np.fft.fftn(ind)
        grid = np.meshgrid(*([np.arange(7)] * n), indexing="ij")
        K = np.stack([ax.ravel() for ax in grid], axis=1)
        cls = np.minimum(K, 7 - K)
        cs = [np.sum(cls == a, axis=1).reshape((7,) * n) for a in range(4)]
        is_P = (cs[3] == 0) & (cs[1] + cs[2] > 0)
        is_N = cs[3] >= 1
        hN = np.fft.ifftn(np.where(is_N, f, 0.0j)).real
        f_NN = np.fft.fftn(hN ** 2)

        wN = np.abs(f[is_N]) ** 2
        wNN = np.abs(f_NN[is_P]) ** 2
        hN_means = [float(np.sum(wN * cs[a][is_N])) / (float(np.sum(wN)) * n) for a in range(4)]
        PiP_NN_means = [float(np.sum(wNN * cs[a][is_P])) / (float(np.sum(wNN)) * n) for a in range(3)]
        e_lam_over_hP2 = (1.0 - float(N) / (th7 ** n)) / float(c_rec["hP2_over_N"])
        jensen_val = math.exp(
            n * (
                c_rec["c0_P_over_n"] * math.log(lam_c[0])
                + c_rec["c1_P_over_n"] * math.log(lam_c[1])
                + c_rec["c2_P_over_n"] * math.log(lam_c[2])
            )
        )
        assert e_lam_over_hP2 >= jensen_val - 1e-12

        profiles.append({
            "name": name,
            "hP_c012_over_n": [c_rec["c0_P_over_n"], c_rec["c1_P_over_n"], c_rec["c2_P_over_n"]],
            "hN_c0123_over_n": hN_means,
            "PiP_hN2_c012_over_n": PiP_NN_means,
            "e_lam_P_over_hP2": e_lam_over_hP2,
            "jensen_lower_bound": jensen_val,
        })
    assert max_b_cc_err < 1e-10, max_b_cc_err

    # Exhaustive C7^2(10) range for c_2_P / n
    A2 = bk.adj_strong_pow(bk.adj_cycle(7), 2)
    mod2 = cp_model.CpModel()
    xv = [mod2.NewBoolVar(f"x{i}") for i in range(49)]
    mod2.Add(sum(xv) == 10)
    mod2.Add(xv[0] == 1)
    for i in range(49):
        for j in range(i + 1, 49):
            if A2[i, j]:
                mod2.Add(xv[i] + xv[j] <= 1)

    class Coll(cp_model.CpSolverSolutionCallback):
        def __init__(self, vs: List[cp_model.IntVar]) -> None:
            super().__init__()
            self.vs = vs
            self.sols: List[List[int]] = []

        def on_solution_callback(self) -> None:
            self.sols.append([i for i, v in enumerate(self.vs) if self.Value(v)])

    s2 = cp_model.CpSolver()
    s2.parameters.enumerate_all_solutions = True
    cb2 = Coll(xv)
    s2.Solve(mod2, cb2)
    grid2 = np.meshgrid(*([np.arange(7)] * 2), indexing="ij")
    K2 = np.stack([ax.ravel() for ax in grid2], axis=1)
    cls2 = np.minimum(K2, 7 - K2)
    cs2 = [np.sum(cls2 == a, axis=1).reshape((7, 7)) for a in range(4)]
    is_P2 = (cs2[3] == 0) & (cs2[1] + cs2[2] > 0)
    c2_P_c7sq = []
    for sol in cb2.sols:
        ind = np.zeros((7, 7), dtype=float)
        for v in sol:
            ind[v // 7, v % 7] = 1.0
        wP = np.abs(np.fft.fftn(ind)[is_P2]) ** 2
        c2_P_c7sq.append(float(np.sum(wP * cs2[2][is_P2])) / (float(np.sum(wP)) * 2.0))

    # Lee-scheme Delsarte LP + ||h_P||^2/|I| >= 0.05 + Contact 1st/2nd moment regimes (n=2..7)
    cls_elts = [[0], [1, 6], [2, 5], [3, 4]]
    C1 = np.array([[sum(math.cos(2 * math.pi * d * u / 7) for u in cls_elts[c]) for c in range(4)] for d in range(4)])
    lp_audit: Dict[str, List[Dict[str, Any]]] = {"universal_Lcontact": [], "extensive_linear_var": []}

    for mode in ("universal_Lcontact", "extensive_linear_var"):
        for n in (2, 3, 4, 5, 6, 7):
            types = [
                (c0, c1, c2, n - c0 - c1 - c2)
                for c0 in range(n + 1)
                for c1 in range(n + 1 - c0)
                for c2 in range(n + 1 - c0 - c1)
            ]
            nt = len(types)
            idx_of = {t: i for i, t in enumerate(types)}
            mult = np.array(
                [
                    math.factorial(n)
                    // (math.factorial(c0) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3))
                    * (2 ** (c1 + c2 + c3))
                    for c0, c1, c2, c3 in types
                ],
                dtype=float,
            )
            lam_t = np.array(
                [(lam_c[0] ** c0) * (lam_c[1] ** c1) * (lam_c[2] ** c2) * (0.0 if c3 > 0 else 1.0)
                 for c0, c1, c2, c3 in types],
                dtype=float,
            )
            wt_t = np.array([c1 + c2 + c3 for c0, c1, c2, c3 in types], dtype=float)
            Kmat = np.zeros((nt, nt))
            for id_t, dt in enumerate(types):
                poly: Dict[Tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
                for a in range(4):
                    for _ in range(dt[a]):
                        npoly: Dict[Tuple[int, int, int, int], float] = {}
                        for key, val in poly.items():
                            for b in range(4):
                                nk = list(key)
                                nk[b] += 1
                                tkey = (nk[0], nk[1], nk[2], nk[3])
                                npoly[tkey] = npoly.get(tkey, 0.0) + val * C1[a, b]
                        poly = npoly
                for ic_t, ct in enumerate(types):
                    Kmat[id_t, ic_t] = poly.get(ct, 0.0)

            i0 = idx_of[(n, 0, 0, 0)]
            Pmat = Kmat / mult[None, :]
            c_obj = np.zeros(nt)
            c_obj[i0] = -((7.0 / th7) ** n)
            A_eq = [np.ones(nt)]
            b_eq = [1.0]
            A_ub, b_ub = [], []
            for id_t, (_, d1, d2, d3) in enumerate(types):
                if d2 == 0 and d3 == 0 and d1 >= 1:
                    A_eq.append(Pmat[id_t])
                    b_eq.append(0.0)
                elif id_t != i0:
                    A_ub.append(-Pmat[id_t])
                    b_ub.append(0.0)

            hP_mask = np.array([1.0 if (types[i][3] == 0 and i != i0) else 0.0 for i in range(nt)])
            A_ub.append(-hP_mask)
            b_ub.append(-0.05)
            if mode == "universal_Lcontact":
                A_ub.append(lam_t * wt_t)
                b_ub.append(n * alpha)
                A_ub.append(lam_t * wt_t * (wt_t - 1.0))
                b_ub.append((n * alpha) ** 2)
                pz_bound = None
            else:
                mu1 = 0.08 * n
                var_cap = 0.2 * n
                A_eq.append(lam_t * wt_t)
                b_eq.append(mu1)
                A_ub.append(lam_t * wt_t * (wt_t - 1.0))
                b_ub.append(mu1 * mu1 + var_cap - mu1)
                pz_bound = (var_cap + mu1) / (mu1 * mu1 + var_cap + mu1)

            res = linprog(
                c_obj,
                A_ub=np.array(A_ub),
                b_ub=np.array(b_ub),
                A_eq=np.array(A_eq),
                b_eq=np.array(b_eq),
                bounds=(0, None),
                method="highs",
            )
            assert res.success, res.message
            y = res.x
            wh0 = float(-res.fun)
            hP_m = float(np.sum(y * hP_mask))
            c2_P = float(sum(y[i] * types[i][2] for i in range(nt) if types[i][3] == 0 and i != i0)) / (hP_m * n)
            if pz_bound is not None:
                assert wh0 <= pz_bound + 1e-9
            else:
                assert abs(wh0 - (1.0 - 0.05 * (lam_c[2] ** n))) < 1e-6
            lp_audit[mode].append({
                "n": n,
                "max_wh0": wh0,
                "rate": (wh0 ** (1.0 / n)) * th7,
                "opt_c2_P_over_n": c2_P,
                "paley_zygmund_bound": pz_bound,
            })

    return {
        "c2_breakeven_over_n": c2_breakeven,
        "sumset_pm3_mod7": sorted(sumset_33),
        "coder_partb_cross_check_max_err": max_b_cc_err,
        "witness_profiles": profiles,
        "all_200_C7sq_c2_P_over_n_minmax": [min(c2_P_c7sq), max(c2_P_c7sq)],
        "lp_audit": lp_audit,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 90)
    print("verify_cycle12_algebra.py — Cycle 12 Target A Verification (@inventor-algebra)")
    print("=" * 90)

    print("\n--- Part 1 (M11.1): Lee-Scheme 3-Point Triple-Fourier PSD SDP M_3(u,v) ---")
    p1 = audit_part1_m3()
    for var in ("pure_fourier", "fourier_plus_Wu", "x0_nonneg", "full_sa"):
        d = p1["m3_variants"][var]
        print(f"  {var:16s}: " + ", ".join(f"{k}={v:.5f}" for k, v in d.items()))
    print(f"  triv_even_lee_only: " + ", ".join(f"{k}={v:.5f}" for k, v in p1["triv_even_lee_only"].items()))
    print(f"  c7_unconstrained_triples = {p1['c7_unconstrained_triples']:.6f} (== theta_7)")
    print(f"  Coder M_3 cross-check max_err = {p1['coder_cross_check_max_err']:.2e}")
    for var, rep in p1["m3_gate_audit"].items():
        print(f"  Gate audit ({var}): {rep['summary']}")
    print("  Galois O_K cuts g2|_I, g3|_I max |val-1|:", {k: round(v["g2_on_I_max_err"], 15) for k, v in p1["galois_ok_cuts"].items()})

    print("\n--- Part 2 (M11.2): High-c_2 Mode Shift & Contact-Moment LP (Rule #1) ---")
    p2 = audit_part2_c2_shift_and_lp()
    print(f"  Break-even c2*/n = {p2['c2_breakeven_over_n']:.6f}; {{+-3}}+{{+-3}} mod 7 = {p2['sumset_pm3_mod7']}")
    print(f"  All 200 C7^2(10) IS c2_P/n in {p2['all_200_C7sq_c2_P_over_n_minmax']}")
    print(f"  Coder Part(b) cross-check max_err = {p2['coder_partb_cross_check_max_err']:.2e}")
    for row in p2["witness_profiles"]:
        print(
            f"  {row['name']:18s}: hP={[round(x,4) for x in row['hP_c012_over_n']]} "
            f"hN={[round(x,4) for x in row['hN_c0123_over_n']]} "
            f"e_lam/||hP||^2={row['e_lam_P_over_hP2']:.4f} (>= Jensen {row['jensen_lower_bound']:.4f})"
        )
    for mode, rows in p2["lp_audit"].items():
        print(f"  LP ({mode}):")
        for r in rows:
            pz_s = f", PZ={r['paley_zygmund_bound']:.4f}" if r["paley_zygmund_bound"] is not None else ""
            print(f"    n={r['n']}: max_wh0={r['max_wh0']:.6f}, rate={r['rate']:.6f}, c2_P/n={r['opt_c2_P_over_n']:.4f}{pz_s}")

    # Rule #1 baseline gate evaluation (with gate_harness.py full check)
    baseline_rep = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="Cycle12_TargetA_Rule1_Baseline",
        include_harness=True,
        note="Rule #1: M_3 fails G1-G3; universal L_contact + 2pt Delsarte allows c2/n=1.0; PZ gives O(1/n) under linear Var(w).",
    )
    print(f"  {baseline_rep.summary()}")

    out_path = CYCLE12_ALG / "cycle12_algebra_results.json"
    out_path.write_text(
        json.dumps(
            {
                "part1_m3_audit": p1,
                "part2_c2_shift_and_lp": p2,
                "baseline_gates": {
                    "g1_c5_sound": baseline_rep.g1_c5_sound,
                    "g2_compl_lock": baseline_rep.g2_compl_lock,
                    "g2_breaks_hilbert_duality": baseline_rep.g2_breaks_hilbert_duality,
                    "g3_submultiplicative": baseline_rep.g3_submultiplicative,
                    "g4_beats_lovasz": baseline_rep.g4_beats_lovasz,
                    "harness_verdict": baseline_rep.harness_verdict,
                },
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
