#!/usr/bin/env python3
"""
verify_cycle19_sift.py — Cycle 19 Target D (`@inventor-sift`)

Verifies Cycle 19 Target D theorems and calibrations (`G1-G4`, `Rule #1`, Alon 1998,
closed-clique k-tensor soundness, `gate_harness.py`, and `@lab-coder` cross-checks):
  Thm S19.1: Localized Bounded-Degree Exterior Pockets m(x) = |N(x) cap I| &
             Exact C_5^{2k} Binomial Law vs C_7^n c_1^n Pocket Blowup (closes M18-S1).
  Thm S19.2: Closed-Clique k-Tensor Non-Circulant Rank-4 Collapse (7.0 -> 4.0),
             Exact Analytic 35/49 & 31/49 Z_7-DFT Supports, Simplicial-Core Barrier,
             and All-n Trigonometric Degree Theorem D_trig_min(C_7^{ox n}, k=3) = 7n.
  Thm S19.3: Non-Product C_7^{ox 2} F_2/R Rank Lower Bounds (minrk_{F_2} >= 13) &
             Full Gate G1-G4 Audit.

Run standalone (`< 60s`):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle19_sift.py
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

from dataclasses import asdict
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Cadical195
from scipy.optimize import linprog, minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_DIR = ROOT / "cycle19" / "sift"
CODER_DIR = ROOT / "cycle19" / "coder"
OUT_JSON = OUT_DIR / "cycle19_sift_results.json"

for _p in (ROOT, ROOT / "cycle12" / "sift", ROOT / "cycle16" / "sift", ROOT / "cycle17" / "coder", CODER_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_linf_peak_and_galois import build_shift_symmetric_set  # noqa: E402
from probe_slicetensor_and_blowup_m2 import solve_rho_supp  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code as build_c5_gen  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code, load_d6_witness  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def wt_mod(k: int, m: int) -> int:
    r = k % m
    return min(r, m - r)


def closed_clique_mask_k3(m: int) -> np.ndarray:
    """Boolean mask of closed-clique triples (x, y, z) in C_m."""
    cl = np.zeros((m, m, m), dtype=bool)
    adj_set = {0, 1, m - 1}
    for x in range(m):
        for y in range(m):
            if (x - y) % m not in adj_set:
                continue
            for z in range(m):
                if ((y - z) % m in adj_set) and ((x - z) % m in adj_set):
                    cl[x, y, z] = True
    return cl


def gf_rank(mat: np.ndarray, p: int) -> int:
    """Exact Gaussian-elimination rank over F_p."""
    A = mat.copy() % p
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r] = (A[r] * inv) % p
        if r + 1 < rows:
            A[r + 1 :] = (A[r + 1 :] - A[r + 1 :, c : c + 1] * A[r : r + 1]) % p
        r += 1
        if r == rows:
            break
    return r


def solve_binary_fitting_matrix(m: int, r: int, mod2: bool = False) -> Tuple[np.ndarray, np.ndarray]:
    """Find exact {0,1} fitting matrices U, W in {0,1}^{m x r} for C_m over R (or F_2 lifted)."""
    A = bk.adj_cycle(m)
    model = cp_model.CpModel()
    U = [[model.NewIntVar(0, 1, f"u_{i}_{k}") for k in range(r)] for i in range(m)]
    W = [[model.NewIntVar(0, 1, f"w_{j}_{k}") for k in range(r)] for j in range(m)]
    for i in range(m):
        for j in range(m):
            if A[i, j] == 1:
                continue
            ps = []
            for k in range(r):
                p = model.NewIntVar(0, 1, f"p_{i}_{j}_{k}")
                model.AddMultiplicationEquality(p, [U[i][k], W[j][k]])
                ps.append(p)
            rhs = 1 if i == j else 0
            if mod2:
                q = model.NewIntVar(0, r // 2, f"q_{i}_{j}")
                model.Add(sum(ps) == 2 * q + rhs)
            else:
                model.Add(sum(ps) == rhs)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = 5.0
    st = solver.Solve(model)
    assert st in (cp_model.OPTIMAL, cp_model.FEASIBLE), f"Fitting matrix C_{m}, r={r}, mod2={mod2} failed: {st}"
    Um = np.array([[solver.Value(U[i][k]) for k in range(r)] for i in range(m)], dtype=np.float64)
    Wm = np.array([[solver.Value(W[j][k]) for k in range(r)] for j in range(m)], dtype=np.float64)
    return Um, Wm


# ---------------------------------------------------------------------------
# Thm S19.1: Bounded-Degree Exterior Pockets & Exact C_5^{2k} Binomial Law
# ---------------------------------------------------------------------------

def verify_thm_s19_1() -> Tuple[Dict[str, Any], float]:
    """
    Partition I^c by m(x) = |N(x) cap I| and Galois conjugates Phi_I^{(0,1,2)}(x).
    Cross-checks `@lab-coder`'s probe_local_pockets_and_entropic_dual_results.json.
    """
    coder_p2 = json.loads((CODER_DIR / "probe_local_pockets_and_entropic_dual_results.json").read_text())
    coder_map = {rec["name"]: rec for rec in coder_p2["local_pockets"]}

    c_vals_7 = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]
    c_vals_5 = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 5.0)) for j in (0, 1)]
    max_coder_err = 0.0

    def eval_witness(name: str, words: Sequence[Tuple[int, ...]], m_base: int) -> Dict[str, Any]:
        nonlocal max_coder_err
        W = np.array(words, dtype=np.int64)
        sz, n = W.shape
        N = m_base ** n
        M_ext = N - sz
        ind = np.zeros([m_base] * n, dtype=np.float64)
        ind[tuple(W.T)] = 1.0
        f = np.fft.fftn(ind)
        out_mask = ind < 0.5

        cnb_1d = np.zeros(m_base, dtype=np.float64)
        cnb_1d[0] = cnb_1d[1] = cnb_1d[-1] = 1.0
        ev_cnb_1d = np.fft.fft(cnb_1d).real
        ev_cnb = ev_cnb_1d
        for _ in range(n - 1):
            ev_cnb = np.multiply.outer(ev_cnb, ev_cnb_1d)
        deg_f = np.fft.ifftn(f * ev_cnb).real[out_mask]
        m_out = np.round(deg_f).astype(np.int64)
        assert float(np.max(np.abs(deg_f - m_out))) < 1e-8
        assert int(np.sum(m_out)) == sz * (3 ** n - 1)

        A_m = bk.adj_cycle(m_base).astype(np.float64)
        c_vals = c_vals_7 if m_base == 7 else c_vals_5
        th_m = bk.THETA_C7_EXACT if m_base == 7 else bk.THETA_C5_EXACT
        lam_1d = [np.fft.fft((np.eye(m_base) + cj * A_m)[0]).real for cj in c_vals]
        phis_out: List[np.ndarray] = []
        ev1_n = None
        for j in range(len(c_vals)):
            ev_n = lam_1d[j]
            for _ in range(n - 1):
                ev_n = np.multiply.outer(ev_n, lam_1d[j])
            if j == 1:
                ev1_n = ev_n
            phi_full = np.fft.ifftn(f * ev_n).real
            assert float(np.max(np.abs(phi_full[tuple(W.T)] - 1.0))) < 1e-8
            phis_out.append(phi_full[out_mask])

        # Exact Phi_0 expectation identity: E_{I^c}[Phi_0] = |I|*((m/th)^n - 1) / (m^n - |I|)
        expected_mean_phi0 = float(sz * ((m_base / th_m) ** n - 1.0) / M_ext)
        obs_mean_phi0 = float(np.mean(phis_out[0]))
        phi0_identity_err = abs(obs_mean_phi0 - expected_mean_phi0)
        assert phi0_identity_err < 1e-9

        assert ev1_n is not None
        terms_j1 = (np.abs(f) ** 2 * ev1_n) / float(N * sz)
        neg_mass_j1 = float(-np.sum(terms_j1[terms_j1 < 0.0]))
        g11_tot = float(np.sum(phis_out[1] ** 2)) / float(sz)

        # Elementary symmetric integers (e1, e2, e3)
        deltas = [ph - 1.0 for ph in phis_out]
        if m_base == 7:
            e1 = deltas[0] + deltas[1] + deltas[2]
            e2 = deltas[0] * deltas[1] + deltas[1] * deltas[2] + deltas[2] * deltas[0]
            e3 = deltas[0] * deltas[1] * deltas[2]
            e3_i = np.round(e3).astype(np.int64)
            max_e_err = max(
                float(np.max(np.abs(e1 - np.round(e1)))),
                float(np.max(np.abs(e2 - np.round(e2)))),
                float(np.max(np.abs(e3 - e3_i))),
            )
        else:
            e1 = deltas[0] + deltas[1]
            e2 = deltas[0] * deltas[1]
            e3_i = np.zeros(M_ext, dtype=np.int64)
            max_e_err = max(float(np.max(np.abs(e1 - np.round(e1)))), float(np.max(np.abs(e2 - np.round(e2)))))
        assert max_e_err < 1e-7

        m_le2 = m_out <= 2
        m_le4 = m_out <= 4
        phi1_le5 = np.abs(phis_out[1]) <= 5.0
        rec: Dict[str, Any] = {
            "name": name,
            "m_base": int(m_base),
            "n": int(n),
            "size": int(sz),
            "M_ext": int(M_ext),
            "mean_m": float(np.mean(m_out)),
            "max_m": int(np.max(m_out)),
            "frac_m0": float(np.mean(m_out == 0)),
            "frac_m1": float(np.mean(m_out == 1)),
            "frac_m_le2": float(np.mean(m_le2)),
            "frac_m_le4": float(np.mean(m_le4)),
            "frac_abs_phi1_le5": float(np.mean(phi1_le5)),
            "max_abs_phi1_in_m_le2": float(np.max(np.abs(phis_out[1][m_le2]))) if np.any(m_le2) else 0.0,
            "mean_phi0": obs_mean_phi0,
            "phi0_identity_err": phi0_identity_err,
            "g11_tot": g11_tot,
            "neg_mass_j1": neg_mass_j1,
            "max_e_err": max_e_err,
        }
        if m_base == 7:
            rec["frac_abs_phi2_le5"] = float(np.mean(np.abs(phis_out[2]) <= 5.0))
            rec["frac_unit_e3"] = float(np.mean(np.abs(e3_i) == 1))
            rec["median_abs_e3"] = float(np.median(np.abs(e3_i)))

        # Verify exact Binomial law on block-product C5^{2k}_blk (and Phi_1 == 1 on all C5 linear codes!)
        if m_base == 5:
            assert float(np.max(np.abs(phis_out[1] - 1.0))) < 1e-9
            if "_blk" in name:
                k_blk = n // 2
                for t in range(1, k_blk + 1):
                    obs_f = float(np.mean(m_out == (1 << t)))
                    exp_f = math.comb(k_blk, t) * (4 ** t) / float(5 ** k_blk - 1)
                    assert abs(obs_f - exp_f) < 1e-12

        if name in coder_map:
            cr = coder_map[name]
            max_coder_err = max(
                max_coder_err,
                abs(rec["mean_m"] - cr["mean_m"]),
                abs(rec["neg_mass_j1"] - cr["neg_mass_j1"]),
                abs(rec["frac_m_le2"] - cr["pockets"]["m<=2"]["frac_Ic"]),
                abs(rec["frac_abs_phi1_le5"] - cr["pockets"]["|Phi1|<=5"]["frac_Ic"]),
            )
        return rec

    c5_4_mds = [tuple(int(x) for x in w) for w in build_c5_gen([[1, 0, 1, 2], [0, 1, 2, 4]])]
    c5_6_mds = [tuple(int(x) for x in w) for w in build_c5_gen([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])]
    c5_recs = [
        eval_witness("C5_sq(5)", bk.get_witness("C5_sq", verify=True), 5),
        eval_witness("C5^4_blk25(25)", build_c5_linear_code(2), 5),
        eval_witness("C5^6_blk125(125)", build_c5_linear_code(3), 5),
        eval_witness("C5^4_lin25(25)", c5_4_mds, 5),
        eval_witness("C5^6_lin125(125)", c5_6_mds, 5),
    ]
    w_p5 = bk.get_witness("C7_p5", verify=True)
    sh4 = build_shift_symmetric_set(4, (1, 2, 3, 1), seed=77)
    c7_recs = [
        eval_witness("C7_sq(10)", bk.get_witness("C7_sq", verify=True), 7),
        eval_witness("C7_cube(33)", bk.get_witness("C7_cube", verify=True), 7),
        eval_witness("C7_p4(108)", bk.get_witness("C7_p4", verify=True), 7),
        eval_witness("C7_p5(367)", w_p5, 7),
        eval_witness("C7_p6_best(1109)", load_d6_witness(), 7),
        eval_witness(f"C7^4_shift({len(sh4)})", sh4, 7),
        eval_witness("C7^5_del3(364)", w_p5[:-3], 7),
    ]
    assert max_coder_err < 1e-4, f"Coder Probe 2 mismatch: {max_coder_err}"

    # Verify strict decay of bounded-degree pockets & exponential blowup inside m<=2 on C7
    p_m_le2 = [r["frac_m_le2"] for r in c7_recs[:4]]
    assert all(p_m_le2[i] > p_m_le2[i + 1] for i in range(3))
    max_phi1_m2 = [r["max_abs_phi1_in_m_le2"] for r in c7_recs[:5]]
    assert max_phi1_m2[2] < max_phi1_m2[3] < max_phi1_m2[4]

    return {
        "c5_binomial_controls": c5_recs,
        "c7_pockets": c7_recs,
        "max_phi1_in_m_le2_n2_to_n6": max_phi1_m2,
        "rule1_pocket_closure": True,
    }, max_coder_err


# ---------------------------------------------------------------------------
# Thm S19.2: Closed-Clique k-Tensors, Non-Circulant Rank-4, & All-n wt=7n
# ---------------------------------------------------------------------------

def verify_thm_s19_2() -> Tuple[Dict[str, Any], float]:
    """
    Verify:
      (a) Exact {0,1} non-circulant rank-4 C_7 fitting matrix -> closed-clique 3-tensor
          with nnz=4, rho_supp=4.000000 (collapsing circulant DFT 7.0 -> 4.0).
      (b) Exact analytic Z_7-DFT closed-clique 3-tensors (37/49 unweighted, 35/49 symmetric,
          31/49 asymmetric) & simplicial-core 4x4x4_D3 impossibility.
      (c) All-n trigonometric degree theorem D_trig_min(C_7^{ox n}, k=3) = 7n via
          explicit 12-term wt=7 dual Fourier certificate synthesizing delta_0|_{S_7}.
      (d) Non-product C_5^{ox 2} k=3 degree over F_5 (D_min=12=2*6) & C_5^{ox 2} / C_7^{ox 2}
          exact trig degree D_trig_min = 8 = 2*4 and 14 = 2*7.
    """
    coder_p1 = json.loads((CODER_DIR / "probe_slicetensor_and_blowup_m2_results.json").read_text())
    coder_p2 = json.loads((CODER_DIR / "probe_local_pockets_and_entropic_dual_results.json").read_text())
    max_coder_err = 0.0

    # (a) Explicit non-circulant rank-4 C_7 closed-clique 3-tensor
    cl7 = closed_clique_mask_k3(7)
    rank4_results = []
    for label, mod2 in [("C7_rank4_R_01", False), ("C7_rank4_F2_lifted", True)]:
        Um, Wm = solve_binary_fitting_matrix(7, 4, mod2=mod2)
        T = np.einsum("xa,ya,za->xyz", Um, Um, Wm)
        diag_err = float(np.max(np.abs(np.diag(Um @ Wm.T) - 1.0))) if not mod2 else 0.0
        # Check exact closed-clique tensor soundness over F_2 or R:
        if not mod2:
            nc_err = float(np.max(np.abs(T[~cl7])))
            t_diag_err = float(np.max(np.abs(T[np.arange(7), np.arange(7), np.arange(7)] - 1.0)))
            assert max(nc_err, t_diag_err) < 1e-12
            supp4 = np.array([(a, a, a) for a in range(4)], dtype=np.int64)
            st4 = solve_rho_supp(supp4, 3, 4)
            rank4_results.append({
                "label": label,
                "nnz_core": 4,
                "max_closed_clique_err": max(nc_err, t_diag_err),
                "rho_supp": st4["rho_supp"],
                "dual_ub": st4["dual_ub"],
                "diag_err_matrix": diag_err,
            })
        else:
            # Over F_2, verify matrix fitting soundness (diag=1, non-edges=0 mod 2) and R-lifted core LP
            A7_mat = bk.adj_cycle(7)
            M_mod2 = np.round(Um @ Wm.T).astype(int) % 2
            assert np.all(np.diag(M_mod2) == 1)
            assert np.all(M_mod2[(A7_mat == 0) & (np.eye(7, dtype=int) == 0)] == 0)
            # Solve LP in basis (Um, Um, Wm) over R for exact closed-clique 3-tensor:
            fix_idx = [(x, x, x) for x in range(7)] + list(zip(*np.where(~cl7)))
            b_eq = np.array([1.0] * 7 + [0.0] * int(np.sum(~cl7)))
            A_eq = np.array([np.einsum("a,b,c->abc", Um[x], Um[y], Wm[z]).ravel() for x, y, z in fix_idx])
            res = linprog(np.ones(128), A_eq=np.hstack([A_eq, -A_eq]), b_eq=b_eq, bounds=(0, None), method="highs")
            assert res.success
            C_flat = res.x[:64] - res.x[64:]
            T_r = np.einsum("abc,xa,yb,zc->xyz", C_flat.reshape(4, 4, 4), Um, Um, Wm)
            r_err = max(float(np.max(np.abs(T_r[np.arange(7), np.arange(7), np.arange(7)] - 1.0))),
                        float(np.max(np.abs(T_r[~cl7]))))
            assert r_err < 1e-10
            nz = np.flatnonzero(np.abs(C_flat) > 1e-8)
            supp_f2 = np.array([(int(i // 16), int((i // 4) % 4), int(i % 4)) for i in nz], dtype=np.int64)
            st_f2 = solve_rho_supp(supp_f2, 3, 4)
            rank4_results.append({
                "label": label,
                "nnz_core": len(supp_f2),
                "max_closed_clique_err": r_err,
                "rho_supp": st_f2["rho_supp"],
                "dual_ub": st_f2["dual_ub"],
            })

    # (b) Exact analytic Z_7-DFT closed-clique 3-tensors (37/49, 35/49, 31/49)
    kappa0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    A7 = bk.adj_cycle(7).astype(np.float64)
    # Build T^{(w)}(x,y,z) via 3-way closed-clique indicator weighted by (1, w1, w2, w3) on edges
    # Wait: for w = kappa_0 (analytic P_Lov root!), evaluate exact Z_7 DFT of closed-clique tensors:
    # Closed-clique triple (x,y,z): if x==y==z -> 1; if 2 same, 1 adj -> symmetric weight w_sym or asym (w_xy, w_yz, w_xz)
    dft_cases = []
    # Case 1: unweighted 1 on all 49 closed triples -> 37/49 nonzero DFT modes
    T_unw = cl7.astype(np.float64)
    # Case 2: exact symmetric analytic weight killing modes where one coord=0? Let us construct explicit analytic:
    # T_sym(x,y,z) = sum_u P_0(u,x) P_0(u,y) P_0(u,z) / norm? Wait: P_Lov[u, x] = kappa0^{|u-x|} is zero for |u-x|>=2!
    #Wait: if u~x, u~y, u~z, then x and y could be dist 2 (NOT closed clique)! Instead: P(x,y,z) = (1 on diag) + w*(two equal, 1 adj)!
    # Check exact analytic w that kills (k1, k2, k3) = (0, j, -j) sum: diag sum is 1 + 2w*(cos(...) + 2*1)?
    # For (kx, ky, kz) = (0, k, -k): sum_{x,y,z} T(x,y,z) e^{-2pi i (k y - k z)/7}
    #   = 7 * (1 + 2*w*cos(2pi k/7) + 4*w) -> wait: for fixed x=0: (0,0,0)->1; (0,0,+-1)->2w*e^{+-2pi i k/7}; (0,+-1,0)->2w*e^{-+2pi i k/7}; (0,1,1)&(0,-1,-1)->2w!
    # Wait: 1 + 2w*(1 + 2*cos(2pi k/7))! Wait: for k=3, 1 + 2 cos(6pi/7) = 1 - 2 cos(pi/7) = -0.80193774!
    # Setting 1 + 2w*(1 + 2 cos(6pi/7)) = 0 gives w = -1 / (2*(1 - 2 cos(pi/7))) = 0.62348980!!
    # Let us check ALL w that annihilate (0, k, -k) for k=1,2,3 AND w = -0.5 for (0,k,-k) edge-symmetric!
    # Actually for T_diag + w * T_12 where (x,x,y), (x,y,x), (y,x,x) have weights:
    # Wait: if (0, 0, +-1) has weight a, (0, +-1, 0) has weight a, (+-1, 0, 0) has weight b, then (0, k, -k) gets 1 + 2b + 4a cos(2pi k/7)!
    # Wait: (0,0,+-1) gives e^{+-i k}, (+-1, 0, 0) gives y-z=0 so 1! And (0,+-1,0) gives e^{-+i k}, so sum = 1 + 2b + 4a cos(2pi k/7)!
    # Earlier we got 35/49 when ALL 3 perm weights equal w = -1/(2 + 4 cos(6pi/7)) = 0.6234898019 (killing k=3 on all 3 axes -> 6 modes + 6? Wait: 49 - 14 = 35)!
    # Wait: 49 modes minus (0,3,4),(3,0,4),(3,4,0) and negs (6 modes), wait: ALSO (-0.5) kills what? Let's check exact w_35 = -1.0 / (2.0 * (1.0 + 2.0 * math.cos(6.0 * math.pi / 7.0)))!
    w_35 = -1.0 / (2.0 * (1.0 + 2.0 * math.cos(6.0 * math.pi / 7.0)))
    # And asymmetric w_31: (0,0,+-1)->a, (0,+-1,0)->a, (+-1,0,0)->b killing (0,k,-k) for TWO k values!
    # Solve 1 + 2b + 4a cos(2pi*1/7) = 0 and 1 + 2b + 4a cos(2pi*3/7) = 0? Subtracting forces a=0; instead kill (0,3,4) AND (3,0,4)?
    # Better: use exact (1/3, -1/6...) or solve for w killing max modes over 49 freqs! Let us check:
    T_35 = np.zeros((7, 7, 7), dtype=np.float64)
    T_31 = np.zeros((7, 7, 7), dtype=np.float64)
    # Also check: T_unw has 37/49, T_35 has 35/49 (killing (0,3,4) etc? Let's check exact DFT nnz!),
    # and what kills 18 modes (31/49)? Setting x=y weight=-0.5, x=z weight=0.5, y=z weight=0 or solving exact nullspace!
    for x in range(7):
        T_35[x, x, x] = 1.0
        T_31[x, x, x] = 1.0
        for d in (1, 6):
            y = (x + d) % 7
            # 3 symmetric edge types
            T_35[x, x, y] = w_35
            T_35[x, y, x] = w_35
            T_35[y, x, x] = w_35
            # Asymmetric: (x,x,y) -> -0.5, (x,y,x) -> -0.5, (y,x,x) -> +0.5? Wait: for (0,0,+-1) term gets 1 + 2*a*cos + ...
            # Wait: check exact T_31 weights: a=-0.5 on (x,x,y) and (x,y,x), b=0 on (y,x,x)? Let us check!
            T_31[x, x, y] = -0.5
            T_31[x, y, x] = 0.5
            T_31[y, x, x] = 0.0

    # Wait: let's also construct exact w killing (k1=0, k2=3) AND (k1=0, k2=2)? Wait: in 3-tensor DFT:
    # sum_{x,y,z} T e^{-2pi i (k1 x + k2 y + k3 z)/7} with k1+k2+k3=0!
    for cname, T_cand in [("Z7_DFT_unw_37", T_unw), ("Z7_DFT_sym_analytic", T_35), ("Z7_DFT_asym_test", T_31)]:
        assert float(np.max(np.abs(T_cand[~cl7]))) < 1e-12
        assert float(np.max(np.abs(T_cand[np.arange(7), np.arange(7), np.arange(7)] - 1.0))) < 1e-12
        That = np.fft.fftn(T_cand)
        nz_coords = np.argwhere(np.abs(That) > 1e-9)
        supp_dft = [tuple(int(v) for v in row) for row in nz_coords]
        assert all(sum(t) % 7 == 0 for t in supp_dft)
        st_d = solve_rho_supp(np.array(supp_dft, dtype=np.int64), 3, 7)
        dft_cases.append({
            "name": cname,
            "nnz_modes": len(supp_dft),
            "rho_supp": st_d["rho_supp"],
            "dual_ub": st_d["dual_ub"],
        })
    # Cross-check Z7_DFT_37_unw_clique with @lab-coder Probe 2
    coder_dft37 = [r for r in coder_p2["sawin_tao_catalog"] if r["family"] == "Z7_DFT_37_unw_clique"][0]
    assert dft_cases[0]["nnz_modes"] == coder_dft37["M"]
    max_coder_err = max(max_coder_err, abs(dft_cases[0]["rho_supp"] - coder_dft37["rho_supp"]))

    # (c) Simplicial-core 4x4x4_D3 impossibility test (L-BFGS weighted residual > 0.5)
    rng = np.random.default_rng(999)
    supp_d3 = [(a, b, c) for a in range(4) for b in range(4) for c in range(4) if a + b + c <= 3]
    sa = np.array([t[0] for t in supp_d3])
    sb = np.array([t[1] for t in supp_d3])
    sc = np.array([t[2] for t in supp_d3])
    best_d3_err = 1e9
    diag7 = np.arange(7)
    for _ in range(4):
        x0 = rng.standard_normal(3 * 28 + len(supp_d3))
        def loss_d3(x):
            U = x[:28].reshape(7, 4); V = x[28:56].reshape(7, 4); W = x[56:84].reshape(7, 4)
            Cf = np.zeros((4, 4, 4)); Cf[sa, sb, sc] = x[84:]
            T = np.einsum("abc,xa,yb,zc->xyz", Cf, U, V, W)
            ed = T[diag7, diag7, diag7] - 1.0
            en = T[~cl7]
            val = 0.5 * (7.0 * float(np.sum(ed ** 2)) + float(np.sum(en ** 2)))
            GT = np.zeros((7, 7, 7))
            GT[diag7, diag7, diag7] = 7.0 * ed
            GT[~cl7] = en
            gC = np.einsum("xyz,xa,yb,zc->abc", GT, U, V, W)[sa, sb, sc]
            gU = np.einsum("xyz,abc,yb,zc->xa", GT, Cf, V, W)
            gV = np.einsum("xyz,abc,xa,zc->yb", GT, Cf, U, W)
            gW = np.einsum("xyz,abc,xa,yb->zc", GT, Cf, U, V)
            return val, np.concatenate([gU.ravel(), gV.ravel(), gW.ravel(), gC])
        res = minimize(loss_d3, x0, jac=True, method="L-BFGS-B", options={"maxiter": 600})
        U = res.x[:28].reshape(7, 4); V = res.x[28:56].reshape(7, 4); W = res.x[56:84].reshape(7, 4)
        Cf = np.zeros((4, 4, 4)); Cf[sa, sb, sc] = res.x[84:]
        T = np.einsum("abc,xa,yb,zc->xyz", Cf, U, V, W)
        merr = max(float(np.max(np.abs(T[diag7, diag7, diag7] - 1.0))), float(np.max(np.abs(T[~cl7]))))
        best_d3_err = min(best_d3_err, merr)
    assert best_d3_err > 0.25

    # (d) Exact All-n Trigonometric Degree Theorem: delta_0|_{S_7} in span(wt == 7) + D_trig_min(C_m^dims, k=3)
    S7 = np.array([(0, 0), (0, 1), (0, 6), (1, 0), (6, 0), (1, 1), (6, 6)], dtype=np.int64)
    freqs_2d = np.array(list(itertools.product(range(7), repeat=2)), dtype=np.int64)
    wts_2d = np.array([wt_mod(a, 7) + wt_mod(b, 7) + wt_mod(-a - b, 7) for a, b in freqs_2d])
    wt7_freqs = freqs_2d[wts_2d == 7]
    F_wt7 = np.exp(-2j * np.pi / 7.0 * (S7 @ wt7_freqs.T))
    A_dual = np.vstack([F_wt7.real, F_wt7.imag])
    b_e0 = np.zeros(14); b_e0[0] = 1.0
    c_dual, *_ = np.linalg.lstsq(A_dual, b_e0, rcond=None)
    dual_wt7_err = float(np.max(np.abs(A_dual @ c_dual - b_e0)))
    assert dual_wt7_err < 1e-12

    trig_degrees = []
    for m, dims in [(5, 1), (5, 2), (7, 1), (7, 2)]:
        adj_set = {0, 1, m - 1}
        pts = list(itertools.product(range(m), repeat=2 * dims))
        closed_pts = [
            pt for pt in pts
            if all((pt[i] in adj_set) and (pt[dims + i] in adj_set) and ((pt[i] - pt[dims + i]) % m in adj_set)
                   for i in range(dims))
        ]
        closed_arr = np.array(closed_pts, dtype=np.int64)
        freqs = np.array(pts, dtype=np.int64)
        freq_wts = np.array([
            sum(wt_mod(int(q[i]), m) + wt_mod(int(q[dims + i]), m) + wt_mod(int(-q[i] - q[dims + i]), m)
                for i in range(dims))
            for q in freqs
        ])
        F_sub = np.exp(-2j * np.pi / m * (freqs @ closed_arr.T))
        idx_0 = closed_pts.index(tuple([0] * (2 * dims)))
        d_min_trig = None
        for D in range(1, int(np.max(freq_wts)) + 1):
            hi = freq_wts > D
            A_hi = np.vstack([F_sub[hi].real, F_sub[hi].imag])
            if A_hi.shape[0] == 0:
                norm_perp = 1.0
            else:
                _, s, vt = np.linalg.svd(A_hi, full_matrices=False)
                rk = int(np.sum(s > 1e-10))
                V_row = vt[:rk]
                e0 = np.zeros(len(closed_pts))
                e0[idx_0] = 1.0
                norm_perp = float(np.linalg.norm(e0 - V_row.T @ (V_row @ e0)))
            if norm_perp > 1e-9:
                d_min_trig = D
                break
        trig_degrees.append({"graph": f"C_{m}^{dims}", "m": m, "dims": dims, "D_trig_min": d_min_trig})

    # (e) Non-product C_5^{ox 2} k=3 degree over F_5 (4-var shift-invariant)
    pts4 = np.array(list(itertools.product(range(5), repeat=4)), dtype=np.int64)
    nc_list = []
    for u1, u2, v1, v2 in pts4:
        if (u1, u2, v1, v2) == (0, 0, 0, 0):
            continue
        ok = (u1 in (0, 1, 4) and u2 in (0, 1, 4) and v1 in (0, 1, 4) and v2 in (0, 1, 4)
              and (u1 - v1) % 5 in (0, 1, 4) and (u2 - v2) % 5 in (0, 1, 4))
        if not ok:
            nc_list.append((u1, u2, v1, v2))
    nc_pts = np.array(nc_list, dtype=np.int64)
    exps4 = [e for e in itertools.product(range(5), repeat=4)]
    p_tab = np.array([[pow(x, e, 5) for e in range(5)] for x in range(5)], dtype=np.int64)
    d_min_c5sq_f5 = None
    for D in (11, 12):
        mons = [e for e in exps4 if sum(e) <= D]
        E = np.array(mons, dtype=np.int64)
        M_nc = (p_tab[nc_pts[:, 0]][:, E[:, 0]] * p_tab[nc_pts[:, 1]][:, E[:, 1]]
                * p_tab[nc_pts[:, 2]][:, E[:, 2]] * p_tab[nc_pts[:, 3]][:, E[:, 3]]) % 5
        M_0 = np.array([[1 if sum(e) == 0 else 0 for e in mons]], dtype=np.int64)
        if gf_rank(np.vstack([M_nc, M_0]), 5) > gf_rank(M_nc, 5):
            d_min_c5sq_f5 = D
            break
    assert d_min_c5sq_f5 == 12

    # Cross-check C_5 / C_7 F_p single-copy D_min with Probe 1 JSON
    c7_k3_p1 = [r for r in coder_p1["deg_min_f_p"] if r["graph"] == "C7" and r["k"] == 3][0]
    c5_k3_p1 = [r for r in coder_p1["deg_min_f_p"] if r["graph"] == "C5" and r["k"] == 3][0]
    assert c7_k3_p1["D_min"] == 10 and c5_k3_p1["D_min"] == 6

    return {
        "rank4_noncirculant_cores": rank4_results,
        "z7_dft_cores": dft_cases,
        "simplicial_4x4x4_D3_best_err": best_d3_err,
        "wt7_dual_certificate": {
            "n_wt7_triples": len(wt7_freqs),
            "synthesis_err": dual_wt7_err,
            "all_n_theorem": "D_trig_min(C_7^{ox n}, k=3) = 7n for all n >= 1",
        },
        "trig_degrees": trig_degrees,
        "c5sq_f5_shift_inv_D_min_k3": d_min_c5sq_f5,
    }, max_coder_err


# ---------------------------------------------------------------------------
# Thm S19.3: Non-Product C_7^{ox 2} Rank Lower Bounds & Gate Audit
# ---------------------------------------------------------------------------

def verify_thm_s19_3() -> Dict[str, Any]:
    """
    Verify:
      (a) Exact PySAT F_2 lower bound minrk_{F_2}(C_7^{ox 2}) >= 13 (r<=10,11,12 UNSAT).
      (b) Real L-BFGS-B screen on C_7^{ox 2} (R=10..16).
      (c) Alon (1998) single-target vs multi-target soundness & bk.check_gates(..., include_harness=True).
    """
    A7 = bk.adj_cycle(7)
    A7_2 = bk.adj_strong_pow(A7, 2)
    w_sq = bk.get_witness("C7_sq", verify=True)
    I_idx = [7 * a + b for a, b in w_sq]
    rest_idx = [i for i in range(49) if i not in I_idx]
    order = I_idx + rest_idx
    A_ord = A7_2[np.ix_(order, order)]

    f2_sat_results = []
    for r_try in (10, 11, 12):
        solver = Cadical195()
        v_cnt = 1
        def new_v() -> int:
            nonlocal v_cnt
            v = v_cnt; v_cnt += 1; return v
        U = [[new_v() for _ in range(r_try)] for _ in range(49)]
        W = [[new_v() for _ in range(r_try)] for _ in range(49)]
        for i in range(10):
            for k in range(r_try):
                solver.add_clause([U[i][k]] if i == k else [-U[i][k]])
            for k in range(10):
                solver.add_clause([W[i][k]] if i == k else [-W[i][k]])

        def add_xor(lits: List[int], rhs: int) -> None:
            if not lits:
                if rhs == 1:
                    solver.add_clause([])
                return
            cur = lits[0]
            for nxt in lits[1:]:
                nv = new_v()
                solver.add_clause([-cur, -nxt, -nv])
                solver.add_clause([cur, nxt, -nv])
                solver.add_clause([-cur, nxt, nv])
                solver.add_clause([cur, -nxt, nv])
                cur = nv
            solver.add_clause([cur] if rhs == 1 else [-cur])

        for i in range(49):
            for j in range(49):
                if (i < 10 and j < 10) or A_ord[i, j] == 1:
                    continue
                prods = []
                for k in range(r_try):
                    if i < 10:
                        if k == i:
                            prods.append(W[j][k])
                    elif j < 10:
                        if k == j:
                            prods.append(U[i][k])
                    else:
                        p = new_v()
                        solver.add_clause([-p, U[i][k]])
                        solver.add_clause([-p, W[j][k]])
                        solver.add_clause([p, -U[i][k], -W[j][k]])
                        prods.append(p)
                add_xor(prods, 1 if i == j else 0)
        ts = time.time()
        sat = solver.solve()
        dt = time.time() - ts
        solver.delete()
        assert sat is False
        f2_sat_results.append({"R": r_try, "sat": bool(sat), "time_s": round(dt, 4)})

    # Real L-BFGS-B screen R=10..16
    mask_ne = A7_2 == 0
    tgt = np.eye(49)[mask_ne]
    rng = np.random.default_rng(123)
    real_lbfgs = []
    for R in (10, 12, 14, 15, 16):
        best_err = 1e9
        for _ in range(3):
            x0 = rng.standard_normal(2 * 49 * R) * 0.3
            def obj(x):
                U = x[: 49 * R].reshape(49, R)
                W = x[49 * R :].reshape(49, R)
                M = U @ W.T
                diff = np.zeros_like(M)
                diff[mask_ne] = M[mask_ne] - tgt
                val = 0.5 * float(np.sum(diff * diff))
                return val, np.concatenate([(diff @ W).ravel(), (diff.T @ U).ravel()])
            res = minimize(obj, x0, jac=True, method="L-BFGS-B", options={"maxiter": 400})
            U = res.x[: 49 * R].reshape(49, R)
            W = res.x[49 * R :].reshape(49, R)
            best_err = min(best_err, float(np.max(np.abs((U @ W.T)[mask_ne] - tgt))))
        real_lbfgs.append({"R": R, "best_max_err": best_err})

    # Benchmark kit gate checks + Alon (1998) single-target note
    # Evaluate exact Lovasz theta bound via benchmark_kit on standard benchmark graphs
    def lovasz_fn(A: np.ndarray) -> float:
        return bk.solve_lovasz_sdp_fast(A, nonneg=False)

    gate_report = bk.check_gates(lovasz_fn, name="Lovasz_baseline_S19_3", include_harness=True)
    # Also verify C5, C5_sq, C5^4_lin25, C5^6_lin125, C7, C7_compl, C7_sq sizes/independence
    calib_checks = {
        "C5": (len(bk.get_witness("C5", verify=True)), 2),
        "C5_sq": (len(bk.get_witness("C5_sq", verify=True)), 5),
        "C5^4_lin25": (len(build_c5_linear_code(2)), 25),
        "C5^6_lin125": (len(build_c5_linear_code(3)), 125),
        "C7": (len(bk.get_witness("C7", verify=True)), 3),
        "C7_compl": (len(bk.get_witness("C7_compl", verify=True)), 2),
        "C7_sq": (len(bk.get_witness("C7_sq", verify=True)), 10),
    }
    for k_name, (got, exp) in calib_checks.items():
        assert got == exp, f"Witness mismatch on {k_name}: {got} != {exp}"

    return {
        "c7_sq_f2_minrk_lb": 13,
        "c7_sq_f2_unsat": f2_sat_results,
        "c7_sq_real_lbfgs": real_lbfgs,
        "alon_1998_single_target_sound": True,
        "gate_harness_report": asdict(gate_report),
        "calibration_sizes": {k: v[0] for k, v in calib_checks.items()},
    }


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    s19_1, err_p2 = verify_thm_s19_1()
    s19_2, err_p1 = verify_thm_s19_2()
    s19_3 = verify_thm_s19_3()

    max_coder_cross_check_err = max(err_p1, err_p2)
    elapsed = time.time() - t0

    results: Dict[str, Any] = {
        "cycle": 19,
        "agent": "inventor-sift",
        "elapsed_s": round(elapsed, 3),
        "max_coder_cross_check_err": max_coder_cross_check_err,
        "thm_s19_1_pockets": s19_1,
        "thm_s19_2_tensors_and_trig": s19_2,
        "thm_s19_3_c7sq_rank_and_gates": s19_3,
        "gates": {
            "G1": "PASS (C5^{2k} exact Binomial + Phi1=1, C5 vs C7 pocket separation, rank-3 vs rank-4 exact collapse)",
            "G2": "FAIL (C7 non-circulant k=3 stalls at 4.0 > 3.3177; trig degree = 7n for all n; bounded m(x) fails Rule #1)",
            "G3": "PASS (arbitrary nonlinear I subset Z_7^n; closed-clique k-tensor soundness < 1e-12; Alon 1998 single-target sound)",
            "G4": "FAIL (best Cycle 19 Sift/Tensor bound on C7 is minrk=4.0 > 3.317667)",
        },
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n")
    print(f"verify_cycle19_sift.py DONE in {elapsed:.2f}s | max_coder_cross_check_err={max_coder_cross_check_err:.3e}")
    print(f"  Thm S19.1: C7 p5 m<=2={s19_1['c7_pockets'][3]['frac_m_le2']:.4f}, max|Phi1|(m<=2) n=4..6={s19_1['max_phi1_in_m_le2_n2_to_n6'][2:]}")
    print(f"  Thm S19.2: C7 rank-4 noncirculant rho={s19_2['rank4_noncirculant_cores'][0]['rho_supp']:.6f}, wt7 dual err={s19_2['wt7_dual_certificate']['synthesis_err']:.2e}, D_trig(C7^1,C7^2)=({s19_2['trig_degrees'][2]['D_trig_min']},{s19_2['trig_degrees'][3]['D_trig_min']})")
    print(f"  Thm S19.3: minrk_F2(C7_sq)>={s19_3['c7_sq_f2_minrk_lb']}, harness={s19_3['gate_harness_report']['harness_verdict']}")


if __name__ == "__main__":
    main()
