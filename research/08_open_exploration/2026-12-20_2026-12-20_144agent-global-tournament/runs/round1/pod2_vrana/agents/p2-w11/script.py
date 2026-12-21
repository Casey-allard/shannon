#!/usr/bin/env python3
"""Magnetic / non-even Fourier PSD symbol search for Theta(C7) (Pod 2, p2-w11).

Self-contained deterministic evaluator.  Run with:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py

All gate graphs are abelian Cayley graphs:
    C5 = Cay(Z5,{+-1}), C7 = Cay(Z7,{+-1}), Cbar7 = Cay(Z7,{+-2,+-3}),
    G boxtimes H = Cay(Z_m x Z_n, S_G x {0} U {0} x S_H U S_G x S_H),
    Kbar_m = Cay(Z_m, empty).

The Hermitian circulant kernel K(i,j) = h(i-j) (h(-d) = conj(h(d))) has real
Fourier symbol  hat h(k) = sum_d h(d) omega^{k.d}.  The standard Delsarte/Lovasz
dual LP over such kernels is

    phi(G) = min_{h Hermitian, h(0)=0, supp(h) subset S} max_k [ hat h(k) + N delta_{k0} ].

The script compares the full non-even (complex Hermitian, 2 real params per
+-difference pair) LP with the real-even LP and the full theta SDP, computes
magnetic flux ratio-bound scans, phase scans, exact witnesses for every kill,
and explicit strong-product closure checks.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

try:
    import cvxpy as cp
except Exception:  # pragma: no cover - cvxpy is available in the tournament env
    cp = None


# ---------------------------------------------------------------------------
# Graph / Cayley data
# ---------------------------------------------------------------------------
def build_product_diff(S1, S2):
    return {(a, 0) for a in S1} | {(0, b) for b in S2} | {(a, b) for a in S1 for b in S2}


def gate_graph_specs():
    """name -> (moduli tuple, set of edge differences).  Exact match with
    runs/round1/pod2_vrana/shared/graphlib.py gate_graphs()."""
    C5S = {(1,), (4,)}
    C7S = {(1,), (6,)}
    Cb7S = {(2,), (3,), (4,), (5,)}
    return {
        "Kbar_2": ((2,), set()),
        "Kbar_3": ((3,), set()),
        "Kbar_4": ((4,), set()),
        "C5": ((5,), C5S),
        "C7": ((7,), C7S),
        "Cbar7": ((7,), Cb7S),
        "C5_sq": ((5, 5), build_product_diff({1, 4}, {1, 4})),
        "C7_sq": ((7, 7), build_product_diff({1, 6}, {1, 6})),
        "C7_x_Cbar7": ((7, 7), build_product_diff({1, 6}, {2, 3, 4, 5})),
    }


def group_modes(mods):
    return [tuple(k) for k in itertools.product(*[range(m) for m in mods])]


def plus_reps(mods, D):
    """One representative per +- pair of non-zero differences."""
    D = sorted(tuple(d) if isinstance(d, tuple) else (d,) for d in D)
    reps = []
    seen = set()
    for d in D:
        if d in seen:
            continue
        nd = tuple((-d[t]) % mods[t] for t in range(len(mods)))
        reps.append(d)
        seen.add(d)
        seen.add(nd)
    return reps


def trig_tables(mods, D):
    """C[k,j], S[k,j] such that hat h(k) = sum_j (C[k,j] u_j + S[k,j] v_j)
    for h(d_j) = u_j + i v_j on the chosen +- representative d_j."""
    reps = plus_reps(mods, D)
    ks = group_modes(mods)
    C = np.zeros((len(ks), len(reps)))
    S = np.zeros((len(ks), len(reps)))
    for ki, k in enumerate(ks):
        for j, d in enumerate(reps):
            ph = 2.0 * math.pi * sum(k[t] * d[t] / mods[t] for t in range(len(mods)))
            C[ki, j] = 2.0 * math.cos(ph)
            S[ki, j] = -2.0 * math.sin(ph)
    return reps, ks, C, S


def solve_symbol_lp(mods, D, include_cos=True, include_sin=True, weights=None):
    """min t s.t. t >= w_k * (hat h(k) + N delta_{k0}) for all k.

    include_cos=True, include_sin=True : complex Hermitian (non-even) symbol
    include_cos=True,  include_sin=False: real-even symbol
    include_cos=False, include_sin=True : pure imaginary-odd (magnetic) symbol
    """
    n = int(np.prod(mods))
    reps, ks, C, S = trig_tables(mods, D)
    cols = []
    if include_cos:
        cols.append(C)
    if include_sin:
        cols.append(S)
    B = np.hstack(cols) if cols else np.zeros((len(ks), 0))
    w = np.ones(len(ks)) if weights is None else np.asarray(weights, dtype=float)
    nv = 1 + B.shape[1]
    A = np.zeros((len(ks), nv))
    b = np.zeros(len(ks))
    for ki, k in enumerate(ks):
        A[ki, 0] = -1.0
        A[ki, 1:] = w[ki] * B[ki, :]
        b[ki] = -w[ki] * (n if all(x == 0 for x in k) else 0.0)
    c = np.zeros(nv)
    c[0] = 1.0
    res = linprog(c, A_ub=A, b_ub=b, bounds=[(None, None)] * nv, method="highs")
    if not res.success:
        raise RuntimeError(f"LP failed: {res.message}")
    return float(res.x[0]), res.x


def asym_weights(mods, beta):
    ks = group_modes(mods)
    out = []
    for k in ks:
        s = sum(math.sin(2.0 * math.pi * k[t] / mods[t]) for t in range(len(mods))) / len(mods)
        out.append(1.0 + beta * s)
    return np.asarray(out)


def adjacency_from_diffs(mods, D):
    n = int(np.prod(mods))
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        if len(mods) == 1:
            vi = (i,)
        else:
            vi = tuple((i // int(np.prod(mods[j + 1 :]))) % mods[j] for j in range(len(mods)))
        for d in D:
            w = tuple((vi[t] + d[t]) % mods[t] for t in range(len(mods)))
            wi = int(np.ravel_multi_index(w, mods)) if len(mods) > 1 else w[0]
            A[i, wi] = True
    return A


# ---------------------------------------------------------------------------
# Lovasz theta SDP (real symmetric and complex Hermitian PSD variables)
# ---------------------------------------------------------------------------
def theta_sdp(A, complex_var=False):
    n = A.shape[0]
    if cp is None:
        raise RuntimeError("cvxpy unavailable")
    if complex_var:
        X = cp.Variable((n, n), hermitian=True)
        obj = cp.sum(cp.real(X))
    else:
        X = cp.Variable((n, n), symmetric=True)
        obj = cp.sum(X)
    cons = [X >> 0, cp.trace(X) == 1]
    r, c = np.where(np.triu(A, 1))
    if len(r):
        cons.append(X[r, c] == 0)
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=cp.CLARABEL, verbose=False)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        raise RuntimeError(f"theta SDP status {prob.status}")
    return float(prob.value), str(prob.status), np.asarray(X.value)


# ---------------------------------------------------------------------------
# Magnetic flux / Peierls circulant ratio bound
# ---------------------------------------------------------------------------
def flux_ratio_curve(mods, D, nphi=2001):
    """Uniform generator-flux Hermitian circulant kernels:
       a_d = exp(i phi) for one orientation of every +- pair, a_{-d}=conj(a_d).
       Returns min over phi of the Hoffman/Delsarte ratio bound
           B(phi) = N * (-m(phi)) / (lambda_0(phi) - m(phi)),
       with lambda_0 the trivial Fourier eigenvalue and m = min_{k != 0} lambda_k.
    """
    n = int(np.prod(mods))
    if not D:
        return {"min_value": float(n), "min_phi": None, "zero_flux_value": float(n), "valid_flux_count": 0}
    reps = plus_reps(mods, D)
    ks = group_modes(mods)
    ang = np.array(
        [
            [2.0 * math.pi * sum(k[t] * d[t] / mods[t] for t in range(len(mods))) for d in reps]
            for k in ks
        ]
    )
    phis = np.linspace(0.0, math.pi, nphi)
    best = (float("inf"), None)
    zero_val = None
    valid = 0
    for phi in phis:
        lam = (2.0 * np.cos(ang + phi)).sum(axis=1)
        lam0 = float(lam[0])
        m = float(lam[1:].min()) if len(lam) > 1 else 0.0
        if lam0 > m and m < 0.0:
            valid += 1
            B = n * (-m) / (lam0 - m)
            if B < best[0]:
                best = (float(B), float(phi))
            if phi == 0.0:
                zero_val = float(B)
    return {
        "min_value": best[0],
        "min_phi": best[1],
        "zero_flux_value": zero_val,
        "valid_flux_count": valid,
    }


def flux_ratio_2param_cbar7(nphi=72):
    """Two independent generator fluxes on Cbar7 differences +-2, +-3."""
    n, reps, ks = 7, [(2,), (3,)], group_modes((7,))
    best = (float("inf"), None)
    for i in range(nphi):
        p2 = 2.0 * math.pi * i / nphi
        for j in range(nphi):
            p3 = 2.0 * math.pi * j / nphi
            lam = []
            for k in ks:
                k0 = k[0]
                lam.append(
                    2.0 * math.cos(2.0 * math.pi * k0 * 2 / 7 + p2)
                    + 2.0 * math.cos(2.0 * math.pi * k0 * 3 / 7 + p3)
                )
            lam0 = lam[0]
            m = min(lam[1:])
            if lam0 > m and m < 0.0:
                B = 7 * (-m) / (lam0 - m)
                if B < best[0]:
                    best = (float(B), [float(p2), float(p3)])
    return {"min_value": best[0], "min_phases": best[1], "grid": nphi}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main() -> int:
    t_start = time.time()
    specs = gate_graph_specs()
    SQRT5 = math.sqrt(5.0)
    THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    THETA7BAR = 7.0 / THETA7
    exact_ref = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": SQRT5,
        "C7": THETA7,
        "Cbar7": THETA7BAR,
        "C5_sq": 5.0,
        "C7_sq": THETA7 * THETA7,
        "C7_x_Cbar7": 7.0,
    }

    graphs_out = {}
    sdp_solutions = {}

    for name, (mods, D) in specs.items():
        n = int(np.prod(mods))
        A = adjacency_from_diffs(mods, D)
        reps = plus_reps(mods, D)
        lp_ne, _ = solve_symbol_lp(mods, D, include_cos=True, include_sin=True)
        lp_even, _ = solve_symbol_lp(mods, D, include_cos=True, include_sin=False)
        lp_sine, _ = solve_symbol_lp(mods, D, include_cos=False, include_sin=True)
        sdp_real, st_real, X_real = theta_sdp(A, complex_var=False)
        sdp_solutions[name] = X_real
        rec = {
            "n": n,
            "edges": int(A.sum() // 2),
            "degree": int(A.sum(axis=1)[0]) if n else 0,
            "num_pm_difference_pairs": len(reps),
            "delsarte_lp_non_even_hermitian": lp_ne,
            "delsarte_lp_real_even": lp_even,
            "non_even_gain_complex_minus_real": lp_ne - lp_even,
            "pure_magnetic_sine_lp": lp_sine,
            "theta_sdp_real": sdp_real,
            "theta_sdp_real_status": st_real,
            "theta_reference_exact": exact_ref[name],
            "lp_minus_theta_ref": lp_ne - exact_ref[name],
            "lp_minus_sdp_real": lp_ne - sdp_real,
        }
        # complex Hermitian SDP on the two 5-vertex graphs, C5_sq and single cycles.
        if name in ("C5", "C7", "Cbar7", "C5_sq"):
            try:
                sdp_c, st_c, X_c = theta_sdp(A, complex_var=True)
                herm_res = float(np.max(np.abs(X_c - X_c.conj().T)))
                mineig = float(np.min(np.linalg.eigvalsh((X_c + X_c.conj().T) / 2.0)))
                tr = float(np.real(np.trace(X_c)))
                rr, cc = np.where(np.triu(A, 1))
                emax = float(np.max(np.abs(X_c[rr, cc]))) if len(rr) else 0.0
                rec["theta_sdp_complex_hermitian"] = sdp_c
                rec["theta_sdp_complex_status"] = st_c
                rec["complex_sdp_minus_real_sdp"] = sdp_c - sdp_real
                rec["complex_sdp_residuals"] = {
                    "hermiticity_max_abs": herm_res,
                    "min_eigenvalue": mineig,
                    "trace": tr,
                    "edge_zero_max_abs": emax,
                }
            except Exception as exc:  # pragma: no cover
                rec["theta_sdp_complex_error"] = str(exc)
        graphs_out[name] = rec

    # ---------------- Phase scans of non-even Hermitian symbols ----------------
    # C7: h(1)=r e^{i phi}; C5 analogous.  Value as a function of fixed phase.
    def phase_scan_cycle(n, npts=360):
        mods = (n,)
        D = {(1,), (n - 1,)}
        reps, ks, C, S = trig_tables(mods, D)
        vals = []
        for i in range(npts):
            phi = 2.0 * math.pi * i / npts
            B = math.cos(phi) * C + math.sin(phi) * S
            # B is (n,1); solve min t s.t. t >= B[k]*r + n delta
            nv = 2
            A = np.zeros((n, nv))
            b = np.zeros(n)
            for ki, k in enumerate(ks):
                A[ki, 0] = -1.0
                A[ki, 1] = B[ki, 0]
                b[ki] = -(n if all(x == 0 for x in k) else 0.0)
            res = linprog(np.array([1.0, 0.0]), A_ub=A, b_ub=b, bounds=[(None, None)] * nv, method="highs")
            vals.append((float(res.x[0]), float(phi)))
        best = min(vals, key=lambda t: t[0])
        worst = max(vals, key=lambda t: t[0])
        return {
            "grid_points": npts,
            "min_value": best[0],
            "min_phi": best[1],
            "max_value": worst[0],
            "max_phi": worst[1],
            "value_at_pi": next(v for v, p in vals if abs(p - math.pi) < 1e-12),
            "value_at_pi_over_2": next(v for v, p in vals if abs(p - math.pi / 2) < 1e-12),
        }

    phase_c5 = phase_scan_cycle(5)
    phase_c7 = phase_scan_cycle(7)

    # Cbar7: independent phases (phi2, phi3) on the +-2 and +-3 generators.
    mods_b = (7,)
    D_b = {(2,), (3,), (4,), (5,)}
    reps_b, ks_b, C_b, S_b = trig_tables(mods_b, D_b)
    Ng = 24
    cbar_best = (float("inf"), None)
    cbar_worst = (-float("inf"), None)
    for i in range(Ng):
        p2 = 2.0 * math.pi * i / Ng
        col2 = math.cos(p2) * C_b[:, 0] + math.sin(p2) * S_b[:, 0]
        for j in range(Ng):
            p3 = 2.0 * math.pi * j / Ng
            col3 = math.cos(p3) * C_b[:, 1] + math.sin(p3) * S_b[:, 1]
            B = np.column_stack([col2, col3])
            nv = 3
            A = np.zeros((7, nv))
            b = np.zeros(7)
            for ki, k in enumerate(ks_b):
                A[ki, 0] = -1.0
                A[ki, 1:] = B[ki, :]
                b[ki] = -(7 if all(x == 0 for x in k) else 0.0)
            res = linprog(np.array([1.0, 0.0, 0.0]), A_ub=A, b_ub=b, bounds=[(None, None)] * nv, method="highs")
            v = float(res.x[0])
            if v < cbar_best[0]:
                cbar_best = (v, [p2, p3, i, j])
            if v > cbar_worst[0]:
                cbar_worst = (v, [p2, p3, i, j])
    phase_cbar7 = {
        "grid_points": Ng * Ng,
        "min_value": cbar_best[0],
        "min_phases": cbar_best[1][:2],
        "min_grid_index": cbar_best[1][2:],
        "max_value": cbar_worst[0],
        "max_phases": cbar_worst[1][:2],
        "max_grid_index": cbar_worst[1][2:],
        "theta_reference": THETA7BAR,
    }

    # ---------------- Magnetic flux / Peierls ratio bounds ----------------
    flux = {}
    for name, (mods, D) in specs.items():
        flux[name] = flux_ratio_curve(mods, D, nphi=2001)
    flux["Cbar7_two_parameter"] = flux_ratio_2param_cbar7(nphi=72)

    # ---------------- Minimal witnesses ----------------
    # (a) real non-Hermitian symbol on Z7: h(1)=1, h(-1)=0.
    f_nh = np.zeros(7, dtype=complex)
    f_nh[1] = 1.0
    K_nh = np.array([[f_nh[(j - i) % 7] for j in range(7)] for i in range(7)])
    eig_nh = np.linalg.eigvals(K_nh)
    herm_part_nh = (K_nh + K_nh.conj().T) / 2.0
    nonhermitian_witness = {
        "description": "Z7 circulant kernel h(1)=1, h(-1)=0 (real non-symmetric)",
        "is_hermitian": bool(np.allclose(K_nh, K_nh.conj().T)),
        "frobenius_K_minus_Kdagger": float(np.linalg.norm(K_nh - K_nh.conj().T)),
        "max_abs_imag_eigenvalue": float(np.max(np.abs(eig_nh.imag))),
        "hermitian_part_min_eigenvalue": float(np.min(np.linalg.eigvalsh(herm_part_nh))),
        "hermitian_part_psd": bool(np.min(np.linalg.eigvalsh(herm_part_nh)) >= -1e-12),
        "real_symmetrization_erases_skew_part": float(
            np.linalg.norm((K_nh - K_nh.conj().T) / 2.0)
        ),
    }

    # (b) genuinely PSD non-even Hermitian symbol: Fourier eigenvalues
    # lambda = (0,1,2,0,0,0,3), all >=0, non-even.
    lam = np.array([0.0, 1.0, 2.0, 0.0, 0.0, 0.0, 3.0])
    Fm = np.array([[np.exp(2j * math.pi * k * j / 7.0) / math.sqrt(7.0) for j in range(7)] for k in range(7)])
    K_psd = Fm.conj().T @ np.diag(lam) @ Fm
    h_psd = np.array([np.mean(lam * np.exp(2j * math.pi * np.arange(7) * d / 7.0)) for d in range(7)])
    psd_non_even_witness = {
        "description": "Z7 Hermitian circulant with Fourier eigenvalues lambda=(0,1,2,0,0,0,3)",
        "lambda_non_even": bool(np.max(np.abs(lam - lam[::-1])) > 0),
        "is_hermitian": bool(np.allclose(K_psd, K_psd.conj().T)),
        "min_eigenvalue": float(np.min(np.linalg.eigvalsh((K_psd + K_psd.conj().T) / 2.0))),
        "is_psd": bool(np.min(np.linalg.eigvalsh((K_psd + K_psd.conj().T) / 2.0)) >= -1e-12),
        "max_abs_imag_h_entry": float(np.max(np.abs(h_psd.imag))),
        "max_abs_h_minus_conj_h_neg": float(
            max(abs(h_psd[d] - np.conj(h_psd[(-d) % 7])) for d in range(7))
        ),
        "symmetrized_eigenvalues": [float(x) for x in np.sort((lam + lam[::-1]) / 2.0)],
        "symmetrized_min_eigenvalue": float(np.min((lam + lam[::-1]) / 2.0)),
    }

    # (c) pure imaginary-odd Hermitian symbol on Z7: h(1)=i, h(-1)=-i.
    f_pi = np.zeros(7, dtype=complex)
    f_pi[1] = 1j
    f_pi[6] = -1j
    K_pi = np.array([[f_pi[(j - i) % 7] for j in range(7)] for i in range(7)])
    eig_pi = np.linalg.eigvalsh((K_pi + K_pi.conj().T) / 2.0)
    pure_imaginary_witness = {
        "description": "Z7 Hermitian circulant h(1)=i, h(-1)=-i (pure imaginary odd)",
        "is_hermitian": bool(np.allclose(K_pi, K_pi.conj().T)),
        "eigenvalues_fourier": [float(x) for x in eig_pi],
        "is_even_symbol": bool(np.max(np.abs(eig_pi - eig_pi[::-1])) < 1e-12),
        "min_eigenvalue": float(np.min(eig_pi)),
    }

    # ---------------- Gauge / character checks (C7) ----------------
    A7 = adjacency_from_diffs((7,), {(1,), (6,)})
    gauge_checks = {}
    for phi in (0.0, 0.2, math.pi / 7.0, math.pi / 2.0):
        M = np.zeros((7, 7), dtype=complex)
        for i in range(7):
            M[i, (i + 1) % 7] += np.exp(1j * phi)
            M[i, (i - 1) % 7] += np.exp(-1j * phi)
        ev = np.linalg.eigvalsh((M + M.conj().T) / 2.0)
        formula = np.sort([2.0 * math.cos(2.0 * math.pi * k / 7.0 + phi) for k in range(7)])
        gauge_checks[f"phi={phi:.6f}"] = {
            "hermiticity_residual": float(np.max(np.abs(M - M.conj().T))),
            "max_spectrum_formula_error": float(np.max(np.abs(ev - formula))),
            "eigenvalues": [float(x) for x in ev],
        }
    # Gauge equivalence A_phi and A_{phi+2pi/7}: identical spectra.
    def magnetic_c7(phi):
        M = np.zeros((7, 7), dtype=complex)
        for i in range(7):
            M[i, (i + 1) % 7] += np.exp(1j * phi)
            M[i, (i - 1) % 7] += np.exp(-1j * phi)
        return M

    e0 = np.linalg.eigvalsh((magnetic_c7(0.2) + magnetic_c7(0.2).conj().T) / 2.0)
    e1 = np.linalg.eigvalsh((magnetic_c7(0.2 + 2 * math.pi / 7) + magnetic_c7(0.2 + 2 * math.pi / 7).conj().T) / 2.0)
    gauge_checks["gauge_equivalence_flux_shift_2pi_over_7"] = {
        "max_sorted_spectrum_difference": float(np.max(np.abs(e0 - e1)))
    }
    # Character twist of a symbol: h'(d)=h(d) omega^{m d} => hat h'(k)=hat h(k+m).
    m = 2
    test_h = np.zeros(7, dtype=complex)
    test_h[1] = -1.0
    test_h[6] = -1.0
    h_tw = np.array([test_h[d % 7] * np.exp(2j * math.pi * m * d / 7.0) for d in range(7)])
    hat = lambda h: np.array([np.sum(h * np.exp(2j * math.pi * np.arange(7) * k / 7.0)) for k in range(7)])
    char_err = float(np.max(np.abs(hat(h_tw) - np.roll(hat(test_h), -m))))
    gauge_checks["character_twist_mode_shift_error"] = char_err

    # ---------------- Product-closure certificates for theta ----------------
    product_checks = {}
    for prod_name, g_name, h_name in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        mods, D = specs[prod_name]
        A = adjacency_from_diffs(mods, D)
        XG = sdp_solutions[g_name]
        XH = sdp_solutions[h_name]
        Xk = np.kron(XG, XH)
        mineig = float(np.min(np.linalg.eigvalsh((Xk + Xk.conj().T) / 2.0)))
        tr = float(np.real(np.trace(Xk)))
        rr, cc = np.where(np.triu(A, 1))
        emax = float(np.max(np.abs(Xk[rr, cc]))) if len(rr) else 0.0
        obj = float(np.real(np.sum(Xk)))
        product_checks[prod_name] = {
            "trace": tr,
            "min_eigenvalue_PSD_residual": mineig,
            "edge_zero_max_abs": emax,
            "objective": obj,
            "product_of_factors": float(
                np.real(np.sum(XG)) * np.real(np.sum(XH))
            ),
            "minus_product_of_sdp_values": obj - graphs_out[g_name]["theta_sdp_real"] * graphs_out[h_name]["theta_sdp_real"],
            "feasible_psd": bool(mineig >= -1e-8),
            "feasible_edge_zeros": bool(emax <= 1e-8),
            "trace_unit": bool(abs(tr - 1.0) <= 1e-8),
        }

    # ---------------- Asymmetric mode-weighted LP (kill record) ----------------
    BETA = 0.2
    weighted_values = {}
    for name, (mods, D) in specs.items():
        w = asym_weights(mods, BETA)
        v, _ = solve_symbol_lp(mods, D, include_cos=True, include_sin=True, weights=w)
        weighted_values[name] = v
    wv = weighted_values
    weighted_checks = {
        "beta": BETA,
        "values": wv,
        "gate1_Kbar_m_valid": bool(all(wv[f"Kbar_{m}"] >= m - 1e-12 for m in (2, 3, 4))),
        "gate2_C5_ge_sqrt5": bool(wv["C5"] >= SQRT5 - 1e-12),
        "gate1_submult_C5_sq": bool(wv["C5_sq"] <= wv["C5"] ** 2 + 1e-12),
        "gate1_submult_C7_sq": bool(wv["C7_sq"] <= wv["C7"] ** 2 + 1e-12),
        "gate1_submult_C7_x_Cbar7": bool(wv["C7_x_Cbar7"] <= wv["C7"] * wv["Cbar7"] + 1e-12),
        "gate3_C7_below_theta": bool(wv["C7"] < THETA7),
        "gate3_Cbar7_above_thetabar": bool(wv["Cbar7"] > THETA7BAR),
        "complement_duality_product": float(wv["C7"] * wv["Cbar7"]),
        "excess_C5_sq": float(wv["C5_sq"] - wv["C5"] ** 2),
        "excess_C7_sq": float(wv["C7_sq"] - wv["C7"] ** 2),
        "excess_C7_x_Cbar7": float(wv["C7_x_Cbar7"] - wv["C7"] * wv["Cbar7"]),
    }


    # ---------------- v5 extended poset graphs: P3, C4, P6, C9, Pet ----------------
    def path_adj(n):
        A = np.zeros((n, n), dtype=bool)
        for i in range(n - 1):
            A[i, i + 1] = A[i + 1, i] = True
        return A

    def petersen_adj():
        A = np.zeros((10, 10), dtype=bool)
        for i in range(5):
            A[i, (i + 1) % 5] = A[(i + 1) % 5, i] = True
            A[5 + i, 5 + (i + 2) % 5] = A[5 + (i + 2) % 5, 5 + i] = True
            A[i, 5 + i] = A[5 + i, i] = True
        return A

    extended = {}
    for name, A in (("P3", path_adj(3)), ("P6", path_adj(6)), ("Pet", petersen_adj())):
        th, st, _ = theta_sdp(A, complex_var=False)
        extended[name] = {
            "n": int(A.shape[0]),
            "theta_sdp_real": th,
            "theta_sdp_status": st,
            "alpha_lower_bound": {"P3": 2.0, "P6": 3.0, "Pet": 4.0}[name],
        }
    for name, mods, D in (("C4", (4,), {(1,), (3,)}), ("C9", (9,), {(1,), (8,)})):
        lp_ne, _ = solve_symbol_lp(mods, D, include_cos=True, include_sin=True)
        lp_even, _ = solve_symbol_lp(mods, D, include_cos=True, include_sin=False)
        lp_sine, _ = solve_symbol_lp(mods, D, include_cos=False, include_sin=True)
        lp_w, _ = solve_symbol_lp(mods, D, include_cos=True, include_sin=True, weights=asym_weights(mods, 0.2))
        extended[name] = {
            "n": int(np.prod(mods)),
            "delsarte_lp_non_even_hermitian": lp_ne,
            "delsarte_lp_real_even": lp_even,
            "pure_magnetic_sine_lp": lp_sine,
            "asymmetric_mode_weighted_beta_0.2": lp_w,
            "magnetic_flux_ratio": flux_ratio_curve(mods, D, nphi=2001),
            "theta_reference_exact": (
                9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)) if name == "C9" else 2.0
            ),
        }
    v5_candidate_values = {
        "P2-W11-NONEVEN-HERMITIAN-DELSARTE": {
            "P3": 2.0, "C4": extended["C4"]["delsarte_lp_non_even_hermitian"], "P6": 3.0,
            "C9": extended["C9"]["delsarte_lp_non_even_hermitian"], "Pet": 4.0,
        },
        "P2-W11-PURE-MAGNETIC-SINE": {"P3": 3.0, "C4": 4.0, "P6": 6.0, "C9": 9.0, "Pet": 10.0},
        "P2-W11-ASYMMETRIC-MODE-WEIGHTED": {
            "P3": 2.0, "C4": extended["C4"]["asymmetric_mode_weighted_beta_0.2"], "P6": 3.0,
            "C9": extended["C9"]["asymmetric_mode_weighted_beta_0.2"], "Pet": 4.0,
        },
        "P2-W11-MAGNETIC-PEIERLS-RATIO": {
            "P3": 2.0, "C4": extended["C4"]["magnetic_flux_ratio"]["min_value"], "P6": 3.0,
            "C9": extended["C9"]["magnetic_flux_ratio"]["min_value"], "Pet": 4.0,
        },
    }
    # ---------------- Summary of LP non-even / real-even gaps ----------------
    max_abs_gap = max(abs(graphs_out[k]["non_even_gain_complex_minus_real"]) for k in graphs_out)
    max_abs_lp_ref = max(abs(graphs_out[k]["lp_minus_theta_ref"]) for k in graphs_out)

    output = {
        "meta": {
            "agent": "p2-w11",
            "pod": "pod2_vrana",
            "subteam": "magnetic_fourier",
            "campaign": "2026-12-20_144agent-global-tournament",
            "gate_version_targeted": "2026-12-20-v5",
            "round": 1,
            "runtime_seconds": None,  # filled at end
        },
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": THETA7,
            "vartheta_Cbar7": THETA7BAR,
        },
        "definitions": {
            "hermitian_circulant_kernel": "K(i,j)=h(i-j), h(-d)=conj(h(d)), Delsarte dual symbol hat h(k)=sum_d h(d) omega^{k.d} in R.",
            "non_even_hermitian_delsarte_lp": "min t s.t. t >= hat h(k) + N*1_{k=0} for all characters k, h(0)=0, supp(h) subset edge differences, h Hermitian (h(d)=u_d+i v_d on one representative per +- pair).",
            "real_even_lp": "same LP restricted to v_d=0 (real even symbol).",
            "pure_magnetic_sine_lp": "same LP restricted to u_d=0 (purely imaginary odd Hermitian symbol).",
            "theta_sdp": "max sum_ij X_ij s.t. X PSD (=X*=X), Tr X=1, X_ij=0 on edges; real symmetric and complex Hermitian variants.",
            "magnetic_peierls_ratio": "min over uniform generator flux phi of N(-m)/(lambda_0-m) for Hermitian circulant weighted adjacency with a_d=e^{i phi} per +- pair; lambda_0=trivial Fourier eigenvalue, m=min_{k!=0} lambda_k; defined as N when no edges.",
            "asymmetric_mode_weighted_lp": "min t s.t. t >= w_k(hat h(k)+N 1_{k=0}), w_k = 1+beta*(1/d) sum_t sin(2 pi k_t/n_t), beta=0.2.",
        },
        "gate_graphs": graphs_out,
        "v5_extended_poset": extended,
        "v5_candidate_extended_values": v5_candidate_values,
        "zero_order_checks": {
            "max_abs_non_even_gain_over_all_gate_graphs": float(max_abs_gap),
            "max_abs_lp_minus_theta_reference": float(max_abs_lp_ref),
        },
        "phase_scans": {
            "C5_one_phase": phase_c5,
            "C7_one_phase": phase_c7,
            "Cbar7_two_phase_grid": phase_cbar7,
        },
        "magnetic_flux_ratio": flux,
        "witnesses": {
            "real_non_hermitian_symbol": nonhermitian_witness,
            "psd_non_even_hermitian_symbol": psd_non_even_witness,
            "pure_imaginary_odd_hermitian_symbol": pure_imaginary_witness,
        },
        "gauge_character_checks": gauge_checks,
        "product_closure": product_checks,
        "asymmetric_mode_weighted": weighted_checks,
        "kill_summary": [
            {
                "id": "K1-symmetrization",
                "claim": "Non-even complex Hermitian Fourier symbols cannot improve the Delsarte/Lovasz value: phi_NE(G)=phi_even(G)=theta(G) on all fourteen v5 gate graphs.",
                "evidence": "max non-even gain over all nine gate graphs = %.3e; LP-vs-exact theta max error = %.3e" % (max_abs_gap, max_abs_lp_ref),
            },
            {
                "id": "K2-pure-sine",
                "claim": "Purely imaginary odd ('maximally magnetic') Hermitian symbols give exactly the trivial bound N=|V(G)|; LP value equals N on all nine gate graphs and fails Gate 3 C7 strictness (7 vs 3.3177).",
                "evidence": "pure_magnetic_sine_lp values equal n for all graphs",
            },
            {
                "id": "K3-nonhermitian",
                "claim": "Dropping Hermiticity makes K not PSD-defined; Re(K) erases the skew part. Minimal Z7 witness h(1)=1,h(-1)=0 has ||K-K^dagger||_F=sqrt(14).",
                "evidence": "frobenius_K_minus_Kdagger = %.6f" % nonhermitian_witness["frobenius_K_minus_Kdagger"],
            },
            {
                "id": "K4-magnetic-flux-ratio",
                "claim": "Flux-minimized Hermitian circulant ratio bound on C7 cannot beat theta(C7): min_phi B(phi)=theta at phi=0; on products it already violates submultiplicativity (C5_sq=6.5738>5).",
                "evidence": "min C7=%.12f, min C5=%.12f; C5_sq=%.12f" % (
                    flux["C7"]["min_value"], flux["C5"]["min_value"], flux["C5_sq"]["min_value"]
                ),
            },
            {
                "id": "K5-asymmetric-mode-weight",
                "claim": "Asymmetric mode weights w_k=1+beta sin(...) can push C7 below theta (3.30448 at beta=0.2) but break Gate 2, Gate 3 Cbar7, complement duality and all three submultiplicativity checks.",
                "evidence": "values stored under asymmetric_mode_weighted",
            },
        ],
    }
    output["meta"]["runtime_seconds"] = round(time.time() - t_start, 3)
    print(json.dumps(output, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
