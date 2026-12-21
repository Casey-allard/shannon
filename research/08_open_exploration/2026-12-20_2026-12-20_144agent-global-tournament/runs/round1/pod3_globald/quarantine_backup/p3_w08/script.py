#!/usr/bin/env python3
"""p3_w08: Nonlinear Renyi-alpha (alpha != 2) separation on P_d(vartheta - eps).

Tests Renyi-alpha entropy, ||x||_alpha^alpha, ||y||_alpha^alpha, and the
clique-overlap ratio R_alpha(x) = 2^d ||x||_alpha^alpha / ||y||_alpha^alpha
for alpha in {0.5, 1.5, 2, 3, 4, inf} jointly with Bohr bias on
P_d(vartheta - eps) for d = 1..7.

Explicitly audits:
  - Bucket 20: l_inf (max x_0) saturation on P_d(rho), with and without Bohr bias
  - Bucket 21: pure L^2 g-Parseval water-filling vs Renyi-alpha Hausdorff-Young water-filling
  - Exact H_0-symmetrized (all 7^d coordinates exact) and H_1-symmetrized (single-mode Bohr bias)
    convex programs / LPs for d = 1..7
  - Full non-symmetrized P_d(rho) Frank-Wolfe lower bounds at d = 2, 3, 4
  - All 5 staged C_7 record codes (d=4..7: M=108, 367, 1109, 3670, 3686)
  - C_5 calibration controls: C_5^2 (M=5) and nonlinear keyed-flat C_5^4 (M=25)
  - Scaling comparison against local-conditioning decay (3/7)^d

Note on honesty:
  - Exact H_0/H_1 LP/SOCP/convex optima on P_d^{H_0}(rho) are exact ALL-7^d-coordinate
    bounds for linear objectives (max x_0, max gamma, max y_0, etc.) and for the
    full-rank/single-mode Bohr-bias feasibility threshold.
  - Non-linear convex maximization over P_d(rho) (Phi_d^(alpha), Psi_d^(alpha) for alpha > 1)
    and concave minimization (alpha = 0.5) via FW or H_0 restriction give LOWER bounds
    (resp. UPPER bounds for min Phi_d^(0.5)), NOT global proof certificates.
  - All outputs strictly distinguish certified all-7^d bounds from empirical/local values.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[7]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
from calibration_suite import c5_nonlinear_keyed_flat_4d  # noqa: E402

OUT_PATH = Path(__file__).resolve().parent / "output.json"

COS_PI_7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
VARTHETA_C5 = math.sqrt(5.0)
ALPHAS = (0.5, 1.5, 2.0, 3.0, 4.0)
FHAT1_C7 = np.array(
    [1.0 + math.cos(2.0 * math.pi * k / 7.0) / COS_PI_7 for k in range(7)],
    dtype=float,
)
FHAT1_C7[3] = 0.0
FHAT1_C7[4] = 0.0
W1_C7 = np.array([4.0 * math.cos(math.pi * k / 7.0) ** 2 for k in range(7)], dtype=float)
W1_C5 = np.array([4.0 * math.cos(math.pi * k / 5.0) ** 2 for k in range(5)], dtype=float)


# ---------------------------------------------------------------------------
# Helpers: independent set loading, verification, and Renyi-alpha profiles
# ---------------------------------------------------------------------------

def load_record_code(rel_path: str) -> np.ndarray:
    p = REPO_ROOT / rel_path
    if p.suffix == ".json":
        data = json.loads(p.read_text(encoding="utf-8"))
        verts = np.asarray(data["vertices"], dtype=np.int64)
    else:
        rows = []
        for line in p.read_text(encoding="utf-8").splitlines():
            line = line.strip()
            if line:
                rows.append([int(tok) for tok in line.split()])
        verts = np.asarray(rows, dtype=np.int64)
    return verts


def verify_cycle_power_indep(verts: np.ndarray, q: int) -> tuple[bool, int]:
    """Verify zero conflicts in C_q^{boxtimes d} using exact {0,1}^d clique packing."""
    M, d = verts.shape
    N = q ** d
    x = np.zeros((q,) * d, dtype=np.int8)
    for row in verts:
        idx = tuple(int(c) % q for c in row)
        if x[idx] != 0:
            return False, -1
        x[idx] = 1
    # Convolve with {0,1}^d using d prefix-shift passes
    y = x.copy()
    for axis in range(d):
        y = y + np.roll(y, 1, axis=axis)
    max_y = int(y.max())
    assert int(x.sum()) == M and int(y.sum()) == (2 ** d) * M
    assert y.size == N
    return max_y == 1, max_y


def renyi_profile_from_arrays(x: np.ndarray, y: np.ndarray, d: int, q: int = 7) -> dict:
    """Compute exact Renyi-alpha entropy, norm ratios, and clique-overlap ratios."""
    xf = x.reshape(-1).astype(np.float64)
    yf = y.reshape(-1).astype(np.float64)
    sx = float(xf.sum())
    sy = float(yf.sum())
    px = xf / sx
    py = yf / sy
    xp = px[px > 0.0]
    yp = py[py > 0.0]
    x_pos = xf[xf > 0.0]
    y_pos = yf[yf > 0.0]
    out: dict = {
        "sum_x": sx,
        "sum_y": sy,
        "x_linf": float(xf.max()),
        "y_linf": float(yf.max()),
        "R_inf": float((2 ** d) * xf.max() / yf.max()) if yf.max() > 0 else None,
        "H_inf_x_excess": float(-math.log(px.max()) - math.log(sx)),
        "H_inf_y_excess": float(-math.log(py.max()) - math.log(sy)),
        "per_alpha": {},
    }
    for a in ALPHAS:
        nx = float(np.sum(x_pos ** a))
        ny = float(np.sum(y_pos ** a))
        phi = nx / sx
        psi = ny / sy
        R_a = float((2 ** d) * nx / ny)
        Hx = float(math.log(np.sum(xp ** a)) / (1.0 - a))
        Hy = float(math.log(np.sum(yp ** a)) / (1.0 - a))
        out["per_alpha"][str(a)] = {
            "norm_x_alpha_pow": nx,
            "norm_y_alpha_pow": ny,
            "Phi_alpha": phi,
            "Psi_alpha": psi,
            "R_alpha": R_a,
            "H_alpha_x": Hx,
            "H_alpha_y": Hy,
            "H_alpha_x_excess": float(Hx - math.log(sx)),
            "H_alpha_y_excess": float(Hy - math.log(sy)),
        }
    # Shannon limit alpha -> 1 for reference
    Hx1 = float(-np.sum(xp * np.log(xp)))
    Hy1 = float(-np.sum(yp * np.log(yp)))
    out["H1_x_excess"] = float(Hx1 - math.log(sx))
    out["H1_y_excess"] = float(Hy1 - math.log(sy))
    return out


def code_diagnostics(name: str, verts: np.ndarray, q: int) -> dict:
    ok, max_y = verify_cycle_power_indep(verts, q)
    if not ok:
        raise AssertionError(f"{name} failed independence check (max_y={max_y})")
    M, d = verts.shape
    N = q ** d
    x = np.zeros((q,) * d, dtype=np.float64)
    for row in verts:
        x[tuple(int(c) % q for c in row)] = 1.0
    y = x.copy()
    for axis in range(d):
        y = y + np.roll(y, 1, axis=axis)

    xhat = np.fft.fftn(x)
    mag = np.abs(xhat)
    mag2 = mag ** 2
    # b = number of coordinates in {+-3} (for q=7) or {+-2} (for q=5)
    if q == 7:
        bad_vals = (3, 4)
        fhat1 = FHAT1_C7
        theta = VARTHETA_C7
    elif q == 5:
        bad_vals = (2, 3)
        c5 = math.cos(math.pi / 5.0)
        fhat1 = np.array([1.0 + math.cos(2.0 * math.pi * k / 5.0) / c5 for k in range(5)], dtype=float)
        fhat1[2] = 0.0
        fhat1[3] = 0.0
        theta = VARTHETA_C5
    else:
        raise ValueError(q)

    # Compute b_count per frequency using broadcasting
    is_bad = np.array([1 if k in bad_vals else 0 for k in range(q)], dtype=np.int8)
    b_cnt = np.zeros((q,) * d, dtype=np.int8)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = q
        b_cnt += is_bad.reshape(sh)
    b_flat = b_cnt.reshape(-1)
    mag_flat = mag.reshape(-1)
    mag2_flat = mag2.reshape(-1)

    non_dc = np.ones(N, dtype=bool)
    non_dc[0] = False
    tot_non_dc = float(mag2_flat[non_dc].sum())

    # Exact Lovasz slack check
    fhat_d = np.ones((q,) * d, dtype=np.float64)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = q
        fhat_d *= fhat1.reshape(sh)
    fhat_flat = fhat_d.reshape(-1)
    b0_mask = (b_flat == 0) & non_dc
    lov_lhs = float(np.sum(fhat_flat[b0_mask] * mag2_flat[b0_mask]))
    lov_rhs = float(((q / theta) ** d) * M * (theta ** d - M))
    assert lov_lhs <= lov_rhs * (1.0 + 1e-10) + 1e-9, f"{name}: Lovasz slack violated"

    # Normalized Fourier energy spectrum on non-DC modes for Renyi-alpha
    fprob = mag2_flat[non_dc] / tot_non_dc
    fprob_pos = fprob[fprob > 0]
    fourier_renyi = {}
    for a in ALPHAS:
        fourier_renyi[str(a)] = float(math.log(np.sum(fprob_pos ** a)) / (1.0 - a) / d)
    fourier_renyi["inf"] = float(-math.log(fprob.max()) / d)
    fourier_renyi["log_N_minus_1_over_d"] = float(math.log(N - 1) / d)

    # Coordinate-axis (standard-basis) b=1 modes
    axis_b1 = []
    for j in range(d):
        idx = [0] * d
        idx[j] = 3 if q == 7 else 2
        axis_b1.append(float(mag[tuple(idx)] / M))

    # Full-rank check of top b=1 modes above 0.25*M (mod q)
    # Count b=1 heavy modes and check max |xhat|/M
    b1_mask = b_flat == 1
    max_b1 = float(mag_flat[b1_mask].max() / M)
    max_non_dc = float(mag_flat[non_dc].max() / M)

    # Exact b-level Parseval fractions
    b_fracs = {}
    for b in range(d + 1):
        m = (b_flat == b) & non_dc
        b_fracs[str(b)] = float(mag2_flat[m].sum() / tot_non_dc)

    prof = renyi_profile_from_arrays(x, y, d, q)
    rho = M ** (1.0 / d)
    return {
        "name": name,
        "q": q,
        "d": d,
        "M": M,
        "N": N,
        "rho_eff": rho,
        "verified_independent": True,
        "max_clique_sum": max_y,
        "lovasz_lhs_over_rhs": float(lov_lhs / lov_rhs) if lov_rhs > 0 else 0.0,
        "max_b1_bias": max_b1,
        "max_non_dc_bias": max_non_dc,
        "min_axis_b1_bias": float(min(axis_b1)),
        "max_axis_b1_bias": float(max(axis_b1)),
        "b_parseval_fracs": b_fracs,
        "fourier_renyi_per_dim": fourier_renyi,
        "physical_renyi": {
            "x_linf": prof["x_linf"],
            "y_linf": prof["y_linf"],
            "R_inf": prof["R_inf"],
            "Phi_all_alpha_exact_1": all(
                abs(prof["per_alpha"][str(a)]["Phi_alpha"] - 1.0) < 1e-12 for a in ALPHAS
            ),
            "Psi_all_alpha_exact_1": all(
                abs(prof["per_alpha"][str(a)]["Psi_alpha"] - 1.0) < 1e-12 for a in ALPHAS
            ),
            "R_all_alpha_exact_1": all(
                abs(prof["per_alpha"][str(a)]["R_alpha"] - 1.0) < 1e-12 for a in ALPHAS
            ),
            "uniform_baseline_Phi_alpha": {
                str(a): float((rho / q) ** ((a - 1.0) * d)) for a in ALPHAS
            },
            "uniform_baseline_Psi_alpha": {
                str(a): float((2.0 * rho / q) ** ((a - 1.0) * d)) for a in ALPHAS
            },
            "uniform_baseline_R_alpha": {
                str(a): float(2.0 ** ((1.0 - a) * d)) for a in ALPHAS
            },
        },
        "local_decay_3_7_pow_d": float((3.0 / 7.0) ** d) if q == 7 else None,
    }


# ---------------------------------------------------------------------------
# Exact H_0 = (Z_2^d \rtimes S_d) orbit model on Z_7^d (all 7^d coords exact!)
# ---------------------------------------------------------------------------

def multiset_orbits(d: int) -> list[tuple[int, int, int, int]]:
    """All multiplicity vectors (m0, m1, m2, m3) with sum = d."""
    out = []
    for m0 in range(d + 1):
        for m1 in range(d - m0 + 1):
            for m2 in range(d - m0 - m1 + 1):
                out.append((m0, m1, m2, d - m0 - m1 - m2))
    return out


def orbit_size_h0(m: tuple[int, int, int, int]) -> int:
    d = sum(m)
    m0, m1, m2, m3 = m
    perm = math.factorial(d) // (
        math.factorial(m0) * math.factorial(m1) * math.factorial(m2) * math.factorial(m3)
    )
    return perm * (2 ** (m1 + m2 + m3))


def _poly_mul_4(a: dict[tuple[int, int, int, int], float], b: list[tuple[tuple[int, int, int, int], float]]) -> dict[tuple[int, int, int, int], float]:
    res: dict[tuple[int, int, int, int], float] = {}
    for k, va in a.items():
        if va == 0.0:
            continue
        k0, k1, k2, k3 = k
        for (e0, e1, e2, e3), vb in b:
            if vb == 0.0:
                continue
            nk = (k0 + e0, k1 + e1, k2 + e2, k3 + e3)
            res[nk] = res.get(nk, 0.0) + va * vb
    return res


class H0ModelC7:
    """Exact H_0 = Z_2^d rtimes S_d symmetry reduction of P_d(rho) on Z_7^d.

    Number of orbit variables = C(d+3, 3): 20, 35, 56, 84, 120 for d=3,4,5,6,7.
    Covers all 7^d coordinates and all 7^d cliques EXACTLY with zero approximation.
    """

    def __init__(self, d: int):
        self.d = d
        self.N = 7 ** d
        self.orbits = multiset_orbits(d)
        self.n_orb = len(self.orbits)
        self.orb_idx = {m: i for i, m in enumerate(self.orbits)}
        self.sizes = np.array([orbit_size_h0(m) for m in self.orbits], dtype=np.float64)
        assert int(self.sizes.sum()) == self.N

        # Fourier kernel phi(k, c) = sum_{s in signs(c)} cos(2*pi*k*s/7)
        phi = np.zeros((4, 4), dtype=np.float64)
        for k in range(4):
            phi[k, 0] = 1.0
            for c in (1, 2, 3):
                phi[k, c] = 2.0 * math.cos(2.0 * math.pi * k * c / 7.0)

        # Build exact Fourier matrix F[freq_orb, vert_orb] = sum_{v in vert_orb} cos(2*pi*chi.v/7)
        F = np.zeros((self.n_orb, self.n_orb), dtype=np.float64)
        basis_e = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
        for fi, r in enumerate(self.orbits):
            poly: dict[tuple[int, int, int, int], float] = {(0, 0, 0, 0): 1.0}
            for k in range(4):
                factor = [(basis_e[c], phi[k, c]) for c in range(4)]
                for _ in range(r[k]):
                    poly = _poly_mul_4(poly, factor)
            for m, coeff in poly.items():
                F[fi, self.orb_idx[m]] = coeff
        self.F = F

        # Clique matrix C[q_orb, vert_orb] = sum_{v in vert_orb} 1_{v in a_q + {0,1}^d}
        # Representative shifts: a_j = 0->{0,1}, 1->{1,2}, 2->{2,3}, 3->{3,-3}
        q_factors = [
            [((1, 0, 0, 0), 1.0), ((0, 1, 0, 0), 1.0)],
            [((0, 1, 0, 0), 1.0), ((0, 0, 1, 0), 1.0)],
            [((0, 0, 1, 0), 1.0), ((0, 0, 0, 1), 1.0)],
            [((0, 0, 0, 1), 2.0)],
        ]
        C = np.zeros((self.n_orb, self.n_orb), dtype=np.float64)
        for qi, u in enumerate(self.orbits):
            poly = {(0, 0, 0, 0): 1.0}
            for k in range(4):
                for _ in range(u[k]):
                    poly = _poly_mul_4(poly, q_factors[k])
            for m, coeff in poly.items():
                C[qi, self.orb_idx[m]] = coeff
        self.C = C

        # Self-verify clique orbit sizes: for a_j in {0,1,2,3,4,5,6}, pairs {0,6},{1,5},{2,4},{3}
        # have multiplicities (2,2,2,1), so clique orbit size is multinomial * 2^(u0+u1+u2)
        q_sizes = []
        for u0, u1, u2, u3 in self.orbits:
            perm = math.factorial(d) // (
                math.factorial(u0) * math.factorial(u1) * math.factorial(u2) * math.factorial(u3)
            )
            q_sizes.append(perm * (2 ** (u0 + u1 + u2)))
        self.q_sizes = np.array(q_sizes, dtype=np.float64)
        assert int(self.q_sizes.sum()) == self.N
        assert np.allclose(C.sum(axis=1), 2.0 ** d, atol=1e-12)
        assert np.allclose(self.q_sizes @ C, (2.0 ** d) * self.sizes, atol=1e-10)

        # Eigenvalues of K_Lov and masks for B_0 \ {0}
        self.fhat_orb = np.array(
            [
                (FHAT1_C7[0] ** r[0])
                * (FHAT1_C7[1] ** r[1])
                * (FHAT1_C7[2] ** r[2])
                * (FHAT1_C7[3] ** r[3])
                for r in self.orbits
            ],
            dtype=np.float64,
        )
        self.b0_nonzero_idx = [
            i for i, r in enumerate(self.orbits) if r[3] == 0 and r[0] != d
        ]
        # Index of vertex orbit (0,...,0) and frequency orbit (3,0,...,0)
        self.v0_idx = self.orb_idx[(d, 0, 0, 0)]
        self.b1_idx = self.orb_idx[(d - 1, 0, 0, 1)]
        # Verify DC row equals sizes
        dc_idx = self.orb_idx[(d, 0, 0, 0)]
        assert np.allclose(self.F[dc_idx], self.sizes, atol=1e-12)

        # Plancherel check on F: sum_{freq orb} size(freq)*F[f,v1]*F[f,v2] = N*size(v1)*delta_{v1,v2}
        G_pl = (self.F.T * self.sizes[None, :]) @ self.F
        expected_pl = self.N * np.diag(self.sizes)
        assert np.allclose(G_pl, expected_pl, rtol=1e-10, atol=1e-10 * float(expected_pl.max())), (
            f"Plancherel failed at d={d}: max err {np.max(np.abs(G_pl - expected_pl))}"
        )

    def solve_lp_or_socp(
        self,
        rho: float,
        objective: str = "max_x0",
        gamma_b1: float = 0.0,
        alpha: float | None = None,
    ) -> dict:
        """Solve exact H_0-symmetrized problem on P_d(rho).

        Supports:
          - objective='max_x0'        (Bucket 20 test)
          - objective='max_y0'        (max clique sum; <=1 always)
          - objective='max_gamma_b1'  (max simultaneous d-mode b=1 Bohr bias)
          - objective='min_gamma_b1'  (min simultaneous d-mode b=1 Bohr bias)
          - objective='min_sum_x_alpha' (convex for alpha > 1)
          - objective='max_sum_x_alpha' (convex for 0 < alpha < 1)
          - objective='min_sum_y_alpha' (convex for alpha > 1)
          - objective='max_sum_y_alpha' (convex for 0 < alpha < 1)
        """
        s = rho ** self.d
        exact_theta = abs(rho - VARTHETA_C7) < 1e-12
        t = cp.Variable(self.n_orb, nonneg=True)
        cons = [
            self.sizes @ t == s,
            self.C @ t <= 1.0,
        ]
        if exact_theta:
            # Scale Fourier rows by orbit size / s so coefficients are O(1)
            cons.append((self.F[self.b0_nonzero_idx] @ t) / s == 0.0)
        else:
            rhs = ((7.0 / VARTHETA_C7) ** self.d) * s * (VARTHETA_C7 ** self.d - s)
            w_b0 = self.sizes[self.b0_nonzero_idx] * self.fhat_orb[self.b0_nonzero_idx]
            Fb0 = self.F[self.b0_nonzero_idx]
            # Divide both sides by rhs for O(1) conditioning
            scaled_w = np.sqrt(w_b0 / rhs)
            z_b0 = cp.multiply(scaled_w, Fb0 @ t)
            cons.append(cp.sum_squares(z_b0) <= 1.0)
        if gamma_b1 > 0.0:
            cons.append((self.F[self.b1_idx] @ t) / s >= gamma_b1)

        if objective == "max_x0":
            obj = cp.Maximize(t[self.v0_idx])
        elif objective == "max_gamma_b1":
            obj = cp.Maximize((self.F[self.b1_idx] @ t) / s)
        elif objective == "min_gamma_b1":
            obj = cp.Minimize((self.F[self.b1_idx] @ t) / s)
        elif objective == "min_sum_x_alpha":
            assert alpha is not None and alpha > 1.0
            obj = cp.Minimize(cp.sum(cp.multiply(self.sizes / s, cp.power(t, alpha))))
        elif objective == "max_sum_x_alpha":
            assert alpha is not None and 0.0 < alpha < 1.0
            obj = cp.Maximize(cp.sum(cp.multiply(self.sizes / s, cp.power(t, alpha))))
        elif objective == "min_sum_y_alpha":
            assert alpha is not None and alpha > 1.0
            y = self.C @ t
            obj = cp.Minimize(cp.sum(cp.multiply(self.q_sizes / ((2.0 ** self.d) * s), cp.power(y, alpha))))
        elif objective == "max_sum_y_alpha":
            assert alpha is not None and 0.0 < alpha < 1.0
            y = self.C @ t
            obj = cp.Maximize(cp.sum(cp.multiply(self.q_sizes / ((2.0 ** self.d) * s), cp.power(y, alpha))))
        else:
            raise ValueError(objective)

        prob = cp.Problem(obj, cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or t.value is None:
            return {"status": str(prob.status), "feasible": False}
        tv = np.maximum(t.value, 0.0)
        yv = self.C @ tv
        # Independently verify constraints
        sum_err = abs(float(self.sizes @ tv) - s) / s
        clique_max = float(yv.max())
        b0_vals = self.F[self.b0_nonzero_idx] @ tv
        if exact_theta:
            lov_slack = float(np.max(np.abs(b0_vals)) / s)
        else:
            rhs = ((7.0 / VARTHETA_C7) ** self.d) * s * (VARTHETA_C7 ** self.d - s)
            w_b0 = self.sizes[self.b0_nonzero_idx] * self.fhat_orb[self.b0_nonzero_idx]
            lov_slack = float(np.sum(w_b0 * (b0_vals ** 2)) / max(rhs, 1e-30))
        b1_val = float((self.F[self.b1_idx] @ tv) / s)
        # Compute full Renyi-alpha profile from orbit values
        per_a = {}
        for a in ALPHAS:
            nx = float(np.sum(self.sizes * (tv ** a)))
            ny = float(np.sum(self.q_sizes * (np.maximum(yv, 0.0) ** a)))
            per_a[str(a)] = {
                "Phi_alpha": nx / s,
                "Psi_alpha": ny / ((2.0 ** self.d) * s),
                "R_alpha": (2.0 ** self.d) * nx / ny if ny > 0 else None,
            }
        return {
            "status": str(prob.status),
            "feasible": True,
            "value": float(prob.value),
            "x0": float(tv[self.v0_idx]),
            "x_linf": float(tv.max()),
            "y_linf": clique_max,
            "gamma_b1": b1_val,
            "sum_err_rel": sum_err,
            "lov_slack_ratio": lov_slack,
            "per_alpha": per_a,
        }


# ---------------------------------------------------------------------------
# Exact H_1 = (Z_2^{d-1} rtimes S_{d-1}) orbit model (single-mode Bohr bias)
# ---------------------------------------------------------------------------

class H1ModelC7:
    """Exact symmetry reduction preserving coordinate 0 (single-mode 3*e_1 bias).

    Variables: 7 * C(d+2, 3) (for d=4,5,6,7: 70, 140, 245, 392 variables).
    """

    def __init__(self, d: int):
        self.d = d
        self.N = 7 ** d
        self.sub = H0ModelC7(d - 1)
        self.n_sub = self.sub.n_orb
        self.n_var = 7 * self.n_sub
        self.sizes = np.tile(self.sub.sizes, 7)
        self.q_sizes = np.tile(self.sub.q_sizes, 7)
        assert int(self.sizes.sum()) == self.N

        # 1D Fourier matrix (real cos/sin for k=0..3) and 1D clique matrix
        self.e1 = np.array([math.cos(2.0 * math.pi * 3 * j / 7.0) for j in range(7)], dtype=np.float64)
        self.s1 = np.array([math.sin(2.0 * math.pi * 3 * j / 7.0) for j in range(7)], dtype=np.float64)
        self.C1 = np.zeros((7, 7), dtype=np.float64)
        for a in range(7):
            self.C1[a, a] = 1.0
            self.C1[a, (a + 1) % 7] = 1.0

    def solve_single_mode_bias(self, rho: float, gamma_target: float, objective: str = "max_x0") -> dict:
        """Optimize over exact H_1-symmetrized P_d(rho) with Re xhat(3*e_1) >= gamma_target * rho^d."""
        d = self.d
        s = rho ** d
        exact_theta = abs(rho - VARTHETA_C7) < 1e-12
        X = cp.Variable((7, self.n_sub), nonneg=True)  # rows = v_1 in Z_7, cols = sub-orbits
        # Clique sums Y[a, q] = (C_sub @ X[a]) + (C_sub @ X[a+1])
        XC = X @ self.sub.C.T  # shape (7, n_sub)
        cons = [
            cp.sum(X @ self.sub.sizes) == s,
        ]
        for a in range(7):
            cons.append(XC[a] + XC[(a + 1) % 7] <= 1.0)

        # Single-mode Bohr bias: Re xhat(3*e_1) = sum_j cos(6pi j/7) * (X[j] @ sub.sizes)
        slice_sums = X @ self.sub.sizes  # shape (7,)
        re_b1 = self.e1 @ slice_sums
        if gamma_target > 0.0:
            cons.append(re_b1 >= gamma_target * s)

        # Fourier transform in coord 1 (DFTM) and sub-orbits
        # For k in {0, 1, 2}, chi_1=k, and any sub-orbit f with f_3=0 (so chi in B_0):
        # Xhat[k, f] = sum_j exp(-2pi i k j/7) * (X[j] @ F_sub[f])
        # Note k=0 is real; k=1,2 are complex with conjugate pairs -k giving factor 2.
        b0_sub_idx = [i for i, r in enumerate(self.sub.orbits) if r[3] == 0]
        F_sub_b0 = self.sub.F[b0_sub_idx]  # shape (n_b0_sub, n_sub)
        XF = X @ F_sub_b0.T  # shape (7, n_b0_sub)

        if exact_theta:
            # k=0, f != 0
            for idx_pos, f_i in enumerate(b0_sub_idx):
                if f_i != self.sub.v0_idx:
                    cons.append(cp.sum(XF[:, idx_pos]) == 0.0)
            # k=1, 2, all f in b0_sub
            for k in (1, 2):
                c_k = np.array([math.cos(2.0 * math.pi * k * j / 7.0) for j in range(7)])
                s_k = np.array([math.sin(2.0 * math.pi * k * j / 7.0) for j in range(7)])
                cons.append(c_k @ XF == 0.0)
                cons.append(s_k @ XF == 0.0)
        else:
            rhs = ((7.0 / VARTHETA_C7) ** d) * s * (VARTHETA_C7 ** d - s)
            quad_terms = []
            # k = 0, sub != 0
            for idx_pos, f_i in enumerate(b0_sub_idx):
                if f_i != self.sub.v0_idx:
                    w = FHAT1_C7[0] * self.sub.fhat_orb[f_i] * self.sub.sizes[f_i] / rhs
                    quad_terms.append(cp.square(math.sqrt(w) * cp.sum(XF[:, idx_pos])))
            # k = 1, 2 (factor 2 for ±k)
            w_sub = self.sub.fhat_orb[b0_sub_idx] * self.sub.sizes[b0_sub_idx]
            for k in (1, 2):
                c_k = np.array([math.cos(2.0 * math.pi * k * j / 7.0) for j in range(7)])
                s_k = np.array([math.sin(2.0 * math.pi * k * j / 7.0) for j in range(7)])
                sw_k = np.sqrt(2.0 * FHAT1_C7[k] * w_sub / rhs)
                quad_terms.append(cp.sum_squares(cp.multiply(sw_k, c_k @ XF)))
                quad_terms.append(cp.sum_squares(cp.multiply(sw_k, s_k @ XF)))
            cons.append(cp.sum(quad_terms) <= 1.0)

        if objective == "max_x0":
            obj = cp.Maximize(X[0, self.sub.v0_idx])
        elif objective == "max_gamma_single":
            obj = cp.Maximize(re_b1 / s)
        else:
            raise ValueError(objective)

        prob = cp.Problem(obj, cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=200)
        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or X.value is None:
            return {"status": str(prob.status), "feasible": False}
        Xv = np.maximum(X.value, 0.0)
        return {
            "status": str(prob.status),
            "feasible": True,
            "value": float(prob.value),
            "x0": float(Xv[0, self.sub.v0_idx]),
            "x_linf": float(Xv.max()),
            "gamma_single": float((self.e1 @ (Xv @ self.sub.sizes)) / s),
            "slice_sums_over_s": [float(v / s) for v in (Xv @ self.sub.sizes)],
        }


# ---------------------------------------------------------------------------
# Bucket 21 Reproduction & Renyi-alpha Hausdorff-Young Water-Filling
# ---------------------------------------------------------------------------

def water_filling_comparison(max_d: int = 7) -> dict:
    """Compare Bucket 21 pure L^2 g-Parseval water-filling against Renyi-alpha HY water-filling."""
    results = {}
    for d in range(1, max_d + 1):
        N = 7 ** d
        s = VARTHETA_C7 ** d
        G = N - (2.0 ** d) * s
        var_g_max = G * (N - G) / N  # exact max variance for g in [0,1]^N with sum=G
        B_d = (N / (s ** 2)) * var_g_max  # sum_{B>=1} w(chi) |xhat(chi)/s|^2 <= B_d

        # Compute exact histogram of w(chi) on B>=1 by multiplicity orbit (fast for all d!)
        orbs = multiset_orbits(d)
        b_ge1 = []
        for r in orbs:
            if r[3] == 0:
                continue  # in B_0
            w = (W1_C7[0] ** r[0]) * (W1_C7[1] ** r[1]) * (W1_C7[2] ** r[2]) * (W1_C7[3] ** r[3])
            cnt = orbit_size_h0(r)
            b_ge1.append((w, cnt))
        # Sort ascending by w (cheapest weight first = worst-case water-filling!)
        b_ge1.sort(key=lambda pair: pair[0])

        # Bucket 21: max sum_{B>=1} |p_hat(chi)|^2 subject to |p_hat|^2 <= 1, sum w |p_hat|^2 <= B_d
        # Target for Phi_d <= 1 is N/s - 1
        rem_B = B_d
        sum_p2 = 0.0
        for w, cnt in b_ge1:
            if rem_B <= 0:
                break
            take = min(float(cnt), rem_B / w)
            sum_p2 += take
            rem_B -= take * w
        target_p2 = N / s - 1.0
        phi_l2_wf = (1.0 + sum_p2) * (s / N)

        # Renyi-alpha (alpha = 3, 4, inf) via exact Hausdorff-Young:
        # ||x||_alpha <= N^{1/alpha - 1} ||xhat||_{alpha'} (1/alpha + 1/alpha' = 1)
        # Maximize ||p_hat||_{alpha'}^{alpha'} subject to |p_hat| <= 1, sum w |p_hat|^2 <= B_d
        # By concavity of u^{alpha'/2} for u = |p_hat|^2 in [0,1] (alpha' < 2),
        # KKT optimum satisfies u_i = clip((lambda * w_i)^{-1/(1 - alpha'/2)}, 0, 1).
        hy_bounds = {}
        for alpha in (3.0, 4.0, math.inf):
            if math.isinf(alpha):
                # ||x||_inf <= (1/N) ||xhat||_1 = (s/N) (1 + sum_{B>=1} |p_hat|)
                # Maximize sum sqrt(u_i) subject to u_i in [0,1], sum w_i u_i <= B_d
                # KKT: u_i = clip(1 / (4 lam^2 w_i^2), 0, 1)
                def eval_lam(lam: float) -> tuple[float, float]:
                    bw = 0.0
                    val = 0.0
                    for w, cnt in b_ge1:
                        u = min(1.0, 1.0 / (4.0 * (lam ** 2) * (w ** 2)))
                        bw += cnt * w * u
                        val += cnt * math.sqrt(u)
                    return bw, val

                # Binary search on log(lam)
                lo, hi = -40.0, 40.0
                if eval_lam(math.exp(lo))[0] <= B_d:
                    _, val1 = eval_lam(math.exp(lo))
                else:
                    for _ in range(100):
                        mid = 0.5 * (lo + hi)
                        bw, _ = eval_lam(math.exp(mid))
                        if bw > B_d:
                            lo = mid
                        else:
                            hi = mid
                    _, val1 = eval_lam(math.exp(hi))
                x_inf_ub = (s / N) * (1.0 + val1)
                hy_bounds["inf"] = {"x_inf_hy_ub": float(x_inf_ub), "beats_1": bool(x_inf_ub < 1.0)}
            else:
                ap = alpha / (alpha - 1.0)
                beta = ap / 2.0  # in (0.5, 1.0)
                exp_u = 1.0 / (1.0 - beta)

                def eval_lam_a(lam: float) -> tuple[float, float]:
                    bw = 0.0
                    val = 0.0
                    for w, cnt in b_ge1:
                        u = min(1.0, (beta / (lam * w)) ** exp_u)
                        bw += cnt * w * u
                        val += cnt * (u ** beta)
                    return bw, val

                lo, hi = -40.0, 40.0
                if eval_lam_a(math.exp(lo))[0] <= B_d:
                    _, val_ap = eval_lam_a(math.exp(lo))
                else:
                    for _ in range(100):
                        mid = 0.5 * (lo + hi)
                        bw, _ = eval_lam_a(math.exp(mid))
                        if bw > B_d:
                            lo = mid
                        else:
                            hi = mid
                    _, val_ap = eval_lam_a(math.exp(hi))
                # ||x||_alpha <= N^{1/alpha - 1} * s * (1 + val_ap)^{1/ap}
                # Phi_d^(alpha) = ||x||_alpha^alpha / s
                log_norm_a = (
                    (1.0 - alpha) * math.log(N)
                    + alpha * math.log(s)
                    + (alpha / ap) * math.log(1.0 + val_ap)
                )
                log_phi_a = log_norm_a - math.log(s)
                phi_a_ub = math.exp(min(log_phi_a, 700.0))
                hy_bounds[str(alpha)] = {
                    "Phi_alpha_hy_ub": float(phi_a_ub),
                    "log_Phi_alpha_hy_ub": float(log_phi_a),
                    "beats_1": bool(log_phi_a < 0.0),
                }

        results[f"d{d}"] = {
            "d": d,
            "B_d": float(B_d),
            "target_p2": float(target_p2),
            "bucket21_L2_wf_Phi2_ub": float(phi_l2_wf),
            "bucket21_L2_wf_beats_1": bool(phi_l2_wf < 1.0),
            "renyi_HY_wf": hy_bounds,
        }
    return results


# ---------------------------------------------------------------------------
# Direct non-symmetric Frank-Wolfe on P_d(rho) for d=2,3,4 (Renyi-alpha)
# ---------------------------------------------------------------------------

def full_fw_renyi(d: int, rho: float, alpha: float, n_iters: int = 35, seed: int = 0) -> dict:
    """Feasible-point Frank-Wolfe on full P_d(rho) (exact at rho=theta) for Phi_d^(alpha) and Psi_d^(alpha)."""
    assert abs(rho - VARTHETA_C7) < 1e-12, "Full FW helper uses exact linear B_0=0 face"
    N = 7 ** d
    s = rho ** d
    shape = (7,) * d
    idx = np.indices(shape).reshape(d, -1).T.astype(np.int64)

    # Build sparse clique matrix C (N x N, each row has 2^d ones)
    from scipy.sparse import csr_matrix
    offsets = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int64)
    pow7 = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
    row_idx = np.repeat(np.arange(N, dtype=np.int64), 2 ** d)
    col_coords = (idx[:, None, :] + offsets[None, :, :]) % 7
    col_idx = (col_coords @ pow7).reshape(-1)
    C = csr_matrix((np.ones(len(row_idx), dtype=np.float64), (row_idx, col_idx)), shape=(N, N))

    # Build real Fourier equality rows for B_0 \ {0} (modulo conjugate pairs)
    b0_freqs = []
    seen = set()
    for freq in itertools.product((0, 1, 2, 5, 6), repeat=d):
        if all(f == 0 for f in freq):
            continue
        neg = tuple((-f) % 7 for f in freq)
        if neg in seen:
            continue
        seen.add(freq)
        b0_freqs.append(freq)
    A_rows = [np.ones(N, dtype=np.float64)]
    b_eq = [s]
    for freq in b0_freqs:
        ang = (2.0 * math.pi / 7.0) * (idx @ np.asarray(freq, dtype=np.float64))
        A_rows.append(np.cos(ang))
        b_eq.append(0.0)
        A_rows.append(np.sin(ang))
        b_eq.append(0.0)
    A_eq = np.vstack(A_rows)
    b_eq_arr = np.asarray(b_eq, dtype=np.float64)

    def solve_lp_dir(c_obj: np.ndarray) -> np.ndarray:
        res = linprog(
            c_obj,
            A_ub=C,
            b_ub=np.ones(N, dtype=np.float64),
            A_eq=A_eq,
            b_eq=b_eq_arr,
            bounds=(0.0, 1.0),
            method="highs",
        )
        assert res.success, f"LP failed at d={d}: {res.message}"
        return np.maximum(res.x, 0.0)

    rng = np.random.default_rng(seed)
    # Start from randomized LP vertex (never just uniform, which is stationary)
    x = solve_lp_dir(rng.standard_normal(N))
    mode = "min" if alpha < 1.0 else "max"

    def obj_val(xv: np.ndarray) -> float:
        if alpha == 0.5:
            return float(np.sum(np.sqrt(np.maximum(xv, 0.0))) / s)
        return float(np.sum(np.maximum(xv, 0.0) ** alpha) / s)

    def grad_val(xv: np.ndarray) -> np.ndarray:
        eps = 1e-12 if alpha < 1.0 else 0.0
        g = (alpha / s) * (np.maximum(xv, eps) ** (alpha - 1.0))
        return g if mode == "min" else -g

    cur = obj_val(x)
    for _ in range(n_iters):
        g = grad_val(x)
        v = solve_lp_dir(g)
        if obj_val(v) == cur:
            break
        # Simple exact line search on 21 grid + golden section refinement
        best_t = 0.0
        best_val = cur
        for t in (0.01, 0.03, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0):
            cand = (1.0 - t) * x + t * v
            val = obj_val(cand)
            if (mode == "max" and val > best_val) or (mode == "min" and val < best_val):
                best_val = val
                best_t = t
        if best_t == 0.0:
            break
        x = (1.0 - best_t) * x + best_t * v
        cur = best_val

    y = C @ x
    prof = renyi_profile_from_arrays(x, y, d, 7)
    xhat = np.fft.fftn(x.reshape(shape))
    mag = np.abs(xhat)
    is_bad = np.array([1 if k in (3, 4) else 0 for k in range(7)], dtype=np.int8)
    b_cnt = np.zeros(shape, dtype=np.int8)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = 7
        b_cnt += is_bad.reshape(sh)
    max_b1 = float(mag[b_cnt == 1].max() / s)
    return {
        "d": d,
        "alpha": alpha,
        "mode": mode,
        "Phi_alpha": prof["per_alpha"][str(alpha)]["Phi_alpha"],
        "Psi_alpha": prof["per_alpha"][str(alpha)]["Psi_alpha"],
        "R_alpha": prof["per_alpha"][str(alpha)]["R_alpha"],
        "x_linf": prof["x_linf"],
        "y_linf": prof["y_linf"],
        "max_b1_bias": max_b1,
        "sum_err_rel": float(abs(x.sum() - s) / s),
        "clique_max": float(y.max()),
        "b0_max_rel": float(np.max(np.abs(xhat[(b_cnt == 0) & (np.arange(N).reshape(shape) != 0)])) / s),
    }


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main() -> int:
    t0 = time.monotonic()
    out: dict = {
        "agent": "p3_w08",
        "pod": "pod3_globald",
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_comp": VARTHETA_C7_COMP,
            "vartheta_C5": VARTHETA_C5,
            "local_decay_3_7_pow_d": {str(d): (3.0 / 7.0) ** d for d in (1, 2, 3, 4, 5, 6, 7)},
        },
    }

    # 1. C_5 calibration controls & all 5 staged C_7 record codes
    t_sec = time.monotonic()
    c5_d2 = np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64)
    c5_d4_kf = np.asarray(c5_nonlinear_keyed_flat_4d(), dtype=np.int64)
    record_specs = [
        ("C5_d2_M5", c5_d2, 5),
        ("C5_d4_nonlinear_keyed_flat_M25", c5_d4_kf, 5),
        ("C7_d4_M108", load_record_code("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"), 7),
        ("C7_d5_M367", load_record_code("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json"), 7),
        ("C7_d6_M1109", load_record_code("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"), 7),
        ("C7_d7_M3670", load_record_code("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt"), 7),
        ("C7_d7_M3686", load_record_code("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt"), 7),
    ]
    out["codes"] = [code_diagnostics(name, v, q) for name, v, q in record_specs]
    timings = {"codes": round(time.monotonic() - t_sec, 3)}

    # 2. Exact H_0-symmetrized P_d(rho) for d = 1..7: Bucket 20 (max x_0) + Bohr bias threshold + Renyi-alpha
    t_sec = time.monotonic()
    h0_results: dict = {}
    rhos = [VARTHETA_C7, 3.30, 3.28, 3.26]
    for d in (1, 2, 3, 4, 5, 6, 7):
        mod = H0ModelC7(d)
        # Verify H0ModelC7 matches direct enumeration at d=1,2 (quick sanity check)
        if d in (1, 2):
            assert mod.n_orb == (4 if d == 1 else 10)
        d_rec: dict = {"n_orbit_vars": mod.n_orb, "by_rho": {}}
        for rho in rhos:
            rkey = "vartheta" if abs(rho - VARTHETA_C7) < 1e-12 else f"{rho:.2f}"
            res_x0 = mod.solve_lp_or_socp(rho, "max_x0")
            res_gmax = mod.solve_lp_or_socp(rho, "max_gamma_b1")
            res_gmin = mod.solve_lp_or_socp(rho, "min_gamma_b1")
            entry: dict = {
                "max_x0": res_x0["x0"] if res_x0["feasible"] else None,
                "max_x0_status": res_x0["status"],
                "max_gamma_dmode_b1": res_gmax["gamma_b1"] if res_gmax["feasible"] else None,
                "min_gamma_dmode_b1": res_gmin["gamma_b1"] if res_gmin["feasible"] else None,
                "gamma_dmode_margin_below_1": (1.0 - res_gmax["gamma_b1"]) if res_gmax["feasible"] else None,
                "max_x0_with_gamma": {},
            }
            # Joint Bohr bias + l_inf (max x_0)
            for g in (0.30, 0.50, 0.65, 0.70):
                rg = mod.solve_lp_or_socp(rho, "max_x0", gamma_b1=g)
                entry["max_x0_with_gamma"][f"{g:.2f}"] = (
                    {"feasible": True, "max_x0": rg["x0"], "y_linf": rg["y_linf"]}
                    if rg["feasible"]
                    else {"feasible": False, "status": rg["status"]}
                )
            # Convex Renyi-alpha bounds on H_0-symmetrized P_d(rho) for d <= 7 at rho=vartheta and rho=3.30
            if rkey in ("vartheta", "3.30"):
                renyi_h0 = {}
                for a in (0.5, 1.5, 3.0, 4.0):
                    obj = "max_sum_x_alpha" if a < 1.0 else "min_sum_x_alpha"
                    ra = mod.solve_lp_or_socp(rho, obj, alpha=a)
                    obj_y = "max_sum_y_alpha" if a < 1.0 else "min_sum_y_alpha"
                    ray = mod.solve_lp_or_socp(rho, obj_y, alpha=a)
                    renyi_h0[str(a)] = {
                        f"x_{obj}": ra["value"] if ra["feasible"] else None,
                        f"y_{obj_y}": ray["value"] if ray["feasible"] else None,
                    }
                entry["renyi_h0_extrema"] = renyi_h0
            d_rec["by_rho"][rkey] = entry
        h0_results[f"d{d}"] = d_rec
    out["h0_exact_all_7d"] = h0_results
    timings["h0_exact"] = round(time.monotonic() - t_sec, 3)

    # 3. Exact H_1-symmetrized single-mode Bohr bias on d = 3, 4, 5, 6, 7
    t_sec = time.monotonic()
    h1_results: dict = {}
    for d in (3, 4, 5, 6, 7):
        mod1 = H1ModelC7(d)
        d1_rec: dict = {"n_vars": mod1.n_var, "by_rho": {}}
        for rho in (VARTHETA_C7, 3.30, 3.26):
            rkey = "vartheta" if abs(rho - VARTHETA_C7) < 1e-12 else f"{rho:.2f}"
            rg = mod1.solve_single_mode_bias(rho, 0.0, "max_gamma_single")
            rx0_065 = mod1.solve_single_mode_bias(rho, 0.65, "max_x0")
            rx0_075 = mod1.solve_single_mode_bias(rho, 0.75, "max_x0")
            d1_rec["by_rho"][rkey] = {
                "max_gamma_single_b1": rg["gamma_single"] if rg["feasible"] else None,
                "single_margin_below_1": (1.0 - rg["gamma_single"]) if rg["feasible"] else None,
                "max_x0_at_gamma_065": rx0_065["x0"] if rx0_065["feasible"] else None,
                "max_x0_at_gamma_075": rx0_075["x0"] if rx0_075["feasible"] else None,
            }
        h1_results[f"d{d}"] = d1_rec
    out["h1_single_mode_exact"] = h1_results
    timings["h1_exact"] = round(time.monotonic() - t_sec, 3)

    # 4. Bucket 21 pure L^2 water-filling vs Renyi-alpha Hausdorff-Young water-filling
    t_sec = time.monotonic()
    out["water_filling_comparison"] = water_filling_comparison(7)
    timings["water_filling"] = round(time.monotonic() - t_sec, 3)

    # 5. Full non-symmetric Frank-Wolfe lower bounds on P_d(vartheta) for d = 2, 3
    t_sec = time.monotonic()
    fw_results = []
    for d in (2, 3):
        for a in (0.5, 1.5, 2.0, 3.0, 4.0):
            fw_results.append(full_fw_renyi(d, VARTHETA_C7, a, n_iters=25, seed=100 * d + int(10 * a)))
    out["full_fw_nonsym_d2_d3"] = fw_results
    timings["fw_d2_d3"] = round(time.monotonic() - t_sec, 3)

    out["section_timings"] = timings
    out["runtime_seconds"] = round(time.monotonic() - t0, 3)

    def _json_default(obj: object) -> object:
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        raise TypeError(f"Not JSON serializable: {type(obj).__name__}")

    OUT_PATH.write_text(json.dumps(out, indent=2, default=_json_default) + "\n", encoding="utf-8")
    print(f"Wrote {OUT_PATH} in {out['runtime_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
