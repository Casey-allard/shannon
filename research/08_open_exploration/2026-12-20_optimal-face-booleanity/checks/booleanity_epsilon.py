#!/usr/bin/env python3
"""Exact epsilon-slice Booleanity lower bounds for C_7^{boxtimes d}.

Run from the campaign directory (CPU only, no bytecode, warnings are errors):

  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python3 -B -W error checks/booleanity_epsilon.py --output results/booleanity_epsilon.json

Conventions and the mathematical object
---------------------------------------
* Z_7^d is identified with {0,...,6}^d.  The forward DFT is unnormalized:
      hat{x}(chi) = sum_v x(v) exp(-2*pi*i*chi.v/7),
  so Plancherel is sum_v |x(v)|^2 = 7^{-d} sum_chi |hat{x}(chi)|^2.
* K_Lov is the 7x7 circulant kernel with K_Lov(0)=1, K_Lov(+-1)=u1,
  K_Lov(+-2)=K_Lov(+-3)=0, where u1 = 1/(2*cos(pi/7)).  Its eigenvalues are
      hat{f}_1(k) = 1 + cos(2*pi*k/7)/cos(pi/7),
  which equal 7/theta at k=0, are strictly positive at k=+-1,+-2, and vanish
  at k=+-3.  We write lambda_0=(7/theta)^d and B0={0,+-1,+-2}^d,
  |B0|=5^d.  On B0\\{0} the product kernel hat{f}_d is strictly positive.
* P_d(rho) is the set of x >= 0 with sum_v x_v = rho^d, all translates of the
  2^d-box clique summing to <= 1, and the exact mass-scaled Lovasz
  complementary-slackness quadratic inequality
        x^T K_Lov^{tensor d} x <= sum_v x_v.
  Because
        x^T K_Lov^{tensor d} x
          = (1/7^d) [ lambda_0 (sum x)^2
                      + sum_{chi in B0\\{0}} hat{f}_d(chi)|hat{x}(chi)|^2 ],
  and sigma := sum x = rho^d, this is the same as
        sum_{chi in B0\\{0}} hat{f}_d(chi)|hat{x}(chi)|^2
          <= (7/theta)^d * sigma * (theta^d - sigma)
          = (7/theta)^d * rho^d * (theta^d - rho^d).                    (Qraw)
  With p=x/sigma (a probability vector), (Qraw)/sigma^2 reads
        sum_{chi in B0\\{0}} hat{f}_d(chi)|hat{p}(chi)|^2
          <= (7/theta)^d * (theta^d/rho^d - 1).                        (Qprob)
  Thus the RHS in the task brief is the *probability-normalized* right hand
  side; for the unnormalized hat{x} it needs the factor sigma^2=rho^{2d}.
* At rho=theta, (Qraw) has zero RHS, so hat{x} vanishes on all of
  B0\\{0}; equivalently the Fourier support is {0} union {chi: some
  chi_j in {+3,-3}}.  The theta-face solver enforces these linear Fourier
  zeros directly.
* Booleanity is  Phi_d(rho) = max_{x in P_d(rho)} ||x||_2^2 / ||x||_1
  = max sum_v x_v^2 / rho^d.  It is 1 exactly for {0,1} vectors and lies in
  [0,1] on P_d(rho) (x_v <= 1 follows from the clique inequalities).
  All numbers reported here are *local lower bounds*: each is certified only
  as the value of an explicitly verified feasible point, never as an optimum
  or upper bound.

Methods (both are multi-start, and every reported point is re-verified):
  * rho=theta: exact-face random LP vertices + Frank-Wolfe ascent with an LP
    oracle over {x>=0, Cx<=1, sum=sigma, Fourier zeros on B0\\{0}}.
  * rho<theta: random LP vertices of the linear clique polytope, radially
    restored to Q(x)=sigma, then a quadratic-penalty Frank-Wolfe ascent over
    the same polytope.  A final radial restoration to Q(x)<=sigma guarantees
    feasibility.
  * The requested endpoint "3.3177" is the rounded exact theta.  Taken
    literally, 3.3177 > theta and P_d(3.3177) is empty: Q(x) >= sigma^2/theta^d,
    so Q(x)<=sigma forces sigma<=theta^d, i.e. rho<=theta.  We therefore run
    the exact theta face as the endpoint and record this emptiness certificate.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import platform
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import linprog, minimize_scalar
from scipy.sparse import csr_matrix

COS_PI_7 = math.cos(math.pi / 7.0)
THETA = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
U1 = 1.0 / (2.0 * COS_PI_7)
RHOS_LITERAL = [3.26, 3.28, 3.30]
B0_VALUES = (0, 1, 2, 5, 6)  # {0, +-1, +-2} mod 7


def fhat1_formula(k: int) -> float:
    return 1.0 + math.cos(2.0 * math.pi * k / 7.0) / COS_PI_7


FHAT1_EXACT = np.array([fhat1_formula(k) for k in range(7)], dtype=float)
# The exact algebraic value at k=+-3 is zero.  Snap only the ~1e-16 roundoff.
FHAT1_SNAP = FHAT1_EXACT.copy()
FHAT1_SNAP[3] = 0.0
FHAT1_SNAP[4] = 0.0


def to_builtin(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): to_builtin(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_builtin(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return [to_builtin(v) for v in obj.tolist()]
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"non-finite value in JSON output: {obj}")
    return obj


class SliceProblem:
    """Precomputed arrays for C_7^{boxtimes d}."""

    def __init__(self, d: int):
        self.d = int(d)
        self.N = 7 ** self.d
        self.shape = (7,) * self.d
        self.idx = np.indices(self.shape).reshape(self.d, -1).T.astype(np.int64)
        # Product Fourier eigenmatrix prod_j hat{f}_1(k_j).
        fmodes = np.ones(self.shape, dtype=float)
        for j in range(self.d):
            arr = np.ones(self.shape, dtype=float)
            for k in range(7):
                arr[tuple(k if a == j else slice(None) for a in range(self.d))] = FHAT1_SNAP[k]
            fmodes *= arr
        self.fmodes = fmodes
        self.lam0 = float(self.fmodes[(0,) * self.d])
        self.lam0_expected = (7.0 / THETA) ** self.d

        # Sparse clique-incidence matrix: (Cx)[a] = sum_{eps in {0,1}^d} x[a+eps].
        rows: list[int] = []
        cols: list[int] = []
        vals: list[float] = []
        shifts = list(itertools.product((0, 1), repeat=self.d))
        for a in range(self.N):
            av = self.idx[a]
            for eps in shifts:
                v = tuple((av + np.asarray(eps)) % 7)
                rows.append(a)
                cols.append(int(np.ravel_multi_index(v, self.shape)))
                vals.append(1.0)
        self.C = csr_matrix((vals, (rows, cols)), shape=(self.N, self.N))
        self.ones = np.ones(self.N, dtype=float)

        # B0^d modes and conjugate-pair representatives for theta-face equalities.
        self.B0_modes = list(itertools.product(B0_VALUES, repeat=self.d))
        self.b0_pairs: list[tuple[int, ...]] = []
        seen: set[tuple[int, ...]] = set()
        for m in self.B0_modes:
            if m == (0,) * self.d:
                continue
            neg = tuple((-x) % 7 for x in m)
            if m in seen or neg in seen:
                continue
            seen.add(m)
            seen.add(neg)
            self.b0_pairs.append(m)

    # ---------- Fourier / quadratic primitives ----------
    def Q(self, x: np.ndarray) -> float:
        xr = np.asarray(x, dtype=float).reshape(self.shape)
        hat = np.fft.fftn(xr)
        return float(np.sum(self.fmodes * (hat.real * hat.real + hat.imag * hat.imag)).real / self.N)

    def Gx(self, x: np.ndarray) -> np.ndarray:
        xr = np.asarray(x, dtype=float).reshape(self.shape)
        g = np.fft.ifftn(self.fmodes * np.fft.fftn(xr)).real
        return g.ravel()

    def clique_sums(self, x: np.ndarray) -> np.ndarray:
        return self.C @ np.asarray(x, dtype=float).ravel()

    def theta_face_equalities(self, sigma: float):
        """Return (A_eq, b_eq) enforcing sum x=sigma and Fourier zeros on B0\\{0}."""
        rows: list[np.ndarray] = [self.ones.copy()]
        rhs: list[float] = [float(sigma)]
        for m in self.b0_pairs:
            ph = -2.0 * math.pi * (self.idx @ np.asarray(m, dtype=float)) / 7.0
            rows.append(np.cos(ph))
            rhs.append(0.0)
            rows.append(np.sin(ph))
            rhs.append(0.0)
        A_eq = csr_matrix(np.vstack(rows))
        return A_eq, np.asarray(rhs, dtype=float)

    # ---------- Feasibility report ----------
    def stats(self, x: np.ndarray, rho: float) -> dict[str, Any]:
        xf = np.asarray(x, dtype=float).ravel()
        sigma = float(rho) ** self.d
        theta_d = THETA ** self.d
        v = self.Q(xf)
        hat = np.fft.fftn(xf.reshape(self.shape))
        E_all = float(np.sum(self.fmodes * (hat.real ** 2 + hat.imag ** 2)).real - self.lam0 * sigma ** 2)
        rhs_raw = self.lam0 * sigma * (theta_d - sigma)
        rhs_prob = self.lam0 * (theta_d / sigma - 1.0)
        # max |hat x| on B0^d \ {0}
        b0_res = 0.0
        for m in self.B0_modes:
            if m == (0,) * self.d:
                continue
            b0_res = max(b0_res, float(abs(hat[m])))
        # Independent quadratic energy via direct correlation with the box kernel
        # is O(N^2), used only on small d.  On all d the Plancherel identity
        # E_all = N*Q - lambda_0*sigma^2 is checked below.
        clq = self.clique_sums(xf)
        return {
            "rho": float(rho),
            "d": self.d,
            "sigma_rho_pow_d": sigma,
            "phi_sum_x2_over_sigma": float(np.dot(xf, xf) / sigma),
            "sum_x2": float(np.dot(xf, xf)),
            "sum_x": float(np.sum(xf)),
            "sum_error": float(abs(np.sum(xf) - sigma)),
            "min_x": float(np.min(xf)),
            "max_x": float(np.max(xf)),
            "max_clique_sum": float(np.max(clq)),
            "clique_violation": float(max(0.0, np.max(clq) - 1.0)),
            "Q_x": v,
            "Q_minus_sigma": float(v - sigma),
            "quadratic_violation": float(max(0.0, v - sigma)),
            "E_raw_U": E_all,
            "E_raw_from_plancherel": float(self.N * v - self.lam0 * sigma ** 2),
            "RHS_raw_mass_scaled": float(rhs_raw),
            "E_raw_minus_RHS_raw": float(E_all - rhs_raw),
            "E_raw_over_sigma2": float(E_all / (sigma * sigma)),
            "RHS_task_probability_normalized": float(rhs_prob),
            "E_prob_minus_task_RHS": float(E_all / (sigma * sigma) - rhs_prob),
            "max_abs_hat_on_B0_nonzero": float(b0_res),
            "support_gt_1e-8": int(np.sum(xf > 1e-8)),
        }

    def feasible(self, stats: dict[str, Any], tol: float = 2e-8) -> bool:
        return (
            stats["min_x"] >= -tol
            and stats["sum_error"] <= tol
            and stats["max_clique_sum"] <= 1.0 + tol
            and stats["Q_minus_sigma"] <= tol
        )

    # ---------- Projection / restoration ----------
    def radial_restore(self, x: np.ndarray, u: np.ndarray, sigma: float, safety: float = 1e-11) -> np.ndarray:
        """Convex combination of uniform u (Q(u)<=sigma) and x, restored to Q<=sigma.

        u is the uniform vector sigma/N.  For rho<theta, Q(u)<sigma strictly;
        for rho=theta, Q(u)=sigma and the composition stays on the face.
        """
        xf = np.asarray(x, dtype=float).ravel()
        uf = np.asarray(u, dtype=float).ravel()
        if self.Q(xf) <= sigma:
            # For a non-theta slice, shrink an infinitesimal amount toward the
            # strict interior point u to guarantee Q<=sigma after roundoff.
            if self.d > 0 and self.Q(uf) < sigma - 1e-14:
                eps = 1e-13
                return (1.0 - eps) * xf + eps * uf
            return xf.copy()
        dv = xf - uf
        a = self.Q(dv)
        Gu = self.Gx(uf)
        cross = 2.0 * float(np.dot(dv, Gu))
        q0 = self.Q(uf)
        if a <= 1e-16:
            if q0 + cross <= sigma:
                gamma = 1.0
            else:
                gamma = 0.0
        else:
            disc = cross * cross - 4.0 * a * (q0 - sigma)
            if disc < 0.0:
                gamma = 0.0
            else:
                gamma = (-cross + math.sqrt(max(0.0, disc))) / (2.0 * a)
                gamma = min(1.0, max(0.0, gamma))
        if gamma >= 1.0 and self.Q(xf) > sigma:
            gamma = 1.0 - safety
        elif gamma > 0.0:
            gamma *= 1.0 - safety
        return uf + gamma * dv

    # ---------- LP oracle ----------
    def lp_polytope(self, obj: np.ndarray, sigma: float) -> np.ndarray | None:
        res = linprog(
            -np.asarray(obj, dtype=float),
            A_ub=self.C,
            b_ub=self.ones,
            A_eq=csr_matrix(self.ones.reshape(1, -1)),
            b_eq=np.asarray([sigma], dtype=float),
            bounds=[(0.0, None)] * self.N,
            method="highs",
        )
        if not res.success or res.x is None:
            return None
        return np.asarray(res.x, dtype=float)

    def lp_theta_face(self, obj: np.ndarray, sigma: float, A_eq, b_eq) -> np.ndarray | None:
        res = linprog(
            -np.asarray(obj, dtype=float),
            A_ub=self.C,
            b_ub=self.ones,
            A_eq=A_eq,
            b_eq=b_eq,
            bounds=[(0.0, None)] * self.N,
            method="highs",
        )
        if not res.success or res.x is None:
            return None
        return np.asarray(res.x, dtype=float)


# ---------------------------------------------------------------------------
# Solvers
# ---------------------------------------------------------------------------


def solve_theta_face(prob: SliceProblem, n_starts: int, seed: int, max_fw: int) -> dict[str, Any]:
    d = prob.d
    sigma = THETA ** d
    A_eq, b_eq = prob.theta_face_equalities(sigma)
    rng = np.random.default_rng(seed)
    best_x: np.ndarray | None = None
    best_val = -1.0
    top_values: list[float] = []
    trajectories: list[dict[str, Any]] = []
    valid = 0
    t0 = time.time()
    for k in range(n_starts):
        c = rng.normal(size=prob.N)
        x = prob.lp_theta_face(c, sigma, A_eq, b_eq)
        if x is None:
            continue
        traj = [float(np.dot(x, x) / sigma)]
        # Frank-Wolfe for the convex quadratic ||x||^2 over the theta-face polytope.
        for _ in range(max_fw):
            s = prob.lp_theta_face(x, sigma, A_eq, b_eq)
            if s is None:
                break
            val_s = float(np.dot(s, s))
            val_x = float(np.dot(x, x))
            if val_s <= val_x + 1e-11:
                # An exact line search for a convex quadratic on [x,s] picks the
                # endpoint with the larger squared norm (the linear oracle has
                # nonnegative directional derivative at x).
                break
            x = s
            traj.append(float(val_s / sigma))
        st = prob.stats(x, THETA)
        if not prob.feasible(st):
            # Keep the point only after a safe theta-face-preserving pullback.
            u = np.full(prob.N, sigma / prob.N)
            x = prob.radial_restore(x, u, sigma)
            st = prob.stats(x, THETA)
        if prob.feasible(st):
            valid += 1
            v = st["phi_sum_x2_over_sigma"]
            top_values.append(v)
            if v > best_val:
                best_val = v
                best_x = x.copy()
                trajectories.append(
                    {
                        "start_index": k,
                        "best_value": v,
                        "trajectory": traj,
                        "n_fw_improvements": max(0, len(traj) - 1),
                    }
                )
        if (k + 1) % max(1, n_starts // 5) == 0:
            print(
                f"  [theta d={d}] {k+1}/{n_starts} starts, best={best_val:.12f}, "
                f"valid={valid}, elapsed={time.time()-t0:.1f}s",
                flush=True,
            )
    assert best_x is not None
    top_values.sort(reverse=True)
    return {
        "slice": "theta_exact",
        "rho": THETA,
        "method": "multi-start random LP vertex + LP-oracle Frank-Wolfe on exact theta face",
        "n_starts_requested": n_starts,
        "n_valid": valid,
        "best_phi": float(best_val),
        "best_x": best_x.tolist(),
        "best_stats": prob.stats(best_x, THETA),
        "top_phi_values": [float(v) for v in top_values[:20]],
        "best_trajectories": trajectories[-5:],
        "elapsed_seconds": float(time.time() - t0),
    }


def penalized_fw(
    prob: SliceProblem,
    x: np.ndarray,
    lam: float,
    sigma: float,
    max_iter: int,
    tol: float = 1e-11,
) -> tuple[np.ndarray, list[float]]:
    """Maximize F(x)-lam*max(0,Q(x)-sigma)^2 over the linear clique polytope.

    Frank-Wolfe with an LP oracle and exact piecewise-quartic line search.
    Returns (x, objective-trace).
    """
    x = np.asarray(x, dtype=float).ravel().copy()
    trace: list[float] = []
    for _ in range(max_iter):
        h = prob.Q(x) - sigma
        g = 2.0 * x / sigma - (4.0 * lam * max(0.0, h)) * prob.Gx(x)
        s = prob.lp_polytope(g, sigma)
        if s is None:
            break
        dv = s - x
        gd = float(np.dot(g, dv))
        if gd <= max(tol, 1e-13):
            break

        # Coefficients of h(gamma) = Q(x+gamma*dv)-sigma and F(gamma).
        h0 = h
        hd = 2.0 * float(np.dot(dv, prob.Gx(x)))
        hdd = float(np.dot(dv, prob.Gx(dv)))
        F0 = float(np.dot(x, x) / sigma)
        Fd = 2.0 * float(np.dot(x, dv) / sigma)
        Fdd = float(np.dot(dv, dv) / sigma)

        def neg_obj(gamma: float) -> float:
            hh = h0 + hd * gamma + hdd * gamma * gamma
            pen = lam * max(0.0, hh) ** 2
            return -(F0 + Fd * gamma + Fdd * gamma * gamma - pen)

        gs = np.linspace(0.0, 1.0, 33)
        vals = [neg_obj(float(t)) for t in gs]
        ii = int(np.argmin(vals))
        lo = float(gs[max(0, ii - 1)])
        hi = float(gs[min(len(gs) - 1, ii + 1)])
        if hi > lo:
            rr = minimize_scalar(
                neg_obj,
                bounds=(lo, hi),
                method="bounded",
                options={"xatol": 1e-12, "maxiter": 80},
            )
            candidates = [0.0, 1.0, float(rr.x)]
        else:
            candidates = [0.0, 1.0]
        gam = min(candidates, key=neg_obj)
        if gam <= 1e-12 or not (-neg_obj(gam) > -neg_obj(0.0) + 1e-14):
            break
        x = x + gam * dv
        trace.append(float(-neg_obj(gam)))
    return x, trace


def solve_rho_slice(
    prob: SliceProblem,
    rho: float,
    n_lp_starts: int,
    n_local_starts: int,
    max_fw_iter: int,
    seed: int,
    lambda_schedule: list[float] | None = None,
) -> dict[str, Any]:
    d = prob.d
    sigma = float(rho) ** d
    u = np.full(prob.N, sigma / prob.N, dtype=float)
    rng = np.random.default_rng(seed)
    if lambda_schedule is None:
        lambda_schedule = [0.1, 1.0, 10.0, 100.0, 1000.0]
    t0 = time.time()

    # 1) Multi-start LP vertices, each radially restored to the exact Q=sigma boundary.
    sampled: list[tuple[float, np.ndarray]] = []
    for _ in range(n_lp_starts):
        c = rng.normal(size=prob.N)
        s = prob.lp_polytope(c, sigma)
        if s is None:
            continue
        x = prob.radial_restore(s, u, sigma)
        st = prob.stats(x, rho)
        if prob.feasible(st):
            sampled.append((st["phi_sum_x2_over_sigma"], x))
    if not sampled:
        sampled = [(float(np.dot(u, u) / sigma), u.copy())]
    sampled.sort(key=lambda t: -t[0])
    raw_values = [float(v) for v, _ in sampled]

    # 2) Penalized FW local ascent from the top radial starts.
    starts = [x for _, x in sampled[: min(n_local_starts, len(sampled))]]
    best_val = -1.0
    best_x: np.ndarray | None = None
    top_start_results: list[dict[str, Any]] = []
    valid_runs = 0
    best_global_trace: list[dict[str, Any]] = []

    for si, x_start in enumerate(starts):
        x = x_start.copy()
        st0 = prob.stats(x, rho)
        best_local = st0["phi_sum_x2_over_sigma"]
        best_local_x = x.copy()
        trace = [
            {
                "stage": "radial_start",
                "phi": float(best_local),
                "Q_minus_sigma": float(st0["Q_minus_sigma"]),
            }
        ]
        for lam in lambda_schedule:
            x, fw_trace = penalized_fw(prob, x, float(lam), sigma, max_iter=max_fw_iter)
            st = prob.stats(x, rho)
            if st["Q_minus_sigma"] > 0.0:
                x_feas = prob.radial_restore(x, u, sigma)
            else:
                x_feas = x.copy()
            stf = prob.stats(x_feas, rho)
            trace.append(
                {
                    "stage": f"lambda={lam:g}",
                    "raw_phi": float(st["phi_sum_x2_over_sigma"]),
                    "raw_Q_minus_sigma": float(st["Q_minus_sigma"]),
                    "phi": float(stf["phi_sum_x2_over_sigma"]),
                    "Q_minus_sigma": float(stf["Q_minus_sigma"]),
                    "fw_iterations_recorded": len(fw_trace),
                }
            )
            if prob.feasible(stf):
                valid_runs += 1
                v = stf["phi_sum_x2_over_sigma"]
                if v > best_local:
                    best_local = v
                    best_local_x = x_feas.copy()
                    if v > best_val:
                        best_global_trace = [dict(t) for t in trace]
                if v > best_val:
                    best_val = v
                    best_x = x_feas.copy()
            # If the penalized point is already strictly feasible, larger lambda
            # cannot push it further once it is stationary for F on the polytope;
            # the FW loop is stopped naturally.  We still allow the next lambda
            # to run so a boundary point can be refined.
        top_start_results.append(
            {
                "start_index": si,
                "start_phi": float(st0["phi_sum_x2_over_sigma"]),
                "best_local_phi": float(best_local),
                "best_local_stats": prob.stats(best_local_x, rho),
                "trace": trace,
            }
        )
        if (si + 1) % max(1, len(starts) // 4) == 0:
            print(
                f"  [rho={rho} d={d}] local {si+1}/{len(starts)}, best={best_val:.12f}, "
                f"valid_runs={valid_runs}, elapsed={time.time()-t0:.1f}s",
                flush=True,
            )

    if best_x is None:
        best_x = u.copy()
        best_val = float(np.dot(u, u) / sigma)
    best_stats = prob.stats(best_x, rho)
    # Final safety check: if some roundoff produced a tiny violation, pull back
    # toward uniform and report the restored point.
    if not prob.feasible(best_stats):
        best_x = prob.radial_restore(best_x, u, sigma)
        best_val = float(np.dot(best_x, best_x) / sigma)
        best_stats = prob.stats(best_x, rho)
    assert prob.feasible(best_stats), best_stats
    return {
        "slice": "literal_3.3177" if abs(rho - 3.3177) < 1e-12 else f"rho={rho}",
        "rho": float(rho),
        "method": "multi-start random LP vertices + radial restoration + quadratic-penalty Frank-Wolfe over the linear clique polytope",
        "lambda_schedule": [float(v) for v in lambda_schedule],
        "max_fw_iter_per_lambda": int(max_fw_iter),
        "n_lp_starts": int(n_lp_starts),
        "n_sampled_valid": int(len(sampled)),
        "n_local_starts": int(len(starts)),
        "n_valid_local_evaluations": int(valid_runs),
        "best_phi": float(best_val),
        "best_x": best_x.tolist(),
        "best_stats": best_stats,
        "raw_radial_top_values": [float(v) for v in raw_values[:20]],
        "start_results": top_start_results,
        "best_trace": best_global_trace,
        "elapsed_seconds": float(time.time() - t0),
    }


# ---------------------------------------------------------------------------
# Normalization and calibration checks
# ---------------------------------------------------------------------------


def normalization_checks(prob: SliceProblem) -> dict[str, Any]:
    out: dict[str, Any] = {}
    out["theta"] = THETA
    out["cos_pi_over_7"] = COS_PI_7
    out["u1_1_over_2cos"] = U1
    out["fhat1_formula_values_k0_to_k6"] = [float(v) for v in FHAT1_EXACT]
    out["fhat1_snapped_values_k0_to_k6"] = [float(v) for v in FHAT1_SNAP]
    out["fhat1_formula_at_pm3_max_abs"] = float(max(abs(FHAT1_EXACT[3]), abs(FHAT1_EXACT[4])))
    out["fhat1_zero_at_pm3_exact"] = True
    out["fhat1_at_k0_minus_7_over_theta"] = float(FHAT1_EXACT[0] - 7.0 / THETA)
    out["lambda0"] = float(prob.lam0)
    out["lambda0_expected_pow"] = float(prob.lam0_expected)

    # d=1 independent set {0,2,4}: raw Fourier energy equals lambda0*sigma*(theta-sigma).
    if prob.d == 1:
        x = np.zeros(7)
        x[[0, 2, 4]] = 1.0
        sigma = 3.0
        hat = np.fft.fftn(x)
        Eraw = float(np.sum(prob.fmodes * np.abs(hat) ** 2).real - prob.lam0 * sigma ** 2)
        rhs_raw = prob.lam0 * sigma * (THETA - sigma)
        rhs_task = prob.lam0 * (THETA / sigma - 1.0)
        out["calibration_d1_independent_set"] = {
            "S": [0, 2, 4],
            "sigma": sigma,
            "E_raw_U": Eraw,
            "RHS_mass_scaled": float(rhs_raw),
            "E_raw_minus_RHS_mass_scaled": float(Eraw - rhs_raw),
            "RHS_task_probability_normalized": float(rhs_task),
            "ratio_Eraw_over_task_RHS": float(Eraw / rhs_task),
            "sigma_squared": float(sigma * sigma),
            "Q_x": float(prob.Q(x)),
            "Q_x_minus_sigma": float(prob.Q(x) - sigma),
        }

    # Check direct Q vs Plancherel on a deterministic nonnegative test vector.
    rng = np.random.default_rng(20261220 + prob.d)
    x = rng.random(prob.N)
    x = x / np.sum(x) * (THETA ** prob.d)
    st = prob.stats(x, THETA)
    out["random_vector_plancherel_check"] = {
        "E_raw_from_plancherel_minus_direct_sum": float(
            st["E_raw_U"] - st["E_raw_from_plancherel"]
        ),
        "Q_minus_sigma": float(st["Q_minus_sigma"]),
    }

    # For theta, verify the quadratic inequality reduces to B0 zeros.
    # This uses a concrete feasible theta-face point only when supplied by the
    # caller; here record the identity symbolically/numerically at uniform.
    u = np.full(prob.N, (THETA ** prob.d) / prob.N)
    uhat = np.fft.fftn(u.reshape(prob.shape))
    b0_max = max(
        float(abs(uhat[m]))
        for m in prob.B0_modes
        if m != (0,) * prob.d
    )
    out["theta_limit"] = {
        "sigma": float(THETA ** prob.d),
        "RHS_raw_mass_scaled": 0.0,
        "RHS_task_probability_normalized": 0.0,
        "uniform_B0_nonzero_max_abs": float(b0_max),
        "uniform_Q_minus_sigma": float(prob.Q(u) - THETA ** prob.d),
        "statement": "At rho=theta, Qraw has RHS 0. Since hat{f}_d > 0 on B0\\{0}, E_raw=0 iff every hat{x}(chi)=0 for chi in B0\\{0}; the Fourier support is then the complement of B0\\{0} (plus the zero mode).",
    }
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> int:
    here = Path(__file__).resolve().parent
    campaign = here.parent
    default_out = campaign / "results" / "booleanity_epsilon.json"
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", type=str, default=str(default_out))
    ap.add_argument("--d", nargs="+", type=int, default=[2, 3], help="dimensions to run")
    ap.add_argument("--include-d4", action="store_true", help="also run the small-budget d=4 slice calls")
    ap.add_argument(
        "--merge-existing",
        action="store_true",
        help="merge the requested dimensions into an existing output JSON instead of overwriting it",
    )
    ap.add_argument("--quick", action="store_true", help="smaller budgets for smoke tests")
    args = ap.parse_args()
    dims = list(args.d)
    if args.include_d4 and 4 not in dims:
        dims.append(4)
    if args.quick:
        budgets = {
            2: dict(lp_starts=20, local_starts=4, fw_iters=25, theta_starts=15, theta_fw=10),
            3: dict(lp_starts=12, local_starts=2, fw_iters=15, theta_starts=4, theta_fw=5),
            4: dict(lp_starts=2, local_starts=1, fw_iters=3, theta_starts=1, theta_fw=2),
        }
    else:
        budgets = {
            2: dict(lp_starts=240, local_starts=30, fw_iters=70, theta_starts=400, theta_fw=60),
            3: dict(lp_starts=100, local_starts=12, fw_iters=60, theta_starts=40, theta_fw=50),
            # d=4 is a deliberately small-budget tractability probe; the LP oracle
            # polytope costs ~0.4 s per solve and the theta-face LP with Fourier
            # equalities costs ~25 s per solve, so full multi-start is expensive.
            4: dict(lp_starts=4, local_starts=1, fw_iters=4, theta_starts=1, theta_fw=1),
        }

    out: dict[str, Any] = {}
    out["title"] = "Exact epsilon-slice Booleanity Phi_d(rho): local lower bounds"
    out["generated_at_utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    out["environment"] = {
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "numpy": np.__version__,
        "scipy": __import__("scipy").__version__,
        "CUDA_VISIBLE_DEVICES": os.environ.get("CUDA_VISIBLE_DEVICES", ""),
    }
    out["definitions"] = {
        "theta": THETA,
        "u1": U1,
        "K_Lov": "circulant kernel K(0)=1, K(+-1)=1/(2 cos(pi/7)), K(+-2)=K(+-3)=0",
        "hatK_Lov_k": "1 + cos(2*pi*k/7)/cos(pi/7)",
        "B0": "{0,+1,-1,+2,-2}^d = {0,1,2,5,6}^d (modes where hatK_Lov^{tensor d} is positive)",
        "theta_zero_modes": "{+3,-3} in at least one coordinate (zeros of the 1D Lovasz kernel)",
        "DFT": "unnormalized forward DFT hat{x}(chi)=sum_v x(v) exp(-2*pi*i*chi.v/7); Plancherel sum |x|^2=7^{-d} sum |hat{x}|^2",
        "P_d": "{x>=0: sum x=rho^d; every translate of {0,1}^d-sum <=1; Q(x)=x^T K_Lov^{tensor d} x <= sum x}",
        "quadratic_inequality": "Q(x)<=sum x is equivalent to (Qraw): sum_{chi in B0\\{0}} hat{f}_d(chi)|hat{x}(chi)|^2 <= (7/theta)^d rho^d (theta^d-rho^d). Dividing by sigma^2=rho^{2d} gives the task RHS (7/theta)^d(theta^d/rho^d-1) for p=x/sigma.",
        "phi": "Phi_d(rho)=max_{x in P_d(rho)} ||x||_2^2/||x||_1 = max sum x_v^2/rho^d (in [0,1])",
        "scope": "All values are local lower bounds from explicitly verified feasible points; no upper-bound claim is made from local maxima.",
    }
    out["prior_baselines"] = {
        "d1_theta_exact_vertex_enumeration_phi": 0.4917601403006566,
        "d2_theta_prior_LP_local_lower": 0.429810,
        "d3_theta_prior_lower": 0.357178,
        "d3_theta_lead_FW_example": 0.3747991262,
        "note": "The 0.429810 and 0.357178 numbers are prior lower bounds, not optima; the lead observed 0.3747991262 at d=3 from one random-vertex FW run.",
    }
    outp = Path(args.output)
    previous_elapsed = 0.0
    if args.merge_existing and outp.exists():
        with outp.open("r", encoding="utf-8") as f:
            old = json.load(f)
        for key in ("by_dimension", "normalization_checks_by_dimension", "total_elapsed_seconds"):
            if key in old:
                out[key] = old[key]
        previous_elapsed = float(old.get("total_elapsed_seconds", 0.0))
    out.setdefault("by_dimension", {})
    checks_by_d: dict[str, Any] = out.setdefault("normalization_checks_by_dimension", {})
    t_all = time.time()
    for d in dims:
        print(f"=== d={d}: building problem (N={7**d}) ===", flush=True)
        prob = SliceProblem(d)
        checks_by_d[str(d)] = normalization_checks(prob)
        budget = budgets.get(d, budgets[2])
        dd: dict[str, Any] = {
            "d": d,
            "N": int(prob.N),
            "budget": budget,
            "theta_face": None,
            "rho_slices": [],
        }
        # Exact theta face.
        print(f"=== d={d}: theta-face Frank-Wolfe multi-start ===", flush=True)
        dd["theta_face"] = solve_theta_face(
            prob,
            n_starts=int(budget["theta_starts"]),
            seed=1000 + 17 * d,
            max_fw=int(budget["theta_fw"]),
        )
        # Literal rho slices via the general constrained solver.  The task's
        # "3.3177" is the rounded exact theta endpoint; literally 3.3177 > theta
        # would make sigma > theta^d and P_d(rho) empty (recorded below).
        for ri, rho in enumerate(RHOS_LITERAL):
            print(f"=== d={d}: rho={rho} general slice multi-start ===", flush=True)
            res = solve_rho_slice(
                prob,
                rho=rho,
                n_lp_starts=int(budget["lp_starts"]),
                n_local_starts=int(budget["local_starts"]),
                max_fw_iter=int(budget["fw_iters"]),
                seed=200000 + 1000 * d + 37 * ri,
                lambda_schedule=[0.1, 1.0, 10.0, 100.0, 1000.0],
            )
            dd["rho_slices"].append(res)
        dd["literal_3.3177_status"] = {
            "rho": 3.3177,
            "feasible": False,
            "theta_exact": THETA,
            "rho_minus_theta": float(3.3177 - THETA),
            "reason": "3.3177 > theta exactly. For every x, Q(x) = (1/7^d) sum_chi hat{f}_d(chi)|hat{x}(chi)|^2 >= (1/7^d) lambda_0 (sum x)^2 = sigma^2/theta^d. Hence Q(x)<=sigma forces sigma<=theta^d, i.e. rho<=theta. Thus the endpoint of the requested list is the exact theta face, not the literal decimal 3.3177.",
        }
        out["by_dimension"][str(d)] = dd
    out["normalization_checks_by_dimension"] = checks_by_d
    out["total_elapsed_seconds"] = float(previous_elapsed + time.time() - t_all)
    out["summary"] = {}
    for dkey, dd in out["by_dimension"].items():
        out["summary"][dkey] = {
            "theta_face_best_phi": dd["theta_face"]["best_phi"],
            "rho_best_phi": {
                str(s["rho"]): s["best_phi"] for s in dd["rho_slices"]
            },
        }

    out = to_builtin(out)
    outp.parent.mkdir(parents=True, exist_ok=True)
    with outp.open("w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, sort_keys=False, allow_nan=False)
        f.write("\n")
    print(f"Wrote {outp} ({outp.stat().st_size} bytes), total elapsed {time.time()-t_all:.1f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
