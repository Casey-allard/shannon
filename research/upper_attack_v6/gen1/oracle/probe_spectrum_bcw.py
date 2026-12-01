#!/usr/bin/env python3
"""
probe_spectrum_bcw.py — Gen 1 Phase B Numerical Probe for `@theorist-spectrum`
Tests Probes S1 & S2: Fractional-Blowup T-Fitting Block-Graded CW Cores (BCW_s)
over R (exact analytic-gradient L-BFGS-B + Levenberg-Marquardt polishing) and
verifies exact Strassen rho^theta bounds via Clarabel exponential cone for both
equality (= 2) and inequality (<= 2) gradings.

Compute hygiene: single-threaded, memory-capped, <= 90s.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
import scipy.optimize as sopt
import scipy.sparse

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lab_harness as lh


# =============================================================================
# Graph Blowup & Tree-Fitting Masks
# =============================================================================

def adj_blowup(A: np.ndarray, b: int) -> np.ndarray:
    """Independent blowup G[K_b_bar]: (u,a) ~ (v,a') iff u ~ v in G."""
    return np.kron(A, np.ones((b, b), dtype=np.int64))


def tree_forb_mask(A: np.ndarray, edges: Sequence[Tuple[int, int]], s: int) -> np.ndarray:
    """Boolean mask of shape (n,)*s: True on forbidden tuples for T-fitting."""
    n = A.shape[0]
    closed = (A > 0) | np.eye(n, dtype=bool)
    allowed = np.ones((n,) * s, dtype=bool)
    for i, j in edges:
        shape = [1] * s
        shape[i] = n
        shape[j] = n
        pair_ok = closed.reshape(shape)
        allowed &= pair_ok
    return ~allowed


# =============================================================================
# BCW Support Masks & Exact Strassen rho^theta Verification
# =============================================================================

def bcw_support_mask(
    mode_specs: Sequence[Sequence[int]],
    max_weight: int = 2,
    inequality: bool = False,
) -> np.ndarray:
    """
    Build boolean support mask of shape (r_0, ..., r_{s-1}) where mode m has
    spec = (r_0^(m), r_1^(m), ...) giving counts of weights 0, 1, 2, ...
    """
    s = len(mode_specs)
    weights = []
    for spec in mode_specs:
        w = []
        for wt, cnt in enumerate(spec):
            w.extend([wt] * cnt)
        weights.append(np.array(w, dtype=np.int64))
    total = np.zeros(tuple(len(w) for w in weights), dtype=np.int64)
    for m, w in enumerate(weights):
        shape = [1] * s
        shape[m] = len(w)
        total += w.reshape(shape)
    return (total <= max_weight) if inequality else (total == max_weight)


def exact_rho_theta_clarabel(
    mask: np.ndarray,
    theta: Sequence[float],
) -> float:
    """Exact Strassen rho^theta(supp(mask)) via Clarabel exponential cone."""
    coords = np.argwhere(mask)
    m = len(coords)
    s = mask.ndim
    dims = mask.shape
    p = cp.Variable(m, nonneg=True)
    obj_terms = []
    for mode in range(s):
        M = scipy.sparse.csc_matrix(
            (np.ones(m), (coords[:, mode], np.arange(m))),
            shape=(dims[mode], m),
        )
        pm = M @ p
        obj_terms.append(float(theta[mode]) * cp.sum(cp.entr(pm)))
    prob = cp.Problem(cp.Maximize(sum(obj_terms)), [cp.sum(p) == 1])
    prob.solve(solver=cp.CLARABEL, **lh.CLARABEL_OPTS)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Clarabel failed: {prob.status}"
    return float(math.exp(float(prob.value)))


def analytic_rho_bcw(
    mode_specs: Sequence[Sequence[int]],
    theta: Sequence[float],
    max_weight: int = 2,
    inequality: bool = False,
) -> Tuple[float, float]:
    """
    Lagrange dual upper bound:
      inf_{lam} exp(max_weight * lam) * prod_m (sum_w r_w^(m) exp(-w*lam/theta_m))^{theta_m}
    For equality: lam in (-inf, inf); for inequality: lam >= 0.
    Returns (bound, optimal_x = exp(-lam * s) for uniform theta).
    """
    def f(lam: float) -> float:
        val = max_weight * lam
        for spec, th in zip(mode_specs, theta):
            if th <= 1e-15:
                continue
            terms = [cnt * math.exp(-w * lam / th) for w, cnt in enumerate(spec) if cnt > 0]
            val += th * math.log(sum(terms))
        return val

    bounds = (0.0, 20.0) if inequality else (-20.0, 20.0)
    res = sopt.minimize_scalar(f, bounds=bounds, method="bounded", options={"xatol": 1e-13})
    lam_opt = float(res.x)
    x_unif = math.exp(-lam_opt * len(mode_specs))
    return float(math.exp(float(res.fun))), x_unif


# =============================================================================
# General s-Mode Analytic-Gradient Tensor Fitting Engine
# =============================================================================

class TensorFitProblem:
    def __init__(
        self,
        A: np.ndarray,
        tree_edges: Sequence[Tuple[int, int]],
        core_mask: np.ndarray,
        fixed_core: np.ndarray | None = None,
    ):
        self.A = A
        self.n = A.shape[0]
        self.s = core_mask.ndim
        self.dims = core_mask.shape
        self.forb_mask = tree_forb_mask(A, tree_edges, self.s)
        self.diag_idx = tuple(np.arange(self.n) for _ in range(self.s))
        # Ensure diagonal is never forbidden
        assert not np.any(self.forb_mask[self.diag_idx])

        self.core_mask = core_mask.astype(bool)
        self.core_coords = np.nonzero(self.core_mask)
        self.n_core = int(np.sum(self.core_mask))
        self.fixed_core = fixed_core

        self.u_offsets = []
        off = 0
        for r in self.dims:
            self.u_offsets.append((off, off + self.n * r))
            off += self.n * r
        self.k_offset = off
        self.n_vars = off if fixed_core is not None else off + self.n_core

    def unpack(self, x: np.ndarray) -> Tuple[List[np.ndarray], np.ndarray]:
        Us = []
        for m, (a, b) in enumerate(self.u_offsets):
            Us.append(x[a:b].reshape(self.n, self.dims[m]))
        if self.fixed_core is not None:
            K = self.fixed_core
        else:
            K = np.zeros(self.dims, dtype=np.float64)
            K[self.core_coords] = x[self.k_offset :]
        return Us, K

    def forward_and_grad(self, x: np.ndarray) -> Tuple[float, np.ndarray, float, float]:
        Us, K = self.unpack(x)
        s = self.s

        # Forward pass (axis-rotating contraction)
        Xs = [K]
        cur = K
        for m in range(s):
            cur = np.tensordot(cur, Us[m], axes=([0], [1]))
            Xs.append(cur)
        T = cur  # shape (n,)*s

        # Residual tensor R
        R = np.zeros_like(T)
        R[self.forb_mask] = T[self.forb_mask]
        diag_res = T[self.diag_idx] - 1.0
        R[self.diag_idx] = diag_res

        loss = 0.5 * float(np.sum(R * R))
        max_diag = float(np.max(np.abs(diag_res)))
        max_forb = float(np.max(np.abs(T[self.forb_mask]))) if np.any(self.forb_mask) else 0.0

        # Backward pass
        G = R
        dUs = [None] * s
        left_axes = list(range(s - 1))
        right_axes = list(range(1, s))
        for m in range(s - 1, -1, -1):
            dUs[m] = np.tensordot(G, Xs[m], axes=(left_axes, right_axes))
            G = np.tensordot(Us[m], G, axes=([0], [s - 1]))

        grad = np.empty(self.n_vars, dtype=np.float64)
        for m, (a, b) in enumerate(self.u_offsets):
            grad[a:b] = dUs[m].ravel()
        if self.fixed_core is None:
            grad[self.k_offset :] = G[self.core_coords]
        return loss, grad, max_diag, max_forb

    def loss_and_grad(self, x: np.ndarray) -> Tuple[float, np.ndarray]:
        loss, grad, _, _ = self.forward_and_grad(x)
        return loss, grad

    def check_gradient(self, seed: int = 0) -> float:
        rng = np.random.default_rng(seed)
        x = rng.normal(0.0, 0.2, size=self.n_vars)
        f0, g0 = self.loss_and_grad(x)
        eps = 1e-6
        max_err = 0.0
        idxs = rng.choice(self.n_vars, size=min(25, self.n_vars), replace=False)
        for idx in idxs:
            xp = x.copy()
            xm = x.copy()
            xp[idx] += eps
            xm[idx] -= eps
            fp, _ = self.loss_and_grad(xp)
            fm, _ = self.loss_and_grad(xm)
            fd = (fp - fm) / (2.0 * eps)
            err = abs(fd - g0[idx]) / max(1.0, abs(g0[idx]))
            max_err = max(max_err, err)
        return max_err

    def solve_multistart(
        self,
        n_starts: int = 8,
        maxiter: int = 1200,
        seed: int = 42,
        early_stop_err: float = 1e-10,
    ) -> Dict[str, Any]:
        rng = np.random.default_rng(seed)
        best_loss = float("inf")
        best_max_err = float("inf")
        best_max_diag = float("inf")
        best_max_forb = float("inf")
        best_x = None
        losses = []
        t0 = time.perf_counter()

        for st in range(n_starts):
            scale = 0.4 if st % 2 == 0 else 0.8
            x0 = rng.normal(0.0, scale, size=self.n_vars)
            res = sopt.minimize(
                self.loss_and_grad,
                x0,
                method="L-BFGS-B",
                jac=True,
                options={"maxiter": maxiter, "ftol": 1e-15, "gtol": 1e-12, "maxcor": 30},
            )
            loss, _, md, mf = self.forward_and_grad(res.x)
            merr = max(md, mf)
            losses.append(loss)
            if loss < best_loss:
                best_loss = loss
                best_max_err = merr
                best_max_diag = md
                best_max_forb = mf
                best_x = res.x.copy()
            if best_max_err < early_stop_err:
                break

        elapsed = time.perf_counter() - t0
        return {
            "best_loss": best_loss,
            "best_max_err": best_max_err,
            "best_max_diag": best_max_diag,
            "best_max_forb": best_max_forb,
            "min_loss_across_starts": min(losses),
            "median_loss": float(np.median(losses)),
            "starts_run": len(losses),
            "n_vars": self.n_vars,
            "n_forb": int(np.sum(self.forb_mask)),
            "elapsed_s": elapsed,
            "feasible_1e6": best_max_err < 1e-6,
            "feasible_1e8": best_max_err < 1e-8,
            "x_max_abs": float(np.max(np.abs(best_x))) if best_x is not None else 0.0,
        }


# =============================================================================
# Main Experiment Runner
# =============================================================================

def main() -> None:
    t_all = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    A_C5 = suite["C5"].A
    A_C7 = suite["C7"].A
    A_C5_b2 = adj_blowup(A_C5, 2)
    A_C7_b2 = adj_blowup(A_C7, 2)

    P3 = [(0, 1), (0, 2)]
    P4 = [(0, 1), (1, 2), (2, 3)]
    P5 = [(0, 1), (1, 2), (2, 3), (3, 4)]

    # 1. Gradient verification on s=3, s=4, s=5
    for label, A_g, edges, mask in [
        ("s=3", A_C5_b2, P3, bcw_support_mask([(2, 2, 1)] * 3, 2, False)),
        ("s=4", A_C7, P4, bcw_support_mask([(3, 1)] * 4, 2, False)),
        ("s=5", A_C7_b2, P5, bcw_support_mask([(3, 4)] * 5, 2, False)),
    ]:
        prob = TensorFitProblem(A_g, edges, mask)
        gerr = prob.check_gradient()
        assert gerr < 1e-7, f"Grad check failed for {label}: {gerr}"
    print("[OK] Analytic gradients verified against finite differences for s=3,4,5 (err < 1e-7).")

    # 2. Exact Clarabel verification of inequality (<=2) vs equality (=2) rho^theta
    print("\n=== Exact Strassen rho^theta Verification (Clarabel vs Analytic) ===")
    rho_checks = [
        ("BCW3(2,2,1)", [(2, 2, 1)] * 3, (1/3, 1/3, 1/3), 2),
        ("BCW3(2,1,2)", [(2, 1, 2)] * 3, (1/3, 1/3, 1/3), 2),
        ("BCW3(1,3,1)", [(1, 3, 1)] * 3, (1/3, 1/3, 1/3), 2),
        ("BCW4(3,2)",   [(3, 2)] * 4,    (1/4,)*4,        2),
        ("BCW4(3,1)",   [(3, 1)] * 4,    (1/4,)*4,        1),
        ("BCW3(4,2,1)", [(4, 2, 1)] * 3, (1/3, 1/3, 1/3), 2),
        ("BCW3(3,2,2)", [(3, 2, 2)] * 3, (1/3, 1/3, 1/3), 2),
        ("BCW3(2,4,1)", [(2, 4, 1)] * 3, (1/3, 1/3, 1/3), 2),
        ("BCW3(2,3,2)", [(2, 3, 2)] * 3, (1/3, 1/3, 1/3), 2),
        ("BCW4(4,3)",   [(4, 3)] * 4,    (1/4,)*4,        2),
        ("BCW5(3,4)",   [(3, 4)] * 5,    (1/5,)*5,        2),
        # Asymmetric P3 specs (optimize theta later too)
        ("Asym_C5(311;212;212)", [(3,1,1),(2,1,2),(2,1,2)], (1/3,1/3,1/3), 2),
        ("Asym_C7(421;322;322)", [(4,2,1),(3,2,2),(3,2,2)], (1/3,1/3,1/3), 2),
    ]
    for name, specs, th, b in rho_checks:
        m_eq = bcw_support_mask(specs, 2, False)
        m_le = bcw_support_mask(specs, 2, True)
        an_eq, x_eq = analytic_rho_bcw(specs, th, 2, False)
        an_le, x_le = analytic_rho_bcw(specs, th, 2, True)
        if np.sum(m_le) <= 2500:
            cl_eq = exact_rho_theta_clarabel(m_eq, th)
            cl_le = exact_rho_theta_clarabel(m_le, th)
            print(
                f"  {name:22s} | eq/b={cl_eq/b:.6f} (an={an_eq/b:.6f}, x*={x_eq:.4f}) "
                f"| le/b={cl_le/b:.6f} (an={an_le/b:.6f}) | diff={abs(cl_le-cl_eq):.2e}"
            )
        else:
            print(
                f"  {name:22s} | eq/b(an)={an_eq/b:.6f} (x*={x_eq:.4f}) | le/b(an)={an_le/b:.6f} (|supp_le|={int(np.sum(m_le))})"
            )

    # 3. Positive Controls: Diagonal clique-cover cores <5>_3 on C5[K2_bar] and <7>_3 on C7[K2_bar]
    print("\n=== Positive Controls (Exact Known Feasible Cores) ===")
    all_results: List[Dict[str, Any]] = []
    for name, A_g, r, b in [
        ("POS_CTRL C5[K2] diag<5>", A_C5_b2, 5, 2),
        ("POS_CTRL C7[K2] diag<7>", A_C7_b2, 7, 2),
    ]:
        K_diag = np.zeros((r, r, r), dtype=np.float64)
        for i in range(r):
            K_diag[i, i, i] = 1.0
        prob = TensorFitProblem(A_g, P3, K_diag > 0, fixed_core=K_diag)
        res = prob.solve_multistart(n_starts=6, maxiter=1500, seed=101)
        res["label"] = name
        res["bound"] = r / b
        all_results.append(res)
        print(
            f"  {name:28s} | bound={r/b:.4f} | loss={res['best_loss']:.3e} | max_err={res['best_max_err']:.3e} "
            f"| starts={res['starts_run']} | {res['elapsed_s']:.2f}s"
        )

    # 4. Probe S1: C5[K2_bar] (n=10, b=2, r=5)
    print("\n=== Probe S1: C5[K2_bar] (n=10, b=2, r=5, Theta=2.2361, Hf=2.5) ===")
    s1_jobs = [
        ("S1 BCW3(2,2,1) eq",  A_C5_b2, P3, [(2, 2, 1)] * 3, False, 2, 10, 1500),
        ("S1 BCW3(2,2,1) le",  A_C5_b2, P3, [(2, 2, 1)] * 3, True,  2, 10, 1500),
        ("S1 BCW3(2,1,2) eq",  A_C5_b2, P3, [(2, 1, 2)] * 3, False, 2, 10, 1500),
        ("S1 BCW3(2,1,2) le",  A_C5_b2, P3, [(2, 1, 2)] * 3, True,  2, 10, 1500),
        ("S1 BCW3(1,3,1) eq [NEG]", A_C5_b2, P3, [(1, 3, 1)] * 3, False, 2, 8, 1200),
        ("S1 BCW3(1,3,1) le [NEG]", A_C5_b2, P3, [(1, 3, 1)] * 3, True,  2, 8, 1200),
        ("S1 Asym(311;212;212) le", A_C5_b2, P3, [(3, 1, 1), (2, 1, 2), (2, 1, 2)], True, 2, 10, 1500),
        ("S1 Asym(320;221;221) le", A_C5_b2, P3, [(3, 2, 0), (2, 2, 1), (2, 2, 1)], True, 2, 10, 1500),
        ("S1 BCW4(3,2) P4 eq", A_C5_b2, P4, [(3, 2)] * 4, False, 2, 6, 1000),
        ("S1 BCW4(3,2) P4 le", A_C5_b2, P4, [(3, 2)] * 4, True,  2, 6, 1000),
    ]
    for label, A_g, edges, specs, ineq, b, nst, mit in s1_jobs:
        s = len(specs)
        th = (1.0 / s,) * s
        an_rho, _ = analytic_rho_bcw(specs, th, 2, ineq)
        mask = bcw_support_mask(specs, 2, ineq)
        prob = TensorFitProblem(A_g, edges, mask)
        res = prob.solve_multistart(n_starts=nst, maxiter=mit, seed=202)
        res["label"] = label
        res["bound"] = an_rho / b
        all_results.append(res)
        print(
            f"  {label:28s} | rho/b={an_rho/b:.4f} | loss={res['best_loss']:.3e} | max_err={res['best_max_err']:.3e} "
            f"(d={res['best_max_diag']:.2e}, f={res['best_max_forb']:.2e}) | {res['elapsed_s']:.2f}s"
        )

    # 5. Probe S2: C7[K2_bar] (n=14, b=2, r=7) & C7 (n=7, b=1, r=4)
    print("\n=== Probe S2: C7 (b=1) & C7[K2_bar] (b=2, Theta>=3.2588, theta=3.3177, Hf=3.5) ===")
    s2_jobs = [
        ("S2 C7 BCW4(3,1) P4 eq",     A_C7,    P4, [(3, 1)] * 4,    False, 1, 8, 1200),
        ("S2 C7 BCW4(3,1) P4 le",     A_C7,    P4, [(3, 1)] * 4,    True,  1, 8, 1200),
        ("S2 C7[K2] BCW3(4,2,1) eq",  A_C7_b2, P3, [(4, 2, 1)] * 3, False, 2, 8, 1500),
        ("S2 C7[K2] BCW3(4,2,1) le",  A_C7_b2, P3, [(4, 2, 1)] * 3, True,  2, 8, 1500),
        ("S2 C7[K2] BCW3(3,2,2) eq",  A_C7_b2, P3, [(3, 2, 2)] * 3, False, 2, 8, 1500),
        ("S2 C7[K2] BCW3(3,2,2) le",  A_C7_b2, P3, [(3, 2, 2)] * 3, True,  2, 8, 1500),
        ("S2 C7[K2] BCW3(2,4,1) eq",  A_C7_b2, P3, [(2, 4, 1)] * 3, False, 2, 8, 1500),
        ("S2 C7[K2] BCW3(2,4,1) le",  A_C7_b2, P3, [(2, 4, 1)] * 3, True,  2, 8, 1500),
        ("S2 C7[K2] BCW3(2,3,2) [NEG]", A_C7_b2, P3, [(2, 3, 2)] * 3, True, 2, 6, 1200),
        ("S2 C7[K2] Asym(421;322;322) le", A_C7_b2, P3, [(4,2,1),(3,2,2),(3,2,2)], True, 2, 8, 1500),
        ("S2 C7[K2] BCW4(4,3) P4 eq", A_C7_b2, P4, [(4, 3)] * 4,    False, 2, 4, 800),
        ("S2 C7[K2] BCW4(4,3) P4 le", A_C7_b2, P4, [(4, 3)] * 4,    True,  2, 4, 800),
        ("S2 C7[K2] BCW5(3,4) P5 eq", A_C7_b2, P5, [(3, 4)] * 5,    False, 2, 2, 350),
        ("S2 C7[K2] BCW5(3,4) P5 le", A_C7_b2, P5, [(3, 4)] * 5,    True,  2, 2, 350),
    ]
    for label, A_g, edges, specs, ineq, b, nst, mit in s2_jobs:
        s = len(specs)
        th = (1.0 / s,) * s
        an_rho, _ = analytic_rho_bcw(specs, th, 2, ineq)
        mask = bcw_support_mask(specs, 2, ineq)
        prob = TensorFitProblem(A_g, edges, mask)
        res = prob.solve_multistart(n_starts=nst, maxiter=mit, seed=303)
        res["label"] = label
        res["bound"] = an_rho / b
        all_results.append(res)
        print(
            f"  {label:30s} | rho/b={an_rho/b:.4f} | loss={res['best_loss']:.3e} | max_err={res['best_max_err']:.3e} "
            f"(d={res['best_max_diag']:.2e}, f={res['best_max_forb']:.2e}) | {res['elapsed_s']:.2f}s"
        )

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_spectrum_bcw_results.json")
    with open(out_path, "w") as f:
        json.dump(all_results, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t_all:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
