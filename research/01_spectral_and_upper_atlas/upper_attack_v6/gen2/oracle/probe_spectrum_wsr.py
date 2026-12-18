#!/usr/bin/env python3
"""
probe_spectrum_wsr.py — Gen 2 Phase B Probes G2-S1 & G2-S2 for `@theorist-spectrum`

Implements:
  - G2-S1(a): Exact finite-field SAT (F_2 AND ternary F_3 via OR-Tools CP-SAT, eliminating
              border-blowup artifacts!) for weakly-fitting (CPIC) 3-tensors:
                * C5 at wsr=2 (1,1,0) & C7_compl at wsr=2 (1,1,0) [Lemma 12 UNSAT sanity]
                * C7 at wsr=3 (1,1,1) & (2,1,0) [PRIMARY TARGET 1: 3 < 4 = minrk(C7)!]
                * C7[K2_bar] at wsr=6 (2,2,2) over F_2 (bounded SAT)
  - G2-S1(b): Norm-capped L2-regularized real optimization over R (explicit max|T| audit!)
              for weakly-fitting 3-tensor slice rank wsr^(3) on C7(1,1,1), C7[K2_bar](2,2,2),
              C5^2(2,2,1), (2,2,2), (3,2,2) vs (3,3,2) [POS], AND 4-mode weakly-fitting
              partition rank wpr^(4) on C5 (pr=2) & C7 (pr=3).
  - G2-S2: Numerical verification of Theorem 11(a) multi-party shared-label Crofton bound
           on regular heptagon (3-vertex & 4-vertex diagonals) and regular tetrahedron Delta_3.

Compute hygiene: single-threaded, memory-capped (<= 2GB), <= 90s.
"""

from __future__ import annotations

import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
import scipy.optimize as sopt
from ortools.sat.python import cp_model

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../gen1/oracle"))
import lab_harness as lh
import probe_spectrum_bcw as p_bcw


# =============================================================================
# Weakly-Fitting (CPIC) Mask Builders
# =============================================================================

def weak_forb_mask_3(A: np.ndarray) -> np.ndarray:
    """
    Boolean mask of shape (n, n, n): True iff {u, v, w} is an independent set of G of size >= 2.
    (i.e. NOT all equal, and A[u,v]=0, A[u,w]=0, A[v,w]=0!)
    """
    n = A.shape[0]
    non_edge = (A == 0)  # includes diagonal u == v!
    # All three pairs non-adjacent (or equal)
    indep = non_edge[:, :, None] & non_edge[:, None, :] & non_edge[None, :, :]
    # Exclude diagonal u == v == w
    idx = np.arange(n)
    indep[idx, idx, idx] = False
    return indep


def weak_forb_mask_4(A: np.ndarray) -> np.ndarray:
    """Boolean mask of shape (n,n,n,n): True iff {u1,u2,u3,u4} is an independent set of size >= 2."""
    n = A.shape[0]
    ne = (A == 0)
    indep = (
        ne[:, :, None, None]
        & ne[:, None, :, None]
        & ne[:, None, None, :]
        & ne[None, :, :, None]
        & ne[None, :, None, :]
        & ne[None, None, :, :]
    )
    idx = np.arange(n)
    indep[idx, idx, idx, idx] = False
    return indep


# =============================================================================
# G2-S1(a): Exact F_2 & Ternary F_3 SAT for Weakly-Fitting Slice Rank wsr^(3)
# =============================================================================

def solve_wsr3_finite_field_sat(
    A: np.ndarray,
    split: Tuple[int, int, int],
    field_p: int,
    max_time_s: float = 15.0,
) -> Dict[str, Any]:
    """
    Exact CP-SAT decision for weakly-fitting 3-tensor over F_p (p in {2, 3}):
      T_{u,v,w} = sum_{a=1}^{m1} a_u M_{v,w} + sum_{b=1}^{m2} b_v N_{u,w} + sum_{c=1}^{m3} c_w P_{u,v} (mod p)
    with T_{u,u,u} != 0 (WLOG T_{u,u,u} == 1 via row scaling? Wait: in weak-fitting, rescaling
    row u of mode 1 multiplies T_{u,v,w} by scalar c_u != 0, preserving ALL zeros and setting
    T_{u,u,u} = 1 WLOG over EVERY field F_p! Exact!) and T_{u,v,w} == 0 on weak_forb_mask_3(A).
    """
    t0 = time.perf_counter()
    n = A.shape[0]
    m1, m2, m3 = split
    forb = weak_forb_mask_3(A)

    model = cp_model.CpModel()
    dom_max = field_p - 1

    # Variables:
    # Mode 1: a[r][u], M[r][v][w]
    # Mode 2: b[r][v], N[r][u][w]
    # Mode 3: c[r][w], P[r][u][v]
    a_v = [[model.NewIntVar(0, dom_max, f"a_{r}_{u}") for u in range(n)] for r in range(m1)]
    M_v = [[[model.NewIntVar(0, dom_max, f"M_{r}_{v}_{w}") for w in range(n)] for v in range(n)] for r in range(m1)]
    b_v = [[model.NewIntVar(0, dom_max, f"b_{r}_{v}") for v in range(n)] for r in range(m2)]
    N_v = [[[model.NewIntVar(0, dom_max, f"N_{r}_{u}_{w}") for w in range(n)] for u in range(n)] for r in range(m2)]
    c_v = [[model.NewIntVar(0, dom_max, f"c_{r}_{w}") for w in range(n)] for r in range(m3)]
    P_v = [[[model.NewIntVar(0, dom_max, f"P_{r}_{u}_{v}") for v in range(n)] for u in range(n)] for r in range(m3)]

    # Multiplication table mod p
    mul_table = [(x, y, (x * y) % field_p) for x in range(field_p) for y in range(field_p)]

    def add_mul(x_var, y_var, name: str):
        z = model.NewIntVar(0, dom_max, name)
        if field_p == 2:
            # z = x AND y
            model.AddBoolAnd([x_var, y_var]).OnlyEnforceIf(z)
            model.AddBoolOr([x_var.Not(), y_var.Not()]).OnlyEnforceIf(z.Not())
        else:
            model.AddAllowedAssignments([x_var, y_var, z], mul_table)
        return z

    # Use BoolVars directly for p == 2 for fastest propagation!
    if field_p == 2:
        a_v = [[model.NewBoolVar(f"a_{r}_{u}") for u in range(n)] for r in range(m1)]
        M_v = [[[model.NewBoolVar(f"M_{r}_{v}_{w}") for w in range(n)] for v in range(n)] for r in range(m1)]
        b_v = [[model.NewBoolVar(f"b_{r}_{v}") for v in range(n)] for r in range(m2)]
        N_v = [[[model.NewBoolVar(f"N_{r}_{u}_{w}") for w in range(n)] for u in range(n)] for r in range(m2)]
        c_v = [[model.NewBoolVar(f"c_{r}_{w}") for w in range(n)] for r in range(m3)]
        P_v = [[[model.NewBoolVar(f"P_{r}_{u}_{v}") for v in range(n)] for u in range(n)] for r in range(m3)]

    # Collect constrained triples: n diagonal (rhs=1) + forbidden (rhs=0)
    triples = [(u, u, u, 1) for u in range(n)]
    for u, v, w in np.argwhere(forb):
        triples.append((int(u), int(v), int(w), 0))

    n_terms = m1 + m2 + m3
    for idx_t, (u, v, w, rhs) in enumerate(triples):
        prods = []
        for r in range(m1):
            prods.append(add_mul(a_v[r][u], M_v[r][v][w], f"p1_{idx_t}_{r}"))
        for r in range(m2):
            prods.append(add_mul(b_v[r][v], N_v[r][u][w], f"p2_{idx_t}_{r}"))
        for r in range(m3):
            prods.append(add_mul(c_v[r][w], P_v[r][u][v], f"p3_{idx_t}_{r}"))
        # sum(prods) == rhs (mod field_p)
        q_div = model.NewIntVar(0, (n_terms * dom_max) // field_p, f"q_{idx_t}")
        model.Add(sum(prods) == field_p * q_div + rhs)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = max_time_s
    status = solver.Solve(model)
    dt = time.perf_counter() - t0
    st_name = solver.StatusName(status)

    verified = False
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        # Independently verify extracted F_p tensor!
        T = np.zeros((n, n, n), dtype=np.int64)
        for r in range(m1):
            av = np.array([solver.Value(a_v[r][u]) for u in range(n)])
            Mv = np.array([[solver.Value(M_v[r][v][w]) for w in range(n)] for v in range(n)])
            T += np.einsum("u,vw->uvw", av, Mv)
        for r in range(m2):
            bv = np.array([solver.Value(b_v[r][v]) for v in range(n)])
            Nv = np.array([[solver.Value(N_v[r][u][w]) for w in range(n)] for u in range(n)])
            T += np.einsum("v,uw->uvw", bv, Nv)
        for r in range(m3):
            cv = np.array([solver.Value(c_v[r][w]) for w in range(n)])
            Pv = np.array([[solver.Value(P_v[r][u][v]) for v in range(n)] for u in range(n)])
            T += np.einsum("w,uv->uvw", cv, Pv)
        T %= field_p
        idx = np.arange(n)
        ok_diag = bool(np.all(T[idx, idx, idx] == 1))
        ok_forb = bool(np.all(T[forb] == 0))
        verified = ok_diag and ok_forb
        assert verified, "SAT witness verification failed!"

    return {
        "n": n, "split": list(split), "field_p": field_p, "n_forb": int(np.sum(forb)),
        "status": st_name, "verified_sat": verified, "elapsed_s": dt,
    }


# =============================================================================
# G2-S1(b): Norm-Capped L2-Regularized Real Optimization for wsr^(3) & wpr^(4)
# =============================================================================

class WeakSliceRank3Problem:
    def __init__(self, A: np.ndarray, split: Tuple[int, int, int]):
        self.n = A.shape[0]
        self.m1, self.m2, self.m3 = split
        self.forb = weak_forb_mask_3(A)
        self.didx = (np.arange(self.n),) * 3
        n = self.n
        self.sizes = [self.m1 * n, self.m1 * n * n, self.m2 * n, self.m2 * n * n, self.m3 * n, self.m3 * n * n]
        self.offs = np.cumsum([0] + self.sizes).tolist()
        self.n_vars = self.offs[-1]

    def unpack(self, x: np.ndarray):
        n = self.n
        o = self.offs
        a = x[o[0]:o[1]].reshape(self.m1, n)
        M = x[o[1]:o[2]].reshape(self.m1, n, n)
        b = x[o[2]:o[3]].reshape(self.m2, n)
        N = x[o[3]:o[4]].reshape(self.m2, n, n)
        c = x[o[4]:o[5]].reshape(self.m3, n)
        P = x[o[5]:o[6]].reshape(self.m3, n, n)
        return a, M, b, N, c, P

    def eval_obj(self, x: np.ndarray, diag_w: float = 20.0, l2_reg: float = 0.0):
        n = self.n
        a, M, b, N, c, P = self.unpack(x)
        T = np.zeros((n, n, n), dtype=np.float64)
        if self.m1:
            T += np.einsum("ru,rvw->uvw", a, M)
        if self.m2:
            T += np.einsum("rv,ruw->uvw", b, N)
        if self.m3:
            T += np.einsum("rw,ruv->uvw", c, P)

        R = np.zeros_like(T)
        R[self.forb] = T[self.forb]
        d_res = T[self.didx] - 1.0
        R[self.didx] = diag_w * d_res
        fit_loss = 0.5 * (float(np.sum(T[self.forb] ** 2)) + diag_w * float(np.sum(d_res ** 2)))
        reg_loss = 0.5 * l2_reg * float(np.sum(x * x))
        loss = fit_loss + reg_loss

        grads = []
        if self.m1:
            grads.append(np.einsum("uvw,rvw->ru", R, M).ravel())
            grads.append(np.einsum("uvw,ru->rvw", R, a).ravel())
        if self.m2:
            grads.append(np.einsum("uvw,ruw->rv", R, N).ravel())
            grads.append(np.einsum("uvw,rv->ruw", R, b).ravel())
        if self.m3:
            grads.append(np.einsum("uvw,ruv->rw", R, P).ravel())
            grads.append(np.einsum("uvw,rw->ruv", R, c).ravel())
        g = np.concatenate(grads) if grads else np.zeros(0)
        if l2_reg > 0.0:
            g = g + l2_reg * x
        return loss, g, float(np.max(np.abs(d_res))), float(np.max(np.abs(T[self.forb]))), float(np.max(np.abs(T)))


class WeakPartRank4Problem:
    def __init__(self, A: np.ndarray, r12: int, r13: int, r14: int):
        self.n = A.shape[0]
        self.r12, self.r13, self.r14 = r12, r13, r14
        self.forb = weak_forb_mask_4(A)
        self.didx = (np.arange(self.n),) * 4
        n2 = self.n * self.n
        self.n_vars = 2 * n2 * (r12 + r13 + r14)

    def unpack(self, x: np.ndarray):
        n = self.n; n2 = n * n; off = 0
        def take(r):
            nonlocal off
            arr = x[off : off + r * n2].reshape(r, n, n)
            off += r * n2
            return arr
        return take(self.r12), take(self.r12), take(self.r13), take(self.r13), take(self.r14), take(self.r14)

    def eval_obj(self, x: np.ndarray, diag_w: float = 20.0, l2_reg: float = 0.0):
        n = self.n; n2 = n * n
        A_m, B_m, C_m, D_m, E_m, F_m = self.unpack(x)
        T = np.zeros((n, n, n, n), dtype=np.float64)
        if self.r12:
            T += (A_m.reshape(self.r12, n2).T @ B_m.reshape(self.r12, n2)).reshape(n, n, n, n)
        if self.r13:
            T += np.transpose((C_m.reshape(self.r13, n2).T @ D_m.reshape(self.r13, n2)).reshape(n, n, n, n), (0, 2, 1, 3))
        if self.r14:
            T += np.transpose((E_m.reshape(self.r14, n2).T @ F_m.reshape(self.r14, n2)).reshape(n, n, n, n), (0, 2, 3, 1))
        R = np.zeros_like(T)
        R[self.forb] = T[self.forb]
        d_res = T[self.didx] - 1.0
        R[self.didx] = diag_w * d_res
        loss = 0.5 * (float(np.sum(T[self.forb] ** 2)) + diag_w * float(np.sum(d_res ** 2)) + l2_reg * float(np.sum(x * x)))
        grads = []
        if self.r12:
            R12 = R.reshape(n2, n2)
            grads.extend([(B_m.reshape(self.r12, n2) @ R12.T).ravel(), (A_m.reshape(self.r12, n2) @ R12).ravel()])
        if self.r13:
            R13 = np.transpose(R, (0, 2, 1, 3)).reshape(n2, n2)
            grads.extend([(D_m.reshape(self.r13, n2) @ R13.T).ravel(), (C_m.reshape(self.r13, n2) @ R13).ravel()])
        if self.r14:
            R14 = np.transpose(R, (0, 3, 1, 2)).reshape(n2, n2)
            grads.extend([(F_m.reshape(self.r14, n2) @ R14.T).ravel(), (E_m.reshape(self.r14, n2) @ R14).ravel()])
        g = np.concatenate(grads) + l2_reg * x
        return loss, g, float(np.max(np.abs(d_res))), float(np.max(np.abs(T[self.forb]))), float(np.max(np.abs(T)))


def solve_norm_capped_real(prob, label: str, starts: int = 8, maxiter: int = 1200) -> Dict[str, Any]:
    """
    Sweeps L2 reg (1e-3 -> 1e-4 -> 1e-5) then polishes at 0 with explicit max|T| & box-bound audit
    so border-blowup artifacts (1/eps^2) are 100% caught!
    """
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026)
    best_capped = (1e9, 1e9, 1e9, 0.0, 0.0)   # (err, d, f, maxT, reg)
    best_raw = (1e9, 1e9, 1e9, 0.0)
    bounds = [(-4.0, 4.0)] * prob.n_vars  # hard factor norm cap prevents 1/eps^2 blowup!

    for st in range(starts):
        x = rng.normal(0.0, 0.35, prob.n_vars)
        for reg in (1e-3, 1e-4, 1e-5, 0.0):
            res = sopt.minimize(
                lambda v: prob.eval_obj(v, diag_w=20.0, l2_reg=reg)[:2],
                x, method="L-BFGS-B", jac=True, bounds=bounds,
                options={"maxiter": maxiter if reg == 0.0 else 500, "ftol": 1e-16, "gtol": 1e-12, "maxcor": 30},
            )
            x = res.x
            _, _, md, mf, maxT = prob.eval_obj(x, diag_w=1.0, l2_reg=0.0)
            err = max(md, mf)
            if err < best_raw[0]:
                best_raw = (err, md, mf, maxT)
            if maxT <= 20.0 and err < best_capped[0]:
                best_capped = (err, md, mf, maxT, reg)
            if best_capped[0] < 1e-8:
                break
        if best_capped[0] < 1e-8:
            break

    dt = time.perf_counter() - t0
    print(
        f"  {label:30s} | capped(<=20): err={best_capped[0]:.3e} (d={best_capped[1]:.2e}, f={best_capped[2]:.2e}, |T|={best_capped[3]:5.2f}) "
        f"| raw: err={best_raw[0]:.3e} (|T|={best_raw[3]:6.1f}) | {dt:.1f}s"
    )
    return {
        "label": label,
        "capped_err": best_capped[0], "capped_diag": best_capped[1], "capped_forb": best_capped[2],
        "capped_maxT": best_capped[3], "raw_err": best_raw[0], "raw_maxT": best_raw[3],
        "feasible_capped_1e6": best_capped[0] < 1e-6, "elapsed_s": dt,
    }


# =============================================================================
# G2-S2: Theorem 11(a) Multi-Party Shared-Label Crofton Bound Verification
# =============================================================================

def run_probe_g2_s2() -> List[Dict[str, Any]]:
    print("\n=== Probe G2-S2: Theorem 11(a) Multi-Party Shared-Label Crofton Verification ===")
    rng = np.random.default_rng(1111)
    M_mc = 50000
    out = []

    def check_hypergraph(name: str, X: np.ndarray, hyperedges: List[Tuple[List[int], float]]):
        # X shape (r, D); hyperedges = [(subset A, weight log2 q_A), ...]
        r, D = X.shape
        Gs = rng.normal(0.0, 1.0, size=(M_mc, D))
        P = Gs @ X.T  # (M_mc, r)
        # Exact W(S) and W(A) via Gaussian width sqrt(pi/2) E[max - min]
        W_S = math.sqrt(math.pi / 2.0) * float(np.mean(np.max(P, axis=1) - np.min(P, axis=1)))
        H_exact_mc = 0.0
        for A_sub, wA in hyperedges:
            PA = P[:, A_sub]
            W_A = math.sqrt(math.pi / 2.0) * float(np.mean(np.max(PA, axis=1) - np.min(PA, axis=1)))
            H_exact_mc += wA * W_A
        # Exact Crofton hyperplane-cut integral: for every G, sort projections of S;
        # each gap (t_{k+1} - t_k) induces a nontrivial bipartition (left, right) of S;
        # a hyperedge A straddles the cut iff min_A < t < max_A, so integrating straddle indicator
        # over t in [min_S, max_S] equals width_G(A)!
        # Compute exact min-cut over all 2^r - 2 nontrivial bipartitions of S!
        min_cut = float("inf")
        for mask in range(1, (1 << r) - 1):
            cw = 0.0
            for A_sub, wA in hyperedges:
                has0 = any(((mask >> i) & 1) == 0 for i in A_sub)
                has1 = any(((mask >> i) & 1) == 1 for i in A_sub)
                if has0 and has1:
                    cw += wA
            if cw < min_cut:
                min_cut = cw
        ratio = H_exact_mc / W_S
        assert ratio >= min_cut - 1e-2
        rec = {"name": name, "W_S": W_S, "H_net": H_exact_mc, "H_over_W": ratio, "min_cut": min_cut}
        out.append(rec)
        print(f"  {name:34s} | W(S)={W_S:.5f} | H_net={H_exact_mc:.5f} | H/W={ratio:.5f} >= min_cut={min_cut:.5f}")

    # 1. Regular heptagon (side 1, W=3.5) with 3-vertex triangle diagonals Delta_{i,i+1,i+2}(q=2)
    R_hep = 1.0 / (2.0 * math.sin(math.pi / 7.0))
    X_hep = np.array([[R_hep * math.cos(2 * math.pi * k / 7), R_hep * math.sin(2 * math.pi * k / 7)] for k in range(7)])
    check_hypergraph("Heptagon 3-vert Delta_{i,i+1,i+2}", X_hep, [([i, (i+1)%7, (i+2)%7], 1.0) for i in range(7)])
    check_hypergraph("Heptagon 4-vert Delta_{i..i+3}", X_hep, [([i, (i+1)%7, (i+2)%7, (i+3)%7], 1.0) for i in range(7)])
    # 2. Regular tetrahedron Delta_3 (unit edge, W=1.8245) with all 4 3-face diagonals Delta_{i,j,k}(q=2)
    X_tet = np.array([[0.5, 0.0, -1/(2*math.sqrt(2))], [-0.5, 0.0, -1/(2*math.sqrt(2))],
                      [0.0, 0.5, 1/(2*math.sqrt(2))], [0.0, -0.5, 1/(2*math.sqrt(2))]])
    check_hypergraph("Tetrahedron 4x 3-face Delta_{ijk}", X_tet, [([0,1,2],1.0),([0,1,3],1.0),([0,2,3],1.0),([1,2,3],1.0)])
    # Weighted mixed 3-face + opposite edge wires on Delta_3
    check_hypergraph("Tetrahedron mixed 3-face + wires", X_tet, [([0,1,2],1.5),([0,2,3],1.0),([1,3],2.0),([0,3],0.5)])
    return out


def main() -> None:
    t0 = time.perf_counter()
    suite = lh.load_benchmarks(verify_alpha=False)
    A_C5 = suite["C5"].A
    A_C7 = suite["C7"].A
    A_C7c = suite["C7_compl"].A
    A_C7_b2 = p_bcw.adj_blowup(A_C7, 2)
    A_C5_sq = lh.adj_strong_prod(A_C5, A_C5)

    print("=== Probe G2-S1(a): Exact Finite-Field SAT (F_2 & Ternary F_3) for Weakly-Fitting wsr^(3) ===")
    sat_results = []
    sat_jobs = [
        ("C5 (1,1,0) [Lemma12 UNSAT]",    A_C5,    (1, 1, 0), 2, 10.0),
        ("C5 (1,1,0) [Lemma12 UNSAT]",    A_C5,    (1, 1, 0), 3, 10.0),
        ("C7_compl (1,1,0) [Lemma12]",    A_C7c,   (1, 1, 0), 2, 10.0),
        ("C7_compl (1,1,0) [Lemma12]",    A_C7c,   (1, 1, 0), 3, 10.0),
        ("C7 (2,1,0) [wsr=3 < 4]",        A_C7,    (2, 1, 0), 2, 10.0),
        ("C7 (1,1,1) [PRIMARY TARGET 1]", A_C7,    (1, 1, 1), 2, 15.0),
        ("C7 (1,1,1) [PRIMARY TARGET 1]", A_C7,    (1, 1, 1), 3, 15.0),
        ("C7[K2] (2,2,2) [wsr=6 < 7]",    A_C7_b2, (2, 2, 2), 2, 10.0),
    ]
    for label, A_g, sp, p_f, tmax in sat_jobs:
        r = solve_wsr3_finite_field_sat(A_g, sp, p_f, max_time_s=tmax)
        r["label"] = label
        sat_results.append(r)
        print(f"  {label:30s} | F_{p_f} | split={sp} | status={r['status']:10s} | verified={r['verified_sat']} | {r['elapsed_s']:.2f}s")

    print("\n=== Probe G2-S1(b): Norm-Capped Real Optimization (Explicit max|T| Audit) ===")
    real_results = []
    # Quick gradient check on WeakSliceRank3Problem & WeakPartRank4Problem
    p3_chk = WeakSliceRank3Problem(A_C7, (1, 1, 1))
    rng = np.random.default_rng(1)
    x_t = rng.normal(0, 0.2, p3_chk.n_vars)
    _, g0, _, _, _ = p3_chk.eval_obj(x_t, diag_w=10.0, l2_reg=1e-3)
    for idx in rng.choice(p3_chk.n_vars, 10, replace=False):
        xp = x_t.copy(); xm = x_t.copy(); xp[idx] += 1e-6; xm[idx] -= 1e-6
        fd = (p3_chk.eval_obj(xp, 10.0, 1e-3)[0] - p3_chk.eval_obj(xm, 10.0, 1e-3)[0]) / 2e-6
        assert abs(fd - g0[idx]) / max(1.0, abs(g0[idx])) < 1e-7
    print("  [OK] WeakSliceRank3Problem analytic gradient verified (<1e-7).")

    real_jobs = [
        ("C5 wsr3 (1,1,0) [Lemma12 NEG]", WeakSliceRank3Problem(A_C5, (1, 1, 0)), 6, 800),
        ("C7 wsr3 (1,1,1) [wsr=3 < 4]",   WeakSliceRank3Problem(A_C7, (1, 1, 1)), 12, 1200),
        ("C7 wsr3 (2,1,1) [POS wsr=4]",   WeakSliceRank3Problem(A_C7, (2, 1, 1)), 4, 800),
        ("C7[K2] wsr3 (2,2,2) [6 < 7]",   WeakSliceRank3Problem(A_C7_b2, (2, 2, 2)), 8, 1000),
        ("C5^2 wsr3 (2,2,1) [5 < 8]",     WeakSliceRank3Problem(A_C5_sq, (2, 2, 1)), 4, 800),
        ("C5^2 wsr3 (2,2,2) [6 < 8]",     WeakSliceRank3Problem(A_C5_sq, (2, 2, 2)), 4, 800),
        ("C5^2 wsr3 (3,2,2) [7 < 8]",     WeakSliceRank3Problem(A_C5_sq, (3, 2, 2)), 4, 800),
        ("C5^2 wsr3 (3,3,2) [POS 8]",     WeakSliceRank3Problem(A_C5_sq, (3, 3, 2)), 3, 800),
        ("C5 wpr4 (1,1,0) [pr=2 < 3]",    WeakPartRank4Problem(A_C5, 1, 1, 0), 8, 1000),
        ("C7 wpr4 (1,1,1) [pr=3 < 4]",    WeakPartRank4Problem(A_C7, 1, 1, 1), 8, 1200),
    ]
    for label, prob, st, mit in real_jobs:
        real_results.append(solve_norm_capped_real(prob, label, starts=st, maxiter=mit))

    s2_res = run_probe_g2_s2()

    out = {"sat": sat_results, "real": real_results, "g2_s2": s2_res, "elapsed_s": time.perf_counter() - t0}
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "probe_spectrum_wsr_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nTotal runtime: {time.perf_counter() - t0:.2f}s. Saved {out_path}.")


if __name__ == "__main__":
    main()
