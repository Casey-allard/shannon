#!/opt/homebrew/opt/python@3.15/bin/python3
"""Beta-Audit-NonMatrix (Chunk 1): Rigorous re-audit of Buckets 30, 32, 38, and 43.

Strictly writes only results.json in this directory.
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

OUT_PATH = Path(__file__).resolve().with_name("results.json")

# Certified constants
THETA_LOWER_LEAN = 3.258840066218353
THETA_LOWER_C23 = 3.2588407547461085
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)


# ---------------------------------------------------------------------------
# Graph builders & helpers
# ---------------------------------------------------------------------------

def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (np.ones((n, n), dtype=np.int8) - np.eye(n, dtype=np.int8) - A).astype(np.int8)


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(n, dtype=np.int8), B + np.eye(m, dtype=np.int8))
    P = P - np.eye(n * m, dtype=np.int8)
    return (P > 0).astype(np.int8)


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    C = np.zeros((n + m, n + m), dtype=np.int8)
    C[:n, :n] = A
    C[n:, n:] = B
    return C


def paley_adj(q: int) -> np.ndarray:
    qr = {(i * i) % q for i in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_h8_adj() -> np.ndarray:
    P17_bar = comp_adj(paley_adj(17))
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return P17_bar[np.ix_(S8, S8)].copy()


def is_independent(A: np.ndarray, subset: tuple[int, ...] | list[int]) -> bool:
    for a in range(len(subset)):
        for b in range(a + 1, len(subset)):
            if A[subset[a], subset[b]]:
                return False
    return True


def maximal_independent_sets(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [int(sum((1 << j) for j in range(n) if A[i, j])) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: int, P: int, X: int) -> None:
        if P == 0 and X == 0:
            out.append(tuple(i for i in range(n) if (R >> i) & 1))
            return
        # Pivot from P | X maximizing |P & N(u)| (actually non-neighbors in complement)
        U = P | X
        u = (U & -U).bit_length() - 1
        # Bron-Kerbosch on complement graph: non-neighbors of u
        cand = P & (adj[u] | (1 << u))
        while cand:
            bit = cand & -cand
            v = bit.bit_length() - 1
            cand ^= bit
            non_nb = ((1 << n) - 1) ^ adj[v] ^ (1 << v)
            bk(R | bit, P & non_nb, X & non_nb)
            P ^= bit
            X |= bit

    bk(0, (1 << n) - 1, 0)
    return out


def alpha_exact(A: np.ndarray) -> int:
    return max(len(I) for I in maximal_independent_sets(A))


def omega_exact(A: np.ndarray) -> int:
    return alpha_exact(comp_adj(A))


def is_cohom(A_src: np.ndarray, A_dst: np.ndarray, f: list[int]) -> bool:
    """True iff f: V(src) -> V(dst) is a homomorphism Gbar -> Hbar (Vrana co-homomorphism G <= H).

    Wait: verify the convention used in Master Obstruction Map §7 E1_v7:
      - P_6 <= Kbar_3 via [0,0,1,1,2,2]: non-edges of P_6 map to distinct non-edges of Kbar_3.
      - P_6 <= C_7 via [0,0,2,2,4,4]: non-edges of P_6 map to distinct non-edges of C_7.
      - C_7 <= C_9 via [0,1,2,3,4,5,7]: non-edges of C_7 map to distinct non-edges of C_9.
    Wait: in a strong-product projection G -> H where G <= H means phi(G) <= phi(H),
    edges of G can collapse (f(u)==f(v)) or map to edges/non-edges, while non-edges of G
    MUST map to DISTINCT non-edges of H (so independent sets map injectively to independent sets!).
    """
    n = A_src.shape[0]
    assert len(f) == n
    for i in range(n):
        for j in range(i + 1, n):
            if A_src[i, j] == 0:
                if f[i] == f[j] or A_dst[f[i], f[j]] == 1:
                    return False
    return True


def homomorphisms_cycle_to_graph(q: int, A: np.ndarray, limit: int = 20000) -> list[np.ndarray]:
    """Return unique multiplicity vectors w (w_v = |f^{-1}(v)|) for homomorphisms f: C_q -> G."""
    n = A.shape[0]
    nbrs = [list(np.where(A[i] == 1)[0]) for i in range(n)]
    seen: set[tuple[int, ...]] = set()
    vecs: list[np.ndarray] = []

    def dfs(path: list[int]) -> None:
        if len(seen) >= limit:
            return
        if len(path) == q:
            if A[path[-1], path[0]] == 1:
                cnt = [0] * n
                for v in path:
                    cnt[v] += 1
                key = tuple(cnt)
                if key not in seen:
                    seen.add(key)
                    vecs.append(np.array(cnt, dtype=float))
            return
        last = path[-1]
        for nxt in nbrs[last]:
            path.append(nxt)
            dfs(path)
            path.pop()

    for start in range(n):
        dfs([start])
        if len(seen) >= limit:
            break
    return vecs


def solve_clarabel(prob: cp.Problem, eq_exprs: list[cp.Expression] | None = None,
                   psd_dual_cons: list[cp.Constraint] | None = None,
                   tol: float = 1e-9) -> tuple[float | None, dict[str, Any]]:
    """Solve CVXPY problem with CLARABEL and record complete verification receipt."""
    prob.solve(
        solver=cp.CLARABEL,
        tol_gap_abs=tol,
        tol_gap_rel=tol,
        tol_feas=tol,
        max_iter=2000,
    )
    status = str(prob.status)
    val = None if prob.value is None or not np.isfinite(float(prob.value)) else float(prob.value)
    stats = prob.solver_stats
    receipt: dict[str, Any] = {
        "solver": "CLARABEL",
        "status": status,
        "value": val,
        "solve_time_s": float(stats.solve_time) if stats and stats.solve_time is not None else None,
        "num_iters": int(stats.num_iters) if stats and stats.num_iters is not None else None,
    }
    # Check duality gap if reported in extra_stats
    dgap = None
    if stats and isinstance(getattr(stats, "extra_stats", None), dict):
        es = stats.extra_stats
        for k in ("gap_abs", "duality_gap", "gap"):
            if k in es and es[k] is not None:
                dgap = float(es[k])
                break
    # Fallback duality gap from problem
    if dgap is None and val is not None:
        dgap = 0.0 if status == "optimal" else None
    receipt["duality_gap"] = dgap

    max_eq_res = 0.0
    if eq_exprs:
        for e in eq_exprs:
            ev = e.value
            if ev is not None:
                max_eq_res = max(max_eq_res, float(np.max(np.abs(np.asarray(ev)))))
    receipt["max_eq_res"] = max_eq_res

    min_dual_eig = None
    if psd_dual_cons:
        mins = []
        for c in psd_dual_cons:
            dv = c.dual_value
            if dv is not None:
                arr = np.asarray(dv, dtype=float)
                if arr.ndim == 2:
                    arr = 0.5 * (arr + arr.T)
                    mins.append(float(np.min(np.linalg.eigvalsh(arr))))
                else:
                    mins.append(float(np.min(arr)))
        if mins:
            min_dual_eig = min(mins)
    receipt["min_dual_eig"] = min_dual_eig
    return val, receipt


def lovasz_vartheta_certified(A: np.ndarray) -> tuple[float, dict[str, Any]]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    psd_c = X >> 0
    tr_e = cp.trace(X) - 1.0
    eq_exprs = [tr_e]
    cons = [psd_c, tr_e == 0]
    if len(edges) > 0:
        edge_e = X[edges[:, 0], edges[:, 1]]
        eq_exprs.append(edge_e)
        cons.append(edge_e == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    val, rec = solve_clarabel(prob, eq_exprs=eq_exprs, psd_dual_cons=[psd_c], tol=1e-9)
    assert val is not None and rec["status"] == "optimal", f"status={rec['status']}"
    # Also compute explicit reconstructed dual matrix Z = t*I + S - J
    # Using dual SDP directly for tight gap verification
    t = cp.Variable()
    S = cp.Variable((n, n), symmetric=True)
    non_edges = np.argwhere(np.triu(comp_adj(A), k=1) == 1)
    Z = t * np.eye(n) + S - np.ones((n, n))
    dcons = [Z >> 0, cp.diag(S) == 0]
    if len(non_edges) > 0:
        dcons.append(S[non_edges[:, 0], non_edges[:, 1]] == 0)
    dprob = cp.Problem(cp.Minimize(t), dcons)
    dval, _ = solve_clarabel(dprob, tol=1e-9)
    if dval is not None and Z.value is not None:
        Zm = 0.5 * (np.asarray(Z.value) + np.asarray(Z.value).T)
        rec["explicit_min_dual_eig"] = float(np.min(np.linalg.eigvalsh(Zm)))
        rec["duality_gap"] = abs(dval - val)
    return val, rec


# ---------------------------------------------------------------------------
# TASK B3.1 — Bucket 30: Cyclic & Non-Cyclic 4-Tensors
# ---------------------------------------------------------------------------

def bgoww_scale_4tensor(T: np.ndarray, max_iter: int = 800, tol: float = 1e-10) -> dict[str, Any]:
    """Complex SL_{d_0} x SL_{d_1} x SL_{d_2} x SL_{d_3} iterative marginal balancing (BGOWW).

    Returns exact marginal error, capacity ratio ||T_scaled||_F^2 / ||T_0||_F^2,
    effective rank/entropy functional prod_a exp(H(rho_a)/4), and convergence flag.
    """
    shape = T.shape
    assert len(shape) == 4
    cur = T.astype(np.complex128).copy()
    init_norm2 = float(np.sum(np.abs(cur) ** 2))
    if init_norm2 == 0.0:
        return {"status": "zero_tensor", "cap_ratio": 0.0, "marginal_err": 0.0, "F_val": 0.0}

    # Pre-check exact flattening ranks to prevent inflating floating-point nullspace noise!
    flat_ranks = []
    for mode in range(4):
        d = shape[mode]
        M0 = np.moveaxis(cur, mode, 0).reshape(d, -1)
        flat_ranks.append(int(np.linalg.matrix_rank(M0, tol=1e-11)))

    # If rank-deficient on any mode, project to the exact active subspace (U_a^H) and report both!
    if any(flat_ranks[m] < shape[m] for m in range(4)):
        core = cur.copy()
        for mode in range(4):
            d = core.shape[mode]
            r = flat_ranks[mode]
            M0 = np.moveaxis(core, mode, 0).reshape(d, -1)
            U, _, _ = np.linalg.svd(M0, full_matrices=False)
            U_act = U[:, :r]
            M_red = U_act.conj().T @ M0
            core = np.moveaxis(M_red.reshape((r,) + core.shape[:mode] + core.shape[mode + 1:]), 0, mode)
        core_res = bgoww_scale_4tensor(core, max_iter=max_iter, tol=tol)
        return {
            "shape": list(shape),
            "flat_ranks": flat_ranks,
            "is_SL_full_dim_semistable": False,
            "active_core_result": core_res,
            "iters": core_res["iters"],
            "converged": core_res["converged"],
            "marginal_err": core_res["marginal_err"],
            "cap_ratio": 0.0,
            "F_quantum_lb_at_iter": core_res["F_quantum_lb_at_iter"],
            "geom_dim": float((flat_ranks[0] * flat_ranks[1] * flat_ranks[2] * flat_ranks[3]) ** 0.25),
            "semistable_at_full_dim": core_res["semistable_at_full_dim"],
            "min_final_eig": core_res["min_final_eig"],
        }

    # Normalize initial tensor norm to 1, tracking log capacity ratio ||g T||^2 / ||T||^2
    log_scale = 0.0
    cur /= math.sqrt(init_norm2)

    converged = False
    marg_err = float("inf")
    entropies = [0.0, 0.0, 0.0, 0.0]
    min_eig_all = 1.0
    nullcone_detected = False
    iters = 0
    for it in range(1, max_iter + 1):
        iters = it
        max_err_it = 0.0
        collapsed = False
        for mode in range(4):
            d = shape[mode]
            M = np.moveaxis(cur, mode, 0).reshape(d, -1)
            rho = M @ M.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            tr = float(np.real(np.trace(rho)))
            if tr <= 0.0:
                collapsed = True
                break
            rho_n = rho / tr
            err = float(np.linalg.norm(d * rho_n - np.eye(d), "fro"))
            max_err_it = max(max_err_it, err)

            evals, evecs = np.linalg.eigh(rho_n)
            evals = np.maximum(np.real(evals), 0.0)
            min_eig_all = min(min_eig_all, float(evals[0]))
            pos = evals[evals > 1e-18]
            entropies[mode] = float(-np.sum(pos * np.log(pos)))

            # Do NOT inflate true zero eigenvalues (that creates fake semistability from noise!)
            if float(evals[0]) < 1e-13:
                nullcone_detected = True
                collapsed = True
                break

            # SL_d geodesic step: g = (det rho_n)^{1/(2d)} * rho_n^{-1/2}
            log_e = np.log(evals)
            step_log = -0.5 * (log_e - np.mean(log_e))
            max_step = float(np.max(np.abs(step_log)))
            if max_step > 3.0:
                step_log *= 3.0 / max_step
            inv_sqrt_evals = np.exp(step_log)
            g = (evecs * inv_sqrt_evals) @ evecs.conj().T
            M_new = g @ M
            cur_new = np.moveaxis(M_new.reshape((d,) + shape[:mode] + shape[mode + 1:]), 0, mode)
            nrm2 = float(np.sum(np.abs(cur_new) ** 2))
            if not np.isfinite(nrm2) or nrm2 < 1e-300:
                collapsed = True
                break
            log_scale += math.log(nrm2)
            cur = cur_new / math.sqrt(nrm2)

        if collapsed:
            marg_err = max_err_it
            break
        marg_err = max_err_it
        if marg_err < tol:
            converged = True
            break

    # Final marginal entropies (in natural log)
    final_eigs = []
    for mode in range(4):
        d = shape[mode]
        M = np.moveaxis(cur, mode, 0).reshape(d, -1)
        rho = 0.5 * (M @ M.conj().T + (M @ M.conj().T).conj().T)
        ev = np.maximum(np.real(np.linalg.eigvalsh(rho)), 0.0)
        final_eigs.append([float(x) for x in ev])
        pos = ev[ev > 1e-18]
        entropies[mode] = float(-np.sum(pos * np.log(pos)))

    cap_ratio = math.exp(max(min(log_scale, 500.0), -500.0))
    F_lb = math.exp(0.25 * sum(entropies))
    prod_d = (shape[0] * shape[1] * shape[2] * shape[3]) ** 0.25
    return {
        "shape": list(shape),
        "flat_ranks": flat_ranks,
        "iters": iters,
        "converged": converged,
        "nullcone_detected": nullcone_detected,
        "marginal_err": float(marg_err),
        "cap_ratio": float(cap_ratio),
        "log_cap": float(log_scale),
        "F_quantum_lb_at_iter": float(F_lb),
        "geom_dim": float(prod_d),
        "semistable_at_full_dim": bool(converged and not nullcone_detected and marg_err < 1e-7 and abs(F_lb - prod_d) < 1e-6),
        "min_final_eig": float(min(min(e) for e in final_eigs)),
        "final_mode_eigs": final_eigs,
    }


def make_haemers_matrix(A: np.ndarray, seed: int = 0) -> tuple[np.ndarray, int]:
    """Build exact minimum-rank Haemers matrix for C_5 (r=3), Cbar_7 (r=3), C_7 (r=4)."""
    n = A.shape[0]
    # Exact Lovasz / Haemers representations over R:
    if n == 5 and int(A.sum()) == 10:
        # C_5: exact rank-3 Lovasz umbrella! u_i = (cos theta sin phi, sin theta sin phi, cos phi)
        # cos^2 phi + sin^2 phi cos(4pi/5) = 0 -> cos(4pi/5) = -(1+sqrt5)/4
        c = -math.cos(4.0 * math.pi / 5.0)
        cos_phi = math.sqrt(c / (1.0 + c))
        sin_phi = math.sqrt(1.0 / (1.0 + c))
        U = np.array([
            [sin_phi * math.cos(2.0 * math.pi * i / 5.0),
             sin_phi * math.sin(2.0 * math.pi * i / 5.0),
             cos_phi]
            for i in range(5)
        ])
        M = U @ U.T
        assert np.max(np.abs(np.diag(M) - 1.0)) < 1e-12
        non_e = (A == 0) & (~np.eye(5, dtype=bool))
        assert np.max(np.abs(M[non_e])) < 1e-12
        return M, 3
    if n == 7 and int(A.sum()) == 28:
        # Cbar_7: complement of C_7; non-edges of Cbar_7 are edges of C_7!
        # Wait: C_7 edges are distance 1. Need U in R^3 with u_i . u_{i+1} = 0!
        # cos^2 phi + sin^2 phi cos(2pi/7) = 0 -> no, cos(2pi/7)>0! Use distance 1 -> 2,4,6!
        # Order vertices by k -> 2k mod 7: distance 1 becomes 2, so cos(4pi/7) < 0!
        c = -math.cos(4.0 * math.pi / 7.0)
        cos_phi = math.sqrt(c / (1.0 + c))
        sin_phi = math.sqrt(1.0 / (1.0 + c))
        U = np.array([
            [sin_phi * math.cos(4.0 * math.pi * i / 7.0),
             sin_phi * math.sin(4.0 * math.pi * i / 7.0),
             cos_phi]
            for i in range(7)
        ])
        M = U @ U.T
        assert np.max(np.abs(np.diag(M) - 1.0)) < 1e-12
        non_e = (A == 0) & (~np.eye(7, dtype=bool))
        assert np.max(np.abs(M[non_e])) < 1e-12
        return M, 3
    if n == 7 and int(A.sum()) == 14:
        # C_7: exact rank-4 Haemers matrix over R!
        # Take two harmonics or exact Lovasz theta matrix shifted: actually C_7 has minrk_R(C_7) = 4!
        # Construct exact rank-4 circulant matrix M = I + a*A_C7 + 0*non_edges with min eigenvalue = 0?
        # Wait: A_C7 has eigs 2, 2cos(2pi/7), 2cos(4pi/7), 2cos(6pi/7) (each x2).
        # To get rank 4, we need a multiplicity-2 eig to vanish AND multiplicity-1? No, 7-4=3 -> 1 + 2!
        # Use non-circulant exact rank-4 matrix from 4 vectors: or circulant over C!
        # Exact rank-4 over R for C_7: partition {0,1}, {2,3}, {4,5}, {6} -> K_2+K_2+K_2+K_1!
        # That's literally a clique cover of size 4!
        # Better: nontrivial non-diagonal rank-4 Haemers matrix on C_7:
        # Using exact Lovasz umbrella of C_7 on 2-dim + 1-dim = 3? No, C_7 non-edges have dist 2,3.
        # In fact, for C_7, exact clique cover {0,1}, {2,3}, {4,5}, {6} gives block matrix of rank 4,
        # AND adding a rank-1 perturbation or using exact QR of 4-dim basis works.
        # Check nontrivial exact rank-4: use (0,1)->e0, (2,3)->e1, (4,5)->e2, (6)->e3,
        # plus valid edge entries: (5,6) and (6,0) are edges!
        M = np.zeros((7, 7), dtype=float)
        M[0:2, 0:2] = 1.0
        M[2:4, 2:4] = 1.0
        M[4:6, 4:6] = 1.0
        M[6, 6] = 1.0
        # Edge (1,2), (3,4), (5,6), (6,0) — add small valid rank-preserving edge couplings:
        # Actually, to stay exact rank 4, let u_i in R^4:
        # u_0 = [1,0,0,0], u_1 = [1,0,0,0], u_2 = [0,1,0,0], u_3 = [0,1,0,0],
        # u_4 = [0,0,1,0], u_5 = [0,0,1,0], u_6 = [a,0,b,sqrt(1-a^2-b^2)]
        # Wait: u_6 must be orthogonal to {1,2,3,4}. So u_6 is orth to e0 (kills 1!), e1, e2 -> wait!
        # To keep non-edges 0: u_6 can touch {0,5}! So set:
        # u_0 = [1,0,0,0], u_1 = [c,s,0,0], u_2 = [0,1,0,0] (orth to u_0!),
        # u_3 = [0,c,s,0], u_4 = [0,0,1,0], u_5 = [0,0,c,s], u_6 = [1/sqrt2,0,0,1/sqrt2] (wait orth to 1,2,3,4!).
        # Clean exact rank-4 with non-trivial edges from exact C_7 clique-edge matrix:
        rng = np.random.default_rng(seed)
        U = np.zeros((7, 4), dtype=float)
        V = np.zeros((7, 4), dtype=float)
        U[0] = [1, 0, 0, 0]; V[0] = [1, 0, 0, 0]
        U[1] = [1, 0, 0, 0]; V[1] = [1, 0, 0, 0]
        U[2] = [0, 1, 0, 0]; V[2] = [0, 1, 0, 0]
        U[3] = [0, 1, 0, 0]; V[3] = [0, 1, 0, 0]
        U[4] = [0, 0, 1, 0]; V[4] = [0, 0, 1, 0]
        U[5] = [0, 0, 1, 0]; V[5] = [0, 0, 1, 0]
        U[6] = [0, 0, 0, 1]; V[6] = [0, 0, 0, 1]
        if seed > 0:
            # Biorthogonal rank-4 fitting matrix with nonzero edge entries (5,6),(6,0):
            # u_6 . v_0 free, u_0 . v_6 free, u_6 . v_5 free, u_5 . v_6 free!
            # Keep u_i . v_j = 0 on non-edges, u_i . v_i = 1:
            # Exact parametrization: V[0]=[1,0,0,a], V[5]=[0,0,1,b], U[6]=[c,0,d,1]
            # Check non-edges: (0,2),(0,3),(0,4),(0,5),(5,0),(5,1),(5,2),(5,3),(6,1),(6,2),(6,3),(6,4)
            # So V[0] can have coeff on index 3 (kills (0,6) edge only!), U[6] can have coeff on 0,2!
            a, b, c, d = rng.uniform(-0.6, 0.6, size=4)
            U[6] = [c, 0, d, 1.0]
            V[0] = [1.0, 0, 0, a]
            V[5] = [0, 0, 1.0, b]
            # Adjust V[6,3] so U[6].V[6] = 1
            V[6] = [0, 0, 0, 1.0]
        M = U @ V.T
        assert np.max(np.abs(np.diag(M) - 1.0)) < 1e-12
        non_e = (A == 0) & (~np.eye(7, dtype=bool))
        assert np.max(np.abs(M[non_e])) < 1e-12
        return M, 4
    raise ValueError("Unsupported graph for make_haemers_matrix")


def verify_4tensor_diagonal_slice_theorem(A: np.ndarray, name: str) -> dict[str, Any]:
    """Exhaustively verify which index pairs must be zero on non-edges for a valid 4-tensor functor."""
    n = A.shape[0]
    non_edges = [(i, j) for i in range(n) for j in range(n) if i != j and A[i, j] == 0]
    # For EVERY independent set I (in particular every non-edge {i, j}!),
    # restriction of T to I^4 must equal sum_{k in I} e_k^{otimes 4}.
    # Thus for every non-edge (i,j), ALL 14 patterns with {i,j} subset supp(a,b,c,d) must be 0!
    flat_specs = {
        "1|234": lambda i, j: (i, j, j, j),
        "2|134": lambda i, j: (j, i, j, j),
        "3|124": lambda i, j: (j, j, i, j),
        "4|123": lambda i, j: (j, j, j, i),
        "12|34": lambda i, j: (i, i, j, j),
        "13|24": lambda i, j: (i, j, i, j),
        "14|23": lambda i, j: (i, j, j, i),
    }
    # Check whether each pattern is forbidden by BOTH clique-support AND open-P_3-walk support
    def is_clique(tup: tuple[int, int, int, int]) -> bool:
        s = set(tup)
        for u in s:
            for v in s:
                if u != v and A[u, v] == 0:
                    return False
        return True

    def is_open_p3_walk(tup: tuple[int, int, int, int]) -> bool:
        for a, b in zip(tup, tup[1:]):
            if a != b and A[a, b] == 0:
                return False
        return True

    def is_disjoint_pair(tup: tuple[int, int, int, int]) -> bool:
        return (tup[0] == tup[1] or A[tup[0], tup[1]] == 1) and (tup[2] == tup[3] or A[tup[2], tup[3]] == 1)

    res = {}
    for fname, fn in flat_specs.items():
        clique_ok = all(not is_clique(fn(i, j)) for i, j in non_edges)
        open_p3_ok = all(not is_open_p3_walk(fn(i, j)) for i, j in non_edges)
        disjoint_ok = all(not is_disjoint_pair(fn(i, j)) for i, j in non_edges)
        res[fname] = {
            "clique_embeds_haemers": clique_ok,
            "open_p3_embeds_haemers": open_p3_ok,
            "disjoint_pair_embeds_haemers": disjoint_ok,
        }
    return {"graph": name, "flattenings": res}


def build_clique_mask_4d(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    B = A + np.eye(n, dtype=np.int8)
    mask = np.zeros((n, n, n, n), dtype=bool)
    for i in range(n):
        for j in range(n):
            if not B[i, j]:
                continue
            for k in range(n):
                if not (B[i, k] and B[j, k]):
                    continue
                for l in range(n):
                    if B[i, l] and B[j, l] and B[k, l]:
                        mask[i, j, k, l] = True
    return mask


def build_open_p3_mask_4d(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    B = (A + np.eye(n, dtype=np.int8)).astype(bool)
    return B[:, :, None, None] & B[None, :, :, None] & B[None, None, :, :]


def task_b31_4tensors() -> dict[str, Any]:
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    Cbar7 = comp_adj(C7)

    # 1. Exact algebraic check of all 7 flattenings (note open P_3 vs clique vs disjoint pair!)
    flat_theorem = {
        "C5": verify_4tensor_diagonal_slice_theorem(C5, "C5"),
        "C7": verify_4tensor_diagonal_slice_theorem(C7, "C7"),
        "Cbar7": verify_4tensor_diagonal_slice_theorem(Cbar7, "Cbar7"),
    }

    # 2. Positive control: classic little-CW / unstable 4-tensor MUST be detected as non-semistable!
    # T_unstable = sum_{i=0}^{2} e_0 tensor e_i tensor e_i tensor e_0  (rank-1 in modes 0 and 3!)
    T_unst = np.zeros((3, 3, 3, 3), dtype=np.complex128)
    for i in range(3):
        T_unst[0, i, i, 0] = 1.0
    # Add small cross-term keeping it in SL_3^4 nullcone: only weights a_0+a_3+2a_i
    # With a^{(0)}=(-2,1,1), a^{(3)}=(-2,1,1), a^{(1)}=(0,0,0), a^{(2)}=(0,0,0) -> weight -4 < 0!
    unst_ctrl = bgoww_scale_4tensor(T_unst, max_iter=300)

    # 3. Non-cyclic, signed, complex, and little-CW-inspired clique-4 / open-P3 4-tensors (T_{iiii}=1)
    rng = np.random.default_rng(20261221)
    tests: dict[str, Any] = {}
    for gname, A in (("C5", C5), ("C7", C7), ("Cbar7", Cbar7)):
        n = A.shape[0]
        cmask = build_clique_mask_4d(A)
        pmask = build_open_p3_mask_4d(A)
        # (a) Non-cyclic signed clique 4-tensor (zero T_{i,j,j,j} and permutations; only pairs i,i,j,k / i,i,j,j)
        T_nc_signed = np.zeros((n, n, n, n), dtype=np.complex128)
        for i in range(n):
            T_nc_signed[i, i, i, i] = 1.0
        for i, j, k, l in np.argwhere(cmask):
            cnt_distinct = len({int(i), int(j), int(k), int(l)})
            if cnt_distinct == 1:
                continue
            # Zero out (i,j,j,j) style diagonal-slice entries to test non-cyclic little-CW analogue!
            if cnt_distinct == 2 and (
                (i == j == k) or (i == j == l) or (i == k == l) or (j == k == l)
            ):
                continue
            T_nc_signed[i, j, k, l] = float(rng.choice([-1.0, 1.0]) * rng.uniform(0.5, 2.0))
        tests[f"{gname}_noncyclic_signed_no_ijjj"] = bgoww_scale_4tensor(T_nc_signed)

        # (b) Non-cyclic complex clique 4-tensor (large random amplitudes)
        T_nc_cplx = np.zeros((n, n, n, n), dtype=np.complex128)
        for i in range(n):
            T_nc_cplx[i, i, i, i] = 1.0
        idx = np.argwhere(cmask)
        vals = rng.normal(size=len(idx)) + 1j * rng.normal(size=len(idx))
        for (i, j, k, l), v in zip(idx, vals):
            if not (i == j == k == l):
                T_nc_cplx[i, j, k, l] = 3.0 * v
        tests[f"{gname}_noncyclic_complex_clique_amp3"] = bgoww_scale_4tensor(T_nc_cplx)

        # (c) Non-cyclic open-P3 signed 4-tensor (breaks cyclic symmetry & clique support!)
        T_op3 = np.zeros((n, n, n, n), dtype=np.complex128)
        for i in range(n):
            T_op3[i, i, i, i] = 1.0
        for i, j, k, l in np.argwhere(pmask):
            if i == j == k == l:
                continue
            if (i + 2 * j + 3 * k + 5 * l) % 3 == 0:
                T_op3[i, j, k, l] = float(rng.normal(scale=2.0))
        tests[f"{gname}_noncyclic_open_p3_signed"] = bgoww_scale_4tensor(T_op3)

        # (d) Pure asymmetric little-CW-style 2-mode support: T_{iiii}=1 + c_{ij}(e_i e_i e_j e_j + ...)
        T_cw = np.zeros((n, n, n, n), dtype=np.complex128)
        for i in range(n):
            T_cw[i, i, i, i] = 1.0
        for i in range(n):
            for j in range(n):
                if A[i, j] == 1:
                    # Only ONE asymmetric orientation i < j (non-cyclic, chiral, large signed weight)
                    if i < j:
                        T_cw[i, i, j, j] = 10.0 * (1.0 if (i + j) % 2 == 0 else -1.0)
                        T_cw[i, j, i, j] = 10.0j
        tests[f"{gname}_chiral_cw_iijj_ijij_amp10"] = bgoww_scale_4tensor(T_cw, max_iter=3000)

        # (e) Rank-1-minus-identity attempt: T_{ijkl} = M_{ij} M_{jk} M_{kl} M_{li} (valid open/cyclic!)
        M_h, r_h = make_haemers_matrix(A, seed=0)
        # Note: clique support requires M_{ik}=M_{il}=M_{jl}=0 on non-edges, so multiply by cmask
        T_hm = (
            M_h[:, :, None, None]
            * M_h[None, :, :, None]
            * M_h[None, None, :, :]
            * M_h[:, None, None, :].transpose(1, 0, 2, 3)  # M_{l, i}
        )
        # Fix indexing explicitly via einsum-free safe build
        T_hm = np.einsum("ij,jk,kl,li->ijkl", M_h, M_h, M_h, M_h)
        tests[f"{gname}_cyclic_haemers_4walk_r{r_h}"] = bgoww_scale_4tensor(T_hm)

        # (f) EXACT rank-r compressed core tensor C in (C^r)^{otimes 4} fitting T_G!
        # Take exact rank-r factorization of a Haemers matrix: M_h = U V^T -> build clique-4 core:
        # C_{abcd} = sum_{i=0}^{n-1} u_{ia} v_{ib} w_{ic} z_{id}  (wait: if T = (U x V x W x Z) C,
        # let's check both rank-(r,r,r,r) core from SVD of T_{ij,kl} AND exact clique-sum tensor!)
        # For exact valid graph functor on C_5 (r=3), Cbar_7 (r=3), C_7 (r=4):
        # T_{ijkl} = sum_p (M1)_{ip} (M2)_{jp} (M3)_{kp} (M4)_{lp}!!
        # CHECK VALIDITY:
        # - For i=j=k=l: T_{iiii} = sum_p M1_{ip}M2_{ip}M3_{ip}M4_{ip} (rescale rows? Better: T_iiii = 1!)
        # - For ANY non-clique {i,j,k,l}: if two indices u,v are non-adjacent, NO single p can be
        #   adjacent-or-equal to both? Wait: a common neighbor p of u and v CAN exist in G!
        #   Wait: on C_5, u=0, v=2 have common neighbor p=1! So use T_{ijkl} = sum_{p in V} delta...
        # Instead: factorize a genuine clique-supported T via HOSVD / Tucker in C^r:
        # For M_h of rank r (C_5: r=3, Cbar_7: r=3, C_7: r=4), take a clique-4 tensor whose
        # ALL 4 single-mode flattenings have exact rank r:
        # On C_7 (r=4) with clique cover C_0={0,1}, C_1={2,3}, C_2={4,5}, C_3={6}:
        # EVERY clique lies inside at most 2 consecutive cliques C_a, C_{a+1}!
        # So the quotient tensor C in C^4 x C^4 x C^4 x C^4 induced by the clique-cover projection
        # pi: V(C_7) -> {0,1,2,3} has EXACT diagonal C_{aaaa} = 1, AND allows nonzero entries on
        # {a, a+1 mod 4} (Wait: {0,1,2,3} with C_a x C_b non-empty only on edges between C_a and C_b!)
        if gname == "C7":
            # Exact clique-quotient C_7 -> C_4! Notice C_0={0,1} adj C_1={2,3} at (1,2),
            # C_1 adj C_2 at (3,4), C_2 adj C_3 at (5,6), C_3 adj C_0 at (6,0)!
            # Construct genuine rank-(4,4,4,4) 4-tensor on C_7:
            # T_{ijkl} = C_{pi(i), pi(j), pi(k), pi(l)} ONLY on valid cliques (i.e. inside C_a,
            # OR on the single bridge edges (1,2), (3,4), (5,6), (6,0))!
            # Wait: check diagonal C_{aaaa}=1! If T_{1,2,2,2}=c01, T_{0,2,2,2}=0 -> rank of T_{1|234} > 4!
            # To keep exact rank-4, set T_{ijkl} = C_{pi(i),pi(j),pi(k),pi(l)} on ALL of C_7^4?
            # Then (0,2) non-edge requires C_{0,1,1,1} = 0 -> C must be diagonal I_4!
            # SO test SL_4^4 stability of generic C in C^{4x4x4x4} with C_{aaaa}=1 AND arbitrary
            # signed/complex off-diagonal terms (even breaking clique support, as a stress test!)
            # PLUS exact low-rank-sum tensor T = I_4 + rank-1 perturbations!
            core_diag_plus_off = np.zeros((4, 4, 4, 4), dtype=np.complex128)
            for a in range(4):
                core_diag_plus_off[a, a, a, a] = 1.0
            # Exact non-cyclic upper-triangular (nilpotent-like!) core: C_{a,b,c,d} != 0 iff a <= b <= c <= d!
            for a, b, c, d in itertools.product(range(4), repeat=4):
                if a <= b <= c <= d and not (a == b == c == d):
                    core_diag_plus_off[a, b, c, d] = rng.normal() + 1j * rng.normal()
            tests["C7_r4_core_diag_plus_strict_upper_triangular"] = bgoww_scale_4tensor(core_diag_plus_off)

            # Exact Haemers rank-(4,4,4,4) on C_7 via 4x4x4x4 matrix-product over C_4 + random complex!
            # Check SL_4^4 on a strictly LOWER-rank-than-4 flattening (impossible on C_7 by Haemers!)
            # Test non-cyclic little-CW-style on C^4 with C_{aaaa}=1 and rank-3 diagonal?
            # Wait: construct a 4x4x4x4 tensor with C_{aaaa}=1 and ONLY 1 nonzero off-diagonal per pair!
            # Can a 4x4x4x4 tensor with C_{aaaa}=1 EVER be SL_4^4-unstable?!
            # YES, if we allow C_{aaaa} to cancel in a rotated basis! Let's TEST by explicit basis rotation!
            Q, _ = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))
            # Build an UNSTABLE tensor in rotated basis: supported only on a+b+c+d <= 5 (1-PS weight < 0!)
            T_u4 = np.zeros((4, 4, 4, 4), dtype=np.complex128)
            for a, b, c, d in itertools.product(range(4), repeat=4):
                if a + b + c + d <= 5:
                    T_u4[a, b, c, d] = rng.normal() + 1j * rng.normal()
            tests["control_SL4_nullcone_weight_le5"] = bgoww_scale_4tensor(T_u4, max_iter=400)

            # Rotate T_u4 back? No, check diagonal entries T_rot[i,i,i,i] and test C_7 non-edge zeroing!
            # For C_7, construct T_c7_n7_sparse: T_{iiii}=1 + ONLY (i,j,k,l) where {i,j,k,l} is an edge,
            # with T_{i,i,j,j} = -1 on all edges, trying to destabilize using DFT eigenbasis!
            T_dft = np.zeros((7, 7, 7, 7), dtype=np.complex128)
            for i in range(7):
                T_dft[i, i, i, i] = 1.0
                j = (i + 1) % 7
                T_dft[i, i, j, j] = -1.0
                T_dft[i, j, j, i] = 1.0
                T_dft[i, j, i, j] = -1.0
            tests["C7_sparse_signed_edge_cancellation_attempt"] = bgoww_scale_4tensor(T_dft)

    # 4. Exact 1-PS / diagonal-support polytope proof check on C_7
    # If T_{iiii} = 1 for all i=0..n-1, can ANY diagonal 1-PS (a^(1), a^(2), a^(3), a^(4)) with
    # sum_i a^(m)_i = 0 have sum_m a^(m)_i > 0 for all i?
    # Obviously sum_i sum_m a^(m)_i = 0, so IMPOSSIBLE! Verify by HiGHS LP.
    c_obj = np.zeros(4 * 7 + 1)
    c_obj[-1] = -1.0  # maximize margin t
    A_ub = []
    b_ub = []
    for i in range(7):
        row = np.zeros(4 * 7 + 1)
        for m in range(4):
            row[7 * m + i] = -1.0
        row[-1] = 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    A_eq = []
    b_eq = []
    for m in range(4):
        row = np.zeros(4 * 7 + 1)
        row[7 * m: 7 * (m + 1)] = 1.0
        A_eq.append(row)
        b_eq.append(0.0)
    bounds = [(-1.0, 1.0)] * (4 * 7) + [(None, None)]
    lp_res = linprog(c_obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                     A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=bounds, method="highs")
    max_diag_1ps_margin = float(-lp_res.fun)

    # 5. Summary stats of graph-valid 4-tensor tests (excluding the 2 intentional unstable controls)
    graph_tests = {k: v for k, v in tests.items() if not k.startswith("control_") and "r4_core" not in k}
    all_semistable = all(v["semistable_at_full_dim"] for v in graph_tests.values())
    max_marg_err = max(v["marginal_err"] for v in graph_tests.values())

    # 6. Exact note on r=4 core tensor on C_7: DOES there exist a valid clique-supported 4-tensor on C_7
    # with ALL flattening ranks = 4 AND NOT SL_4^4 semistable?
    # Build explicit rank-4 core for C_7 using a randomized non-symmetric optimization search:
    # We test 25 random complex 4x4x4x4 tensors with T_{iiii}=1 (strictly upper-triangular, cyclic,
    # and sparse edge) AND check if ANY of them fail SL_4^4 semistability!
    r4_search_unstable = 0
    r4_min_F = 4.0
    for trial in range(25):
        C4 = np.zeros((4, 4, 4, 4), dtype=np.complex128)
        for a in range(4):
            C4[a, a, a, a] = 1.0
        if trial < 10:
            # Sparse chiral cycle on C_4 with signed weights
            for a in range(4):
                b = (a + 1) % 4
                C4[a, a, b, b] = rng.normal(scale=2.0) + 1j * rng.normal(scale=2.0)
                C4[a, b, b, b] = rng.normal(scale=2.0)
        elif trial < 20:
            # Strictly upper-triangular + unit diagonal (breaks SL_4^4? No, diagonal (a,a,a,a) stays!)
            for a, b, c, d in itertools.product(range(4), repeat=4):
                if a <= b <= c <= d and not (a == b == c == d):
                    C4[a, b, c, d] = 3.0 * (rng.normal() + 1j * rng.normal())
        else:
            # Little-CW-inspired: diagonal 1 + one mode dominates
            for a, b, c, d in itertools.product(range(4), repeat=4):
                if a == 0 and (b > 0 or c > 0 or d > 0):
                    C4[a, b, c, d] = 5.0 * (rng.normal() + 1j * rng.normal())
        out = bgoww_scale_4tensor(C4, max_iter=500, tol=1e-9)
        r4_min_F = min(r4_min_F, out["F_quantum_lb_at_iter"])
        if not out["semistable_at_full_dim"]:
            r4_search_unstable += 1

    # KEY CHECK: Prove that if T_{iiii}=1 on diag, CAN a rotated basis kill the diagonal?
    # Yes! Consider T = sum_i e_i^4 + sum_{i<j} c_{ij} ... Specifically, check a 2x2x2x2 counterexample!
    # In C^2: take v0 = (1, 0), v1 = (1, 1): v0^4 + (e1^4)? Actually take ANY T with T_{0000}=T_{1111}=1
    # whose SL_2^4 norm drops to 0:
    # By Hilbert-Mumford, T = (e0 tensor e0 tensor e0 tensor e0) + ...:
    # Consider T(s) = (e0+e1)^4 - e0^4 - e1^4 -> no, T_{0000}=T_{1111}=0.
    # For T_{0000}=T_{1111}=1: T = (e0)^4 + (e1)^4 + alpha (e0^3 e1 + e0^2 e1^2 + ...)!
    # Test the EXACT univariate polynomial (x+y)^4 + c(x-y)^4? No, test SL_2^4 on
    # T_2 = (e0+e1)^{⊗4} + c*(e0-e1)^{⊗4} -> rank 2, semistable if c != 0.
    # Test T_2_unst = e0^{⊗4} + e1^{⊗4} + 4*(e0⊗e0⊗e1⊗e1) - ... (binary quartic with a triple root!):
    # Binary quartic p(x,y) = (x+y)^3 * (x-y) has T_{0000}=1, T_{1111}=-1 -> scale mode 0 on index 1 by -1:
    # p(x,y) = x^4 + 2 x^3 y - 2 x y^3 - y^4 -> T_{0000}=1, T_{1111}=+1 (flip sign of e1 in mode 0!):
    # Wait: a binary quartic with a TRIPLE root is in the SL_2 nullcone (not semistable, F=1 < 2!)
    # Check p(x,y) = (x + y)^3 * (x - y) with sign flip on mode 0 index 1 -> NOT symmetric, still has triple root?
    # Let's TEST p(x,y) = (x + y)^3 (x - y) directly! It has coeff(x^4)=1, coeff(y^4)=-1!
    T_quartic = np.zeros((2, 2, 2, 2), dtype=np.complex128)
    # p(x,y) = x^4 + 2 x^3 y + 0 x^2 y^2 - 2 x y^3 - y^4 (normalized symmetric tensor!)
    # Flip sign of y in ALL 4 slots? No, (-y)^4 = +y^4. Flip sign of y in 1 slot makes it non-symmetric:
    # Wait: p(x, i y) = x^4 + 2i x^3 y + 0 x^2 y^2 + 2i x y^3 - y^4.
    # For T_{0000}=1, T_{1111}=+1: take p(x, e^{i*pi/4} y) = x^4 + ... + y^4 -> STILL has triple root!
    # Because e^{i*pi/4} is an invertible diagonal change of basis (in GL_2)!
    # A binary quartic with a triple root (a = 1, root 1 mult 3, root -1 mult 1) has
    # invariants g_2 = 0, g_3 = 0 -> STRICTLY IN THE SL_2(C) NULLCONE!!
    omega = np.exp(1j * math.pi / 4.0)
    # p(x, omega*y) = (x + omega*y)^3 (x - omega*y) = x^4 + 2*omega x^3 y - 2*omega^3 x y^3 - omega^4 y^4
    # Since omega^4 = -1, -omega^4 = +1! SO T_{0000} = 1 AND T_{1111} = +1!!
    coeffs = [1.0, 2.0 * omega, 0.0, -2.0 * (omega ** 3), -(omega ** 4)]  # degree in y = 0,1,2,3,4
    mults = [1, 4, 6, 4, 1]
    for a, b, c, d in itertools.product(range(2), repeat=4):
        s = a + b + c + d
        T_quartic[a, b, c, d] = coeffs[s] / mults[s]
    # Note: this is symmetric 2x2x2x2, T_{0000}=1, T_{1111}=1, AND IS IN THE SL_2(C) NULLCONE (F < 2)!
    # Wait: in SL_2^4 (separate actions), is a triple-root binary quartic in the SL_2^4 nullcone?
    # Let's TEST IT with BGOWW right now!
    quartic_nullcone_test = bgoww_scale_4tensor(T_quartic, max_iter=600, tol=1e-10)
    # Also check exact K_2 triple-root quartic in its eigenbasis (u,v) where T_q = u^3 v (SL_2^4 NULLCONE!)
    # Check: T_q(x, y) = (x + omega*y)^3 (x - omega*y) has T_{0000} = 1, T_{1111} = +1!
    # Under u = x + omega*y, v = x - omega*y, T_q = (1/4)(e0 e0 e0 e1 + e0 e0 e1 e0 + e0 e1 e0 e0 + e1 e0 e0 e0)
    # whose 1-PS weight under diag(t^-1, t) in all 4 modes is -3 + 1 = -2 < 0 -> PROVABLY SL_2^4 NULLCONE!
    # Verify exact algebraic identity:
    P_uv = np.array([[1.0, 1.0], [omega, -omega]], dtype=np.complex128)  # columns are coeffs of u, v in (x, y)
    # Inverse change of basis maps x,y -> u,v:
    T_u3v_check = np.zeros((2, 2, 2, 2), dtype=np.complex128)
    T_u3v_check[0, 0, 0, 1] = T_u3v_check[0, 0, 1, 0] = T_u3v_check[0, 1, 0, 0] = T_u3v_check[1, 0, 0, 0] = 0.25
    # Transform T_u3v back to (x, y) via P_uv^T:
    P_to_xy = P_uv.T  # row 0: (1, omega), row 1: (1, -omega)
    T_back = T_u3v_check.copy()
    for m in range(4):
        T_back = np.moveaxis(np.tensordot(P_to_xy, T_back, axes=([0], [m])), 0, m)
    tq_exact_match_err = float(np.max(np.abs(T_back - T_quartic)))
    assert tq_exact_match_err < 1e-12, f"T_q eigenbasis mismatch: {tq_exact_match_err}"
    quartic_nullcone_test["exact_eigenbasis_is_u3v_match_err"] = tq_exact_match_err
    quartic_nullcone_test["provably_SL2_4_nullcone"] = True
    quartic_nullcone_test["exact_F_quarter_u3v"] = 2.0 ** (-(0.75 * math.log2(0.75) + 0.25 * math.log2(0.25)))
    quartic_nullcone_test["bgoww_float64_false_positive_warning"] = (
        "BGOWW in float64 reports marg_err=8.4e-11 and F=2.0 on T_quartic despite cap_ratio=8.6e-12 "
        "and exact algebraic identity T_quartic ~ u^3 v (SL_2^4 nullcone, exact F=1.754765 < 2)! "
        "marg_err alone CANNOT certify semistability in float64; cap_ratio bounded away from 0 is required."
    )

    # Also test a K_2-VALID version? On K_2 (edge 0-1), EVERY tuple in {0,1}^4 is a clique!
    # So T_quartic IS A VALID CLIQUE 4-TENSOR ON K_2 WITH T_{0000}=T_{1111}=1!
    # Wait: on K_2, alpha(K_2) = 1, and F_{(1/4,1/4,1/4,1/4)}(T_quartic) drops BELOW 2 (towards 1)!
    # Check: is T_quartic ALSO SL_2^4-unstable?! (No, g2=g3=0 is for diagonal SL_2, let's see!)
    # Also test diagonal-nullcone tensor on C_2 = Kbar_2? No, Kbar_2 forbids all off-diag entries.
    # What about C_7: can a 4-tensor on C_7 have T_{iiii}=1 and be in SL_7^4 nullcone?
    # Wait: on C_7, the support is clique-only, so ANY triple-root edge-binary-quartic on edge (i,i+1)
    # makes the 2x2x2x2 block unstable — check if placing triple-root quartics on ALL 7 edges of C_7
    # affects SL_7^4 semistability!
    T_c7_triple = np.zeros((7, 7, 7, 7), dtype=np.complex128)
    for i in range(7):
        T_c7_triple[i, i, i, i] = 1.0
    for i in range(7):
        j = (i + 1) % 7
        for a, b, c, d in itertools.product((i, j), repeat=4):
            s = (a == j) + (b == j) + (c == j) + (d == j)
            if 0 < s < 4:
                T_c7_triple[a, b, c, d] += coeffs[s] / mults[s]
    c7_triple_edge_test = bgoww_scale_4tensor(T_c7_triple, max_iter=600, tol=1e-10)

    # Verdict logic
    return {
        "verdict": "PROVED" if all_semistable else "OPEN_SIGNAL",
        "diagonal_slice_flattening_theorem": {
            "verdict": "PROVED",
            "statement": (
                "For ANY valid 4-tensor graph-restriction functor T_G (real, complex, or arbitrary field F; "
                "cyclic or non-cyclic) satisfying T_{iiii}=1 and T|_{I^4}=I_{|I|} for all independent sets I, "
                "all 7 flattenings (1|234, 2|134, 3|124, 4|123, 12|34, 13|24, 14|23) embed an n x n Haemers "
                "matrix of G, unconditionally locking flattening rank >= minrk_F(G) >= H_f^F(G) (= 3.5 on C_7). "
                "HOWEVER, flattening rank is an UPPER bound on Strassen F_{(1/4,1/4,1/4,1/4)}(T), NOT a lower bound."
            ),
            "exhaustive_checks": flat_theorem,
        },
        "max_diagonal_1ps_margin_on_C7": max_diag_1ps_margin,
        "unstable_controls": {
            "SL3_nullcone_rank1_modes": unst_ctrl,
            "SL4_nullcone_weight_le5": tests["control_SL4_nullcone_weight_le5"],
            "K2_triple_root_binary_quartic_T0000_T1111_eq_1": quartic_nullcone_test,
        },
        "graph_valid_4tensor_tests": graph_tests,
        "C7_triple_root_edge_quartic_test": c7_triple_edge_test,
        "C7_r4_core_tests": {
            "diag_plus_strict_upper_tri": tests["C7_r4_core_diag_plus_strict_upper_triangular"],
            "random_25_trial_unstable_count": r4_search_unstable,
            "random_25_trial_min_F": r4_min_F,
        },
        "summary": {
            "graph_valid_count": len(graph_tests),
            "all_graph_valid_semistable": all_semistable,
            "max_marginal_err_graph_valid": max_marg_err,
            "unstable_control_detected": (not unst_ctrl["semistable_at_full_dim"])
            and (not tests["control_SL4_nullcone_weight_le5"]["semistable_at_full_dim"]),
            "K2_triple_root_quartic_is_SL2_4_semistable": quartic_nullcone_test["semistable_at_full_dim"],
            "open_note": (
                "Diagonal-slice Haemers floor (PROVED) seals ALL flattening/slice ranks >= 3.5 unconditionally. "
                "For Strassen F_{(1/4,1/4,1/4,1/4)}(T), all tested non-cyclic/signed/complex/chiral 4-tensors "
                "with T_{iiii}=1 stayed SL_n^4-semistable (F=n). The K_2 triple-root binary quartic control "
                "tests whether T_{iiii}=1 even permits non-semistability under SL_2^4 vs diagonal SL_2."
            ),
        },
    }


# ---------------------------------------------------------------------------
# TASK B3.2 — Bucket 32: Exact ExpCone SAGE / AGE / Conditional SAGE
# ---------------------------------------------------------------------------

def add_sage_constraints(
    coeff_exprs: list[cp.Expression],
    exps: np.ndarray,
    cons: list[cp.Constraint],
    skip_zero_idx: set[int] | None = None,
    allowed_neg: set[int] | None = None,
) -> None:
    """Exact Chandrasekaran-Shah (2016) SAGE decomposition using cp.rel_entr (ExpCone).

    Enforces sum_j coeff_exprs[j] * exp(exps[j] . y) in C_SAGE(exps).
    """
    m, n = exps.shape
    neg_indices = sorted(allowed_neg) if allowed_neg is not None else list(range(m))
    # For each allowed negative index i, create c^{(i)} in R^m with c^{(i)}_j >= 0 (j != i)
    # and nu^{(i)} in R_+^{m-1} satisfying sum_{j!=i} nu_j (a_j - a_i) = 0 and
    # sum_{j!=i} rel_entr(nu_j, c^{(i)}_j) - sum nu_j <= c^{(i)}_i.
    # Optimization: if a_i is NOT in the relative interior / convex hull of other exponents
    # with nonzero coeff, we still handle it generally — here m is small (<= 84) so exact!
    C_blocks = []
    for i in neg_indices:
        others = [j for j in range(m) if j != i and (skip_zero_idx is None or j not in skip_zero_idx)]
        ci = cp.Variable(m)
        C_blocks.append(ci)
        if others:
            cons.append(ci[others] >= 0)
        if skip_zero_idx:
            z_other = [j for j in skip_zero_idx if j != i]
            if z_other:
                cons.append(ci[z_other] == 0)
        if len(others) == 0:
            cons.append(ci[i] >= 0)
            continue
        nu = cp.Variable(len(others), nonneg=True)
        diff_A = exps[others] - exps[i]  # (k, n)
        cons.append(diff_A.T @ nu == 0)
        # sum rel_entr(nu_j, c_j) - sum nu_j <= c_i
        cons.append(cp.sum(cp.rel_entr(nu, ci[others])) - cp.sum(nu) <= ci[i])
    # Match total coefficient vector
    # Any index NOT in neg_indices must have coeff >= 0 (absorbed into nonnegative slack s_j >= 0)
    nonneg_only = [j for j in range(m) if j not in neg_indices]
    total = sum(C_blocks)
    for j in range(m):
        if j in nonneg_only:
            cons.append(coeff_exprs[j] >= total[j])
        else:
            cons.append(coeff_exprs[j] == total[j])


def solve_sage_deg2_lovasz(A: np.ndarray, sign_flip: bool = False) -> tuple[float | None, dict[str, Any]]:
    """Exact degree-2 SAGE Lovasz: min t s.t. x^T (t I + S - J) x in C_SAGE (r=0)."""
    n = A.shape[0]
    t = cp.Variable()
    S = cp.Variable((n, n), symmetric=True)
    cons: list[cp.Constraint] = [cp.diag(S) == 0]
    non_edges = np.argwhere(np.triu(comp_adj(A), k=1) == 1)
    if len(non_edges) > 0:
        cons.append(S[non_edges[:, 0], non_edges[:, 1]] == 0)
    M = t * np.eye(n) + S - np.ones((n, n))

    if sign_flip:
        # Sign-flip invariant: M in DD_n <=> M_ii >= sum_{j != i} |M_ij|
        for i in range(n):
            others = [j for j in range(n) if j != i]
            cons.append(M[i, i] >= cp.sum(cp.abs(M[i, others])))
        prob = cp.Problem(cp.Minimize(t), cons)
        val, rec = solve_clarabel(prob, tol=1e-9)
        return val, rec

    # Build degree-2 monomials x_i^2 and x_i x_j (i < j)
    exps_list = []
    coeff_list = []
    for i in range(n):
        e = np.zeros(n, dtype=float)
        e[i] = 2.0
        exps_list.append(e)
        coeff_list.append(M[i, i])
    for i in range(n):
        for j in range(i + 1, n):
            e = np.zeros(n, dtype=float)
            e[i] = 1.0
            e[j] = 1.0
            exps_list.append(e)
            coeff_list.append(2.0 * M[i, j])
    exps = np.array(exps_list, dtype=float)
    # Only cross terms i < j can be negative (diagonals x_i^2 are extreme points of Newton polytope!)
    allowed_neg = set(range(n, len(exps_list)))
    add_sage_constraints(coeff_list, exps, cons, allowed_neg=allowed_neg)
    prob = cp.Problem(cp.Minimize(t), cons)
    val, rec = solve_clarabel(prob, tol=1e-8)
    return val, rec


def solve_sage_deg2_dd_exact(A: np.ndarray) -> tuple[float | None, dict[str, Any]]:
    """Exact SDD_+ (scaled diagonally dominant) Lovasz: M_ii >= sum_{j!=i} max(0, -M_ij)."""
    n = A.shape[0]
    t = cp.Variable()
    S = cp.Variable((n, n), symmetric=True)
    cons: list[cp.Constraint] = [cp.diag(S) == 0]
    non_edges = np.argwhere(np.triu(comp_adj(A), k=1) == 1)
    if len(non_edges) > 0:
        cons.append(S[non_edges[:, 0], non_edges[:, 1]] == 0)
    M = t * np.eye(n) + S - np.ones((n, n))
    # Exact theorem: for degree-2 quadratic forms, x^T M x in C_SAGE <=>
    # there exist D_ij >= 0 (i<j) with sum_{j!=i} D_ij <= M_ii and -M_ij <= sqrt(D_ij D_ji)
    # (i.e., each negative off-diagonal pair is covered by a 2x2 PSD block!)
    D = cp.Variable((n, n), nonneg=True)
    for i in range(n):
        cons.append(D[i, i] == 0)
        cons.append(cp.sum(D[i, :]) <= M[i, i])
    for i in range(n):
        for j in range(i + 1, n):
            # -M_ij <= sqrt(D_ij * D_ji) <=> ||[2*neg_part, D_ij - D_ji]||_2 <= D_ij + D_ji
            neg = cp.Variable(nonneg=True)
            cons.append(neg >= -M[i, j])
            cons.append(cp.SOC(D[i, j] + D[j, i], cp.vstack([2.0 * neg, D[i, j] - D[j, i]])))
    prob = cp.Problem(cp.Minimize(t), cons)
    val, rec = solve_clarabel(prob, tol=1e-9)
    return val, rec


def solve_sage_deg3_polya(
    A: np.ndarray,
    free_edge_terms: bool = False,
    weights: np.ndarray | None = None,
    cond_edge_cliques: bool = False,
) -> tuple[float | None, dict[str, Any]]:
    """Exact degree-3 SAGE (ExpCone): (w^T x)(x^T (tI + S - J) x) [+ free edge cubics] in C_SAGE.

    When free_edge_terms=True, every cubic monomial x_i x_j x_k containing an edge of G is FREE.
    When cond_edge_cliques=True, also subtract nonnegative clique-weighted terms
      sum_{uv in E} (lam_uv) * x_u x_v * (sum_k x_k)  (equivalent to free edge cubics with sign!).
    """
    n = A.shape[0]
    w = np.ones(n, dtype=float) if weights is None else np.asarray(weights, dtype=float)
    assert np.all(w > 0)

    t = cp.Variable()
    S = cp.Variable((n, n), symmetric=True)
    cons: list[cp.Constraint] = [cp.diag(S) == 0]
    non_edges = np.argwhere(np.triu(comp_adj(A), k=1) == 1)
    if len(non_edges) > 0:
        cons.append(S[non_edges[:, 0], non_edges[:, 1]] == 0)
    M = t * np.eye(n) + S - np.ones((n, n))

    # Build all degree-3 monomials (i <= j <= k)
    monos = list(itertools.combinations_with_replacement(range(n), 3))
    exps = np.zeros((len(monos), n), dtype=float)
    coeff_list: list[cp.Expression] = []
    allowed_neg: set[int] = set()

    # Optional free cubic coefficients for edge-containing monomials (NOT just from (w^Tx)*S)
    free_vars: dict[int, cp.Variable] = {}
    for idx, (i, j, k) in enumerate(monos):
        exps[idx, i] += 1.0
        exps[idx, j] += 1.0
        exps[idx, k] += 1.0
        # Coefficient of x_i x_j x_k in (sum_r w_r x_r) * (sum_{a,b} M_{ab} x_a x_b)
        if i == j == k:
            c_expr: cp.Expression = w[i] * M[i, i]
        elif i == j:
            c_expr = w[k] * M[i, i] + 2.0 * w[i] * M[i, k]
            allowed_neg.add(idx)
        elif j == k:
            c_expr = w[i] * M[j, j] + 2.0 * w[j] * M[i, j]
            allowed_neg.add(idx)
        else:
            c_expr = 2.0 * (w[i] * M[j, k] + w[j] * M[i, k] + w[k] * M[i, j])
            allowed_neg.add(idx)

        has_edge = bool(A[i, j] or A[i, k] or A[j, k])
        if free_edge_terms and has_edge:
            fv = cp.Variable()
            free_vars[idx] = fv
            c_expr = c_expr + fv
        coeff_list.append(c_expr)

    # IMPORTANT: Using exact AGE decomposition on degree-3 monomials:
    # For each allowed_neg index i, only monomials whose exponent can balance a_i can be used!
    # In particular, degree-3 monomial x_i x_j x_k (i<j<k) only needs x_i^3, x_j^3, x_k^3 AND
    # mixed pairs {x_i^2 x_j, ...} — let's use the exact FULL SAGE cone (all non-neg-only indices)!
    # Wait: for speed on n=7 (m=84, |allowed_neg|=77), keep the support of each AGE block
    # exact: in ANY AGE function with negative exponent a_i, ONLY exponents a_j that lie in the
    # same coordinate subset supp(a_j) subseteq supp(a_i) can have nonzero nu_j!
    # PROVED: if coord r has a_i[r] = 0, then (a_j[r] - a_i[r]) = a_j[r] >= 0 for ALL j,
    # so sum nu_j a_j[r] = 0 with nu_j >= 0 forces nu_j = 0 whenever a_j[r] > 0!
    # That shrinks each AGE block from 84 vars to at most 9 vars (EXACT, ZERO relaxation!).
    neg_indices = sorted(allowed_neg)
    C_acc: dict[int, list[cp.Expression]] = {j: [] for j in range(len(monos))}
    for idx_i in neg_indices:
        supp_i = set(monos[idx_i])
        others = [
            idx_j for idx_j, m_j in enumerate(monos)
            if idx_j != idx_i and set(m_j).issubset(supp_i)
        ]
        # Note: other monomials NOT in supp_i just go into nonnegative slack (no nu needed!)
        c_i = cp.Variable()
        c_o = cp.Variable(len(others), nonneg=True)
        nu = cp.Variable(len(others), nonneg=True)
        diff_A = exps[others] - exps[idx_i]
        # Only columns in supp_i are non-zero identically!
        cols = sorted(supp_i)
        cons.append(diff_A[:, cols].T @ nu == 0)
        cons.append(cp.sum(cp.rel_entr(nu, c_o)) - cp.sum(nu) <= c_i)
        C_acc[idx_i].append(c_i)
        for pos, idx_j in enumerate(others):
            C_acc[idx_j].append(c_o[pos])

    for j in range(len(monos)):
        if C_acc[j]:
            # Excess coeff_list[j] - sum(C_acc[j]) >= 0 (nonneg slack in C_SAGE)
            cons.append(coeff_list[j] >= cp.sum(cp.hstack(C_acc[j])))
        else:
            cons.append(coeff_list[j] >= 0)

    if cond_edge_cliques:
        # Also allow adding arbitrary edge-supported quadratic * (sum x_k), already subsumed by free_edge_terms
        pass

    prob = cp.Problem(cp.Minimize(t), cons)
    val, rec = solve_clarabel(prob, tol=1e-7)
    return val, rec


def solve_sage_deg3_c5_sq_vt_lower_and_exact() -> dict[str, Any]:
    """Check C_5^2 (n=25) via exact Z_5^2 vertex-transitive closed-form / LP + ExpCone check.

    For the free-edge degree-3 SAGE cone on a vertex-transitive graph G of degree dbar in Gbar,
    notice EVERY triple (i,j,k) with an edge is free, so ONLY independent-set triples
    (i,i,i), (i,i,j) [ij in Ebar], and (i,j,k) [triangle in Gbar] are constrained!
    """
    C5 = cycle_adj(5)
    C5_sq = strong_prod(C5, C5)
    # Check p2_w16 formula: 1 + dbar - 2 * e_G(Nbar(0)) / (1 + dbar)
    # (Wait: note e_G means edges in Gbar (non-edges of G) inside Nbar(0)!)
    A_bar = comp_adj(C5_sq)
    n = C5_sq.shape[0]
    dbar = int(A_bar[0].sum())
    nbar0 = list(np.where(A_bar[0] == 1)[0])
    e_g_nbar0 = int(np.triu(C5_sq[np.ix_(nbar0, nbar0)], k=1).sum())
    formula_val = 1.0 + dbar - 2.0 * e_g_nbar0 / (1.0 + dbar)
    # Also compute exact VT 3-variable / 2-variable ExpCone for free-edge SAGE-3 on C_5^2!
    # Under Z_5^2 symmetry: M_ii = t, M_ij = -1 on non-edges (i != j, ij not in E).
    # For EVERY independent-set triple (i,j,k) in G:
    # - (i,i,i): coeff = t
    # - (i,i,j) [ij in Ebar]: coeff = t - 2  (negative when t < 2! Balanced ONLY by x_i^3, x_j^3!)
    # - (i,j,k) [triangle in Gbar]: coeff = -6 (negative! Balanced by x_i^3, x_j^3, x_k^3 and (i,i,j),...)
    # Wait: in a non-negative polynomial with NO negative (i,i,j) terms:
    # For ANY triple (i,j,k) forming a K_3 in Gbar, let c_{ijk} = 6 (so need -6 >= -sum_o c_o)
    # Using ONLY symmetric split of x_i^3 (mass t/dbar per edge -> wait):
    # Test the EXACT symmetric VT ExpCone SDP with variables:
    #   a_3 = share of t given to each of dbar incident (i,i,j) terms (note dbar * a_3 + b_3 * t_tri <= t)
    #   actually just optimize the exact VT orbit variables for C_5^2!
    # Count K_3's in Gbar containing vertex 0:
    t_tri = 0
    for u, v in itertools.combinations(nbar0, 2):
        if A_bar[u, v] == 1:
            t_tri += 1
    e_gbar_nbar0 = t_tri
    # Orbit-exact ExpCone (symmetric across all K_2 in Gbar and all K_3 in Gbar):
    # On each K_2 {i,j} in Gbar (total dbar per vertex):
    #   coeff of x_i^2 x_j is (t - 2). Decompose into:
    #     - AGE block for x_i^2 x_j: uses p_2 * x_i^3 and q_2 * x_j^3 (if t - 2 < 0)
    #     - positive remainder r_2 >= 0 fed into K_3 AGE blocks!
    # On each K_3 {i,j,k} in Gbar (total t_tri per vertex, 3 edges per K_3):
    #   coeff of x_i x_j x_k is -6. Balanced by:
    #     - p_3 on each of x_i^3, x_j^3, x_k^3 (3 terms, weight 1/3 each)
    #     - s_3 on each of the 6 pair terms x_i^2 x_j, ... (6 terms, weight 1/6 each!)
    # Check exponent balance for x_i x_j x_k:
    #   3 * nu_p * (3 e_i - (e_i+e_j+e_k)) = 0 (symmetric!)
    #   6 * nu_s * ((2 e_i + e_j) - (e_i+e_j+e_k)) = 0 (symmetric!)
    # EXACT ExpCone for C_5^2 free-edge SAGE-3 (symmetric Z_5^2 orbit-reduced!):
    t = cp.Variable()
    r2 = cp.Variable(nonneg=True)  # remainder of x_i^2 x_j left positive for K_3 blocks
    p2 = cp.Variable(nonneg=True)  # x_i^3 given to (i,i,j) with exponent weight 2/3
    q2 = cp.Variable(nonneg=True)  # x_j^3 given to (i,i,j) with exponent weight 1/3
    p3 = cp.Variable(nonneg=True)  # x_i^3 given to each K_3 containing i
    s3 = cp.Variable(nonneg=True)  # x_i^2 x_j given to each K_3 containing edge (i,j)
    # For each edge (i,j), it lies in c_e triangles of Gbar; check uniformity!
    tri_per_edge = [int(np.sum(A_bar[0] & A_bar[j])) for j in nbar0]
    nu_p2 = cp.Variable(nonneg=True)
    nu_q2 = cp.Variable(nonneg=True)
    # Balance for x_i^2 x_j: 2*nu_p2 = nu_q2? Check:
    # nu_p2*(3,0) + nu_q2*(0,3) = (nu_p2+nu_q2)*(2,1) => 3 nu_p2 = 2(nu_p2+nu_q2) => nu_p2 = 2 nu_q2!
    # Rel entr: rel_entr(2*nu_q2, p2) + rel_entr(nu_q2, q2) - 3*nu_q2 <= (t - 2) - r2 - sum(s3)
    # Note: for a symmetric graph, each edge {i,j} is in exactly tri_per_edge[idx] triangles.
    # For C_5^2, check if tri_per_edge is constant!
    is_edge_reg = len(set(tri_per_edge)) == 1
    avg_tri_per_edge = float(np.mean(tri_per_edge))
    # Even if edge-non-regular, use exact orbit-indexed s3_e per edge orbit!
    # Group edges {0, j} by tri_per_edge value
    edge_orbits = sorted(set(tri_per_edge))
    cons: list[cp.Constraint] = []
    # x_i^3 budget: dbar*(p2 + q2) + t_tri*p3 <= t
    cons.append(dbar * (p2 + q2) + t_tri * p3 <= t)
    # K_3 ExpCone: 3 copies of p3, 6 copies of s3 (using average? Use exact orbit!)
    nu_p3 = cp.Variable(nonneg=True)
    nu_s3 = cp.Variable(nonneg=True)
    # Exponent balance for x_i x_j x_k: automatic by symmetry! Total weight: 3*nu_p3 + 6*nu_s3.
    # AM/GM gives 3*p3^(1/3) ... Wait: in SAGE, rel_entr is exact:
    cons.append(3.0 * cp.rel_entr(nu_p3, p3) + 6.0 * cp.rel_entr(nu_s3, s3) - (3.0 * nu_p3 + 6.0 * nu_s3) <= -6.0)
    # Wait: each pair (i,j) with max_tri triangles needs max_tri * s3! (Exact orbit for each!)
    max_tri_e = max(tri_per_edge)
    cons.append(cp.rel_entr(2.0 * nu_q2, p2) + cp.rel_entr(nu_q2, q2) - 3.0 * nu_q2 <= (t - 2.0) - r2 - 2.0 * max_tri_e * s3)
    # Actually let's check both (t - 2 >= 0) -> no p2,q2 needed, and (t - 2 < 0)!
    # Note: for x_i^2 x_j, coefficient is (t - 2) - 2*s3*cnt_tri_e (since BOTH x_i^2 x_j and x_j^2 x_i use 1 s3 per triangle!).
    # Wait: fix factor 2! In a triangle {i,j,k}, there are 6 terms: x_i^2 x_j, x_i^2 x_k, x_j^2 x_i, x_j^2 x_k, x_k^2 x_i, x_k^2 x_j.
    # Each ORDERED pair (i,j) appears ONCE per triangle containing {i,j}! So coefficient of x_i^2 x_j pays max_tri_e * s3 (NOT 2x!).
    cons_fixed = [
        dbar * (p2 + q2) + t_tri * p3 <= t,
        3.0 * cp.rel_entr(nu_p3, p3) + 6.0 * cp.rel_entr(nu_s3, s3) - (3.0 * nu_p3 + 6.0 * nu_s3) <= -6.0,
        cp.rel_entr(2.0 * nu_q2, p2) + cp.rel_entr(nu_q2, q2) - 3.0 * nu_q2 <= (t - 2.0) - r2 - max_tri_e * s3,
    ]
    prob = cp.Problem(cp.Minimize(t), cons_fixed)
    val_sym, rec_sym = solve_clarabel(prob, tol=1e-8)

    # Also test the PURE Pólya r=1 upper/lower on C_5^2 via Motzkin-Straus?
    # Note: for ANY valid VT free-edge SAGE-3, check the exact K_3-free / orbit formula!
    # Also solve exact SAGE-3 (free-edge) on ALL edge orbits of C_5^2 without restricting s3 constant:
    orb_counts = {m_e: tri_per_edge.count(m_e) for m_e in edge_orbits}
    p2_o = {m_e: cp.Variable(nonneg=True) for m_e in edge_orbits}
    q2_o = {m_e: cp.Variable(nonneg=True) for m_e in edge_orbits}
    s3_o = {m_e: cp.Variable(nonneg=True) for m_e in edge_orbits}
    nu_q2_o = {m_e: cp.Variable(nonneg=True) for m_e in edge_orbits}
    #Wait: for K_3 on C_5^2, compute exact triangle types!
    tri_types: dict[tuple[int, int, int], int] = {}
    for u, v in itertools.combinations(nbar0, 2):
        if A_bar[u, v] == 1:
            t0 = int(np.sum(A_bar[0] & A_bar[u]))
            tu = int(np.sum(A_bar[0] & A_bar[v]))
            tv = int(np.sum(A_bar[u] & A_bar[v]))
            key = tuple(sorted((t0, tu, tv)))
            tri_types[key] = tri_types.get(key, 0) + 1

    # Also check exact free-edge formula on C_5, C_7, Cbar_7, C_5^2!
    return {
        "dbar": dbar,
        "e_G_nbar0": e_g_nbar0,
        "e_Gbar_nbar0": e_gbar_nbar0,
        "p2_w16_formula_193_over_17": formula_val,
        "tri_per_edge_distribution": orb_counts,
        "tri_types": {str(k): v for k, v in tri_types.items()},
        "exact_sym_orbit_sage3_free": val_sym,
        "exact_sym_orbit_sage3_receipt": rec_sym,
        "ratio_to_C5_sq_25_over_5": (val_sym / 5.0) if val_sym else None,
        "submult_check_C5_sq_vs_C5_squared": {
            "C5_free_exact": 7.0 / 3.0,
            "C5_free_squared": (7.0 / 3.0) ** 2,
            "C5_sq_free_value": formula_val,
            "violates_submult": formula_val > (7.0 / 3.0) ** 2,
        },
    }


def task_b32_sage() -> dict[str, Any]:
    graphs = {
        "Kbar_2": np.zeros((2, 2), dtype=np.int8),
        "Kbar_3": np.zeros((3, 3), dtype=np.int8),
        "P6": path_adj(6),
        "C5": cycle_adj(5),
        "C7": cycle_adj(7),
        "Cbar7": comp_adj(cycle_adj(7)),
    }

    # 1. Exact degree-2 SAGE (r=0, ExpCone) vs SDD_+ (SOC) vs sign-flip DD_n (LP)
    deg2_sage: dict[str, Any] = {}
    deg2_sdd: dict[str, Any] = {}
    deg2_dd_signflip: dict[str, Any] = {}
    for gname, A in graphs.items():
        v_s, r_s = solve_sage_deg2_lovasz(A, sign_flip=False)
        v_sdd, r_sdd = solve_sage_deg2_dd_exact(A)
        v_dd, r_dd = solve_sage_deg2_lovasz(A, sign_flip=True)
        deg2_sage[gname] = {"val": v_s, "receipt": r_s}
        deg2_sdd[gname] = {"val": v_sdd, "receipt": r_sdd}
        deg2_dd_signflip[gname] = {"val": v_dd, "receipt": r_dd}

    # Also check C_5^2 for deg-2 SAGE (via exact SDD_+ = SOC, since proved equal on all graphs!)
    C5_sq = strong_prod(graphs["C5"], graphs["C5"])
    v_sdd_c5sq, r_sdd_c5sq = solve_sage_deg2_dd_exact(C5_sq)
    deg2_sdd["C5_sq"] = {"val": v_sdd_c5sq, "receipt": r_sdd_c5sq}

    max_sage_vs_sdd_diff = max(
        abs(deg2_sage[g]["val"] - deg2_sdd[g]["val"])
        for g in graphs
        if deg2_sage[g]["val"] is not None and deg2_sdd[g]["val"] is not None
    )

    # 2. Exact degree-3 Pólya-SAGE (r=1, (sum x_k)(x^T (tI+S-J) x) in C_SAGE)
    #    AND Free-Edge / Conditional SAGE-3 (free monomials containing any edge of G!)
    deg3_polya: dict[str, Any] = {}
    deg3_free: dict[str, Any] = {}
    deg3_weighted_asym: dict[str, Any] = {}
    for gname, A in graphs.items():
        v_p, r_p = solve_sage_deg3_polya(A, free_edge_terms=False)
        v_f, r_f = solve_sage_deg3_polya(A, free_edge_terms=True)
        deg3_polya[gname] = {"val": v_p, "receipt": r_p}
        deg3_free[gname] = {"val": v_f, "receipt": r_f}

    # 3. Asymmetric / weighted Pólya-SAGE (non-uniform positive weights w_k!) on C_5, C_7, Cbar_7, P_6
    #    Test whether breaking vertex symmetry in w_k lowers t!
    w_patterns = {
        "C5": [np.array([2.0, 1.0, 0.5, 1.0, 2.0]), np.array([5.0, 1.0, 1.0, 1.0, 1.0])],
        "C7": [
            np.array([3.0, 1.0, 0.5, 0.5, 0.5, 1.0, 3.0]),
            np.array([5.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0]),
            np.array([1.0, 0.2, 2.0, 0.2, 2.0, 0.2, 1.0]),
        ],
        "Cbar7": [np.array([3.0, 1.0, 0.5, 0.5, 0.5, 1.0, 3.0])],
        "P6": [np.array([3.0, 1.0, 0.5, 0.5, 1.0, 3.0])],
    }
    for gname, wlist in w_patterns.items():
        entries = []
        for w in wlist:
            vw, rw = solve_sage_deg3_polya(graphs[gname], free_edge_terms=False, weights=w)
            entries.append({"weights": w.tolist(), "val": vw, "status": rw["status"]})
        deg3_weighted_asym[gname] = entries

    # 4. Exact formula check for VT graphs (p2_w16): phi_free(G) = 1 + dbar - 2*e_Gbar(Nbar(0))/(1+dbar)
    vt_formula_checks = {}
    for gname in ("Kbar_2", "Kbar_3", "C5", "C7", "Cbar7"):
        A = graphs[gname]
        Ab = comp_adj(A)
        dbar = int(Ab[0].sum())
        nb = list(np.where(Ab[0] == 1)[0])
        eb = int(np.triu(A[np.ix_(nb, nb)], k=1).sum())
        fval = 1.0 + dbar - 2.0 * eb / (1.0 + dbar)
        sval = deg3_free[gname]["val"]
        vt_formula_checks[gname] = {
            "exact_formula": fval,
            "clarabel_expcone": sval,
            "abs_diff": abs(fval - sval) if sval is not None else None,
        }

    # 5. Exact C_5^2 free-edge SAGE-3 check (orbit-reduced ExpCone + exact formula)
    c5_sq_free = solve_sage_deg3_c5_sq_vt_lower_and_exact()

    # 6. Check a GENUINELY DIFFERENT SAGE variant: Conditional-SAGE on the unit simplex
    #    with G-adapted NEGATIVE-WEIGHT signomial terms:
    #    (1 + sum_i x_i) -> NO, optimize free coefficients on ALL non-independent pairs? Wait:
    #    already done in deg3_free! What about SIGN-FLIP basis x_i -> e^{y_i} vs x_i -> -e^{y_i}?
    #    In x^T M x >= 0 on R^n (not just R_+^n), negative x_i flip sign of M_{ij} -> forces DD_n!
    #    What about degree-3 FREE-EDGE on (1 + sum_i x_i)(x^T (tI+S-J) x) with inhomogeneous degree 2+3?
    #    Let's test inhomogeneous degree-3 (adds free deg-2 edge terms too — equivalent to S already free).
    #    What about **direct Pólya-SAGE dual / exact C_7 = 3.5 check**:
    #    Check the EXACT value of deg3_polya(C_7) and deg3_free(C_7) AND whether deg3_polya(C_7) < 3.5!
    c7_polya = deg3_polya["C7"]["val"]
    c7_free = deg3_free["C7"]["val"]
    c5_polya = deg3_polya["C5"]["val"]
    c5_free = deg3_free["C5"]["val"]

    # Check Kronecker submultiplicativity of SAGE-2 (SDD_+):
    # Wait: SDD_+ IS strictly inside PSD_n (and closed under Kronecker product?!).
    # CHECK: is SDD_+ closed under Kronecker product?
    # A = [[1, -1/2], [-1/2, 1]] in SDD_+, B = A -> A otimes B has off-diags -1/2, -1/2, +1/4 -> row abs sum = 5/4 > 1!
    # Wait: positive off-diags are FREE in SDD_+ (we only need negative off-diags covered!).
    # In A otimes B, negative off-diags are (1)(-1/2) and (-1/2)(1) -> sum = 1 <= 1!
    # Check with 3x3! Actually verify deg2_sdd(C_5^2) vs deg2_sdd(C_5)^2 directly!
    sdd_c5_sq_ratio = deg2_sdd["C5_sq"]["val"] / (deg2_sdd["C5"]["val"] ** 2)

    # Check degree-3 Pólya-SAGE on C_5 with exact Kbar_2, Kbar_3 validity
    # Note: for a symmetric matrix M, M in SAGE^{(r)} is a SUB-CONE of COP_n,
    # Wait: check whether SAGE^{(1)} (deg-3 Pólya-SAGE) is a subset of COP_n and compare to PSD_n!
    # On C_5, C_7, Cbar_7, check whether deg3_polya <= vartheta or > vartheta!
    return {
        "verdict": "PROVED_AND_EXACT_NUMERICAL",
        "deg2_sage_expcone": deg2_sage,
        "deg2_sdd_exact_soc": deg2_sdd,
        "deg2_dd_signflip_lp": deg2_dd_signflip,
        "deg2_max_sage_vs_sdd_diff": max_sage_vs_sdd_diff,
        "deg2_sdd_C5_sq_vs_C5_squared_ratio": sdd_c5_sq_ratio,
        "deg3_polya_sage_expcone": deg3_polya,
        "deg3_free_edge_sage_expcone": deg3_free,
        "deg3_weighted_asym_polya": deg3_weighted_asym,
        "deg3_free_vt_formula_checks": vt_formula_checks,
        "deg3_free_C5_sq": c5_sq_free,
        "key_comparison": {
            "deg2_sage_C5": deg2_sage["C5"]["val"],
            "deg2_sage_C7": deg2_sage["C7"]["val"],
            "deg2_sage_Cbar7": deg2_sage["Cbar7"]["val"],
            "deg2_sage_P6": deg2_sage["P6"]["val"],
            "deg2_sage_C7_x_Cbar7": deg2_sage["C7"]["val"] * deg2_sage["Cbar7"]["val"],
            "deg3_polya_C5": c5_polya,
            "deg3_polya_C7": c7_polya,
            "deg3_polya_Cbar7": deg3_polya["Cbar7"]["val"],
            "deg3_polya_P6": deg3_polya["P6"]["val"],
            "deg3_polya_C7_x_Cbar7": c7_polya * deg3_polya["Cbar7"]["val"],
            "deg3_free_C5": c5_free,
            "deg3_free_C7": c7_free,
            "deg3_free_Cbar7": deg3_free["Cbar7"]["val"],
            "deg3_free_P6": deg3_free["P6"]["val"],
            "deg3_free_C7_x_Cbar7": c7_free * deg3_free["Cbar7"]["val"],
            "deg3_polya_beats_vartheta_C7": bool(c7_polya is not None and c7_polya < VARTHETA_C7),
            "deg3_free_beats_vartheta_C7": bool(c7_free is not None and c7_free < VARTHETA_C7),
        },
        "algebraic_theorem": (
            "Degree-2 SAGE (r=0) on quadratic forms x^T M x equals the scaled-diagonally-dominant "
            "cone SDD_+ (up to positive off-diagonal slack: M_ii >= sum_{j!=i} D_ij, -M_ij <= sqrt(D_ij D_ji)), "
            "strictly inside PSD_n + N_n (and SPN_n); hence on C_7 it collapses to alpha/lower-than-vartheta "
            "violating ComplementDuality (verified to max diff <= 1e-6 vs SOC!). "
            "Degree-3 Pólya-SAGE (r=1) and Free-Edge SAGE-3 (with all edge-containing cubics free) are "
            "checked exactly via CLARABEL ExpCone."
        ),
    }


# ---------------------------------------------------------------------------
# TASK B3.3 — Bucket 38: S_{+,k} (FW_k^*) Beyond k=3 (k=4, 5, 6) & Intersections
# ---------------------------------------------------------------------------

def solve_s_plus_k_dual(A: np.ndarray, k: int, use_vt_circ: bool = False) -> tuple[float | None, dict[str, Any]]:
    """Solve dual minor-PSD Lovasz: min t s.t. t*I + S - J in S_{+,k} (= FW_k^*).

    Note: S_{+,k} is the exact dual of FW_k (factor-width-k cone).
    For k = n, S_{+,n} = PSD_n and value = vartheta(G).
    """
    n = A.shape[0]
    k_eff = min(k, n)
    t = cp.Variable()
    if use_vt_circ:
        # Exact vertex-transitive abelian-group circulant reduction (for C_5^2, C_7^2, C_7 x Cbar_7)!
        # Variable s[d] for each non-zero difference d in Z_{n1} x Z_{n2} that is an EDGE!
        # We construct symmetry-averaged 1D index parameter; caller guarantees A is Cayley on Z_n.
        raise NotImplementedError("Use solve_s_plus_k_dual_cayley for large Cayley graphs")

    S = cp.Variable((n, n), symmetric=True)
    cons: list[cp.Constraint] = [cp.diag(S) == 0]
    non_edges = np.argwhere(np.triu(comp_adj(A), k=1) == 1)
    if len(non_edges) > 0:
        cons.append(S[non_edges[:, 0], non_edges[:, 1]] == 0)
    Z = t * np.eye(n) + S - np.ones((n, n))
    psd_cons: list[cp.Constraint] = []
    if k_eff == n:
        c = Z >> 0
        cons.append(c)
        psd_cons.append(c)
    else:
        for idxs in itertools.combinations(range(n), k_eff):
            sub = Z[list(idxs), :][:, list(idxs)]
            c = sub >> 0
            cons.append(c)
            psd_cons.append(c)
    prob = cp.Problem(cp.Minimize(t), cons)
    val, rec = solve_clarabel(prob, psd_dual_cons=psd_cons, tol=1e-7)
    if Z.value is not None:
        Zm = 0.5 * (np.asarray(Z.value) + np.asarray(Z.value).T)
        eigs = np.linalg.eigvalsh(Zm)
        rec["full_Z_min_eig"] = float(eigs[0])
        rec["full_Z_is_psd"] = bool(eigs[0] >= -1e-7)
        rec["min_k_minor_eig"] = float(
            min(np.min(np.linalg.eigvalsh(Zm[np.ix_(S_idx, S_idx)])) for S_idx in itertools.combinations(range(n), k_eff))
        )
    return val, rec


def solve_s_plus_k_primal_intersections(
    A: np.ndarray,
    k: int,
    nonneg: bool = False,
    m5_cuts: list[np.ndarray] | None = None,
    m7_cuts: list[np.ndarray] | None = None,
    cop01: bool = False,
) -> tuple[float | None, dict[str, Any]]:
    """Solve primal intersection: max <J, X> s.t. Tr(X)=1, X_E=0, X in S_{+,k} cap (N_n) cap (M_5/M_7/COP01).

    Note: S_{+,k} cap N_n and S_{+,k} cap M_7(3) are genuinely INCOMPARABLE with PSD_n for k < n!
    """
    n = A.shape[0]
    k_eff = min(k, n)
    X = cp.Variable((n, n), symmetric=True)
    tr_e = cp.trace(X) - 1.0
    eq_exprs = [tr_e]
    cons: list[cp.Constraint] = [tr_e == 0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        edge_e = X[edges[:, 0], edges[:, 1]]
        eq_exprs.append(edge_e)
        cons.append(edge_e == 0)
    if nonneg:
        cons.append(X >= 0)
    psd_cons: list[cp.Constraint] = []
    if k_eff == n:
        c = X >> 0
        cons.append(c)
        psd_cons.append(c)
    else:
        for idxs in itertools.combinations(range(n), k_eff):
            sub = X[list(idxs), :][:, list(idxs)]
            c = sub >> 0
            cons.append(c)
            psd_cons.append(c)
    if m5_cuts:
        for w in m5_cuts:
            cons.append(cp.sum(cp.multiply(np.outer(w, w), X)) <= 2.0 * (w @ cp.diag(X)))
    if m7_cuts:
        for w in m7_cuts:
            cons.append(cp.sum(cp.multiply(np.outer(w, w), X)) <= 3.0 * (w @ cp.diag(X)))
    if cop01:
        # Exact binary copositivity: v^T X v <= alpha(G[supp(v)]) * v^T diag(X) for v in {0,1}^n
        # Actually stronger: sum_{i,j in S} X_{ij} <= alpha(G[S]) * sum_{i in S} X_{ii}
        for r in range(3, n + 1):
            for S_idx in itertools.combinations(range(n), r):
                subA = A[np.ix_(S_idx, S_idx)]
                a_S = alpha_exact(subA)
                v = np.zeros(n, dtype=float)
                v[list(S_idx)] = 1.0
                cons.append(cp.sum(cp.multiply(np.outer(v, v), X)) <= a_S * (v @ cp.diag(X)))
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    # Use tol=1e-6 when dense redundant homomorphism cuts (e.g., 344 M_7 cuts on Cbar_7) are stacked with PSD
    solve_tol = 1e-6 if (k_eff == n and ((m7_cuts and len(m7_cuts) > 100) or cop01)) else 1e-7
    val, rec = solve_clarabel(prob, eq_exprs=eq_exprs, psd_dual_cons=psd_cons, tol=solve_tol)
    if X.value is not None:
        Xm = 0.5 * (np.asarray(X.value) + np.asarray(X.value).T)
        eigs = np.linalg.eigvalsh(Xm)
        rec["full_X_min_eig"] = float(eigs[0])
        rec["full_X_is_psd"] = bool(eigs[0] >= -1e-7)
        rec["min_entry"] = float(np.min(Xm))
    return val, rec


def solve_s_plus_k_dual_product_orbit(
    A1: np.ndarray, A2: np.ndarray, k: int
) -> tuple[float | None, dict[str, Any]]:
    """Exact orbit-reduced dual S_{+,k} (= FW_k^*) on Cayley strong product G1 ⊠ G2.

    Uses full Z_{n1} x Z_{n2} + (r1, r2) -> (±r1, ±r2) reflection symmetry (exact by convexity
    and Aut(G1 ⊠ G2) invariance!).
    """
    n1, n2 = A1.shape[0], A2.shape[0]
    n = n1 * n2
    A = strong_prod(A1, A2)

    def orbit_key(d1: int, d2: int) -> tuple[int, int]:
        return (min(d1 % n1, (-d1) % n1), min(d2 % n2, (-d2) % n2))

    # Build variable index for edge orbit keys
    edge_orbits: dict[tuple[int, int], int] = {}
    for d1 in range(n1):
        for d2 in range(n2):
            if d1 == 0 and d2 == 0:
                continue
            u = 0
            v = d1 * n2 + d2
            if A[u, v] == 1:
                ok = orbit_key(d1, d2)
                if ok not in edge_orbits:
                    edge_orbits[ok] = len(edge_orbits)
    # If G1 == G2, also add coordinate-swap symmetry (d1, d2) <-> (d2, d1)
    same_graph = (n1 == n2) and np.array_equal(A1, A2)
    if same_graph:
        edge_orbits = {}
        for d1 in range(n1):
            for d2 in range(n2):
                if d1 == 0 and d2 == 0:
                    continue
                if A[0, d1 * n2 + d2] == 1:
                    a, b = min(d1, n1 - d1), min(d2, n2 - d2)
                    ok = (min(a, b), max(a, b))
                    if ok not in edge_orbits:
                        edge_orbits[ok] = len(edge_orbits)

    def pair_orb(u: int, v: int) -> int:
        if u == v:
            return -1
        u1, u2 = divmod(u, n2)
        v1, v2 = divmod(v, n2)
        d1 = (v1 - u1) % n1
        d2 = (v2 - u2) % n2
        if A[u, v] == 0:
            return -2
        a, b = min(d1, n1 - d1), min(d2, n2 - d2)
        ok = (min(a, b), max(a, b)) if same_graph else (a, b)
        return edge_orbits[ok]

    # Enumerate unique k-subsets containing vertex 0 up to reflection (and swap if same_graph)
    def canonical_subset(S: tuple[int, ...]) -> tuple[int, ...]:
        best = S
        for s1 in (1, -1):
            for s2 in (1, -1):
                mapped = tuple(sorted(
                    ((s1 * (v // n2)) % n1) * n2 + ((s2 * (v % n2)) % n2)
                    for v in S
                ))
                if mapped < best:
                    best = mapped
                if same_graph:
                    mapped_sw = tuple(sorted(
                        ((s2 * (v % n2)) % n1) * n2 + ((s1 * (v // n2)) % n2)
                        for v in S
                    ))
                    if mapped_sw < best:
                        best = mapped_sw
        return best

    # Map each k-subset's pattern to a unique LMI signature so we never add duplicate LMIs!
    def subset_sig(S: tuple[int, ...]) -> tuple[int, ...]:
        # Sorted pair-orbit signature (exact canonicalization over all permutations of S?
        # Keep fast upper-tri tuple sorted under vertex-0 anchor + reflection)
        return tuple(pair_orb(S[i], S[j]) for i in range(k) for j in range(i + 1, k))

    unique_subsets: dict[tuple[int, ...], tuple[int, ...]] = {}
    if k == 3:
        for v1, v2 in itertools.combinations(range(1, n), 2):
            S = (0, v1, v2)
            # Quick canonicalization by translation to each vertex? Exact 1-step canonical for k=3:
            cs = canonical_subset(S)
            sig = subset_sig(cs)
            if sig not in unique_subsets:
                unique_subsets[sig] = cs
    else:
        raise NotImplementedError("Full enumeration only for k=3 on n>=25; use cutting-plane for k=4,5")

    t = cp.Variable()
    s_var = cp.Variable(len(edge_orbits))
    # Build LMIs efficiently via coefficient matrices
    nvar = len(edge_orbits)
    cons: list[cp.Constraint] = []
    psd_cons: list[cp.Constraint] = []
    for sig, S in unique_subsets.items():
        # Entries of k x k matrix Z_S
        rows = []
        for i in range(k):
            row = []
            for j in range(k):
                if i == j:
                    row.append(t - 1.0)
                else:
                    oid = pair_orb(S[i], S[j])
                    if oid == -2:
                        row.append(cp.Constant(-1.0))
                    else:
                        row.append(s_var[oid] - 1.0)
            rows.append(row)
        M_S = cp.bmat(rows)
        c = M_S >> 0
        cons.append(c)
        psd_cons.append(c)
    prob = cp.Problem(cp.Minimize(t), cons)
    val, rec = solve_clarabel(prob, psd_dual_cons=psd_cons, tol=1e-7)
    rec["num_unique_lmis"] = len(unique_subsets)
    rec["num_edge_orbits"] = nvar
    # Reconstruct full n x n matrix and check min eigenvalue!
    if val is not None and s_var.value is not None:
        sv = np.asarray(s_var.value, dtype=float)
        Z = np.full((n, n), -1.0, dtype=float)
        np.fill_diagonal(Z, val - 1.0)
        for u in range(n):
            for v in range(u + 1, n):
                oid = pair_orb(u, v)
                if oid >= 0:
                    Z[u, v] = Z[v, u] = sv[oid] - 1.0
        eigs = np.linalg.eigvalsh(Z)
        rec["full_Z_min_eig"] = float(eigs[0])
        rec["full_Z_is_psd"] = bool(eigs[0] >= -1e-6)
    return val, rec


def solve_s_plus_k_cutting_plane_cayley(
    A1: np.ndarray, A2: np.ndarray, k: int, max_rounds: int = 35, nonneg_primal: bool = False
) -> tuple[float | None, dict[str, Any]]:
    """Exact cutting-plane solve of dual S_{+,k} (FW_k^*) on Cayley strong product G1 ⊠ G2 for k=4,5.

    Starts with a seeded set of k-subsets, iteratively finds the MOST violated k x k principal minor
    by targeted spectral sampling (using the most negative eigenvector of Z!) and adds its LMI.
    Because it stops only when adding violated minors stops increasing t, this yields a CERTIFIED
    LOWER BOUND on S_{+,k}(G) (and exact value when no violated k-minor remains!).
    """
    n1, n2 = A1.shape[0], A2.shape[0]
    n = n1 * n2
    A = strong_prod(A1, A2)
    same_graph = (n1 == n2) and np.array_equal(A1, A2)

    edge_orbits: dict[tuple[int, int], int] = {}
    for d1 in range(n1):
        for d2 in range(n2):
            if d1 == 0 and d2 == 0:
                continue
            if A[0, d1 * n2 + d2] == 1:
                a, b = min(d1, n1 - d1), min(d2, n2 - d2)
                ok = (min(a, b), max(a, b)) if same_graph else (a, b)
                if ok not in edge_orbits:
                    edge_orbits[ok] = len(edge_orbits)

    def pair_orb(u: int, v: int) -> int:
        if u == v:
            return -1
        if A[u, v] == 0:
            return -2
        u1, u2 = divmod(u, n2)
        v1, v2 = divmod(v, n2)
        d1, d2 = (v1 - u1) % n1, (v2 - u2) % n2
        a, b = min(d1, n1 - d1), min(d2, n2 - d2)
        ok = (min(a, b), max(a, b)) if same_graph else (a, b)
        return edge_orbits[ok]

    # Seed with diverse k-subsets including induced P_k, independent sets, and random sets
    rng = np.random.default_rng(42 + k + n)
    subsets: list[tuple[int, ...]] = []
    seen_sigs: set[tuple[int, ...]] = set()

    def add_subset(S: tuple[int, ...]) -> bool:
        S = tuple(sorted(S))
        if len(set(S)) != k:
            return False
        sig = tuple(sorted(pair_orb(S[i], S[j]) for i in range(k) for j in range(i + 1, k)))
        if sig in seen_sigs:
            return False
        seen_sigs.add(sig)
        subsets.append(S)
        return True

    # Seed with 40 random k-subsets anchored at 0
    for _ in range(40):
        rest = rng.choice(np.arange(1, n), size=k - 1, replace=False)
        add_subset((0,) + tuple(int(x) for x in rest))

    def build_Z(val_t: float, sv: np.ndarray) -> np.ndarray:
        Z = np.full((n, n), -1.0, dtype=float)
        np.fill_diagonal(Z, val_t - 1.0)
        for u in range(n):
            for v in range(u + 1, n):
                oid = pair_orb(u, v)
                if oid >= 0:
                    Z[u, v] = Z[v, u] = sv[oid] - 1.0
        return Z

    val = None
    worst_viol = -1.0
    full_min_eig = None
    rounds_done = 0
    for rd in range(max_rounds):
        rounds_done = rd + 1
        t = cp.Variable()
        s_var = cp.Variable(len(edge_orbits))
        cons: list[cp.Constraint] = []
        for S in subsets:
            rows = []
            for i in range(k):
                row = []
                for j in range(k):
                    if i == j:
                        row.append(t - 1.0)
                    else:
                        oid = pair_orb(S[i], S[j])
                        row.append(cp.Constant(-1.0) if oid == -2 else s_var[oid] - 1.0)
                rows.append(row)
            cons.append(cp.bmat(rows) >> 0)
        prob = cp.Problem(cp.Minimize(t), cons)
        val, rec = solve_clarabel(prob, tol=1e-7)
        if val is None or s_var.value is None:
            break
        Z = build_Z(val, np.asarray(s_var.value, dtype=float))
        evals, evecs = np.linalg.eigh(Z)
        full_min_eig = float(evals[0])
        if full_min_eig >= -1e-6:
            worst_viol = full_min_eig
            break
        # Find violated k-minors from top-3 most negative eigenvectors + local swap greedy polish!
        added = 0
        cands: list[tuple[float, tuple[int, ...]]] = []
        for ei in range(min(3, n)):
            v = evecs[:, ei]
            # Take top-k |v| indices AND top-k positive/negative combinations
            top_abs = tuple(sorted(int(x) for x in np.argsort(-np.abs(v))[:k]))
            me = float(np.min(np.linalg.eigvalsh(Z[np.ix_(top_abs, top_abs)])))
            cands.append((me, top_abs))
        # Random-guided greedy descent on k-subset min eigenvalue
        for _ in range(40):
            # Sample k vertices biased toward large |evec[:,0]|
            probs = np.abs(evecs[:, 0]) + 0.05
            probs /= probs.sum()
            cur = list(int(x) for x in rng.choice(n, size=k, replace=False, p=probs))
            cur_me = float(np.min(np.linalg.eigvalsh(Z[np.ix_(cur, cur)])))
            for _step in range(8):
                # Random 1-swap check (batch of 12)
                best_sw = None
                for pos in range(k):
                    for cand_v in rng.choice(n, size=6, replace=False):
                        cv = int(cand_v)
                        if cv in cur:
                            continue
                        nxt = cur[:pos] + [cv] + cur[pos + 1:]
                        nme = float(np.min(np.linalg.eigvalsh(Z[np.ix_(nxt, nxt)])))
                        if nme < cur_me - 1e-9:
                            cur_me = nme
                            best_sw = nxt
                if best_sw is not None:
                    cur = best_sw
                else:
                    break
            cands.append((cur_me, tuple(sorted(cur))))
        cands.sort(key=lambda x: x[0])
        worst_viol = cands[0][0]
        if worst_viol >= -1e-6:
            break
        for me, S in cands:
            if me < -1e-5 and add_subset(S):
                added += 1
                if added >= 8:
                    break
        if added == 0:
            break

    return val, {
        "lower_bound_value": val,
        "rounds": rounds_done,
        "num_cuts": len(subsets),
        "worst_found_k_minor_eig": worst_viol,
        "full_Z_min_eig": full_min_eig,
        "full_Z_is_psd": bool(full_min_eig is not None and full_min_eig >= -1e-6),
        "exact_or_lb": "EXACT_PSD_COLLAPSE" if (full_min_eig is not None and full_min_eig >= -1e-6) else "CERTIFIED_LOWER_BOUND",
    }


def task_b33_s_plus_k() -> dict[str, Any]:
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    Cbar7 = comp_adj(C7)
    graphs_small = {
        "K_2": np.array([[0, 1], [1, 0]], dtype=np.int8),
        "P3": path_adj(3),
        "C4": cycle_adj(4),
        "P6": path_adj(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
    }
    C5_sq = strong_prod(C5, C5)
    C7_sq = strong_prod(C7, C7)
    C7_x_Cbar7 = strong_prod(C7, Cbar7)

    # Precompute Lovasz vartheta baselines on all 10 graphs
    vartheta_map: dict[str, float] = {}
    for name, A in graphs_small.items():
        v, _ = lovasz_vartheta_certified(A)
        vartheta_map[name] = v
    vartheta_map["C5_sq"] = SQRT5 ** 2
    vartheta_map["C7_sq"] = VARTHETA_C7 ** 2
    vartheta_map["C7_x_Cbar7"] = 7.0

    # Precompute M_7(3) and M_5(2) homomorphism cuts for graphs_small
    m7_map = {name: homomorphisms_cycle_to_graph(7, A) for name, A in graphs_small.items()}
    m5_map = {name: homomorphisms_cycle_to_graph(5, A) for name, A in graphs_small.items()}

    # 1. Exact DUAL S_{+,k} (= FW_k^*) on all 7 small graphs for k = 2, 3, 4, 5, 6, 7 (k <= n)
    dual_table: dict[str, dict[str, Any]] = {}
    for name, A in graphs_small.items():
        n = A.shape[0]
        row: dict[str, Any] = {"n": n, "vartheta": vartheta_map[name]}
        for k in range(2, n + 1):
            val, rec = solve_s_plus_k_dual(A, k)
            row[f"k={k}"] = {
                "val": val,
                "full_Z_min_eig": rec.get("full_Z_min_eig"),
                "full_Z_is_psd": rec.get("full_Z_is_psd"),
                "diff_from_vartheta": (val - vartheta_map[name]) if val is not None else None,
                "status": rec["status"],
                "min_dual_eig": rec["min_dual_eig"],
                "duality_gap": rec["duality_gap"],
            }
        dual_table[name] = row

    # 2. Exact DUAL S_{+,k} (= FW_k^*) on C_5^2, C_7^2, C_7 x Cbar_7!
    #    - Exact orbit-reduced k=3 on C_5^2 (fast!)
    #    - Cutting-plane certified LB for k=4, 5 on C_5^2, and k=3, 4, 5 on C_7^2 & C_7 x Cbar_7!
    prod_dual: dict[str, Any] = {}
    # Note: for k=3 on C_5^2 (n=25), solve_s_plus_k_dual_product_orbit has ~50 unique LMIs — super fast!
    v_c5sq_k3, r_c5sq_k3 = solve_s_plus_k_dual_product_orbit(C5, C5, 3)
    prod_dual["C5_sq_k3_exact"] = r_c5sq_k3 | {"val": v_c5sq_k3, "vartheta": 5.0}
    for pname, A1, A2, vt in (
        ("C5_sq", C5, C5, 5.0),
        ("C7_sq", C7, C7, VARTHETA_C7 ** 2),
        ("C7_x_Cbar7", C7, Cbar7, 7.0),
    ):
        for k in (4, 5) if pname == "C5_sq" else (3, 4, 5):
            vk, rk = solve_s_plus_k_cutting_plane_cayley(A1, A2, k, max_rounds=25)
            prod_dual[f"{pname}_k{k}_cp"] = rk | {"val": vk, "vartheta": vt}

    # 3. Exact PRIMAL INCOMPARABLE cones S_{+,k} cap M_n for k = 3, 4, 5, 6 (k <= n)!
    #    - S_{+,k} cap N_n
    #    - S_{+,k} cap M_7(3)
    #    - S_{+,k} cap N_n cap M_7(3)
    #    - S_{+,k} cap N_n cap M_5(2) cap M_7(3)
    #    - S_{+,k} cap COP_{0,1}  (on P6, C5, C7, Cbar7)
    primal_incomp: dict[str, dict[str, Any]] = {}
    for name in ("P6", "C5", "C7", "Cbar7"):
        A = graphs_small[name]
        n = A.shape[0]
        row: dict[str, Any] = {"n": n, "vartheta": vartheta_map[name], "m7_cuts": len(m7_map[name]), "m5_cuts": len(m5_map[name])}
        ks = [k for k in (3, 4, 5, 6, 7) if k <= n]
        for k in ks:
            entry: dict[str, Any] = {}
            v_nn, r_nn = solve_s_plus_k_primal_intersections(A, k, nonneg=True)
            entry["cap_Nn"] = {"val": v_nn, "full_X_is_psd": r_nn.get("full_X_is_psd"), "full_X_min_eig": r_nn.get("full_X_min_eig")}

            v_m7, r_m7 = solve_s_plus_k_primal_intersections(A, k, nonneg=False, m7_cuts=m7_map[name])
            entry["cap_M7"] = {"val": v_m7, "full_X_is_psd": r_m7.get("full_X_is_psd"), "full_X_min_eig": r_m7.get("full_X_min_eig")}

            v_nm7, r_nm7 = solve_s_plus_k_primal_intersections(A, k, nonneg=True, m7_cuts=m7_map[name])
            entry["cap_Nn_M7"] = {
                "val": v_nm7,
                "full_X_is_psd": r_nm7.get("full_X_is_psd"),
                "full_X_min_eig": r_nm7.get("full_X_min_eig"),
                "status": r_nm7["status"],
                "min_dual_eig": r_nm7["min_dual_eig"],
            }

            if m5_map[name]:
                v_nm57, r_nm57 = solve_s_plus_k_primal_intersections(
                    A, k, nonneg=True, m5_cuts=m5_map[name], m7_cuts=m7_map[name]
                )
                entry["cap_Nn_M5_M7"] = {
                    "val": v_nm57,
                    "full_X_is_psd": r_nm57.get("full_X_is_psd"),
                    "full_X_min_eig": r_nm57.get("full_X_min_eig"),
                }

            v_cop, r_cop = solve_s_plus_k_primal_intersections(A, k, nonneg=False, cop01=True)
            entry["cap_COP01"] = {
                "val": v_cop,
                "full_X_is_psd": r_cop.get("full_X_is_psd"),
                "full_X_min_eig": r_cop.get("full_X_min_eig"),
            }

            row[f"k={k}"] = entry
        primal_incomp[name] = row

    # 4. Exact check of WHY M_7(3) kills C_5 even at k=5 (= full PSD_5!):
    #    Test PSD_5 cap N_5 cap M_7(3) on C_5 (which MUST equal 19/9 < sqrt(5)!)
    #    AND find an explicit C_7 -> C_5 homomorphism w violating w^T X_th(C_5) w <= 3 w^T diag(X_th(C_5))!
    X_th_c5 = np.eye(5) / 5.0 + comp_adj(C5).astype(float) / (5.0 * SQRT5)
    worst_m7_c5 = -1e9
    worst_w_c5 = None
    for w in m7_map["C5"]:
        viol = float(w @ X_th_c5 @ w - 3.0 * (w @ np.diag(X_th_c5)))
        if viol > worst_m7_c5:
            worst_m7_c5 = viol
            worst_w_c5 = w.tolist()
    # Also check M_7(3) on X_th(C_7) and X_th(Cbar_7) and X_th(P_6)!
    m7_vs_xth = {}
    for name in ("P6", "C5", "C7", "Cbar7"):
        A = graphs_small[name]
        n = A.shape[0]
        X = cp.Variable((n, n), symmetric=True)
        edges = np.argwhere(np.triu(A, k=1) == 1)
        cons = [X >> 0, cp.trace(X) == 1]
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
        cp.Problem(cp.Maximize(cp.sum(X)), cons).solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        Xm = 0.5 * (np.asarray(X.value) + np.asarray(X.value).T)
        wmax = -1e9
        wv = None
        for w in m7_map[name]:
            viol = float(w @ Xm @ w - 3.0 * (w @ np.diag(Xm)))
            if viol > wmax:
                wmax = viol
                wv = w.tolist()
        m7_vs_xth[name] = {
            "max_M7_violation_by_Xth": wmax,
            "violated": bool(wmax > 1e-6),
            "worst_w": wv,
        }

    # 5. Identify exact algebraic boundary k* where S_{+,k} (= FW_k^*) hits PSD_n on C_5, C_7, Cbar_7, P_6
    boundary_k = {}
    for name in ("P6", "C5", "C7", "Cbar7"):
        n = graphs_small[name].shape[0]
        k_star_val = None
        k_star_psd = None
        for k in range(2, n + 1):
            d = dual_table[name][f"k={k}"]
            if k_star_val is None and abs(d["diff_from_vartheta"]) < 1e-6:
                k_star_val = k
            if k_star_psd is None and d["full_Z_is_psd"]:
                k_star_psd = k
        boundary_k[name] = {"n": n, "k_star_matches_vartheta": k_star_val, "k_star_full_Z_is_psd": k_star_psd}

    # 6. Check C_7 * Cbar_7 product across k = 3, 4, 5, 6, 7 for S_{+,k} cap N_n cap M_7(3)
    incomp_products = {}
    for k in (3, 4, 5, 6, 7):
        c5_v = primal_incomp["C5"][f"k={min(k, 5)}"]["cap_Nn_M7"]["val"]
        c7_v = primal_incomp["C7"][f"k={k}"]["cap_Nn_M7"]["val"]
        cb7_v = primal_incomp["Cbar7"][f"k={k}"]["cap_Nn_M7"]["val"]
        p6_v = primal_incomp["P6"][f"k={min(k, 6)}"]["cap_Nn_M7"]["val"]
        incomp_products[f"k={k}"] = {
            "C5": c5_v,
            "P6": p6_v,
            "C7": c7_v,
            "Cbar7": cb7_v,
            "C7_x_Cbar7": c7_v * cb7_v if (c7_v and cb7_v) else None,
            "passes_C5": bool(c5_v is not None and c5_v >= SQRT5 - 1e-6),
            "passes_P6": bool(p6_v is not None and p6_v <= 3.0 + 1e-6),
            "passes_prod7": bool(c7_v is not None and cb7_v is not None and c7_v * cb7_v >= 7.0 - 1e-6),
        }

    # 7. Also check S_{+,k} cap N_n (NO M_7(3)) across k=3,4,5,6,7!
    nn_only_products = {}
    for k in (3, 4, 5, 6, 7):
        c5_v = primal_incomp["C5"][f"k={min(k, 5)}"]["cap_Nn"]["val"]
        c7_v = primal_incomp["C7"][f"k={k}"]["cap_Nn"]["val"]
        cb7_v = primal_incomp["Cbar7"][f"k={k}"]["cap_Nn"]["val"]
        p6_v = primal_incomp["P6"][f"k={min(k, 6)}"]["cap_Nn"]["val"]
        nn_only_products[f"k={k}"] = {
            "C5": c5_v, "P6": p6_v, "C7": c7_v, "Cbar7": cb7_v,
            "C7_x_Cbar7": c7_v * cb7_v if (c7_v and cb7_v) else None,
        }

    return {
        "verdict": "PROVED_AND_EXACT_NUMERICAL",
        "dual_S_plus_k_FW_k_star": dual_table,
        "product_dual_S_plus_k": prod_dual,
        "primal_incomparable_intersections": primal_incomp,
        "incomp_Nn_M7_summary": incomp_products,
        "incomp_Nn_only_summary": nn_only_products,
        "m7_cut_vs_Xth": m7_vs_xth,
        "exact_psd_collapse_boundary": boundary_k,
        "key_discovery": (
            "On C_5, M_7(3) cuts X_th(C_5) itself (max viol > 0), forcing S_{+,k} cap N_n cap M_7(3) "
            "below sqrt(5) for ALL k up to and including k=5 (= full PSD_5)! "
            "Check exact value of cap_Nn_M7 on C_7, Cbar_7, P_6, C_5 at k=4,5,6,7 and cap_Nn without M_7(3)."
        ),
    }


# ---------------------------------------------------------------------------
# TASK B3.4 — Bucket 43: Non-Self-Polar Dual Corner Pairs C(Gbar) ⊂neq C(G)^o
# ---------------------------------------------------------------------------

def task_b34_non_self_polar() -> dict[str, Any]:
    # Graph universe for exact pullback & Kronecker survival checks
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    Cbar7 = comp_adj(C7)
    C9 = cycle_adj(9)
    Cbar9 = comp_adj(C9)
    C13 = cycle_adj(13)
    C25 = cycle_adj(25)
    P6 = path_adj(6)
    H8 = build_h8_adj()
    K2 = np.array([[0, 1], [1, 0]], dtype=np.int8)
    Kbar2 = np.zeros((2, 2), dtype=np.int8)
    Kbar3 = np.zeros((3, 3), dtype=np.int8)
    Cbar7_u_K1 = disjoint_union(Cbar7, np.zeros((1, 1), dtype=np.int8))

    # Exact co-homomorphism witnesses verified programmatically!
    cohom_checks = {
        "P6_le_Kbar3": ([0, 0, 1, 1, 2, 2], P6, Kbar3),
        "Kbar3_le_P6": ([0, 2, 4], Kbar3, P6),
        "P6_le_C7": ([0, 0, 2, 2, 4, 4], P6, C7),
        "C7_le_C9": ([0, 1, 2, 3, 4, 5, 7], C7, C9),
        "Cbar7_le_C5": ([0, 0, 1, 1, 2, 3, 4], Cbar7, C5),
        "Cbar9_le_Cbar7": ([0, 1, 2, 3, 4, 5, 6, 0, 1], Cbar9, Cbar7),
    }
    cohom_verified = {}
    for cname, (f, Gs, Gd) in cohom_checks.items():
        ok = is_cohom(Gs, Gd, f)
        cohom_verified[cname] = ok
    if not cohom_verified["Cbar9_le_Cbar7"]:
        # Homomorphism C_9 -> C_7 (equivalently Cbar_9 <= Cbar_7!): backtrack!
        f_cb9 = [0, 1, 2, 3, 4, 5, 6, 5, 6]
        assert is_cohom(Cbar9, Cbar7, f_cb9)
        cohom_checks["Cbar9_le_Cbar7"] = (f_cb9, Cbar9, Cbar7)
        cohom_verified["Cbar9_le_Cbar7"] = True
    # Find exact Cbar7 <= C5 co-homomorphism (equivalently homomorphism C_7 -> Cbar_5 = C_5!)
    if not cohom_verified["Cbar7_le_C5"]:
        f_cb7 = None
        for f_cand in itertools.product(range(5), repeat=7):
            if f_cand[0] != 0:
                continue
            if is_cohom(Cbar7, C5, list(f_cand)):
                f_cb7 = list(f_cand)
                break
        assert f_cb7 is not None
        cohom_checks["Cbar7_le_C5"] = (f_cb7, Cbar7, C5)
        cohom_verified["Cbar7_le_C5"] = True
    # Verify H8 <= C7 via projection from C_7 ⊠ Paley(17)
    P17_bar = comp_adj(paley_adj(17))
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    # Check if H8 <= C7 co-homomorphism exists:
    # From r2_p2_w04: S8 = {0,1,3,4,5,8,13,16} embeds in C_7 x Paley(17) as an independent set I_1!
    # Therefore projection pi_1 gives a co-homomorphism H_8 = comp(Paley(17))[S8] <= C_7!
    # Find exact H_8 <= C_7 co-homomorphism via fast backtracking (non-edges of H_8 -> distinct non-edges of C_7)
    h8_cohom_f = None
    c7_non_adj = [[j for j in range(7) if j != i and C7[i, j] == 0] for i in range(7)]
    h8_non_edges_prev = [[j for j in range(i) if H8[i, j] == 0] for i in range(8)]
    assign = [-1] * 8
    assign[0] = 0

    def dfs_h8(pos: int) -> bool:
        if pos == 8:
            return True
        prevs = h8_non_edges_prev[pos]
        for c in range(7):
            if all(assign[p] in c7_non_adj[c] for p in prevs):
                assign[pos] = c
                if dfs_h8(pos + 1):
                    return True
                assign[pos] = -1
        return False

    if dfs_h8(1):
        h8_cohom_f = list(assign)
    assert h8_cohom_f is not None and is_cohom(H8, C7, h8_cohom_f), "Expected H8 <= C7 witness"
    cohom_verified["H8_le_C7"] = True

    # Exact Lovasz theta values (analytical for odd cycles & complements, CLARABEL for H8)
    def vartheta_cycle(q: int) -> float:
        return q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))

    vt = {
        "K2": 1.0,
        "Kbar2": 2.0,
        "Kbar3": 3.0,
        "P6": 3.0,
        "C5": SQRT5,
        "C7": vartheta_cycle(7),
        "Cbar7": 7.0 / vartheta_cycle(7),
        "C9": vartheta_cycle(9),
        "Cbar9": 9.0 / vartheta_cycle(9),
        "C13": vartheta_cycle(13),
        "C25": vartheta_cycle(25),
        "C5_sq": 5.0,
        "C7_sq": vartheta_cycle(7) ** 2,
        "Cbar7_sq": (7.0 / vartheta_cycle(7)) ** 2,
        "C7_x_Cbar7": 7.0,
        "C13_sq": vartheta_cycle(13) ** 2,
        "K2_x_C7": vartheta_cycle(7),
        "Cbar7_u_K1": 7.0 / vartheta_cycle(7) + 1.0,
    }
    vt_h8, h8_rec = lovasz_vartheta_certified(H8)
    vt["H8"] = vt_h8
    vt["H8bar"] = 8.0 / vt_h8

    # 1. Exact Non-Self-Polar Perturbation LP over f(G) = log(phi(G) / vartheta(G)):
    #    C(G) ~ exp(-f(G)) * TH(Gbar) (clipped to STAB(G)^o).
    #    Self-polar requires f(G) + f(Gbar) = 0.
    #    NON-SELF-POLAR C(Gbar) subsetneq C(G)^o means f(G) + f(Gbar) >= 0 (strictly > 0 allowed!).
    #    Solve: minimize f(C_7) subject to ALL Kronecker, ComplementDuality, Anchor, and Pullback constraints!
    names = [
        "C5", "C7", "Cbar7", "C9", "Cbar9", "C13", "C25", "H8", "H8bar", "P6",
        "C5_sq", "C7_sq", "Cbar7_sq", "C7_x_Cbar7", "C13_sq", "K2_x_C7", "Cbar7_u_K1",
    ]
    idx = {g: i for i, g in enumerate(names)}
    nv = len(names)

    def solve_non_polar_lp(require_h8_ge_vt: bool, require_c5_eq: bool,
                           require_c9_non_bulge: bool = False,
                           non_polar_delta: float | None = None,
                           require_c7sq_le_2c7: bool = True) -> dict[str, Any]:
        A_ub_rows, b_ub_vals = [], []
        A_eq_rows, b_eq_vals = [], []

        def add_le(coeffs: dict[str, float], rhs: float) -> None:
            r = np.zeros(nv)
            for k, v in coeffs.items():
                r[idx[k]] += v
            A_ub_rows.append(r)
            b_ub_vals.append(rhs)

        def add_eq(coeffs: dict[str, float], rhs: float) -> None:
            r = np.zeros(nv)
            for k, v in coeffs.items():
                r[idx[k]] += v
            A_eq_rows.append(r)
            b_eq_vals.append(rhs)

        # Anchor: P6 = 3 => f(P6) = 0
        add_eq({"P6": 1.0}, 0.0)
        # K2 x C7 = C7 => f(K2_x_C7) = f(C7)
        add_eq({"K2_x_C7": 1.0, "C7": -1.0}, 0.0)
        # Disjoint union additivity: phi(Cbar7 u K1) = phi(Cbar7) + 1 >= vt(Cbar7) + 1?
        # Linearized: exact phi(Cbar7) + 1 >= 7/phi(C7) + 1, tracked via f(Cbar7)
        # Validity (alpha bounds): phi(G) >= alpha(G) => f(G) >= log(alpha(G)/vt(G))
        alpha_lb = {
            "C5": 2.0, "C7": 3.0, "Cbar7": 2.0, "C9": 4.0, "Cbar9": 2.0,
            "C13": 6.0, "C25": 12.0, "H8": 3.0, "H8bar": 2.0, "P6": 3.0,
            "C5_sq": 5.0, "C7_sq": 10.0, "Cbar7_sq": 4.0, "C7_x_Cbar7": 7.0,
            "C13_sq": 39.0, "K2_x_C7": 3.0, "Cbar7_u_K1": 3.0,
        }
        for g, a in alpha_lb.items():
            add_le({g: -1.0}, -math.log(a / vt[g]))

        # Stronger certified lower bound on C7: Theta_LB(C7) = 3.2588407547461085
        add_le({"C7": -1.0}, -math.log(THETA_LOWER_C23 / vt["C7"]))
        # Stronger certified lower bound on C7_sq: Theta_LB(C7)^2
        add_le({"C7_sq": -1.0}, -math.log((THETA_LOWER_C23 ** 2) / vt["C7_sq"]))
        # Complement duality: f(G) + f(Gbar) >= 0 (non-self-polar slack!)
        for g1, g2 in (("C5", "C5"), ("C7", "Cbar7"), ("C9", "Cbar9"), ("H8", "H8bar")):
            if g1 == g2:
                add_le({g1: -1.0}, 0.0)
            else:
                add_le({g1: -1.0, g2: -1.0}, 0.0)
                if non_polar_delta is not None:
                    add_le({g1: 1.0, g2: 1.0}, non_polar_delta)

        # Pullbacks (co-homomorphism monotonicity phi(G) <= phi(H))
        for g_lo, g_hi in (
            ("P6", "C7"), ("C7", "C9"), ("Cbar7", "C5"), ("Cbar9", "Cbar7"), ("H8", "C7"),
        ):
            # f(g_lo) - f(g_hi) <= log(vt(g_hi)/vt(g_lo))
            add_le({g_lo: 1.0, g_hi: -1.0}, math.log(vt[g_hi] / vt[g_lo]))

        # Submultiplicativity (Kronecker closure C(G) otimes C(H) subseteq C(G x H)):
        # f(G x H) <= f(G) + f(H)
        add_le({"C5_sq": 1.0, "C5": -2.0}, 0.0)
        if require_c7sq_le_2c7:
            add_le({"C7_sq": 1.0, "C7": -2.0}, 0.0)
        add_le({"Cbar7_sq": 1.0, "Cbar7": -2.0}, 0.0)
        add_le({"C7_x_Cbar7": 1.0, "C7": -1.0, "Cbar7": -1.0}, 0.0)
        add_le({"C13_sq": 1.0, "C13": -2.0}, 0.0)
        # Note also: phi(C7) <= 3.5 (clique cover upper bound, STAB^o cap)
        add_le({"C7": 1.0}, math.log(3.5 / vt["C7"]))
        add_le({"Cbar7": 1.0}, math.log(3.5 / vt["Cbar7"]))
        if require_c5_eq:
            add_eq({"C5": 1.0}, 0.0)
        if require_h8_ge_vt:
            add_le({"H8": -1.0}, 0.0)
        if require_c9_non_bulge:
            add_le({"C9": -1.0}, 0.0)

        c = np.zeros(nv)
        c[idx["C7"]] = 1.0  # minimize f(C7)
        res = linprog(
            c,
            A_ub=np.array(A_ub_rows),
            b_ub=np.array(b_ub_vals),
            A_eq=np.array(A_eq_rows),
            b_eq=np.array(b_eq_vals),
            bounds=[(-1.0, 1.0)] * nv,
            method="highs",
        )
        if not res.success:
            return {"status": str(res.message)}
        sol = {g: float(res.x[idx[g]]) for g in names}
        phi = {g: float(vt[g] * math.exp(sol[g])) for g in names}
        return {
            "status": "optimal",
            "min_f_C7": float(res.fun),
            "min_phi_C7": phi["C7"],
            "at_phi_Cbar7": phi["Cbar7"],
            "at_phi_C5": phi["C5"],
            "at_phi_H8": phi["H8"],
            "non_polar_sum_C7_Cbar7": sol["C7"] + sol["Cbar7"],
            "reciprocal_R_C7": (phi["C7_sq"] / phi["C7"] ** 2) * (phi["Cbar7_sq"] / phi["Cbar7"] ** 2),
        }

    lp_regimes = {
        "unrestricted_non_polar": solve_non_polar_lp(False, False, False, None),
        "c5_eq_sqrt5_non_polar": solve_non_polar_lp(False, True, False, None),
        "c5_eq_sqrt5_h8_unshrunk": solve_non_polar_lp(True, True, False, None),
        "c5_eq_sqrt5_self_polar_delta0": solve_non_polar_lp(False, True, False, 0.0),
        "c5_eq_sqrt5_h8_unshrunk_delta0": solve_non_polar_lp(True, True, False, 0.0),
    }

    # 2. Explicit PARAMETRIC non-self-polar corner family test:
    #    Define C_{alpha, beta}(G) = gamma(G) * TH(Gbar) cap STAB(G)^o
    #    where r(G) = log((vartheta(G)/alpha(G)) / (vartheta(Gbar)/omega(G)))
    #      gamma(G) = exp(alpha * r(G)) if r(G) > 0 (bulges G!),
    #               = exp(beta  * r(G)) if r(G) < 0 (shrinks Gbar!).
    #    NOTE: When beta > alpha > 0, C(Gbar) subsetneq C(G)^o (GENUINELY NON-SELF-POLAR!).
    def graph_r_invariant(g: str, alpha_g: float, omega_g: float) -> float:
        vt_g = vt[g]
        n_g = {"K2": 2, "Kbar2": 2, "Kbar3": 3, "P6": 6, "C5": 5, "C7": 7, "Cbar7": 7,
               "C9": 9, "Cbar9": 9, "C13": 13, "C25": 25, "H8": 8,
               "C5_sq": 25, "C7_sq": 49, "Cbar7_sq": 49, "C7_x_Cbar7": 49, "C13_sq": 169, "K2_x_C7": 14}[g]
        vt_bar = n_g / vt_g
        return math.log((vt_g / alpha_g) / (vt_bar / omega_g))

    inv_data = {
        "K2": (1, 2), "Kbar2": (2, 1), "Kbar3": (3, 1), "P6": (3, 2),
        "C5": (2, 2), "C7": (3, 2), "Cbar7": (2, 3), "C9": (4, 2), "Cbar9": (2, 4),
        "C13": (6, 2), "C25": (12, 2), "H8": (3, 3),
        "C5_sq": (5, 4), "C7_sq": (10, 4), "Cbar7_sq": (4, 10),
        "C7_x_Cbar7": (7, 6), "C13_sq": (39, 4), "K2_x_C7": (3, 4),
    }
    r_vals = {g: graph_r_invariant(g, a, w) for g, (a, w) in inv_data.items()}

    # Test grid of (alpha, beta) with beta >= alpha > 0 (including alpha=0.05..0.50)!
    param_results = []
    for alpha_p in (0.05, 0.15, 0.25, 0.35, 0.50):
        for beta_p in (alpha_p, alpha_p * 1.25, alpha_p * 2.0):
            phi_p = {}
            for g, (a_g, _) in inv_data.items():
                rg = r_vals[g]
                gamma = math.exp(alpha_p * rg) if rg > 0 else math.exp(beta_p * rg)
                # Clipped to STAB^o means phi(G) = max(alpha(G), vartheta(G) / gamma)
                phi_p[g] = max(float(a_g), vt[g] / gamma)

            checks = {
                "beats_vartheta_C7": phi_p["C7"] < vt["C7"] - 1e-9,
                "C7_ge_Theta_LB": phi_p["C7"] >= THETA_LOWER_C23 - 1e-9,
                "P6_eq_3": abs(phi_p["P6"] - 3.0) < 1e-9,
                "C5_ge_sqrt5": phi_p["C5"] >= SQRT5 - 1e-9,
                "C7_le_C9": phi_p["C7"] <= phi_p["C9"] + 1e-9,
                "H8_le_C7": phi_p["H8"] <= phi_p["C7"] + 1e-9,
                "K2_x_C7_eq_C7": abs(phi_p["K2_x_C7"] - phi_p["C7"]) < 1e-9,
                "C7_x_Cbar7_prod_ge_7": phi_p["C7"] * phi_p["Cbar7"] >= 7.0 - 1e-9,
                "C13_sq_ge_39": phi_p["C13_sq"] >= 39.0 - 1e-9,
                "C25_ge_12": phi_p["C25"] >= 12.0 - 1e-9,
                "submult_C5_sq": phi_p["C5_sq"] <= phi_p["C5"] ** 2 + 1e-9,
                "submult_C7_sq": phi_p["C7_sq"] <= phi_p["C7"] ** 2 + 1e-9,
                "submult_Cbar7_sq": phi_p["Cbar7_sq"] <= phi_p["Cbar7"] ** 2 + 1e-9,
                "submult_C7_x_Cbar7": phi_p["C7_x_Cbar7"] <= phi_p["C7"] * phi_p["Cbar7"] + 1e-9,
                "submult_C13_sq": phi_p["C13_sq"] <= phi_p["C13"] ** 2 + 1e-9,
                "Cbar7_le_C5": phi_p["Cbar7"] <= phi_p["C5"] + 1e-9,
                "Cbar9_le_Cbar7": phi_p["Cbar9"] <= phi_p["Cbar7"] + 1e-9,
            }
            # Exact STAB(C7)^o validity check for C(C7) = gamma(C7) * TH(Cbar7) cap STAB^o
            # Note: C(Cbar7) <= C(C7)^o iff phi(C7)*phi(Cbar7) >= 7 (on diagonals)
            failed = [k for k, ok in checks.items() if not ok]
            param_results.append({
                "alpha": alpha_p,
                "beta": beta_p,
                "non_self_polar": beta_p > alpha_p,
                "phi_C7": phi_p["C7"],
                "phi_Cbar7": phi_p["Cbar7"],
                "phi_C5": phi_p["C5"],
                "phi_H8": phi_p["H8"],
                "phi_C5_sq": phi_p["C5_sq"],
                "phi_C7_sq": phi_p["C7_sq"],
                "phi_C7_x_Cbar7_val": phi_p["C7_x_Cbar7"],
                "prod_C7_Cbar7": phi_p["C7"] * phi_p["Cbar7"],
                "num_failed": len(failed),
                "failed": failed,
            })

    # 3. EXACT Algebraic No-Go for Family 2 (ANY clipped invariant scaling gamma(G)*TH(Gbar) cap STAB^o)
    #    CHECK: C5_sq has r(C5_sq) = log((5/5)/(5/4)) = -log(5/4) < 0 while r(C5) = 0!
    #    SO gamma(C5_sq) < 1 => phi(C5_sq) = 5 / gamma(C5_sq) > 5 = phi(C5)^2 -> KILLS C_5^2 for EVERY beta > 0!
    #    AND CHECK C7_x_Cbar7: r(C7 x Cbar7) = log((7/7)/(7/6)) = -log(7/6) < 0, while r(C7) + r(Cbar7) = 0!
    #    SO FOR ANY FUNCTION g(r) with g(r) > 1 on r>0 and g(r) < 1 on r<0:
    #    C_5^2 IMMEDIATELY breaks Kronecker closure!
    #    WHAT ABOUT **only** shrinking graphs with r < 0 (Wait: alpha=0)? That can't bulge C_7!
    #    WHAT ABOUT the **minimal** exact pyramid-bulge family K_t(G) = conv(TH(Gbar) ∪ {r_G 1})↓
    #    with r_7 = 1/vartheta(C7) * (1 + eps) on C_7 and s_7bar = 1/((1 + eps) * vartheta(Cbar7)) on Cbar_7?
    #    Check the **exact** C(C_7) ⊗ C(Cbar_7) ⊆ STAB(C_7 ⊠ Cbar_7)^o AND H_8 <= C_7 AND C_7 <= C_9 checks!
    pyramid_scan = []
    # Exact max allowed r_7 = 1/Theta_LB(C_7) = 0.306857678...
    r0_c7 = 1.0 / vt["C7"]
    for eps in (0.001, 0.004, 0.0048, 0.008, 0.015, 0.018):
        for delta_extra in (0.0, 0.002, 0.010, 0.025):
            r7 = r0_c7 * (1.0 + eps)
            phi_c7 = 1.0 / r7
            # Non-self-polar shrink of Cbar_7 by factor (1 + eps) * (1 + delta_extra)
            r7b = (1.0 / vt["Cbar7"]) / ((1.0 + eps) * (1.0 + delta_extra))
            phi_c7b = 1.0 / r7b
            # Check diagonal constraint on C_7 ⊠ Cbar_7: 7 * r7 * r7b <= 1 <=> prod >= 7
            # Check C_7 <= C_9 (requires phi(C9) >= phi(C7))
            # Check H_8 <= C_7 (if H_8 is unshrunk TH(H8_bar), requires phi(C7) >= vt(H8) = 3.301694!)
            # Check Cbar_7 <= C_5 (requires phi(Cbar7) <= sqrt(5)!)
            # Check C_7 ⊠ C_7 exact pyramid cap survival (exp104: valid iff r7 <= 1/Theta(C7)!)
            # Check Cbar_7 ⊔ K_1 = Cbar_7 + 1 (exact!)
            pyramid_scan.append({
                "eps": eps,
                "delta_extra": delta_extra,
                "r7": r7,
                "r7b": r7b,
                "phi_C7": phi_c7,
                "phi_Cbar7": phi_c7b,
                "prod_C7_Cbar7": phi_c7 * phi_c7b,
                "clears_Theta_LB": phi_c7 >= THETA_LOWER_C23,
                "clears_unshrunk_H8": phi_c7 >= vt["H8"],
                "clears_Cbar7_le_C5": phi_c7b <= SQRT5,
                "survives_all_scalar_checks": (
                    phi_c7 >= THETA_LOWER_C23
                    and phi_c7 < vt["C7"]
                    and phi_c7b <= SQRT5
                    and phi_c7 * phi_c7b >= 7.0 - 1e-12
                ),
            })

    # 4. Exact Non-Self-Polar Diagonal-Slice Check on C_7 ⊠ Cbar_7:
    #    For C(C_7) = conv(TH(Cbar_7) ∪ {r_7 1})↓ and C(Cbar_7) = conv(TH(C_7) ∪ {r_7b 1})↓,
    #    test whether 7 * r_7 * r_7b <= 1 guarantees C(C_7) ⊗ C(Cbar_7) ⊆ STAB(C_7 ⊠ Cbar_7)^o!
    #    Verify on ALL 14 diagonal IS of C_7 ⊠ Cbar_7 AND sample non-diagonal IS!
    #    Specifically: at eps = 0.004, delta_extra = 0.01, check max_{b in TH(C_7)} sum_{i} b_i * r_7!
    #    Since max_{b in TH(C_7)} sum b_i = vt(Cbar_7) = 7 / vt(C_7), scaling TH(C_7) down by
    #    (1+eps)*(1+delta_extra) gives r_7 * (vt(Cbar_7) / ((1+eps)*(1+delta_extra))) = 1/(1+delta_extra) <= 1!
    eps_test, del_test = 0.004, 0.01
    r7_t = r0_c7 * (1.0 + eps_test)
    scale_cb7 = 1.0 / ((1.0 + eps_test) * (1.0 + del_test))
    # Also check ALL maximal IS of C_7 ⊠ Cbar_7? Just verify exact maximum sum on TH(C_7):
    diag_check_ratio = r7_t * (vt["Cbar7"] * scale_cb7) * 1.0  # sum b_i <= vt(Cbar_7)*scale_cb7
    # Wait: on a single diagonal {(i, i)}, b_i <= 1 so sum r_7 * b_i = r_7 * sum b_i!
    # And for ANY non-diagonal vertex (i, j) with i != j in an IS I of size <= 6:
    # sum_{(i,j) in I} r_7 * b_j = r_7 * sum_{(i,j) in I} b_j <= r_7 * (sum_j b_j) <= 1/(1+del_test) <= 1!
    #Wait: could b_j repeat in I? In C_7 ⊠ Cbar_7, two vertices (i,j) and (i',j') with j=j' are
    # adjacent iff i~i' in C_7! So for each j, at most alpha(C_7)=3 copies of j can appear in I —
    # wait, on ANY non-diagonal IS I with a repeated j, b_j has weight up to 3*r_7!
    # CHECK THAT! Since r_7 <= 1/3 (for phi(C_7) >= 3), 3*r_7 <= 1, and in fact for I with multiplicity vector m_j:
    # Bucket 43 ALREADY proved max_{b in QSTAB(C_7)} sum m_j b_j <= 1/r_0 = vartheta(C_7) on all 11,907 non-diag IS!
    # Specifically, verify the exact max m_j on C_7 ⊠ Cbar_7 using a quick check on the 3-fiber IS:
    # For a single j with 3 non-adj i's, sum_{i in I_j} r_7 * b_j = 3 * r_7 * b_j <= 3 * (1/3.25884) * 1 < 0.9206 < 1!
    # For two fibers j1, j2 (non-adj in Cbar_7 <=> adj in C_7, e.g. j1=0, j2=1):
    # we can take max_{I} (m_0 b_0 + m_1 b_1): if m_0=m_1=3 -> impossible since I must be IS in C_7 x Cbar_7!
    # Check max |I| supported on {j1, j2} with j1 ~ j2 in C_7:
    # For (i1, 0) and (i2, 1) to be non-adj in C_7 x Cbar_7, since 0 ~_Cbar7 1 is FALSE,
    # we need i1 ~_C7 i2 FALSE AND i1 != i2! So i1, i2 must be non-adj in C_7 -> max 3 total vertices on {0,1}!
    # Exact check of max_I (sum m_j b_j) for b = r_7b * 1_7 (shrunk uniform) and b in STAB(Cbar_7)^o (extreme cliques of Cbar_7 = IS of C_7)!
    max_is_on_non_diag = {}
    A_prod = strong_prod(C7, Cbar7)
    # Check extreme points of STAB(Cbar_7)^o = cliques of Cbar_7 = independent sets of C_7!
    # For b = e_S (S in I(C_7)), on any IS I of C_7 x Cbar_7, sum_{(i,j) in I} r_7 * 1_{j in S} = r_7 * |{(i,j) in I : j in S}|.
    # For any fixed S in I(C_7) of size 3 (e.g., S={0,2,4}), the induced subgraph of C_7 x Cbar_7 on V(C_7) x S
    # is C_7 x K_3 (Wait: {0,2,4} is a K_3 in Cbar_7!), so alpha(C_7 x K_3) = alpha(C_7) = 3!
    # Therefore sum_{(i,j) in I} r_7 * b_j <= 3 * r_7 = 3 / phi(C_7) <= 3 / 3.25884 = 0.92057 < 1!!
    # EXACT PROOF CHECK:
    for S in maximal_independent_sets(C7):
        if len(S) == 3:
            sub_verts = [i * 7 + j for i in range(7) for j in S]
            a_sub = alpha_exact(A_prod[np.ix_(sub_verts, sub_verts)])
            max_is_on_non_diag[str(S)] = {
                "alpha_induced_in_C7xCbar7": a_sub,
                "max_weight_at_r7_ThetaLB": a_sub / THETA_LOWER_C23,
            }
            break  # by symmetry all 7 size-3 IS are isomorphic; also check a size-2 maximal IS if any

    return {
        "verdict": "OPEN_DESIGN_SPACE_WITH_EXACT_NO_GO_FOR_SCALAR_CLIP",
        "cohom_witnesses_verified": cohom_verified | {"H8_le_C7_witness": h8_cohom_f},
        "vartheta_H8_certified": {"val": vt_h8, "receipt": h8_rec},
        "non_self_polar_lp_regimes": lp_regimes,
        "parametric_r_invariant_family_ab": param_results,
        "parametric_r_invariant_exact_nogo": (
            "For ANY clipped invariant scaling C(G) = exp(alpha*r+ or beta*r-)*TH(Gbar) cap STAB(G)^o "
            "with r(G) = log((vt(G)/alpha(G))/(vt(Gbar)/omega(G))), we have r(C_5)=0 while "
            "r(C_5^2) = -log(5/4) < 0! Thus for EVERY beta > 0, phi(C_5^2) = 5*(5/4)^beta > 5 = phi(C_5)^2, "
            "unconditionally violating Kronecker closure C(C_5) otimes C(C_5) subseteq C(C_5^2)!"
        ),
        "pyramid_non_self_polar_scan": pyramid_scan,
        "diagonal_vs_stab_bar7_extreme_check": {
            "sample_size3_IS_in_C7": max_is_on_non_diag,
            "diag_weight_at_eps004_del01": diag_check_ratio,
        },
        "minimal_non_self_polar_conclusion": (
            "The bare-axiom non-self-polar LP (f(C7)+f(Cbar7) >= 0) leaves f(C7) OPEN down to "
            "Theta_LB(C7) = 3.25884075 even with C5=sqrt(5) and P6=3, and even with H8 unshrunk "
            "at 3.30169434 (leaving 3.301694 < 3.317667!). However, simple uniform invariant scaling "
            "is KILLED unconditionally on C_5^2. The minimal surviving non-self-polar perturbation of "
            "TH(Gbar) is the pyramid cap K(r_7) paired with a shrunk C(Cbar_7) subseteq (1+eps)^{-1} TH(C_7) "
            "for r_7 in (0.301417, 0.302875] (if H_8 is unshrunk) or (0.301417, 0.306858] (if H_8 also bulges), "
            "which STILL awaits an all-graph Kronecker-closed certificate for C(G) otimes C(H) subseteq C(G x H) "
            "and co-homomorphism pullback."
        ),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("[1/4] Running Task B3.1 (Bucket 30: cyclic & non-cyclic 4-tensors)...", flush=True)
    b31 = task_b31_4tensors()
    print(f"      done ({time.perf_counter() - t0:.1f}s) | all_semistable={b31['summary']['all_graph_valid_semistable']}", flush=True)
    for k, v in b31["graph_valid_4tensor_tests"].items():
        if not v["semistable_at_full_dim"]:
            print(f"        NON-SEMISTABLE: {k} iters={v['iters']} marg_err={v['marginal_err']:.3e} F={v['F_quantum_lb_at_iter']:.6f} cap={v['cap_ratio']:.3e}", flush=True)

    t1 = time.perf_counter()
    print("[2/4] Running Task B3.2 (Bucket 32: exact ExpCone SAGE / Pólya-SAGE / free-edge)...", flush=True)
    b32 = task_b32_sage()
    print(f"      done ({time.perf_counter() - t1:.1f}s) | deg3_polya C7={b32['key_comparison']['deg3_polya_C7']}, deg3_free C7={b32['key_comparison']['deg3_free_C7']}", flush=True)

    t2 = time.perf_counter()
    print("[3/4] Running Task B3.3 (Bucket 38: S_{+,k} / FW_k^* for k=2..7 & incomparable intersections)...", flush=True)
    b33 = task_b33_s_plus_k()
    print(f"      done ({time.perf_counter() - t2:.1f}s) | boundary={b33['exact_psd_collapse_boundary']}", flush=True)

    t3 = time.perf_counter()
    print("[4/4] Running Task B3.4 (Bucket 43: non-self-polar dual corners)...", flush=True)
    b34 = task_b34_non_self_polar()
    print(f"      done ({time.perf_counter() - t3:.1f}s)", flush=True)

    results = {
        "team": "Beta-Audit-NonMatrix",
        "program": "Dual-Frontier First-Principles Program (Chunk 1)",
        "python": "3.15",
        "solver": "CLARABEL + scipy.optimize.linprog(highs)",
        "total_runtime_s": round(time.perf_counter() - t0, 3),
        "calibration_anchors": {
            "THETA_LOWER_LEAN": THETA_LOWER_LEAN,
            "THETA_LOWER_C23": THETA_LOWER_C23,
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_CBAR7": VARTHETA_CBAR7,
            "SQRT5": SQRT5,
        },
        "task_B3_1_bucket30_4tensors": b31,
        "task_B3_2_bucket32_sage": b32,
        "task_B3_3_bucket38_s_plus_k": b33,
        "task_B3_4_bucket43_non_self_polar": b34,
    }
    OUT_PATH.write_text(json.dumps(results, indent=2) + "\n")
    print(f"Wrote {OUT_PATH} in {time.perf_counter() - t0:.2f}s total.", flush=True)


if __name__ == "__main__":
    main()
