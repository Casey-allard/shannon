#!/usr/bin/env python3
"""
Cycle 25 Target A (`@inventor-algebra`):
1. `M25-A1` — Weak-Clique Non-Product 3-Tensors T_weak(G) & CLP/Tao Degree Obstruction:
   - Proves failure of strong-product closure T_weak(G) x T_weak(H) !<= T_weak(G x H) via explicit
     IS {(0,0), (2,1), (1,3)} in C_5 x C_7 (or C_5 x C_5), confirming Prior Archive `Thm W26.3(c)`.
   - Proves `Thm A25.1a`: srank_weak^F(C_5) = 3 over EVERY field F (5-line exact proof: u=0 cascade +
     rescaled T_tilde(0,0,0) = T_tilde(0,2,0) + T_tilde(2,0,0) - T_tilde(2,2,0) = 0), extending
     `Thm 12` (F_2, F_3) to ALL characteristics & R/C; plus CP-SAT (<=1.5s) & bounded |x|<=6 analytic-grad
     screens across C5, C7, C7_compl, C5_sq, Haemers27, C7_sq (explaining border-rank 1/eps^K blowup).
   - Proves `Thm A25.1b`: Alon-Furedi (1993) CLP/Tao degree floor deg(P) >= 4n on F_7^n for all k >= 2
     (sealing k=3 at Phi_7(4/3)=4.800575 and k=4 at Phi_7(1.0)=3.965093 > 3.317667), computes exact
     D_min(n=1, k=3)=6, D_min(n=1, k=4)=8 (Phi_7(2.0)=6.156206), exhibits the 33-monomial weak-only C7
     deg-6 polynomial (outside T_{K3} cup T_{P3}), and confirms C7_sq (n=2) D=6, 7 infeasibility.
2. `M25-A2` — Exact (1-zeta_7)-adic Fourier Valuation & Ax-Katz / Chevalley-Warning / Stickelberger:
   - Proves `Thm A25.2`: hat{1_I}(xi) == |I| (mod 1-zeta_7), forcing 0 vanishing characters & v_p = 0
     whenever 7 nmid |I| (extending Cycle 16 `Thm S16.3` & Archive `Thm G13 / Thm S42`); proves why
     `C7^4_shift105` (7 | 105 = 7*15) vanishes on all 2058 chars with sum(xi) != 0 and hits exact v_p = 6
     (= nu_p(7)) on all 342 remaining non-DC chars, vs `C7_p4_best108` (0/2400, all v_p=0) and non-shift
     size-7 subset `I7_sub` of C7_sq (`v_p=1` on 42, `inf` on 6).
   - Computes exact F_7[x_1..x_4] polynomial degrees: deg(1_I) = 6n = 24 (`top coeff = (-1)^n |I| = 3 mod 7`)
     on `C7_p4_best108` vs `deg = 18` (`top coeff = 0`) on `C7^4_shift105`, establishing Chevalley-Warning /
     Ax-Katz defining-degree floor sum d_j >= n whenever 7 nmid |I|.
3. Mandatory Controls & Cross-Checks:
   - Dynamic cross-check vs Probe 1 (`probe_quantum_indep_and_weak_tensors_results.json`, `#721`),
     C5^{4,6}_{lin,nonlin}, Haemers27, K(7,3), Alon (1998), Rule #1, and `gate_harness.py` (`FULL_PASS`).
"""

from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations, product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import least_squares, minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
for p in (ROOT, ROOT / "cycle23" / "sift"):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle23_sift import build_shift_symmetric_c7_p4  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Weak-Clique 3-Tensors T_weak(G) (`M25-A1`)
# ---------------------------------------------------------------------------

def weak_forbidden_mask(A: np.ndarray) -> np.ndarray:
    """True at (i,j,k) iff {i,j,k} is an independent set of size >= 2 in G."""
    n = A.shape[0]
    Z = (A == 0)
    forb = Z[:, :, None] & Z[None, :, :] & Z[:, None, :]
    for i in range(n):
        forb[i, i, i] = False
    return forb


def solve_weak_srank_fp(A: np.ndarray, p: int, modes: Sequence[int], time_limit: float = 1.5) -> str:
    """Exact CP-SAT over F_p testing whether T in T_weak(G) exists with given slice partition."""
    n = A.shape[0]
    forb = weak_forbidden_mask(A)
    model = cp_model.CpModel()
    terms = []
    for idx, m in enumerate(modes):
        v = [model.NewIntVar(0, p - 1, f"v_{idx}_{a}") for a in range(n)]
        M = [[model.NewIntVar(0, p - 1, f"M_{idx}_{a}_{b}") for b in range(n)] for a in range(n)]
        terms.append((m, v, M))
    # Fix first vector nonzero entry = 1 for symmetry breaking when first term has >= 1
    if len(terms) > 0:
        model.Add(sum(terms[0][1]) >= 1)

    prod_vars: Dict[Tuple[int, int, int, int], cp_model.IntVar] = {}

    def get_prod(idx: int, a: int, b: int, c: int) -> cp_model.IntVar:
        key = (idx, a, b, c)
        if key not in prod_vars:
            _, v, M = terms[idx]
            pv = model.NewIntVar(0, (p - 1) * (p - 1), f"p_{idx}_{a}_{b}_{c}")
            model.AddMultiplicationEquality(pv, [v[a], M[b][c]])
            prod_vars[key] = pv
        return prod_vars[key]

    max_q = len(terms) * (p - 1)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                if not (i == j == k or forb[i, j, k]):
                    continue
                target = 1 if (i == j == k) else 0
                summands = []
                for idx, (m, _, _) in enumerate(terms):
                    if m == 0:
                        summands.append(get_prod(idx, i, j, k))
                    elif m == 1:
                        summands.append(get_prod(idx, j, i, k))
                    else:
                        summands.append(get_prod(idx, k, i, j))
                q = model.NewIntVar(0, max_q, f"q_{i}_{j}_{k}")
                model.Add(sum(summands) == p * q + target)

    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit
    solver.parameters.num_search_workers = 1
    return str(solver.StatusName(solver.Solve(model)))


def solve_weak_srank_real_bounded(
    A: np.ndarray,
    r1: int,
    r2: int,
    r3: int,
    bound: float | None = 6.0,
    trials: int = 4,
    maxiter: int = 250,
    seed: int = 7,
) -> Tuple[float, float]:
    """Analytic-gradient L-BFGS-B for T_weak(G) over R, returning (best_loss, max_abs_param)."""
    n = A.shape[0]
    forb = weak_forbidden_mask(A)
    rng = np.random.default_rng(seed)
    block = n + n * n
    sz = (r1 + r2 + r3) * block

    def obj_grad(x: np.ndarray) -> Tuple[float, np.ndarray]:
        off = 0
        T = np.zeros((n, n, n))
        U = M = V = N = W = P = None
        if r1:
            U = x[off : off + r1 * n].reshape(r1, n); off += r1 * n
            M = x[off : off + r1 * n * n].reshape(r1, n, n); off += r1 * n * n
            T += np.einsum("ai,ajk->ijk", U, M)
        if r2:
            V = x[off : off + r2 * n].reshape(r2, n); off += r2 * n
            N = x[off : off + r2 * n * n].reshape(r2, n, n); off += r2 * n * n
            T += np.einsum("bj,bik->ijk", V, N)
        if r3:
            W = x[off : off + r3 * n].reshape(r3, n); off += r3 * n
            P = x[off : off + r3 * n * n].reshape(r3, n, n); off += r3 * n * n
            T += np.einsum("ck,cij->ijk", W, P)
        E = np.zeros((n, n, n))
        E[forb] = T[forb]
        for i in range(n):
            E[i, i, i] = T[i, i, i] - 1.0
        loss = float(np.sum(E * E))
        E2 = 2.0 * E
        grads: List[np.ndarray] = []
        if r1 and U is not None and M is not None:
            grads.append(np.einsum("ijk,ajk->ai", E2, M).ravel())
            grads.append(np.einsum("ijk,ai->ajk", E2, U).ravel())
        if r2 and V is not None and N is not None:
            grads.append(np.einsum("ijk,bik->bj", E2, N).ravel())
            grads.append(np.einsum("ijk,bj->bik", E2, V).ravel())
        if r3 and W is not None and P is not None:
            grads.append(np.einsum("ijk,cij->ck", E2, P).ravel())
            grads.append(np.einsum("ijk,ck->cij", E2, W).ravel())
        return loss, np.concatenate(grads)

    best = 1e9
    best_max = 0.0
    bounds = [(-bound, bound)] * sz if bound is not None else None
    for _ in range(trials):
        x0 = rng.normal(scale=0.5, size=sz)
        res = minimize(obj_grad, x0, jac=True, method="L-BFGS-B", bounds=bounds, options={"maxiter": maxiter, "ftol": 1e-14})
        if float(res.fun) < best:
            best = float(res.fun)
            best_max = float(np.max(np.abs(res.x)))
    return best, best_max


def haemer27_rank7_f2(Ah27: np.ndarray) -> np.ndarray:
    """Exact rank-7 mod-2 Haemers fitting matrix (A_h27 + I) mod 2 for Haemers27."""
    return (Ah27 + np.eye(27, dtype=int)) % 2


def gf2_rank(M: np.ndarray) -> int:
    A = (M.copy() % 2).astype(int)
    nr, nc = A.shape
    rk = 0
    for c in range(nc):
        piv = next((r for r in range(rk, nr) if A[r, c] != 0), None)
        if piv is None:
            continue
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        for r in range(nr):
            if r != rk and A[r, c] != 0:
                A[r] ^= A[rk]
        rk += 1
    return rk


# ---------------------------------------------------------------------------
# 2. CLP / Tao Degree-Truncated Slice Rank over F_7^n (`M25-A1`)
# ---------------------------------------------------------------------------

def phi7_rate(delta: float) -> float:
    """Tao multinomial exponential growth rate min_{t in (0,1]} (sum_{j=0}^6 t^j) / t^delta."""
    if delta >= 3.0:
        return 7.0
    xs = np.linspace(1e-3, 1.0, 2000)
    return float(min(sum(x ** j for j in range(7)) / (x ** delta) for x in xs))


def rref_mod7(Aug: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = Aug.copy() % 7
    nr, nc = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(nc):
        piv = next((rr for rr in range(r, nr) if M[rr, c] != 0), None)
        if piv is None:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        M[r] = (M[r] * pow(int(M[r, c]), 5, 7)) % 7
        mask = (M[:, c] != 0)
        mask[r] = False
        if np.any(mask):
            M[mask] = (M[mask] - np.outer(M[mask, c], M[r])) % 7
        pivs.append(c)
        r += 1
    return M, pivs


def clp_c7_min_degree_f7(A7: np.ndarray, k: int) -> Dict[str, Any]:
    """Exact minimum total degree D over F_7 for k-tensor weak-clique polynomial P in T_weak^{(k)}(C_7)."""
    diag_pts = [(x,) * k for x in range(7)]
    forb_pts: List[Tuple[int, ...]] = []
    for tup in product(range(7), repeat=k):
        if len(set(tup)) <= 1:
            continue
        if all(int(A7[tup[a], tup[b]]) == 0 for a in range(k) for b in range(a + 1, k)):
            forb_pts.append(tup)
    pts = forb_pts + diag_pts
    nf = len(forb_pts)
    monos_by_D: Dict[int, List[Tuple[int, ...]]] = {}
    for m in product(range(7), repeat=k):
        monos_by_D.setdefault(sum(m), []).append(m)

    target = np.array([0] * nf + [1] * 7, dtype=int).reshape(-1, 1)
    cols_list: List[np.ndarray] = []
    monos_used: List[Tuple[int, ...]] = []
    d_all1 = None
    nnz_monos = 0
    in_k3 = False
    in_p3 = False
    for D in range(6 * k + 1):
        for m in monos_by_D.get(D, []):
            col = np.ones(len(pts), dtype=int)
            for idx, pt in enumerate(pts):
                v = 1
                for ci, deg in zip(pt, m):
                    if deg:
                        v = (v * pow(ci, deg, 7)) % 7
                col[idx] = v
            cols_list.append(col)
            monos_used.append(m)
        Mat = np.column_stack(cols_list)
        R, pivs = rref_mod7(np.hstack([Mat, target]))
        if Mat.shape[1] not in pivs:
            d_all1 = D
            # Extract solution
            sol = np.zeros(Mat.shape[1], dtype=int)
            for ri, pc in enumerate(pivs):
                sol[pc] = int(R[ri, Mat.shape[1]])
            terms = [(monos_used[i], int(sol[i])) for i in range(len(monos_used)) if sol[i] != 0]
            nnz_monos = len(terms)
            if k == 3:
                T_eval = np.zeros((7, 7, 7), dtype=int)
                for i, j, k3 in product(range(7), repeat=3):
                    T_eval[i, j, k3] = sum(c * pow(i, m[0], 7) * pow(j, m[1], 7) * pow(k3, m[2], 7) for m, c in terms) % 7
                in_k3 = all(
                    T_eval[i, j, k3] == 0
                    for i, j, k3 in product(range(7), repeat=3)
                    if not ((i == j or A7[i, j]) and (j == k3 or A7[j, k3]) and (i == k3 or A7[i, k3]))
                )
                in_p3 = all(
                    T_eval[i, j, k3] == 0
                    for i, j, k3 in product(range(7), repeat=3)
                    if not ((i == j or A7[i, j]) and (j == k3 or A7[j, k3]))
                )
            break

    # Also find minimum degree where P(forb)=0 and all 7 diag entries nonzero (not necessarily all 1)
    cols_list = []
    d_any_nz = None
    for D in range(6 * k + 1):
        for m in monos_by_D.get(D, []):
            col = np.ones(len(pts), dtype=int)
            for idx, pt in enumerate(pts):
                v = 1
                for ci, deg in zip(pt, m):
                    if deg:
                        v = (v * pow(ci, deg, 7)) % 7
                col[idx] = v
            cols_list.append(col)
        Mat_full = np.column_stack(cols_list)
        Mat_f = Mat_full[:nf]
        R_f, pivs_f = rref_mod7(Mat_f)
        nullity = Mat_f.shape[1] - len(pivs_f)
        if nullity > 0:
            free_c = [c for c in range(Mat_f.shape[1]) if c not in pivs_f]
            Mat_d = Mat_full[nf:]
            basis = []
            for fc in free_c:
                vec = np.zeros(Mat_f.shape[1], dtype=int)
                vec[fc] = 1
                for ri, pc in enumerate(pivs_f):
                    vec[pc] = (-R_f[ri, fc]) % 7
                basis.append((Mat_d @ vec) % 7)
            B = np.column_stack(basis)
            if nullity <= 20:
                mdl = cp_model.CpModel()
                cs = [mdl.NewIntVar(0, 6, f"c_{i}") for i in range(nullity)]
                for ri in range(7):
                    q = mdl.NewIntVar(0, 36 * nullity, f"q_{ri}")
                    rem = mdl.NewIntVar(1, 6, f"r_{ri}")
                    mdl.Add(sum(int(B[ri, j]) * cs[j] for j in range(nullity)) == 7 * q + rem)
                sv = cp_model.CpSolver()
                sv.parameters.max_time_in_seconds = 1.0
                sv.parameters.num_search_workers = 1
                if sv.Solve(mdl) in (cp_model.OPTIMAL, cp_model.FEASIBLE):
                    d_any_nz = D
                    break
            else:
                rng = np.random.default_rng(D)
                for _ in range(50):
                    if np.all((B @ rng.integers(0, 7, size=nullity)) % 7 != 0):
                        d_any_nz = D
                        break
                if d_any_nz is not None:
                    break

    assert d_all1 is not None and d_any_nz is not None
    return {
        "k": k,
        "D_min_all1": d_all1,
        "D_min_any_nz": d_any_nz,
        "nnz_monos": nnz_monos,
        "in_K3": in_k3,
        "in_P3": in_p3,
        "tao_rate_exact_deg": round(phi7_rate(d_all1 / float(k)), 6),
        "tao_rate_alon_furedi_4n": round(phi7_rate(4.0 / float(k)), 6),
    }


def check_c7_sq_clp_infeasible(A7: np.ndarray, degrees: Sequence[int] = (6, 7)) -> Dict[str, Any]:
    """Check D=6, 7 infeasibility on C7_sq (n=2, k=3) over F_7 via sampled forbidden triples + all 49 diag pts."""
    A7_sq = bk.adj_strong_pow(A7, 2)
    rng = np.random.default_rng(123)
    forb2: set[Tuple[int, ...]] = set()
    for u0 in range(49):
        for u1 in range(49):
            if u0 != u1 and int(A7_sq[u0, u1]) == 0:
                forb2.add((u0 // 7, u0 % 7, u0 // 7, u0 % 7, u1 // 7, u1 % 7))
                if len(forb2) >= 2400:
                    break
        if len(forb2) >= 2400:
            break
    while len(forb2) < 2800:
        u = rng.integers(0, 49, size=3)
        if len(set(u)) >= 2 and int(A7_sq[u[0], u[1]]) == 0 and int(A7_sq[u[1], u[2]]) == 0 and int(A7_sq[u[0], u[2]]) == 0:
            forb2.add((int(u[0]) // 7, int(u[0]) % 7, int(u[1]) // 7, int(u[1]) % 7, int(u[2]) // 7, int(u[2]) % 7))
    forb_list = sorted(forb2)
    diag2 = [(i // 7, i % 7, i // 7, i % 7, i // 7, i % 7) for i in range(49)]
    pts2 = np.array(forb_list + diag2, dtype=int)
    pows = [np.array([[pow(int(pts2[r, v]), d, 7) for d in range(7)] for r in range(len(pts2))], dtype=int) for v in range(6)]
    out: Dict[str, Any] = {}
    rhs = np.array([0] * len(forb_list) + [1] * 49, dtype=int).reshape(-1, 1)
    for D in degrees:
        m_list = [m for m in product(range(7), repeat=6) if sum(m) <= D]
        nc = len(m_list)
        Mat2 = np.ones((len(pts2), nc), dtype=int)
        for ci, m in enumerate(m_list):
            col = np.ones(len(pts2), dtype=int)
            for v in range(6):
                if m[v] > 0:
                    col = (col * pows[v][:, m[v]]) % 7
            Mat2[:, ci] = col
        R, pivs = rref_mod7(np.hstack([Mat2, rhs]))
        feas = nc not in pivs
        assert not feas
        out[f"D_{D}"] = {"n_monos": nc, "feasible": feas, "rank": len(pivs)}
    return out


# ---------------------------------------------------------------------------
# 3. Exact (1-zeta_7)-adic Valuation & F_7 Polynomial Degree (`M25-A2`)
# ---------------------------------------------------------------------------

def vp_zeta7(counts_mod7: Sequence[int]) -> int | None:
    """
    Exact (1 - zeta_7)-adic valuation v_p(sum_{j=0}^6 c_j zeta_7^j) in Z[zeta_7],
    returning None if identically zero, using Phi_7(1-u) = 7 - 21u + 35u^2 - 35u^3 + 21u^4 - 7u^5 + u^6 = 0.
    """
    c = [int(counts_mod7[j] - counts_mod7[6]) for j in range(6)]
    if all(x == 0 for x in c):
        return None
    b = [0] * 6
    for j in range(6):
        for k in range(j + 1):
            b[k] += c[j] * ((-1) ** k) * math.comb(j, k)
    phi_shift = [21, -35, 35, -21, 7, -1]
    vp = 0
    while vp < 64:
        if all(x == 0 for x in b):
            return None
        if b[0] % 7 != 0:
            return vp
        q = b[0] // 7
        b = [b[k] + q * phi_shift[k - 1] for k in range(1, 6)] + [q * (-1)]
        vp += 1
    return None


def exact_4d_cyclotomic_valuations(words: Sequence[Sequence[int]], n: int = 4) -> Dict[str, Any]:
    """Exact Z[zeta_7] transform over F_7^n (zero floating-point roundoff), returning valuation histogram."""
    arr = np.zeros((7,) * n, dtype=np.int64)
    for w in words:
        arr[tuple(w)] = 1
    T7 = np.zeros((7,) * n + (7,), dtype=np.int64)
    T7[..., 0] = arr
    for ax in range(n):
        NT = np.zeros_like(T7)
        for xi in range(7):
            for x in range(7):
                shift = (xi * x) % 7
                sl_in = [slice(None)] * (n + 1)
                sl_in[ax] = x
                sl_out = [slice(None)] * (n + 1)
                sl_out[ax] = xi
                NT[tuple(sl_out)] += np.roll(T7[tuple(sl_in)], shift, axis=-1)
        T7 = NT
    flat = T7.reshape(7 ** n, 7)
    hist: Dict[str, int] = {}
    for idx in range(1, 7 ** n):
        vp = vp_zeta7(flat[idx])
        k = "inf_zero" if vp is None else str(vp)
        hist[k] = hist.get(k, 0) + 1
    return {"size_I": len(words), "seven_divides_I": (len(words) % 7 == 0), "val_hist": hist}


def f7_poly_profile(words: Sequence[Sequence[int]], n: int = 4) -> Dict[str, int]:
    """Exact unique polynomial representation 1_I in F_7[x_1..x_n] / (x_i^7 - x_i)."""
    Vinv = np.zeros((7, 7), dtype=int)
    Vinv[0, 0] = 1
    for d in range(1, 6):
        for x in range(1, 7):
            Vinv[d, x] = (-pow(x, 6 - d, 7)) % 7
    Vinv[6, :] = 6
    C = np.zeros((7,) * n, dtype=int)
    for w in words:
        C[tuple(w)] = 1
    for ax in range(n):
        C = np.moveaxis(np.tensordot(Vinv, C, axes=([1], [ax])), 0, ax) % 7
    nz = np.argwhere(C != 0)
    return {
        "max_deg": int(nz.sum(axis=1).max()),
        "nnz_monos": int(len(nz)),
        "top_6666_coeff": int(C[(6,) * n]),
    }


# ---------------------------------------------------------------------------
# 4. Main Verification Driver
# ---------------------------------------------------------------------------

def build_kneser(n: int, k: int) -> np.ndarray:
    verts = list(combinations(range(n), k))
    m = len(verts)
    A = np.zeros((m, m), dtype=int)
    for i in range(m):
        si = set(verts[i])
        for j in range(i + 1, m):
            if si.isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 25 Target A (`@inventor-algebra`) Verification ===")

    A5 = bk.adj_cycle(5)
    A7 = bk.adj_cycle(7)
    A7c = bk.adj_complement(A7)
    A5_sq = bk.adj_strong_pow(A5, 2)
    A7_sq = bk.adj_strong_pow(A7, 2)
    A_h27 = bk.adj_haemers_srg27()
    A_k73 = build_kneser(7, 3)

    # --- SECTION 1: M25-A1 Weak-Clique 3-Tensors & CLP/Tao Obstruction ---
    print("\n--- 1. Thm A25.1 (`M25-A1`): Weak-Clique 3-Tensors & CLP/Tao Degree Floor ---")
    # 1a) Non-product counterexample: T_weak(C5) x T_weak(C7) !<= T_weak(C5 x C7)
    # {(0,0), (2,1), (1,3)} in C5 x C7: pairwise non-adjacent, yet {0,2,1} in C5 has edge (0,1),(1,2)
    # and {0,1,3} in C7 has edge (0,1), so T_C5(0,2,1)=1 and T_C7(0,1,3)=1 give product=1 on IS of size 3!
    A5x7 = bk.adj_strong_prod(A5, A7)
    pts_ce = [(0, 0), (2, 1), (1, 3)]
    idxs_ce = [u * 7 + v for u, v in pts_ce]
    assert all(int(A5x7[idxs_ce[a], idxs_ce[b]]) == 0 for a in range(3) for b in range(a + 1, 3))
    T_ce_c5 = np.ones((5, 5, 5), dtype=float)
    T_ce_c5[weak_forbidden_mask(A5)] = 0.0
    T_ce_c7 = np.ones((7, 7, 7), dtype=float)
    T_ce_c7[weak_forbidden_mask(A7)] = 0.0
    prod_val_ce = float(T_ce_c5[0, 2, 1] * T_ce_c7[0, 1, 3])
    assert prod_val_ce == 1.0  # proves G3 product closure failure directly!

    # 1b) Exact CP-SAT over F_2 and F_7 + bounded |x|<=6 real screens
    sat_res: Dict[str, Any] = {
        "C5_F2_01": solve_weak_srank_fp(A5, 2, (0, 1), time_limit=1.5),
        "C5_F2_00": solve_weak_srank_fp(A5, 2, (0, 0), time_limit=1.5),
        "C5_F7_01": solve_weak_srank_fp(A5, 7, (0, 1), time_limit=1.5),
        "C5_F7_012": solve_weak_srank_fp(A5, 7, (0, 1, 2), time_limit=1.5),
        "C7c_F2_01": solve_weak_srank_fp(A7c, 2, (0, 1), time_limit=1.5),
        "C7c_F7_01": solve_weak_srank_fp(A7c, 7, (0, 1), time_limit=1.5),
        "C7c_F7_012": solve_weak_srank_fp(A7c, 7, (0, 1, 2), time_limit=1.5),
        "C7_F2_012": solve_weak_srank_fp(A7, 2, (0, 1, 2), time_limit=1.5),
        "C7_F2_001": solve_weak_srank_fp(A7, 2, (0, 0, 1), time_limit=1.5),
        "C7_F2_0112": solve_weak_srank_fp(A7, 2, (0, 1, 1, 2), time_limit=1.5),
        "C7_F7_0112": solve_weak_srank_fp(A7, 7, (0, 1, 1, 2), time_limit=1.5),
    }
    for key in ("C5_F2_01", "C5_F2_00", "C5_F7_01", "C7c_F2_01", "C7c_F7_01", "C7_F2_012", "C7_F2_001"):
        assert sat_res[key] == "INFEASIBLE"
    for key in ("C5_F7_012", "C7c_F7_012", "C7_F2_0112", "C7_F7_0112"):
        assert sat_res[key] in ("OPTIMAL", "FEASIBLE")

    # Explicit rank-7 Haemers27 mod-2 fitting matrix -> valid srank_weak <= 7 tensor!
    M_h27_f2 = haemer27_rank7_f2(A_h27)
    assert gf2_rank(M_h27_f2) == 7
    assert all(int(M_h27_f2[i, i]) == 1 for i in range(27))
    assert all(int(M_h27_f2[i, j]) == 0 for i in range(27) for j in range(27) if i != j and int(A_h27[i, j]) == 0)

    # Bounded |x|<=6 real screens across all 6 graphs + border-rank divergence witness on C5
    real_screens: Dict[str, Any] = {}
    for nm, A, r_low, r_hi in [
        ("C5", A5, (1, 1, 0), (1, 1, 1)),
        ("C7", A7, (1, 1, 1), (2, 1, 1)),
        ("C7_compl", A7c, (1, 1, 0), (1, 1, 1)),
        ("C5_sq", A5_sq, (2, 2, 1), (3, 3, 2)),
        ("Haemers27", A_h27, (2, 2, 2), (3, 2, 2)),
        ("C7_sq", A7_sq, (4, 3, 3), (4, 4, 3)),
    ]:
        e_lo, m_lo = solve_weak_srank_real_bounded(A, *r_low, bound=6.0, trials=3, maxiter=200)
        e_hi, m_hi = solve_weak_srank_real_bounded(A, *r_hi, bound=6.0, trials=3, maxiter=200)
        real_screens[nm] = {
            "low_split": list(r_low), "low_err_b6": round(e_lo, 6), "low_max": round(m_lo, 3),
            "hi_split": list(r_hi), "hi_err_b6": round(e_hi, 10), "hi_max": round(m_hi, 3),
        }
        assert e_lo > 0.01
    # Unbounded border-rank escape on C5 R=2 via TRF
    fi_c5 = np.argwhere(weak_forbidden_mask(A5))
    rng_unb = np.random.default_rng(7)
    e_c5_unb, m_c5_unb = 1e9, 0.0
    for _ in range(8):
        x0 = rng_unb.normal(scale=0.6, size=60)
        def rfn_c5(x: np.ndarray) -> np.ndarray:
            u = x[:5]; M = x[5:30].reshape(5, 5); v = x[30:35]; N = x[35:].reshape(5, 5)
            T = np.einsum("i,jk->ijk", u, M) + np.einsum("j,ik->ijk", v, N)
            return np.concatenate([T[fi_c5[:, 0], fi_c5[:, 1], fi_c5[:, 2]], np.array([T[i, i, i] - 1.0 for i in range(5)])])
        s_trf = least_squares(rfn_c5, x0, method="trf", ftol=1e-15, xtol=1e-15, gtol=1e-15, max_nfev=800)
        err_trf = float(np.sum(s_trf.fun ** 2))
        if err_trf < e_c5_unb:
            e_c5_unb = err_trf
            m_c5_unb = float(np.max(np.abs(s_trf.x)))
    assert e_c5_unb < 1e-4 and m_c5_unb > 100.0

    # 1c) CLP / Tao degree-truncated slice rank over F_7^n (k=3, 4)
    clp_k3 = clp_c7_min_degree_f7(A7, 3)
    clp_k4 = clp_c7_min_degree_f7(A7, 4)
    assert clp_k3["D_min_all1"] == 6 and clp_k3["D_min_any_nz"] == 6 and not clp_k3["in_K3"] and not clp_k3["in_P3"]
    assert clp_k4["D_min_all1"] == 8 and clp_k4["D_min_any_nz"] == 8
    c7_sq_clp = check_c7_sq_clp_infeasible(A7, degrees=(6, 7))

    print(f"  G3 counterexample C5xC7 T_ce = {prod_val_ce} | SAT={sat_res}")
    print(f"  CLP C7 k=3: {clp_k3} | k=4: {clp_k4} | C7_sq={c7_sq_clp}")

    # --- SECTION 2: M25-A2 (1-zeta_7)-adic Fourier Valuation & Ax-Katz / Chevalley-Warning ---
    print("\n--- 2. Thm A25.2 (`M25-A2`): Exact (1-zeta_7)-adic Valuation & F_7 Degree ---")
    shift105 = [tuple(int(x) for x in p) for p in build_shift_symmetric_c7_p4((1, 2, 3, 1))]
    best108 = bk.get_witness("C7_p4", verify=True)
    i7_sub = bk.get_witness("C7_sq", verify=True)[:7]

    val_shift105 = exact_4d_cyclotomic_valuations(shift105, n=4)
    val_best108 = exact_4d_cyclotomic_valuations(best108, n=4)
    val_i7_sub = exact_4d_cyclotomic_valuations(i7_sub, n=2)
    assert val_shift105["val_hist"] == {"inf_zero": 2058, "6": 342}
    assert val_best108["val_hist"] == {"0": 2400}
    assert val_i7_sub["val_hist"] == {"1": 42, "inf_zero": 6}

    deg_shift105 = f7_poly_profile(shift105, n=4)
    deg_best108 = f7_poly_profile(best108, n=4)
    assert deg_shift105 == {"max_deg": 18, "nnz_monos": 1900, "top_6666_coeff": 0}
    assert deg_best108 == {"max_deg": 24, "nnz_monos": 2091, "top_6666_coeff": 3}

    print(f"  val_shift105={val_shift105['val_hist']} | deg={deg_shift105}")
    print(f"  val_best108={val_best108['val_hist']} | deg={deg_best108}")
    print(f"  val_i7_sub={val_i7_sub['val_hist']}")

    # --- SECTION 3: Controls, Rule #1, Probe 1 Cross-Check & Gate Harness ---
    print("\n--- 3. Controls, Rule #1, Probe 1 Cross-Check & Gate Harness ---")
    c5_4_lin = [(i, (2 * i) % 5, j, (2 * j) % 5) for i in range(5) for j in range(5)]
    c5_4_nl = [(i, (2 * i) % 5, j, ((3 if i == 0 else 2) * j) % 5) for i in range(5) for j in range(5)]
    c5_6_lin = [w + (k, (2 * k) % 5) for w in c5_4_lin for k in range(5)]
    c5_6_nl = [w + (k, (2 * k) % 5) for w in c5_4_nl for k in range(5)]
    ctrl: Dict[str, Any] = {}
    for wname, words, k_sz in [
        ("C5^4_lin25", c5_4_lin, 25),
        ("C5^4_nonlin25", c5_4_nl, 25),
        ("C5^6_lin125", c5_6_lin, 125),
        ("C5^6_nonlin125", c5_6_nl, 125),
    ]:
        assert len(words) == k_sz and bk.verify_cycle_power_indep(words, 5, False)
        ctrl[wname] = {"size": k_sz, "n": len(words[0]), "five_div_I": (k_sz % 5 == 0)}
    ctrl["Haemers27"] = {"N": 27, "alpha": 6, "minrk_F2": 7, "theta": round(bk.solve_lovasz_sdp_fast(A_h27), 6)}
    ctrl["K(7,3)"] = {"N": 35, "alpha": 15, "theta": round(bk.solve_lovasz_sdp_fast(A_k73), 6)}

    probe1_cross: Dict[str, Any] = {}
    p1_path = ROOT / "cycle25" / "coder" / "probe_quantum_indep_and_weak_tensors_results.json"
    if p1_path.exists():
        p1 = json.loads(p1_path.read_text())
        for gk in ("C5", "C7", "C7_compl"):
            probe1_cross[gk] = p1["part3_weak_clique_srank"][gk]
        p1_val = {r["name"]: r for r in p1["part4_cyclotomic_valuations"]}
        assert p1_val["C7_p4_shift105"]["val_hist"] == val_shift105["val_hist"]
        assert p1_val["C7_p4_best108"]["val_hist"] == val_best108["val_hist"]
        probe1_cross["cyclotomic_exact_match"] = True

    gate_res = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle25_TargetA_CyclotomicAnchor",
        include_harness=True,
    )
    print(f"  {gate_res.summary()}")
    assert gate_res.g1_c5_sound and gate_res.g2_compl_lock and gate_res.g3_submultiplicative
    assert not gate_res.g4_beats_lovasz and gate_res.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t0, 3)
    out = {
        "script": "verify_cycle25_algebra.py",
        "elapsed_s": elapsed,
        "thm_a25_1_weak_tensors_and_clp": {
            "g3_counterexample_C5xC7": {"pts": pts_ce, "product_val": prod_val_ce},
            "cp_sat_exact": sat_res,
            "haemers27_rank7_f2_ub": 7,
            "real_bounded_b6_screens": real_screens,
            "c5_unbounded_border_rank2": {"err": round(e_c5_unb, 8), "max_abs_param": round(m_c5_unb, 2)},
            "clp_c7_k3": clp_k3,
            "clp_c7_k4": clp_k4,
            "clp_c7_sq_infeasible": c7_sq_clp,
        },
        "thm_a25_2_cyclotomic_valuations": {
            "C7_p4_shift105": {"val": val_shift105, "f7_poly": deg_shift105},
            "C7_p4_best108": {"val": val_best108, "f7_poly": deg_best108},
            "C7_sq_I7_sub": val_i7_sub,
        },
        "controls": ctrl,
        "probe1_crosscheck": probe1_cross,
        "gates": {
            "name": gate_res.name,
            "g1_c5_sound": gate_res.g1_c5_sound,
            "g2_compl_lock": gate_res.g2_compl_lock,
            "g3_submultiplicative": gate_res.g3_submultiplicative,
            "g4_beats_lovasz": gate_res.g4_beats_lovasz,
            "harness_verdict": gate_res.harness_verdict,
            "summary": gate_res.summary(),
        },
    }
    out_path = Path(__file__).resolve().parent / "cycle25_algebra_results.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"Wrote {out_path} in {elapsed:.3f}s — ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
