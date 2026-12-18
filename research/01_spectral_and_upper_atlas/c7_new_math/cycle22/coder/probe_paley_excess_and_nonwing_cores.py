#!/usr/bin/env python3
"""
probe_paley_excess_and_nonwing_cores.py — Cycle 22 `@lab-coder` Probe 2 (Targets B & C)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Exact CP-SAT alpha(Paley(53)), alpha(Paley(73)), and C7 x Paley(53) (371 vtx, R=24 -> 3.29665).
2. Legendre / Lovasz-umbrella warm-started I_alpha-locked VarNuc-Schur homotopy baselines on:
   - Solo Paley(13, 17, 37, 41) near ceil(sqrt(p)),
   - Catalytic C7 x Paley(37) (R=20), C7 x Paley(41) (R=21), C7 x Paley(53) (R=24).
3. Strictly budgeted (<= 2.5s/branch) I_5 disjunctive 4+1 block-excess F_2 PySAT screen on
   C7 x Paley(41) R=21 (Case A: 4+4+4+4+4+1 residual; Case B: 5+4+4+4+4 blocks t*=0..4).
4. Non-wing bipartite asymmetric closed-clique 3-tensor Clarabel rho_supp & Tucker feasibility
   screens on C5_sq (r=6..8) and C7_sq (r=12..14).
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

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_CODER = ROOT / "cycle18" / "coder"
CYCLE19_CODER = ROOT / "cycle19" / "coder"
CYCLE21_ALG = ROOT / "cycle21" / "algebra"
CYCLE21_CODER = ROOT / "cycle21" / "coder"
OUT_JSON = ROOT / "cycle22" / "coder" / "probe_paley_excess_and_nonwing_cores_results.json"

for _p in (ROOT, CYCLE18_CODER, CYCLE19_CODER, CYCLE21_ALG, CYCLE21_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_catalytic_and_quaternion_minrk import paley_graph  # noqa: E402
from probe_slicetensor_and_blowup_m2 import solve_rho_supp  # noqa: E402
from probe_subspace_polymatroid_and_catalysts import cpsat_alpha_product_tight  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Exact Alpha for Paley(53, 73) via Vertex-Transitivity + Clique Cuts
# ---------------------------------------------------------------------------

def exact_alpha_paley(p: int, timeout: float = 3.5) -> Dict[str, Any]:
    """Certify alpha(Paley(p)) with v0=0 fixed + random greedy maximal clique cuts."""
    t0 = time.perf_counter()
    Ap = paley_graph(p)
    m = cp_model.CpModel()
    x = [m.NewBoolVar(f"x_{i}") for i in range(p)]
    m.Add(x[0] == 1)
    rem = [j for j in range(1, p) if int(Ap[0, j]) == 0]
    for j in range(1, p):
        if int(Ap[0, j]) == 1:
            m.Add(x[j] == 0)
    for i1 in range(len(rem)):
        u = rem[i1]
        for i2 in range(i1 + 1, len(rem)):
            v = rem[i2]
            if int(Ap[u, v]) == 1:
                m.Add(x[u] + x[v] <= 1)
    rng = np.random.default_rng(22 + p)
    seen = set()
    for seed in rem:
        for _ in range(3):
            clq = [seed]
            cand = [w for w in rem if w != seed and int(Ap[seed, w]) == 1]
            rng.shuffle(cand)
            for w in cand:
                if all(int(Ap[w, u]) == 1 for u in clq):
                    clq.append(w)
            if len(clq) >= 3:
                fz = frozenset(clq)
                if fz not in seen:
                    seen.add(fz)
                    m.Add(sum(x[u] for u in clq) <= 1)
    m.Maximize(sum(x))
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = timeout
    st = s.solve(m)
    iset = [i for i in range(p) if s.Value(x[i]) == 1] if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else []
    assert bk.verify_indep_graph(Ap, iset)
    return {
        "p": int(p),
        "alpha_lb": len(iset),
        "alpha_ub": int(round(s.BestObjectiveBound())),
        "status": s.StatusName(st),
        "theta": round(math.sqrt(float(p)), 6),
        "iset": iset,
        "time_s": round(time.perf_counter() - t0, 3),
    }


# ---------------------------------------------------------------------------
# 2. Legendre-Warm VarNuc-Schur Baselines on Solo Paley & C7 x Paley
# ---------------------------------------------------------------------------

def legendre_warm_schur_fit(A: np.ndarray, iset: Sequence[int], R: int, M_lov: np.ndarray, maxiter: int = 55) -> Dict[str, Any]:
    """
    I_alpha-locked Schur-complement L-BFGS-B warm-started from SVD of Lovasz/Legendre
    umbrella Schur complement S_lov = M_JJ - M_JI M_II^{-1} M_IJ.
    """
    t0 = time.perf_counter()
    N = A.shape[0]
    k = len(iset)
    iset_s = set(iset)
    rem = np.array([v for v in range(N) if v not in iset_s], dtype=int)
    nr = len(rem)

    # Extract Schur complement from M_lov (which already satisfies M_II = I_k on independent set I!)
    M_II = M_lov[np.ix_(iset, iset)]
    M_IJ = M_lov[np.ix_(iset, rem)]
    M_JI = M_lov[np.ix_(rem, iset)]
    M_JJ = M_lov[np.ix_(rem, rem)]
    # In Lovasz umbrella M_lov, M_II = I_k, M_JI = U_J_anchor (nonzero only on N(x) cap I!)
    S_lov = M_JJ - M_JI @ np.linalg.solve(M_II, M_IJ)
    U_s, s_vals, Vt_s = np.linalg.svd(S_lov, full_matrices=False)
    d_res = max(0, R - k)
    sq_s = np.sqrt(np.maximum(0.0, s_vals[:d_res])) if d_res > 0 else np.zeros(0)

    mask = np.ones((nr, R), dtype=np.float64)
    for i, x in enumerate(rem):
        for c, a in enumerate(iset):
            if int(A[x, a]) == 0:
                mask[i, c] = 0.0

    U0 = np.zeros((nr, R), dtype=np.float64)
    W0 = np.zeros((nr, R), dtype=np.float64)
    U0[:, :k] = M_JI * mask[:, :k]
    W0[:, :k] = M_IJ.T * mask[:, :k]
    if d_res > 0 and len(sq_s) > 0:
        rk_use = min(d_res, len(sq_s))
        U0[:, k : k + rk_use] = U_s[:, :rk_use] * sq_s[None, :rk_use]
        W0[:, k : k + rk_use] = Vt_s[:rk_use, :].T * sq_s[None, :rk_use]

    A_rem = A[np.ix_(rem, rem)]
    ne_mask = (1.0 - A_rem).astype(np.float64)
    np.fill_diagonal(ne_mask, 0.0)
    I_nr = np.eye(nr, dtype=np.float64)

    x0 = np.concatenate([U0.ravel(), W0.ravel()])
    sz = nr * R

    def fg(vec: np.ndarray) -> Tuple[float, np.ndarray]:
        U = vec[:sz].reshape(nr, R) * mask
        W = vec[sz:].reshape(nr, R) * mask
        M = U @ W.T
        diff_d = (M - I_nr) * I_nr
        diff_ne = M * ne_mask
        loss = 0.5 * float(np.sum(diff_d * diff_d) + np.sum(diff_ne * diff_ne)) + 1e-8 * float(np.sum(U * U) + np.sum(W * W))
        G = diff_d + diff_ne
        gU = (G @ W + 2e-8 * U) * mask
        gW = (G.T @ U + 2e-8 * W) * mask
        return loss, np.concatenate([gU.ravel(), gW.ravel()])

    res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
    Uf = res.x[:sz].reshape(nr, R) * mask
    Wf = res.x[sz:].reshape(nr, R) * mask
    Mf = Uf @ Wf.T
    frob = math.sqrt(float(np.sum(((Mf - I_nr) * I_nr) ** 2) + np.sum((Mf * ne_mask) ** 2)))
    mx = float(max(np.max(np.abs(np.diag(Mf) - 1.0)), np.max(np.abs(Mf * ne_mask))))
    return {"N": int(N), "k": int(k), "R": int(R), "frob_defect": round(frob, 5), "max_err": round(mx, 5), "time_s": round(time.perf_counter() - t0, 3)}


def paley_lovasz_matrix(p: int) -> np.ndarray:
    """Exact rank-(p+1)/2 Lovasz umbrella matrix M_lov = I + 2/(sqrt(p)+1) * A_P for Paley(p)."""
    Ap = paley_graph(p).astype(np.float64)
    return np.eye(p, dtype=np.float64) + (2.0 / (math.sqrt(float(p)) + 1.0)) * Ap


# ---------------------------------------------------------------------------
# 3. Disjunctive I_5 Block-Excess (4+1) F_2 PySAT on C7 x Paley(41) R=21
# ---------------------------------------------------------------------------

def pysat_f2_i5_r21_disjunctive(P41: np.ndarray, I5: Sequence[int], time_cap_branch: float = 2.0) -> Dict[str, Any]:
    """
    Disjunctive I_5 block-excess decomposition for R = 21 on C7 x Paley(41):
      Since each C7 x {a_t} (t=0..4) requires rank >= 4 (Thm P21.1), R=21 forces EITHER:
        * Case A (4+4+4+4+4 + 1): all 5 blocks have rank 4 (with I_3={0,2,4} locked in each) + 1 global residual col!
        * Case B_t (t=0..4): block t has rank 5 (I_3 locked + 2 extra cols inside block t), other 4 blocks rank 4, 0 global cols!
    """
    t0 = time.perf_counter()
    A7 = bk.adj_cycle(7)
    A_prod = bk.adj_strong_prod(A7, P41)
    I3 = [0, 2, 4]
    fixed = {x * 41 + at: 4 * t + ci for t, at in enumerate(I5) for ci, x in enumerate(I3)}

    def solve_branch(mode: str, t_extra: int | None) -> Dict[str, Any]:
        tb0 = time.perf_counter()
        sv = Solver(name="cadical195")
        top = 0

        def nv() -> int:
            nonlocal top
            top += 1
            return top

        def add_xor(lits: List[int], rhs: int) -> None:
            if not lits:
                if rhs == 1:
                    sv.add_clause([])
                return
            if len(lits) == 1:
                sv.add_clause([lits[0]] if rhs == 1 else [-lits[0]])
                return
            if len(lits) == 2:
                a, b = lits
                if rhs == 0:
                    sv.add_clause([-a, b]); sv.add_clause([a, -b])
                else:
                    sv.add_clause([a, b]); sv.add_clause([-a, -b])
                return
            idx = 0
            cur = lits[0]
            while idx + 2 < len(lits):
                a, b = lits[idx + 1], lits[idx + 2]
                z = nv()
                sv.add_clause([-cur, -a, -b, z]); sv.add_clause([-cur, a, b, z])
                sv.add_clause([cur, -a, b, z]); sv.add_clause([cur, a, -b, z])
                sv.add_clause([cur, a, b, -z]); sv.add_clause([cur, -a, -b, -z])
                sv.add_clause([-cur, a, -b, -z]); sv.add_clause([-cur, -a, b, -z])
                cur = z
                idx += 2
            if idx + 1 < len(lits):
                b = lits[idx + 1]
                if rhs == 0:
                    sv.add_clause([-cur, b]); sv.add_clause([cur, -b])
                else:
                    sv.add_clause([cur, b]); sv.add_clause([-cur, -b])
            else:
                sv.add_clause([cur] if rhs == 1 else [-cur])

        rest: List[int] = []
        allowed: Dict[int, List[int]] = {}
        U: Dict[int, Dict[int, int]] = {}
        W: Dict[int, Dict[int, int]] = {}
        for i in range(7):
            for b in range(41):
                v = i * 41 + b
                if v in fixed:
                    continue
                rest.append(v)
                cols: List[int] = []
                for t, at in enumerate(I5):
                    if b == at or int(P41[b, at]) == 1:
                        for ci, x in enumerate(I3):
                            if i == x or int(A7[i, x]) == 1:
                                cols.append(4 * t + ci)
                        cols.append(4 * t + 3)
                        if mode == "B" and t == t_extra:
                            cols.append(20)
                if mode == "A":
                    cols.append(20)
                allowed[v] = cols
                U[v] = {c: nv() for c in cols}
                W[v] = {c: nv() for c in cols}
                ps = []
                for c in cols:
                    p = nv()
                    sv.add_clause([-p, U[v][c]])
                    sv.add_clause([-p, W[v][c]])
                    sv.add_clause([p, -U[v][c], -W[v][c]])
                    ps.append(p)
                add_xor(ps, 1)

        rest.sort(key=lambda v: len(allowed[v]))
        for idx1 in range(len(rest)):
            vi = rest[idx1]
            cs = set(allowed[vi])
            for idx2 in range(idx1 + 1, len(rest)):
                vj = rest[idx2]
                if int(A_prod[vi, vj]) == 0:
                    com = sorted(cs & set(allowed[vj]))
                    if not com:
                        continue
                    for a, b in ((vi, vj), (vj, vi)):
                        ps = []
                        for c in com:
                            p = nv()
                            sv.add_clause([-p, U[a][c]])
                            sv.add_clause([-p, W[b][c]])
                            sv.add_clause([p, -U[a][c], -W[b][c]])
                            ps.append(p)
                        add_xor(ps, 0)

        sat: bool | None = None
        while time.perf_counter() - tb0 < time_cap_branch:
            sv.conf_budget(1000)
            sat = sv.solve_limited()
            if sat is not None:
                break
        sv.delete()
        lbl = "SAT" if sat is True else ("UNSAT" if sat is False else "UNKNOWN(budget)")
        return {"vars": top, "status": lbl, "time_s": round(time.perf_counter() - tb0, 3)}

    branches: Dict[str, Any] = {"CaseA_4x5_plus_1": solve_branch("A", None)}
    for t_e in range(5):
        branches[f"CaseB_t{t_e}"] = solve_branch("B", t_e)
    return {"R": 21, "branches": branches, "time_s": round(time.perf_counter() - t0, 3)}


# ---------------------------------------------------------------------------
# 4. Non-Wing Bipartite Asymmetric 3-Tensor Cores on C5_sq & C7_sq
# ---------------------------------------------------------------------------

def nonwing_bipartite_core_screen(A: np.ndarray, name: str, r: int, split_k: int, maxiter: int = 55) -> Dict[str, Any]:
    """
    Test non-wing bipartite asymmetric core support Phi in [r]^3:
      Phi = ({0..split_k-1} x [r] x [r])_sparse? No: a bipartite partition
      Phi = ([split_k] x [r-2] x [r]) union (([r] - [split_k]) x [r] x [r-2])?
      Actually test a genuine non-wing structured support (block-bipartite cross:
      A1 x B1 x C1 union A2 x B2 x C2 union bridge, avoiding corner wing) ->
      evaluate BOTH exact Clarabel rho_supp(Phi) AND closed-clique L-BFGS-B feasibility!
    """
    N = A.shape[0]
    B = (A + np.eye(N, dtype=int)) > 0
    clq_3 = B[:, :, None] & B[:, None, :] & B[None, :, :]
    diag_3 = np.zeros((N, N, N), dtype=bool)
    idx = np.arange(N)
    diag_3[idx, idx, idx] = True
    cons_mask = diag_3 | (~clq_3)
    target = diag_3.astype(np.float64)

    # Build non-wing bipartite asymmetric support Phi in [r]^3:
    # Mode 0 split: A1 = [0..split_k-1], A2 = [split_k..r-1]
    # On A1: connect to (B1=[0..r-3], C_all); on A2: connect to (B2=[split_k-1..r-1], C2=[0..r-2])
    supp_mask = np.zeros((r, r, r), dtype=bool)
    b1 = max(2, r - 2)
    c2 = max(2, r - 2)
    supp_mask[:split_k, :b1, :] = True
    supp_mask[split_k:, max(0, split_k - 2) :, :c2] = True
    phi = np.argwhere(supp_mask)
    st = solve_rho_supp(phi, 3, r)

    rng = np.random.default_rng(22 + N + r + split_k)
    _, V_eig = np.linalg.eigh(A.astype(np.float64))
    U0 = V_eig[:, -r:].copy() + 0.1 * rng.normal(size=(N, r))
    V0 = V_eig[:, -r:].copy() + 0.1 * rng.normal(size=(N, r))
    W0 = V_eig[:, -r:].copy() + 0.1 * rng.normal(size=(N, r))
    C0 = np.where(supp_mask, 0.2 * rng.normal(size=(r, r, r)), 0.0)

    nu = N * r
    x0 = np.concatenate([U0.ravel(), V0.ravel(), W0.ravel(), C0.ravel()])

    def fg(vec: np.ndarray) -> Tuple[float, np.ndarray]:
        U = vec[:nu].reshape(N, r)
        V = vec[nu : 2 * nu].reshape(N, r)
        W = vec[2 * nu : 3 * nu].reshape(N, r)
        C = np.where(supp_mask, vec[3 * nu :].reshape(r, r, r), 0.0)
        T1 = np.tensordot(U, C, axes=([1], [0]))
        T2 = np.einsum("xbc,yb->xyc", T1, V)
        T_xyz = T2 @ W.T
        R = np.where(cons_mask, T_xyz - target, 0.0)
        sq = 0.5 * float(np.sum(R * R)) + 1e-6 * float(np.sum(C * C))
        gW = np.einsum("xyz,xyc->zc", R, T2)
        G2 = R @ W
        gV = np.einsum("xyc,xbc->yb", G2, T1)
        G1 = np.einsum("xyc,yb->xbc", G2, V)
        gU = np.einsum("xbc,abc->xa", G1, C)
        gC = np.where(supp_mask, np.tensordot(U, G1, axes=([0], [0])) + 2e-6 * C, 0.0)
        return sq, np.concatenate([gU.ravel(), gV.ravel(), gW.ravel(), gC.ravel()])

    res = minimize(fg, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter})
    vec = res.x
    Uf, Vf, Wf = vec[:nu].reshape(N, r), vec[nu : 2 * nu].reshape(N, r), vec[2 * nu : 3 * nu].reshape(N, r)
    Cf = np.where(supp_mask, vec[3 * nu :].reshape(r, r, r), 0.0)
    T_rec = np.einsum("xbc,yb->xyc", np.tensordot(Uf, Cf, axes=([1], [0])), Vf) @ Wf.T
    max_err = float(np.max(np.abs(np.where(cons_mask, T_rec - target, 0.0))))
    return {
        "graph": name,
        "r": int(r),
        "split_k": int(split_k),
        "phi_M": int(len(phi)),
        "rho_supp": round(st["rho_supp"], 6),
        "dual_ub": round(st["dual_ub"], 6),
        "max_cons_err": round(max_err, 6),
        "feasible": bool(max_err < 1e-4),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_paley_excess_and_nonwing_cores.py — Cycle 22 Probe 2 (Targets B & C)")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A5_sq, A7, A7_sq = std["C5_sq"], std["C7"], std["C7_sq"]

    # ------------------------------------------------------------------
    # 1. Exact alpha(Paley(53)), alpha(Paley(73)), & C7 x Paley(53)
    # ------------------------------------------------------------------
    print("\n--- 1. Exact Alpha Certification on Paley(53, 73) & C7 x Paley(53) (371) ---")
    p53_a = exact_alpha_paley(53, timeout=3.0)
    p73_a = exact_alpha_paley(73, timeout=3.0)
    Ap53 = paley_graph(53)
    c7p53_a = cpsat_alpha_product_tight(A7, Ap53, timeout=3.0)
    print(f"  Paley(53): alpha in [{p53_a['alpha_lb']}, {p53_a['alpha_ub']}] ({p53_a['status']}, th={p53_a['theta']}, {p53_a['time_s']}s)")
    print(f"  Paley(73): alpha in [{p73_a['alpha_lb']}, {p73_a['alpha_ub']}] ({p73_a['status']}, th={p73_a['theta']}, {p73_a['time_s']}s)")
    print(f"  C7 x Paley(53) (371, R=24->3.29665): alpha in [{c7p53_a['alpha_lb']}, {c7p53_a['alpha_ub']}] ({c7p53_a['status']}, {c7p53_a['time_s']}s)")

    # ------------------------------------------------------------------
    # 2. Legendre-Warm VarNuc-Schur Baselines on Solo Paley & C7 x Paley
    # ------------------------------------------------------------------
    print("\n--- 2. Legendre-Warm VarNuc-Schur Baselines (Solo Paley & C7 x Paley) ---")
    solo_vn: List[Dict[str, Any]] = []
    for p, r_try in [(13, 4), (17, 5), (37, 7), (41, 7)]:
        Ap = paley_graph(p)
        ap_solo = exact_alpha_paley(p, timeout=1.5)
        M_lov_p = paley_lovasz_matrix(p)
        vr = legendre_warm_schur_fit(Ap, ap_solo["iset"], R=r_try, M_lov=M_lov_p, maxiter=55)
        vr["p"] = p
        solo_vn.append(vr)
        print(f"  Paley({p:2d}) (alpha={vr['k']}, R={r_try}, theta={math.sqrt(p):.3f}): frob={vr['frob_defect']} max_err={vr['max_err']} ({vr['time_s']}s)")

    M_lov_c7 = np.eye(7, dtype=np.float64) + (1.0 / (2.0 * math.cos(math.pi / 7.0))) * A7.astype(np.float64)
    prod_vn: List[Dict[str, Any]] = []
    for p, rk in [(37, 20), (41, 21), (53, 24)]:
        Ap = paley_graph(p)
        A_prod = bk.adj_strong_prod(A7, Ap)
        ares = cpsat_alpha_product_tight(A7, Ap, timeout=2.0)
        M_lov_prod = np.kron(M_lov_c7, paley_lovasz_matrix(p))
        vr = legendre_warm_schur_fit(A_prod, ares["iset"], R=rk, M_lov=M_lov_prod, maxiter=55)
        vr["name"] = f"C7xPaley({p})"
        prod_vn.append(vr)
        print(f"  {vr['name']:12s} (N={vr['N']}, k={vr['k']}, R={rk}): frob={vr['frob_defect']} max_err={vr['max_err']} ({vr['time_s']}s)")

    # ------------------------------------------------------------------
    # 3. I_5 Disjunctive 4+1 Block-Excess F_2 PySAT on C7 x Paley(41) R=21
    # ------------------------------------------------------------------
    print("\n--- 3. I_5 Disjunctive 4+1 Block-Excess F_2 PySAT on C7 x Paley(41) R=21 ---")
    Ap41 = paley_graph(41)
    I5_p41 = exact_alpha_paley(41, timeout=1.5)["iset"]
    r21_disj = pysat_f2_i5_r21_disjunctive(Ap41, I5_p41, time_cap_branch=1.8)
    print(f"  C7 x Paley(41) R=21 ({r21_disj['time_s']}s): { {k: (v['status'], v['time_s']) for k, v in r21_disj['branches'].items()} }")

    # ------------------------------------------------------------------
    # 4. Non-Wing Bipartite Asymmetric 3-Tensor Cores (C5_sq, C7_sq)
    # ------------------------------------------------------------------
    print("\n--- 4. Non-Wing Bipartite Asymmetric 3-Tensor Cores (Clarabel rho_supp & Feasibility) ---")
    nw_rows: List[Dict[str, Any]] = []
    for gnm, Ag, r_val, sk in [
        ("C5_sq", A5_sq, 6, 2),
        ("C5_sq", A5_sq, 7, 3),
        ("C5_sq", A5_sq, 8, 3),
        ("C7_sq", A7_sq, 12, 4),
        ("C7_sq", A7_sq, 13, 5),
        ("C7_sq", A7_sq, 14, 5),
    ]:
        nr = nonwing_bipartite_core_screen(Ag, gnm, r_val, sk, maxiter=45)
        nw_rows.append(nr)
        print(f"  {gnm:6s} r={r_val:2d} split={sk} (M={nr['phi_M']:4d}): rho_supp={nr['rho_supp']:.6f} (ub={nr['dual_ub']:.6f}) | feas={nr['feasible']} err={nr['max_cons_err']}")

    out = {
        "paley_alphas": {
            "Paley53": {k: v for k, v in p53_a.items() if k != "iset"},
            "Paley73": {k: v for k, v in p73_a.items() if k != "iset"},
            "C7xPaley53": {k: v for k, v in c7p53_a.items() if k != "iset"},
        },
        "legendre_varnuc_solo": solo_vn,
        "legendre_varnuc_prod": prod_vn,
        "c7_paley41_r21_disjunctive": r21_disj,
        "nonwing_bipartite_cores": nw_rows,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON} cleanly in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
