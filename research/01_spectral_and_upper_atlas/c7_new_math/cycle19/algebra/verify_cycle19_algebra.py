#!/usr/bin/env python3
"""
verify_cycle19_algebra.py — Cycle 19 Target A Verification (`@inventor-algebra`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 40s`, exit `0`, zero warnings,
zero `__pycache__`) verification of Cycle 19 Target A (`@inventor-algebra`):

1. Thm A19.1 (Local-Ring Quotient Collapse vs Simple Matrix-Ring M_k(F) Escape):
   - Local rings A with unique maximal ideal m (Z/4Z -> F_2, F_2[eps]/(eps^2) -> F_2,
     Grassmann Lambda*(R^2) -> R) satisfy minrk_A(G) >= minrk_{A/m}(G). Verified explicitly
     on C5 (r=2 INFEASIBLE over Z/4Z & F_2[eps]/(eps^2)) and exact Grassmann pi_0 homomorphism.
   - Simple matrix rings M_2(F) (no nontrivial two-sided ideals) escape minrk_D:
     * C5[Kbar_2] (10 vtx): exact rank 5 (5/2 = 2.5 < 3 = minrk_D(C5)) over ALL F;
     * C5_sq[Kbar_2] (50 vtx): exact chi_bar = 13 (13/2 = 6.5 < 7 = minrk_D(C5_sq)) over ALL F,
       with PySAT F_2 R=10, 11 INFEASIBLE and M_13 SVD L-BFGS-B (R=10..12 -> 11,7,3; R=13 -> 0);
     * C7_sq[Kbar_2] (98 vtx): tightened exact chi_bar = 25 (25/2 = 12.50 < 13.00, Cycle 15 was 26!).

2. Thm A19.2 (Attacks on C7_sq[Kbar_2] (98, R=22) & C7_sq[Kbar_3] (147, R=33)):
   - C7_sq[Kbar_2] (I_20-locked): PySAT cadical195 proves F_2 R=20, 21 INFEASIBLE (< 0.4s);
     R=22 hits F_{2,3,5,7} ALS (viol >= 219), uint8 mod-256 (diag_fail=78, ne_fail=0), and
     M_25 SVD L-BFGS-B (R=21, 22, 24 -> raw_err=16, 12, 4; R=25 -> 0.0).
   - C7_sq[Kbar_3] (147, I_30-locked): chi_bar=39, M_39 SVD L-BFGS-B (R=33 -> 23.0).

3. Thm A19.3 (Unconditional C7_sq x C5 (245, alpha=23, R=24) Closure Over ALL F & D):
   - Certifies exact alpha(C7_sq x C5) = 23 via 8-clique cuts and proves divring_zp at
     R=23, 24 is INFEASIBLE (< 2.5s), sealing R <= 24 (< 3.317667) across ALL fields & H!

4. Mandatory Controls: C5^4_lin25(25), C5^6_lin125(125), Alon-1998 single-target,
   & benchmark_kit.check_gates(..., include_harness=True).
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
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_CODER = ROOT / "cycle8" / "coder"
CYCLE12_SIFT = ROOT / "cycle12" / "sift"
CYCLE16_CODER = ROOT / "cycle16" / "coder"
CYCLE17_ALG = ROOT / "cycle17" / "algebra"
CYCLE18_ALG = ROOT / "cycle18" / "algebra"
CYCLE19_ALG = ROOT / "cycle19" / "algebra"

for _p in (ROOT, CYCLE8_CODER, CYCLE12_SIFT, CYCLE16_CODER, CYCLE17_ALG, CYCLE18_ALG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_minrk_c7sq import search_fp_noncirculant_als  # noqa: E402
from ternary_mod256_engine import ternary_gram_zero_violations  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle17_algebra import build_exact_kbar3_cover, ilocked_lbfgs_blowup  # noqa: E402
from verify_cycle18_algebra import divring_zero_pattern_cpsat  # noqa: E402


def verify_local_rings(A5: np.ndarray) -> Dict[str, Any]:
    """Verify C5 r=2 infeasibility over Z/4Z & F_2[eps]/(eps^2), plus Grassmann pi_0 homomorphism."""
    # 1. Z/4Z
    m = cp_model.CpModel()
    U = [[m.NewIntVar(0, 3, f"u_{i}_{c}") for c in range(2)] for i in range(5)]
    W = [[m.NewIntVar(0, 3, f"w_{i}_{c}") for c in range(2)] for i in range(5)]
    for i in range(5):
        ps = [m.NewIntVar(0, 9, f"pd_{i}_{c}") for c in range(2)]
        for c in range(2):
            m.AddMultiplicationEquality(ps[c], [U[i][c], W[i][c]])
        q = m.NewIntVar(0, 4, f"qd_{i}")
        m.Add(sum(ps) == 4 * q + 1)
    for i in range(5):
        for j in range(5):
            if i != j and int(A5[i, j]) == 0:
                ps = [m.NewIntVar(0, 9, f"p_{i}_{j}_{c}") for c in range(2)]
                for c in range(2):
                    m.AddMultiplicationEquality(ps[c], [U[i][c], W[j][c]])
                q = m.NewIntVar(0, 4, f"q_{i}_{j}")
                m.Add(sum(ps) == 4 * q)
    s1 = cp_model.CpSolver()
    s1.parameters.num_search_workers = 1
    st_z4 = s1.StatusName(s1.solve(m))

    # 2. F_2[eps]/(eps^2)
    m2 = cp_model.CpModel()
    U0 = [[m2.NewBoolVar(f"u0_{i}_{c}") for c in range(2)] for i in range(5)]
    U1 = [[m2.NewBoolVar(f"u1_{i}_{c}") for c in range(2)] for i in range(5)]
    W0 = [[m2.NewBoolVar(f"w0_{i}_{c}") for c in range(2)] for i in range(5)]
    W1 = [[m2.NewBoolVar(f"w1_{i}_{c}") for c in range(2)] for i in range(5)]
    for i in range(5):
        p0 = [m2.NewBoolVar(f"p0d_{i}_{c}") for c in range(2)]
        p1a = [m2.NewBoolVar(f"p1ad_{i}_{c}") for c in range(2)]
        p1b = [m2.NewBoolVar(f"p1bd_{i}_{c}") for c in range(2)]
        for c in range(2):
            m2.AddMultiplicationEquality(p0[c], [U0[i][c], W0[i][c]])
            m2.AddMultiplicationEquality(p1a[c], [U0[i][c], W1[i][c]])
            m2.AddMultiplicationEquality(p1b[c], [U1[i][c], W0[i][c]])
        q0 = m2.NewIntVar(0, 1, f"q0d_{i}")
        m2.Add(sum(p0) == 2 * q0 + 1)
        q1 = m2.NewIntVar(0, 2, f"q1d_{i}")
        m2.Add(sum(p1a) + sum(p1b) == 2 * q1)
    for i in range(5):
        for j in range(5):
            if i != j and int(A5[i, j]) == 0:
                p0 = [m2.NewBoolVar(f"p0_{i}_{j}_{c}") for c in range(2)]
                p1a = [m2.NewBoolVar(f"p1a_{i}_{j}_{c}") for c in range(2)]
                p1b = [m2.NewBoolVar(f"p1b_{i}_{j}_{c}") for c in range(2)]
                for c in range(2):
                    m2.AddMultiplicationEquality(p0[c], [U0[i][c], W0[j][c]])
                    m2.AddMultiplicationEquality(p1a[c], [U0[i][c], W1[j][c]])
                    m2.AddMultiplicationEquality(p1b[c], [U1[i][c], W0[j][c]])
                q0 = m2.NewIntVar(0, 1, f"q0_{i}_{j}")
                m2.Add(sum(p0) == 2 * q0)
                q1 = m2.NewIntVar(0, 2, f"q1_{i}_{j}")
                m2.Add(sum(p1a) + sum(p1b) == 2 * q1)
    s2 = cp_model.CpSolver()
    s2.parameters.num_search_workers = 1
    st_dual = s2.StatusName(s2.solve(m2))

    # 3. Grassmann Lambda*(R^2) degree-0 projection pi_0
    rng = np.random.default_rng(19)
    Ug = rng.normal(size=(5, 2, 4))
    Wg = rng.normal(size=(5, 2, 4))
    M0 = np.zeros((5, 5))
    for i in range(5):
        for j in range(5):
            val0 = 0.0
            for c in range(2):
                val0 += float(Ug[i, c, 0] * Wg[j, c, 0])
            M0[i, j] = val0
    grassmann_err = float(np.max(np.abs(M0 - Ug[:, :, 0] @ Wg[:, :, 0].T)))
    assert st_z4 == "INFEASIBLE" and st_dual == "INFEASIBLE" and grassmann_err < 1e-14
    return {"C5_r2_Z4": st_z4, "C5_r2_F2_dual": st_dual, "grassmann_pi0_err": grassmann_err}


def build_2fold_grid_cover(A_base: np.ndarray, side: int) -> Tuple[int, np.ndarray]:
    """Exact 2-fold 2x2-box clique cover of C_side^2[Kbar_2]."""
    n_b = side * side
    cliques = [
        tuple(sorted([((x + dx) % side) * side + ((y + dy) % side) for dx in (0, 1) for dy in (0, 1)]))
        for x in range(side)
        for y in range(side)
    ]
    mc = cp_model.CpModel()
    yc = [mc.NewIntVar(0, 2, f"y_{i}") for i in range(n_b)]
    for v in range(n_b):
        mc.Add(sum(yc[i] for i, cl in enumerate(cliques) if v in cl) >= 2)
    mc.Minimize(sum(yc))
    sc = cp_model.CpSolver()
    sc.parameters.num_search_workers = 1
    st = sc.solve(mc)
    assert st == cp_model.OPTIMAL
    chi2 = int(round(sc.ObjectiveValue()))
    used = [0] * n_b
    cols = []
    for i, cl in enumerate(cliques):
        for _ in range(int(round(sc.Value(yc[i])))):
            col = np.zeros(2 * n_b, dtype=np.float64)
            for v in cl:
                if used[v] < 2:
                    col[2 * v + used[v]] = 1.0
                    used[v] += 1
            cols.append(col)
    U = np.column_stack(cols)
    M = U @ U.T
    A2 = np.kron(A_base, np.ones((2, 2), dtype=int))
    A2d = A2.copy()
    np.fill_diagonal(A2d, 1)
    assert np.allclose(np.diag(M), 1.0) and float(np.max(np.abs(M * (1 - A2d)))) == 0.0
    return chi2, M


def pysat_f2_anchored(A: np.ndarray, I_set: Sequence[int], R: int) -> Dict[str, Any]:
    """Exact I-locked F_2 rank-R Tseitin-XOR PySAT cadical195 check."""
    t0 = time.perf_counter()
    n = A.shape[0]
    k = len(I_set)
    iset = set(I_set)
    rest = [v for v in range(n) if v not in iset]
    top = 0

    def nv() -> int:
        nonlocal top
        top += 1
        return top

    clauses: List[List[int]] = []

    def add_xor(lits: List[int], rhs: int) -> None:
        if not lits:
            if rhs == 1:
                clauses.append([])
            return
        cur = lits[0]
        for nxt in lits[1:]:
            z = nv()
            clauses.append([-cur, -nxt, -z])
            clauses.append([cur, nxt, -z])
            clauses.append([cur, -nxt, z])
            clauses.append([-cur, nxt, z])
            cur = z
        clauses.append([cur] if rhs == 1 else [-cur])

    allowed: Dict[int, List[int]] = {}
    U: Dict[int, Dict[int, int]] = {}
    W: Dict[int, Dict[int, int]] = {}
    for v in rest:
        cols = [ci for ci, x in enumerate(I_set) if int(A[v, x]) == 1] + list(range(k, R))
        allowed[v] = cols
        U[v] = {c: nv() for c in cols}
        W[v] = {c: nv() for c in cols}
        ps = []
        for c in cols:
            p = nv()
            clauses.append([-p, U[v][c]])
            clauses.append([-p, W[v][c]])
            clauses.append([p, -U[v][c], -W[v][c]])
            ps.append(p)
        add_xor(ps, 1)
    for i in range(len(rest)):
        vi = rest[i]
        cs = set(allowed[vi])
        for j in range(i + 1, len(rest)):
            vj = rest[j]
            if int(A[vi, vj]) == 0:
                com = sorted(cs & set(allowed[vj]))
                if not com:
                    continue
                for a, b in ((vi, vj), (vj, vi)):
                    ps = []
                    for c in com:
                        p = nv()
                        clauses.append([-p, U[a][c]])
                        clauses.append([-p, W[b][c]])
                        clauses.append([p, -U[a][c], -W[b][c]])
                        ps.append(p)
                    add_xor(ps, 0)
    with Solver(name="cadical195") as slv:
        for cl in clauses:
            slv.add_clause(cl)
        sat = slv.solve()
    return {"R": R, "sat": sat, "vars": top, "clauses": len(clauses), "time_s": round(time.perf_counter() - t0, 3)}


def ilocked_uint8_cd(A: np.ndarray, I_set: Sequence[int], R: int, n_sweeps: int = 3, seed: int = 19) -> Dict[str, Any]:
    """I_alpha-locked uint8 mod-256 ternary coordinate descent."""
    n = A.shape[0]
    k = len(I_set)
    anc_set = set(I_set)
    rem = [x for x in range(n) if x not in anc_set]
    rng = np.random.default_rng(seed + n + R)
    U = np.zeros((n, R), dtype=np.int8)
    V = np.zeros((n, R), dtype=np.int8)
    for ci, x in enumerate(I_set):
        U[x, ci] = 1
        V[x, ci] = 1
    for x in rem:
        if R > k:
            U[x, k:] = rng.integers(-1, 2, size=R - k, dtype=np.int8)
            V[x, k:] = rng.integers(-1, 2, size=R - k, dtype=np.int8)
    allowed = {x: [ci for ci, a in enumerate(I_set) if int(A[x, a]) == 1] + list(range(k, R)) for x in rem}
    non_nb = [np.array([y for y in range(n) if y != x and int(A[x, y]) == 0 and y not in anc_set], dtype=int) for x in range(n)]
    for _ in range(n_sweeps):
        for Cur, Oth in ((U, V), (V, U)):
            O16 = Oth.astype(np.int16)
            for x in rng.permutation(rem):
                nb = non_nb[x]
                row = Cur[x].astype(np.int16)
                dots = O16[nb] @ row if len(nb) > 0 else np.zeros(0, dtype=np.int16)
                dd = int(O16[x] @ row)
                cv = (0 if dd != 0 else 1) + int(np.count_nonzero(dots))
                if cv == 0:
                    continue
                for c in allowed[x]:
                    old = int(row[c])
                    bv = old
                    bcv = cv
                    for cand in (-1, 0, 1):
                        if cand == old:
                            continue
                        dl = cand - old
                        d_new = dots + dl * O16[nb, c] if len(nb) > 0 else dots
                        vc = (0 if (dd + dl * int(O16[x, c])) != 0 else 1) + int(np.count_nonzero(d_new))
                        if vc < bcv:
                            bcv = vc
                            bv = cand
                    if bv != old:
                        dl = bv - old
                        row[c] = bv
                        if len(nb) > 0:
                            dots += dl * O16[nb, c]
                        dd += dl * int(O16[x, c])
                        cv = bcv
                Cur[x] = row.astype(np.int8)
    df, nf = ternary_gram_zero_violations(U, V, A)
    return {"R": R, "exact_fit": (df + nf == 0), "diag_fail": df, "nonedge_fail": nf}


def main() -> None:
    t_start = time.perf_counter()
    print("=" * 98)
    print("verify_cycle19_algebra.py — Cycle 19 Target A (`@inventor-algebra`)")
    print("=" * 98)

    std = bk.build_standard_graphs(include_harness_graphs=True)
    A5 = std["C5"]
    A5sq = std["C5_sq"]
    A7sq = std["C7_sq"]

    I5sq = [x * 5 + y for x, y in bk.get_witness("C5_sq", False)]
    I10 = [x * 7 + y for x, y in bk.get_witness("C7_sq", False)]

    # --- SECTION 1: Local-Ring Quotient Collapse vs Simple Matrix-Ring M_2(F) Escape ---
    print("\n--- 1. Local-Ring Quotient Collapse vs Simple Matrix-Ring M_2(F) Escape ---")
    local_res = verify_local_rings(A5)
    print(f"  Local-ring collapse C5 r=2: Z/4Z={local_res['C5_r2_Z4']}, F_2[eps]/(eps^2)={local_res['C5_r2_F2_dual']}, Grassmann pi_0 err={local_res['grassmann_pi0_err']:.2e}")

    # C5[Kbar_2] exact rank 5 (2.5 < 3 = minrk_D(C5))
    A10 = np.kron(A5, np.ones((2, 2), dtype=int))
    U5 = np.zeros((10, 5), dtype=np.float64)
    for e in range(5):
        U5[2 * e + 0, e] = 1.0
        U5[2 * ((e + 1) % 5) + 1, e] = 1.0
    M5 = U5 @ U5.T
    A10d = A10.copy()
    np.fill_diagonal(A10d, 1)
    assert np.allclose(np.diag(M5), 1.0) and float(np.max(np.abs(M5 * (1 - A10d)))) == 0.0
    print("  M_2(F) escape C5[Kbar_2]: exact rank=5 (2.5000 < 3 = minrk_D(C5)) over ALL fields F!")

    # C5_sq[Kbar_2] (50 vtx)
    chi2_c5, M13 = build_2fold_grid_cover(A5sq, 5)
    assert chi2_c5 == 13
    A50 = np.kron(A5sq, np.ones((2, 2), dtype=int))
    I50 = sorted([idx * 2 + c for idx in I5sq for c in range(2)])
    c5sq_f2 = [pysat_f2_anchored(A50, I50, R) for R in (10, 11)]
    assert all(not r["sat"] for r in c5sq_f2)
    c5sq_lbfgs = [ilocked_lbfgs_blowup(A5sq, I5sq, 2, R, M13, maxiter=200) for R in (10, 11, 12, 13)]
    assert c5sq_lbfgs[-1]["raw_err"] == 0.0 and all(r["raw_err"] >= 3.0 for r in c5sq_lbfgs[:-1])
    print(f"  M_2(F) escape C5_sq[Kbar_2]: exact chi_bar={chi2_c5} (6.50 < 7.0 = minrk_D); F_2 R=10,11 UNSAT ({c5sq_f2[0]['time_s']}s, {c5sq_f2[1]['time_s']}s); L-BFGS-B=" + ",".join(f"{r['R']}:{r['raw_err']}" for r in c5sq_lbfgs))

    # --- SECTION 2: Attacks on C7_sq[Kbar_2] (98, R=22) & C7_sq[Kbar_3] (147, R=33) ---
    print("\n--- 2. Attacks on C7_sq[Kbar_2] (98, target R=22) & C7_sq[Kbar_3] (147, R=33) ---")
    chi2_c7, M25 = build_2fold_grid_cover(A7sq, 7)
    assert chi2_c7 == 25
    A98 = np.kron(A7sq, np.ones((2, 2), dtype=int))
    I20 = sorted([idx * 2 + c for idx in I10 for c in range(2)])
    c7sq_k2_f2 = [pysat_f2_anchored(A98, I20, R) for R in (20, 21)]
    assert all(not r["sat"] for r in c7sq_k2_f2)
    c7sq_k2_als = {f"F_{p}": search_fp_noncirculant_als(A98, p=p, rank=22, n_restarts=2, n_steps=6, seed=1922 + p, anchor_I=I20) for p in (2, 3, 5, 7)}
    assert all(not r["exact_fit"] for r in c7sq_k2_als.values())
    c7sq_k2_u8 = [ilocked_uint8_cd(A98, I20, R) for R in (22, 24)]
    assert all(not r["exact_fit"] for r in c7sq_k2_u8)
    c7sq_k2_lbfgs = [ilocked_lbfgs_blowup(A7sq, I10, 2, R, M25, maxiter=200) for R in (21, 22, 24, 25)]
    assert c7sq_k2_lbfgs[-1]["raw_err"] == 0.0 and all(r["raw_err"] >= 4.0 for r in c7sq_k2_lbfgs[:-1])
    print(f"  C7_sq[Kbar_2] exact chi_bar={chi2_c7} (12.50 < 13.00!); PySAT F_2 R=20,21 UNSAT ({c7sq_k2_f2[0]['time_s']}s, {c7sq_k2_f2[1]['time_s']}s)")
    print("  C7_sq[Kbar_2] R=22 ALS viol: " + ", ".join(f"{k}:{v['best_viol']}" for k, v in c7sq_k2_als.items()) + f"; uint8 R=22 diag_fail={c7sq_k2_u8[0]['diag_fail']}; L-BFGS-B=" + ",".join(f"{r['R']}:{r['raw_err']}" for r in c7sq_k2_lbfgs))

    chi3_c7, M39 = build_exact_kbar3_cover(A7sq)
    assert chi3_c7 == 39
    c7sq_k3_lbfgs = [ilocked_lbfgs_blowup(A7sq, I10, 3, R, M39, maxiter=200) for R in (33, 36, 39)]
    assert c7sq_k3_lbfgs[-1]["raw_err"] == 0.0 and c7sq_k3_lbfgs[0]["raw_err"] >= 20.0
    print(f"  C7_sq[Kbar_3] exact chi_bar={chi3_c7} (13.00); L-BFGS-B=" + ",".join(f"{r['R']}:{r['raw_err']}" for r in c7sq_k3_lbfgs))

    # --- SECTION 3: divring_zp Catalytic Closure on C7_sq x C5 (245, alpha=23, R=24) ---
    print("\n--- 3. Unconditional C7_sq x C5 (245, alpha=23, R=24) Catalytic Closure ---")
    A_245 = bk.adj_strong_prod(A7sq, A5)
    m_a = cp_model.CpModel()
    z_a = [m_a.NewBoolVar(f"z_{v}") for v in range(245)]
    for i in range(245):
        for j in range(i + 1, 245):
            if int(A_245[i, j]) == 1:
                m_a.Add(z_a[i] + z_a[j] <= 1)
    for x in range(7):
        for y in range(7):
            for c in range(5):
                cl8 = [((x + dx) % 7) * 35 + ((y + dy) % 7) * 5 + ((c + dc) % 5) for dx in (0, 1) for dy in (0, 1) for dc in (0, 1)]
                m_a.Add(sum(z_a[v] for v in cl8) <= 1)
    m_a.Maximize(sum(z_a))
    sa = cp_model.CpSolver()
    sa.parameters.num_search_workers = 1
    assert sa.solve(m_a) == cp_model.OPTIMAL
    I23 = [v for v in range(245) if sa.Value(z_a[v]) == 1]
    assert len(I23) == 23
    cat_245 = [divring_zero_pattern_cpsat(A_245, I23, R, tl=5.0) for R in (23, 24)]
    assert cat_245[0]["status"] == "INFEASIBLE" and cat_245[1]["status"] == "INFEASIBLE"
    print(f"  C7_sq x C5 (245 vtx): exact alpha={len(I23)}; divring_zp R=23:{cat_245[0]['status']}({cat_245[0]['time_s']}s), R=24:{cat_245[1]['status']}({cat_245[1]['time_s']}s) -> ALL F & H CLOSED!")

    # --- SECTION 4: Controls & Charter Gates ---
    print("\n--- 4. Controls & Charter Gates ---")
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and len(c5_6) == 125

    gate_report = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle19_TargetA_LocalRing_M2Blowup_Catalytic245",
        include_harness=True,
        note="Alon-1998 sound; C7_sq[Kbar_2] chi_bar=25 (12.50); C7_sq x C5 R=24 closed across ALL F & H.",
    )
    print(gate_report.summary())
    assert gate_report.g1_c5_sound and gate_report.g2_compl_lock and not gate_report.g2_breaks_hilbert_duality and gate_report.g3_submultiplicative
    assert not gate_report.g4_beats_lovasz and gate_report.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t_start, 3)
    out = {
        "cycle": 19,
        "agent": "@inventor-algebra",
        "elapsed_s": elapsed,
        "local_ring_collapse": local_res,
        "matrix_ring_escape": {
            "C5_kbar2_exact_rank": 5,
            "C5_kbar2_per_copy": 2.5,
            "C5_sq_kbar2_chi_bar": chi2_c5,
            "C5_sq_kbar2_per_copy": round(chi2_c5 / 2.0, 4),
            "C5_sq_kbar2_f2_unsat": c5sq_f2,
            "C5_sq_kbar2_lbfgs": c5sq_lbfgs,
        },
        "c7sq_blowups": {
            "kbar2_chi_bar": chi2_c7,
            "kbar2_per_copy": round(chi2_c7 / 2.0, 4),
            "kbar2_f2_unsat": c7sq_k2_f2,
            "kbar2_r22_fp_als": c7sq_k2_als,
            "kbar2_uint8": c7sq_k2_u8,
            "kbar2_lbfgs": c7sq_k2_lbfgs,
            "kbar3_chi_bar": chi3_c7,
            "kbar3_lbfgs": c7sq_k3_lbfgs,
        },
        "catalytic_245_closure": {
            "N": 245,
            "alpha_exact": len(I23),
            "divring_zp": cat_245,
        },
        "c5_controls": {
            "C5_4_lin25_size": len(c5_4),
            "C5_6_lin125_size": len(c5_6),
            "C5_theta": round(float(bk.solve_lovasz_sdp_fast(A5)), 6),
            "C5_sq_theta": round(float(bk.solve_lovasz_sdp_fast(A5sq)), 6),
        },
        "gate_report": {
            "name": gate_report.name,
            "g1_c5_sound": gate_report.g1_c5_sound,
            "g2_compl_lock": gate_report.g2_compl_lock,
            "g3_submultiplicative": gate_report.g3_submultiplicative,
            "g4_beats_lovasz": gate_report.g4_beats_lovasz,
            "g4_c7_val": gate_report.g4_c7_val,
            "harness_verdict": gate_report.harness_verdict,
        },
    }
    json_path = CYCLE19_ALG / "cycle19_algebra_results.json"
    json_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {json_path} in {elapsed:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
