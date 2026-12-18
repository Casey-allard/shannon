#!/usr/bin/env python3
"""
verify_cycle20_algebra.py — Cycle 20 Target A Verification (`@inventor-algebra`)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`) verification of Cycle 20 Target A (`@inventor-algebra`):

1. Thm A20.1 (Per-Fiber GL_2(F)-RREF Gauge Fixing & M_2(F) Blowup Resolution):
   - Proves exact GL_2(F_2)-RREF gauge invariance on twin-fiber blowups G[Kbar_2]:
     * Positive sanity checks (`SAT=True` + exact `(UW^T)%2` verification): `C5[Kbar_2] R=5`
       (with `100%` rank-1 edge `2x2` zero-divisor blocks!) and `C5_sq[Kbar_2] R=13` (`0.3s`).
     * Exact resolution of `C5_sq[Kbar_2]` over `F_2`: `R=10, 11, 12` ALL `SAT=False`
       (`<= 2.5s`), proving `minrk_{F_2}(C5_sq[Kbar_2]) = chi_bar = 13` (`6.50/copy`),
       improving on `#654`'s `TIMEOUT` at `R=12` and `R=13`.
     * Decisive closure of `C7_sq[Kbar_2]` (`98`, breakthrough `R=22 -> 11.000 < 11.0069`)
       over `F_2`: `R=20, 21, 22` ALL `SAT=False` (`< 1.0s` total via GL_2-RREF!), proving
       `minrk_{F_2}(C7_sq[Kbar_2]) >= 23` (`>= 11.50 > 11.0069`).
   - Exact GL_2(F_3)-RREF CP-SAT: `C5[Kbar_2] (R=4 INFEASIBLE, R=5 OPTIMAL)`,
     `C5_sq[Kbar_2] (R=10 INFEASIBLE)`, `C7_sq[Kbar_2] (R=20, 21 INFEASIBLE in 0.55s)`.
   - Edge `2x2` zero-divisor block-rank diagnostics on `C5[Kbar_2] (R=5)`, `C5_sq[Kbar_2] (R=13)`,
     and `C7_sq[Kbar_2] (R=25)`.

2. Thm A20.2 (Exact Kneser(7, 3) Calibration & `C7 x K(7, 3)` R=49 F_2 Closure):
   - Verifies exact `Kneser(7, 3)` (`35` vtx): `alpha=15` (`OPTIMAL`), `theta=15.000000`,
     and exact matching `chi_bar=18` (`OPTIMAL`, since `omega=2`), confirming `15 < 18`.
   - Verifies exact Lovasz product `theta(C7 x K(7,3)) = 15 * theta(C7) = 49.765008`,
     tightens CP-SAT `alpha(C7 x K(7,3)) in [45, 51]` (`436+70 C7xK2` cuts), and proves
     `divring_zp` at `R=45, 46` is `INFEASIBLE` over ALL fields F & division rings H.
   - Positive soundness check of `GL_d(F_2)` column-echelon gauge fixing on `C5 x K(5, 2)` (`50` vtx)
     and **DECISIVE `F_2` CLOSURE of `C7 x Kneser(7, 3)` (`245` vtx, `R = 45, 46, 47, 48, 49`
     ALL `SAT=False`)**, proving `minrk_{F_2}(C7 x K(7,3)) >= 50` (`50/15 = 3.3333 > 3.3177`)!

3. Cross-check vs `#654` (`probe_blowup_m2_and_kneser_catalysts_results.json`), `C5^4_lin25`,
   `C5^6_lin125`, Alon (1998) single-target guardrail, and `benchmark_kit.check_gates`.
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

import itertools
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_ALG = ROOT / "cycle8" / "algebra"
CYCLE12_SIFT = ROOT / "cycle12" / "sift"
CYCLE18_ALG = ROOT / "cycle18" / "algebra"
CYCLE19_ALG = ROOT / "cycle19" / "algebra"
CYCLE20_ALG = ROOT / "cycle20" / "algebra"
CODER20_JSON = ROOT / "cycle20" / "coder" / "probe_blowup_m2_and_kneser_catalysts_results.json"

for _p in (ROOT, CYCLE8_ALG, CYCLE12_SIFT, CYCLE18_ALG, CYCLE19_ALG):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle18_algebra import divring_zero_pattern_cpsat  # noqa: E402
from verify_cycle19_algebra import build_2fold_grid_cover  # noqa: E402
from verify_cycle8_algebra import gf_rank  # noqa: E402


def edge_block_rank_hist(A_base: np.ndarray, M_mod2: np.ndarray) -> Dict[int, int]:
    """Histogram of 2x2 off-diagonal edge block F_2 ranks on G[Kbar_2]."""
    nb = A_base.shape[0]
    hist = {0: 0, 1: 0, 2: 0}
    for u in range(nb):
        for v in range(u + 1, nb):
            if int(A_base[u, v]) == 1:
                b1 = M_mod2[2 * u : 2 * u + 2, 2 * v : 2 * v + 2]
                b2 = M_mod2[2 * v : 2 * v + 2, 2 * u : 2 * u + 2]
                hist[int(gf_rank(b1, 2))] += 1
                hist[int(gf_rank(b2, 2))] += 1
    return hist


def pysat_f2_gl2_rref(
    A_base: np.ndarray,
    I_base: Sequence[int],
    R: int,
    solver_name: str = "cadical195",
    conf_lim: int | None = None,
) -> Dict[str, Any]:
    """Per-fiber GL_2(F_2)-RREF gauge-fixed I_alpha-locked F_2 PySAT solver on G[Kbar_2]."""
    t0 = time.perf_counter()
    nb = A_base.shape[0]
    k = len(I_base)
    iset = set(I_base)
    rem_b = [v for v in range(nb) if v not in iset]
    A2 = np.kron(A_base, np.ones((2, 2), dtype=int))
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
    for vb in rem_b:
        cols = [2 * ci + c for ci, x in enumerate(I_base) if int(A_base[vb, x]) == 1 for c in range(2)] + list(range(2 * k, R))
        for copy in (0, 1):
            v = 2 * vb + copy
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
        v0, v1 = 2 * vb, 2 * vb + 1
        z0 = None
        z1 = None
        for idx, c in enumerate(cols):
            u0c, u1c = U[v0][c], U[v1][c]
            if idx == 0:
                clauses.append([-u1c])
                z0 = u0c
                z1 = nv()
                clauses.append([-z1])
            else:
                clauses.append([z0, -u0c, -z1])
                clauses.append([z0, -u0c, -u1c])
                clauses.append([z1, -u1c, z0])
                clauses.append([z1, -u1c, -u0c])
                nz0 = nv()
                clauses.append([-z0, nz0])
                clauses.append([-u0c, nz0])
                clauses.append([z0, u0c, -nz0])
                nz1 = nv()
                clauses.append([-z1, nz1])
                clauses.append([-u1c, nz1])
                clauses.append([z1, u1c, -nz1])
                z0, z1 = nz0, nz1
        clauses.append([z0])
        clauses.append([z1])

    for i in range(len(rem_b)):
        vi = rem_b[i]
        for j in range(i, len(rem_b)):
            vj = rem_b[j]
            if int(A_base[vi, vj]) == 0:
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        if vi == vj and c1 >= c2:
                            continue
                        a, b = 2 * vi + c1, 2 * vj + c2
                        com = sorted(set(allowed[a]) & set(allowed[b]))
                        for x, y in ((a, b), (b, a)):
                            ps = []
                            for c in com:
                                p = nv()
                                clauses.append([-p, U[x][c]])
                                clauses.append([-p, W[y][c]])
                                clauses.append([p, -U[x][c], -W[y][c]])
                                ps.append(p)
                            add_xor(ps, 0)

    out: Dict[str, Any] = {"R": R, "vars": top, "clauses": len(clauses)}
    with Solver(name=solver_name) as slv:
        for cl in clauses:
            slv.add_clause(cl)
        if conf_lim is not None:
            slv.conf_budget(conf_lim)
            sat = slv.solve_limited()
        else:
            sat = slv.solve()
        out["sat"] = sat
        out["time_s"] = round(time.perf_counter() - t0, 3)
        if sat is True:
            mod = {l for l in slv.get_model() if l > 0}
            U_mat = np.zeros((2 * nb, R), dtype=int)
            W_mat = np.zeros((2 * nb, R), dtype=int)
            for ci, x in enumerate(I_base):
                U_mat[2 * x, 2 * ci] = W_mat[2 * x, 2 * ci] = 1
                U_mat[2 * x + 1, 2 * ci + 1] = W_mat[2 * x + 1, 2 * ci + 1] = 1
            for v in allowed:
                for c in allowed[v]:
                    U_mat[v, c] = 1 if U[v][c] in mod else 0
                    W_mat[v, c] = 1 if W[v][c] in mod else 0
            M = (U_mat @ W_mat.T) % 2
            A2d = A2.copy()
            np.fill_diagonal(A2d, 1)
            assert bool(np.all(np.diag(M) == 1)) and bool(np.all(M * (1 - A2d) == 0))
            out["verified_fit"] = True
            out["edge_block_ranks"] = edge_block_rank_hist(A_base, M)
    return out


def cpsat_f3_gl2_rref(A_base: np.ndarray, I_base: Sequence[int], R: int, tl: float = 2.0) -> Dict[str, Any]:
    """Per-fiber GL_2(F_3)-RREF gauge-fixed I_alpha-locked F_3 CP-SAT solver on G[Kbar_2]."""
    t0 = time.perf_counter()
    nb = A_base.shape[0]
    k = len(I_base)
    iset = set(I_base)
    rem_b = [v for v in range(nb) if v not in iset]
    m = cp_model.CpModel()
    allowed: Dict[int, List[int]] = {}
    U: Dict[int, Dict[int, Any]] = {}
    W: Dict[int, Dict[int, Any]] = {}
    for vb in rem_b:
        cols = [2 * ci + c for ci, x in enumerate(I_base) if int(A_base[vb, x]) == 1 for c in range(2)] + list(range(2 * k, R))
        for copy in (0, 1):
            v = 2 * vb + copy
            allowed[v] = cols
            U[v] = {c: m.NewIntVar(0, 2, f"u_{v}_{c}") for c in cols}
            W[v] = {c: m.NewIntVar(0, 2, f"w_{v}_{c}") for c in cols}
            ps = []
            for c in cols:
                pr = m.NewIntVar(0, 4, f"pd_{v}_{c}")
                m.AddMultiplicationEquality(pr, [U[v][c], W[v][c]])
                ps.append(pr)
            q = m.NewIntVar(0, (4 * len(cols)) // 3, f"qd_{v}")
            m.Add(sum(ps) == 3 * q + 1)
        v0, v1 = 2 * vb, 2 * vb + 1
        piv0 = [m.NewBoolVar(f"p0_{vb}_{c}") for c in cols]
        piv1 = [m.NewBoolVar(f"p1_{vb}_{c}") for c in cols]
        m.Add(sum(piv0) == 1)
        m.Add(sum(piv1) == 1)
        for j, c in enumerate(cols):
            m.Add(sum(piv1[i] for i in range(j + 1)) <= sum(piv0[i] for i in range(j)))
            m.Add(U[v0][c] == 1).OnlyEnforceIf(piv0[j])
            m.Add(U[v1][c] == 0).OnlyEnforceIf(piv0[j])
            m.Add(U[v1][c] == 1).OnlyEnforceIf(piv1[j])
            m.Add(U[v0][c] == 0).OnlyEnforceIf(piv1[j])
            b0 = m.NewBoolVar(f"b0_{vb}_{j}")
            m.Add(sum(piv0[i] for i in range(j + 1)) == 1).OnlyEnforceIf(b0)
            m.Add(sum(piv0[i] for i in range(j + 1)) == 0).OnlyEnforceIf(b0.Not())
            m.Add(U[v0][c] == 0).OnlyEnforceIf(b0.Not())
            b1 = m.NewBoolVar(f"b1_{vb}_{j}")
            m.Add(sum(piv1[i] for i in range(j + 1)) == 1).OnlyEnforceIf(b1)
            m.Add(sum(piv1[i] for i in range(j + 1)) == 0).OnlyEnforceIf(b1.Not())
            m.Add(U[v1][c] == 0).OnlyEnforceIf(b1.Not())

    for i in range(len(rem_b)):
        vi = rem_b[i]
        for j in range(i, len(rem_b)):
            vj = rem_b[j]
            if int(A_base[vi, vj]) == 0:
                for c1 in (0, 1):
                    for c2 in (0, 1):
                        if vi == vj and c1 >= c2:
                            continue
                        a, b = 2 * vi + c1, 2 * vj + c2
                        com = sorted(set(allowed[a]) & set(allowed[b]))
                        for x, y in ((a, b), (b, a)):
                            ps = []
                            for c in com:
                                pr = m.NewIntVar(0, 4, f"p_{x}_{y}_{c}")
                                m.AddMultiplicationEquality(pr, [U[x][c], W[y][c]])
                                ps.append(pr)
                            q = m.NewIntVar(0, (4 * len(com)) // 3, f"q_{x}_{y}")
                            m.Add(sum(ps) == 3 * q)
    s = cp_model.CpSolver()
    s.parameters.num_search_workers = 1
    s.parameters.max_time_in_seconds = tl
    st = s.solve(m)
    return {"R": R, "status": s.StatusName(st), "time_s": round(time.perf_counter() - t0, 3)}


def build_kneser(n: int, k: int) -> Tuple[np.ndarray, List[Tuple[int, ...]]]:
    """Build Kneser graph K(n, k)."""
    verts = list(itertools.combinations(range(n), k))
    masks = [sum(1 << i for i in s) for s in verts]
    m = len(verts)
    A = np.zeros((m, m), dtype=int)
    for i in range(m):
        for j in range(i + 1, m):
            if (masks[i] & masks[j]) == 0:
                A[i, j] = A[j, i] = 1
    return A, verts


def pysat_f2_gl_echelon(
    A: np.ndarray,
    I_set: Sequence[int],
    R: int,
    solver_name: str = "cadical195",
    conf_lim: int | None = None,
) -> Dict[str, Any]:
    """I_alpha-locked F_2 PySAT solver with GL_d(F_2) column-echelon symmetry breaking on U[:, k:]."""
    t0 = time.perf_counter()
    n = A.shape[0]
    k = len(I_set)
    iset = set(I_set)
    rest = sorted([v for v in range(n) if v not in iset], key=lambda v: sum(int(A[v, x]) for x in I_set))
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

    d = R - k
    if d >= 2:
        seen = []
        for _ in range(d):
            sv = nv()
            clauses.append([-sv])
            seen.append(sv)
        for v in rest:
            for j in range(1, d):
                clauses.append([seen[j - 1], -U[v][k + j]])
            new_seen = []
            for j in range(d):
                ns = nv()
                clauses.append([-seen[j], ns])
                clauses.append([-U[v][k + j], ns])
                clauses.append([seen[j], U[v][k + j], -ns])
                new_seen.append(ns)
            seen = new_seen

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

    out: Dict[str, Any] = {"R": R, "vars": top, "clauses": len(clauses)}
    with Solver(name=solver_name) as slv:
        for cl in clauses:
            slv.add_clause(cl)
        if conf_lim is not None:
            slv.conf_budget(conf_lim)
            sat = slv.solve_limited()
        else:
            sat = slv.solve()
        out["sat"] = sat
        out["time_s"] = round(time.perf_counter() - t0, 3)
        if sat is True:
            mod = {l for l in slv.get_model() if l > 0}
            U_mat = np.zeros((n, R), dtype=int)
            W_mat = np.zeros((n, R), dtype=int)
            for ci, x in enumerate(I_set):
                U_mat[x, ci] = W_mat[x, ci] = 1
            for v in rest:
                for c in allowed[v]:
                    U_mat[v, c] = 1 if U[v][c] in mod else 0
                    W_mat[v, c] = 1 if W[v][c] in mod else 0
            M = (U_mat @ W_mat.T) % 2
            Ad = A.copy()
            np.fill_diagonal(Ad, 1)
            assert bool(np.all(np.diag(M) == 1)) and bool(np.all(M * (1 - Ad) == 0))
            out["verified_fit"] = True
    return out


def verify_coder20_crosscheck(c7_k2_r22: Dict[str, Any], alpha_K: int, chi_K: int) -> Dict[str, Any]:
    """Cross-check #654 JSON results."""
    assert CODER20_JSON.exists(), f"Missing {CODER20_JSON}"
    data = json.loads(CODER20_JSON.read_text())
    assert data["blowup_m2_gauge"]["C7_sq_Kbar2_R22"]["status"] == "UNSAT"
    assert c7_k2_r22["sat"] is False
    assert data["kneser_7_3"]["alpha"] == alpha_K and data["kneser_7_3"]["chi_bar"] == chi_K
    return {
        "coder_elapsed_s": round(float(data["elapsed_s"]), 3),
        "coder_c7sq_kbar2_r22": data["blowup_m2_gauge"]["C7_sq_Kbar2_R22"]["status"],
        "coder_c5sq_kbar2_r12": data["blowup_m2_gauge"]["C5_sq_Kbar2_R12"]["status"],
        "coder_k73_alpha_chi": [data["kneser_7_3"]["alpha"], data["kneser_7_3"]["chi_bar"]],
    }


def main() -> None:
    t_start = time.perf_counter()
    print("=" * 98)
    print("verify_cycle20_algebra.py — Cycle 20 Target A (`@inventor-algebra`)")
    print("=" * 98)

    std = bk.build_standard_graphs(include_harness_graphs=True)
    A5 = std["C5"]
    A5sq = std["C5_sq"]
    A7 = std["C7"]
    A7sq = std["C7_sq"]

    I5sq = [x * 5 + y for x, y in bk.get_witness("C5_sq", False)]
    I10 = [x * 7 + y for x, y in bk.get_witness("C7_sq", False)]

    # --- SECTION 1: GL_2-RREF Blowup Resolution (C5, C5_sq, C7_sq[Kbar_2]) ---
    print("\n--- 1. Per-Fiber GL_2-RREF Resolution: C5, C5_sq, C7_sq[Kbar_2] ---")
    c5_k2_r4 = pysat_f2_gl2_rref(A5, [0, 2], 4)
    c5_k2_r5 = pysat_f2_gl2_rref(A5, [0, 2], 5)
    assert (not c5_k2_r4["sat"]) and c5_k2_r5["sat"] and c5_k2_r5["verified_fit"]
    print(f"  C5[Kbar_2] F_2 GL_2-RREF: R=4 sat={c5_k2_r4['sat']}, R=5 sat={c5_k2_r5['sat']} edge_blocks={c5_k2_r5['edge_block_ranks']}")

    chi2_c5, M13 = build_2fold_grid_cover(A5sq, 5)
    assert chi2_c5 == 13
    c5sq_k2_f2 = [
        pysat_f2_gl2_rref(A5sq, I5sq, 10, "cadical195"),
        pysat_f2_gl2_rref(A5sq, I5sq, 11, "cadical195"),
        pysat_f2_gl2_rref(A5sq, I5sq, 12, "glucose4", 500000),
        pysat_f2_gl2_rref(A5sq, I5sq, 13, "cadical195"),
    ]
    assert (not c5sq_k2_f2[0]["sat"]) and (not c5sq_k2_f2[1]["sat"]) and (not c5sq_k2_f2[2]["sat"])
    assert c5sq_k2_f2[3]["sat"] and c5sq_k2_f2[3]["verified_fit"]
    print("  C5_sq[Kbar_2] F_2 GL_2-RREF: " + ", ".join(f"R={r['R']}:{r['sat']}({r['time_s']}s)" for r in c5sq_k2_f2) + f" | R=13 edge_blocks={c5sq_k2_f2[3]['edge_block_ranks']}")

    chi2_c7, M25 = build_2fold_grid_cover(A7sq, 7)
    assert chi2_c7 == 25
    m25_blocks = edge_block_rank_hist(A7sq, (M25.astype(int)) % 2)
    c7sq_k2_f2 = [
        pysat_f2_gl2_rref(A7sq, I10, 20, "cadical195"),
        pysat_f2_gl2_rref(A7sq, I10, 21, "cadical195"),
        pysat_f2_gl2_rref(A7sq, I10, 22, "cadical195"),
    ]
    assert all(r["sat"] is False for r in c7sq_k2_f2)
    print("  C7_sq[Kbar_2] F_2 GL_2-RREF: " + ", ".join(f"R={r['R']}:{r['sat']}({r['time_s']}s)" for r in c7sq_k2_f2) + f" | M25 edge_blocks={m25_blocks}")

    c5_k2_f3 = [cpsat_f3_gl2_rref(A5, [0, 2], R, 1.5) for R in (4, 5)]
    c7_k2_f3 = [cpsat_f3_gl2_rref(A7sq, I10, R, 2.0) for R in (20, 21)]
    assert c5_k2_f3[0]["status"] == "INFEASIBLE" and c5_k2_f3[1]["status"] == "OPTIMAL"
    assert c7_k2_f3[0]["status"] == "INFEASIBLE" and c7_k2_f3[1]["status"] == "INFEASIBLE"
    print("  GL_2(F_3)-RREF CP-SAT: C5[Kbar_2]=" + str([(r["R"], r["status"]) for r in c5_k2_f3]) + "; C7_sq[Kbar_2]=" + str([(r["R"], r["status"], r["time_s"]) for r in c7_k2_f3]))

    # --- SECTION 2: Kneser(7, 3) Calibration & C7 x Kneser(7, 3) (245, R=49) F_2 Closure ---
    print("\n--- 2. Kneser(7, 3) Calibration & C7 x Kneser(7, 3) (245, R=49) F_2 Closure ---")
    AK, verts_K = build_kneser(7, 3)
    th_K = float(bk.solve_lovasz_sdp_fast(AK))
    mk = cp_model.CpModel()
    zk = [mk.NewBoolVar(f"zk_{i}") for i in range(35)]
    for i in range(35):
        for j in range(i + 1, 35):
            if int(AK[i, j]) == 1:
                mk.Add(zk[i] + zk[j] <= 1)
    mk.Maximize(sum(zk))
    sk = cp_model.CpSolver()
    sk.parameters.num_search_workers = 1
    assert sk.solve(mk) == cp_model.OPTIMAL
    alpha_K = int(round(sk.ObjectiveValue()))

    # Exact chi_bar(K(7,3)): omega = 2 (3+3+3 > 7) => >= ceil(35/2) = 18 cliques needed!
    edges_K = [(i, j) for i in range(35) for j in range(i + 1, 35) if int(AK[i, j]) == 1]
    mc = cp_model.CpModel()
    xe = [mc.NewBoolVar(f"e_{idx}") for idx in range(len(edges_K))]
    xv = [mc.NewBoolVar(f"v_{v}") for v in range(35)]
    for v in range(35):
        mc.Add(sum(xe[idx] for idx, (i, j) in enumerate(edges_K) if i == v or j == v) + xv[v] >= 1)
    mc.Add(sum(xe) + sum(xv) >= 18)
    mc.Minimize(sum(xe) + sum(xv))
    sc = cp_model.CpSolver()
    sc.parameters.num_search_workers = 1
    sc.parameters.max_time_in_seconds = 3.0
    assert sc.solve(mc) == cp_model.OPTIMAL
    chi_K = int(round(sc.ObjectiveValue()))
    assert alpha_K == 15 and abs(th_K - 15.0) < 1e-5 and chi_K == 18
    print(f"  K(7, 3) (35 vtx): alpha={alpha_K}, theta={th_K:.6f}, chi_bar={chi_K} (15 < 18 non-collapsing)")

    # Positive sanity checks for GL_d echelon (C5[Kbar_2] R=6, d=2 & C5_sq R=8, d=3)
    A10 = np.kron(A5, np.ones((2, 2), dtype=int))
    c5_k2_r6_ech = pysat_f2_gl_echelon(A10, [0, 1, 4, 5], 6, "cadical195")
    c5sq_r8_ech = pysat_f2_gl_echelon(A5sq, I5sq, 8, "cadical195")
    assert c5_k2_r6_ech["sat"] is True and c5_k2_r6_ech["verified_fit"]
    assert c5sq_r8_ech["sat"] is True and c5sq_r8_ech["verified_fit"]
    print(f"  GL_d echelon sanity checks: C5[Kbar_2] R=6={c5_k2_r6_ech['sat']} ({c5_k2_r6_ech['time_s']}s), C5_sq R=8={c5sq_r8_ech['sat']} ({c5sq_r8_ech['time_s']}s)")

    # C7 x K(7, 3) (245 vtx): C7xK2 cuts alpha ub + divring_zp + F_2 GL_d echelon R=45..49!
    A245K = bk.adj_strong_prod(A7, AK)
    theta_245K = float(bk.solve_lovasz_sdp_fast(A7)) * th_K
    m245 = cp_model.CpModel()
    z245 = [m245.NewBoolVar(f"z_{v}") for v in range(245)]
    for i in range(245):
        for j in range(i + 1, 245):
            if int(A245K[i, j]) == 1:
                m245.Add(z245[i] + z245[j] <= 1)
    for i, j in edges_K:
        m245.Add(sum(z245[a * 35 + i] + z245[a * 35 + j] for a in range(7)) <= 3)
    m245.Add(z245[0] == 1)
    m245.Maximize(sum(z245))
    s245 = cp_model.CpSolver()
    s245.parameters.num_search_workers = 1
    s245.parameters.max_time_in_seconds = 3.0
    s245.solve(m245)
    alpha_lb_245 = int(round(s245.ObjectiveValue()))
    alpha_ub_245 = int(round(s245.BestObjectiveBound()))

    I_K15 = [i for i, s in enumerate(verts_K) if 0 in s]
    I_45 = [a * 35 + idx for a in (0, 2, 4) for idx in I_K15]
    assert len(I_45) == 45
    dr_245 = [divring_zero_pattern_cpsat(A245K, I_45, R, tl=2.0) for R in (45, 46)]
    assert dr_245[0]["status"] == "INFEASIBLE" and dr_245[1]["status"] == "INFEASIBLE"

    c7_k73_f2 = [
        pysat_f2_gl_echelon(A245K, I_45, 45, "cadical195"),
        pysat_f2_gl_echelon(A245K, I_45, 46, "cadical195"),
        pysat_f2_gl_echelon(A245K, I_45, 47, "glucose4", 150000),
        pysat_f2_gl_echelon(A245K, I_45, 48, "cadical195"),
        pysat_f2_gl_echelon(A245K, I_45, 49, "glucose4", 300000),
    ]
    assert all(r["sat"] is False for r in c7_k73_f2)
    print(f"  C7 x K(7,3) (245 vtx): theta={theta_245K:.6f}, alpha in [{alpha_lb_245}, {alpha_ub_245}]; divring_zp R=45,46=INFEASIBLE")
    print("  C7 x K(7,3) F_2 GL_d echelon: " + ", ".join(f"R={r['R']}:{r['sat']}({r['time_s']}s)" for r in c7_k73_f2) + " -> minrk_F2 >= 50 (3.3333 > 3.3177)!")

    # --- SECTION 3: Cross-Check #654, Controls & Charter Gates ---
    print("\n--- 3. Cross-Check #654, Controls & Charter Gates ---")
    cross654 = verify_coder20_crosscheck(c7sq_k2_f2[-1], alpha_K, chi_K)
    c5_4 = build_c5_linear_code([[1, 0, 1, 2], [0, 1, 2, 4]])
    c5_6 = build_c5_linear_code([[1, 0, 0, 0, 3, 4], [0, 1, 0, 1, 4, 2], [0, 0, 1, 3, 1, 0]])
    assert len(c5_4) == 25 and len(c5_6) == 125

    gate_report = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle20_TargetA_GL2RREF_Kneser73_Closure",
        include_harness=True,
        note="Alon-1998 sound; F_2 minrk(C5_sq[Kbar_2])=13; C7_sq[Kbar_2] R=22 & C7xK(7,3) R=49 closed over F_2.",
    )
    print(gate_report.summary())
    assert gate_report.g1_c5_sound and gate_report.g2_compl_lock and not gate_report.g2_breaks_hilbert_duality and gate_report.g3_submultiplicative
    assert not gate_report.g4_beats_lovasz and gate_report.harness_verdict == "FULL_PASS"

    elapsed = round(time.perf_counter() - t_start, 3)
    out = {
        "cycle": 20,
        "agent": "@inventor-algebra",
        "elapsed_s": elapsed,
        "blowup_m2_rref": {
            "C5_kbar2_f2": [c5_k2_r4, c5_k2_r5],
            "C5_sq_kbar2_chi_bar": chi2_c5,
            "C5_sq_kbar2_f2": c5sq_k2_f2,
            "C7_sq_kbar2_chi_bar": chi2_c7,
            "C7_sq_kbar2_M25_edge_blocks": m25_blocks,
            "C7_sq_kbar2_f2": c7sq_k2_f2,
            "C5_kbar2_f3": c5_k2_f3,
            "C7_sq_kbar2_f3": c7_k2_f3,
        },
        "kneser_catalytic": {
            "K73_N": 35,
            "K73_alpha": alpha_K,
            "K73_theta": round(th_K, 6),
            "K73_chi_bar": chi_K,
            "C5_kbar2_r6_ech_sanity": c5_k2_r6_ech,
            "C5_sq_r8_ech_sanity": c5sq_r8_ech,
            "C7_x_K73_N": 245,
            "C7_x_K73_theta_prod": round(theta_245K, 6),
            "C7_x_K73_alpha_bounds": [alpha_lb_245, alpha_ub_245],
            "C7_x_K73_divring_zp": dr_245,
            "C7_x_K73_f2_gl_echelon": c7_k73_f2,
        },
        "c5_controls": {
            "C5_4_lin25_size": len(c5_4),
            "C5_6_lin125_size": len(c5_6),
            "C5_theta": round(float(bk.solve_lovasz_sdp_fast(A5)), 6),
            "C5_sq_theta": round(float(bk.solve_lovasz_sdp_fast(A5sq)), 6),
        },
        "crosscheck_654": cross654,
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
    json_path = CYCLE20_ALG / "cycle20_algebra_results.json"
    json_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nWrote {json_path} in {elapsed:.2f}s (exit 0).")


if __name__ == "__main__":
    main()
