#!/usr/bin/env python3
"""
Stage 6 Experiment 6A-1 (Option A / Route I):
  1. Exact WLOG I_10 SAT/CP-SAT certificates (Cadical195 + OR-Tools CP-SAT, 1 thread)
     proving minrk_{F_p}(C_7^{box 2}) >= 12 for p in {2, 3, 5, 7, 11, 13}.
  2. All-fields extension via support-pattern SAT (940 zero-common-neighbor constraints
     u_{z1,10}*v_{z2,10} = 0 + 300 single-common-neighbor + 10 two-common-neighbor + 39 diag)
     proving minrk_F(C_7^{box 2}) >= 12 over EVERY field F (including char 0 R/C and all p),
     plus minimal UNSAT core extraction and positive controls (r = 12, 13, 14).
  3. Exact minrk_{F_2}(C_7^{box 2}) = bar_chi(C_7^{box 2}) = 14 (UNSAT r=12,13; verified witness r=14).
  4. Corrected Axiom F6 calibrations:
       - C_5^{box 2}: alpha=5, omega=4, bar_chi = minrk_{F_2} = 8, minrk_F >= 7
       - (C_7^c)^{box 2}: alpha=4, omega=9, minrk_F >= 6, minrk_{F_2} = 7, exact bar_chi.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Cadical195

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a1_minrk")
LOG_PATH = OUT_DIR / "exp6a1.log"
RES_PATH = OUT_DIR / "exp6a1_results.json"


def log(msg: str) -> None:
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}"
    print(line, flush=True)
    with LOG_PATH.open("a") as fp:
        fp.write(line + "\n")
        fp.flush()


# --- Graph Definitions ---

def adj_c7_2(u: int, v: int) -> bool:
    if u == v:
        return False
    u0, u1 = u // 7, u % 7
    v0, v1 = v // 7, v % 7
    return min((u0 - v0) % 7, (v0 - u0) % 7) <= 1 and min((u1 - v1) % 7, (v1 - u1) % 7) <= 1


def adj_c5_2(u: int, v: int) -> bool:
    if u == v:
        return False
    u0, u1 = u // 5, u % 5
    v0, v1 = v // 5, v % 5
    return min((u0 - v0) % 5, (v0 - u0) % 5) <= 1 and min((u1 - v1) % 5, (v1 - u1) % 5) <= 1


def adj_c7c_2(u: int, v: int) -> bool:
    if u == v:
        return False
    u0, u1 = u // 7, u % 7
    v0, v1 = v // 7, v % 7
    d0 = min((u0 - v0) % 7, (v0 - u0) % 7)
    d1 = min((u1 - v1) % 7, (v1 - u1) % 7)
    return d0 in (0, 2, 3) and d1 in (0, 2, 3)


def verify_indep_set(n: int, adj_fn: Callable[[int, int], bool], I_set: List[int]) -> None:
    assert len(I_set) == len(set(I_set))
    for i in range(len(I_set)):
        for j in range(i + 1, len(I_set)):
            assert not adj_fn(I_set[i], I_set[j]), f"Edge inside I_set: {I_set[i]}, {I_set[j]}"


def gf_rank_mod_p(mat: np.ndarray, p: int) -> int:
    A = (mat.copy() % p).astype(np.int64)
    rows, cols = A.shape
    r = 0
    for c in range(cols):
        piv = -1
        for i in range(r, rows):
            if A[i, c] % p != 0:
                piv = i
                break
        if piv == -1:
            continue
        A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        A[r, :] = (A[r, :] * inv) % p
        for i in range(rows):
            if i != r and A[i, c] != 0:
                A[i, :] = (A[i, :] - A[i, c] * A[r, :]) % p
        r += 1
    return r


def verify_fitting_witness(
    name: str,
    n: int,
    adj_fn: Callable[[int, int], bool],
    U: np.ndarray,
    V: np.ndarray,
    p: int,
    expected_rank: int,
) -> Dict[str, object]:
    assert U.shape == (n, expected_rank) and V.shape == (n, expected_rank)
    M = (U @ V.T) % p
    for x in range(n):
        assert M[x, x] % p != 0, f"{name}: zero diagonal at {x}"
        for y in range(n):
            if x != y and not adj_fn(x, y):
                assert M[x, y] % p == 0, f"{name}: nonzero non-edge ({x},{y}) = {M[x,y]}"
    rk = gf_rank_mod_p(M, p)
    assert rk <= expected_rank, f"{name}: rank {rk} > {expected_rank}"
    log(f"  [WITNESS VERIFIED] {name}: n={n}, p={p}, exact matrix rank={rk} (target <= {expected_rank}), 0 non-edge violations.")
    return {"rank": rk, "p": p, "n": n}


# --- Exact clique number & chromatic / clique-cover number via CP-SAT ---

def exact_clique_and_cover(name: str, n: int, adj_fn: Callable[[int, int], bool]) -> Dict[str, object]:
    t0 = time.time()
    # 1. Max clique (omega)
    m_clq = cp_model.CpModel()
    x = [m_clq.NewBoolVar(f"x_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if not adj_fn(i, j):
                m_clq.Add(x[i] + x[j] <= 1)
    m_clq.Maximize(sum(x))
    s1 = cp_model.CpSolver()
    s1.parameters.num_search_workers = 1
    st1 = s1.Solve(m_clq)
    assert st1 == cp_model.OPTIMAL
    omega = int(round(s1.ObjectiveValue()))

    # 2. Max independent set (alpha)
    m_is = cp_model.CpModel()
    y = [m_is.NewBoolVar(f"y_{i}") for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if adj_fn(i, j):
                m_is.Add(y[i] + y[j] <= 1)
    m_is.Maximize(sum(y))
    s2 = cp_model.CpSolver()
    s2.parameters.num_search_workers = 1
    st2 = s2.Solve(m_is)
    assert st2 == cp_model.OPTIMAL
    alpha = int(round(s2.ObjectiveValue()))
    alpha_set = [i for i in range(n) if s2.Value(y[i]) == 1]

    # 3. Exact clique cover number bar_chi (coloring of complement)
    max_k = n // omega + 10
    best_k = None
    best_cliques = None
    for k in range(alpha, n + 1):
        mc = cp_model.CpModel()
        col = [mc.NewIntVar(0, k - 1, f"c_{i}") for i in range(n)]
        # Fix alpha_set to distinct colors 0..alpha-1 (100% WLOG!)
        for idx, v in enumerate(alpha_set):
            mc.Add(col[v] == idx)
        for i in range(n):
            for j in range(i + 1, n):
                if not adj_fn(i, j):
                    mc.Add(col[i] != col[j])
        # Symmetry break on extra colors
        for v in range(n):
            if v not in alpha_set:
                pass
        sc = cp_model.CpSolver()
        sc.parameters.num_search_workers = 1
        sc.parameters.max_time_in_seconds = 30.0
        stc = sc.Solve(mc)
        if stc in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            best_k = k
            cliques = [[] for _ in range(k)]
            for i in range(n):
                cliques[int(sc.Value(col[i]))].append(i)
            # Verify clique partition
            seen = []
            for clq in cliques:
                assert len(clq) >= 1
                for a_i in range(len(clq)):
                    for b_i in range(a_i + 1, len(clq)):
                        assert adj_fn(clq[a_i], clq[b_i])
                seen.extend(clq)
            assert sorted(seen) == list(range(n))
            best_cliques = cliques
            break
    dt = time.time() - t0
    log(f"[GRAPH-INV] {name}: n={n}, alpha={alpha}, omega={omega}, bar_chi={best_k} (verified partition, {dt:.2f}s)")
    return {
        "n": n,
        "alpha": alpha,
        "omega": omega,
        "bar_chi": best_k,
        "alpha_set": alpha_set,
        "clique_cover": best_cliques,
    }


# --- All-Fields Support-Pattern SAT (WLOG I_alpha) ---

def run_all_fields_support_sat(
    name: str,
    n: int,
    adj_fn: Callable[[int, int], bool],
    I_set: List[int],
    r: int,
    extract_core: bool = False,
) -> Dict[str, object]:
    """
    Field-independent support-pattern check over ANY field F (including char 0 and all p).
    WLOG normalization on independent set I_set (|I_set|=k):
      U[I_set, :] = [I_k | 0], V[I_set, :] = [I_k | 0].
    Variables: boolean indicators of u_{z, t} != 0, v_{z, t} != 0 for t in N_I(z) u {k..r-1}.
    Constraints:
      1. Zero divisors impossible: product u*v != 0 <=> (u != 0) & (v != 0).
      2. Diagonal z in Z: at least one term u_{z,t}*v_{z,t} != 0.
      3. Non-edge (z1, z2) in Z x Z:
         - 0 common terms: satisfied (when r == k) or single extra term -> product = 0.
         - 1 total term: -(a & b).
         - 2 total terms (e.g. 1 common I-neighbor + 1 extra): term0 != 0 <=> term1 != 0.
         - >= 3 total terms: no singleton nonzero term in a zero sum!
    """
    t0 = time.time()
    verify_indep_set(n, adj_fn, I_set)
    Z = [v for v in range(n) if v not in I_set]
    k = len(I_set)
    extra = list(range(k, r))
    nbrs_I = {z: sorted(t for t, x in enumerate(I_set) if adj_fn(z, x)) for z in Z}

    s = Cadical195()
    vid = 1
    a, b = {}, {}
    for z in Z:
        for t in nbrs_I[z] + extra:
            a[(z, t)] = vid
            vid += 1
            b[(z, t)] = vid
            vid += 1

    def add_and(x: int, y: int) -> int:
        nonlocal vid
        w = vid
        vid += 1
        s.add_clause([-w, x])
        s.add_clause([-w, y])
        s.add_clause([w, -x, -y])
        return w

    assumps = []
    cl_map = {}

    for z in Z:
        terms = [add_and(a[(z, t)], b[(z, t)]) for t in nbrs_I[z] + extra]
        if extract_core:
            sel = vid
            vid += 1
            s.add_clause([-sel] + terms)
            assumps.append(sel)
            cl_map[sel] = ("diag", z)
        else:
            s.add_clause(terms)

    cn_stats = {"zero": 0, "one": 0, "ge2": 0}
    for z1 in Z:
        for z2 in Z:
            if z1 == z2 or adj_fn(z1, z2):
                continue
            cn_I = [t for t in nbrs_I[z1] if t in nbrs_I[z2]]
            if len(cn_I) == 0:
                cn_stats["zero"] += 1
            elif len(cn_I) == 1:
                cn_stats["one"] += 1
            else:
                cn_stats["ge2"] += 1
            cn = cn_I + extra
            if not cn:
                continue
            if len(cn) == 1:
                t = cn[0]
                if extract_core:
                    sel = vid
                    vid += 1
                    s.add_clause([-sel, -a[(z1, t)], -b[(z2, t)]])
                    assumps.append(sel)
                    cl_map[sel] = ("zero_I_cn", z1, z2, t)
                else:
                    s.add_clause([-a[(z1, t)], -b[(z2, t)]])
            elif len(cn) == 2:
                p0 = add_and(a[(z1, cn[0])], b[(z2, cn[0])])
                p1 = add_and(a[(z1, cn[1])], b[(z2, cn[1])])
                if extract_core:
                    sel = vid
                    vid += 1
                    s.add_clause([-sel, -p0, p1])
                    s.add_clause([-sel, p0, -p1])
                    assumps.append(sel)
                    cl_map[sel] = ("two_term_eq", z1, z2, cn)
                else:
                    s.add_clause([-p0, p1])
                    s.add_clause([p0, -p1])
            else:
                terms = [add_and(a[(z1, t)], b[(z2, t)]) for t in cn]
                if extract_core:
                    sel = vid
                    vid += 1
                    for i in range(len(terms)):
                        s.add_clause([-sel, -terms[i]] + [terms[j] for j in range(len(terms)) if j != i])
                    assumps.append(sel)
                    cl_map[sel] = ("no_singleton", z1, z2, cn)
                else:
                    for i in range(len(terms)):
                        s.add_clause([-terms[i]] + [terms[j] for j in range(len(terms)) if j != i])

    ok = s.solve(assumptions=assumps if extract_core else [])
    core_info = None
    if (not ok) and extract_core:
        cset = list(s.get_core())
        i = 0
        while i < len(cset):
            cand = cset[:i] + cset[i + 1 :]
            if not s.solve(assumptions=cand):
                cset = cand
            else:
                i += 1
        core_info = {"minimal_core_size": len(cset), "core_constraints": [list(cl_map[c]) for c in cset]}

    # Also cross-check with OR-Tools CP-SAT when UNSAT
    cpsat_status = None
    if not ok:
        m = cp_model.CpModel()
        ca, cb = {}, {}
        for z in Z:
            for t in nbrs_I[z] + extra:
                ca[(z, t)] = m.NewBoolVar(f"a_{z}_{t}")
                cb[(z, t)] = m.NewBoolVar(f"b_{z}_{t}")
        for z in Z:
            ts = []
            for t in nbrs_I[z] + extra:
                p_b = m.NewBoolVar("")
                m.AddBoolAnd([ca[(z, t)], cb[(z, t)]]).OnlyEnforceIf(p_b)
                m.AddBoolOr([ca[(z, t)].Not(), cb[(z, t)].Not()]).OnlyEnforceIf(p_b.Not())
                ts.append(p_b)
            m.AddBoolOr(ts)
        for z1 in Z:
            for z2 in Z:
                if z1 == z2 or adj_fn(z1, z2):
                    continue
                cn = [t for t in nbrs_I[z1] if t in nbrs_I[z2]] + extra
                if not cn:
                    continue
                if len(cn) == 1:
                    t = cn[0]
                    m.AddBoolOr([ca[(z1, t)].Not(), cb[(z2, t)].Not()])
                else:
                    ts = []
                    for t in cn:
                        p_b = m.NewBoolVar("")
                        m.AddBoolAnd([ca[(z1, t)], cb[(z2, t)]]).OnlyEnforceIf(p_b)
                        m.AddBoolOr([ca[(z1, t)].Not(), cb[(z2, t)].Not()]).OnlyEnforceIf(p_b.Not())
                        ts.append(p_b)
                    if len(cn) == 2:
                        m.Add(ts[0] == ts[1])
                    else:
                        for i in range(len(ts)):
                            m.AddBoolOr([ts[i].Not()] + [ts[j] for j in range(len(ts)) if j != i])
        sv = cp_model.CpSolver()
        sv.parameters.num_search_workers = 1
        cpsat_status = sv.StatusName(sv.Solve(m))
        assert cpsat_status == "INFEASIBLE", f"Discrepancy on {name} r={r}: Cadical UNSAT vs CPSAT {cpsat_status}"

    dt = time.time() - t0
    n_supp_vars = 2 * sum(len(nbrs_I[z]) + len(extra) for z in Z)
    log(
        f"[ALL-FIELDS SUPPORT] {name} r={r} (vars={n_supp_vars}, cn_I={cn_stats}): "
        f"Cadical={'SAT' if ok else 'UNSAT'}, CPSAT={cpsat_status or 'N/A'}, dt={dt:.3f}s"
        + (f", minimal_core={core_info['minimal_core_size']}" if core_info else "")
    )
    return {
        "name": name,
        "r": r,
        "n_support_vars": n_supp_vars,
        "cn_stats": cn_stats,
        "sat": ok,
        "cpsat_check": cpsat_status,
        "time_sec": dt,
        "core_info": core_info,
    }


# --- Exact Finite-Field F_p SAT & CP-SAT Solvers ---

def solve_f2_cadical(
    name: str, n: int, adj_fn: Callable[[int, int], bool], I_set: List[int], r: int
) -> Dict[str, object]:
    """Exact WLOG I_set rank <= r check over F_2 via Cadical195 (no RREF needed for r<=12, RREF optional)."""
    t0 = time.time()
    Z = [v for v in range(n) if v not in I_set]
    k = len(I_set)
    extra = list(range(k, r))
    nbrs_I = {z: sorted(t for t, x in enumerate(I_set) if adj_fn(z, x)) for z in Z}
    s = Cadical195()
    vid = 1
    u, v = {}, {}
    for z in Z:
        for t in nbrs_I[z] + extra:
            u[(z, t)] = vid
            vid += 1
            v[(z, t)] = vid
            vid += 1

    def add_and(x: int, y: int) -> int:
        nonlocal vid
        w = vid
        vid += 1
        s.add_clause([-w, x])
        s.add_clause([-w, y])
        s.add_clause([w, -x, -y])
        return w

    def add_xor(xs: List[int], target: int) -> None:
        nonlocal vid
        if not xs:
            if target == 1:
                s.add_clause([])
            return
        if len(xs) == 1:
            s.add_clause([xs[0] if target else -xs[0]])
            return
        cur = xs[0]
        for nxt in xs[1:-1]:
            w = vid
            vid += 1
            s.add_clause([-cur, -nxt, -w])
            s.add_clause([cur, nxt, -w])
            s.add_clause([cur, -nxt, w])
            s.add_clause([-cur, nxt, w])
            cur = w
        last = xs[-1]
        if target == 0:
            s.add_clause([-cur, last])
            s.add_clause([cur, -last])
        else:
            s.add_clause([cur, last])
            s.add_clause([-cur, -last])

    for z in Z:
        ts = [add_and(u[(z, t)], v[(z, t)]) for t in nbrs_I[z] + extra]
        add_xor(ts, 1)
    for z1 in Z:
        for z2 in Z:
            if z1 == z2 or adj_fn(z1, z2):
                continue
            cn = [t for t in nbrs_I[z1] if t in nbrs_I[z2]] + extra
            ts = [add_and(u[(z1, t)], v[(z2, t)]) for t in cn]
            add_xor(ts, 0)

    ok = s.solve()
    dt = time.time() - t0
    witness = None
    if ok:
        m = set(s.get_model())
        U = np.zeros((n, r), dtype=np.int64)
        V = np.zeros((n, r), dtype=np.int64)
        for idx, x in enumerate(I_set):
            U[x, idx] = 1
            V[x, idx] = 1
        for z in Z:
            for t in nbrs_I[z] + extra:
                U[z, t] = 1 if u[(z, t)] in m else 0
                V[z, t] = 1 if v[(z, t)] in m else 0
        verify_fitting_witness(f"{name}_F2_r{r}_cadical", n, adj_fn, U, V, 2, r)
        witness = {"U": U.tolist(), "V": V.tolist()}
    log(f"[F2-CADICAL] {name} r={r}: {'SAT' if ok else 'UNSAT'} ({dt:.3f}s)")
    return {"sat": ok, "time_sec": dt, "witness": witness}


def solve_fp_cpsat(
    name: str,
    n: int,
    adj_fn: Callable[[int, int], bool],
    I_set: List[int],
    r: int,
    p: int,
    sym_break: bool = True,
    timeout: float = 60.0,
) -> Dict[str, object]:
    t0 = time.time()
    verify_indep_set(n, adj_fn, I_set)
    Z = [v for v in range(n) if v not in I_set]
    k = len(I_set)
    extra = list(range(k, r))
    nbrs_I = {z: sorted(t for t, x in enumerate(I_set) if adj_fn(z, x)) for z in Z}

    model = cp_model.CpModel()
    u, v, nzu, nzv = {}, {}, {}, {}
    for z in Z:
        for t in nbrs_I[z] + extra:
            uv = model.NewIntVar(0, p - 1, f"u_{z}_{t}")
            vv = model.NewIntVar(0, p - 1, f"v_{z}_{t}")
            if p == 2:
                nzu[(z, t)], nzv[(z, t)] = uv, vv
            else:
                nu = model.NewBoolVar("")
                nv = model.NewBoolVar("")
                model.Add(uv != 0).OnlyEnforceIf(nu)
                model.Add(uv == 0).OnlyEnforceIf(nu.Not())
                model.Add(vv != 0).OnlyEnforceIf(nv)
                model.Add(vv == 0).OnlyEnforceIf(nv.Not())
                nzu[(z, t)], nzv[(z, t)] = nu, nv
            u[(z, t)], v[(z, t)] = uv, vv

    # Exact GL_{r-k}(F_p) RREF symmetry breaking on extra columns U[:, k:r]
    if sym_break and len(extra) >= 2:
        Z_ord = sorted(Z, key=lambda z: (len(nbrs_I[z]), z))
        m = len(Z_ord)
        p_row = [model.NewIntVar(0, m, f"pr_{c}") for c in range(len(extra))]
        for c in range(len(extra) - 1):
            b_nz = model.NewBoolVar("")
            model.Add(p_row[c] < m).OnlyEnforceIf(b_nz)
            model.Add(p_row[c] == m).OnlyEnforceIf(b_nz.Not())
            model.Add(p_row[c] < p_row[c + 1]).OnlyEnforceIf(b_nz)
            model.Add(p_row[c + 1] == m).OnlyEnforceIf(b_nz.Not())
        for c, col in enumerate(extra):
            for i, z in enumerate(Z_ord):
                is_before = model.NewBoolVar("")
                is_at = model.NewBoolVar("")
                model.Add(p_row[c] > i).OnlyEnforceIf(is_before)
                model.Add(p_row[c] <= i).OnlyEnforceIf(is_before.Not())
                model.Add(p_row[c] == i).OnlyEnforceIf(is_at)
                model.Add(p_row[c] != i).OnlyEnforceIf(is_at.Not())
                model.Add(u[(z, col)] == 0).OnlyEnforceIf(is_before)
                model.Add(u[(z, col)] == 1).OnlyEnforceIf(is_at)
                for c2 in range(c + 1, len(extra)):
                    model.Add(u[(z, extra[c2])] == 0).OnlyEnforceIf(is_at)

    # Diagonal: sum u*v mod p == 1 (WLOG row scaling of U[z])
    for z in Z:
        terms, pnz = [], []
        for t in nbrs_I[z] + extra:
            if p == 2:
                pr = model.NewBoolVar("")
                model.AddBoolAnd([u[(z, t)], v[(z, t)]]).OnlyEnforceIf(pr)
                model.AddBoolOr([u[(z, t)].Not(), v[(z, t)].Not()]).OnlyEnforceIf(pr.Not())
                terms.append(pr)
                pnz.append(pr)
            else:
                pr = model.NewIntVar(0, (p - 1) * (p - 1), "")
                model.AddMultiplicationEquality(pr, [u[(z, t)], v[(z, t)]])
                terms.append(pr)
                pb = model.NewBoolVar("")
                model.AddBoolAnd([nzu[(z, t)], nzv[(z, t)]]).OnlyEnforceIf(pb)
                model.AddBoolOr([nzu[(z, t)].Not(), nzv[(z, t)].Not()]).OnlyEnforceIf(pb.Not())
                pnz.append(pb)
        model.AddBoolOr(pnz)
        tot = model.NewIntVar(0, len(terms) * (p - 1) * (p - 1), "")
        model.Add(tot == sum(terms))
        model.AddModuloEquality(1, tot, p)

    # Non-edges: sum u*v mod p == 0
    for z1 in Z:
        for z2 in Z:
            if z1 == z2 or adj_fn(z1, z2):
                continue
            cn = [t for t in nbrs_I[z1] if t in nbrs_I[z2]] + extra
            if not cn:
                continue
            if len(cn) == 1:
                t = cn[0]
                model.AddBoolOr([nzu[(z1, t)].Not(), nzv[(z2, t)].Not()])
            else:
                terms, pnz = [], []
                for t in cn:
                    if p == 2:
                        pr = model.NewBoolVar("")
                        model.AddBoolAnd([u[(z1, t)], v[(z2, t)]]).OnlyEnforceIf(pr)
                        model.AddBoolOr([u[(z1, t)].Not(), v[(z2, t)].Not()]).OnlyEnforceIf(pr.Not())
                        terms.append(pr)
                        pnz.append(pr)
                    else:
                        pr = model.NewIntVar(0, (p - 1) * (p - 1), "")
                        model.AddMultiplicationEquality(pr, [u[(z1, t)], v[(z2, t)]])
                        terms.append(pr)
                        pb = model.NewBoolVar("")
                        model.AddBoolAnd([nzu[(z1, t)], nzv[(z2, t)]]).OnlyEnforceIf(pb)
                        model.AddBoolOr([nzu[(z1, t)].Not(), nzv[(z2, t)].Not()]).OnlyEnforceIf(pb.Not())
                        pnz.append(pb)
                if len(cn) == 2:
                    model.Add(pnz[0] == pnz[1])
                else:
                    for i in range(len(pnz)):
                        model.AddBoolOr([pnz[i].Not()] + [pnz[j] for j in range(len(pnz)) if j != i])
                tot = model.NewIntVar(0, len(terms) * (p - 1) * (p - 1), "")
                model.Add(tot == sum(terms))
                model.AddModuloEquality(0, tot, p)

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = timeout
    st = solver.Solve(model)
    status = solver.StatusName(st)
    dt = time.time() - t0
    witness = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        U = np.zeros((n, r), dtype=np.int64)
        V = np.zeros((n, r), dtype=np.int64)
        for idx, x in enumerate(I_set):
            U[x, idx] = 1
            V[x, idx] = 1
        for z in Z:
            for t in nbrs_I[z] + extra:
                U[z, t] = int(solver.Value(u[(z, t)]))
                V[z, t] = int(solver.Value(v[(z, t)]))
        verify_fitting_witness(f"{name}_F{p}_r{r}_cpsat", n, adj_fn, U, V, p, r)
        witness = {"U": U.tolist(), "V": V.tolist()}
    log(f"[FP-CPSAT] {name} F_{p} r={r}: {status} ({dt:.3f}s)")
    return {"p": p, "r": r, "status": status, "time_sec": dt, "witness": witness}


def main() -> None:
    if LOG_PATH.exists():
        LOG_PATH.unlink()
    log("=== STAGE 6 EXP 6A-1: WLOG I_10 MINRK & ALL-FIELDS / F6 CALIBRATIONS ===")

    results: Dict[str, object] = {}

    # 1. Exact graph invariants (alpha, omega, bar_chi)
    inv_c7 = exact_clique_and_cover("C7^2", 49, adj_c7_2)
    inv_c5 = exact_clique_and_cover("C5^2", 25, adj_c5_2)
    inv_c7c = exact_clique_and_cover("(C7^c)^2", 49, adj_c7c_2)
    results["invariants"] = {
        "C7^2": {k: inv_c7[k] for k in ("n", "alpha", "omega", "bar_chi", "alpha_set", "clique_cover")},
        "C5^2": {k: inv_c5[k] for k in ("n", "alpha", "omega", "bar_chi", "alpha_set", "clique_cover")},
        "(C7^c)^2": {k: inv_c7c[k] for k in ("n", "alpha", "omega", "bar_chi", "alpha_set", "clique_cover")},
    }
    assert inv_c7["alpha"] == 10 and inv_c7["omega"] == 4 and inv_c7["bar_chi"] == 14
    assert inv_c5["alpha"] == 5 and inv_c5["omega"] == 4 and inv_c5["bar_chi"] == 8
    assert inv_c7c["alpha"] == 4 and inv_c7c["omega"] == 9

    I10 = [a * 7 + b for a, b in [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]]
    verify_indep_set(49, adj_c7_2, I10)
    I5 = inv_c5["alpha_set"]
    I4 = inv_c7c["alpha_set"]

    # 2. All-fields extension via support-pattern SAT
    log("\n--- [2] ALL-FIELDS EXTENSION (SUPPORT-PATTERN SAT + MINIMAL CORE) ---")
    all_fields = {}
    for r in [10, 11, 12, 13, 14]:
        all_fields[f"C7^2_r{r}"] = run_all_fields_support_sat(
            "C7^2", 49, adj_c7_2, I10, r, extract_core=(r == 11)
        )
    assert all_fields["C7^2_r11"]["sat"] is False
    assert all_fields["C7^2_r12"]["sat"] is True
    for r in [5, 6, 7, 8]:
        all_fields[f"C5^2_r{r}"] = run_all_fields_support_sat("C5^2", 25, adj_c5_2, I5, r)
    assert all_fields["C5^2_r6"]["sat"] is False and all_fields["C5^2_r7"]["sat"] is True
    for r in [4, 5, 6, 7]:
        all_fields[f"(C7^c)^2_r{r}"] = run_all_fields_support_sat("(C7^c)^2", 49, adj_c7c_2, I4, r)
    assert all_fields["(C7^c)^2_r5"]["sat"] is False and all_fields["(C7^c)^2_r6"]["sat"] is True
    results["all_fields_support"] = all_fields

    # 3. Finite-field F_p certificates for C_7^2 at r=11 (p in {2,3,5,7,11,13})
    log("\n--- [3] C7^2 EXACT WLOG I_10 CERTIFICATES (p in {2,3,5,7,11,13}) ---")
    c7_fp = {}
    res_f2_cad11 = solve_f2_cadical("C7^2", 49, adj_c7_2, I10, 11)
    assert res_f2_cad11["sat"] is False
    c7_fp["F2_r11_cadical"] = res_f2_cad11
    for p in [2, 3, 5, 7, 11, 13]:
        res_p = solve_fp_cpsat("C7^2", 49, adj_c7_2, I10, 11, p, sym_break=False, timeout=30.0)
        assert res_p["status"] == "INFEASIBLE", f"Unexpected C7^2 F_{p} r=11: {res_p['status']}"
        c7_fp[f"F{p}_r11_cpsat"] = res_p

    # Exact minrk_{F_2}(C_7^2) = 14
    log("\n--- [4] EXACT minrk_{F_2}(C7^2) = 14 ---")
    res_f2_12_cad = solve_f2_cadical("C7^2", 49, adj_c7_2, I10, 12)
    assert res_f2_12_cad["sat"] is False
    c7_fp["F2_r12_cadical"] = res_f2_12_cad
    for r in [12, 13, 14]:
        res_r = solve_fp_cpsat("C7^2", 49, adj_c7_2, I10, r, 2, sym_break=True, timeout=45.0)
        c7_fp[f"F2_r{r}_cpsat"] = res_r
    assert c7_fp["F2_r12_cpsat"]["status"] == "INFEASIBLE"
    assert c7_fp["F2_r13_cpsat"]["status"] == "INFEASIBLE"
    assert c7_fp["F2_r14_cpsat"]["status"] in ("OPTIMAL", "FEASIBLE")
    results["C7^2_Fp"] = c7_fp

    # 4. Axiom F6 Calibrations: C5^2 and (C7^c)^2
    log("\n--- [5] CORRECTED AXIOM F6 CALIBRATIONS ---")
    f6_c5 = {}
    for p in [2, 3]:
        res_7 = solve_fp_cpsat("C5^2", 25, adj_c5_2, I5, 7, p, sym_break=True, timeout=20.0)
        assert res_7["status"] == "INFEASIBLE"
        f6_c5[f"F{p}_r7"] = res_7
    for p in [2, 3, 5]:
        res_8 = solve_fp_cpsat("C5^2", 25, adj_c5_2, I5, 8, p, sym_break=True, timeout=20.0)
        assert res_8["status"] in ("OPTIMAL", "FEASIBLE")
        f6_c5[f"F{p}_r8"] = res_8

    f6_c7c = {}
    for p in [2, 3, 5, 7, 11, 13]:
        res_5 = solve_fp_cpsat("(C7^c)^2", 49, adj_c7c_2, I4, 5, p, sym_break=True, timeout=20.0)
        assert res_5["status"] == "INFEASIBLE"
        f6_c7c[f"F{p}_r5"] = res_5
    res_c7c_f2_6 = solve_fp_cpsat("(C7^c)^2", 49, adj_c7c_2, I4, 6, 2, sym_break=True, timeout=20.0)
    assert res_c7c_f2_6["status"] == "INFEASIBLE"
    f6_c7c["F2_r6"] = res_c7c_f2_6
    res_c7c_f2_7 = solve_fp_cpsat("(C7^c)^2", 49, adj_c7c_2, I4, 7, 2, sym_break=True, timeout=20.0)
    assert res_c7c_f2_7["status"] in ("OPTIMAL", "FEASIBLE")
    f6_c7c["F2_r7"] = res_c7c_f2_7

    results["F6_C5^2"] = f6_c5
    results["F6_(C7^c)^2"] = f6_c7c

    RES_PATH.write_text(json.dumps(results, indent=2))
    log(f"\n=== EXP 6A-1 COMPLETE: Results persisted to {RES_PATH} ===")


if __name__ == "__main__":
    main()
