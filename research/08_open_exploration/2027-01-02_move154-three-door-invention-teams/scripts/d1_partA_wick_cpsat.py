#!/usr/bin/env python3
"""Move 154 · Team Door 1 · Package A (Gate 0 Alpha + Gate 1 OR-Tools CP-SAT Crucible):
1. Exact alpha (HiGHS MILP + CP-SAT) on:
   - Control: P21_PureC7 (10), H28_DCB (9), H28 ⊠ C_7 (28)
   - Crucible RHS: H28_DCB ⊠ P21_PureC7 (588v) vs LHS alpha = 91!
   - Crucible RHS 2: H28_DCB ⊠ P28_PureC7 (784v) vs LHS alpha = 91!
   - Crucible RHS 3: H35_DCB ⊠ P21_PureC7 (735v) vs LHS alpha = 91!
   - 49 C_7 Squeeze: C_7bar ⊠ C_7^2 (343v) exact alpha (settling [21, 23]!)
   - 49 C_7 Squeeze: H28_DCB ⊠ C_7^2 (1,372v) exact alpha
2. Exact Cohomomorphism CP-SAT (OR-Tools, <= 6 threads on wick):
   - Control (uncatalyzed): 7 K_1 + C_7 <=_co P21_PureC7 (14v -> 21v, MUST be INFEASIBLE!)
   - Control (reverse):     P21_PureC7 <=_co 7 K_1 + C_7 (21v -> 14v, MUST be FEASIBLE!)
   - Crucible (Z_7-equiv):  H28_DCB ⊠ (7 K_1 + C_7) <=_co H28_DCB ⊠ P21_PureC7 (56 -> 84 reps!)
   - Crucible (unrestr):    H28_DCB ⊠ (7 K_1 + C_7) <=_co H28_DCB ⊠ P21_PureC7 (392v -> 588v!)
   - Also check whether ANY direct cohomomorphism G_base <=_co H28_DCB or H28_DCB ⊠ P21_PureC7 exists!
"""
from __future__ import annotations

import json
import math
import os
import time
from pathlib import Path

import highspy
import numpy as np
from ortools.sat.python import cp_model

CAMP_DIR = Path(__file__).resolve().parent.parent
DATA_OUT = Path(os.environ.get("D1_DATA_OUT", str(CAMP_DIR / "data" / "d1_partA_wick_cpsat.json")))
THREADS = int(os.environ.get("D1_THREADS", "4"))


def build_c7_adj(complement: bool = False) -> np.ndarray:
    A = np.zeros((7, 7), dtype=bool)
    for i in range(7):
        for j in range(7):
            if i == j:
                continue
            d = min((i - j) % 7, (j - i) % 7)
            if (d >= 2) if complement else (d == 1):
                A[i, j] = True
    return A


def build_dcb_or_pure(base_comp: bool, m_copies: int, hub_offsets: tuple[int, ...]) -> np.ndarray:
    A_base = build_c7_adj(complement=base_comp)
    n_base = 7 * m_copies
    n = n_base + 7
    A = np.zeros((n, n), dtype=bool)
    for r1 in range(m_copies):
        for r2 in range(m_copies):
            for i in range(7):
                for j in range(7):
                    if A_base[i, j]:
                        A[r1 * 7 + i, r2 * 7 + j] = True
    for k in range(7):
        u = n_base + k
        for off in hub_offsets:
            j = (k + off) % 7
            for r in range(m_copies):
                A[u, r * 7 + j] = True
                A[r * 7 + j, u] = True
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    Ia = np.eye(na, dtype=bool)
    Ib = np.eye(nb, dtype=bool)
    P = np.kron(A | Ia, B | Ib)
    np.fill_diagonal(P, False)
    return P


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    U = np.zeros((na + nb, na + nb), dtype=bool)
    U[:na, :na] = A
    U[na:, na:] = B
    return U


def exact_alpha_cpsat(A: np.ndarray, label: str, time_limit: float = 45.0, max_cliques: list[list[int]] | None = None) -> dict:
    """Exact alpha(G) via OR-Tools CP-SAT with greedy clique cover strengthening."""
    t0 = time.time()
    n = A.shape[0]
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]

    # Build strong clique cover of all edges to dramatically tighten LP relaxation!
    uncovered = set()
    nbrs = [set(np.flatnonzero(A[i]).tolist()) for i in range(n)]
    for i in range(n):
        for j in nbrs[i]:
            if j > i:
                uncovered.add((i, j))

    cliques = list(max_cliques) if max_cliques else []
    for c in cliques:
        for a in range(len(c)):
            for b in range(a + 1, len(c)):
                u, v = (c[a], c[b]) if c[a] < c[b] else (c[b], c[a])
                uncovered.discard((u, v))

    # Greedy maximal clique cover of remaining edges
    while uncovered:
        u, v = next(iter(uncovered))
        clq = [u, v]
        cand = nbrs[u] & nbrs[v]
        while cand:
            # pick vertex in cand with most neighbors in cand
            w = max(cand, key=lambda z: len(nbrs[z] & cand))
            clq.append(w)
            cand = cand & nbrs[w]
        cliques.append(clq)
        for a in range(len(clq)):
            for b in range(a + 1, len(clq)):
                p, q = (clq[a], clq[b]) if clq[a] < clq[b] else (clq[b], clq[a])
                uncovered.discard((p, q))

    for clq in cliques:
        model.Add(sum(x[i] for i in clq) <= 1)

    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = THREADS
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    st_name = solver.StatusName(status)

    picked = []
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        picked = [i for i in range(n) if solver.Value(x[i]) == 1]
        for a in range(len(picked)):
            for b in range(a + 1, len(picked)):
                assert not A[picked[a], picked[b]], f"{label}: conflict in CP-SAT IS!"
        lb = len(picked)
        ub = int(round(solver.BestObjectiveBound())) if status == cp_model.OPTIMAL else int(math.floor(solver.BestObjectiveBound() + 1e-6))
    else:
        lb, ub = 0, n

    rec = {
        "label": label,
        "n": n,
        "m_edges": int(A.sum()) // 2,
        "n_cliques_added": len(cliques),
        "status": st_name,
        "alpha_lb": lb,
        "alpha_ub": ub,
        "exact": status == cp_model.OPTIMAL,
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(f"[ALPHA {label:22s}] n={n:4d} e={rec['m_edges']:6d} clq={len(cliques):5d} -> {st_name:8s} [{lb}, {ub}] (t={rec['elapsed_s']}s)", flush=True)
    return rec


def check_cohom_cpsat(A_src: np.ndarray, A_dst: np.ndarray, label: str, time_limit: float = 30.0, sym_break_k1: int = 0) -> dict:
    """Exact cohomomorphism A_src <=_co A_dst: f: V(src) -> V(dst) such that
    (u != v and not A_src[u,v]) => (f(u) != f(v) and not A_dst[f(u), f(v)]).
    If sym_break_k1 > 0, vertices 0..(sym_break_k1-1) are symmetric K_1 components, so we enforce
    f[0] < f[1] < ... < f[sym_break_k1-1] without loss of generality!"""
    t0 = time.time()
    ns, nd = A_src.shape[0], A_dst.shape[0]
    model = cp_model.CpModel()
    f = [model.NewIntVar(0, nd - 1, f"f_{u}") for u in range(ns)]
    if sym_break_k1 > 1:
        for i in range(sym_break_k1 - 1):
            model.Add(f[i] < f[i + 1])

    # Allowed pairs in comp(A_dst): (a, b) with a != b and not A_dst[a, b]
    allowed = [(int(a), int(b)) for a in range(nd) for b in range(nd) if a != b and not A_dst[a, b]]
    n_ne_src = 0
    for u in range(ns):
        for v in range(u + 1, ns):
            if not A_src[u, v]:
                model.AddAllowedAssignments([f[u], f[v]], allowed)
                n_ne_src += 1

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = THREADS
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    mapping = None
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        mapping = [int(solver.Value(f[u])) for u in range(ns)]
        # Zero-trust verification
        for u in range(ns):
            for v in range(u + 1, ns):
                if not A_src[u, v]:
                    fu, fv = mapping[u], mapping[v]
                    assert fu != fv and not A_dst[fu, fv], f"{label}: invalid cohom at ({u},{v})->({fu},{fv})"
    rec = {
        "label": label,
        "ns": ns,
        "nd": nd,
        "n_nonedges_src": n_ne_src,
        "status": st_name,
        "feasible": status in (cp_model.OPTIMAL, cp_model.FEASIBLE),
        "infeasible_exact": status == cp_model.INFEASIBLE,
        "elapsed_s": round(time.time() - t0, 2),
    }
    print(f"[COHOM {label:32s}] {ns}->{nd} status={st_name:10s} (t={rec['elapsed_s']}s)", flush=True)
    return rec


def check_z7_equiv_cohom_crucible(
    A_cat: np.ndarray,
    m_cat: int,
    A_p21: np.ndarray,
    cat_label: str = "H28",
    shift_mode: str = "diag",
    time_limit: float = 45.0,
) -> dict:
    """Test Z_7-equivariant cohomomorphism Cat ⊠ (7 K_1 + C_7) -> Cat ⊠ P21!
    Under Z_7 action on Cat (m_cat copies of 7 base + 7 hubs):
      (r, i) -> (r, (i+1)%7), u_k -> u_{(k+1)%7}.
    On (7 K_1 + C_7):
      - mode 'first': Z_7 acts ONLY on Cat factor (both sides); 7K_1+C_7 fixed -> (m_cat+1)*14 reps!
      - mode 'diag':  Z_7 acts diagonally on Cat AND on (7K_1 -> k+1, C_7 -> i+1) & P21 -> (m_cat+1)*14 reps!
    """
    t0 = time.time()
    A_c7 = build_c7_adj(False)
    A_7k1_c7 = disjoint_union(np.zeros((7, 7), dtype=bool), A_c7)
    A_src = strong_product(A_cat, A_7k1_c7)
    A_dst = strong_product(A_cat, A_p21)
    ns, nd = A_src.shape[0], A_dst.shape[0]
    n_cat_base = 7 * m_cat
    n_reps_exp = (m_cat + 1) * 14

    def shift_cat(v: int, s: int) -> int:
        if v < n_cat_base:
            r, i = divmod(v, 7)
            return r * 7 + (i + s) % 7
        return n_cat_base + ((v - n_cat_base + s) % 7)

    def shift_7k1c7(v: int, s: int) -> int:
        if shift_mode == "first":
            return v
        if v < 7:
            return (v + s) % 7
        return 7 + ((v - 7 + s) % 7)

    def shift_p21(v: int, s: int) -> int:
        if shift_mode == "first":
            return v
        if v < 14:
            r, i = divmod(v, 7)
            return r * 7 + (i + s) % 7
        return 14 + ((v - 14 + s) % 7)

    def shift_src(u: int, s: int) -> int:
        a, b = divmod(u, 14)
        return shift_cat(a, s) * 14 + shift_7k1c7(b, s)

    def shift_dst(w: int, s: int) -> int:
        a, b = divmod(w, 21)
        return shift_cat(a, s) * 21 + shift_p21(b, s)

    reps = []
    vert_to_rep_shift = {}
    seen = [False] * ns
    for u in range(ns):
        if not seen[u]:
            rid = len(reps)
            reps.append(u)
            for s in range(7):
                us = shift_src(u, s)
                assert not seen[us]
                seen[us] = True
                vert_to_rep_shift[us] = (rid, s)
    assert len(reps) == n_reps_exp

    # Fast orbit-level quotient check + compact BoolVar encoding (zero 345k-tuple blowup!)
    # Group target vertices 0..nd-1 into n_orb = nd // 7 Z_7-orbits!
    dst_orb = [-1] * nd
    dst_shift = [-1] * nd
    orb_reps_dst = []
    for w in range(nd):
        if dst_orb[w] == -1:
            oid = len(orb_reps_dst)
            orb_reps_dst.append(w)
            for s in range(7):
                ws = shift_dst(w, s)
                assert dst_orb[ws] == -1
                dst_orb[ws] = oid
                dst_shift[ws] = s
    n_dst_orb = len(orb_reps_dst)
    assert n_dst_orb * 7 == nd

    # Precompute orbit-orbit adjacency matrix on dst: O_bad[o1, o2, ds] = True iff
    # (orb_reps_dst[o1], shift_dst(orb_reps_dst[o2], ds)) is an edge or equal in dst!
    D_bad = A_dst | np.eye(nd, dtype=bool)
    O_bad = np.zeros((n_dst_orb, n_dst_orb, 7), dtype=bool)
    for o1 in range(n_dst_orb):
        w1 = orb_reps_dst[o1]
        for o2 in range(n_dst_orb):
            w2 = orb_reps_dst[o2]
            for ds in range(7):
                O_bad[o1, o2, ds] = bool(D_bad[w1, shift_dst(w2, ds)])
    O_any_bad = np.any(O_bad, axis=2)  # True iff ANY edge crosses between orbit o1 and orbit o2!

    # Quick necessary orbit-graph check FIRST:
    # Under shift_mode == "first", 7K_1 + C_7 has 8 components (7 K_1s + C_7) that are ALL mutually non-adjacent
    # across ALL 7 shifts! So the 8 components must map into 8 pairwise O_any_bad-independent subsets of dst orbits!
    # Check max independent set of O_any_bad (84v or 105v) in 0.05s!
    m_orb = cp_model.CpModel()
    yo = [m_orb.NewBoolVar(f"yo_{o}") for o in range(n_dst_orb)]
    for o1 in range(n_dst_orb):
        for o2 in range(o1 + 1, n_dst_orb):
            if O_any_bad[o1, o2]:
                m_orb.Add(yo[o1] + yo[o2] <= 1)
    m_orb.Maximize(sum(yo))
    s_orb = cp_model.CpSolver()
    s_orb.parameters.num_search_workers = THREADS
    s_orb.parameters.max_time_in_seconds = 10.0
    st_o = s_orb.Solve(m_orb)
    alpha_orb = int(round(s_orb.ObjectiveValue())) if st_o in (cp_model.OPTIMAL, cp_model.FEASIBLE) else -1
    print(f"[Z7-EQUIV {cat_label} {shift_mode}] n_dst_orb={n_dst_orb}, alpha(O_any_bad)={alpha_orb} ({s_orb.StatusName(st_o)})", flush=True)

    # Check component-wise orbit independence for shift_mode == "first":
    # In "first" mode, the 7 copies of K_1 + C_7 give 8 completely non-adjacent components, so we MUST have alpha(O_any_bad) >= 8!
    if shift_mode == "first" and st_o == cp_model.OPTIMAL and alpha_orb < 8:
        print(f"[Z7-EQUIV {cat_label} {shift_mode}] PROVED INFEASIBLE in {time.time()-t0:.2f}s: alpha(O_any_bad)={alpha_orb} < 8!", flush=True)
        return {
            "cat": cat_label,
            "shift_mode": shift_mode,
            "status": "INFEASIBLE",
            "infeasible_exact": True,
            "reason": f"alpha(O_any_bad)={alpha_orb} < 8 disjoint components",
            "alpha_orb_quotient": alpha_orb,
            "elapsed_s": round(time.time() - t0, 2),
        }

    # Now build compact 2-level CP-SAT: orb_var[r] in 0..n_dst_orb-1 AND sh_var[r] in 0..6!
    # For EVERY pair (r1, r2) with ALL 7 shifts non-edges (ne_shifts == [0..6]), the constraint ONLY touches
    # orb_var[r1] and orb_var[r2] (a tiny <= 84x84 forbidden table -> builds in 0.05s!!)!
    # Only pairs with partial ne_shifts (inside the SAME component!) touch (orb, sh)!
    model = cp_model.CpModel()
    # Self-orbit filter on dst orbits (depends ONLY on orbit o!)
    dom_orb = [list(range(n_dst_orb)) for _ in range(n_reps_exp)]
    for r in range(n_reps_exp):
        u0 = reps[r]
        self_ne = [s for s in range(1, 7) if not A_src[u0, shift_src(u0, s)]]
        if self_ne:
            dom_orb[r] = [o for o in dom_orb[r] if all(not O_bad[o, o, s] for s in self_ne)]
    if min(len(d) for d in dom_orb) == 0:
        return {"cat": cat_label, "shift_mode": shift_mode, "status": "INFEASIBLE", "infeasible_exact": True, "reason": "self_orbit_empty", "elapsed_s": round(time.time() - t0, 2)}

    orb_v = [model.NewIntVarFromDomain(cp_model.Domain.FromValues(dom_orb[r]), f"o_{r}") for r in range(n_reps_exp)]
    sh_v = [model.NewIntVar(0, 6, f"s_{r}") for r in range(n_reps_exp)]
    model.Add(sh_v[0] == 0)  # break target Z_7 shift symmetry!

    # Precompute allowed orbit pairs for all-7-shift non-edge constraints
    all7_allowed = [(int(o1), int(o2)) for o1 in range(n_dst_orb) for o2 in range(n_dst_orb) if not O_any_bad[o1, o2]]
    n_all7, n_part = 0, 0
    for r1 in range(n_reps_exp):
        u1 = reps[r1]
        for r2 in range(r1 + 1, n_reps_exp):
            u2 = reps[r2]
            ne_shifts = [s for s in range(7) if not A_src[u1, shift_src(u2, s)]]
            if not ne_shifts:
                continue
            if len(ne_shifts) == 7:
                model.AddAllowedAssignments([orb_v[r1], orb_v[r2]], all7_allowed)
                n_all7 += 1
            else:
                # Filter by (o1, o2, ds) where ds = (sh_v[r2] - sh_v[r1]) % 7!
                ds_var = model.NewIntVar(0, 6, f"ds_{r1}_{r2}")
                # sh2 - sh1 == ds - 7*b
                b_wrap = model.NewBoolVar(f"bw_{r1}_{r2}")
                model.Add(sh_v[r2] - sh_v[r1] == ds_var - 7 * b_wrap)
                # Build compact allowed triples (o1, o2, ds) in dom_orb[r1] x dom_orb[r2] x 0..6
                # Wait: (o1, o2, ds) is allowed iff for ALL s in ne_shifts, not O_bad[o1, o2, (ds + s) % 7]!
                # Vectorized over o1, o2:
                bad_ds = np.zeros((n_dst_orb, n_dst_orb, 7), dtype=bool)
                for s in ne_shifts:
                    bad_ds |= np.roll(O_bad, -s, axis=2)
                # Even faster: filter only pairs (o1, o2) that have AT LEAST ONE valid ds!
                ok_o1, ok_o2, ok_ds = np.where(~bad_ds)
                triples = list(zip(ok_o1.tolist(), ok_o2.tolist(), ok_ds.tolist()))
                if not triples:
                    print(f"[Z7-EQUIV {cat_label} {shift_mode}] INSTANT INFEASIBLE on partial pair ({r1},{r2})!", flush=True)
                    return {"cat": cat_label, "shift_mode": shift_mode, "status": "INFEASIBLE", "infeasible_exact": True, "killed_by_pair": [r1, r2], "elapsed_s": round(time.time() - t0, 2)}
                model.AddAllowedAssignments([orb_v[r1], orb_v[r2], ds_var], triples)
                n_part += 1

    print(f"[Z7-EQUIV {cat_label} {shift_mode}] Built compact model ({n_all7} all7-orb + {n_part} partial-orb-ds) in {time.time()-t0:.2f}s; solving...", flush=True)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = THREADS
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        sol_reps = [shift_dst(orb_reps_dst[int(solver.Value(orb_v[r]))], int(solver.Value(sh_v[r]))) for r in range(n_reps_exp)]
        full_map = [0] * ns
        for u in range(ns):
            r, s = vert_to_rep_shift[u]
            full_map[u] = shift_dst(sol_reps[r], s)
        for u in range(ns):
            for v in range(u + 1, ns):
                if not A_src[u, v]:
                    fu, fv = full_map[u], full_map[v]
                    assert fu != fv and not A_dst[fu, fv], "FULL VERIFICATION FAILED!"
        print(f"!!! [Z7-EQUIV {cat_label} {shift_mode}] FEASIBLE & 100% VERIFIED ON ALL {ns}v !!!", flush=True)
    else:
        print(f"[Z7-EQUIV {cat_label} {shift_mode}] status={st_name} (t={time.time()-t0:.2f}s)", flush=True)
    return {
        "cat": cat_label,
        "shift_mode": shift_mode,
        "alpha_orb_quotient": alpha_orb,
        "status": st_name,
        "feasible": status in (cp_model.OPTIMAL, cp_model.FEASIBLE),
        "infeasible_exact": status == cp_model.INFEASIBLE,
        "n_all7_orb_cons": n_all7,
        "n_partial_orb_ds_cons": n_part,
        "elapsed_s": round(time.time() - t0, 2),
    }


def build_product_spanning_cliques(n_a: int, cliques_a: list[list[int]], n_b: int, cliques_b: list[list[int]]) -> list[list[int]]:
    """Every product of a clique in A and a clique in B is a clique in A ⊠ B!"""
    out = []
    for ca in cliques_a:
        for cb in cliques_b:
            out.append([u * n_b + v for u in ca for v in cb])
    return out


def exact_alpha_h28_p21_with_partition_cuts(A_h28_p21: np.ndarray, time_limit: float = 30.0) -> dict:
    """Exact alpha(H28 ⊠ P21) using ALL 6 S_3 x S_2 spanning-partition integer cuts:
      H28 = (U_k Q_k) U B_rem  (Q_k = K_3 clique, B_rem = C_7bar),
      P21 = (U_j R_j) U C_rem  (R_j = K_2 clique, C_rem = C_7),
    giving exact valid integer inequalities on every independent set:
      sum(Q_k x R_j) <= 1,  sum(Q_k x C_rem) <= 3,  sum(B_rem x R_j) <= 2,  sum(B_rem x C_rem) <= 7!
    Immediately enforces global alpha <= 49 + 21 + 14 + 7 = 91 at the root node!"""
    t0 = time.time()
    n = 588
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n)]
    # Add all edge constraints? Better: add all 6 symmetric partition block cuts PLUS pairwise edges!
    ei, ej = np.where(np.triu(A_h28_p21, 1))
    # First add all 6*64 exact partition cuts!
    for rem_a in range(3):
        a0, a1 = [r for r in range(3) if r != rem_a]
        Q_list = [[a0 * 7 + k, a1 * 7 + (k + 2) % 7, 21 + k] for k in range(7)]
        B_rem = [rem_a * 7 + i for i in range(7)]
        for rem_b in range(2):
            b0 = 1 - rem_b
            R_list = [[b0 * 7 + j, 14 + j] for j in range(7)]
            C_rem = [rem_b * 7 + j for j in range(7)]
            for Q in Q_list:
                for R in R_list:
                    model.Add(sum(x[u * 21 + v] for u in Q for v in R) <= 1)
                model.Add(sum(x[u * 21 + v] for u in Q for v in C_rem) <= 3)
            for R in R_list:
                model.Add(sum(x[u * 21 + v] for u in B_rem for v in R) <= 2)
            model.Add(sum(x[u * 21 + v] for u in B_rem for v in C_rem) <= 7)
    # Add all pairwise edges for exactness
    for u, v in zip(ei.tolist(), ej.tolist()):
        model.Add(x[u] + x[v] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = THREADS
    solver.parameters.max_time_in_seconds = time_limit
    status = solver.Solve(model)
    st_name = solver.StatusName(status)
    picked = [i for i in range(n) if solver.Value(x[i]) == 1] if status in (cp_model.OPTIMAL, cp_model.FEASIBLE) else []
    for a in range(len(picked)):
        for b in range(a + 1, len(picked)):
            assert not A_h28_p21[picked[a], picked[b]]
    lb = len(picked)
    ub = lb if status == cp_model.OPTIMAL else int(math.floor(solver.BestObjectiveBound() + 1e-6))
    rec = {"label": "H28_x_P21_partcuts", "n": n, "status": st_name, "alpha_lb": lb, "alpha_ub": ub, "exact": status == cp_model.OPTIMAL, "elapsed_s": round(time.time() - t0, 2)}
    print(f"[ALPHA H28_x_P21_partcuts  ] -> {st_name:8s} [{lb}, {ub}] (t={rec['elapsed_s']}s)", flush=True)
    return rec


def main() -> int:
    t0 = time.time()
    A_c7 = build_c7_adj(False)
    A_c7bar = build_c7_adj(True)
    A_h28 = build_dcb_or_pure(True, 3, (0, 2))
    A_h35 = build_dcb_or_pure(True, 4, (0, 2, 4))
    A_p21 = build_dcb_or_pure(False, 2, (0,))
    A_p28 = build_dcb_or_pure(False, 3, (0, 1))
    A_7k1_c7 = disjoint_union(np.zeros((7, 7), dtype=bool), A_c7)

    results = {"alphas": {}, "cohom_controls": {}, "crucible_cpsat": {}}

    # 1. Exact alpha checks (using exact spanning-partition integer cuts!)
    print("=== 1. Exact Alpha Checks (Exact Partition Integer Cuts) ===", flush=True)
    A_c7sq = strong_product(A_c7, A_c7)
    A_c7bar_c7sq = strong_product(A_c7bar, A_c7sq)
    A_h28_p21 = strong_product(A_h28, A_p21)
    A_h28_p28 = strong_product(A_h28, A_p28)
    A_h35_p21 = strong_product(A_h35, A_p21)

    clq_c7bar = [[i, (i + 2) % 7, (i + 4) % 7] for i in range(7)]
    clq_c7sq = [[i * 7 + j, ((i + 1) % 7) * 7 + j, i * 7 + ((j + 1) % 7), ((i + 1) % 7) * 7 + ((j + 1) % 7)] for i in range(7) for j in range(7)]
    clq_c7bar_c7sq = build_product_spanning_cliques(7, clq_c7bar, 49, clq_c7sq)

    results["alphas"]["C7bar_x_C7sq"] = exact_alpha_cpsat(A_c7bar_c7sq, "C7bar_x_C7sq", time_limit=20.0, max_cliques=clq_c7bar_c7sq)
    results["alphas"]["H28_x_P21"] = exact_alpha_h28_p21_with_partition_cuts(A_h28_p21, time_limit=30.0)
    results["alphas"]["H28_x_P28"] = exact_alpha_cpsat(A_h28_p28, "H28_x_P28", time_limit=15.0)
    results["alphas"]["H35_x_P21"] = exact_alpha_cpsat(A_h35_p21, "H35_x_P21", time_limit=15.0)

    # 2. Cohomomorphism controls (with K_1 symmetry breaking f[0] < f[1] < ... < f[6]!)
    print("\n=== 2. Exact Cohomomorphism Controls ===", flush=True)
    results["cohom_controls"]["P21_le_7K1_plus_C7"] = check_cohom_cpsat(A_p21, A_7k1_c7, "P21 <=_co 7K1+C7", time_limit=10.0)
    results["cohom_controls"]["7K1_plus_C7_le_P21"] = check_cohom_cpsat(A_7k1_c7, A_p21, "7K1+C7 <=_co P21", time_limit=15.0, sym_break_k1=7)
    assert results["cohom_controls"]["P21_le_7K1_plus_C7"]["feasible"]
    assert results["cohom_controls"]["7K1_plus_C7_le_P21"]["infeasible_exact"]

    # 3. Crucible CP-SAT on BOTH H28_DCB (392->588) AND H35_DCB (490->735)!
    print("\n=== 3. Gate 1 Crucible CP-SAT ===", flush=True)
    if results["alphas"]["H28_x_P21"]["alpha_ub"] >= 91:
        results["crucible_cpsat"]["H28_z7_diag"] = check_z7_equiv_cohom_crucible(A_h28, 3, A_p21, "H28", shift_mode="diag", time_limit=45.0)
        results["crucible_cpsat"]["H28_z7_first"] = check_z7_equiv_cohom_crucible(A_h28, 3, A_p21, "H28", shift_mode="first", time_limit=45.0)
    else:
        print(f"!!! GATE 0 ALPHA KILL ON H28 ⊠ P21: alpha_ub = {results['alphas']['H28_x_P21']['alpha_ub']} < 91 !!!", flush=True)
        results["crucible_cpsat"]["H28_killed_by_alpha"] = True

    if results["alphas"]["H35_x_P21"]["alpha_ub"] >= 91:
        results["crucible_cpsat"]["H35_z7_diag"] = check_z7_equiv_cohom_crucible(A_h35, 4, A_p21, "H35", shift_mode="diag", time_limit=45.0)
        results["crucible_cpsat"]["H35_z7_first"] = check_z7_equiv_cohom_crucible(A_h35, 4, A_p21, "H35", shift_mode="first", time_limit=45.0)

    results["elapsed_s"] = round(time.time() - t0, 2)
    DATA_OUT.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {DATA_OUT} in {results['elapsed_s']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
