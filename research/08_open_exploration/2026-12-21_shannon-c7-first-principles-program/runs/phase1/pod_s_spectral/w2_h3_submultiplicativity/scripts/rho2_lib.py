#!/usr/bin/env python3
"""Independent implementation of the level-2 Lasserre (degree-4 SOS) bound rho_2.

Definition (used everywhere in this directory):
  basis B = { S subset V(G) : S independent, |S| <= 2 }
  variables mu_U for independent U subset V(G), |U| <= 4, mu_empty = 1
  moment matrix M_{S,T} = mu_{S union T} if S union T is independent, else 0
  rho_2(G) = max sum_{v in V} mu_{{v}}  subject to  M >= 0.

This file contains:
  * generic_sdp(A): full SDP (small graphs);
  * invariant_sdp(A, gens): exact symmetry reduction: restrict mu to be invariant under a
    subgroup <gens> <= Aut(G).  By convexity + invariance of the objective an invariant
    optimizer exists, so the optimum is unchanged.  Only orbits of independent subsets
    of size <= 4 become variables; the moment matrix is built as a linear combination of
    sparse 0/1 matrices.  Works for targeted graphs up to 49 vertices (C7^2).
  * graph utilities, automorphism group generators for C_n^2, C_m boxtimes C_n,
    exact alpha by MILP, theta by SDP.
"""
from __future__ import annotations

import itertools
import math
import time

import cvxpy as cp
import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, lil_matrix


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - A - np.eye(n, dtype=int)


def strong(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    M = (np.kron(A + np.eye(n, dtype=int), B + np.eye(m, dtype=int)) > 0).astype(int)
    return M - np.eye(n * m, dtype=int)


def complete(n: int) -> np.ndarray:
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int)


def edgeless(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


# ---------------------------------------------------------------------------
# independent sets as bitmasks
# ---------------------------------------------------------------------------
def independent_masks(A: np.ndarray, kmax: int = 4):
    n = A.shape[0]
    adjmask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adjmask[i] = m
    out = []
    for k in range(kmax + 1):
        for U in itertools.combinations(range(n), k):
            mask = 0
            for u in U:
                mask |= 1 << u
            mm = mask
            ok = True
            while mm:
                lsb = mm & -mm
                i = lsb.bit_length() - 1
                mm ^= lsb
                if adjmask[i] & mm:
                    ok = False
                    break
            if ok:
                out.append(mask)
    return out


def apply_mask(mask: int, g) -> int:
    out = 0
    m = mask
    while m:
        lsb = m & -m
        i = lsb.bit_length() - 1
        out |= 1 << g[i]
        m ^= lsb
    return out


# ---------------------------------------------------------------------------
# automorphism group generators
# ---------------------------------------------------------------------------
def _cycle_aut_gens(n: int):
    return [(i + 1) % n for i in range(n)], [(-i) % n for i in range(n)]


def gens_cycle(n: int):
    """Generators of D_n acting on C_n."""
    return list(_cycle_aut_gens(n))


def gens_cycle_square(n: int):
    """Generators of (D_n x D_n) : S_2 acting on C_n boxtimes C_n (vertices (a,b))."""
    r, s = _cycle_aut_gens(n)
    N = n * n
    r1 = [r[a] * n + b for a in range(n) for b in range(n)]
    s1 = [s[a] * n + b for a in range(n) for b in range(n)]
    r2 = [a * n + r[b] for a in range(n) for b in range(n)]
    s2 = [a * n + s[b] for a in range(n) for b in range(n)]
    sw = [b * n + a for a in range(n) for b in range(n)]
    return [r1, s1, r2, s2, sw]


def gens_product(n: int, m: int):
    """Generators of D_n x D_m acting on C_n boxtimes C_m (vertices a*m+b)."""
    rn, sn = _cycle_aut_gens(n)
    rm, sm = _cycle_aut_gens(m)
    return [
        [rn[a] * m + b for a in range(n) for b in range(m)],
        [sn[a] * m + b for a in range(n) for b in range(m)],
        [a * m + rm[b] for a in range(n) for b in range(m)],
        [a * m + sm[b] for a in range(n) for b in range(m)],
    ]


# ---------------------------------------------------------------------------
# generic SDP (small graphs)
# ---------------------------------------------------------------------------
def generic_sdp(A: np.ndarray, solver: str = "CLARABEL", verbose: bool = False):
    t0 = time.time()
    n = A.shape[0]
    subs = independent_masks(A, 4)
    subs_set = set(subs)
    basis = sorted([s for s in subs if s.bit_count() <= 2], key=lambda m: (m.bit_count(), m))
    b = len(basis)
    # variables for nonempty independent subsets
    varname = {}
    for U in subs:
        if U != 0:
            varname[U] = cp.Variable()
    rows = []
    for p in range(b):
        row = []
        Sp = basis[p]
        for q in range(b):
            U = Sp | basis[q]
            if U not in subs_set:
                row.append(0.0)
            elif U == 0:
                row.append(1.0)
            else:
                row.append(varname[U])
        rows.append(row)
    M = cp.bmat(rows)
    obj = sum(varname[1 << i] for i in range(n))
    prob = cp.Problem(cp.Maximize(obj), [M >> 0])
    try:
        val = prob.solve(solver=solver, verbose=verbose)
        return {
            "value": None if val is None else float(val),
            "status": str(prob.status),
            "solver": solver,
            "seconds": round(time.time() - t0, 3),
            "n": n,
            "basis_size": b,
            "num_mu_vars": len(varname),
        }
    except Exception as e:  # pragma: no cover
        return {"value": None, "status": "error: " + str(e), "solver": solver, "seconds": round(time.time() - t0, 3)}


# ---------------------------------------------------------------------------
# symmetry-reduced SDP (invariant pseudoexpectations)
# ---------------------------------------------------------------------------
def orbit_ids(subsets, gens):
    parent = {m: m for m in subsets}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for m in subsets:
        for g in gens:
            m2 = apply_mask(m, g)
            if m2 in parent:
                ra, rb = find(m), find(m2)
                if ra != rb:
                    parent[rb] = ra
    roots = {}
    ids = {}
    for m in subsets:
        r = find(m)
        if r not in roots:
            roots[r] = len(roots)
        ids[m] = roots[r]
    sizes = [0] * len(roots)
    for m, o in ids.items():
        sizes[o] += 1
    return ids, sizes


def invariant_sdp(
    A: np.ndarray,
    gens,
    solver: str = "SCS",
    verbose: bool = False,
    max_iters=None,
    solver_opts=None,
    return_matrices: bool = False,
):
    """rho_2 of A restricted to <gens>-invariant pseudoexpectations (same optimum)."""
    t0 = time.time()
    n = A.shape[0]
    subs = independent_masks(A, 4)
    t_enum = time.time() - t0
    ids, sizes = orbit_ids(subs, gens)
    t_orb = time.time() - t0 - t_enum
    basis = sorted([s for s in subs if s.bit_count() <= 2], key=lambda m: (m.bit_count(), m))
    b = len(basis)
    empty_id = ids[0]
    var_orb = [o for o in range(len(sizes)) if o != empty_id]
    col = {o: c for c, o in enumerate(var_orb)}
    nv = len(var_orb)

    # entries: bitmask-of-orbit per (p,q) in upper triangle
    entry_orbit = {}
    for p in range(b):
        Sp = basis[p]
        for q in range(p, b):
            U = Sp | basis[q]
            if U in ids:
                entry_orbit[(p, q)] = ids[U]

    # group entries by variable orbit -> sparse symmetric 0/1 matrices
    grouped = {c: ([], []) for c in range(nv)}
    crows, ccols = [], []
    for (p, q), o in entry_orbit.items():
        if o == empty_id:
            crows.append(p)
            ccols.append(q)
            if p != q:
                crows.append(q)
                ccols.append(p)
        else:
            c = col[o]
            rr, cc = grouped[c]
            rr.append(p)
            cc.append(q)
            if p != q:
                rr.append(q)
                cc.append(p)
    sparse_mats = []
    for c in range(nv):
        rr, cc = grouped[c]
        if rr:
            sparse_mats.append(sparse.csr_matrix((np.ones(len(rr)), (rr, cc)), shape=(b, b)))
        else:
            sparse_mats.append(sparse.csr_matrix((b, b)))
    constm = sparse.csr_matrix((np.ones(len(crows)), (crows, ccols)), shape=(b, b))
    t_mats = time.time() - t0

    x = cp.Variable(nv)
    expr = cp.Constant(constm)
    for c in range(nv):
        expr = expr + x[c] * sparse_mats[c]
    # objective: sum over vertices of mu({v})
    obj = 0
    for i in range(n):
        m = 1 << i
        o = ids[m]
        if o == empty_id:
            obj = obj + 1.0
        else:
            obj = obj + x[col[o]]
    prob = cp.Problem(cp.Maximize(obj), [expr >> 0])
    t_build = time.time() - t0
    kw = {} if solver_opts is None else dict(solver_opts)
    if max_iters is not None:
        kw["max_iters"] = max_iters
    try:
        t_s = time.time()
        val = prob.solve(solver=solver, verbose=verbose, **kw)
        t_solve = time.time() - t_s
        out = {
            "value": None if val is None else float(val),
            "status": str(prob.status),
            "solver": solver,
            "n": n,
            "basis_size": b,
            "num_orbits_all_subsets": len(sizes),
            "num_vars": nv,
            "nnz_moment": int(len(crows) + sum(len(grouped[c][0]) for c in range(nv))),
            "times": {
                "enumerate": round(t_enum, 2),
                "orbits": round(t_orb, 2),
                "matrices": round(t_mats, 2),
                "build_problem": round(t_build, 2),
                "solve": round(t_solve, 2),
                "total": round(time.time() - t0, 2),
            },
        }
        if return_matrices:
            out["_basis"] = basis
            out["_sparse_mats"] = sparse_mats
            out["_const"] = constm
            out["_ids"] = ids
            out["_col"] = col
        return out
    except Exception as e:  # pragma: no cover
        return {
            "value": None,
            "status": "error: " + str(e),
            "solver": solver,
            "n": n,
            "basis_size": b,
            "num_vars": nv,
            "seconds": round(time.time() - t0, 2),
        }


# ---------------------------------------------------------------------------
# exact alpha via MILP and theta via SDP
# ---------------------------------------------------------------------------
def alpha_milp(A: np.ndarray, time_limit=None):
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j]]
    m = len(edges)
    M = lil_matrix((m, n), dtype=float)
    for r, (i, j) in enumerate(edges):
        M[r, i] = 1
        M[r, j] = 1
    opts = {}
    if time_limit is not None:
        opts["time_limit"] = time_limit
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(csc_matrix(M), -np.inf, np.ones(m)),
        options=opts,
    )
    val = None if res.fun is None else int(round(-res.fun))
    witness = None
    if res.x is not None:
        witness = [int(i) for i in range(n) if res.x[i] > 0.5]
    return {"value": val, "status": int(res.status), "message": str(res.message), "witness_size": None if witness is None else len(witness), "witness": witness}


def theta_sdp(A: np.ndarray, solver: str = "CLARABEL"):
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = np.argwhere(np.triu(A, 1) == 1)
    if len(edges):
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        val = prob.solve(solver=solver)
        return {"value": float(val), "status": str(prob.status), "solver": solver}
    except Exception as e:  # pragma: no cover
        return {"value": None, "status": str(e), "solver": solver}
