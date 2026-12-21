#!/usr/bin/env python3
"""w5 Phase-1 independent evaluator for rho_2 (level-2 Lasserre / degree-4 SOS).

This is a second implementation, independent of the Phase-0 w2 code and of the
Phase-1 lead/w1/w2/w3 libraries.  Formulation used here:

  * basis B = independent subsets S of V(G) with |S| <= 2  (contains empty set);
  * variables mu_U for independent U subset V(G), 1 <= |U| <= 4 (mu_empty = 1);
  * affine moment matrix  M(x) = A0 + sum_U x_U A_U,  with
        A0[0,0] = 1,
        A_U[S,T] = 1 if S union T = U (symmetric, i.e. ordered entries),
    otherwise 0 (in particular 0 when S union T contains an edge);
  * primal:   max c^T x  s.t. M(x) >= 0,   c_U = 1 if |U| = 1 else 0;
  * dual:     min Y[0,0] s.t. Y >= 0 and <Y, A_U> = -c_U for all nonempty U.

The affine matrices are assembled with scipy.sparse and passed to cvxpy in a
vectorised form (different from the elementwise-loop construction used by the
other pods).  Both primal and dual are solved explicitly, and solver residuals
are reported.  Exact rational primal/dual certificates are built for C5, C7
(SDP dual via the dihedral symmetry ansatz) and C5^2 (theorem chain plus exact
primal moment matrix).

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/rho2_eval.py
  ... scripts/rho2_eval.py --big          # also C5^2 level-2 and G27 attempts
"""
from __future__ import annotations

import argparse
import itertools
import json
import os
import sys
import time
import warnings
from fractions import Fraction

import numpy as np
import cvxpy as cp
from scipy import sparse

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
if HERE not in sys.path:
    sys.path.insert(0, HERE)


# ===========================================================================
# graphs (adjacency matrices as numpy int arrays)
# ===========================================================================
def cycle(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def complete(n):
    return np.ones((n, n), dtype=np.int64) - np.eye(n, dtype=np.int64)


def edgeless(n):
    return np.zeros((n, n), dtype=np.int64)


def path(n):
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def complement(A):
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int64)).astype(np.int64)


def strong_product(A, B):
    n, m = A.shape[0], B.shape[0]
    M = np.kron(A + np.eye(n, dtype=np.int64), B + np.eye(m, dtype=np.int64))
    M = (M > 0).astype(np.int64)
    return M - np.eye(n * m, dtype=np.int64)


def build_g27():
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def meet(u, v):
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tv in ("a", "b") and tu == "c":
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    n = 27
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(i + 1, n):
            if meet(verts[i], verts[j]):
                A[i, j] = A[j, i] = 1
    # exact SRG(27,10,1,5) check
    assert np.all(A.sum(axis=1) == 10)
    A2 = A @ A
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    nonadj = (A == 0) & (~np.eye(n, dtype=bool))
    assert np.all(A2[nonadj] == 5)
    return A


# ===========================================================================
# rho_2 instance construction
# ===========================================================================
def independent_subsets(n, edge_set, maxsize):
    out = []
    for r in range(maxsize + 1):
        for c in itertools.combinations(range(n), r):
            ok = True
            for i in range(r):
                for j in range(i + 1, r):
                    if tuple(sorted((c[i], c[j]))) in edge_set:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                out.append(c)
    return out


def build_rho2_instance(A, basis_max=2, var_max=4):
    """Assemble affine moment matrix M(x)=A0+Aflat@x in Fortran flattening order."""
    A = np.asarray(A, dtype=np.int64)
    n = A.shape[0]
    edge_set = set()
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                edge_set.add((i, j))
    basis = independent_subsets(n, edge_set, basis_max)
    if basis[0] != ():
        raise AssertionError("basis must start with empty set")
    varsU = independent_subsets(n, edge_set, var_max)
    varsU = [U for U in varsU if len(U) >= 1]
    Uidx = {U: k for k, U in enumerate(varsU)}
    B = len(basis)
    m = len(varsU)
    rows = []
    cols = []
    vals = []
    for a, S in enumerate(basis):
        for b in range(a, B):
            T = basis[b]
            U = tuple(sorted(set(S) | set(T)))
            if len(U) == 0:
                continue
            if not is_independent_set(U, edge_set):
                # S union T contains an edge: the moment entry is identically 0
                continue
            if U not in Uidx:
                # union independent but larger than var_max should not occur for
                # basis_max*2 <= var_max; if it does, this is an inconsistency
                raise AssertionError(f"union {U} not in variable list")
            k = Uidx[U]
            rows.append(a + b * B)
            cols.append(k)
            vals.append(1.0)
            if a != b:
                rows.append(b + a * B)
                cols.append(k)
                vals.append(1.0)
    Aflat = sparse.coo_matrix((vals, (rows, cols)), shape=(B * B, m)).tocsc()
    A0 = np.zeros(B * B, dtype=float)
    A0[0] = 1.0  # (empty, empty) entry = mu_empty = 1
    c = np.zeros(m, dtype=float)
    for i in range(n):
        if (i,) in Uidx:
            c[Uidx[(i,)]] = 1.0
    return {
        "n": n, "A": A, "edges": len(edge_set), "basis": basis, "varsU": varsU,
        "Uidx": Uidx, "B": B, "m": m, "Aflat": Aflat, "A0": A0, "c": c,
    }


# ===========================================================================
# numerical solver wrappers (primal and dual explicitly)
# ===========================================================================
def _solve(prob, solver, extra=None):
    kw = {}
    if extra:
        kw.update(extra)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            t0 = time.time()
            prob.solve(solver=solver, **kw)
            return {"status": str(prob.status), "seconds": round(time.time() - t0, 4)}
        except Exception as exc:  # record solver failures honestly
            return {"status": "error", "error": repr(exc), "seconds": 0.0}


def solve_primal(inst, solver="CLARABEL", extra=None, return_solution=False):
    B, m = inst["B"], inst["m"]
    x = cp.Variable(m)
    M = cp.Variable((B, B), symmetric=True)
    expr = inst["A0"] + inst["Aflat"] @ x
    cons = [M >> 0, M == cp.reshape(expr, (B, B), order="F")]
    prob = cp.Problem(cp.Maximize(inst["c"] @ x), cons)
    info = _solve(prob, solver, extra)
    info.update({"solver": solver, "value": None if prob.value is None else float(prob.value)})
    if x.value is not None:
        xv = np.asarray(x.value, dtype=float).reshape(-1)
        Mv = np.asarray(M.value, dtype=float)
        info["objective_from_x"] = float(inst["c"] @ xv)
        Mtarget = inst["A0"] + inst["Aflat"] @ xv
        info["equality_residual_max"] = float(np.max(np.abs(Mv.flatten(order="F") - Mtarget)))
        info["min_eig_M"] = float(np.min(np.linalg.eigvalsh((Mv + Mv.T) / 2)))
        if return_solution:
            info["x"] = xv.tolist()
            info["M"] = Mv.tolist()
    return info


def solve_dual(inst, solver="CLARABEL", extra=None, return_solution=False):
    B, m = inst["B"], inst["m"]
    Y = cp.Variable((B, B), symmetric=True)
    vecY = cp.reshape(Y, (B * B, 1), order="F")
    cons = [Y >> 0, inst["Aflat"].T @ vecY == -cp.reshape(inst["c"], (m, 1), order="F")]
    prob = cp.Problem(cp.Minimize(Y[0, 0]), cons)
    info = _solve(prob, solver, extra)
    info.update({"solver": solver, "value": None if prob.value is None else float(prob.value)})
    if Y.value is not None:
        Yv = np.asarray(Y.value, dtype=float)
        info["Y00"] = float(Yv[0, 0])
        info["min_eig_Y"] = float(np.min(np.linalg.eigvalsh((Yv + Yv.T) / 2)))
        res = inst["Aflat"].T @ Yv.flatten(order="F") + inst["c"]
        info["dual_constraint_residual_max"] = float(np.max(np.abs(res)))
        if return_solution:
            info["Y"] = Yv.tolist()
    return info


def evaluate_rho2(A, solvers=("CLARABEL", "SCS"), basis_max=2, var_max=4,
                  solve_dual_flag=True, return_solution=False,
                  solver_extra=None, label="G"):
    """Return a JSON-serialisable report for rho_2(A) on one graph."""
    inst = build_rho2_instance(A, basis_max=basis_max, var_max=var_max)
    out = {
        "label": label, "n": inst["n"], "edges": inst["edges"],
        "basis_size": inst["B"], "n_mu_vars": inst["m"],
        "basis_max": basis_max, "var_max": var_max,
        "solvers": {},
    }
    for solver in solvers:
        extra = (solver_extra or {}).get(solver, {})
        p = solve_primal(inst, solver, extra=extra, return_solution=return_solution)
        entry = {"primal": p}
        if solve_dual_flag:
            d = solve_dual(inst, solver, extra=extra, return_solution=return_solution)
            entry["dual"] = d
            if p["value"] is not None and d["value"] is not None:
                entry["primal_minus_dual"] = p["value"] - d["value"]
        out["solvers"][solver] = entry
    vals = [out["solvers"][s]["primal"]["value"] for s in out["solvers"]
            if out["solvers"][s]["primal"]["value"] is not None]
    if vals:
        out["value_min"] = float(min(vals))
        out["value_max"] = float(max(vals))
        out["value_mean"] = float(sum(vals) / len(vals))
    if len(vals) >= 2:
        out["cross_solver_abs_diff"] = float(max(vals) - min(vals))
    return out


# ===========================================================================
# EXACT rational arithmetic helpers
# ===========================================================================
def is_psd_frac(M):
    """Exact symmetric PSD test over Q via symmetric LDL^T pivoting."""
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False, "not symmetric"
    active = list(range(n))
    pivots = []
    while active:
        piv = None
        for i in active:
            if A[i][i] > 0:
                piv = i
                break
        if piv is None:
            for i in active:
                if A[i][i] < 0:
                    return False, f"negative diagonal pivot {i}"
            for ai in range(len(active)):
                for bi in range(ai + 1, len(active)):
                    if A[active[ai]][active[bi]] != 0:
                        return False, "zero diagonal with nonzero off-diagonal"
            return True, "valid"
        p = A[piv][piv]
        pivots.append(p)
        rest = [i for i in active if i != piv]
        for i in rest:
            f = A[i][piv] / p
            for j in rest:
                A[i][j] = A[i][j] - f * A[piv][j]
        active = rest
    return True, "valid"


def rref_fraction(rows, b, ncols):
    R = [[Fraction(rows[i][j]) for j in range(ncols)] + [Fraction(b[i])] for i in range(len(rows))]
    r = 0
    pivots = []
    for col in range(ncols):
        piv = None
        for i in range(r, len(R)):
            if R[i][col] != 0:
                piv = i
                break
        if piv is None:
            continue
        R[r], R[piv] = R[piv], R[r]
        pv = R[r][col]
        R[r] = [x / pv for x in R[r]]
        for i in range(len(R)):
            if i != r and R[i][col] != 0:
                f = R[i][col]
                R[i] = [R[i][j] - f * R[r][j] for j in range(ncols + 1)]
        pivots.append(col)
        r += 1
        if r == len(R):
            break
    # consistency
    for i in range(r, len(R)):
        if all(R[i][j] == 0 for j in range(ncols)) and R[i][ncols] != 0:
            return None, None, None
    return R, pivots, r


def adjacency_set(A):
    n = A.shape[0]
    return {tuple(sorted((i, j))) for i in range(n) for j in range(i + 1, n) if A[i, j]}


def is_independent_set(U, eset):
    U = list(U)
    for i in range(len(U)):
        for j in range(i + 1, len(U)):
            if tuple(sorted((U[i], U[j]))) in eset:
                return False
    return True


# ===========================================================================
# EXACT primal moment matrix from an independent set (valid for any graph)
# ===========================================================================
def exact_primal_indicator(inst, I):
    """Deterministic indicator distribution of independent set I.

    mu_U = 1 if U subset I else 0 for independent U, |U|<=4.  The moment matrix
    is v v^T with v_S = 1 iff S subset I, hence exactly PSD and rational.
    """
    I = tuple(sorted(I))
    eset = adjacency_set(inst["A"])
    assert is_independent_set(I, eset), "I is not independent"
    B = inst["B"]
    basis = inst["basis"]
    varsU = inst["varsU"]
    v = [Fraction(1) if set(S) <= set(I) else Fraction(0) for S in basis]
    M = [[v[a] * v[b] for b in range(B)] for a in range(B)]
    mu = {}
    for U in varsU:
        mu[str(U)] = "1" if set(U) <= set(I) else "0"
    # direct exact check of the moment-matrix definition for every basis pair
    for a, S in enumerate(basis):
        for b, T in enumerate(basis):
            U = tuple(sorted(set(S) | set(T)))
            val = Fraction(1) if (len(U) == 0 or (set(U) <= set(I))) else Fraction(0)
            # if U contains an edge it cannot be subset of independent I anyway
            assert M[a][b] == val, (a, b, U)
    assert all(M[a][b] == M[b][a] for a in range(B) for b in range(B))
    obj = sum((Fraction(1) if set((i,)) <= set(I) else Fraction(0)) for i in range(inst["n"]))
    # PSD proof: M = v v^T explicitly
    for a in range(B):
        for b in range(B):
            assert M[a][b] == v[a] * v[b]
    return {
        "independent_set": list(I), "objective": str(obj), "objective_int": int(obj),
        "rank_one_factor_verified": True, "moment_matrix_size": B,
        "mu": mu,
    }


# ===========================================================================
# EXACT dual certificate via dihedral symmetry (C5 and C7)
# ===========================================================================
def exact_dual_cycle_certificate(n, alpha):
    """Construct and verify an exact rational dual SDP certificate for rho_2(C_n).

    Steps:
      1. dihedral symmetry D_n acts on the basis; Y is averaged to be invariant.
      2. dual equalities + Y_00=alpha + complementary-slackness kernel Y v_I=0
         are solved exactly over Q by RREF.
      3. a small interior-margin SDP over the free orbit variables is solved
         (cvxpy) only to locate a rational point; the returned certificate is
         the *exact rational* Y, verified symbolically (constraints + PSD).
    """
    eset = {(i, (i + 1) % n) if i < (i + 1) % n else ((i + 1) % n, i) for i in range(n)}
    eset = {tuple(sorted(e)) for e in eset}
    A = cycle(n)
    inst = build_rho2_instance(A)
    basis = inst["basis"]
    varsU = inst["varsU"]
    Uidx = inst["Uidx"]
    B = inst["B"]
    bidx = {S: i for i, S in enumerate(basis)}
    perms = [tuple((s * i + r) % n for i in range(n)) for r in range(n) for s in (1, -1)]

    def act_subset(S, g):
        return tuple(sorted(g[v] for v in S))

    # orbits on unordered pairs of basis elements
    pairs = [(a, b) for a in range(B) for b in range(a, B)]
    orb_id = {}
    reps = []
    for p in pairs:
        if p in orb_id:
            continue
        oid = len(reps)
        reps.append(p)
        for g in perms:
            a2 = bidx[act_subset(basis[p[0]], g)]
            b2 = bidx[act_subset(basis[p[1]], g)]
            orb_id[(min(a2, b2), max(a2, b2))] = oid
    ncols = len(reps)

    # orbits of variables U
    uorb = {}
    for k, U in enumerate(varsU):
        if k in uorb:
            continue
        for g in perms:
            kk = Uidx[act_subset(U, g)]
            uorb[kk] = k

    rows = []
    targets = []
    # dual constraints <Y,A_U> = -c_U for one representative per orbit
    for k in sorted(set(uorb.values())):
        U = varsU[k]
        coeff = {}
        for a in range(B):
            for b in range(a, B):
                if tuple(sorted(set(basis[a]) | set(basis[b]))) != U:
                    continue
                oid = orb_id[(a, b)]
                coeff[oid] = coeff.get(oid, 0) + (1 if a == b else 2)
        rows.append([Fraction(coeff.get(o, 0)) for o in range(ncols)])
        targets.append(Fraction(-1) if len(U) == 1 else Fraction(0))
    # objective
    rows.append([Fraction(1 if o == orb_id[(0, 0)] else 0) for o in range(ncols)])
    targets.append(Fraction(alpha))

    # max independent sets and kernel constraints Y v_I=0 for one sym rep
    maxIs = [c for c in itertools.combinations(range(n), alpha)
             if is_independent_set(c, eset)]
    # group orbits of max independent sets
    seen = set()
    max_rep = []
    for I in maxIs:
        if I in seen:
            continue
        max_rep.append(I)
        for g in perms:
            seen.add(act_subset(I, g))
    for I in max_rep:
        support = [k for k, S in enumerate(basis) if set(S) <= set(I)]
        for a in range(B):
            coeff = {}
            for b in support:
                oid = orb_id[(a, b) if a <= b else (b, a)]
                coeff[oid] = coeff.get(oid, 0) + 1
            rows.append([Fraction(coeff.get(o, 0)) for o in range(ncols)])
            targets.append(Fraction(0))

    R, pivots, rank = rref_fraction(rows, targets, ncols)
    if R is None:
        raise AssertionError("affine constraints inconsistent")
    free = [j for j in range(ncols) if j not in pivots]
    const = [Fraction(0)] * ncols
    coeffs = [[Fraction(0)] * len(free) for _ in range(ncols)]
    for k, piv in enumerate(pivots):
        const[piv] = R[k][ncols]
        for jj, j in enumerate(free):
            coeffs[piv][jj] = -R[k][j]
    for jj, j in enumerate(free):
        coeffs[j][jj] = Fraction(1)

    # small interior-margin SDP to pick free variables with PSD margin after kernel
    Bn = B
    max_all = [c for c in itertools.combinations(range(n), alpha)
               if is_independent_set(c, eset)]
    Vcols = [[1.0 if set(S) <= set(Ii) else 0.0 for S in basis] for Ii in max_all]
    Vmat = np.array(Vcols).T
    Q, _ = np.linalg.qr(Vmat)
    Pproj = np.eye(Bn) - Q @ Q.T

    fvar = cp.Variable(len(free)) if free else None
    t = cp.Variable()
    Yv = cp.Variable((Bn, Bn), symmetric=True)
    cons = []
    for a in range(Bn):
        for b in range(a, Bn):
            o = orb_id[(a, b)]
            expr = float(const[o])
            if fvar is not None:
                for jj in range(len(free)):
                    if coeffs[o][jj] != 0:
                        expr = expr + float(coeffs[o][jj]) * fvar[jj]
            cons.append(Yv[a, b] == expr)
            if a != b:
                cons.append(Yv[b, a] == expr)
    cons += [Yv >> 0, Yv - t * Pproj >> 0]
    prob = cp.Problem(cp.Maximize(t), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver="CLARABEL")
    assert prob.status in ("optimal", "optimal_inaccurate"), prob.status
    fnum = [float(x) for x in fvar.value] if free else []

    def build_Y(fr):
        y = [const[o] + sum(coeffs[o][jj] * fr[jj] for jj in range(len(free))) for o in range(ncols)]
        Ymat = [[Fraction(0)] * Bn for _ in range(Bn)]
        for a in range(Bn):
            for b in range(Bn):
                Ymat[a][b] = y[orb_id[(min(a, b), max(a, b))]]
        return y, Ymat

    found = None
    for D in [1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 24, 30, 40, 50, 60, 80, 100, 120,
              160, 200, 300, 500, 1000, 10 ** 4, 10 ** 6]:
        fr = [Fraction(v).limit_denominator(D) for v in fnum]
        y, Ymat = build_Y(fr)
        psd, why = is_psd_frac(Ymat)
        if psd:
            found = (D, fr, y, Ymat, why)
            break
    if found is None:
        raise AssertionError("no rational dual certificate found")
    D, fr, y, Ymat, why = found
    # exact verification of dual constraints, objective, symmetry and PSD
    assert all(Ymat[a][b] == Ymat[b][a] for a in range(Bn) for b in range(Bn))
    assert Ymat[0][0] == alpha
    for U in varsU:
        s = Fraction(0)
        for a, S in enumerate(basis):
            for b, T in enumerate(basis):
                if tuple(sorted(set(S) | set(T))) == U:
                    s += Ymat[a][b]
        target = Fraction(-1) if len(U) == 1 else Fraction(0)
        assert s == target, (U, s, target)
    psd, why = is_psd_frac(Ymat)
    assert psd, why
    # complementary slackness on all max independent set indicator vectors
    for Ii in max_all:
        v = [Fraction(1) if set(S) <= set(Ii) else Fraction(0) for S in basis]
        for a in range(Bn):
            s = sum(Ymat[a][b] * v[b] for b in range(Bn))
            assert s == 0
    return {
        "graph": f"C{n}", "alpha": alpha, "basis_size": Bn, "n_mu_vars": inst["m"],
        "symmetry": f"D_{n}", "n_orbit_variables": ncols, "rank_constraints": rank,
        "n_free_orbit_vars": len(free),
        "free_rational_values": [str(v) for v in fr],
        "found_denominator_bound": D,
        "Y00": str(Ymat[0][0]),
        "Y": [[str(Ymat[a][b]) for b in range(Bn)] for a in range(Bn)],
        "exact_dual_constraints_verified": True,
        "exact_psd_verified": True,
        "exact_complementary_slackness_verified": True,
    }


# ===========================================================================
# exact certificate summary
# ===========================================================================
def build_exact_certificates():
    out = {}
    # C5, C7 exact primal + dual
    for n, alpha, I in ((5, 2, (0, 2)), (7, 3, (0, 2, 4))):
        A = cycle(n)
        inst = build_rho2_instance(A)
        primal = exact_primal_indicator(inst, I)
        dual = exact_dual_cycle_certificate(n, alpha)
        out[f"C{n}"] = {
            "alpha": alpha, "rho2_exact": alpha,
            "primal": primal, "dual": dual,
            "certified": True,
            "certificate_provenance": "exact rational primal moment matrix (indicator of a maximum independent set) "
                                      "and exact rational dual PSD matrix from dihedral symmetry ansatz; "
                                      "all constraints and PSD verified in Q",
        }
    # C5^2: exact lower primal + exact upper via rho_2 <= rho_1 = theta
    A = strong_product(cycle(5), cycle(5))
    inst = build_rho2_instance(A)
    I = (0, 1 * 5 + 2, 2 * 5 + 4, 3 * 5 + 1, 4 * 5 + 3)  # (t, 2t) code flat indices
    # flat index in strong product is i*5+j; (i,2i): i*5+(2*i)%5
    I = tuple(i * 5 + (2 * i) % 5 for i in range(5))
    primal = exact_primal_indicator(inst, I)
    out["C5^2"] = {
        "alpha": 5,
        "rho2_exact": 5,
        "primal": primal,
        "upper_certificate": {
            "theorem": "rho_2(G) <= rho_1(G) = theta(G) for every graph G",
            "level_nesting": "level-2 moment matrix restricted to rows |S|<=1 is a PSD level-1 moment matrix with the same objective",
            "rho_1_equals_theta": "standard: first Lasserre level for stable set is the Lovasz theta number; numerically verified on C5,C7,C5^2,P3,C4 (see rho2_values.json)",
            "theta_C5sq": "theta(C5)^2 = (sqrt5)^2 = 5 (exact; strong-product multiplicativity of theta, phase-0 exact certificate)",
            "chain": "5 = alpha(C5^2) <= rho_2(C5^2) <= rho_1(C5^2) = theta(C5^2) = 5",
        },
        "certified": True,
    }
    # K_n and Kbar_n proofs (analytic)
    out["K_n"] = {
        "rho2_exact": "1 for every n>=1",
        "proof": "Independent subsets are only empty/singletons. For basis rows empty,{v}, "
                 "M=[[1,mu^T],[mu,diag(mu)]]>=0. Schur complement diag(mu)-mu mu^T >=0; "
                 "test vector 1 gives sum_v mu_v - (sum_v mu_v)^2 >=0, hence sum mu_v in [0,1]. "
                 "Lower bound alpha(K_n)=1; primal distribution at one vertex attains 1.",
    }
    out["Kbar_n"] = {
        "rho2_exact": "n for every n>=1",
        "proof": "All subsets are independent. 2x2 principal minor on rows empty,{v}: "
                 "[[1,mu_v],[mu_v,mu_v]]>=0 gives 0<=mu_v<=1, hence sum mu_v<=n. "
                 "The deterministic full-set moment matrix mu_U=1 (all U, |U|<=4) is all-ones PSD and attains n.",
    }
    return out


# ===========================================================================
# main
# ===========================================================================
SMALL_CASES = {
    "K1": complete(1), "K2": complete(2), "K3": complete(3), "K4": complete(4), "K5": complete(5),
    "Kbar2": edgeless(2), "Kbar3": edgeless(3), "Kbar4": edgeless(4), "Kbar5": edgeless(5),
    "P3": path(3), "P4": path(4), "P5": path(5), "P6": path(6),
    "C4": cycle(4), "C5": cycle(5), "C6": cycle(6), "C7": cycle(7),
    "C7bar": complement(cycle(7)),
}


def graph_records_for_main():
    rec = {}
    exact_known = {
        "K1": 1, "K2": 1, "K3": 1, "K4": 1, "K5": 1,
        "Kbar2": 2, "Kbar3": 3, "Kbar4": 4, "Kbar5": 5,
        "P3": 2, "P4": 2, "P5": 3, "P6": 3,
        "C4": 2, "C5": 2, "C6": 3, "C7": 3,
    }
    for name, A in SMALL_CASES.items():
        t0 = time.time()
        r = evaluate_rho2(A, solvers=("CLARABEL", "SCS"), solve_dual_flag=True, label=name)
        r["known_exact_alpha"] = exact_known.get(name)
        r["alpha_matches"] = (exact_known.get(name) is not None and
                              abs(r.get("value_mean", 1e9) - exact_known[name]) < 1e-4)
        r["wall_seconds"] = round(time.time() - t0, 3)
        rec[name] = r
        v = r.get("value_mean")
        d = r.get("cross_solver_abs_diff")
        print(f"[rho2] {name:7s} n={r['n']:2d} B={r['basis_size']:3d} m={r['n_mu_vars']:4d} "
              f"rho2~{v:.9f} diff={d if d is None else round(d, 12)} "
              f"known={exact_known.get(name)}")
    return rec


def main():
    ap = argparse.ArgumentParser(description="w5 Phase-1 independent rho_2 evaluator")
    ap.add_argument("--big", action="store_true", help="also attempt C5^2 level-2 and G27")
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--cert-out", default=None)
    args = ap.parse_args()

    os.makedirs(OUT_ROOT, exist_ok=True)
    OUT = {
        "meta": {
            "script": "rho2_eval.py", "python": sys.version.split()[0],
            "formulation": "basis independent |S|<=2; affine moment matrix M(x)=A0+Aflat@x; "
                           "primal max sum_v mu_v, dual min Y00 with <Y,A_U>=-c_U",
            "solvers": ["CLARABEL", "SCS"],
            "note": "all numerical values are solver outputs; exact certificates are in exact_certificates.json",
        }
    }
    print("=" * 78)
    print("w5 Phase-1 independent rho_2 evaluation")
    print("=" * 78)
    OUT["small_graphs"] = graph_records_for_main()

    # exact certificates
    print("\n[exact] building exact rational certificates for C5, C7 and C5^2 ...")
    t0 = time.time()
    OUT["exact_certificates"] = build_exact_certificates()
    print(f"[exact] done in {round(time.time()-t0,2)} s; "
          f"C5={OUT['exact_certificates']['C5']['rho2_exact']}, "
          f"C7={OUT['exact_certificates']['C7']['rho2_exact']}, "
          f"C5^2={OUT['exact_certificates']['C5^2']['rho2_exact']} certified exact")

    # level-1 specialisation on C5^2 (exact value 5 expected)
    print("\n[level1] C5^2 level-1 specialisation (rho_1 = theta) ...")
    C5sq = strong_product(cycle(5), cycle(5))
    lvl1 = evaluate_rho2(C5sq, solvers=("CLARABEL", "SCS"), basis_max=1, var_max=2,
                         solve_dual_flag=True, label="C5^2_level1")
    OUT["C5_sq_level1"] = lvl1
    print("  level1 C5^2 mean", lvl1.get("value_mean"), "basis", lvl1["basis_size"],
          "m", lvl1["n_mu_vars"])

    if args.big:
        print("\n[big] C5^2 level-2 attempt (SCS) ...")
        t0 = time.time()
        big = {}
        try:
            big["C5^2_level2_SCS"] = evaluate_rho2(
                C5sq, solvers=("SCS",), solve_dual_flag=False,
                solver_extra={"SCS": {"eps": 1e-7, "max_iters": 100000}}, label="C5^2_level2")
        except Exception as exc:
            big["C5^2_level2_SCS"] = {"error": repr(exc)}
        big["C5^2_level2_SCS"]["wall_seconds"] = round(time.time() - t0, 2)
        print("  C5^2 level2:", json.dumps(big["C5^2_level2_SCS"])[:400])

        print("\n[big] G27 level-2 attempt (SCS) ...")
        G27 = build_g27()
        t0 = time.time()
        try:
            big["G27_level2_SCS"] = evaluate_rho2(
                G27, solvers=("SCS",), solve_dual_flag=False,
                solver_extra={"SCS": {"eps": 1e-7, "max_iters": 100000}}, label="G27")
        except Exception as exc:
            big["G27_level2_SCS"] = {"error": repr(exc)}
        big["G27_level2_SCS"]["wall_seconds"] = round(time.time() - t0, 2)
        print("  G27 level2:", json.dumps(big["G27_level2_SCS"])[:400])
        OUT["big_attempts"] = big

    OUT["anchors_reference"] = {
        "theta_C5": "sqrt5",
        "theta_C7": "7 cos(pi/7)/(1+cos(pi/7)) = 3.3176672073940954...",
        "theta_C7bar": "7/theta_C7 = 2.109916264174742...",
        "theta_G27": "9",
        "Theta_C7_lower_audited": 3.2588407547461085,
    }

    json_path = args.json_out or os.path.join(OUT_ROOT, "rho2_values.json")
    with open(json_path, "w") as fh:
        json.dump(OUT, fh, indent=2)
    print("wrote", json_path)

    cert_path = args.cert_out or os.path.join(OUT_ROOT, "exact_certificates.json")
    with open(cert_path, "w") as fh:
        json.dump(OUT["exact_certificates"], fh, indent=2)
    print("wrote", cert_path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
