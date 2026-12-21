#!/usr/bin/env python3
"""Exact block-system engine for Pod L Phase 1 (m = 1,2,3).

Provides:
  * exact code/block-system verification (disjointness, separation, H_A);
  * exact canonicalization under Aut(C7^m) x version relabelling
    (Aut(C7^m) = D14 wr S_m: per-coordinate x -> +-x+t and coordinate permutations);
  * row-code weight rule and exact row-code bitmask verification (tiny widths);
  * exact maximum-weight independent set MILP on H_A^{boxtimes N} using highspy;
    the incumbent is always re-verified with exact integers;
  * vertex-weighted Lovasz theta SDP (cvxpy + CLARABEL) with residuals/duals;
  * exact rational dual certificates: rationalise the dual, rebuild the dual
    slack S, and check S >= 0 with exact Fraction LDL^T (no floating eigen test).

No external/Wikipedia assumptions are used for C7 small powers here; see README.
"""
import itertools
import json
from fractions import Fraction as F

import numpy as np

M = 7


# ---------------------------------------------------------------- basic words
def all_words(m):
    return list(itertools.product(range(M), repeat=m))


def encode_word(w):
    v = 0
    mult = 1
    for x in w:
        v += int(x) * mult
        mult *= M
    return v


def decode_word(v, m):
    out = []
    for _ in range(m):
        out.append(v % M)
        v //= M
    return tuple(out)


def related(a, b):
    """x ~ y including equality, with cyclic coordinate differences {0,+-1}."""
    for x, y in zip(a, b):
        d = (x - y) % M
        if d not in (0, 1, M - 1):
            return False
    return True


def conflict(a, b):
    """Distinct-word conflict (x~y and x!=y)."""
    return a != b and related(a, b)


def mask_from_words(words):
    z = 0
    for w in words:
        z |= 1 << encode_word(w)
    return z


def words_from_mask(mask, m):
    out = []
    while mask:
        lsb = mask & -mask
        v = lsb.bit_length() - 1
        out.append(decode_word(v, m))
        mask ^= lsb
    return out


_NEIGH_CACHE = {}


def neigh_mask(mask, m):
    """N(F) = {y : exists x in F, x~y} for words in (Z/7)^m."""
    if m not in _NEIGH_CACHE:
        offsets = list(itertools.product((-1, 0, 1), repeat=m))
        _NEIGH_CACHE[m] = offsets
    offsets = _NEIGH_CACHE[m]
    out = 0
    while mask:
        lsb = mask & -mask
        v = lsb.bit_length() - 1
        x = decode_word(v, m)
        for off in offsets:
            y = tuple((x[i] + off[i]) % M for i in range(m))
            out |= 1 << encode_word(y)
        mask ^= lsb
    return out


# ------------------------------------------------------- block system checks
def verify_block_system(masks, m):
    """Verify a tuple of word masks as a block system at width m.

    Returns exact sizes, independence, disjointness, separation matrix,
    looped conflict graph H_A (adj including loops), and off-diagonal edges.
    """
    masks = list(masks)
    s = len(masks)
    sizes = [mk.bit_count() for mk in masks]
    independent = []
    for mk in masks:
        # Per-point exact test: for every x in F, F intersects N({x}) exactly in {x}.
        # (A single bitmask test F & N(F) == F is WRONG because N(F) contains F.)
        z = mk
        ok = True
        while z:
            bit = z & -z
            if (mk & neigh_mask(bit, m)) != bit:
                ok = False
                break
            z ^= bit
        independent.append(ok)
    disjoint = True
    for i in range(s):
        for j in range(i + 1, s):
            if masks[i] & masks[j]:
                disjoint = False
    sep = [[False] * s for _ in range(s)]
    for i in range(s):
        ni = neigh_mask(masks[i], m) if masks[i] else 0
        for j in range(s):
            # A_i perp A_j: A_i meets N(A_j) is empty; for i==j nonempty gives False
            sep[i][j] = (ni & masks[j]) == 0 if masks[j] else True
    # adjacency in looped H_A: a~b iff NOT separated (for nonempty versions)
    adj_loop = [[False] * s for _ in range(s)]
    edges = []
    for i in range(s):
        for j in range(s):
            if sizes[i] == 0 or sizes[j] == 0:
                adj_loop[i][j] = False
            else:
                adj_loop[i][j] = not sep[i][j]
        for j in range(i + 1, s):
            if sizes[i] and sizes[j] and not sep[i][j]:
                edges.append((i, j))
            # loops
    loops = [sizes[i] > 0 for i in range(s)]
    return {
        "m": m, "s": s, "sizes": sizes, "total_points": sum(sizes),
        "each_independent": independent,
        "all_independent": all(independent),
        "pairwise_disjoint": disjoint,
        "is_valid_block_system": all(independent) and disjoint,
        "separation_matrix": sep,
        "looped_adjacency": adj_loop,
        "loops": loops,
        "edges_H_offdiag": edges,
    }


# ---------------------------------------------------------- canonicalization
_AUT_CACHE = {}


def _compose_coord(s, t, x):
    return (s * x + t) % M


def aut_group_maps(m):
    """List of vertex permutations (tuples length 7^m) for Aut(C7^m):
    coordinate permutations x per-coordinate dihedral x -> s*x+t."""
    if m in _AUT_CACHE:
        return _AUT_CACHE[m]
    verts = all_words(m)
    idx = {w: i for i, w in enumerate(verts)}
    maps = []
    dihed = [(s, t) for s in (1, -1) for t in range(M)]
    for perm in itertools.permutations(range(m)):
        for ts in itertools.product(dihed, repeat=m):
            mp = []
            for w in verts:
                # output coordinate j is transform ts[j] applied to input coordinate perm[j]
                out = [0] * m
                for j in range(m):
                    s, t = ts[j]
                    out[j] = (s * w[perm[j]] + t) % M
                mp.append(idx[tuple(out)])
            maps.append(tuple(mp))
    _AUT_CACHE[m] = maps
    return maps


def transform_mask(mask, mp):
    out = 0
    z = mask
    while z:
        lsb = z & -z
        v = lsb.bit_length() - 1
        out |= 1 << mp[v]
        z ^= lsb
    return out


def canonicalize_codes(codes, m):
    """Canonical tuple of code masks under Aut(C7^m) and code-order permutation."""
    maps = aut_group_maps(m)
    best = None
    for mp in maps:
        tup = tuple(sorted(transform_mask(c, mp) for c in codes))
        if best is None or tup < best:
            best = tup
    return best


def canonicalize_block_system(masks, m):
    return canonicalize_codes(masks, m)


# ------------------------------------------------------------- weight / rows
def word_weight_of_digits(digits, weights):
    z = 1
    for a in digits:
        z *= weights[a]
    return z


def row_code_weight(W, weights, N):
    """Exact weight rule (1)/(2): sum_{w in W} prod_j weights[w_j]."""
    return sum(word_weight_of_digits(w, weights) for w in W)


def independent_W_in_strong(H_ver, W):
    """Exact check that W subset [s]^N is independent in H_A^{boxtimes N}."""
    N = len(W[0]) if W else 0
    adj = H_ver["looped_adjacency"]
    for i in range(len(W)):
        for j in range(i + 1, len(W)):
            same = True
            for a, b in zip(W[i], W[j]):
                if not adj[a][b]:
                    same = False
                    break
            if same:
                return False
    return True


def strong_product_graph_from_H(H_ver, N):
    """Build weighted graph H_A^{boxtimes N}.
    Returns (words, weights, edges). words are tuples length N of version indices;
    conflict edge between distinct words iff in every coordinate looped-adjacent."""
    s = H_ver["s"]
    w = H_ver["sizes"]
    adj = H_ver["looped_adjacency"]
    adj_lists = [[b for b in range(s) if adj[a][b]] for a in range(s)]
    words = list(itertools.product(range(s), repeat=N))
    widx = {word: i for i, word in enumerate(words)}
    weights = [word_weight_of_digits(word, w) for word in words]
    edges = []
    for a, word in enumerate(words):
        choices = [adj_lists[d] for d in word]
        for nbr in itertools.product(*choices):
            b = widx[nbr]
            if b > a:
                edges.append((a, b))
    return words, weights, edges


def exact_verify_W(H_ver, W):
    """Exact weight and independence of W; returns dict."""
    ok = independent_W_in_strong(H_ver, W)
    weight = row_code_weight(W, H_ver["sizes"], len(W[0]) if W else 0)
    return {"independent": ok, "weight": weight, "n_rows": len(W)}


# ------------------------------------------------------------- MILP (highspy)
def mwis_milp(H_ver, N, time_limit=None, mip_rel_gap=0.0, verbose=False):
    """Maximum-weight independent set of H_A^{boxtimes N} via highspy MILP.
    Returns exact incumbent weight + exact verified W; optimality status is
    the solver's numerical report."""
    import highspy
    words, weights, edges = strong_product_graph_from_H(H_ver, N)
    nv = len(words)
    h = highspy.Highs()
    h.setOptionValue("output_flag", bool(verbose))
    if time_limit is not None:
        h.setOptionValue("time_limit", float(time_limit))
    if mip_rel_gap is not None:
        h.setOptionValue("mip_rel_gap", float(mip_rel_gap))
    for wt in weights:
        h.addVariable(lb=0.0, ub=1.0, obj=-float(wt),
                      type=highspy.HighsVarType.kInteger)
    # add constraints x_u + x_v <= 1
    INF = -highspy.kHighsInf
    for (u, v) in edges:
        h.addRow(INF, 1.0, 2, np.array([u, v], dtype=np.int32),
                 np.array([1.0, 1.0], dtype=np.float64))
    h.run()
    status = str(h.getModelStatus())
    info = h.getInfo()
    sol = h.getSolution()
    vals = list(sol.col_value) if sol.col_value is not None else []
    selected = [i for i, x in enumerate(vals) if x > 0.5]
    W = [words[i] for i in selected]
    chk = exact_verify_W(H_ver, W)
    obj = float(h.getObjectiveValue())
    return {
        "N": N,
        "n_vertices": nv,
        "n_edges": len(edges),
        "solver_status": status,
        "solver_objective_max": -obj,
        "solver_mip_gap": float(info.mip_gap),
        "solver_mip_dual_bound": float(info.mip_dual_bound),
        "solver_mip_node_count": int(info.mip_node_count),
        "incumbent_exact_weight": chk["weight"],
        "incumbent_independent_exact": chk["independent"],
        "incumbent_W": [list(x) for x in W],
        "seconds": float(info.running_time) if hasattr(info, "running_time") else None,
    }


# --------------------------------------------------- weighted theta SDP (CVXPY)
def theta_sdp(s, edges, weights, solver="CLARABEL"):
    """Vertex-weighted Lovasz theta SDP.

    max sum_i w_i x_i subject to existence of Z >= 0 (s+1)x(s+1):
      Z_00 = 1, Z_ii = Z_0i for i=1..s, Z_ij = 0 for (i,j) in edges(H).
    (equivalently TH(H) with x_i=Z_ii).
    """
    import cvxpy as cp
    edges = [(min(a, b), max(a, b)) for a, b in edges if a != b]
    edges = sorted(set(edges))
    Z = cp.Variable((s + 1, s + 1), symmetric=True)
    c0 = (Z[0, 0] == 1)
    ci = [Z[i, i] == Z[0, i] for i in range(1, s + 1)]
    ce = [Z[a + 1, b + 1] == 0 for a, b in edges]
    obj = cp.sum(cp.multiply(np.array([0.0] + [float(x) for x in weights]),
                             cp.diag(Z)))
    cons = [Z >> 0, c0] + ci + ce
    prob = cp.Problem(cp.Maximize(obj), cons)
    try:
        val = prob.solve(solver=solver, verbose=False)
    except Exception as exc:
        return {"status": "solver_exception", "error": repr(exc), "s": s}
    Zv = np.asarray(Z.value, dtype=float)
    Zsym = 0.5 * (Zv + Zv.T)
    eigZ = np.linalg.eigvalsh(Zsym)
    # primal residual
    res00 = abs(float(Zv[0, 0]) - 1.0)
    resdiag = max([abs(float(Zv[i, i]) - float(Zv[0, i])) for i in range(1, s + 1)] or [0.0])
    resedge = max([abs(float(Zv[a + 1, b + 1])) for a, b in edges] or [0.0])
    # dual reconstruction from equality duals
    y0 = None
    min_eig_S = None
    dual_res = None
    try:
        y0 = float(c0.dual_value)
        yi = [float(c.dual_value) for c in ci]
        ye = [float(c.dual_value) for c in ce]
        n = s + 1
        S = np.zeros((n, n))
        S[0, 0] += y0
        for i in range(1, n):
            y = yi[i - 1]
            S[i, i] += y
            S[0, i] -= y / 2.0
            S[i, 0] -= y / 2.0
        for (a, b), y in zip(edges, ye):
            S[a + 1, b + 1] += y / 2.0
            S[b + 1, a + 1] += y / 2.0
        for i in range(1, n):
            S[i, i] -= float(weights[i - 1])
        min_eig_S = float(np.linalg.eigvalsh(S)[0])
        dual_res = float(np.max(np.abs(S - S.T)))
    except Exception as exc:
        dual_res = repr(exc)
    return {
        "status": str(prob.status),
        "solver": solver,
        "value_primal": float(val),
        "dual_y0": y0,
        "primal_min_eig_Z": float(eigZ[0]),
        "primal_max_eig_Z": float(eigZ[-1]),
        "residual_Z00_minus_1": res00,
        "residual_max_Zii_minus_Z0i": resdiag,
        "residual_max_edge_Zij": resedge,
        "dual_slack_min_eig_numeric": min_eig_S,
        "dual_slack_max_asym": dual_res,
        "s": s, "n_edges": len(edges), "weights": [int(x) for x in weights],
        "Z_diag_x": [float(Zv[i, i]) for i in range(1, s + 1)],
    }


# ------------------------------------------ exact rational dual certificate
def exact_psd_fraction(Mmat):
    """Exact PSD test for a symmetric rational matrix via Fraction LDL^T.
    If a diagonal pivot is zero, its remaining row/column must be zero."""
    n = len(Mmat)
    A = [[F(Mmat[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                raise ValueError("matrix not symmetric")
    for k in range(n):
        d = A[k][k]
        if d < 0:
            return False
        if d == 0:
            for j in range(k + 1, n):
                if A[k][j] != 0:
                    return False
            continue
        for i in range(k + 1, n):
            aik = A[i][k]
            if aik != 0:
                fac = aik / d
                for j in range(k + 1, n):
                    A[i][j] -= fac * A[k][j]
    return True


def rational_dual_certificate(s, edges, weights, eps_candidates=(1e-6, 1e-7, 1e-8),
                              den=10 ** 10, exact_store=False):
    """Solve the dual SDP with a strict PSD margin, rationalise the dual
    variables, rebuild the rational dual slack S, and exact-check S >= 0.
    Returns a rigorous rational upper bound y0_q on theta_w(H)."""
    import cvxpy as cp
    edges = sorted(set((min(a, b), max(a, b)) for a, b in edges if a != b))
    n = s + 1

    def solve_dual(eps):
        y0 = cp.Variable()
        yi = cp.Variable(s)
        ye = cp.Variable(len(edges)) if edges else None
        mats = []
        vars = []
        A0 = np.zeros((n, n))
        A0[0, 0] = 1.0
        mats.append(A0)
        vars.append(y0)
        for i in range(1, n):
            A = np.zeros((n, n))
            A[i, i] = 1.0
            A[0, i] = -0.5
            A[i, 0] = -0.5
            mats.append(A)
            vars.append(yi[i - 1])
        if edges:
            for k, (a, b) in enumerate(edges):
                A = np.zeros((n, n))
                A[a + 1, b + 1] = 0.5
                A[b + 1, a + 1] = 0.5
                mats.append(A)
                vars.append(ye[k])
        S = sum(v * m for v, m in zip(vars, mats))
        C = np.zeros((n, n))
        for i in range(1, n):
            C[i, i] = float(weights[i - 1])
        prob = cp.Problem(cp.Minimize(y0), [S - C >> eps * np.eye(n)])
        prob.solve(solver="CLARABEL", verbose=False)
        return (prob.status, float(y0.value), yi.value,
                ye.value if edges else [], float(prob.value))

    attempts = []
    for eps in eps_candidates:
        status, y0, yi, ye, val = solve_dual(eps)
        if yi is None:
            attempts.append({"eps": eps, "status": status, "failed": True})
            continue
        y0q = F(y0).limit_denominator(den)
        yiq = [F(x).limit_denominator(den) for x in yi]
        yeq = [F(x).limit_denominator(den) for x in ye]
        S = [[F(0) for _ in range(n)] for _ in range(n)]
        S[0][0] += y0q
        for i in range(1, n):
            y = yiq[i - 1]
            S[i][i] += y
            S[0][i] -= y / 2
            S[i][0] -= y / 2
        for k, (a, b) in enumerate(edges):
            y = yeq[k]
            S[a + 1][b + 1] += y / 2
            S[b + 1][a + 1] += y / 2
        for i in range(1, n):
            S[i][i] -= F(int(weights[i - 1]))
        psd = exact_psd_fraction(S)
        attempt = {
            "eps_margin": eps, "solver_status": status,
            "dual_numeric_y0": y0, "dual_rational_y0": str(y0q),
            "dual_rational_y0_float": float(y0q),
            "exact_PSD_of_rational_S": psd,
            "denominator_limit": den,
        }
        attempts.append(attempt)
        if psd:
            out = {
                "s": s, "n_edges": len(edges), "weights": [int(x) for x in weights],
                "chosen_attempt": attempt, "attempts": attempts,
                "rational_upper_bound": str(y0q),
                "rational_upper_bound_float": float(y0q),
                "exact_PSD_verified_by_fraction_LDL": True,
            }
            if exact_store:
                out["rational_S"] = [[str(x) for x in row] for row in S]
            return out
    return {"s": s, "exact_PSD_verified_by_fraction_LDL": False, "attempts": attempts}


if __name__ == "__main__":
    # tiny self-test only (full outputs are produced by 01_* scripts)
    v = verify_block_system([mask_from_words([(i,)]) for i in range(7)], 1)
    print("m=1 singletons verify:", v["is_valid_block_system"], "edges", len(v["edges_H_offdiag"]))


def theta_sdp_spectral(s, edges, weights, solver="CLARABEL", return_X=False):
    """Lead's spectral weighted-theta formulation (equivalent to theta_sdp):
    max sum_{a,b} sqrt(w_a w_b) X_ab  s.t. X >= 0, Tr X = 1,
    X_ab = 0 for edges of G (off-diagonal).
    """
    import cvxpy as cp
    edges = sorted(set((min(a, b), max(a, b)) for a, b in edges if a != b))
    X = cp.Variable((s, s), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    cons += [X[a, b] == 0 for a, b in edges]
    sw = np.sqrt(np.array([float(x) for x in weights]))
    obj = cp.sum(cp.multiply(np.outer(sw, sw), X))
    prob = cp.Problem(cp.Maximize(obj), cons)
    try:
        val = prob.solve(solver=solver, verbose=False)
    except Exception as exc:
        return {"status": "solver_exception", "error": repr(exc), "s": s}
    Xv = np.asarray(X.value, dtype=float)
    Xsym = 0.5 * (Xv + Xv.T)
    eig = np.linalg.eigvalsh(Xsym)
    out = {
        "status": str(prob.status), "solver": solver,
        "value_primal": float(val),
        "trace_minus_1": float(np.trace(Xv) - 1.0),
        "max_abs_edge_X": float(max([abs(float(Xv[a, b])) for a, b in edges] or [0.0])),
        "min_eig_X": float(eig[0]), "max_eig_X": float(eig[-1]),
        "s": s, "n_edges": len(edges), "weights": [int(x) for x in weights],
    }
    if return_X:
        out["_X"] = Xv
    return out
