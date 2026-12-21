#!/usr/bin/env python3
"""Exact verification of finite-message zero-error POVM ensembles over K=Q(zeta7).

Problem (CLMW / Li-Zuiddam form)
--------------------------------
Sites V = Z_7 x Z_7, ordered as u = 7*x + y (matching c7sq.VERT).  Two sites
are confusable if both cyclic coordinate differences are <= 1 (this includes
u == v).  Given rho (r x r) and beta_i^u (i=0..m-1, u in V, r x r), all over
K, verify exactly:
    rho = rho^H, trace(rho) = 1, rho >= 0;
    beta_i^u = (beta_i^u)^H >= 0 for all i,u;
    sum_{u in V} beta_i^u = rho for every message i;
    beta_i^u beta_j^v = 0 for all i != j and all confusable ordered (u,v).
All decisions are exact Boolean (Fraction arithmetic, exact LDL^H PSD).
"""
from __future__ import annotations

import json
from fractions import Fraction

from zeta7 import (
    K, psd_check, mat_equal, mat_is_hermitian, mat_is_zero, mat_mul,
    mat_add, mat_trace, outer,
)

N = 7
NV = N * N
VERT = [(i, j) for i in range(N) for j in range(N)]


def confusable(a, b):
    return all(min((x - y) % N, (y - x) % N) <= 1 for x, y in zip(a, b))


CONF_PAIRS = [(u, v) for u in range(NV) for v in range(NV)
              if confusable(VERT[u], VERT[v])]
EDGES = [(u, v) for u in range(NV) for v in range(u + 1, NV)
         if confusable(VERT[u], VERT[v])]
assert len(CONF_PAIRS) == 441
assert len(EDGES) == 196


def zero_matrix(r):
    return [[K.zero() for _ in range(r)] for _ in range(r)]


def matrix_sum(mats, r):
    S = zero_matrix(r)
    for M in mats:
        for i in range(r):
            for j in range(r):
                S[i][j] = S[i][j] + M[i][j]
    return S


def verify_ensemble_exact(rho, betas, stop_on_first_cross=True,
                         max_violations_report=8):
    """Exact Boolean verification.  Returns a JSON-serialisable report.

    All matrices are nested lists of K (or entries convertible to K).  The
    function never uses floating point.
    """
    m = len(betas)
    r = len(rho)
    report = {
        "m": int(m),
        "dim": int(NV),
        "r": int(r),
        "field": "Q(zeta7)",
        "hermitian_rho": None,
        "hermitian_betas_all": None,
        "trace_rho": None,
        "trace_rho_is_one": None,
        "psd_rho": None,
        "rho_ldl": None,
        "psd_betas_all": None,
        "psd_beta_failures": [],
        "completeness_exact": None,
        "completeness_max_matrix_failures": 0,
        "completeness_first_violation": None,
        "cross_zero_exact": None,
        "cross_pairs_checked_ordered": 0,
        "cross_nonzero_count": 0,
        "cross_first_violations": [],
        "n_cross_matrix_products": 0,
        "exact_pass": False,
    }
    # --- structure / Hermiticity ---
    report["hermitian_rho"] = mat_is_hermitian(rho)
    herm_beta = True
    for i in range(m):
        if len(betas[i]) != NV:
            raise ValueError("betas second axis must be 49")
        for u in range(NV):
            M = betas[i][u]
            if len(M) != r or any(len(row) != r for row in M):
                raise ValueError("beta matrix shape mismatch")
            if not mat_is_hermitian(M):
                herm_beta = False
                break
        if not herm_beta:
            break
    report["hermitian_betas_all"] = herm_beta

    # --- rho trace ---
    tr = mat_trace(rho)
    report["trace_rho"] = tr.to_str()
    report["trace_rho_is_one"] = bool(tr == K.one())

    # --- PSD rho ---
    if mat_is_hermitian(rho):
        pr = psd_check(rho)
        report["rho_ldl"] = pr
        report["psd_rho"] = bool(pr.get("psd") is True)
    else:
        report["psd_rho"] = False

    # --- PSD betas ---
    psd_all = True
    for i in range(m):
        for u in range(NV):
            M = betas[i][u]
            if not mat_is_hermitian(M):
                psd_all = False
                report["psd_beta_failures"].append([i, u, "not_hermitian"])
            else:
                p = psd_check(M)
                if p.get("psd") is not True:
                    psd_all = False
                    if len(report["psd_beta_failures"]) < max_violations_report:
                        report["psd_beta_failures"].append([i, u, p])
            if not psd_all and len(report["psd_beta_failures"]) >= max_violations_report:
                break
        if not psd_all and len(report["psd_beta_failures"]) >= max_violations_report:
            break
    report["psd_betas_all"] = psd_all

    # --- completeness: sum_u beta_i^u = rho for every i ---
    comp_ok = True
    n_bad_mats = 0
    first_bad = None
    for i in range(m):
        S = matrix_sum([betas[i][u] for u in range(NV)], r)
        if not mat_equal(S, rho):
            comp_ok = False
            n_bad_mats += 1
            if first_bad is None:
                # locate first differing entry
                for a in range(r):
                    for b in range(r):
                        if S[a][b] != rho[a][b]:
                            first_bad = {"i": i, "entry": [a, b],
                                         "sum": S[a][b].to_str(),
                                         "rho": rho[a][b].to_str()}
                            break
                    if first_bad is not None:
                        break
    report["completeness_exact"] = comp_ok
    report["completeness_max_matrix_failures"] = n_bad_mats
    report["completeness_first_violation"] = first_bad

    # --- cross-message zero products on confusable ordered pairs ---
    cross_ok = True
    nonzero = 0
    nprod = 0
    violations = []
    # pre-check which beta matrices are zero to skip cheaply
    iszero = [[mat_is_zero(betas[i][u]) for u in range(NV)] for i in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            for (u, v) in CONF_PAIRS:
                if iszero[i][u] or iszero[j][v]:
                    continue
                nprod += 1
                P = mat_mul(betas[i][u], betas[j][v])
                if not mat_is_zero(P):
                    cross_ok = False
                    nonzero += 1
                    if len(violations) < max_violations_report:
                        # find an entry
                        ent = None
                        for a in range(r):
                            for b in range(r):
                                if not P[a][b].is_zero():
                                    ent = [a, b, P[a][b].to_str()]
                                    break
                            if ent is not None:
                                break
                        violations.append({"i": i, "j": j, "u": u, "v": v,
                                           "entry": ent})
                    if stop_on_first_cross and nonzero >= 1:
                        break
            if stop_on_first_cross and nonzero >= 1:
                break
        if stop_on_first_cross and nonzero >= 1:
            break
    report["cross_zero_exact"] = cross_ok
    report["cross_pairs_checked_ordered"] = 0 if (stop_on_first_cross and nonzero) else len(CONF_PAIRS)
    report["cross_nonzero_count"] = nonzero
    report["cross_first_violations"] = violations
    report["n_cross_matrix_products"] = nprod

    report["exact_pass"] = bool(
        report["hermitian_rho"] and report["hermitian_betas_all"]
        and report["trace_rho_is_one"] and report["psd_rho"]
        and report["psd_betas_all"] and report["completeness_exact"]
        and report["cross_zero_exact"] and report["cross_nonzero_count"] == 0)
    return report


def verify_vectors_exact(rho, vectors, stop_on_first_cross=True):
    """Build rank-one betas from vectors (m,49,r) over K and verify exactly."""
    m = len(vectors)
    nv = len(vectors[0])
    r = len(vectors[0][0])
    betas = [[outer(vectors[i][u], vectors[i][u]) for u in range(nv)]
             for i in range(m)]
    return verify_ensemble_exact(rho, betas, stop_on_first_cross=stop_on_first_cross)


# ---------------------------------------------------------------------------
# Exact <-> float conversion and prior rational control loading
# ---------------------------------------------------------------------------

def _k_from_pair(pair):
    """Convert a JSON [re, im] pair of rational strings/ints to K."""
    if isinstance(pair, K):
        return pair
    if isinstance(pair, (list, tuple)):
        if len(pair) != 2:
            raise ValueError("expected [re,im]")
        re, im = pair
        if isinstance(re, str) and "/" in re:
            re_f = Fraction(re)
        else:
            re_f = Fraction(re)
        if isinstance(im, str) and "/" in im:
            im_f = Fraction(im)
        else:
            im_f = Fraction(im)
        if im_f != 0:
            raise ValueError("rational baseline entry has nonzero imaginary part")
        return K(re_f)
    return K(pair)


def k_matrix_from_json(M):
    return [[_k_from_pair(x) for x in row] for row in M]


def load_exact_beta_json(path):
    """Load a prior rational beta-ensemble JSON (rho, betas as [re,im])."""
    with open(path) as f:
        obj = json.load(f)
    rho = k_matrix_from_json(obj["rho"])
    r = len(rho)
    m = int(obj["m"])
    nv = int(obj.get("NV", NV))
    betas = []
    for i in range(m):
        row = []
        for u in range(nv):
            mat = obj["betas"][i][u]
            row.append([[ _k_from_pair(mat[a][b]) for b in range(r)] for a in range(r)])
        betas.append(row)
    return obj, rho, betas


def ensemble_to_float(rho, betas):
    """Convert exact K ensemble to numpy complex128 arrays."""
    import numpy as np
    r = len(rho)
    m = len(betas)
    rho_f = np.zeros((r, r), dtype=np.complex128)
    for a in range(r):
        for b in range(r):
            rho_f[a, b] = rho[a][b].complex_approx()
    betas_f = np.zeros((m, NV, r, r), dtype=np.complex128)
    for i in range(m):
        for u in range(NV):
            for a in range(r):
                for b in range(r):
                    val = betas[i][u][a][b]
                    if not val.is_zero():
                        betas_f[i, u, a, b] = val.complex_approx()
    return rho_f, betas_f


def identity_rho(r):
    R = zero_matrix(r)
    for i in range(r):
        R[i][i] = K.one()
    return R


__all__ = [
    "N", "NV", "VERT", "CONF_PAIRS", "EDGES", "confusable",
    "verify_ensemble_exact", "verify_vectors_exact", "load_exact_beta_json",
    "ensemble_to_float", "identity_rho", "zero_matrix",
]
