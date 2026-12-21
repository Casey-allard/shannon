#!/usr/bin/env python3
"""Fitting-tensor / all-n-implication checks for c7-v-w3.

Given a candidate C7-fitting 3-tensor T (sparse dict or dense array) this module:
  1. checks the fitting axioms: support subset of closed cliques, all diagonal
     entries nonzero;
  2. classifies structural collapse flags (scaled clique tensor, diagonal-only,
     symmetric, support pattern, ...);
  3. verifies directly on the exact maximum independent sets of C7 and C7^2
     that T^{x n} restricted to I^n is diagonal with nonzero entries
     (=> D(|I|^n) <= T^{x n}, so phi(T)^n >= |I|^n for every spectral point);
  4. computes/compares exact flattening ranks of T;
  5. given a candidate phi, checks the all-n implication numerically on explicit
     powers: phi(T^{x n}) >= alpha(C7^n) and phi(T^{x n}) = phi(T)^n.

The exact root thresholds (from MILP-certified alpha) are:
   d=1: 3,  d=2: sqrt(10) = 3.16227766...,  d=3: 33^(1/3) = 3.20753433...
   plus imported records d=4: 108, d=5: 367 (only a red-flag comparison, not
   re-certified here).
Any valid spectral point on any fitting tensor must satisfy phi(T) >= max_d
alpha(C7^d)^(1/d); in particular phi(T) >= 33^(1/3).
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from auditlib_w3 import (  # noqa: E402
    alpha_milp, check_fitting, cycle_adj, flattening_matrix, matrix_rank_exact,
    normalize_tensor, strong_power_adj, tensor_power, verify_independent,
)


def clique_C7_tensor(adj, order=3):
    """Standard closed-neighbourhood clique tensor: 1 on all closed cliques."""
    n = len(adj)
    T = {}
    for t in itertools.product(range(n), repeat=order):
        if all(t[a] == t[b] or ((adj[t[a]] >> t[b]) & 1) for a in range(order) for b in range(a + 1, order)):
            T[t] = F(1)
    return T


def power_entry_direct(T, order, pts):
    """Entry of T^{x n} at the tuple of n vertex-indices (each a coordinate
    tuple in V(C7)^n): product over coordinates of T[coord triple]."""
    n = len(pts[0])
    val = F(1)
    for r in range(n):
        key = tuple(p[r] for p in pts)
        val *= T.get(key, 0)
    return val


def verify_diagonal_restriction(T, order, I):
    """Verify for n=len(I[0]) coordinates that T^{x n}|_{I^3} is diagonal with
    all diagonal entries nonzero.  Returns dict."""
    n = len(I[0])
    bad_off = []
    zero_diag = []
    for a in I:
        v = power_entry_direct(T, order, (a, a, a))
        if v == 0:
            zero_diag.append(a)
    # off-diagonal check: any triple of distinct elements among I
    for a, b, c in itertools.product(I, repeat=3):
        if a == b == c:
            continue
        v = power_entry_direct(T, order, (a, b, c))
        if v != 0:
            bad_off.append(((a, b, c), str(v)))
            if len(bad_off) > 5:
                break
    return {"n_coords": n, "set_size": len(I), "zero_diag": len(zero_diag),
            "offdiag_nonzero": len(bad_off), "examples": bad_off[:3],
            "ok": len(zero_diag) == 0 and len(bad_off) == 0}


def audit_tensor(T, graph="C7", name="T", phi=None, max_power=3):
    from auditlib_w3 import g27_adj
    adj = {"C5": cycle_adj(5), "C7": cycle_adj(7)}.get(graph)
    if graph == "G27":
        _, adj = g27_adj()
    order = 3
    rep = {"name": name, "graph": graph}
    Tn = normalize_tensor(T)
    rep["fitting_report"] = check_fitting(Tn, adj, order)
    dims = (len(adj),) * order
    # flattening ranks of T
    try:
        fr = {}
        for cutname, cut in [("1|23", (0,)), ("2|13", (1,)), ("3|12", (2,))]:
            M = flattening_matrix(Tn, dims, cut)
            fr[cutname] = matrix_rank_exact(M)
        rep["flattening_ranks"] = fr
    except Exception as e:  # pragma: no cover
        rep["flattening_ranks_error"] = repr(e)

    # alpha(C7^n) exact for small n and diagonal restriction check
    if graph == "C7":
        checks = {}
        A1 = adj
        I1 = [i for i in range(7)]  # find max sets via brute force / MILP
        val1, sel1, _, _ = alpha_milp(A1)
        ok1, conf1 = verify_independent(A1, sel1)
        I1 = [(v,) for v in sel1]
        checks["d1"] = {"alpha": val1, "witness_ok": ok1,
                        "tensor_diag_restriction": verify_diagonal_restriction(Tn, order, I1)}
        if max_power >= 2:
            A2 = strong_power_adj(A1, 2)
            val2, sel2, _, _ = alpha_milp(A2)
            ok2, conf2 = verify_independent(A2, sel2)
            I2 = []
            for idx in sel2:
                I2.append((idx % 7, idx // 7))
            checks["d2"] = {"alpha": val2, "witness_ok": ok2,
                            "tensor_diag_restriction": verify_diagonal_restriction(Tn, order, I2)}
        if max_power >= 3:
            A3 = strong_power_adj(A1, 3)
            val3, sel3, _, _ = alpha_milp(A3)
            ok3, _ = verify_independent(A3, sel3)
            I3 = [(idx % 7, (idx // 7) % 7, idx // 49) for idx in sel3]
            checks["d3"] = {"alpha": val3, "witness_ok": ok3,
                            "tensor_diag_restriction": verify_diagonal_restriction(Tn, order, I3)}
        rep["alpha_diagonal_checks"] = checks

    if phi is not None:
        try:
            vT = float(phi(Tn))
            rep["phi_T"] = vT
            ph = {"d1": vT}
            for d in range(2, max_power + 1):
                Td, _ = tensor_power(Tn, dims, d)
                vd = float(phi(Td))
                ph[f"d{d}"] = {"phi_T_pow_n": vd, "phi_T_pow": vT ** d,
                               "alpha_certified": val1 ** d if d == 1 else (val2 if d == 2 else val3),
                               "satisfies_alpha_bound": vd >= (val1 if d == 1 else (val2 if d == 2 else val3)) - 1e-9}
            rep["phi_power_checks"] = ph
        except Exception as e:
            rep["phi_error"] = repr(e)
    return rep


if __name__ == "__main__":
    # self-test on standard clique tensors
    out = {}
    A5, A7 = cycle_adj(5), cycle_adj(7)
    for nm, adj in [("C5", A5), ("C7", A7)]:
        T = clique_C7_tensor(adj, 3)
        rep = audit_tensor(T, graph=nm, name=f"standard_clique_tensor_{nm}", phi=None, max_power=2)
        out[nm] = rep
        print(nm, "fitting=", rep["fitting_report"]["fitting"],
              "flattening=", rep.get("flattening_ranks"),
              "alpha d1/d2=", {k: v.get("alpha") for k, v in rep.get("alpha_diagonal_checks", {}).items()},
              "diag_restriction_ok=", {k: v["tensor_diag_restriction"]["ok"] for k, v in rep.get("alpha_diagonal_checks", {}).items()})
    if len(sys.argv) > 1 and sys.argv[1] == "--out":
        with open(sys.argv[2], "w") as f:
            json.dump(out, f, indent=1)
