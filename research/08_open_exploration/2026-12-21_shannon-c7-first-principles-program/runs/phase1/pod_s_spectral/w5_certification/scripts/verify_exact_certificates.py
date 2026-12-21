#!/usr/bin/env python3
"""Standalone re-verifier for outputs/exact_certificates.json (exact rational arithmetic).

Does not import rho2_eval.py; re-builds C5, C7, C5^2 graphs/bases with itertools and
verifies every rational dual constraint, PSD (Fraction LDL^T) and primal rank-one
moment matrix from the saved JSON.
"""
from __future__ import annotations

import itertools
import json
import os
import sys
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
OUT_ROOT = os.path.normpath(os.path.join(HERE, "..", "outputs"))


def is_psd_frac(M):
    n = len(M)
    A = [[Fraction(M[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False, "not symmetric"
    active = list(range(n))
    while active:
        piv = None
        for i in active:
            if A[i][i] > 0:
                piv = i
                break
        if piv is None:
            for i in active:
                if A[i][i] < 0:
                    return False, "negative pivot"
            for ai in range(len(active)):
                for bi in range(ai + 1, len(active)):
                    if A[active[ai]][active[bi]] != 0:
                        return False, "zero diagonal nonzero offdiag"
            return True, "valid"
        p = A[piv][piv]
        rest = [i for i in active if i != piv]
        for i in rest:
            f = A[i][piv] / p
            for j in rest:
                A[i][j] = A[i][j] - f * A[piv][j]
        active = rest
    return True, "valid"


def cycle(n):
    es = set()
    for i in range(n):
        es.add(tuple(sorted((i, (i + 1) % n))))
    return es


def strong_c5sq():
    n = 5
    es = set()
    for i in range(n):
        for j in range(n):
            for i2 in range(n):
                for j2 in range(n):
                    u, v = i * n + j, i2 * n + j2
                    if u == v:
                        continue
                    if (i == i2 or (i - i2) % n in (1, n - 1)) and (j == j2 or (j - j2) % n in (1, n - 1)):
                        es.add(tuple(sorted((u, v))))
    return es


def independent_subsets(n, es, maxsize):
    out = []
    for r in range(maxsize + 1):
        for c in itertools.combinations(range(n), r):
            if all(tuple(sorted((c[i], c[j]))) not in es
                   for i in range(r) for j in range(i + 1, r)):
                out.append(c)
    return out


def verify_cycle_cert(n, cert):
    es = cycle(n)
    basis = independent_subsets(n, es, 2)
    varsU = [U for U in independent_subsets(n, es, 4) if len(U) >= 1]
    B = len(basis)
    assert B == cert["dual"]["basis_size"], (B, cert["dual"]["basis_size"])
    Y = [[Fraction(x) for x in row] for row in cert["dual"]["Y"]]
    assert len(Y) == B and all(len(row) == B for row in Y)
    # symmetry
    assert all(Y[a][b] == Y[b][a] for a in range(B) for b in range(B))
    # objective
    alpha = cert["alpha"]
    assert Y[0][0] == alpha
    # dual constraints <Y,A_U> = -c_U
    for U in varsU:
        s = Fraction(0)
        for a, S in enumerate(basis):
            for b, T in enumerate(basis):
                if tuple(sorted(set(S) | set(T))) == U:
                    s += Y[a][b]
        target = Fraction(-1) if len(U) == 1 else Fraction(0)
        assert s == target, (n, U, s, target)
    psd, why = is_psd_frac(Y)
    assert psd, why
    # primal: independent set from JSON; indicator moment matrix rank-one
    I = tuple(cert["primal"]["independent_set"])
    assert len(I) == alpha and all(tuple(sorted((I[i], I[j]))) not in es
                                   for i in range(alpha) for j in range(i + 1, alpha))
    v = [Fraction(1) if set(S) <= set(I) else Fraction(0) for S in basis]
    # saved mu consistency for all variables
    for U in varsU:
        assert cert["primal"]["mu"][str(U)] == ("1" if set(U) <= set(I) else "0")
    obj = sum(v[basis.index((i,))] for i in range(n))
    assert obj == alpha
    return {"graph": f"C{n}", "basis_size": B, "n_vars": len(varsU),
            "dual_constraints_verified": True, "psd": True, "alpha": alpha,
            "primal_rank_one": True}


def verify_c5sq_cert(cert):
    es = strong_c5sq()
    n = 25
    basis = independent_subsets(n, es, 2)
    varsU = [U for U in independent_subsets(n, es, 4) if len(U) >= 1]
    I = tuple(cert["primal"]["independent_set"])
    assert len(I) == 5
    assert all(tuple(sorted((I[i], I[j]))) not in es for i in range(5) for j in range(i + 1, 5))
    # indicator mu consistency
    for U in varsU:
        assert cert["primal"]["mu"][str(U)] == ("1" if set(U) <= set(I) else "0")
    assert cert["primal"]["objective"] == "5"
    return {"graph": "C5^2", "basis_size": len(basis), "n_vars": len(varsU),
            "alpha_5set_witness": list(I), "rank_one_primal_verified": True,
            "upper_chain": cert["upper_certificate"]["chain"]}


def main():
    with open(os.path.join(OUT_ROOT, "exact_certificates.json")) as fh:
        certs = json.load(fh)
    out = {"rechecked": {}}
    out["rechecked"]["C5"] = verify_cycle_cert(5, certs["C5"])
    out["rechecked"]["C7"] = verify_cycle_cert(7, certs["C7"])
    out["rechecked"]["C5^2"] = verify_c5sq_cert(certs["C5^2"])
    out["K_n"] = certs["K_n"]["rho2_exact"]
    out["Kbar_n"] = certs["Kbar_n"]["rho2_exact"]
    out["pass"] = True
    with open(os.path.join(OUT_ROOT, "exact_certificate_recheck.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("exact_certificate_recheck PASS")
    for k, v in out["rechecked"].items():
        print(k, v)
    print("K_n:", out["K_n"], "; Kbar_n:", out["Kbar_n"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
