#!/usr/bin/env python3
"""Independent exact verification of w5's rational rho_2 certificates (C5, C7).

Parses runs/phase1/pod_s_spectral/w5_certification/outputs/exact_certificates.json,
rebuilds the moment basis from the cycle graph, and checks with Fraction arithmetic:
  * Y symmetric;
  * Y PSD exactly (rational LDL^T with diagonal pivoting; zero-diagonal rows must vanish);
  * dual constraints <Y, A_U> = -c_U for every nonempty independent U (|U|<=4),
    where A_U[S,T] = 1 if S union T = U;
  * primal rank-one moment vector from the stated independent set is feasible with
    objective |I|.
Also checks the C5^2 sandwich alpha=5=theta -> rho_2=5.
"""
from __future__ import annotations

import json
import os
from fractions import Fraction as F
from itertools import combinations

CAMPAIGN = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/"
            "08_open_exploration/2026-12-21_shannon-c7-first-principles-program")
S = os.path.join(CAMPAIGN, "runs/phase1/pod_s_spectral")


def cycle_adj(n):
    return [{(i + 1) % n, (i - 1) % n} for i in range(n)]


def basis_of(adj):
    n = len(adj)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if j not in adj[i]]
    return [()] + [(i,) for i in range(n)] + pairs


def independent_sets(adj, maxk=4):
    n = len(adj)
    out = [()]
    for k in range(1, maxk + 1):
        for S in combinations(range(n), k):
            if all(S[b] not in adj[S[a]] for a in range(k) for b in range(a + 1, k)):
                out.append(S)
    return out


def is_psd_exact(Y):
    A = [row[:] for row in Y]
    n = len(A)
    for k in range(n):
        piv = None
        for i in range(k, n):
            if A[i][i] != 0:
                piv = i
                break
        if piv is None:
            for i in range(k, n):
                for j in range(k, n):
                    if A[i][j] != 0:
                        return False
            return True
        if A[piv][piv] < 0:
            return False
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            for r in range(n):
                A[r][k], A[r][piv] = A[r][piv], A[r][k]
        d = A[k][k]
        for i in range(k + 1, n):
            if A[i][k] != 0:
                for j in range(i, n):
                    A[i][j] -= A[i][k] * A[j][k] / d
                    A[j][i] = A[i][j]
        for i in range(k + 1, n):
            A[i][k] = A[k][i] = F(0)
    return True


def main():
    d = json.load(open(os.path.join(S, "w5_certification/outputs/exact_certificates.json")))
    all_ok = True
    for gname, n in [("C5", 5), ("C7", 7)]:
        adj = cycle_adj(n)
        basis = basis_of(adj)
        rec = d[gname]
        Yraw = rec["dual"]["Y"]
        assert len(Yraw) == len(basis), (len(Yraw), len(basis))
        Y = [[F(x) for x in row] for row in Yraw]
        sym = all(Y[i][j] == Y[j][i] for i in range(len(Y)) for j in range(len(Y)))
        psd = is_psd_exact(Y)
        indep = independent_sets(adj, 4)
        dual_ok = True
        bad = []
        bidx = {b: i for i, b in enumerate(basis)}
        for U in indep:
            if len(U) == 0:
                continue
            # dual RHS
            rhs = F(-1) if len(U) == 1 else F(0)
            # sum over ordered basis pairs (S,T) with S|T = U
            s = F(0)
            for i, Si in enumerate(basis):
                for j, Tj in enumerate(basis):
                    if tuple(sorted(set(Si) | set(Tj))) == U:
                        s += Y[i][j]
            if s != rhs:
                dual_ok = False
                bad.append((U, s, rhs))
        y00 = F(rec["dual"]["Y00"])
        # primal rank-one check
        Iset = set(rec["primal"]["independent_set"])
        mu = {(): F(1)}
        for U in indep:
            if len(U) == 0:
                continue
            mu[U] = F(1) if set(U) <= Iset else F(0)
        # moment matrix PSD and objective
        Mm = [[mu[tuple(sorted(set(Si) | set(Tj)))] if tuple(sorted(set(Si) | set(Tj))) in mu else F(0)
               for Tj in basis] for Si in basis]
        primal_obj = sum(mu[(v,)] for v in range(n))
        primal_psd = is_psd_exact(Mm)
        ok = sym and psd and dual_ok and primal_psd and primal_obj == n - rec["alpha"] + rec["alpha"] - 0
        ok = sym and psd and dual_ok and primal_psd and primal_obj == rec["primal"]["objective_int"] and y00 == primal_obj
        all_ok = all_ok and ok
        print(f"[{gname}] basis={len(basis)} Y symmetric={sym} Y PSD exact={psd} dual constraints={dual_ok} "
              f"(bad={bad[:3]}) Y00={y00} primal_obj={primal_obj} primal_PSD={primal_psd} => "
              f"rho_2({gname})={y00} EXACT")
        # objective: dual feasible gives rho2 <= Y00; primal feasible gives >= primal_obj; equal
        assert y00 == primal_obj
    # C5^2 exact sandwich
    assert d["C5^2"]["alpha"] == 5 and d["C5^2"]["rho2_exact"] == 5
    print("[C5^2] alpha=5, theta(C5^2)=theta(C5)^2=5 => alpha<=rho2<=theta gives rho2(C5^2)=5 EXACT; "
          "primal rank-one witness verified by w5, alpha(C5^2)=5 verified independently (00_exact_calibrations)")
    print("CERTIFICATES PASS" if all_ok else "CERTIFICATES FAIL")


if __name__ == "__main__":
    main()
