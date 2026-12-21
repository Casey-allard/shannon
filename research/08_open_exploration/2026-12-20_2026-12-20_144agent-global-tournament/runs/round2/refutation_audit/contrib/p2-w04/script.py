#!/usr/bin/env python3
"""p2-w04 independent reproduction note (ROUND2_REDIRECT item 1).

Independently reproduces the gate-v7 co-homomorphism monotonicity failures of
P2-W04-CLOSEDWALK-FCC using only self-contained exact/LP computations:
  hom maps bar(P3)->K2, bar(C4)->K2, bar(P6)->K3, bar(P6)->bar(C7);
  phi(P3)=2.43697736>2, phi(C4)=2.06851009>2, phi(P6)=3.37372086>3,
  phi(P6)=3.37372086>phi(C7)=3.27860226;
  exact integer certificates 21^223>729^100 and 61^223>21^300.
No Round-1 files are modified or imported.  Run:

  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import os
import sys

os.environ.setdefault("CUDA_VISIBLE_DEVICES", "")
os.environ.setdefault("PYTHONDONTWRITEBYTECODE", "1")
for _e in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_e, "1")
sys.dont_write_bytecode = True

import numpy as np
from scipy.optimize import linprog


def cycle(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n):
        A[i, (i + 1) % n] = True
        A[i, (i - 1) % n] = True
    return A


def path(n):
    A = np.zeros((n, n), dtype=bool)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def complement(A):
    C = ~A.copy()
    np.fill_diagonal(C, False)
    return C


def is_hom(Ad, Ac, phi):
    n = Ad.shape[0]
    return all((not Ad[i, j]) or Ac[phi[i], phi[j]]
               for i in range(n) for j in range(n))


def maximal_cliques(A):
    n = A.shape[0]
    nbr = [0] * n
    for i in range(n):
        for j in range(n):
            if A[i, j]:
                nbr[i] |= 1 << j
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R >> i & 1))
            return
        ux = P | X
        best_u, best_cnt = -1, -1
        u = ux
        while u:
            b = u & -u
            v = b.bit_length() - 1
            cnt = (P & nbr[v]).bit_count()
            if cnt > best_cnt:
                best_cnt, best_u = cnt, v
            u &= ~b
        cand = P & ~nbr[best_u] if best_u >= 0 else P
        while cand:
            b = cand & -cand
            v = b.bit_length() - 1
            bk(R | b, P & nbr[v], X & nbr[v])
            P &= ~b
            X |= b
            cand &= ~b

    bk(0, (1 << n) - 1, 0)
    return out


def phi_corner(A):
    """Independent LP: 1 / max t over C(G)=D_w QSTAB^circ cap STAB^circ."""
    n = A.shape[0]
    cliques = [c for c in maximal_cliques(A) if c]
    mis = [c for c in maximal_cliques(complement(A)) if c]
    N = A.astype(np.int64) + np.eye(n, dtype=np.int64)
    c4 = np.diag(np.linalg.matrix_power(N, 4)).astype(float)
    c5 = np.diag(np.linalg.matrix_power(N, 5)).astype(float)
    w = (c4 ** 3) * (c5 ** (-2.23))
    m = len(cliques)
    Nvar = m + n + 1
    obj = np.zeros(Nvar)
    obj[-1] = -1.0
    Au, bu = [], []
    row = np.zeros(Nvar)
    row[:m] = 1.0
    Au.append(row)
    bu.append(1.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= w[v]
        Au.append(row)
        bu.append(0.0)
    for v in range(n):
        row = np.zeros(Nvar)
        row[m + v] = -1.0
        row[-1] = 1.0
        Au.append(row)
        bu.append(0.0)
    for I in mis:
        row = np.zeros(Nvar)
        for v in I:
            row[m + v] = 1.0
        Au.append(row)
        bu.append(1.0)
    res = linprog(obj, A_ub=np.array(Au), b_ub=np.array(bu),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    assert res.success, res.message
    return float(1.0 / res.x[-1])


def main():
    P3, P6, C4, C7 = path(3), path(6), cycle(4), cycle(7)
    Kb2, Kb3 = np.zeros((2, 2), bool), np.zeros((3, 3), bool)
    hom = {
        "P3_le_Kbar_2": (P3, Kb2, [0, 0, 1]),
        "C4_le_Kbar_2": (C4, Kb2, [0, 0, 1, 1]),
        "P6_le_Kbar_3": (P6, Kb3, [0, 0, 2, 2, 1, 1]),
        "P6_le_C7": (P6, C7, [0, 0, 4, 4, 2, 2]),
    }
    hom_ok = {}
    for k, (G1, G2, mp) in hom.items():
        hom_ok[k] = bool(is_hom(complement(G1), complement(G2), mp))
    vals = {
        "P3": phi_corner(P3),
        "C4": phi_corner(C4),
        "P6": phi_corner(P6),
        "C7": phi_corner(C7),
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
    }
    out = {
        "agent": "p2-w04",
        "object": "P2-W04-CLOSEDWALK-FCC",
        "hom_verified_on_complements": hom_ok,
        "phi": vals,
        "exact_certificates": {
            "phi_P3_gt_2": bool(21 ** 223 > 729 ** 100),
            "phi_C4_gt_2": bool(61 ** 223 > 21 ** 300),
        },
        "violations": {
            "P3_le_Kbar_2": bool(vals["P3"] > vals["Kbar_2"]),
            "C4_le_Kbar_2": bool(vals["C4"] > vals["Kbar_2"]),
            "P6_le_Kbar_3": bool(vals["P6"] > vals["Kbar_3"]),
            "P6_le_C7": bool(vals["P6"] > vals["C7"]),
        },
        "verdict": "refuted by gate-v7 co-homomorphism monotonicity",
    }
    assert all(hom_ok.values()) and all(out["violations"].values())
    assert all(out["exact_certificates"].values())
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
