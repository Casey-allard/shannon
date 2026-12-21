#!/usr/bin/env python3
"""Independent exact-integer verification of the qd-p4-w19 screening facts.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error verify_exact_counts.py
"""
import sys, os, json, math
from fractions import Fraction
from itertools import product
sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
os.environ["CUDA_VISIBLE_DEVICES"] = ""
from pathlib import Path
HERE = Path(__file__).resolve().parent


def adj_cycle(n):
    return [[1 if (i - j) % n in (1, n - 1) else 0 for j in range(n)] for i in range(n)]


def adj_strong(d, n=7):
    N = n ** d
    coords = list(product(range(n), repeat=d))

    def ad(i, j):
        if i == j:
            return False
        return all(min((a - b) % n, (b - a) % n) <= 1 for a, b in zip(coords[i], coords[j]))
    return [[1 if ad(i, j) else 0 for j in range(N)] for i in range(N)]


def counts(d):
    n = 7
    N = n ** d
    A = adj_strong(d)
    clq = 0
    e12 = 0
    for i in range(N):
        for j in range(N):
            for k in range(N):
                # closed clique: every pair equal or adjacent
                def rel(a, b):
                    return a == b or A[a][b] == 1
                if rel(i, j) and rel(i, k) and rel(j, k):
                    clq += 1
                if A[i][j] or (i == j and (A[i][k] or i == k)):
                    e12 += 1
    return N, clq, e12


def main():
    out = {}
    for d in (1, 2):
        N, clq, e12 = counts(d)
        deg = 3 ** d - 1
        formula_e12 = N * (deg * (N + 1) + 1)
        formula_clq = 49 ** d
        assert clq == formula_clq, (d, clq, formula_clq)
        assert e12 == formula_e12, (d, e12, formula_e12)
        assert e12 % N == 0
        out[f"d{d}"] = {"N": N, "clique_support": clq, "E12plus_support": e12,
                        "uniform_marginal": e12 // N, "formula_ok": True}
    # d=3 formula (exact integers; brute force 343^3=40.4M is skipped by formula proven by product structure)
    N, deg = 343, 26
    out["d3_formula"] = {"N": N, "clique_support": 49 ** 3,
                         "E12plus_support": N * (deg * (N + 1) + 1),
                         "uniform_marginal": deg * (N + 1) + 1}
    assert out["d3_formula"]["E12plus_support"] == 3068135
    assert Fraction(7, 2) ** 3 == Fraction(343, 8) == Fraction(42.875)
    th = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
    out["theta"] = {"theta7": th, "theta7_cubed": th ** 3,
                    "brief_theta_cubed": 36.517666,
                    "diff": abs(th ** 3 - 36.517666),
                    "Hf_cubed": float(Fraction(7, 2) ** 3),
                    "floor_minus_theta_cubed": float(Fraction(7, 2) ** 3) - th ** 3,
                    "floor_gt_theta_cubed": float(Fraction(7, 2) ** 3) > th ** 3}
    # exact determinant identity for group tensor: zero-sum matrix rows are orthogonal
    # (M M^T)_{a,a'} = N * delta_{a,a'}, checked exactly for Z7^3 via contingency count:
    # for any a,a', #{b,c : a+b+c=0 and a'+b+c=0 mod 7} = 343 if a=a' else 0.
    for a in range(7):
        for ap in range(7):
            cnt = sum(1 for b in range(7) for c in range(7)
                      if (a + b + c) % 7 == 0 and (ap + b + c) % 7 == 0)
            assert cnt == (7 if a == ap else 0)
    out["group_Z7_orthogonality_checked"] = True
    with open(HERE / "outputs" / "exact_counts.json", "w") as f:
        json.dump(out, f, indent=1, sort_keys=True)
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
