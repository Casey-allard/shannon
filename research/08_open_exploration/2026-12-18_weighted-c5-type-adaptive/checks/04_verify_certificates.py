#!/usr/bin/env python3
"""W-01 / 04: independent exact verification of the n=2 table and LP certificates.

Reads results/02_n2_types.json and results/03_lp_certificates.json, rebuilds the
type-class graphs from the counts, enumerates the cliques itself, and verifies
the rounded rational primal-cover / dual-z certificates with fractions.Fraction.
No SciPy and no solver is used here.

Run: python3 -B 04_verify_certificates.py
Exit code 0 iff every check passes.
"""
import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE / "results"


def cyc(a, b):
    d = (a - b) % 5
    return min(d, 5 - d)


def words_of_type(counts):
    letters = []
    for i, c in enumerate(counts):
        letters += [i] * c
    return sorted(set(itertools.permutations(letters)))


def adj_of(words):
    N = len(words)
    return [[(i != j) and all(cyc(words[i][t], words[j][t]) <= 1 for t in range(len(words[i])))
             for j in range(N)] for i in range(N)]


def independent_number(adj):
    N = len(adj)
    nb = [0] * N
    for i in range(N):
        for j in range(N):
            if adj[i][j]:
                nb[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, size)
            return
        v = (cand & -cand).bit_length() - 1
        rec(cand & ~(1 << v), size)
        rec(cand & ~(1 << v) & ~nb[v], size + 1)

    rec((1 << N) - 1, 0)
    return best


def clique_number(adj):
    N = len(adj)
    nb = [0] * N
    for i in range(N):
        for j in range(N):
            if adj[i][j]:
                nb[i] |= 1 << j
    best = 0

    def rec(cand, size):
        nonlocal best
        if size + cand.bit_count() <= best:
            return
        if cand == 0:
            best = max(best, size)
            return
        v = (cand & -cand).bit_length() - 1
        rec(cand & ~(1 << v), size)
        rec(cand & ~(1 << v) & nb[v], size + 1)

    rec((1 << N) - 1, 0)
    return best


def cliques(adj, omega):
    N = len(adj)
    out = []
    for r in range(1, omega + 1):
        for S in itertools.combinations(range(N), r):
            if all(adj[a][b] for a, b in itertools.combinations(S, 2)):
                out.append(S)
    return out


def check_certificate(adj, cert, label):
    N = len(adj)
    ok = True
    omega = clique_number(adj)
    if omega != cert["omega"]:
        print(label, "FAIL omega", omega, cert["omega"]); ok = False
    cls = cliques(adj, omega)
    if len(cls) != cert["num_cliques"]:
        print(label, "FAIL num cliques", len(cls), cert["num_cliques"]); ok = False
    y = [Fraction(0)] * len(cls)
    idx = {S: i for i, S in enumerate(cls)}
    for item in cert["primal_cover"]:
        S = tuple(item["clique"])
        if S not in idx:
            print(label, "FAIL cover uses non-clique", S); ok = False; continue
        w = Fraction(item["weight"])
        if w < 0:
            print(label, "FAIL negative weight"); ok = False
        y[idx[S]] += w
    z = [Fraction(s) for s in cert["dual_z"]]
    if len(z) != N:
        print(label, "FAIL dual length"); ok = False
    coverage = [sum((y[j] for j, S in enumerate(cls) if v in S), Fraction(0)) for v in range(N)]
    if min(coverage) < 1:
        print(label, "FAIL primal coverage", min(coverage)); ok = False
    if any(v < 0 for v in z):
        print(label, "FAIL negative z"); ok = False
    maxsum = max(sum((z[v] for v in S), Fraction(0)) for S in cls) if cls else Fraction(0)
    if maxsum > 1:
        print(label, "FAIL dual clique sum", maxsum); ok = False
    pv = sum(y, Fraction(0)); dv = sum(z, Fraction(0))
    if pv != dv:
        print(label, "FAIL primal-dual gap", pv, dv); ok = False
    if str(pv) != cert["exact"]["primal_value"] or str(dv) != cert["exact"]["dual_value"]:
        print(label, "FAIL exact value strings"); ok = False
    return ok, pv, dv


def main():
    allok = True
    with open(RES / "02_n2_types.json") as f:
        tab = json.load(f)
    with open(RES / "03_lp_certificates.json") as f:
        certs = json.load(f)
    cert_by_counts = {tuple(c["counts"]): c for c in certs["n2_types"]}
    assert len(tab["rows"]) == 15
    for row in tab["rows"]:
        counts = tuple(row["counts"])
        words = words_of_type(counts)
        adj = adj_of(words)
        ok, pv, dv = check_certificate(adj, cert_by_counts[counts], "type%s" % (list(counts),))
        allok &= ok
        a = independent_number(adj)
        if a != row["alpha"]:
            print("FAIL alpha", counts, a, row["alpha"]); allok = False
        if Fraction(pv) != a:
            print("FAIL LP != alpha", counts, pv, a); allok = False
        if row["H_f"] != float(a):
            print("FAIL H_f", counts); allok = False
        # verify lambda rule and gap
        lam = row["lambda"]
        b2 = 0.5 * math.log(a)
        if abs(row["b2"] - b2) > 1e-12:
            print("FAIL b2", counts); allok = False
        if abs(lam - (0.0 if row["support_clique"] else math.log(2.0))) > 1e-12:
            print("FAIL lambda", counts); allok = False
        if abs((lam - b2) - row["gap_lambda_minus_b2"]) > 1e-12:
            print("FAIL gap", counts); allok = False
    # nearest type
    near = min(tab["rows"], key=lambda r: r["L1_to_pstar"])
    if near["counts"] != tab["nearest_type"]:
        print("FAIL nearest"); allok = False
    if abs(near["lambda"]) > 1e-15 or near["H_f"] != 1:
        print("FAIL nearest values"); allok = False

    # C5^2 calibration
    cs = certs["c5_squared_uniform_calibration"]
    verts = [tuple(v) for v in cs["vertices"]]
    adj = [[(i != j) and all(cyc(verts[i][t], verts[j][t]) <= 1 for t in range(2))
            for j in range(25)] for i in range(25)]
    ok, pv, dv = check_certificate(adj, cs, "C5^2")
    allok &= ok
    a5 = independent_number(adj); w5 = clique_number(adj)
    if (a5, w5) != (5, 4):
        print("FAIL C5^2 alpha/omega", a5, w5); allok = False
    if pv != Fraction(25, 4):
        print("FAIL C5^2 LP", pv); allok = False
    print("C5^2 exact alpha=%d omega=%d LP=%s" % (a5, w5, pv))
    print("nearest 2-type:", near["counts"], "lambda=", near["lambda"],
          "H_f=", near["H_f"], "b2=", near["b2"])
    print("ALL EXACT CHECKS PASS" if allok else "CHECKS FAILED")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())
