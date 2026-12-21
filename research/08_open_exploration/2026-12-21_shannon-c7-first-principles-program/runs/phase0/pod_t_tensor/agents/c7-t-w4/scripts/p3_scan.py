"""P3-star-fitting tensors on C7 = Z/7 and their exact invariants.

P3-star centered at mode 1 (edges {1,2},{1,3}):
    T_{a,b,c} is allowed to be nonzero only if b in {a-1,a,a+1} AND c in {a-1,a,a+1}
    (mod 7).  Support size 7*3*3 = 63 (49 clique + 14 extra leaf-nonadjacent triples).

Translation-invariant ('circulant') ansatz: T_{a,b,c} = f(b-a, c-a), f on {-1,0,1}^2
(9 parameters, 8 after diagonal normalisation).  The 14 extra entries correspond to
f(1,-1) and f(-1,1).
"""
import sys
sys.dont_write_bytecode = True
import os, json, math
from fractions import Fraction
from itertools import product
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from lib_tensors import (P, flatten_matrix, flattening_ranks, rank_mod, rank_int_bareiss,
                         rank_Q, all_nontrivial_cuts)
from families import _zero


def p3_allowed(a, b, c):
    return ((b - a) % P in (0, 1, 6)) and ((c - a) % P in (0, 1, 6))


def p3_support():
    out = []
    for a, b, c in product(range(P), repeat=3):
        if p3_allowed(a, b, c):
            out.append((a, b, c))
    return out


def p3_extra_support():
    out = []
    for a, b, c in product(range(P), repeat=3):
        if p3_allowed(a, b, c) and not (  # not a clique triple
                ((b - c) % P in (0, 1, 6))):
            out.append((a, b, c))
    return out


def p3_from_f(f, diag=None):
    """Translation-invariant P3-star tensor: f[(db,dc)] for db,dc in {-1,0,1}."""
    T = _zero(3)
    for a in range(P):
        for db in (-1, 0, 1):
            for dc in (-1, 0, 1):
                T[(a, (a + db) % P, (a + dc) % P)] = f.get((db, dc), 0)
    if diag is not None:
        for a in range(P):
            T[(a, a, a)] = diag
    return T


def p3_general(coeffs, diag=1):
    """General P3-star-fitting tensor from a dict on support triples."""
    T = _zero(3)
    for a, b, c in p3_support():
        if a == b == c:
            T[(a, b, c)] = diag if (a, b, c) not in coeffs else coeffs[(a, b, c)]
        else:
            T[(a, b, c)] = coeffs.get((a, b, c), 0)
    return T


def jval(x):
    if isinstance(x, Fraction):
        return f"{x.numerator}/{x.denominator}"
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


def flatten_np(T, d, left):
    left = tuple(sorted(left))
    rest = tuple(i for i in range(d) if i not in left)
    A = np.asarray(T).astype(float)
    sh = A.shape
    rl = 1
    for i in left:
        rl *= sh[i]
    rr = 1
    for i in rest:
        rr *= sh[i]
    return np.transpose(A, left + rest).reshape(rl, rr)


def ranks3(T, primes=(2, 3, 5, 7, 11, 13, 29, 101)):
    """Exact flattening ranks of a 3-tensor across the three single-mode cuts.
    Fast path: rank mod primes; if a prime achieves 7 that pins the Q rank to 7."""
    A = np.asarray(T, dtype=object)
    out = {}
    for mode in range(3):
        left = (mode,)
        M = flatten_matrix(A, 3, left)
        rr = {}
        for p in primes:
            rr[str(p)] = int(rank_mod(M, p))
        q = max(rr.values())
        if q < 7:
            q = int(rank_int_bareiss(M))
        out[f"mode{mode+1}"] = {"Q": q, "mod": rr}
    return out


def fits3_support(T, allowed_set):
    A = np.asarray(T, dtype=object)
    for t in product(range(P), repeat=3):
        if A[t] != 0:
            if t not in allowed_set:
                return False
            if t[0] == t[1] == t[2] and A[t] == 0:
                return False
    for v in range(P):
        if A[(v, v, v)] == 0:
            return False
    return True


def main():
    outdir = os.path.join(HERE, "..", "outputs")
    allowed = set(p3_support())
    extra = p3_extra_support()
    print("P3 support", len(allowed), "extra", len(extra), extra[:8], flush=True)
    records = []

    # ---- basic P3-circulant tensors
    bases = {
        "p3_ones": {(db, dc): 1 for db in (-1, 0, 1) for dc in (-1, 0, 1)},
        "p3_clique_ones": {(db, dc): 1 for db in (-1, 0, 1) for dc in (-1, 0, 1)
                           if (db, dc) not in [(1, -1), (-1, 1)]},
        "p3_extra_only": {(1, -1): 1, (-1, 1): 1},
        "p3_extra_one": {(1, -1): 1},
        "p3_extra_alt": {(1, -1): 1, (-1, 1): -1},
        "p3_leaves_sym": {(db, dc): 1 for db in (-1, 0, 1) for dc in (-1, 0, 1)},
    }
    for name, f in bases.items():
        T = p3_from_f(f, diag=1)
        ok = fits3_support(T, allowed)
        rec = {"name": name, "family": "p3_circulant", "fitting_P3": ok, "f": {str(k): jval(v) for k, v in f.items()}}
        if ok:
            rec["ranks"] = ranks3(T)
        records.append(rec)
        print(name, ok, rec.get("ranks"), flush=True)

    # ---- scan reflection-symmetric circulant family:
    # f(0,0)=1; A=f(0,1)=f(0,-1); B=f(1,0)=f(-1,0); C=f(1,1)=f(-1,-1); D=f(1,-1)=f(-1,1)
    grid = [0, 1, -1, 2, -2, Fraction(1, 2), Fraction(-1, 2)]
    vals = {}
    special = []
    for A in grid:
        for B in grid:
            for C in grid:
                for D in [0, 1, -1, 2, Fraction(1, 2)]:
                    f = {(0, 0): 1, (0, 1): A, (0, -1): A,
                         (1, 0): B, (-1, 0): B,
                         (1, 1): C, (-1, -1): C,
                         (1, -1): D, (-1, 1): D}
                    T = p3_from_f(f)
                    r = ranks3(T)
                    if r["mode1"]["Q"] < 7 or r["mode2"]["Q"] < 7 or r["mode3"]["Q"] < 7:
                        special.append((A, B, C, D, {k: v["Q"] for k, v in r.items()}, {k: v["mod"]["2"] for k, v in r.items()}))
    print("reflection-symmetric grid tensors with some Q rank <7:", len(special), flush=True)
    for row in special[:80]:
        print("  SPECIAL", row, flush=True)
    records.append({"name": "p3_refl_sym_grid_specials",
                    "family": "p3_circulant", "params": [[jval(x) for x in row[:4]] for row in special],
                    "ranks": [row[4] for row in special], "ranks_mod2": [row[5] for row in special]})
    with open(os.path.join(outdir, "p3_scan.json"), "w") as fh:
        json.dump(records, fh, indent=1)
    print("wrote p3_scan.json", flush=True)


if __name__ == "__main__":
    main()
