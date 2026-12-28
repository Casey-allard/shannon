"""Exact finite checks for Move 96. No claim of numerical optimization."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import ceil
from pathlib import Path
import sys

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
sys.path.insert(0, str(ROOT / "scripts"))
import calibration_suite as controls


def weight(x, y, v, s):
    diffs = [(a-b) % v for a, b in zip(x, y)]
    if any(k not in (0, 1, v-1) for k in diffs):
        return Q(0)
    return s ** sum(k != 0 for k in diffs)


def check_tuple_and_atom():
    # Uniform q has constant potential. This suffices for the tuple construction
    # and the spike identity, whether or not q is a global minimizer.
    for v, n, s in [(7, 1, Q(3, 5)), (5, 1, Q(2, 3)), (7, 2, Q(3, 5))]:
        words = list(product(range(v), repeat=n))
        m = ((1+2*s)/v)**n
        w = {(x,y): weight(x, y, v, s) for x in words for y in words}
        assert all(sum(w[x,y] for y in words) == len(words)*m for x in words)
        for a in (Q(1, 11), Q(2, 3), Q(9, 10)):
            p = {x: (1-a)/len(words) + a*(x == words[0]) for x in words}
            e = sum(p[x]*p[y]*z for (x,y), z in w.items())
            r = sum(p[x]*p[y]*z*sum(i != j for i,j in zip(x,y))
                    for (x,y), z in w.items()) / (n*e)
            t = a*a/((1-a*a)*m)
            assert e == m*(1+t)/(1+t*m)
            assert r <= 1/(1+t)
        for tau in (Q(1, n), Q(1)):
            size = ceil(tau/m)
            pts = [words[0]]*size
            # Strict improvements terminate since there are finitely many tuples.
            while True:
                for i, x in enumerate(pts):
                    costs = {y: sum(w[y,z] for j,z in enumerate(pts) if j != i)
                             for y in words}
                    if costs[x] > (size-1)*m:
                        pts[i] = min(costs, key=costs.get)
                        break
                else:
                    break
            assert len(set(pts)) == size
            assert all(sum(w[x,y] for y in pts if y != x) < tau for x in pts)


def check_padding():
    # b is an exact rational test rate. The rounding lemma needs only 1<=b<v.
    for v, b, d, s in [(7,Q(10,3),2,Q(3,5)), (5,Q(9,4),2,Q(1)),
                        (27,Q(9),10,Q(4,5)), (7,Q(1),2,Q(1))]:
        k = 0
        while (v/b)**k < 64:
            k += 1
        for n in (1, 2, 7, 31):
            M = ceil(b**(n+k))
            assert Q(8*M*M, v**k) / b**n <= Q(M, 4)
            assert M*((1+d*s)/v)**k <= 2*b**n*(b*(1+d*s)/v)**k
            for m in (Q(1, v**n), Q(1, 2**n), Q(1)):
                j = 0
                while m*b**n > (v/b)**j:
                    j += 1
                assert m / v**j <= b**(-n-j)


def check_controls():
    for words in [[(i, 2*i % 5) for i in range(5)], controls.c5_nonlinear_keyed_flat_4d()]:
        assert len(words)**2 == 5**len(words[0])
        assert all(weight(x,y,5,Q(1)) == 0 for x,y in combinations(words,2))
    _, adj = controls.build_g27()
    # Exact rank via rational row reduction of I-A.
    rows = [[Q(int(i == j)-int(adj[i,j])) for j in range(27)] for i in range(27)]
    assert all(sum(z*z for z in row) == 11 for row in rows)
    r = 0
    for j in range(27):
        pivot = next((i for i in range(r,27) if rows[i][j]), None)
        if pivot is None:
            continue
        rows[pivot], rows[r] = rows[r], rows[pivot]
        for i in range(r+1,27):
            factor = rows[i][j]/rows[r][j]
            rows[i] = [x-factor*y for x,y in zip(rows[i], rows[r])]
        r += 1
    assert r == 7 and Q(9, r)*Q(4, 5) > 1
    # Baseline only. The variational rates are not multiplicative graph invariants.
    window = controls.check_w32_window(controls.VARTHETA_C7, controls.VARTHETA_C7_COMP)
    assert window["product_ge_7"] and not window["beats_vartheta_c7"]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks")
    check_tuple_and_atom()
    check_padding()
    check_controls()
    print("PASS: atom, tuple replacement, collision padding, C5, keyed C5^4, G27 rank 7 and W32 baseline")
