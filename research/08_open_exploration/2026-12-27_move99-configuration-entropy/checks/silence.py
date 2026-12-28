"""Rational bounds for SILENCE and finite incidence checks for PHASES."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import cos, log, pi, sqrt
from terminal import h, ln

if not __debug__:
    raise RuntimeError("Run without -O")


def bounds():
    # Invert the largest positive root of the triple-angle cubic.
    a, b = F(".9009688679"), F(".9009688680")
    def cubic(x):
        return 8*x**3-4*x**2-4*x+1
    assert cubic(a) < 0 < cubic(b)
    lo, hi = 1/(2*b), 1/(2*a)
    sl, sh = 7/(1+2*hi)-1, 7/(1+2*lo)-1
    cl, ch = 1/(2*hi**2)-1, 1/(2*lo**2)-1
    assert (1/lo-1)/cl < F("1.29")
    margins = []
    for left, right, i, j in [(0, 20, 5, 45), (20, 44, 12, 38),
                               (44, 70, 18, 23), (70, 129, 24, 0)]:
        p, q = F(i, 100), F(j, 100)
        m = 1-2*p-q
        assert 2*(p+q) <= 1 and m >= p > 0
        for xi in [F(left, 100), F(right, 100)]:
            x = (1-lo)*xi/(sl*lo)
            ys = [2*(1/u-1-xi*c)/s for u, c, s in product((lo, hi),
                        (cl, ch), (sl, sh))]
            upper = -ln(m, False)+x*ln(m/p, True)+max(y*ln(m/(p+q), y >= 0) for y in ys)
            margins.append(F(".735")+F(".88")*xi-F(".52")*xi**2-upper)
    assert min(margins) > 0
    gap = ((3-hi)*(ln(sl, False)-F(".735"))+h(hi, False)
           -hi*ln(F(2), True)-F(".36")*sh*hi)
    assert gap > F(".09749") and F(".52")*sh < F("1.206")
    assert F(".09")*hi/(hi+F(".09")) < F(".0804") < F(97, 1206)
    A, w, R = F(".097"), F(".555"), F("1.11")
    assert hi < w
    B, C = A*(3+R+w)-F("1.206")*w*R, A*(3+R)*w
    assert B*B < 4*A*C
    print("PASS silence: rational quadratic margin", float(min(margins)),
          "gap", float(gap))


def blocks():
    triples = {x[i:]+x[:i] for x in [(1, 2, 4), (6, 5, 3)] for i in range(3)}
    even = [p for p in permutations(range(4))
            if sum(i > j for i, j in combinations(p, 2)) % 2 == 0]
    quads = {tuple(x[i] for i in p) for p in even
             for x in [(0, 1, 2, 4), (0, 6, 3, 5)]}
    for d, code, size, high in [(3, triples, 6, 2), (4, quads, 24, 4)]:
        assert len(code) == size
        for x, y in combinations(code, 2):
            assert any((a-b) % 7 in (2, 3, 4, 5) for a, b in zip(x, y))
        for i in range(d):
            assert all(sum(x[i] == k for x in code) == size//(2*d)
                       for k in range(1, 7))
        for bit in (0, 1):
            for out in combinations(range(d), d-3+bit):
                ns = [x for x in code if all((i in out) == (a == 0)
                      for i, a in enumerate(x) if a not in (1, 6))]
                assert len(ns) == (high if bit else 6)
                assert all(sum(a in (1, 6) for a in x) == 1 for x in ns)
                ep = [next(i for i, a in enumerate(x) if a in (1, 6)) for x in ns]
                assert sum(i == j for i, j in product(ep, repeat=2))*(
                    d-2 if bit else 3) == len(ns)**2
    print("PASS G21: separation, marginals, degrees and posterior overlap")
    return sorted(quads)


def replay(code):
    # Nonuniform input and a nonproduct change of channel on two blocks.
    u = 1/(2*cos(pi/7))
    T = 7/(1+2*u)
    s = T-1
    rows = {}
    for i, x in enumerate([a+b for a in code[:4] for b in code[-4:]], 1):
        for y in product((0, 1), repeat=len(x)):
            w = 1.
            for letter, bit in zip(x, y):
                p = 1 if letter == 0 else u if letter in (1, 6) else 0
                w *= p if bit else 1-p
            if w:
                rows[x, y] = (i*(1+sum(y)**2)*w, w)
    total = sum(q for q, _ in rows.values())
    joint = {k: q/total for k, (q, _) in rows.items()}
    px, py = {}, {}
    for (x, y), q in joint.items():
        px[x] = px.get(x, 0)+q
        py[y] = py.get(y, 0)+q
    K = sum(q*log(q/px[x]/rows[x, y][1]) for (x, y), q in joint.items())
    G = sum(q*log(q) for q in px.values())+2*K-sum(
        q*log(q/s**(len(y)-sum(y))) for y, q in py.items())
    div = mass = silent = overlap = mismatch = reported = shared = 0.
    for y, prob in py.items():
        ns = [x for x in px if (x, y) in joint]
        for i, bit in enumerate(y):
            r = sum(joint[x, y] for x in ns if x[i] in (1, 6))/prob
            if bit:
                reported += prob*r
            else:
                silent += prob*r*r
        for x, z in product(ns, repeat=2):
            q = joint[x, y]*joint[z, y]/prob
            ref = sqrt(px[x]*px[z])*rows[x, y][1]*rows[z, y][1]/s**(len(y)-sum(y))
            div += q*log(q/ref)
            mass += ref
            for a, b, bit in zip(x, z, y):
                if a in (1, 6):
                    overlap += q*(b in (1, 6) and not bit)
                    shared += q*(b in (1, 6) and bit)
                    mismatch += q*(b == 0)
    assert 0 < mass <= 1 and abs(div-G) < 1e-10
    assert abs(silent-overlap)+abs(reported-mismatch-shared) < 1e-10
    print("PASS silence: changed-law pair divergence and both overlap identities")


if __name__ == "__main__":
    bounds()
    replay(blocks())
