"""All centers and masks. Exact margins for entropy and incidence, full entropy optional."""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import cos, log, pi
from pathlib import Path
import json
import sys

from terminal import ln

if not __debug__:
    raise RuntimeError("Run without -O")

root = next(p for p in Path(__file__).resolve().parents if (p/'lakefile.toml').exists())
code = json.loads((root/'external/c7_proof_bundle/certificates/witness_k5_367.json').read_text())['words']
assert len(code) == 367 and all(len(row) == 5 and all(0 <= i < 7 for i in row) for row in code)
assert 367*100000**5 > 325784**5
assert ln(Q("2.2"), True) < Q(".79") < Q(".793")


@lru_cache(None)
def lower(x):
    return ln(Q(x), False)


def contact_control():
    for x in code:
        opts = Counter()
        for y in code:
            ds = [min((a-b) % 7, (b-a) % 7) for a, b in zip(x, y)]
            if x != y:
                assert max(ds) >= 2
            if 3 in ds:
                continue
            twos = sum(1 << j for j, d in enumerate(ds) if d == 2)
            opts[twos, ds.count(1)] += 1
        assert opts[0, 0] == 1
        for mask in range(1, 32):
            k = mask.bit_count()
            d = (0, 0, 6, 4, 2, 2)[k]
            if k == 1:
                d = 2*sum(cnt for (t, a), cnt in opts.items() if t == mask)
                assert d >= 6
            mass = ones = twos = 0
            for (t, a), cnt in opts.items():
                if t & ~mask:
                    continue
                b = t.bit_count()
                num = cnt*d**(k-b)
                mass += num
                ones += num*a
                twos += num*b
            assert 100*ones > 10*k*mass
            assert 22*k*mass < 100*twos < 36*k*mass
            entropy = lower(Q(mass, d**k))+Q(twos, mass)*lower(d)
            assert entropy > Q(".793")*k
    print("PASS every center and every mask, 367 x 31")


def ambiguity(C, q, full):
    # Lower masses use 0.554 and 0.445 on the two outcomes at C7 endpoints.
    # For C5 use 0.618 and 0.381. Units 1000^-n.
    n = len(C[0])
    u = 1/(2*cos(pi/q))
    a, b = (554, 445) if q == 7 else (618, 381)
    # u is the unique root in (1/2, 1) for the respective cycle.
    assert q in (5, 7)
    def poly(x):
        return x**3-2*x*x-x+1 if q == 7 else x*x+x-1
    assert poly(Q(a, 1000))*poly(1-Q(b, 1000)) < 0
    table = {}
    for ds in product(range(q), repeat=n):
        hit = sum(1 << k for k, x in enumerate(ds) if x == 0)
        end = sum(1 << k for k, x in enumerate(ds) if x in (1, q-1))
        h = end.bit_count()
        row = []
        z = end
        while True:
            i = z.bit_count()
            weight = (u**i*(1-u)**(h-i) if full else
                      a**i*b**(h-i)*1000**(n-h))
            row.append((hit+z, hit, weight))
            if not z:
                break
            z = (z-1) & end
        table[ds] = row
    total = 0
    for R in product(range(q), repeat=n):
        y_mass, joint = {}, {}
        for x in C:
            for y, j, w in table[tuple((i-k) % q for i, k in zip(x, R))]:
                y_mass[y] = y_mass.get(y, 0)+w
                joint[y, j] = joint.get((y, j), 0)+w
        if full:
            total += sum(w*log(y_mass[y]/w) for (y, _), w in joint.items())
        else:
            # Use log(z) >= 2(z-1)/(z+1) for z >= 1, then round downward.
            total += sum((2*w*(y_mass[y]-w))//(y_mass[y]+w)
                         for (y, _), w in joint.items())
            if 10*total > n*q**n*len(C)*1000**n:
                print("PASS exact hit entropy > 0.1 per site", q, len(C))
                return
    if full:
        print("Floating entropy per site", q, len(C), total/(n*q**n*len(C)))
    else:
        raise AssertionError("Insufficient lower mass")


def slope_check():
    # Directed intervals for the full-block TILT relation j + h i = dt n.
    q, r = Q(".9009688679"), Q(".9009688680")
    def cubic(x):
        return 8*x**3 - 4*x*x - 4*x + 1
    assert cubic(q) < 0 < cubic(r)
    u, v = 1/(2*r), 1/(2*q)
    t, T = u*u/(1+2*v), v*v/(1+2*u)
    a, A = (1+2*u*u)/(1+2*v), (1+2*v*v)/(1+2*u)
    c, C = 2*u/(1+2*v), 2*v/(1+2*u)
    d, D = 4*q-2, 4*r-2
    h = t*(d-2*(1-q)*A/c)
    H = T*(D-2*(1-r)*a/C)
    eps = Q(".0001")
    assert h > Q(".192") and D*T+eps < Q(".2343")
    x, y = Q(".723"), Q(".185")
    assert -lower(x) < Q(".3244") and -lower(y) < Q("1.688")
    assert Q("1.688")*Q(".2343")+Q(".3244")-Q("1.688")*Q(".192") < Q(".396")
    assert lower(Q("1.949")) > Q(".6673")
    # Ratio of the rational weight to the Q kernel on retained pairs.
    base = ln(1/a, True)
    one, two = ln(x*A/c, True), ln(y*A/t, True)
    assert one > 0 > two and d*t-H/2-eps > Q(".138")
    assert base+one/2+two*Q(".138") < Q(".289")
    assert Q("1.414214")**2 > 2
    assert ln(A+Q("1.414214")*T, True) < -Q(".028")
    for label in ["2_10", "3_33", "4_108", "5_367"]:
        path = root/f"external/c7_proof_bundle/certificates/witness_k{label}.json"
        words = json.loads(path.read_text())["words"]
        n = len(words[0])
        counts = Counter()
        for w in words:
            for z in words:
                ds = [min((i-j) % 7, (j-i) % 7) for i, j in zip(w, z)]
                assert w == z or max(ds) >= 2
                if 3 not in ds:
                    counts[ds.count(1), ds.count(2)] += 1
        assert counts[0, 0] == len(words)
        mass = sum(k*x**i*y**j for (i, j), k in counts.items())/len(words)
        assert ln(mass, True) < n*Q(".262")
    # Reversing the destination triple makes the cross matrix symmetric.
    R = [[y, 0, x], [0, x, x], [x, x, 0]]
    v = [3, 6, 5]
    numerator = sum(a*b*R[i][j] for i, a in enumerate(v) for j, b in enumerate(v))
    assert lower(numerator/sum(a*a for a in v)) > Q(".281")
    print("PASS slope, weighted pair thresholds, four controls and shifted triples")


if __name__ == "__main__":
    slope_check()
    contact_control()
    sys.path.insert(0, str(root/"scripts"))
    from calibration_suite import c5_nonlinear_keyed_flat_4d
    for C, q in (([(i, 2*i % 5) for i in range(5)], 5),
                 (c5_nonlinear_keyed_flat_4d(), 5), (code, 7)):
        ambiguity(C, q, False)
        if "--full" in sys.argv:
            ambiguity(C, q, True)
