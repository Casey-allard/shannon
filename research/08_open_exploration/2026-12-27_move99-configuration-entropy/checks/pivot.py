"""Finite checks for PIVOT and PREDICTION. Entropies use floating point."""
from collections import defaultdict
from itertools import combinations, product
from math import cos, log, pi

if not __debug__:
    raise RuntimeError("Run without -O")


def observation(code, q):
    u = 1/(2*cos(pi/q))
    p = (1+2*u)/q
    m = len(code[0])
    out = defaultdict(float)
    for x in code:
        for y in product(range(2), repeat=m):
            prob = 1/len(code)
            for i, j in zip(x, y):
                w = 1 if i == 0 else u if i in (1, q-1) else 0
                prob *= w if j else 1-w
            if prob:
                out[y] += prob
    assert abs(sum(out.values())-1) < 1e-12
    ratios = {y: v/(p**sum(y)*(1-p)**(m-sum(y))) for y, v in out.items()}
    kl = sum(v*log(ratios[y]) for y, v in out.items())
    renyi = log(sum(v*ratios[y] for y, v in out.items()))
    deficit = -m*log(p)-log(len(code))
    assert kl <= renyi+1e-12 <= deficit+2e-12
    return out, deficit-kl


def test(code, q):
    assert all(any(2 <= (a-b) % q <= q-2 for a, b in zip(x, y))
               for x, y in combinations(code, 2))
    out, slack = observation(code, q)
    sectors = defaultdict(list)
    for x in code:
        sectors[tuple(i == 0 for i in x)].append(x)
    mean = ambiguity = 0.
    for group in sectors.values():
        weight = len(group)/len(code)
        sub = [tuple(i for i in x if i) for x in group]
        mean += weight*observation(sub, q)[1]
        for y, prob in observation(group, q)[0].items():
            joint = prob*weight
            ambiguity += joint*log(out[y]/joint)
    assert abs(mean-ambiguity-slack) < 1e-11
    return ambiguity


if __name__ == '__main__':
    path = [tuple(map(int, s)) for s in '12 14 26 31 33 45 51 53 65'.split()]
    assert len(observation(path, 7)[0]) == 3
    assert len(path) > 3**2-1
    assert test(path+[(0, 0)], 7) < 1e-12
    assert test([(0, 2), (1, 4)], 7) > 0
    square = [(i, 2*i % 5) for i in range(5)]
    keyed = [x+((j+x[0]**2) % 5, 2*j % 5) for x in square for j in range(5)]
    for base, q in ((square, 5), (keyed, 5), (path+[(0, 0)], 7)):
        for shifts in product(range(q), repeat=len(base[0])):
            test([tuple((j-s) % q for j, s in zip(x, shifts)) for x in base], q)
    u = 1/(2*cos(pi/7))
    p, a = (1+2*u)/7, u/3
    gain = -log(3*p)-a*log(a/p)-(1-a)*log((1-a)/(1-p))
    assert .06532 < gain < .06533
    print(f"PASS pivot: square, keyed pentagon, all rotations, prediction threshold {gain:.8f}")


def log_interval(x):
    # log x = 2 atanh((x-1)/(x+1)), bounded by the geometric tail.
    r = (x-1)/(x+1)
    val = 2*sum(r**j/j for j in range(1, 21, 2))
    err = 2*abs(r)**21/(21*(1-r*r))
    return val-err, val+err


if __name__ == '__main__':
    from fractions import Fraction as F
    low, high = F(".9009688679"), F(".9009688680")
    def poly(x):
        return 8*x**3-4*x**2-4*x+1
    assert poly(low) < 0 < poly(high)
    a0, a1 = 1/(6*high), 1/(6*low)
    p0, p1 = (1+1/high)/7, (1+1/low)/7
    assert 0 < a0 < a1 < p0 < p1 < 1
    # d(a||p) decreases in a, increases in p here.
    def bound(a, p, side):
        return (log_interval(1/(3*p))[side] - a*log_interval(a/p)[1-side]
                - (1-a)*log_interval((1-a)/(1-p))[1-side])
    assert F('.06532723') < bound(a0, p1, 0) < bound(a1, p0, 1) < F('.06532724')
    print('PASS rational prediction enclosure (0.06532723, 0.06532724)')
