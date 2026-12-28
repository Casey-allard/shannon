"""Exact tensor Fourier majorant for the 1,017-block external dictionary."""
import sys
from itertools import product

import numpy as np

from cover import library

if not __debug__:
    raise RuntimeError("Assertions required")

D = 10**9
P = (714285714, 257419676, -178139944, 63577409)


def check_filter():
    # P[j]/D <= delta_{j0} - 2 cos(6 pi j/7)/7 <= (P[j]+1)/D.
    assert 7*P[0] < 5*D < 7*(P[0]+1)

    def at(c):
        u, v = -7*c, 2*D
        return 8*u**3 + 4*u*u*v - 4*u*v*v - v**3

    # Three disjoint intervals, in decreasing cosine order 2pi/7,4pi/7,6pi/7.
    assert all(at(c)*at(c+1) < 0 for c in P[1:])
    assert P[2]+1 < P[3] < P[1]-1
    assert P[0]+1+2*sum(abs(c)+1 for c in P[1:]) < 2*D


def project(v):
    """Return y and an integer upper bound on |y - exact_projection(v)|."""
    err = 0
    w = v.reshape((7,)*5)
    for axis in range(5):
        bound = max(int(w.max()), -int(w.min()))
        assert w.dtype == np.int64 and bound*2*D < 2**63
        err = 2*err + (7*bound+D-1)//D + 1
        acc = P[0]*w
        for j in range(1, 4):
            acc += P[j]*(np.roll(w, j, axis=axis) + np.roll(w, -j, axis=axis))
        w = acc//D
    return w.ravel(), err


def pentagon_controls():
    # Every nonzero frequency visible to the pentagon Gram cancels exactly.
    for k, words in [(2, [(a, 2*a) for a in range(5)]),
                     (4, [(a, 2*a, b+a*a, 2*b) for a, b in product(range(5), repeat=2)])]:
        for h in product((-1, 0, 1), repeat=k):
            if any(h):
                counts = [0]*5
                for x in words:
                    counts[sum(a*b for a, b in zip(h, x)) % 5] += 1
                assert counts == [len(words)//5]*5
    print('PASS pentagon diagonal and nonlinear keyed flat Fourier controls')


def separate(words):
    unit = 10**7
    target = np.zeros(7**5, dtype=np.int64)
    target[words] = unit
    x = target
    dual = np.zeros_like(target)
    # Reconstruct a witness. Only the last integer projection enters the proof.
    for _ in range(1250):
        y, err = project(x-dual-unit//50)
        x = np.maximum(target, y+dual)
        dual += y-x
    b = int(y.min())
    d = int(y[words].min())-b
    assert d > 0

    # For the last projection input v, use f = (proj(v)-b+err)/d.
    num = sum(map(int, y)) + len(y)*(2*err-b)
    den = len(y)*d
    assert (b, d, err, num, den) == (-2045, 9999677, 62, 95611115605, 168064571339)
    print('certificate', b, d, err, num, den)
    assert 1000*num < 569*den
    print('PASS exact bandlimited majorant with mean below 569/1000')


if __name__ == '__main__':
    check_filter()
    pentagon_controls()
    if len(sys.argv) == 2:
        data = library(sys.argv[1])
        words = set().union(*data['seed'].values(),
                            *(t for t in data['public'] if type(t[0]) is int))
        assert len(words) == 1017 and all(type(w) is int and 0 <= w < 7**5 for w in words)
        separate(sorted(words))
    else:
        assert len(sys.argv) == 1
        print('PASS filter enclosure only. Supply iter.json to verify the majorant.')
