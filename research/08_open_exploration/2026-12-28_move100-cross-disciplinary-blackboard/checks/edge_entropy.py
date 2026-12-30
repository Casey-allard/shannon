"""Rational checks of EDGE_ENTROPY estimates and the quotient noise laws."""
from fractions import Fraction as F
from itertools import product


def check():
    # z=2cos(2pi/7) is the unique positive root by the geometric sum
    # and Descartes' rule of signs.
    poly = lambda z: z**3+z**2-2*z-1
    lo, hi = F(3764, 10000), F(3766, 10000)
    assert poly(2*(1-hi)) < 0 < poly(2*(1-lo))
    assert F(2646, 1000)**2 > 7
    assert hi*F(1646, 1000)/35 < F(18, 1000)
    assert 4*(1-hi)/15 > F(166, 1000)
    assert F(1018, 1000)-F(166, 5000) <= F(985, 1000)
    assert 3*F(577, 1000)**2 < 1
    for upper, ratio in [(F(985, 1000), F(1577, 1000)),
                         (F(1018, 1000), F(18, 10))]:
        assert (1-hi**2)/(3*upper)+lo**2*ratio**2/4 > hi
    for p in (5, 7):
        for a, b in ([(1, 2), (2, 3)] if p == 7 else [(1, 2)]):
            def quotient(x, y, z):
                return ((y-a*x) % p, (z-b*x) % p)
            shifts = {quotient(*v) for v in product(range(2), repeat=3)}
            assert len(shifts) == 8
            closed = {quotient(*v) for v in product((-1, 0, 1), repeat=3)}
            assert closed == {((x-u) % p, (y-v) % p)
                              for x, y in shifts for u, v in shifts}
            if p == 7:
                assert len(closed) == (23 if a == 1 else 27)
            for y, z in product(range(p), repeat=2):
                fiber = [(x, (y+a*x) % p, (z+b*x) % p) for x in range(p)]
                assert all(len(set(axis)) == p for axis in zip(*fiber))
    print("Rational entropy margins and projected clique channels passed")


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    check()


def check_spectator():
    from pathlib import Path
    from runpy import run_path
    phase = Path(__file__).resolve().parents[2]
    data = run_path(str(phase/'2026-12-27_move98-quotient-fibers/checks/face.py'))
    reps, weights, mul, C, lower = (data[k] for k in
                                    ('reps', 'weights', 'mul', 'C', 'lower'))
    for x, y in set(data['Q']) - data['D']:
        terms = []
        for (i, j), w in zip(reps, weights):
            a = (i*x+j*y) % 7
            terms.append(mul(w, C[min(a, 7-a)]))
        assert lower(*map(sum, zip(*terms))) > 0
    print('Q26 primal strictly positive on all nonedges')


if __name__ == '__main__':
    check_spectator()
