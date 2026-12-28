"""Check matching margins, partition derivatives and diffuse tuple counts."""
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, prod
from terminal import ln

if not __debug__:
    raise RuntimeError("Run without -O")


def cubic(t):
    return t**3-2*t**2-t+1


lo, hi = Q("0.55495813208"), Q("0.55495813210")
assert cubic(lo) > 0 > cubic(hi)
for u in (lo, hi):
    assert 1+u*(1-u)**2-2*u == cubic(u)
tau = 2/(7/(1+2*hi)-1)
assert 1-lo*(1-tau) < Q(".924")
assert tau < Q(".862937") and 2*hi*tau < Q(".958")
assert 1/(2*hi)-tau > Q(".038")
# Class 1 in B85. Even removing five positions from each block
# leaves a score exceeding the diffuse overlap ceiling at these widths.
assert Q(7*11-10, 7*11) > tau
assert 2/(7/(1+2*lo)-1) > Q(".862936")


# Threshold for a one-percent error fraction in WITNESS_LISTS.
error = Q(1, 100)
entropy = -error*ln(error, False)-(1-error)*ln(1-error, False)
assert (1-error)*ln(1/tau, False)-entropy > Q(".089")


# Silent path projection and G26 information estimates.
vmax, vmin = 1-lo, 1-hi
smin = 2/tau
assert ln(smin/(2+vmax**2), False) > Q(".05298")
assert -Q(".069")*ln(vmax, True) > Q(".05585")
for p, margin in ((Q(".069"), Q(".05585")), (Q(".01"), Q(".1145"))):
    edges = [p, (1-3*p)/2, p, (1-3*p)/2, p]
    assert sum(edges) == 1 and min(edges) > 0
    assert all(edges[j]+edges[j+1] == (1-p)/2 for j in range(4))
    assert 2*p < vmin**2*(1-p)
    assert ((1-p)*ln(smin*(1-p)/2, False)
            + p*ln(smin*p/vmax**2, False)) > margin
assert -vmax/(2+vmax)*ln(vmin, False) < Q(".14737")
assert ln(smin/2, False) > Q(".14741")


def check_partition():
    # Two row anchors and four outside positions, with all pairs allowed.
    edges = [(i, j, k) for i in range(2) for j, k in combinations(range(2, 6), 2)]
    matchings = [m for size in range(3) for m in combinations(edges, size)
                 if len(set().union(*m)) == 3*size]
    assert len(matchings) == 19
    for scale in (Q(1, 20), Q(1, 10), Q(1, 2)):
        w = {e: scale*((sum(e) % 5)+1)/6 for e in edges}
        load = max(sum(w[e] for e in edges if j in e) for j in range(6))
        total = sum(w.values())
        for t in (Q(1, 40), Q(1, 7), Q(1)):
            wt = {m: prod(t*w[e] for e in m) for m in matchings}
            z = sum(wt.values())
            derivative = sum(len(m)*wt[m]/t for m in matchings)
            assert derivative == sum(w[e]*wt[m] for m in matchings for e in edges
                                     if all(set(e).isdisjoint(f) for f in m))
            assert 0 <= total-derivative/z <= t*3*load*total
            assert ln(z, True) <= t*total
            assert ln(z, False) >= t*total-t*t*3*load*total/2


def check_tuples():
    for n in range(1, 10):
        weights = [Q(2*j, n*(n+1)) for j in range(1, n+1)]
        for r in range(1, 6):
            terms = {h: factorial(r)*prod(weights[j] for j in h)
                     for h in combinations(range(n), r)}
            assert 0 <= 1-sum(terms.values()) <= Q(r*(r-1), 2)*max(weights)
            for j in range(n):
                assert sum(v for h, v in terms.items() if j in h) <= r*weights[j]


if __name__ == "__main__":
    check_partition()
    check_tuples()
    print("PASS matching lift, lists, silence cost, redraw, derivative, tuple loads")
