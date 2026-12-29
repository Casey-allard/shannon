"""Certify clique lower bounds for root path spectral product factors."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Assertions required")


def lee(x):
    return min(x % 7, -x % 7)


def clique(n, zero, need):
    # Find a clique containing the origin using differences in the forced zeros.
    choices = [x for x in product(range(7), repeat=n) if zero(*x)]

    def visit(X, k):
        if not k:
            return True
        while len(X) >= k:
            x = X.pop()
            if visit([y for y in X if zero(*(a-b for a,b in zip(x,y)))], k-1):
                return True
        return False

    assert not zero(*([0]*n))
    assert visit(choices, need-1)


D = [((3*x+y)%7, (3*x-y)%7) for x,y in product(range(7), repeat=2)
     if lee(x) <= 2 and lee(x)+lee(y) <= 3]
assert (2,0) in D and (5,0) in D
states = [{0}, {0,1}, {0,3}, {0,1,3}]
weights = [1,F(3,2),F(3,2),F(9,4)]
edges = [[4,2,3,2], [6,3,5,3], [6,3,3,2], [14,6,6,4]]
for i,A in enumerate(states):
    B = A | {2}
    assert {r for l,r in D if lee(l) in A} == {r for r in range(7) if lee(r) in B}
    left = [7,3,3,2][i]
    right = [2,3,3,7][i]
    clique(1,lambda l: lee(l) not in A,left)
    clique(1,lambda r: 0 < lee(r) and lee(r) in B,right)
    assert 9 <= 2*left*weights[i] and 2*weights[i] <= right
    for j,C in enumerate(states):
        def forced(r,l):
            return (lee(r) in B and lee(r+l) <= 1
                    and (lee(l) not in C or (lee(l) == 0 and lee(r) != 0)))

        clique(2,forced,edges[i][j])
        assert 3*weights[i] <= edges[i][j]*weights[j]
T0 = F(63,19)
assert 27*T0**7 > 343**2 and 3*T0**4 > 343
print("Four reachable states, eight endpoints and sixteen transition bounds verified")
