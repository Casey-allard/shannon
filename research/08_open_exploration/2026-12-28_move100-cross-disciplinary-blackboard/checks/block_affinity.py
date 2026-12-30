"""Exact controls for projection, clipping, algebraic conjugates and bridge merging."""
from fractions import Fraction as Q
from itertools import combinations, product
from collections import Counter
from math import prod


def cubic(z):
    return z**3-z**2-2*z+1


assert cubic(-Q(3,2)) < 0 < cubic(-1)
assert cubic(0) > 0 > cubic(1)
lo, hi = Q(1), Q(2)
for _ in range(120):
    x = (lo+hi)/2
    if cubic(x) < 0:
        lo = x
    else:
        hi = x
L, U = (7*z/(2+z) for z in (lo, hi))
assert Q(33176,10000) < L < U < Q(33177,10000)
for b in (1, 2, 3, 4, 5, 8):
    for a in (1, 2):
        assert int((L*a)**b) == int((U*a)**b)
        assert (L*a)**b > int((U*a)**b)
print('Strict factors verified for 1,2,3,4,5,8')


def verify(code, q, cap):
    n = len(code[0])
    outputs = [tuple((x+b) % q for x,b in zip(w,noise))
               for w in code for noise in product(range(2), repeat=n)]
    assert len(set(outputs)) == len(code)*2**n
    for D,A in [(code,cap),(outputs,2*cap)]:
        for size in range(n+1):
            for I in combinations(range(n), size):
                counts = Counter(tuple(w[i] for i in I) for w in D)
                assert max(counts.values()) <= A**(n-size)
        for k in range(1,n):
            factors = []
            rhs = 1
            for l in (k, n-k):
                values = {v:1+sum((i+1)*x for i,x in enumerate(v))%11
                          for v in product(range(q), repeat=l)}
                factors.append(values)
                m = int(A**l)
                r = A**l-m
                descending = sorted(values.values(), reverse=True)
                t = descending[m]
                top = sum(descending[:m])+r*t
                assert top == A**l*t+sum(max(0,z-t) for z in descending)
                assert top**2 <= (m+r*r)*sum(z*z for z in descending)
                rhs *= top
            assert sum(factors[0][w[:k]]*factors[1][w[k:]] for w in D) <= rhs


# For these explicit finite controls all projections satisfy the rational caps.
C = [(0,0),(0,2),(1,4),(2,6),(2,1),(3,3),(4,5),(4,0),(5,2),(6,4)]
verify(C,7,U)
verify([x+y for x in C for y in C],7,U)
pent = [(i,2*i%5) for i in range(5)]
verify([x+y for x in pent for y in pent],5,Q(9,4))
assert len(pent)**2 == 5**2 and (len(pent)*4)**2 == (4*5)**2
print('Projection and clipping controls passed on both cycles')

# Two varying bridges, each with one ambiguous pair (0,1).
weights = ((2,3,5),(7,1,2))
totals = {}
for i,j in product(range(3), repeat=2):
    key = (i//2,j//2)
    totals[key] = max(totals.get(key,0),weights[0][i]*weights[1][j])
assert sum(totals.values()) == prod(sum(w)-min(w[:2]) for w in weights)
print('Conditional bridge product bound passed')

keyed = [(i,2*i%5,(j+i*i)%5,2*j%5) for i,j in product(range(5), repeat=2)]
verify(keyed,5,Q(9,4))
# Period-two hidden encoder, returning to state 0 after each diagonal pair.
paths = {(0, ()): Q(1)}
for _ in range(4):
    nxt = {}
    for (state, word), mass in paths.items():
        row = [(a+1,a,Q(1,5)) for a in range(5)] if state == 0 else [
            (0,2*(state-1)%5,Q(1))]
        for dest,a,p in row:
            key = dest,word+(a,)
            nxt[key] = nxt.get(key,0)+p*mass
    paths = nxt
assert paths == {(0,x+y):Q(1,25) for x in pent for y in pent}
print('Keyed and periodic hidden-state pentagon controls passed')

# Posterior identity with an overlapping, nonproduct prior and a free rational
# kernel parameter. Group posterior numerators by the actual received word.
for q in (5,7):
    for b in (1,2,3):
        prior = {x: Q(1+sum(x)**2) for x in product(range(3),repeat=b)}
        norm = sum(prior.values())
        prior = {x:w/norm for x,w in prior.items()}
        table = {}
        for x,px in prior.items():
            for bits in product(range(2),repeat=b):
                y = tuple((i+j)%q for i,j in zip(x,bits))
                table.setdefault(y,{})[x] = px/2**b
        for u in (Q(1,2),Q(5,9)):
            lhs = rhs = Q(0)
            for row in table.values():
                py = sum(row.values())
                for x,wx in row.items():
                    for z,wz in row.items():
                        h = sum(i!=j for i,j in zip(x,z))
                        lhs += py**2 * (wx/py)*(wz/py)*(2*u)**h
            for x,px in prior.items():
                for z,pz in prior.items():
                    rhs += px*pz*prod(1 if i==j else u if (i-j)%q in (1,q-1)
                                      else 0 for i,j in zip(x,z))/2**b
            assert lhs == rhs
print('Posterior replica identity passed on overlapping priors')

for code,q in [(C,7),(pent,5),(keyed,5)]:
    n = len(code[0])
    for k in range(n+1):
        for I in combinations(range(n), k):
            lists = {}
            for x in code:
                for t in product(range(2), repeat=k):
                    lists.setdefault(tuple((x[i]+a)%q for i,a in zip(I,t)),[]).append(x)
            # Compare coefficients of u^j on both sides before the PSD bound.
            lhs, rhs = Counter(), Counter()
            for row in lists.values():
                for x,z in product(row, repeat=2):
                    j = sum(x[i]!=z[i] for i in I)
                    lhs[j] += 2**j
            for x,z in product(code, repeat=2):
                if all((x[i]-z[i])%q in (0,1,q-1) for i in I):
                    rhs[sum(x[i]!=z[i] for i in I)] += 2**k
            assert lhs == rhs
print('All masks passed coefficientwise list identity')

# Monotone lower endpoints and three positive terms of -log(1-x).
u_low, u_high = 7/(2*U)-Q(1,2), 7/(2*L)-Q(1,2)
def ratio(t,j):
    return (t**j-Q(1,2)**j)/(1-t**j)
assert ratio(u_high,2) < ratio(u_low,1)
loss = ratio(u_low,2)*(L**2/10-1)
assert 0 < loss < 1 and sum(loss**j/j for j in range(1,4)) > Q(847,100000)
print('Two-site entropy surplus exceeds 0.00847 nats')
