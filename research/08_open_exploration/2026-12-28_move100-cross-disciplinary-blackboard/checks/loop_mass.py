"""One-site inequalities for the dense F7 loop proof."""
from fractions import Fraction as F
from itertools import product
from math import prod

from anneal import board_law, interval, power

if not __debug__:
    raise RuntimeError("Assertions required")

a, P, _ = board_law()
rho = a + F(5,3)
u = (7*P[0]-1)/2
w = [interval(1), P[1]/(2*P[0]), P[2]/(2*P[0]), interval(0)]
Q = range(7)
L = [interval(1),u,interval(0),interval(0),interval(0),interval(0),u]
K = [[interval(0) for y in Q] for x in Q]
for i,j,k in product((-1,0,1), repeat=3):
    K[j+k][i+j-k] += L[i]*L[j]*L[k]
assert max(K[x][y].hi for x,y in product(Q, repeat=2) if x or y) < F(".73")
W = [w[min(x,7-x)] for x in Q]
assert max(v.hi for v in W[1:]) < F(".81")
U = [W[y]*W[(x+y)%7]*W[(x-y)%7] for x,y in product(Q, repeat=2)]


def moment(xs,s):
    return sum(prod([x]*s) for x in xs)


T,R,Y = {},{},{}
for s in (2,3,4,5,6,8,10,11,12):
    T[s] = moment(sum(K,[]),s)*power(moment(L,s)/7,rho)
    Y[s] = moment(U,s)*power(moment(W,s),rho)
    R[s] = Y[s]/49
    print(s, "T,R,Y upper (display rounded)", *(round(float(x[s].hi),8) for x in (T,R,Y)))
C = {s:max(T[s].hi,R[s].hi) for s in T}
assert C[2] < F(".323") and T[4].hi < F(".085")
assert Y[6].hi < F("2.65") and Y[11].hi < F("1.39")
assert T[2].lo > F(".322") and T[4].hi < T[2].lo**2
assert max(49*C[2]**(b-1)*C[14-2*b] for b in range(2,7)) < F(".50")
cap = F(".7")
errors = [49*T[4].hi*cap**8, Y[6].hi**2/49,
          Y[11].hi*T[4].hi/cap**3]
assert max(errors) < F(".5")
assert T[2].hi*Y[5].hi**2 < Y[6].lo**2
assert Y[3].hi**2 < 49*Y[6].lo
assert max(T[6].hi, C[2]*C[4], C[2]**3) < R[6].lo
assert F(".53") < F(".95")**12

# Fourth moment: all nonzero projections of the 3-dimensional zero-sum space.
# Coarse rational bounds on the weights suffice.
scale = 10**6
upper = lambda x: 1 + int(scale*x.hi)
k = [[upper(x) if x.hi else 0 for x in row] for row in K]
l = [upper(x) if x.hi else 0 for x in L]
triples = list(product(Q,repeat=3))
lines = [x for x in triples if any(x) and next(y for y in x if y)==1]
spaces = [[tuple(t*i%7 for i in x) for t in Q] for x in lines]
spaces += [[y for y in triples if sum(i*j for i,j in zip(x,y))%7==0] for x in lines]
counts = [0,0,0]
for space in spaces+[triples]:
    V = [(*x, -sum(x)%7) for x in space]
    if any(not any(c) for c in zip(*V)):
        continue
    if len(V)==49 and any(all((x[0]+x[i])%7==0 for x in V) for i in range(1,4)):
        continue
    A = sum(prod(k[i][j] for i,j in zip(x,y)) for x in V for y in V)
    B = sum(prod(l[i] for i in x) for x in V)
    value = F(A,scale**4)*power(F(B,len(V)*scale**4),rho)
    assert value.hi < T[2].lo**2
    counts[[7,49,343].index(len(V))] += 1
assert counts == [31,50,1]
print("Fourth moment classes",counts)

for values, dim in ((W,1),(U,2)):
    assert all(v.lo > 0 or v.hi == 0 for v in values)
    assert values[0].lo == values[0].hi == 1
    assert max(v.hi for v in values[1:]) < 1
    support = [x for x,v in zip(product(Q,repeat=dim),values) if v.lo > 0]
    assert len({tuple((a-b)%7 for a,b in zip(x,y))
                for x in support for y in support}) == 7**dim
print("Local supports have full difference sets and unique maxima")

# B137, retaining every row except one triple pool.
from anneal import elementary


def log_bounds(x):
    return elementary("ln", interval(x))


kappa, delta, decay, tail, order = F(1,3), F(".045"), F(".08"), F(".014"), 284
budget = kappa*log_bounds(7/sum(L)).lo/10
volume = delta*log_bounds(48/delta) + (1-delta)*log_bounds(1/(1-delta))
assert volume.hi < 9*budget
assert kappa*log_bounds(sum(L)/moment(L,2)).lo > decay
assert -delta*log_bounds(F(".73")).hi > tail
assert 2*tail < decay and order % 2 == 0
assert log_bounds(49).hi/(order-2) < min(tail, decay/4, budget)

# B138, Jensen constant for individual output labels at order six.
gamma = moment([x*sum(L)/7 for x in W],5)
assert F(".004") < gamma.lo < gamma.hi < F(".005")
print("One triple pool: valid fixed order",order,"and Jensen factor",float(gamma.lo))

# Unperturbed triple pool, exact uniform improvement over pure row cost.
pure = sum(W)*moment(W,5)/(7*moment(W,6))
assert F(".51678761549") < pure.lo <= pure.hi < F(".51678761550")
w5 = [prod([x]*5) for x in W]
mixed = sum(power((w5[i]+w5[(i+3)%7])/2,F(6,5))
            for i in Q if w5[i].hi or w5[(i+3)%7].hi)
deficit = 1-mixed/moment(W,6)
ratios = []
for a,b in ((2,2),(2,5),(-2,-2),(-2,-5)):
    common = sum(min(U[7*x+y].lo,U[7*((x+3*a)%7)+(y+3*b)%7].lo)**6
                 for x,y in product(Q,repeat=2))
    ratios.append(common/sum(U).hi**6)
gain = 2*deficit.lo*min(ratios)**3/power(7,F(6,5)).hi
print("Pure zero probability",float(pure.lo),"strict cost gain at least",float(gain))
assert gain > F("1e-19")

# G64. A unit-ratio flip on either triple pool.
# Track powers of W(1),W(2) exactly, using None for zero weight.
def monomial(j):
    return [(0,0),(1,0),(0,1),None][min(j%7,(-j)%7)]


def exponents(j, sign):
    labels = [monomial(j)]
    for x,y in ((-1,-1),(-1,0),(-1,0)):
        x -= 2*(j+1)
        y = sign*(y-2*(j+1))
        labels.extend(monomial(z) for z in (y,x+y,x-y))
    if None in labels:
        return None
    return tuple(map(sum,zip(*labels)))


for sign in (-1,1):
    fibers = {j:exponents(j,sign) for j in range(-2,3)}
    assert fibers == {-2:None,-1:(6,1),0:None,1:None,2:(6,1)}


def tilt_energy(values):
    return sum(-prod([v]*6)*log_bounds(v) for v in values if v.lo)/moment(values,6)


energy = tilt_energy(U)+rho*tilt_energy(W)
assert F(".224") < energy.lo < energy.hi < F(".225")
assert F(".72")+log_bounds(Y[2]/49).hi+log_bounds(49).hi/10 < F("-.02")
print("Unit flip weights W(1)^6 W(2), tilt energy",float(energy.hi))

# Fold a full triple pool before thresholding. The three board correlations
# are identical by reflection symmetry and by evenness.
def correlation(shift):
    row = sum(W[i]*W[(i+shift)%7] for i in Q)/moment(W,2)
    board = sum(U[7*x+y]*U[7*((x+2*shift)%7)+(y+2*shift)%7]
                for x,y in product(Q,repeat=2))/moment(U,2)
    return row*board*board*board


ratio = sum(correlation(i) for i in Q)
assert F("1.06348") < ratio.lo <= ratio.hi < F("1.06349")
one_pool = F(".72")+log_bounds(Y[2]/49).hi+log_bounds(49).hi/10+log_bounds(ratio).hi/3
assert one_pool < F("-.003")
# Opposite split. Only one triple pool left outside the fold.
assert F(".04")+log_bounds(49).hi/100+log_bounds(moment(L,2)/sum(L)).hi/3 < F("-.009")
print("One folded pool collision factor", float(ratio.hi), "mean exponent", float(one_pool))

assert F(".005")+max(volume.hi-10*budget,delta*log_bounds(F(".73")).hi) < F("-.009")
assert log_bounds(49).hi/500 < F(".009")
