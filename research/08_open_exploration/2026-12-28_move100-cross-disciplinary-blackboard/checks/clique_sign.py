"""Exact bounds for CLIQUE_SIGN.md. Run from any directory."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Assertions required")
env = run_path(str(Path(__file__).with_name('cycle_extension.py')))
g, T, co, rows, fifth, auto = (env[n] for n in
                              ('g','theta','cosine','rows','fifth','auto'))
U = F(3318,1000)
L = F(3317,1000)
pad = F(1,10**10)
assert sum(t*t for t in fifth)/7 < F(33,100)**2
assert sum(x**8 for row in rows for x in row)/7/F(548,1000)**7 < F(17,100)
assert F(583,1000)/L < F(18,100)
assert F(18,100)*U*F(704,1000)**2 < F(30,100)
assert F(583,1000)*F(705,1000) < F(42,100)
assert F(375,1000)*F(764,1000) < F(30,100)
assert F(583,1000) < F(764,1000)**2
assert F(54,100)**54 * F(24,100)**46 < F(38,100)**100
assert (7/L**2)**2*F(38,100) < F(395,1000)**2
assert sum(x**4 for x in g)/7+pad < F(704,1000)**2
assert sum(x*x for x in auto)/7+pad < F(223,1000)**2
assert F(223,1000)**2 < F(18,100)
assert F(1342,1000)*F(1005,1000) < F(135,100)

# Tilted measure on two letters from {0,1} x Z/7.
v = [51,38,13,11,10,12,20,38,51,20,12,10,11,13]
I = range(14)
D = range(7)
pairs = list(product(I, repeat=2))
w = sum(x*x for x in v)
Y = [[g[a//7-z]*g[a%7-z] for z in D] for a in I]
star = {(a,b):sum(x*y for x,y in zip(Y[a],Y[b]))/7 for a,b in pairs}
assert min(abs(x) for x in star.values()) > F(2,100)
assert min(star.values()) < 0 < max(star.values())


def power_floor(x):
    # floor(10^12 x^(39/25)) by integer comparison
    val = int(x**39 * 10**300)
    a,b = 0,10**12
    while a+1 < b:
        t = (a+b)//2
        if t**25 <= val:
            a = t
        else:
            b = t
    return F(a,10**12)


lo = {ab:v[ab[0]]*v[ab[1]]*power_floor(abs(x)-pad) for ab,x in star.items()}
hi = {ab:v[ab[0]]*v[ab[1]]*(power_floor(abs(x)+pad)+F(1,10**12))
      for ab,x in star.items()}
lower = sum(lo.values())
upper = sum(hi.values())
assert lower/w > F(706,1000)
assert F(706,1000)**25 > F(135,100)**25*F(313,1000)**14
assert 49/(T-pad)**3 < F(1342,1000)
assert L*F(306,1000) > 1
def coords(a,b):
    return [a//7,a%7,b//7,b%7]


for i,j in product(range(4),repeat=2):
    if i >= j:
        continue
    def digit(a,b):
        t = coords(a,b)
        return (t[i]-t[j])%7
    for d in D:
        mass = sum(hi[a,b] for a,b in pairs if digit(a,b)==d)/lower
        assert mass < (F(54,100) if d==0 else F(24,100))
    for values,target in [(list(map(abs,auto)),F(34,100)),([max(r) for r in rows],F(50,100))]:
        assert sum(hi[a,b]*values[digit(a,b)] for a,b in pairs)/lower + pad < target
    if (i,j)!=(0,2):
        assert sum(lo[a,b] for a,b in pairs if digit(a,b) in (2,3,4,5))/upper > F(5,100)

# Bound geometric means by rounding log2 outward, step 1/1024.
def ceil_log(x):
    # x > 0, round up x to units of 2^-36 first.
    t = int(x*2**36)+1
    return (t**1024).bit_length() - 36*1024


def check_geometric(data,target):
    total = 0
    for ab,x in data.items():
        k = ceil_log(x)
        total += k*(hi[ab]/lower if k>=0 else lo[ab]/upper)
    assert total < -ceil_log(1/target), (float(total/1024),float(target))


check_geometric({ab:abs(x)+pad for ab,x in star.items()},F(313,1000))
check_geometric({ab:1/(abs(x)-pad) for ab,x in star.items()},1/F(306,1000))
print("Tilt, two signs and clique gap certified")

# Each entry of Q^r is affine in beta^r. The complement of
# the two Fourier modes +/-3 is the +1 projection.
beta = (T-5)/2
assert abs(beta)+pad < F(842,1000)
def high_value(a,b,perm):
    x,y,u,vv = [coords(a,b)[k] for k in perm]
    return sum(g[x-i]*g[y-i]*g[u-j]*g[vv-j]*2*co[(3*(i-j))%7]
               for i,j in product(D,repeat=2))/49


diag = star
for perm in [(0,1,2,3),(0,3,2,1),(0,2,1,3)]:
    high = {(a,b):high_value(a,b,perm) for a,b in pairs}
    # Round the affine coefficients before taking powers.
    def rounded(x):
        return F(round(x*10**12),10**12)
    slope = {ab:rounded(high[ab]) for ab in pairs}
    off = {ab:rounded(diag[ab]-high[ab]) for ab in pairs}
    def evaluate(t):
        return {ab: abs(off[ab]+t*slope[ab]) + pad for ab in pairs}
    for r in range(1,40):
        check_geometric(evaluate(rounded(beta**r)), F(305,1000))
    delta = F(842,1000)**40
    l,r = evaluate(-delta),evaluate(delta)
    check_geometric({ab:max(l[ab],r[ab]) for ab in pairs},F(305,1000))
    print("Inverse powers certified for pairing", perm)
