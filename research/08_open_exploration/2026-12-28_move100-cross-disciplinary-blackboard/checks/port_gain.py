"""Pair-balanced ternary corrections. Verify a uniform gain at actual ports 3–5.

Run with python3 -B -W error checks/port_gain.py from the campaign directory.
All exclusions and inequalities use rational intervals or Python integers.
"""
from itertools import combinations, product
from math import isqrt
from root_law import b, d
from latent import C, F, J, T, interval, kind, letters, mass, p, pairs, types, words, rounded

if not __debug__:
    raise RuntimeError("Assertions required")

# Use Z(t)=p^3(t)Y(t) on each unordered ternary triple. Each row of the
# constraint matrix is a plain sum over completions of the fixed pair.
A = [[int(any(kind(h+(i,)) == j for i in letters)) for j in range(10)]
     for h in pairs]
assert all(sum(row) == 3 for row in A)


def inverse(cols):
    """Exact Gauss-Jordan. Singular coordinate charts are skipped."""
    rows = [[F(row[j]) for j in cols]+[F(i == k) for k in range(6)]
            for i,row in enumerate(A)]
    for i in range(6):
        j = next((j for j in range(i,6) if rows[j][i]),None)
        if j is None:
            return None
        rows[i],rows[j] = rows[j],rows[i]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(6):
            if i != j and rows[j][i]:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    return [r[6:] for r in rows]


# Rank six, so every vertex has four independent active box constraints.
# Even in a degenerate case there exists a chart with a nonsingular minor.
def vertices(a):
    bounds = [rounded(2*mass(h)*J[a][i]) for i,h in enumerate(types)]
    rhs = [rounded(mass(h)*(b[a]-d[a])/T) for h in pairs]
    result = set()
    for free in combinations(range(10),6):
        inv = inverse(free)
        if inv is None:
            continue
        fixed = [i for i in range(10) if i not in free]
        for bits in product((0,1),repeat=4):
            z = [interval(0)]*10
            for i,on in zip(fixed,bits):
                if on:
                    z[i] = bounds[i]
            r = [v-sum(z[i] for i in fixed if row[i]) for v,row in zip(rhs,A)]
            for i,row in zip(free,inv):
                z[i] = sum(x*y for x,y in zip(row,r) if x)
                # Reject only if the intervals prove infeasibility. Keep all
                # ambiguous boundary points, which can only weaken the minimum.
                if z[i].hi < 0 or z[i].lo > bounds[i].hi:
                    break
            else:
                # Merge repeated candidate boxes after outward rounding.
                n = 10**26
                result.add(tuple(type(x)(F(x.lo*n//1,n),F(-((-x.hi*n)//1),n))
                                 for x in z))
    assert result
    return sorted(result)


def sine(j):
    """Enclose sin(2*pi*j/7) by squaring the known cosine interval."""
    if j == 0:
        return interval(0)
    x = 1-C[j]*C[j]
    n = 10**30
    z = type(x)(F(isqrt(x.lo*n*n//1),n),F(1+isqrt(x.hi*n*n//1),n))
    return z if j <= 3 else -z


sin = list(map(sine,range(7)))


def coefficients(shared,c,trig):
    # Q_c(i)=T E[f(I,v) cos(4*pi*v/7) omega^(c(2i+4j)) | I_1=i].
    # Coefficients are affine in the 20 Z coordinates; the negative fibers
    # use simultaneous reflection. Only Q(0) and Q(1) are needed by symmetry.
    coeff = [interval(0)]*21
    for h in words:
        if h[0] != shared:
            continue
        for private in words:
            v = (2*sum(h)+4*sum(private))%7
            w = T*mass(private)*C[2*v%7]*trig[c*(2*shared+4*private[0])%7]/p(shared)
            coeff[0] += w*mass(h)
            if v in (2,3,4,5):
                a = min(v,7-v)
                i = kind(h if v == a else tuple(-j for j in h))
                coeff[1+10*(a-2)+i] -= w/J[v][kind(h)]
    return list(map(rounded,coeff))


def messages(c,left,right):
    cols = [coefficients(0,c,C),coefficients(1,c,C),coefficients(1,c,sin)]
    def apply(row,z):
        return sum(x*y for x,y in zip(row,z))
    first = [[row[0]+apply(row[1:11],z) for row in cols] for z in left]
    second = [[apply(row[11:],z) for row in cols] for z in right]
    # Weight the first side of the dot product to avoid square roots.
    weights = (p(0),2*p(1),2*p(1)) if c == 1 else (interval(1),)*3
    def integer(x):
        low = int(x.lo*scale//1)
        assert x.hi*scale <= low+2 and -2 <= x.lo <= x.hi <= 2
        return low
    return {tuple(integer((x+y)*w) for x,y,w in zip(m,n,weights))
            for m,n in product(first,second)}


V2,V3 = vertices(2),vertices(3)
print("Candidate vertex counts including boundary ties",len(V2),len(V3))
scale = 10**10
q1,q2,q3 = [messages(c,V2,V3) for c in (1,2,3)]

# h3=h1-3h2, h4=-3h1+h2, h5=h1+3h2. At multiplier ±1
# these use Q1,Q3, and at ±2 they use Q2,Q1. Negations of
# frequencies or of the shared index change only the imaginary sign.
# Minimize over both signs, and over independent choices at the two ends.
# Each complex message coordinate is within 2/scale and bounded by 2,
# so each real three-term dot product is within 25/scale. Bilinearity
# puts the minimum at vertices in both polytopes.
for j,other in [(2,q2),(3,q3)]:
    low = min(a*x+b*y-abs(c*z) for a,b,c in q1 for x,y,z in other)
    certified = F(low,scale**2)-F(25,scale)
    print("Q1,Q"+str(j),"lower bound in millionths",certified*10**6//1)
    assert certified > F(".001")
