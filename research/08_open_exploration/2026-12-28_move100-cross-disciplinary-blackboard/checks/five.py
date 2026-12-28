"""Rational certificates for PINNING, SPLITS, CEILING, ROLES and the adapted block tests. Run with assertions."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, prod, floor

if not __debug__:
    raise RuntimeError("Run with assertions")


def cubic(x):
    return x**3-2*x*x-x+1


lo, hi = Q(".55495813208"), Q(".55495813210")
assert cubic(lo) > 0 > cubic(hi)
T0, T1 = 7/(1+2*hi), 7/(1+2*lo)


def entries(u):
    return ((1+4*u)/5, (u+2)/5, 2*u/5, Q(0))


def series(y):
    assert 1 <= y <= 2
    x = (y-1)/(y+1)
    a = sum(2*x**i/i for i in range(1, 27, 2))
    return a, a+2*x**27/(27*(1-x*x))


def log_lower(y):
    k = 0
    while y < 1:
        k -= 1
        y *= 2
    while y > 2:
        k += 1
        y /= 2
    return series(y)[0]+k*series(Q(2))[k < 0]


p = [912, 5775, 3313]
entropy = sum(Q(a, 10000)*log_lower(Q(10000, a)) for a in p)
assert entropy+log_lower(Q(13, 28)) > Q(".142")*series(Q(2))[1]
assert Q(".142")**2 > Q(".02")
assert 4*log_lower(T0/7)+log_lower(1/Q(".00891524")) > Q("1.7334")


def dist(i, j):
    return min((i-j) % 7, (j-i) % 7)


def overlap(letters):
    def weight(x):
        return p[x+1] if -1 <= x <= 1 else 0

    return Q(sum(prod(weight(sign*((x-z+3) % 7-3)) for x in letters)
                 for sign in (-1, 1) for z in range(7)), 2*10000**5)


def triples(n):
    for a in range(n+1):
        for b in range(n+1-a):
            yield a, b, n-a-b


coeff = {}
for i, j, k in triples(5):
    letters = [-1]*i+[0]*j+[1]*k
    W = prod(entries(lo)[dist(x, y)] for x, y in combinations(letters, 2))
    coeff[i, j, k] = comb(5, i)*comb(5-i, j)*floor(10**6*log_lower(W/overlap(letters)))


def add(*terms):
    out = {}
    for term in terms:
        for e, value in term.items():
            out[e] = out.get(e, 0)+value
    return out


def scale(f, a):
    return {e: a*v for e, v in f.items()}


def mul(f, g):
    out = {}
    for (i, j, k), a in f.items():
        for (l, m, n), b in g.items():
            key = i+l, j+m, k+n
            out[key] = out.get(key, 0)+a*b
    return out


def powers(f):
    table = [{(0, 0, 0): 1}]
    for _ in range(5):
        table.append(mul(table[-1], f))
    return table


def orientation(q):
    P = [scale(x, a) for x, a in zip(q, p)]
    A, B, C = map(powers, P)
    return (add(*(scale(mul(mul(A[i], B[j]), C[k]), v)
                  for (i, j, k), v in coeff.items())), powers(add(*P))[4])


cells = 0
for a, c, step in product(range(5), range(5), (-1, 1)):
    vertices = [(i, 4-i-k, k) for i, k in ((a, c), (a+step, c), (a, c+step))]
    if min(map(min, vertices)) < 0:
        continue
    cells += 1
    q = [dict(zip(triples(1), row)) for row in zip(*vertices)]
    F, s4 = orientation(q)
    G, t4 = orientation(q[::-1])
    linear = add(scale(add(q[0], q[2]), 370950), scale(q[1], 991500))
    test = add(mul(F, t4), mul(G, s4), scale(mul(linear, mul(s4, t4)), 20000))
    assert len(test) == 55 and min(test.values()) > 0
assert cells == 16
print("Pinned five-word lower > .00891524 at T, 880 coefficients positive")


def hist(sizes):
    out = {}
    for tail in product(range(-2, 3), repeat=len(sizes)-1):
        points = (0,)+tail
        d = [0]*4
        for i, j in combinations(range(len(sizes)), 2):
            d[dist(points[i], points[j])] += sizes[i]*sizes[j]
        if not d[3]:
            key = d[1], d[2]
            out[key] = out.get(key, 0)+1
    return out


def tilted(h, rank, R, u, z, derivative=False):
    b, c, t, _ = entries(u)
    return (R/7)**(rank-1)*sum(v*b**(10-i-j)*c**i*(t*z)**j*(j if derivative else 1)
                                for (i, j), v in h.items())


b0, c0, t0, _ = entries(lo)
b1, c1, t1, _ = entries(hi)
B0, B1 = b0**10, b1**10
h = hist((1,)*5)
z0, z1 = Q("1.44778387"), Q("1.44778388")
assert tilted(h, 5, T1, hi, z0) < B0 < B1 < tilted(h, 5, T0, lo, z1)
assert Q(".0089423476") < tilted(h, 5, T0, lo, 1)
assert tilted(h, 5, T1, hi, 1) < Q(".0089423477")
assert tilted(h, 5, Q(13, 4), lo, Q("1.55")) > B1
for sizes in [(4, 1), (3, 2), (3, 1, 1), (2, 2, 1), (2, 1, 1, 1)]:
    assert tilted(hist(sizes), len(sizes), T1, hi, Q("1.55")) < Q(".928")*B0
assert Q(".116830814") < tilted(h, 5, T0, lo, z0, True)/(10*B1)
assert tilted(h, 5, T1, hi, z1, True)/(10*B0) < Q(".116830818")
assert Q(".011818501")**10*z1 < B0**10 < B1**10 < Q(".011818502")**10*z0
print("Typical feedback root in (.011818501,.011818502) at T")

assert b1**3*t1 < c0**4
print("Negative anchored moment determinant OK")

# Dual to the iid mixture approximation. A common shift protects rounding.
scores = dict(zip([(0, 0), (4, 0), (6, 0), (0, 4), (0, 6), (4, 3), (4, 4),
                   (6, 2), (6, 1)],
                  [56779, -1259, 6978, -224952, 528449, -38162, 272649, -13265, -67037]))
assert scores.keys() == h.keys()


def certify(vertices):
    forms = [powers(dict(zip(triples(1), row))) for row in zip(*vertices)]
    A, B, C = forms
    poly = add(*(scale(mul(mul(A[i], B[j]), C[k]),
                       comb(5, i)*comb(5-i, j)*(scores[(i+k)*j, i*k]+1))
                 for i, j, k in triples(5)))
    if min(poly.values()) >= 0:
        return 1
    a, b, c = vertices
    ab, ac, bc = (tuple(x+y for x, y in zip(v, w)) for v, w in combinations(vertices, 2))
    # Positive rescaling of any ray leaves its cone unchanged.
    double = lambda v: tuple(2*x for x in v)
    return sum(certify(t) for t in [(double(a), ab, ac), (ab, double(b), bc),
                                    (ac, bc, double(c)), (ab, ac, bc)])


leaves = certify(list(triples(1)))


def exp_upper(x):
    assert abs(x) < 1
    term = total = Q(1)
    for i in range(1, 13):
        term *= x/i
        total += term
    return total+3*abs(term*x)/13


moment = sum(v*b1**(10-i-j)*c1**i*t1**j*exp_upper(Q(scores[i, j]+1, 10**6))
             for (i, j), v in h.items())
normalizer = tilted(h, 5, Q(7), lo, 1)
assert moment*exp_upper(Q(".00162")) < normalizer
assert moment*(T1/7)**4 < Q(".008928")
print("KL loss > .00162 nats per site,", leaves, "triangles")

# Nonidentical role channels. Base-20 digits give counts out of 20.
templates = [
    "L R R R R", "L M R R R", "L M M R R",
    "1i1 1i1 686 686 686",
    "1c7 1d6 1c7 2b7 3a7",
    "1d6 2a8 1d6 398 1d6",
    "1d6 1d6 1e5 2b7 3a7",
    "1i1 4c4 5b4 5b4 5b4",
    "587 1c7 1d6 1d6 1d6",
]


def vector(label):
    if label in ("L", "M", "R"):
        return tuple(Q(998 if v == label else 1, 1000) for v in "LMR")
    return tuple(Q(int(c, 20), 20) for c in label)


def column(row):
    ps = [vector(label) for label in row.split()]
    assert len(ps) == 5 and all(sum(p) == 1 and min(p) > 0 for p in ps)
    mass = dict.fromkeys(h, Q(0))
    for a in product(range(3), repeat=5):
        i, j, k = (a.count(v) for v in range(3))
        mass[(i+k)*j, i*k] += prod(p[x] for p, x in zip(ps, a))
    return list(mass.values()), sum(x*log_lower(1/x) for p in ps for x in p)/5


def inverse(rows):
    n = len(rows)
    a = [list(r)+[Q(i == j) for j in range(n)] for i, r in enumerate(rows)]
    for i in range(n):
        j = next(j for j in range(i, n) if a[j][i])
        a[i], a[j] = a[j], a[i]
        a[i] = [x/a[i][i] for x in a[i]]
        for k in range(n):
            if k != i:
                a[k] = [x-a[k][i]*y for x, y in zip(a[k], a[i])]
    return [r[n:] for r in a]


cols, entropies = zip(*(column(row) for row in templates))
inv = inverse(list(zip(*cols)))
target_lo = [v*b0**(10-i-j)*c0**i*t0**j for (i, j), v in h.items()]
target_hi = [v*b1**(10-i-j)*c1**i*t1**j for (i, j), v in h.items()]
weights_lo = [sum(x*(l if x > 0 else r) for x, l, r in zip(row, target_lo, target_hi))
              / sum(target_hi) for row in inv]
assert min(weights_lo) > Q(".0038")
assert sum(x*y for x, y in zip(weights_lo, entropies)) > Q(".838")
assert sum(j*v for (i, j), v in zip(h, target_lo)) > Q(".56")*sum(target_hi)
print("Positive role decomposition, mean entropy > .838, pair probability > .056")

# PINNING divergence threshold, upper bound on log of the anchored partition sum.
anchored_hi = sum(target_hi)
assert Q("1.7334")-log_lower(1/anchored_hi) < 4*Q(".000759")
assert Q(".98")*Q(".838")+log_lower(Q(13, 28)) > 0
print("Frame divergence threshold < .000759 and revealed channel information slack OK")

# Adapted blocks and controls.
assert entropy > Q(".90") and Q(".90")+log_lower(Q(1, 5))/2 > 0
assert -log_lower(Q(1, 7))/4000 < Q(".000759")
assert log_lower(B0*49/sum(target_hi)) > Q("1.22")
assert all(any(dist(a, b) >= 2 for a, b in zip((0, 0), (x, 2*x))) for x in range(1, 7))
orbits = list(h)
psi_hi = sum(v*Q(".35")**j for (i, j), v in zip(orbits, target_hi))/sum(target_lo)
assert Q(".1")*log_lower(Q(".35"))+log_lower(1/psi_hi) > 5*Q(".037")


def cos_poly(x):
    return 8*x**3+4*x**2-4*x-1


cl = list(map(Q, ["1", ".62348980", "-.22252094", "-.90096887"]))
ch = list(map(Q, ["1", ".62348981", "-.22252093", "-.90096886"]))
assert all(cos_poly(l)*cos_poly(r) < 0 for l, r in zip(cl[1:], ch[1:]))
one_hi, two_hi = [sum(key[a]*v for key, v in zip(orbits, target_hi))/(10*sum(target_lo))
                  for a in (0, 1)]
for j in (1, 2, 3):
    assert 1-one_hi*(1-cl[j])-two_hi*(1-cl[dist(0, 2*j)]) > Q(".055")
print("Pentagon and heptagon controls, adapted gains, pair Hessian and .037 margin OK")

# Rewarding every two. PSD at zero is exact by the P factorization.
for j in (1, 2):
    assert b0+2*c1*min(0, cl[j])+2*t1*exp_upper(Q(".04"))*cl[dist(0, 2*j)] > 0
assert sum(j*v for (i, j), v in zip(orbits, target_lo)) > Q(".599")*sum(target_hi)
assert Q(".599")*Q(".04") > Q(".102")*Q(".18")


def minorant(row, reward, gain, end):
    # Translation, reflection and word permutation give the same nine orbits.
    ps = [Q(i, 10000) for i in row]
    assert sum(ps) == 1
    mass = dict.fromkeys(orbits, Q(0))
    for a in product(range(3), repeat=5):
        i, j, k = (a.count(v) for v in range(3))
        mass[(i+k)*j, i*k] += prod(ps[x] for x in a)
    assert all(log_lower(v/(sum(target_hi)*mass[i, j]))+j*reward > gain
               for (i, j), v in zip(orbits, target_lo))
    assert gain > Q(".102")*end


minorant([1127, 5673, 3200], Q(".18"), Q(".075"), Q(".6"))
minorant([2800, 4400, 2800], Q(".6"), Q(".45"), Q(3))
# Affine lower bound at the endpoints s=T/7 and 1.
for left, right in [(T0/7, T1/7), (Q(1), Q(1))]:
    r1_hi = c1*(1-left)/lo
    r2_lo = 1-b1*right-r1_hi
    assert 6*r2_lo > Q("1.26")
    assert (log_lower(7*B0/(sum(target_hi)*T1*b1))
            +5*r1_hi*log_lower(c0/b1)
            +r2_lo*(5*log_lower(t0/b1)+18) > Q(".62"))
assert -5*log_lower(T0/7) < 4
print("All nonnegative rewards covered, stationary coupling and two minorants OK")

# Single-role observation with an independent .02 reveal.
def spectrum_upper(label, j):
    v = vector(label)
    a, b, c = v
    return (a*a+b*b+c*c+2*b*(a+c)*ch[j]+2*a*c*ch[dist(0, 2*j)])


weights_hi = [sum(x*(r if x > 0 else l) for x, l, r in zip(row, target_lo, target_hi))
              / sum(target_lo) for row in inv]
for j in (1, 2, 3):
    avg = sum(w*sum(spectrum_upper(label, j) for label in row.split())/5
              for row, w in zip(templates, weights_hi))
    mu = Q(".02")+Q(".98")*avg
    lam = (1+2*(lo if j == 1 else hi)*cl[j])/(1+2*hi)
    assert mu < (lam if j != 3 else -Q(".153")*ch[3])
assert Q(".153")**35 < Q(".35")**35*Q(".65")**65
print("Role channel singular values and high-frequency mask tail OK")

# The sixth template suffices to infer opposite endpoints without auxiliary letters.
vs = [vector(v) for v in templates[5].split()]
a, b, c = vs[0], vs[1], vs[3]
assert (a[0]-c[0])*(b[1]-c[1]) != (b[0]-c[0])*(a[1]-c[1])
assert weights_lo[5] > Q(".35")
opp = sum(a[0]*b[2]+a[2]*b[0] for a, b in combinations(vs, 2))/10
assert opp == Q(".0535") and Q(".35")*opp > Q(".018")
print("Unaugmented test, sixth template rank three and separation margin OK")

for row in templates:
    vs = [vector(v) for v in row.split()]
    assert sum(a[0]*b[2]+a[2]*b[0] for a, b in combinations(vs, 2))/10 > Q(".04")

# Third harmonic in the label payment test. B is the average within a template.
one_lo, two_lo = [sum(key[a]*v for key, v in zip(orbits, target_lo))/(10*sum(target_hi))
                  for a in (0, 1)]
kappa_hi = 1-one_lo*(1-ch[3])-two_lo*(1-ch[1])
mu_lo = sum(w*sum(spectrum_upper(label, 3) for label in row.split())/5
            for row, w in zip(templates, weights_lo))-Q("0.00000002")
kappa_lo = 1-one_hi*(1-cl[3])-two_hi*(1-cl[1])
assert Q(".05537") < kappa_lo < kappa_hi < Q(".05539")
assert mu_lo > Q(".1196")
coarse_lo = (4*kappa_lo+mu_lo)/5
assert coarse_lo > Q(".0682")
for k, mu_v in [(3, mu_lo), (8, coarse_lo)]:
    assert 5*kappa_hi**k < mu_v**k
print("Label obstruction at widths 3 (role) and 8 (coarse) OK")
