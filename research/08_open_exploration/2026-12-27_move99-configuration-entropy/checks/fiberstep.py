"""Rational enclosures for the one-coordinate comparison and contact profiles."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")


def positive(matrix):
    """Symmetric elimination by positive scalar pivots."""
    while matrix:
        assert matrix[0][0] > 0
        matrix = [[x-row[0]*b/matrix[0][0] for x, b in zip(
            row[1:], matrix[0][1:], strict=True)] for row in matrix[1:]]


def cubic(q):
    return 8*q**3-4*q**2-4*q+1


ql, qh = F("0.9009688679"), F("0.9009688680")
assert cubic(ql) < 0 < cubic(qh)
ul, uh = 1/(2*qh), 1/(2*ql)
wl, wh = 1+2*ul, 1+2*uh
dl, dh = 4*ql-2, 4*qh-2
el, eh = 2-2*qh, 2-2*ql
tl, th = ul*ul/wh, uh*uh/wl
cl, ch = 2*ul/wh, 2*uh/wl
al, ah = (1+2*ul*ul)/wh, (1+2*uh*uh)/wl
assert th < F(".2269") < ul/(3-ul)
assert 2*(4*qh**2-2)*uh**2 < 1  # Fourier reflection

for low, high, r, x, y in [
        (tl, th, F(".977"), F(".643"), F(".409")),
        (F(".2269"), F(".2269"), F(".965"), F(".692"), F(".328"))]:
    R = [[r if i == j else (x if min(i, j) % 2 == 0 else y)
          if abs(i-j) == 1 else F(0) for i in range(6)] for j in range(6)]
    positive(R)
    lower = [1-dh*high, ul-eh*high, low, F(0)]
    upper = [1-dl*low, uh-el*low, high, F(0)]
    # Bound the discrepancy by the maximum absolute row sum.
    error = (upper[0]-lower[0])+2*sum(b-a for a, b in zip(
        lower[1:], upper[1:], strict=True))
    positive([[R[i][j]-upper[min(abs(i-j), 7-abs(i-j))]-(i == j)*error
               for i in range(6)] for j in range(6)])
    assert r < F(".99")**2 and upper[0] < 1
    # Constant mode is equal, bottom mode is killed by Q.
    for b, B in [(4*ql**2-2, 4*qh**2-2),
                 (ul-1, uh-1)]:
        pmax = 1+max(u*v for u, v in product([ul, uh], [b, B]))
        assert wl*(2+b)/4 > pmax*(1-low*(2-B)/uh)
print("PASS: both six-letter PSD certificates and full-alphabet edge comparisons")


def half_log(z):
    y = (z-1)/(z+1)
    assert 0 <= y < 1
    return sum(y**i/i for i in range(1, 62, 2))


def log_lower(z):
    return 2*half_log(z)


def log_upper(z):
    y = (z-1)/(z+1)
    return log_lower(z)+2*y**63/(63*(1-y*y))


small = cl*(2-1/ql)/wh
large = 4*ch/wl-small
tol = F(".0001")
assert F(".221") < small-tol < large+tol < F(".776")
assert 2*ch/wl < F(".5")
# The inequalities are affine along the profile. Test both endpoints
# of a containing interval, allowing the full absolute slope error.
for i in (small-tol, large+tol, F(".5")):
    j_min = dl*tl-th*(dh-el*al/ch)*i-tol
    j_max = dh*th-tl*(dl-eh*ah/cl)*i+tol
    assert F(".085") < j_min < j_max < F(".192")
    assert i+j_min > F(".413")
    if i == F(".5"):
        assert j_min > F(".138")
    assert ah > th
    value = ((1-i-j_min)*log_lower(1/ah)+i*log_lower(1/ch)
             +j_min*log_lower(1/th))
    assert value > log_upper(F("1.949"))
print("PASS: simultaneous profiles, one designated block and 1.949 threshold")

p_lo, p_hi = 2*cl/wh, 2*ch/wl
b_hi = ch/(wl*ql)
tau2_hi = 1/(ql*ql)-1
h_hi = th*(dh-el*al/ch)
assert (p_lo-b_hi/ql)/2 > F(".095")
assert b_hi*b_hi*tau2_hi < F(".134")**2
gap = dl*tl-h_hi*p_hi-2*F(".026")
assert gap > 0 and gap**2 > b_hi**2*(h_hi**2+tau2_hi/4)
print("PASS: two directed counts per gap, signed imbalance threshold")

# G12, on ordered prefix fibers.
slices = [[0, 2], [4], [6, 1], [3], [5, 0], [2], [4]]
C = [(i, j) for i, words in enumerate(slices) for j in words]
assert len(C) == 10 and len(set(y for x, y in C)) == 7
gaps = [al, cl, tl, F(0), F(0), tl, cl]
kernel = []
for x, y in C:
    row = []
    for i, j in C:
        assert (x, y) == (i, j) or {2, 3, 4, 5} & {(x-i) % 7, (y-j) % 7}
        row.append(gaps[x-i]*gaps[y-j])
    kernel.append(row)


def rayleigh(v):
    return sum(v[i]*v[j]*kernel[i][j] for i, j in product(
        range(10), repeat=2))/sum(x*x for x in v)


assert rayleigh([1]*10) > F(".9483")
assert F("1.41422")**2 > 2
assert rayleigh([28, 38, 30, 36, 37, 26, 28, 30, 31, 29]) > (
    F(".981")*(ah+F("1.41422")*th))
for low, chi in [(tl, F("2.622")), (F(".2269"), F("2.923"))]:
    eta = 0
    for b, B in [(4*ql**2-2, 4*qh**2-2), (ul-1, uh-1)]:
        pmax = 1+max(u*v for u, v in product([ul, uh], [b, B]))
        eta = max(eta, pmax*(1-low*(2-B)/uh)/(1+b/2))
    assert 2*eta < wl and eta+(wh-2*eta)*chi/7 < 1
print("PASS: G12 witness, stronger vector and two fractional coloring criteria")

# At R=T the translated term is w/7 times sum of powers of Q/w.
def translated(p, w, u1, u2, b1, b2):
    return w*(1+2*((1+u1*b1)/w)**(2*p)+2*((1+u2*b2)/w)**(2*p))/7


assert translated(2, wl, uh, ul, 4*qh**2-2, uh-1)*wh/wl < al**2
assert translated(3, wh, ul, uh, 4*ql**2-2, ul-1)*wl/wh > ah**3
print("PASS: moment crossover between orders two and three")
