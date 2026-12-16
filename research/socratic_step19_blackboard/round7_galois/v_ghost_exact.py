"""Gamma-seat: standalone EXACT verification of the Galois-orbit ghost on C_7 x C_7.
Shares no code with g1/g2/g3 (pure sympy + mpmath; no LP, no numpy).

Ghost (closed form, q = 1/(2 cos(pi/7)), theta = 7/(1+2q)):
    p(0,0) = theta^2
    p = (2q-1)      theta^2  on A = {(0,+-3),(+-3,0)}
    p = (q^2-q+1/2) theta^2  on B = {(+-1,+-3),(+-3,+-1)}
    p = (q-1/2)     theta^2  on C = {(+-2,+-3),(+-3,+-2)}
    p = q^2(1-q)    theta^2  on D = {(+-3,+-3)}
    p = 0 elsewhere.
Claims checked:
  (1) f = inverse Fourier transform of p satisfies f(0)=1, f = 0 on the 8 strong-product edge
      differences, f >= 0 everywhere; p >= 0; sum f = theta^2 = theta(C_7)^2.
  (2) every one of the 8 lines (Galois orbits) carries a triple (p(t xi)/p(0))_{t=1,2,3} that is
      the power spectrum of a single STRICTLY POSITIVE real function on Z_7 (explicit witness).
  (3) control: the product ghost f_1 (x) f_1 fails exactly on the 2 coordinate lines.
"""
import itertools
import sympy as sp
import mpmath as mp

mp.mp.dps = 60
x = sp.symbols("x")
mpoly = sp.Poly(8 * x**3 + 4 * x**2 - 4 * x - 1, x, domain="QQ")  # minimal poly of cos(2pi/7)
c1_num = mp.cos(2 * mp.pi / 7)


class K:
    """Element of Q(cos 2pi/7) as a polynomial in c1 reduced mod the minimal polynomial."""
    def __init__(self, p):
        self.p = sp.Poly(p, x, domain="QQ").rem(mpoly)
    def __add__(s, o): return K(s.p + K.c(o).p)
    __radd__ = __add__
    def __sub__(s, o): return K(s.p - K.c(o).p)
    def __rsub__(s, o): return K(K.c(o).p - s.p)
    def __mul__(s, o): return K(s.p * K.c(o).p)
    __rmul__ = __mul__
    def __neg__(s): return K(-s.p)
    def inv(s):
        return K(sp.invert(s.p.as_expr(), mpoly.as_expr(), x))
    def __truediv__(s, o): return s * K.c(o).inv()
    def __rtruediv__(s, o): return K.c(o) * s.inv()
    def iszero(s): return s.p.is_zero
    def num(s): return mp.mpf(sum(mp.mpf(sp.Rational(cf).p) / sp.Rational(cf).q * c1_num**k
                                for (k,), cf in s.p.terms()))
    @staticmethod
    def c(o): return o if isinstance(o, K) else K(sp.Rational(o) + 0 * x)


c1 = K(x)
cosk = {0: K(1), 1: c1, 2: 2 * c1 * c1 - 1, 3: 4 * c1 * c1 * c1 - 3 * c1}
def cos2pi(k):  # cos(2 pi k / 7) exactly
    k %= 7
    return cosk[min(k, 7 - k)]

cpi7 = -cosk[3]                    # cos(pi/7) = -cos(6pi/7)
q = 1 / (2 * cpi7)
theta = 7 / (1 + 2 * q)
assert abs(theta.num() - 7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))) < mp.mpf(10) ** -50
T2 = theta * theta
half = K(sp.Rational(1, 2))
vals = {"A": (2 * q - 1), "B": (q * q - q + half), "C": (q - half), "D": q * q * (1 - q)}

def cls(xi):
    a, b = (min(v % 7, 7 - v % 7) for v in xi)
    s = tuple(sorted((a, b)))
    return {(0, 3): "A", (1, 3): "B", (2, 3): "C", (3, 3): "D"}.get(s)

Z = list(itertools.product(range(7), repeat=2))
p = {}
for xi in Z:
    if xi == (0, 0):
        p[xi] = T2
    else:
        c = cls(xi)
        p[xi] = vals[c] * T2 if c else K(0)
for k, v in vals.items():
    assert v.num() > 0, k
# (1) Delsarte / Schrijver
f = {}
for d in Z:
    s = K(0)
    for xi in Z:
        if not p[xi].iszero():
            s = s + p[xi] * cos2pi(d[0] * xi[0] + d[1] * xi[1])
    f[d] = s / 49
assert (f[(0, 0)] - 1).iszero(), "f(0) != 1"
edges = [d for d in Z if d != (0, 0) and all(v in (0, 1, 6) for v in d)]
for d in edges:
    assert f[d].iszero(), f"f{d} != 0"
offe = [d for d in Z if d not in edges and d != (0, 0)]
exact_zero = [d for d in offe if f[d].iszero()]
fmin = min(f[d].num() for d in offe if d not in exact_zero)
total = K(0)
for d in Z:
    total = total + f[d]
assert (total - T2).iszero()
print(f"(1) f(0)=1 exact; f=0 on all {len(edges)} edge differences exact; "
      f"f exactly 0 at {len(exact_zero)} non-edge differences {exact_zero}; min of the rest = {mp.nstr(fmin, 12)} > 0; sum f = theta^2 exact = {mp.nstr(T2.num(), 15)}")
assert fmin > 0
# (2) lines
lines = sorted({tuple((pow(next(v for v in xi if v), -1, 7) * u) % 7 for u in xi)
                for xi in Z if xi != (0, 0)})
q2 = q * q
xs = range(7)
for xi in lines:
    P = [p[tuple((t * u) % 7 for u in xi)] / T2 for t in (1, 2, 3)]
    nz = [t for t in range(3) if not P[t].iszero()]
    Pn = [P[t].num() for t in range(3)]
    if len(nz) == 0:
        wmin = mp.mpf(1)
        how = "uniform"
    elif len(nz) == 1:
        t = nz[0] + 1
        assert (q2 - P[nz[0]]).num() > 0            # single harmonic below q^2
        a = 2 * mp.sqrt(Pn[nz[0]])
        wmin = min(1 + a * mp.cos(2 * mp.pi * t * xx / 7) for xx in xs)
        how = f"1 + {mp.nstr(a,6)} cos(2pi*{t}x/7)"
    else:
        # two harmonics: search phases on a fine grid, then certify the witness at 60 digits
        (t1, t2) = [z + 1 for z in nz]
        a1, a2 = 2 * mp.sqrt(Pn[nz[0]]), 2 * mp.sqrt(Pn[nz[1]])
        best = (-1, 0, 0)
        for i in range(360):
            for j in range(360):
                al, be = 2 * mp.pi * i / 360, 2 * mp.pi * j / 360
                w = min(1 + a1 * mp.cos(2 * mp.pi * t1 * xx / 7 + al)
                        + a2 * mp.cos(2 * mp.pi * t2 * xx / 7 + be) for xx in xs)
                if w > best[0]:
                    best = (w, i, j)
            if best[0] > mp.mpf("0.2"):
                break
        wmin = best[0]
        how = f"two harmonics t={t1},{t2}, phases 2pi*({best[1]},{best[2]})/360"
    assert wmin > 0
    print(f"(2) line {xi}: P = {[mp.nstr(v, 9) for v in Pn]}  witness {how}, min = {mp.nstr(wmin, 6)} > 0")
# (3) control: product ghost
f1hat = {0: theta, 3: (7 - theta) / 2}
def pprod(xi):
    r = K(1)
    for u in xi:
        uu = min(u % 7, 7 - u % 7)
        if uu not in f1hat:
            return K(0)
        r = r * f1hat[uu]
    return r
bad = []
for xi in lines:
    P = [pprod(tuple((t * u) % 7 for u in xi)) / T2 for t in (1, 2, 3)]
    nz = [t for t in range(3) if not P[t].iszero()]
    if len(nz) == 1 and (P[nz[0]] - q2).num() > 0:
        bad.append(xi)
    assert len(nz) <= 1
print(f"(3) product ghost f1 x f1: lines violating R_7 = {bad} (single-harmonic ratio q = "
      f"{mp.nstr(q.num(), 12)} > q^2); exact identity f1hat(3)/theta = q: "
      f"{((7 - theta) / 2 / theta - q).iszero()}")
print("ALL CHECKS PASSED")
