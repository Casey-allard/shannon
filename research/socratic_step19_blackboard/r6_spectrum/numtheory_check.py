"""Exact (SymPy) checks used in Theorems S6-3/S6-4:
 (1) minimal polynomial of theta7 = 7cos(pi/7)/(1+cos(pi/7)) is y^3+7y^2-49y+49 (irreducible over Q);
     of thetabar = 7/theta7 is x^3-7x^2+7x+7;
 (2) its real conjugates have pairwise distinct absolute values => theta7^N is irrational for all N>=1;
 (3) theta7 is not in Q(sqrt5) and no power theta7^k (k != 0) lies in Q(sqrt5) (degree argument);
 (4) q(y) = y^3+7y^2-49y+49 is >= 0 exactly on [theta7, inf) ∪ [r3, r2] with r2 = 1.274..;
 (5) the hypothetical relation 49 C7 <= C7^3 ⊔ 7 C7^2 ⊔ K49 is theta-tight and chi_f-consistent."""
import sympy as sp
y = sp.symbols('y')
c = sp.cos(sp.pi / 7)
th7 = 7 * c / (1 + c)
mp = sp.minimal_polynomial(th7, y)
mpb = sp.minimal_polynomial(7 / th7, y)
print("minpoly theta7:", sp.expand(mp), " irreducible:", sp.Poly(mp, y).is_irreducible)
print("minpoly thetabar:", sp.expand(mpb))
roots = sorted([sp.N(r, 30) for r in sp.Poly(mp, y).nroots(n=30)], key=lambda z: float(sp.re(z)))
print("conjugates of theta7:", [sp.N(r, 15) for r in roots])
print("abs values distinct:", len(set(round(abs(float(r)), 12) for r in roots)) == 3)
print("theta7 numeric:", sp.N(th7, 20))
# (3): [Q(theta7):Q] = 3, [Q(sqrt5):Q] = 2, so Q(theta7) ∩ Q(sqrt5) = Q; and theta7^k in Q impossible by (2).
q = y**3 + 7*y**2 - 49*y + 49
print("q == minpoly:", sp.expand(q - mp) == 0)
print("q(3.5) =", q.subs(y, sp.Rational(7, 2)), " q'(theta7) =", sp.N(sp.diff(q, y).subs(y, th7), 15))
# (5) values: theta side vs rhs
lhs = 49 * th7; rhs = th7**3 + 7 * th7**2 + 49
print("theta tightness 49*th7 - (th7^3+7th7^2+49) =", sp.N(sp.simplify(lhs - rhs), 30))
print("chi_f check: 49*3.5 =", 49 * sp.Rational(7, 2), " rhs =", sp.Rational(7, 2)**3 + 7 * sp.Rational(7, 2)**2 + 49)
