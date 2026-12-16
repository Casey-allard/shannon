
import sympy as sp, itertools, numpy as np
S=[[0,0],[0,1],[0,2],[1,0],[2,3],[5,5],[6,1]]
n=2
zeta=sp.exp(2*sp.pi*sp.I/7)
# represent Q(zeta) via polynomial in zeta reduced by zeta^6+...+1=0 using algebraic field
K=sp.QQ.algebraic_field(sp.exp(2*sp.pi*sp.I/7)) if False else None
# use sympy's cyclotomic field
from sympy.polys.numberfields import to_number_field
theta=sp.Rational(1,7)
# simpler: symbolic zeta with relation z^7=1 and 1+z+...+z^6=0 handled by expand/reduce via sp.rem
z=sp.Symbol('z')
def red(expr):
    expr=sp.expand(expr)
    p=sp.Poly(expr,z)
    # reduce mod z^7-1 then mod cyclotomic
    expr=sp.rem(expr, z**7-1, z)
    expr=sp.rem(expr, z**6+z**5+z**4+z**3+z**2+z+1, z)
    return sp.expand(expr)
# unknowns: c0..c6 polynomials in z of degree<=5? treat as elements of Q[z]/cyclotomic: represent each c_i as linear combo of 1..z^5 -> 42 rational unknowns.
basis=[z**k for k in range(6)]
unk=sp.symbols('c0:7')
# c_i = sum_{k} coef[i][k] z^k -> variables x_{i,k} 42
xs=sp.symbols('x0:42')
def getc(i): return sum(xs[i*6+k]*z**k for k in range(6))
D=[d for d in itertools.product((-1,0,1),repeat=n) if any(d)]
eqs=[]
for d in D:
    e=sum(getc(i)*red(z**(sum(S[i][j]*d[j] for j in range(n))%7)) for i in range(7))
    eqs.append(red(e))
eqs.append(red(sum(getc(i) for i in range(7))-1))
# Turn into linear system: expand each eq as poly in z, require coeffs (deg 0..5) zero (plus maybe deg 6? reduction gives deg<=5)
rows=[]
for e in eqs:
    p=sp.Poly(sp.expand(e),z)
    for k in range(6): rows.append(sp.expand(p.coeff_monomial(z**k)) if p.degree()>=0 else 0)
rows=[r for r in rows if r!=0]
A=sp.Matrix([[r.coeff(x) for x in xs] for r in rows])
b=sp.Matrix([-r.subs({x:0 for x in xs}) for r in rows])
print("shape",A.shape, "rank",A.rank())
sol=sp.linsolve((A,b),xs)
print(sol)
s=list(sol)[0]
c=[sp.expand(sum(s[i*6+k]*z**k for k in range(6))) for i in range(7)]
print("c =",c)
# now reduction mod pi: pi=1-z. Write c in Z[z] and valuation wrt (1-z)
# compute pi-adic valuation using substitution z=1+u and u-adic expansion; ring Z[z]/cyclotomic.
u=sp.Symbol('u')
def ucoefs(expr):
    e=sp.expand(expr.subs(z,1+u))
    p=sp.Poly(e,u)
    return p
# compute c as poly in u: coefficients may have denominators; find common denominator then valuation
from fractions import Fraction
for i,ci in enumerate(c):
    e=sp.expand(ci.subs(z,1+u))
    print(i, sp.factor(e))
