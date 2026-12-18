import sympy as sp, itertools
y=sp.symbols('y'); m=y**3+7*y**2-49*y+49
th=7*sp.cos(sp.pi/7)/(1+sp.cos(sp.pi/7))
thb=7/th
roots=[r for r in sp.Poly(m,y).nroots(n=30)]
print("roots",roots)
# (1) canonical filling of target C7^j:  y^j - P = -t y^(j-1) m(y)
t,j=sp.symbols('t j')
P=sp.expand(y**3 - (-t*m))  # j=... use j-1 shift: compare y^(j-1)*(y - (y - ... )) -> check j=1 shape
print("canonical P for target exponent j (divide by y^(j-1)):", sp.expand(y + t*m))
# (2) target C7 (j=1): P = sum_k r_k y^k, each nonzero piece needs r_k*theta^k >= 1 (piece theta>=1),
#     r_0 integer, r_k*7^k integer. Since P(theta)=theta, at most 3 pieces. Enumerate exponent sets {0,a,b}, {0,b}, {a,b}, {0,a,b} with b<=40
def solve(ks):
    rs=sp.symbols('r0:%d'%len(ks))
    eqs=[sp.Eq(sum(r*rho**k for r,k in zip(rs,ks)), rho) for rho in roots[:len(ks)]] if len(ks)<=3 else None
    sol=sp.solve(eqs,rs,dict=True)
    return [ (dict(zip(ks,[s[r] for r in rs]))) for s in sol]
ok=[]
for n in (1,2,3):
  for ks in itertools.combinations(range(0,41),n):
    if 1 in ks and n==1: continue
    # exact: require y - sum r_k y^k divisible by m with rational r -> solve over the 3 roots numerically then check
    import numpy as np
    A=np.array([[float(rho)**k for k in ks] for rho in roots],dtype=float)
    b=np.array([float(rho) for rho in roots])
    sol,res,rk,_=np.linalg.lstsq(A,b,rcond=None)
    if np.linalg.norm(A@sol-b)>1e-6*max(1,np.linalg.norm(b)): continue
    if any(s< -1e-12 for s in sol): continue
    terms=[s*float(th)**k for s,k in zip(sol,ks)]
    if all(tm>=1-1e-9 for tm in terms if tm>1e-15):
        ok.append((ks,sol,terms))
print("j=1 target: admissible exponent sets (positive, each piece theta>=1):", ok if ok else "NONE")
