# NT-1 n=2 M=11 Hasse-norm test -- consolidated runner (wick CPU).
# NB: the local Hilbert/valuation checker is NOT yet validated end-to-end; see nt1_hasse_result.json.

import itertools, numpy as np, math
from fractions import Fraction
from scipy.optimize import linprog
import sympy as sp

# ---- setup Galois-symmetric M=11 Delsarte LP in K-coefficients (24 vars) ----
Mval=11.0
V=[(i,j) for i in range(7) for j in range(7)]
z=np.exp(2j*np.pi/7); zeta=np.exp(2j*np.pi/7)
D=[tuple(k%7 for k in d) for d in itertools.product([-1,0,1],repeat=2) if d!=(0,0)]
seen=set(); reps=[]
for xi in V:
    if xi==(0,0) or xi in seen: continue
    orb={tuple((k*a)%7 for a in xi) for k in range(1,7)}; seen|=orb; reps.append(xi)
cls={}; kk={}
for i,r in enumerate(reps):
    for k in range(1,7):
        key=((k*r[0])%7,(k*r[1])%7); cls[key]=i; kk[key]=k
tj=np.array([2*math.cos(2*math.pi*j/7) for j in (1,2,3)])
E=np.array([[1,t,t*t] for t in tj])
def alpha_all(c):
    al=np.zeros(49)
    for vi,xi in enumerate(V):
        if xi==(0,0): al[vi]=Mval*Mval; continue
        i=cls[xi]; k=kk[xi]; e=min(k,7-k)-1
        al[vi]=E[e]@c[i]
    return al
F=np.array([[zeta**(-(xi[0]*d[0]+xi[1]*d[1])) for xi in V] for d in V])
L=np.zeros((49,24))
for i in range(8):
    for j in range(3):
        cc=np.zeros((8,3)); cc[i,j]=1; L[:,i*3+j]=alpha_all(cc)
A=(F@L).real/(49*Mval)   # 49 x 24: a_d from c vars
eqrows=[A[0].copy()]; eqval=[1.0]
for d in D: eqrows.append(A[V.index(d)].copy()); eqval.append(0.0)
eqrows=np.array(eqrows); eqval=np.array(eqval)
B=[]; b=[]
for i in range(8):
    for e in range(3):
        row=np.zeros(24); row[3*i:3*i+3]=E[e]; B.append(-row); b.append(0.)
        B.append(row); b.append(Mval*Mval)
for d in range(49): B.append(-A[d]); b.append(0.)
B=np.array(B); b=np.array(b)

rng=np.random.default_rng(12345); samples=[]
for it in range(200):
    obj=rng.normal(size=24)
    rr=linprog(-obj,A_ub=B,b_ub=b,A_eq=eqrows,b_eq=eqval,bounds=[(None,None)]*24,method='highs')
    if rr.success: samples.append(rr.x)
P=np.array(samples); print('samples',len(P),'rank',np.linalg.matrix_rank(P-P.mean(0),tol=1e-6))
c=P[0].reshape(8,3)
print('first c',c)
print('first alpha',E@c.T)

# ---- number field test machinery ----
x=sp.symbols('x')
T=sp.Poly(x**3+x**2-2*x-1,x,domain=sp.ZZ)

def rationalize(arr, maxden=10**9):
    out=[]
    for v in arr:
        f=Fraction(float(v)).limit_denominator(maxden)
        out.append(f)
    return out

def vp_int(n,p):
    s=0
    n=abs(int(n))
    while n%p==0 and n!=0: n//=p; s+=1
    return s

def check_alpha(crow):
    # crow: 3 Fractions
    # returns (ok, reason, N, details)
    if all(v==0 for v in crow): return True,'zero',0,{}
    expr=sp.Rational(crow[0].numerator,crow[0].denominator)+sp.Rational(crow[1].numerator,crow[1].denominator)*x+sp.Rational(crow[2].numerator,crow[2].denominator)*x*x
    # total positivity
    val=[float(crow[0])+float(crow[1])*t+float(crow[2])*t*t for t in tj]
    if min(val)<=0: return False,'not_totpos',None,{'vals':val}
    N=sp.resultant(T.as_expr(),expr,x)
    N=sp.Integer(N)
    if N==0: return False,'norm0',0,{}
    Nint=int(abs(N))
    fac=sp.factorint(Nint)
    for p,e in fac.items():
        p=int(p)
        if p==7: continue
        # split-prime filter: local degree 2 only if ord_7(p) is even (p mod 7 in {3,5,6}).
        # if ord_7(p) is odd, p splits in L/K and every element is a local norm there.
        dord=1; vv=p%7
        while vv!=1: vv=(vv*(p%7))%7; dord+=1
        if dord%2==1: continue
        # factor T mod p
        Tp=sp.Poly(T.as_expr(),x,domain=sp.GF(int(p)))
        fl=Tp.factor_list()[1]
        for g,ee in fl:
            if g.degree()==0: continue
            fdeg=g.degree()
            # lift g to ZZ
            gz=sp.Poly([int(c) for c in g.all_coeffs()],x,domain=sp.ZZ)   # coefficients from GF(p) as ints; monic
            res=sp.resultant(gz.as_expr(),expr,x)
            rv=vp_int(int(sp.Integer(res).p),int(p)) if False else None
            # vp of resultant
            rr=abs(int(sp.Integer(res)))
            v=0
            while rr%int(p)==0 and rr!=0: rr//=int(p); v+=1
            if v % fdeg !=0: return False,'bad_div',Nint,{'p':int(p),'v':v,'f':fdeg}
            vP=v//fdeg
            if vP%2==1: return False,'odd_unram',Nint,{'p':int(p),'vP':vP,'f':fdeg}
    # 7-adic Hilbert symbol
    m=vp_int(Nint,7)
    # compute unit part u = alpha / q^m mod P via q=2-t, qinv=(t^2+3t+4)/7
    # do polynomial coefficient arithmetic: alpha as degree<=2 poly in t, divide by q^m exactly.
    coeff=[Fraction(str(crow[i])) for i in range(3)]
    # polynomial mod T multiplication:
    # t^3 = -t^2+2t+1
    def mul(a,b):
        # a,b list len3 Fractions in basis 1,t,t^2
        r=[Fraction(0)]*5
        for i in range(3):
            for j in range(3):
                r[i+j]+=a[i]*b[j]
        # reduce deg 4,3
        # t^4 = t*(-t^2+2t+1)= -t^3+2t^2+t = -(-t^2+2t+1)+2t^2+t=3t^2-t-1
        if len(r)>4: pass
        r2=[r[0],r[1],r[2],Fraction(0),Fraction(0)]
        for d in [4,3]:
            coef=r[d]
            if d==4: # t^4 = 3t^2 -t -1
                r2[0]+=-coef; r2[1]+=-coef; r2[2]+=3*coef
            if d==3: # t^3 = 1 +2t -t^2
                r2[0]+=coef; r2[1]+=2*coef; r2[2]+=-coef
        return r2[:3]
    qinv=[Fraction(4,7),Fraction(3,7),Fraction(1,7)]
    u=coeff[:]
    for _ in range(m): u=mul(u,qinv)
    # now unit: evaluate at t=2 mod 7 after converting to ints if denominators coprime to7? 
    # check denominators: after division expect rational with possibly denominator not 7
    def to_mod7(fr):
        num=fr.numerator%7; den=fr.denominator%7
        if den==0: return None
        return num*pow(den,-1,7)%7
    um=[to_mod7(v) for v in u]
    if any(v is None for v in um): return False,'denom7',Nint,{'u':u}
    # evaluate at t=2 mod7
    ru=(um[0]+um[1]*2+um[2]*4)%7
    if ru==0: return False,'unitres0',Nint,{'u':u}
    # Hilbert symbol: (-1)^(m*3*3) * (u^3 * v0^{-m})^3
    v0=6
    fac=(pow(ru,3,7)*pow(v0,-m,7))%7
    hs=(-1 if (m*3*3)%2 else 1)*pow(fac,3,7)%7
    if hs!=1: return False,'hs7',Nint,{'m':m,'ru':ru,'hs':hs}
    return True,'ok',Nint,{'m':m,'ru':ru}

# test on samples
cnt=0; oks=[]
for si,cc in enumerate(P):
    cr=cc.reshape(8,3)
    res=[check_alpha(rationalize(cr[i]))[0] for i in range(8)]
    if all(res): cnt+=1; oks.append(si)
print('passed all 8:',cnt,'of',len(P))
# print failure reason histogram for first class etc
from collections import Counter
reasons=Counter()
for i in range(8):
    r=[check_alpha(rationalize(cc.reshape(8,3)[i]))[1] for cc in P[:30]]
    reasons.update(r)
print(reasons)
for si in range(3):
    print('sample',si,[check_alpha(rationalize(P[si].reshape(8,3)[i]))[1] for i in range(8)])