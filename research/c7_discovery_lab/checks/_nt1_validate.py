
import sympy as sp
from fractions import Fraction
import random

x=sp.symbols('x')
T=sp.Poly(x**3+x**2-2*x-1,x,domain=sp.ZZ)
# t-basis mul
def mul(a,b):
    a=[Fraction(v) for v in a]; b=[Fraction(v) for v in b]
    r=[Fraction(0)]*5
    for i in range(3):
        for j in range(3): r[i+j]+=a[i]*b[j]
    out=[r[0],r[1],r[2]]
    out[0]+=r[3]; out[1]+=2*r[3]; out[2]+=-r[3]   # t^3=1+2t-t^2
    out[0]+=-r[4]; out[1]+=-r[4]; out[2]+=3*r[4]  # t^4=-1-t+3t^2
    return out

def vp_int(n,p):
    n=abs(int(n)); s=0
    while n%p==0 and n: n//=p; s+=1
    return s

def check_alpha(crow, verbose=False):
    # crow: Fractions in t basis
    if all(v==0 for v in crow): return True,'zero',0,{}
    expr=sum(sp.Rational(crow[i].numerator,crow[i].denominator)*x**i for i in range(3))
    tj=[2*sp.cos(2*sp.pi*j/7) for j in (1,2,3)]
    vals=[float(expr.subs(x,tj[j])) for j in range(3)]
    if min(vals)<=0: return False,'not_totpos',None,{'vals':vals}
    N=sp.resultant(T.as_expr(),expr,x); N=int(sp.Integer(N))
    Nint=abs(N)
    fac=sp.factorint(Nint)
    for p,e in fac.items():
        p=int(p)
        if p==7: continue
        dord=1; vv=p%7
        while vv!=1: vv=vv*(p%7)%7; dord+=1
        if dord%2==1: continue   # L/K splits at p -> local norm condition trivial
        Tp=sp.Poly(T.as_expr(),x,domain=sp.GF(p)); fl=Tp.factor_list()[1]
        for g,ee in fl:
            fd=g.degree()
            gz=sp.Poly([int(c) for c in g.all_coeffs()],x,domain=sp.ZZ)
            res=abs(int(sp.Integer(sp.resultant(gz.as_expr(),expr,x))))
            v=0; rr=res
            while rr%p==0 and rr: rr//=p; v+=1
            if v%fd: return False,'badd',Nint,{'p':p,'v':v,'fd':fd}
            if (v//fd)%2: return False,'odd_unram',Nint,{'p':p,'vP':v//fd}
    m=vp_int(Nint,7)
    qinv=[Fraction(4,7),Fraction(3,7),Fraction(1,7)]
    u=[Fraction(crow[i]) for i in range(3)]
    for _ in range(m): u=mul(u,qinv)
    def mod7(fr):
        if fr.denominator%7==0: return None
        return (fr.numerator%7)*pow(fr.denominator%7,-1,7)%7
    um=[mod7(v) for v in u]
    if any(v is None for v in um): return False,'den7',Nint,{}
    ru=(um[0]+um[1]*2+um[2]*4)%7
    if ru==0: return False,'ru0',Nint,{'u':u}
    v0=6
    facv=(pow(ru,3,7)*pow(v0,-m,7))%7
    hs=(-1 if (m*3*3)%2 else 1)*pow(facv,3,7)%7
    if hs!=1: return False,'hs7',Nint,{'m':m,'ru':ru,'hs':hs}
    return True,'ok',Nint,{'m':m,'ru':ru}

# --- validate: random norms alpha = a^2+7b^2 should pass ---
random.seed(1); npass=0; nfail=0
for it in range(30):
    a=[Fraction(random.randint(-3,3)) for _ in range(3)]
    b=[Fraction(random.randint(-3,3)) for _ in range(3)]
    aa=mul(a,a); bb=mul(b,b); al=[aa[i]+7*bb[i] for i in range(3)]
    ok,why,N,det=check_alpha(al)
    if ok: npass+=1
    else:
        nfail+=1
        if nfail<8: print('norm FAIL',why,a,b,al,det)
print('random norms: pass',npass,'fail',nfail)
# --- random alpha pass rate ---
random.seed(2); okc=0; from collections import Counter
c=Counter()
for it in range(30):
    al=[Fraction(random.randint(-10,10),random.choice([1,7,49])) for _ in range(3)]
    ok,why,N,det=check_alpha(al); c[why]+=1
    if ok: okc+=1
print('random alpha pass',okc,'of 300',c.most_common(10))
# check simple rational integers pass?
for m in [1,2,3,4,5,7,8,9,16,28,49]:
    print(m,check_alpha([Fraction(m),Fraction(0),Fraction(0)])[:2])