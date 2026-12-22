#!/usr/bin/env python3
r"""Phase33 rigorous rational interval certificate for 3-moment G3 at n9 baseline.
All interval endpoints are Fractions. sqrt via integer isqrt; exp/log via explicit
Taylor/atanh series + rational remainder bounds. u1 isolated by exact sign change
of p(u)=u^3-2u^2-u+1 and monotonicity."""
import json,math,sys,time
from fractions import Fraction as F
from pathlib import Path
HERE=Path(__file__).resolve().parent
OUT=HERE/'outputs'; OUT.mkdir(exist_ok=True)
sys.path.insert(0,str(Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')/'runs/phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7
class Bad(Exception): pass
SCALE=10**18  # outward rounding grid: every Iv endpoint multiple of 1/SCALE
class Iv:
    __slots__=('lo','hi')
    def __init__(self,lo,hi=None):
        if hi is None: hi=lo
        lo=F(lo); hi=F(hi)
        if lo>hi: raise Bad('lo>hi')
        # round outward to SCALE grid to keep rational sizes small
        self.lo=F((lo.numerator*SCALE)//lo.denominator,SCALE)
        self.hi=F(-((-(hi.numerator*SCALE))//hi.denominator),SCALE)
        if self.lo>self.hi: raise Bad('round lo>hi')
    def __repr__(self): return 'Iv(%.15g,%.15g)'%(float(self.lo),float(self.hi))
    def width(self): return self.hi-self.lo
    @staticmethod
    def const(x): return Iv(x,x)
    def __add__(self,o):
        o=o if isinstance(o,Iv) else Iv.const(o); return Iv(self.lo+o.lo,self.hi+o.hi)
    __radd__=__add__
    def __neg__(self): return Iv(-self.hi,-self.lo)
    def __sub__(self,o):
        o=o if isinstance(o,Iv) else Iv.const(o); return Iv(self.lo-o.hi,self.hi-o.lo)
    def __rsub__(self,o): return Iv.const(o)-self
    def __mul__(self,o):
        o=o if isinstance(o,Iv) else Iv.const(o); vals=[self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi]; return Iv(min(vals),max(vals))
    __rmul__=__mul__
    def __truediv__(self,o):
        o=o if isinstance(o,Iv) else Iv.const(o)
        if o.lo<=0<=o.hi: raise Bad('div by interval containing zero')
        vals=[self.lo/o.lo,self.lo/o.hi,self.hi/o.lo,self.hi/o.hi]; return Iv(min(vals),max(vals))
    def __rtruediv__(self,o): return Iv.const(o)/self
    def inv(self): return Iv.const(1)/self
    def sq(self):
        if self.lo>=0: return Iv(self.lo*self.lo,self.hi*self.hi)
        if self.hi<=0: return Iv(self.hi*self.hi,self.lo*self.lo)
        return Iv(F(0),max(self.lo*self.lo,self.hi*self.hi))
    def __pow__(self,n):
        assert isinstance(n,int) and n>=0
        if n==0: return Iv.const(1)
        if n==1: return self
        if n%2==0: return (self**(n//2)).sq()
        return (self**(n//2)).sq()*self
S=1<<90
def sqrt_lower_f(x):
    if x<0: raise Bad('sqrt negative')
    if x==0: return F(0)
    num=x.numerator; den=x.denominator
    k=math.isqrt((num*S*S)//den)
    r=F(k,S)
    # certify r^2 <= x; adjust if necessary
    while r*r>x: r-=F(1,S)
    while (r+F(1,S))**2<=x: r+=F(1,S)
    return r
def sqrt_upper_f(x):
    if x<0: raise Bad('sqrt negative')
    if x==0: return F(0)
    num=x.numerator; den=x.denominator
    target=(num*S*S + den-1)//den
    k=math.isqrt(target)
    if k*k*den < num*S*S: k+=1
    r=F(k,S)
    while r*r<x: r+=F(1,S)
    while r>0 and (r-F(1,S))**2>=x: r-=F(1,S)
    return r
def sqrt_iv(a):
    return Iv(sqrt_lower_f(a.lo),sqrt_upper_f(a.hi))
# exp Taylor for z in [-2,0] (our uses negative)
def exp_point_bounds(z,n=12):
    # e^z in [S-R,S+R]; e^{|z|} <= 8 for |z|<=2
    Ssum=F(0); term=F(1)
    for k in range(n+1):
        if k>0: term=term*z/k
        Ssum+=term
    # remainder after degree n: |z|^{n+1} e^{|z|}/(n+1)! <= |z|^(n+1)*8/(n+1)!
    ab=abs(z); fact=1
    for k in range(1,n+2): fact*=k
    R=(ab**(n+1))*8/F(fact)
    return Ssum-R,Ssum+R
def exp_iv(a):
    if a.lo<-F(2) or a.hi>F(2): raise Bad('exp range')
    lo=exp_point_bounds(a.lo)[0]; hi=exp_point_bounds(a.hi)[1]
    return Iv(max(lo,F(0)),hi)
# ln via atanh series
def ln_point_bounds(x,n=8):
    if x<=0: raise Bad('log nonpositive')
    z=(x-1)/(x+1); z2=z*z
    # ln x = 2 sum_{k=0}^{n-1} z^{2k+1}/(2k+1) + tail
    Ssum=F(0); zp=z
    for k in range(n):
        Ssum+=zp/F(2*k+1); zp*=z2
    # tail: 2|z|^{2n+1}/((2n+1)(1-z^2))
    tail=2*(abs(z)**(2*n+1))/(F(2*n+1)*(1-z2))
    Ssum*=2; return Ssum-tail,Ssum+tail
def ln_iv(a):
    if a.lo<=0: raise Bad('log interval nonpositive')
    return Iv(ln_point_bounds(a.lo)[0],ln_point_bounds(a.hi)[1])
# polynomial dict exp->int (only nonnegative ints)
def padd(a,b):
    r=dict(a)
    for k,v in b.items(): r[k]=r.get(k,0)+v
    return {k:v for k,v in r.items() if v}
def pmul(a,b):
    r={}
    for i,v in a.items():
        for j,w in b.items(): r[i+j]=r.get(i+j,0)+v*w
    return {k:v for k,v in r.items() if v}
def peval(poly,u):
    res=Iv.const(0)
    for k,v in poly.items(): res=res+Iv.const(v)*(u**k)
    return res
# isolation of u: root of p(u)=u^3-2u^2-u+1 in [L,U], p decreasing there
L=F(554958132087,10**12); U=F(554958132088,10**12)
def ppoly(x): return x**3-2*x**2-x+1
assert ppoly(L)>0 and ppoly(U)<0
# derivative 3u^2-4u-1 <0 on interval: evaluate interval upper bound by direct endpoints? use monotonic crude
assert max(3*L*L-4*L-1,3*U*U-4*U-1)<0
u=Iv(L,U)
print('u interval width',float(u.width()),flush=True)
# exact D and symbolic moment computation
rows=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D=T.D_kernel(rows,9); n=9
Zpoly={}
for d in D:
    a=sum(1 for x in d if x!=0); Zpoly[a]=Zpoly.get(a,0)+1
Ziv=peval(Zpoly,u)
levels=[]; t0=time.time()
for i in range(n):
    # group prefix -> digit -> poly in u
    groups={}
    for d in D:
        pref=d[:i]; digit=d[i]; a=sum(1 for x in d if x!=0)
        pd=groups.setdefault(pref,{}); gd=pd.setdefault(digit,{}); gd[a]=gd.get(a,0)+1
    mu=Iv.const(0); EY2=Iv.const(0); EY3=Iv.const(0); EC=Iv.const(0); Cinfo=[]
    for pref,dg in groups.items():
        Ppref={}
        for gp in dg.values(): Ppref=padd(Ppref,gp)
        Piv=peval(Ppref,u); qiv=Piv/Ziv
        if len(dg)==1:
            C=Iv.const(1); Y=Iv.const(0)
        else:
            C=Iv.const(0)
            for gp in dg.values():
                giv=peval(gp,u); C=C+(giv/Piv)*(giv/Piv)
            Y=-ln_iv(C)
        mu=mu+qiv*Y; EY2=EY2+qiv*(Y*Y); EY3=EY3+qiv*(Y*Y*Y); EC=EC+qiv*C; Cinfo.append((len(dg),C,Y))
    if len(groups)==1:
        # single prefix: Y is a deterministic constant (variance and kappa exactly 0
        # even though its interval is nonzero because of u dependency)
        var=Iv.const(0); kappa=Iv.const(0)
    else:
        var=EY2-mu*mu; kappa=EY3-3*mu*EY2+2*mu*mu*mu
    levels.append({'i':i,'mu':mu,'EY2':EY2,'EY3':EY3,'var':var,'kappa3':kappa,'EC':EC,'prefix_count':len(groups),'Cinfo':Cinfo})
    print('level',i,'mu',float(mu.lo),float(mu.hi),'var',float(var.lo),float(var.hi),'kappa',float(kappa.lo),float(kappa.hi),'EC',float(EC.lo),float(EC.hi),'sec',round(time.time()-t0,1),flush=True)
# target=Ea*ln(1/u); Ea=(sum a*c u^a)/Z
A_poly={}
for d in D:
    a=sum(1 for x in d if x!=0); A_poly[a]=A_poly.get(a,0)+a
Ea=peval(A_poly,u)/Ziv
lninv=-ln_iv(u)
target=Ea*lninv
sum_mu=Iv.const(0); sumG3=Iv.const(0); sumEC=Iv.const(0); G3levels=[]
L3=Iv.const(F(math.log(3).as_integer_ratio()[0],math.log(3).as_integer_ratio()[1]))
# BETTER exact ln3 lower/upper via ln_point_bounds(3)
L3=Iv(ln_point_bounds(F(3),14)[0],ln_point_bounds(F(3),14)[1])
# Note this ln3 is certified.
Rfull_gaps=Iv.const(0)
for z in levels:
    i=z['i']; mu=z['mu']; var=z['var']; kap=z['kappa3']; EC=z['EC']; sumEC=sumEC+EC
    sum_mu=sum_mu+mu
    # branch: var >0?
    if var.hi<1e-20:
        G=Iv.const(0); branch='deterministic var<=0'; a=None;b=None;p=None; gamma=None
    else:
        if var.lo<=0: raise Bad('var interval not positive')
        gamma=kap/(var*sqrt_iv(var))
        denom=sqrt_iv(gamma*gamma+Iv.const(4))
        p=(Iv.const(1)-gamma/denom)/Iv.const(2)
        if not (p.lo>0 and p.hi<1): raise Bad('p not in (0,1)')
        d=sqrt_iv(var/(p*(Iv.const(1)-p)))
        a=mu-p*d; b=mu+(Iv.const(1)-p)*d
        # branch checks: 0<a<b<L3 rigorously
        if not (a.lo>0): raise Bad('a not >0')
        if not (a.hi<b.lo): raise Bad('a not < b')
        if not (b.hi<L3.lo): raise Bad('b not < L3')
        M=(Iv.const(1)-p)*exp_iv(-a)+p*exp_iv(-b)
        if M.lo<=0: raise Bad('M not positive')
        G=mu+ln_iv(M)
        branch='ok'
    sumG3=sumG3+G; G3levels.append({'i':i,'G3_lo':str(G.lo),'G3_hi':str(G.hi),'G3_lo_float':float(G.lo),'G3_hi_float':float(G.hi),'branch':branch})
    if a is not None:
        z.update({'a':a,'b':b,'p':p,'gamma':gamma})
    z['G3']=G; z['branch']=branch
# R_J = sum_i (-ln EC_i) - target, NOT sum mu_i - target (that is R2)
sumneglnEC=Iv.const(0)
for z in levels:
    sumneglnEC=sumneglnEC+(-ln_iv(z['EC']))
R_J=sumneglnEC-target
Rplus=sumG3+R_J
# actual gap sum = sum_i (mu_i+ln EC_i)
sumactual=Iv.const(0)
for z in levels:
    # ln EC / actual gap only if EC positive (for deterministic EC=1 or C constant)
    sumactual=sumactual+z['mu']+ln_iv(z['EC'])
out={'u_interval':[str(u.lo),str(u.hi)],'u_width_float':float(u.width()),'u_poly':'u^3-2u^2-u+1, p(L)>0,p(U)<0,p strictly decreasing on [L,U]',
 'levels':[], 'sums':{},'eval_seconds':round(time.time()-t0,1)}
for z in levels:
    rec={'i':z['i'],'mu':[str(z['mu'].lo),str(z['mu'].hi)],'var':[str(z['var'].lo),str(z['var'].hi)],'kappa3':[str(z['kappa3'].lo),str(z['kappa3'].hi)],'EC':[str(z['EC'].lo),str(z['EC'].hi)],'G3':[str(z['G3'].lo),str(z['G3'].hi)],'G3_lo_float':float(z['G3'].lo),'G3_hi_float':float(z['G3'].hi),'branch':z.get('branch',None)}
    if 'a' in z: rec['a']=[str(z['a'].lo),str(z['a'].hi)]; rec['b']=[str(z['b'].lo),str(z['b'].hi)]; rec['p']=[str(z['p'].lo),str(z['p'].hi)]
    out['levels'].append(rec)
out['sums']={'sum_mu':[str(sum_mu.lo),str(sum_mu.hi)],'sum_neglnEC':[str(sumneglnEC.lo),str(sumneglnEC.hi)],'target':[str(target.lo),str(target.hi)],'R_J':[str(R_J.lo),str(R_J.hi)],'sumG3':[str(sumG3.lo),str(sumG3.hi)],'R_J_plus_sumG3':[str(Rplus.lo),str(Rplus.hi)],'sum_actual_gaps':[str(sumactual.lo),str(sumactual.hi)],'sumG3_minus_actual':[str((sumG3-sumactual).lo),str((sumG3-sumactual).hi)],
 'R_J_lo_float':float(R_J.lo),'R_J_hi_float':float(R_J.hi),'sumG3_lo_float':float(sumG3.lo),'sumG3_hi_float':float(sumG3.hi),'Rplus_lo_float':float(Rplus.lo),'Rplus_hi_float':float(Rplus.hi),
 'sumactual_lo_float':float(sumactual.lo),'sumactual_hi_float':float(sumactual.hi)}
out['certificate']={'r_lo':str(Rplus.lo),'r_hi':str(Rplus.hi),'r_lo_float':float(Rplus.lo),'certified_positive':bool(Rplus.lo>0),'c3_lo':str(Rplus.lo/F(9)),'c3_hi':str(Rplus.hi/F(9)),'c3_lo_float':float(Rplus.lo/F(9)),'c0_float':float(F(6290758767103055,10**18)/9)}
with open(OUT/'01_interval_certificate.json','w') as f: json.dump(out,f,indent=2)
print('SUMS',out['sums'],flush=True); print('CERT',out['certificate'],flush=True)
