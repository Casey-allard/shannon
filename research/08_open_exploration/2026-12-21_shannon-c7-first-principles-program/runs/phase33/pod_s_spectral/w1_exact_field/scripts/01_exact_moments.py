"""01_exact_moments.py -- exact Q(u1) field elements for C_i atoms/probabilities
and rigorous rational-interval enclosures of EC_i, mu, var, kappa3 (baseline n9).
"""
import itertools,json,math,os,time,sys
sys.set_int_max_str_digits(0)
from fractions import Fraction
from collections import Counter
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P=7
K=np_array=None
import numpy as np
K=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],dtype=int)
# ---------- rational interval arithmetic ----------
class Iv:
 __slots__=('lo','hi')
 def __init__(self,lo,hi=None):
  if hi is None: hi=lo
  self.lo=Fraction(lo); self.hi=Fraction(hi)
  if self.lo>self.hi: raise ValueError('interval order')
 def __add__(self,o):
  o=o if isinstance(o,Iv) else Iv(o); return Iv(self.lo+o.lo,self.hi+o.hi)
 def __radd__(self,o): return self.__add__(o)
 def __neg__(self): return Iv(-self.hi,-self.lo)
 def __sub__(self,o):
  o=o if isinstance(o,Iv) else Iv(o); return self+(-o)
 def __rsub__(self,o): return Iv(o)-self
 def __mul__(self,o):
  o=o if isinstance(o,Iv) else Iv(o); vals=[self.lo*o.lo,self.lo*o.hi,self.hi*o.lo,self.hi*o.hi]; return Iv(min(vals),max(vals))
 def __rmul__(self,o): return self.__mul__(o)
 def __truediv__(self,o):
  o=o if isinstance(o,Iv) else Iv(o)
  if o.lo<=0<=o.hi: raise ZeroDivisionError('interval division through zero')
  inv=Iv(Fraction(1,1)/o.hi,Fraction(1,1)/o.lo); return self*inv
 def pow(self,n):
  r=Iv(1)
  for _ in range(n): r=r*self
  return r
 def __repr__(self): return '[%s,%s]'%(self.lo,self.hi)
 def width(self): return self.hi-self.lo
def ln_iv(x,N=90):
 if not (x.lo>0): raise ValueError('ln nonpositive')
 z=(x-Iv(1))/(x+Iv(1)); q=max(abs(z.lo),abs(z.hi)); assert q<1
 term=z; sm=Iv(0)
 for k in range(N+1):
  if k>0: term=term*z*z
  sm=sm+Iv(Fraction(2,2*k+1))*term
 tail=Fraction(2)*q**(2*N+3)/(Fraction(2*N+3)*(1-q*q))
 return Iv(sm.lo-tail,sm.hi+tail)
def exp_iv(x,N=120):
 # e^x = sum x^n/n! + remainder; bound e^{M} |x|^{N+1}/(N+1)!, e^M <= 3^(ceil M+1) for M<=...
 M=max(abs(x.lo),abs(x.hi)); term=Iv(1); sm=Iv(0)
 for n in range(N+1):
  if n>0: term=term*x/Fraction(n)
  sm=sm+term
 mc=int(math.ceil(float(M)))+1; Eb=Fraction(3)**mc
 rem=Eb*(M**(N+1))/Fraction(math.factorial(N+1))
 return Iv(sm.lo-rem,sm.hi+rem)
# ---------- Q(u) field, minpoly u^3-2u^2-u+1 ----------
class F:
 __slots__=('a','b','c')
 def __init__(self,a=0,b=0,c=0): self.a=Fraction(a); self.b=Fraction(b); self.c=Fraction(c)
 def __add__(self,o):
  o=o if isinstance(o,F) else F(o); return F(self.a+o.a,self.b+o.b,self.c+o.c)
 __radd__=__add__
 def __neg__(self): return F(-self.a,-self.b,-self.c)
 def __sub__(self,o):
  o=o if isinstance(o,F) else F(o); return self+(-o)
 __rsub__=lambda self,o: F(o)-self
 def __mul__(self,o):
  o=o if isinstance(o,F) else F(o); a,b,c=self.a,self.b,self.c; d,e,f=o.a,o.b,o.c
  # coeffs deg0..4
  c0=a*d; c1=a*e+b*d; c2=a*f+b*e+c*d; c3=b*f+c*e; c4=c*f
  # reduce u^3=2u^2+u-1, u^4=5u^2+u-2
  return F(c0-2*c4-c3,c1+c4+c3,c2+5*c4+2*c3)
 def __rmul__(self,o): return self*F(o)
 def inv(self):
  if self.a==0 and self.b==0 and self.c==0: raise ZeroDivisionError('zero field element')
  # columns of multiplication by self on basis [1,u,u2]
  cols=[self*F(1),self*F(0,1,0),self*F(0,0,1)]
  # matrix A[row coeff][col]
  A=[[cols[j].a for j in range(3)],[cols[j].b for j in range(3)],[cols[j].c for j in range(3)]]; rhs=[Fraction(1),Fraction(0),Fraction(0)]
  # gaussian
  for col in range(3):
   piv=next(r for r in range(col,3) if A[r][col]!=0); A[col],A[piv]=A[piv],A[col]; rhs[col],rhs[piv]=rhs[piv],rhs[col]
   pv=A[col][col]; A[col]=[x/pv for x in A[col]]; rhs[col]/=pv
   for r in range(3):
    if r!=col and A[r][col]!=0:
     fac=A[r][col]; A[r]=[A[r][k]-fac*A[col][k] for k in range(3)]; rhs[r]-=fac*rhs[col]
  return F(rhs[0],rhs[1],rhs[2])
 def __truediv__(self,o):
  o=o if isinstance(o,F) else F(o); return self*o.inv()
 def __eq__(self,o):
  o=o if isinstance(o,F) else F(o); return (self.a,self.b,self.c)==(o.a,o.b,o.c)
 def __hash__(self): return hash((self.a,self.b,self.c))
 def key(self): return (self.a,self.b,self.c)
 def to_str(self): return f"{self.a} + {self.b}*u + {self.c}*u^2"
 def to_float(self,u0): return float(self.a)+float(self.b)*u0+float(self.c)*u0*u0
 def iv(self,uiv): return Iv(self.a)+Iv(self.b)*uiv+Iv(self.c)*uiv*uiv
# ---------- root isolation ----------
def pval(x): return x**3-2*x**2-x+1
def dpval(x): return 3*x**2-4*x-1
def certify_root():
 lo=Fraction(55,100); hi=Fraction(56,100); assert pval(lo)>0 and pval(hi)<0
 # derivative negative over [lo,hi]
 dlo=dpval(lo); dhi=dpval(hi); # decreasing here check via interval
 assert dlo<0 and dhi<0
 for _ in range(100):
  mid=(lo+hi)/2; pm=pval(mid)
  if pm>0: lo=mid
  else: hi=mid
 return lo,hi
def ivstr(iv,d=35):
 scale=10**d
 lo=Fraction(math.floor(iv.lo*scale),scale); hi=Fraction(math.ceil(iv.hi*scale),scale)
 return [str(lo),str(hi)]
# ---------- ring/helpers ----------
def rref_null(M):
 M=M.copy()%P; rows,cols=M.shape; piv=[]; r=0
 for c in range(cols):
  find=None
  for i in range(r,rows):
   if M[i,c]%P!=0: find=i; break
  if find is None: continue
  M[[r,find]]=M[[find,r]]; inv=pow(int(M[r,c]),-1,P); M[r]=(M[r]*inv)%P
  for i in range(rows):
   if i!=r and M[i,c]%P!=0:
    fac=M[i,c]%P; M[i]=(M[i]-fac*M[r])%P
  piv.append(c); r+=1
  if r==rows: break
 free=[c for c in range(cols) if c not in piv]; basis=[]
 for f in free:
  v=np.zeros(cols,dtype=int); v[f]=1
  for i,pc in enumerate(piv): v[pc]=(-M[i,f])%P
  basis.append(v)
 return np.array(basis,dtype=int)
def rowspace_basis(M):
 M=M.copy()%P; rows,cols=M.shape; r=0
 for c in range(cols):
  find=None
  for i in range(r,rows):
   if M[i,c]%P!=0: find=i; break
  if find is None: continue
  M[[r,find]]=M[[find,r]]; inv=pow(int(M[r,c]),-1,P); M[r]=(M[r]*inv)%P
  for i in range(rows):
   if i!=r and M[i,c]%P!=0:
    fac=M[i,c]%P; M[i]=(M[i]-fac*M[r])%P
  r+=1
  if r==rows: break
 return M[:r].copy()
def main():
 t0=time.time(); u_lo,u_hi=certify_root(); uiv=Iv(u_lo,u_hi); u0=float((u_lo+u_hi)/2)
 out={'minpoly':'u^3-2u^2-u+1=0','u1_interval':[str(u_lo),str(u_hi)],'u1_interval_float':[float(u_lo),float(u_hi)],'u1_width':float(u_hi-u_lo),'u1_certificate':{'p_lo':str(pval(u_lo)),'p_hi':str(pval(u_hi)),'p_lo_sign':'positive','p_hi_sign':'negative','derivative_lo':float(dpval(u_lo)),'derivative_hi':float(dpval(u_hi)),'derivative_negative':bool(dpval(u_lo)<0 and dpval(u_hi)<0),'unique_root_note':'p strictly decreasing on [0.55,0.56] (p\'<0), p(0.55)>0>p(0.56); u1=1/(2cos(pi/7)) matches'}}
 # D and weights
 Kperp=rref_null(K); Dgrid=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); mask=np.all((Dgrid.astype(int)@K.T)%7==0,axis=1); D=Dgrid[mask].astype(int); wt=np.sum(D!=0,axis=1); maxw=int(wt.max())
 # u powers as F
 upow=[F(1)]
 for k in range(1,maxw+2): upow.append(upow[-1]*F(0,1,0))
 Z=F(0)
 for ww in wt: Z=Z+upow[int(ww)]
 Ziv=Z.iv(uiv); assert Ziv.lo>0
 out['D']={'size':int(len(D)),'weights_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'Z_field':Z.to_str(),'Z_interval':ivstr(Ziv),'Z_positive':bool(Ziv.lo>0)}
 print('root width',float(u_hi-u_lo),'D',len(D),'Z',Ziv,flush=True)
 levels=[]
 for i in range(9):
  im_basis=rowspace_basis(Kperp[:,:i]) if i>0 else np.zeros((0,0),dtype=int); rk=im_basis.shape[0]; m=7**rk
  if rk==0: X=np.zeros((1,i),dtype=int)
  else: X=np.array([(np.array(coef)@im_basis%7) for coef in itertools.product(range(7),repeat=rk)],dtype=int)
  if i>=6:
   atoms={F(1):F(1)} # C->prob
  else:
   tcnt=Counter()
   for xp in X:
    groups={}
    for j in range(len(D)):
     key=tuple(((xp+D[j,:i])%7).tolist()) if i>0 else ()
     sym=int(D[j,i]); ww=int(wt[j]); gd=groups.setdefault(key,{}); cd=gd.setdefault(sym,{}); cd[ww]=cd.get(ww,0)+1
    for gd in groups.values():
     sig=tuple(sorted((sym,tuple(sorted(cnt.items()))) for sym,cnt in gd.items())); tcnt[sig]+=1
   atoms={}
   for sig,occ in tcnt.items():
    total={}
    num=F(0)
    for sym,items in sig:
     sf=F(0)
     for ww,cnt in items: sf=sf+upow[int(ww)]*Fraction(cnt)
     num=num+sf*sf
     for ww,cnt in items: total[ww]=total.get(ww,0)+cnt
    tot=F(0)
    for ww,cnt in total.items(): tot=tot+upow[int(ww)]*Fraction(cnt)
    C=num/(tot*tot); P=Fraction(occ,m)*tot/Z
    if C in atoms: atoms[C]=atoms[C]+P
    else: atoms[C]=P
  # verify sum probs field ==1 and C positive intervals
  psum=F(0); items=[]
  for Cv,Pv in atoms.items():
   psum=psum+Pv; Civ=Cv.iv(uiv); Piv=Pv.iv(uiv)
   assert Civ.lo>0 and Piv.lo>=0, (i,Civ,Piv)
   items.append((Cv,Pv,Civ,Piv))
  assert psum==F(1), (i,psum)
  # intervals moments
  sumC=Iv(0); mu=Iv(0); ey2=Iv(0); ey3=Iv(0)
  for Cv,Pv,Civ,Piv in items:
   Y=-ln_iv(Civ); sumC=sumC+Piv*Civ; mu=mu+Piv*Y; ey2=ey2+Piv*Y*Y; ey3=ey3+Piv*Y*Y*Y
  var=ey2-mu*mu; m3=ey3-Iv(3)*mu*ey2+Iv(2)*mu*mu*mu
  # exact EC field
  ECf=F(0)
  for Cv,Pv,Civ,Piv in items: ECf=ECf+Pv*Cv
  # sort atoms by numeric C
  items.sort(key=lambda z:z[0].to_float(u0))
  level={'i':i,'m_prefix':int(m),'rank_projection':int(rk),'support_size':len(items),
   'atoms':[{'C_field':Cv.to_str(),'prob_field':Pv.to_str(),'C_float':Cv.to_float(u0),'prob_float':Pv.to_float(u0),'C_interval':ivstr(Civ),'prob_interval':ivstr(Piv)} for Cv,Pv,Civ,Piv in items],
   'EC_field':ECf.to_str(),'EC_interval':ivstr(sumC),'EC_width':float(sumC.width()),
   'mu_interval':ivstr(mu),'mu_width':float(mu.width()),
   'EY2_interval':ivstr(ey2),'EY3_interval':ivstr(ey3),
   'var_interval':ivstr(var),'var_width':float(var.width()),
   'kappa3_interval':ivstr(m3),'kappa3_width':float(m3.width()),
   'EC_float_center':float((sumC.lo+sumC.hi)/2),'mu_center':float((mu.lo+mu.hi)/2),'var_center':float((var.lo+var.hi)/2),'kappa3_center':float((m3.lo+m3.hi)/2)}
  levels.append(level); print('i',i,'atoms',len(items),'EC',level['EC_float_center'],'mu',level['mu_center'],'var',level['var_center'],'k3',level['kappa3_center'],'widths',level['EC_width'],level['mu_width'],level['var_width'],level['kappa3_width'],flush=True)
 # sums intervals and exact EC etc
 sumEC=Iv(0); sumMu=Iv(0); sumNegLnEC=Iv(0); sumGap=Iv(0)
 for l in levels:
  e=Iv(Fraction(l['EC_interval'][0]),Fraction(l['EC_interval'][1])); sumEC=sumEC+e
  mu=Iv(Fraction(l['mu_interval'][0]),Fraction(l['mu_interval'][1])); sumMu=sumMu+mu
  neg=-ln_iv(e); sumNegLnEC=sumNegLnEC+neg; sumGap=sumGap+mu+ln_iv(e)
 Ea=sum(Fraction(int(wt[j]))*upow[int(wt[j])] for j in range(len(D)))/Z
 Ea_iv=Ea.iv(uiv); target_iv=Ea_iv*ln_iv(Iv(Fraction(1,1)) if False else Iv(u_lo,u_hi)) # placeholder
 # target=Ea*ln(1/u)= -Ea*ln(u); ln(1/u) via interval
 lninv=-ln_iv(uiv); target_iv=Ea_iv*lninv
 out['sums']={'Ea_interval':ivstr(Ea_iv),'target_interval':ivstr(target_iv),'sum_mu_interval':ivstr(sumMu),'sum_mu_float':float((sumMu.lo+sumMu.hi)/2),'sum_neglnEC_interval':ivstr(sumNegLnEC),'sum_gaps_interval':ivstr(sumGap),'R2_interval':ivstr(sumMu-target_iv),'R_J_interval':ivstr(sumNegLnEC-target_iv)}
 out['levels']=levels; out['known_comparison']={'known_EC':[.6502168169,.8197987733,.6108929883,.8187468072,1,.7358230563,1,1,1],'known_mu':[.430449407248,.201015804015,.510114940819,.200706920045,0,.313551501677,0,0,0],'known_var':[0,.004798711299,.029922283090,.001457489052,0,.012613253965,0,0,0],'known_k3':[0,.000480695426,-.012927569734,.000012313453,0,-.002744899079,0,0,0]}
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_exact_moments.json'),'w') as f: json.dump(out,f,indent=1)
 print('sums',out['sums']); print('seconds',out['seconds']); print('wrote')
if __name__=='__main__': main()
