import numpy as np, sympy as sp, sys
sys.path.insert(0,'/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks')
import g2_branch_degree_scan as g
from c1_crt import rat_recon
xx=sp.symbols('x')
def make(nm,S):
 xs,ds,us,gs=g.sample(S); n=len(S); out={}
 dd=36
 d,co=g.degcheck(xs,ds,dd); out['det']=sum(sp.Rational(t[0],t[1])*xx**i for i,t in enumerate([rat_recon(int(a),g.P) for a in co]))
 usp=[]
 for i in range(n):
  d,cu=g.degcheck(xs,[r[i] for r in us],dd); usp.append(sum(sp.Rational(t[0],t[1])*xx**j for j,t in enumerate([rat_recon(int(a),g.P) for a in cu])))
 out['u']=usp; out['g']={}
 for i in range(49):
  if i in S: continue
  d,cg=g.degcheck(xs,[r[i] for r in gs],dd); out['g'][i]=sum(sp.Rational(t[0],t[1])*xx**j for j,t in enumerate([rat_recon(int(a),g.P) for a in cg]))
 return out,S
A=make('S21',g.S21); B=make('S20',g.S20)
p48=A[0]['u'][20]; print('u48 idx check',g.S21[20]); lo=sp.Rational(5635,10000); hi=sp.Rational(5636,10000)
print('count u48',sp.Poly(p48,xx).count_roots(lo,hi))
print('u48 signs',sp.sign(p48.subs(xx,lo)),sp.sign(p48.subs(xx,hi)))
# bisection using sign exact
l,h=lo,hi
for _ in range(40):
 m=(l+h)/2; sm=sp.sign(p48.subs(xx,m))
 if sm==0: print('root rational',m); l=h=m; break
 if sm==sp.sign(p48.subs(xx,lo)): l=m
 else: h=m
print('bracket',float(l),float(h))
xm=(l+h)/2
print('use isolated endpoints l,h')
def checkpolys(dat,name,l,h):
 ds=dat['det']; bad=0
 if ds==0 or sp.Poly(ds,xx).count_roots(l,h)!=0: bad+=1
 if sp.sign(ds.subs(xx,(l+h)/2))<=0: bad+=1
 for pu in dat['u']:
  if sp.Poly(pu,xx).count_roots(l,h)!=0 or sp.sign(pu.subs(xx,(l+h)/2))<=0: bad+=1
 for pu in dat['g'].values():
  if sp.Poly(pu,xx).count_roots(l,h)!=0 or sp.sign(pu.subs(xx,(l+h)/2))<=0: bad+=1
 print(name,'bad count',bad)
checkpolys(A[0],'S21 left-extension [.5635,l]',lo,l)
checkpolys(A[0],'S21 from .555 to l',sp.Rational(5550,10000),l)
checkpolys(B[0],'S20 right-extension [h,.5636]',h,hi)
checkpolys(B[0],'S20 from h to .6',h,sp.Rational(3,5))
# final gap checks omitted