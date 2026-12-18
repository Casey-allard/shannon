import numpy as np, sympy as sp, time
import sys; sys.path.insert(0,'/home/callard/shannon/research/07_mechanism_campaigns/c7_discovery_lab/checks')
import g2_branch_degree_scan as g
from c1_crt import rat_recon
x=sp.symbols('x')
def poly_from_mod(co):
 rec=[rat_recon(int(a),g.P) for a in co]
 if any(t is None for t in rec): return None
 return sum(sp.Rational(t[0],t[1])*x**i for i,t in enumerate(rec))
def nr(poly,a,b):
 return sp.Poly(poly,x,domain=sp.QQ).count_roots(a,b)
def positive(poly,a,b):
 if poly==0: return False
 return nr(poly,a,b)==0 and sp.sign(poly.subs(x,(sp.Rational(a)+sp.Rational(b))/2))>0
for nm,S in [('S21',g.S21),('S20',g.S20)]:
 xs,ds,us,gs=g.sample(S); n=len(S)
 d,co=g.degcheck(xs,ds,36 if nm=='S21' else 32)
 pd=poly_from_mod(co); print(nm,'det poly reconstructed',pd is not None,flush=True)
 # endpoints from C1 cert / s* bracket
 if nm=='S21': lo=sp.Rational(5550,10000); hi=sp.Rational(5635,10000)
 else: lo=sp.Rational(5636,10000); hi=sp.Rational(3,5)
 print(nm,'det roots',nr(pd,lo,hi),'signmid',sp.sign(pd.subs(x,(lo+hi)/2)),flush=True)
 # check all u_i positivity
 badu=[]
 for i in range(n):
  vals=[r[i] for r in us]; du,cu=g.degcheck(xs,vals,36); pu=poly_from_mod(cu)
  if pu is None or not positive(pu,lo,hi): badu.append((i,None if pu is None else (nr(pu,lo,hi),float(sp.sign(pu.subs(x,(lo+hi)/2))))))
 print(nm,'u positivity bad',badu[:20],'count',len(badu),flush=True)
 badg=[]
 for i in range(49):
  if i in S: continue
  vals=[r[i] for r in gs]; dg,cg=g.degcheck(xs,vals,36); pg=poly_from_mod(cg)
  if pg is None or not positive(pg,lo,hi): badg.append((i,None if pg is None else (nr(pg,lo,hi),float(sp.sign(pg.subs(x,(lo+hi)/2))))))
 print(nm,'slack positivity bad',badg[:20],'count',len(badg),flush=True)