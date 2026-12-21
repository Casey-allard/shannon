"""01_assemble_handelman.py -- restricted degree-3 Handelman LP for
L_C0*(p)=Q/m^2 on P3, using only orbit sums whose monomial exponent pattern
appears in L: constant, degree2 pair orbits, degree3 p_i^3, degree3 p_j^2 p_i.
(FULL 586-orbit basis includes 545 additional distinct-triple orbits; this is
the natural sparse sub-ansatz; report if infeasible on it.)"""
import itertools,json,math,os,sys,time
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import null_space
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import q_lib as q, jfull_lib as jf
P=7; C0=0.404881748688
def group_maps():
 pts=list(itertools.product(range(P),repeat=3)); idx={x:i for i,x in enumerate(pts)}; N=343
 maps=[]
 for perm in itertools.permutations(range(3)):
  for sg in itertools.product([1,-1],repeat=3):
   lin=np.array([idx[(sg[0]*pts[i][perm[0]]%P, sg[1]*pts[i][perm[1]]%P, sg[2]*pts[i][perm[2]]%P)] for i in range(N)],dtype=np.int16)
   for tr in pts:
    maps.append(np.array([idx[((pts[int(lin[i])][0]+tr[0])%P,(pts[int(lin[i])][1]+tr[1])%P,(pts[int(lin[i])][2]+tr[2])%P)] for i in range(N)],dtype=np.int16))
 return pts,np.array(maps,dtype=np.int16)
def orbits_pairs(maps):
 N=343; unseen=set((i,j) for i in range(N) for j in range(N)); orbs=[]
 while unseen:
  a,b=next(iter(unseen)); pairs=list(zip(maps[:,a].tolist(),maps[:,b].tolist())); orb=set(pairs); orbs.append((a,b,pairs)); unseen-=orb
 return orbs
def face():
 xs=list(itertools.product(range(7),repeat=3)); Bset=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(Bset,repeat=3):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(3))/7 for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 Aeq=np.vstack([np.ones(343),np.array(rows)]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0; B=null_space(Aeq)
 Hidx=[i for i,x in enumerate(xs) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
 return Aeq,beq,B,pH
def main():
 t=time.time(); pts,maps=group_maps(); orbs=orbits_pairs(maps); print('pair orbits',len(orbs),'time',time.time()-t,flush=True)
 diag=None; off=[]
 for a,b,pairs in orbs:
  if a==b: diag=pairs
  else: off.append((a,b,pairs))
 print('diag pairs',len(diag),'off orbits',len(off),flush=True)
 # unordered pair orbits from off ordered orbits
 uniqu={}
 for a,b,pairs in off:
  us=tuple(sorted(set(tuple(sorted(pr)) for pr in pairs)))
  uniqu[us]=(a,b)
 unord=list(uniqu.items()); print('unordered off pair orbits',len(unord),flush=True)
 # build pair arrays
 diag_i=np.array([p[0] for p in diag],dtype=np.int64)
 off_unord=[(np.array([pr[0] for pr in us]),np.array([pr[1] for pr in us])) for us,_ in unord]
 # ordered off arrays: pair=(j,i) repeated index j first? ordered orbit list pairs from representative (a,b); monomial p^{(a,b)}? use p[j]^2 p[i] on ordered pair (j,i)
 off_ord=[(np.array([pair[0] for pair in pairs]),np.array([pair[1] for pair in pairs])) for a,b,pairs in off]
 Aeq,beq,B,pH=face(); print('B',B.shape)
 def sums(p):
  # returns [1, deg2 diag + 19 off, type3, type21 19]
  vals=[1.0]
  vals.append(float(np.sum(p[diag_i]*p[diag_i])))
  for ii,jj in off_unord: vals.append(float(np.sum(p[ii]*p[jj])))
  vals.append(float(np.sum(p*p*p)))
  for jj,ii in off_ord: vals.append(float(np.sum(p[jj]*p[jj]*p[ii])))
  return np.array(vals)
 rng=np.random.default_rng(20261221)
 def sample(M,scale=0.05):
  A=[]; b=[]
  for _ in range(M):
   z=rng.normal(size=218)*scale; p=pH+B@z
   A.append(sums(p)); b.append(q.Q3(p,C0)['Q_over_m2'])
  return np.array(A),np.array(b)
 M=300; Atr,btr=sample(M); print('Atr',Atr.shape,'rank',np.linalg.matrix_rank(Atr,tol=1e-9),'time',time.time()-t,flush=True)
 Ate,bte=sample(150); print('Ate',Ate.shape)
 # LP feasibility A c=b, c>=0
 t2=time.time(); res=linprog(np.zeros(41),A_eq=Atr,b_eq=btr,bounds=[(0,None)]*41,method='highs')
 print('LP status',res.status,res.message,'time',time.time()-t2,flush=True)
 out={'C0star':C0,'n_vars_restricted':41,'basis':'const(1)+deg2 pair orbits(20)+deg3 p_i^3(1)+deg3 p_j^2 p_i offdiag ordered pair orbits(19)','n_pair_orbits':len(orbs),'n_off_unordered':len(unord),'n_off_ordered':len(off),'M_train':M,'M_test':150,'train_rank':int(np.linalg.matrix_rank(Atr,tol=1e-9))}
 out['LP']={'success':bool(res.success),'status':int(res.status),'message':str(res.message)}
 if res.success:
  c=res.x; rtr=float(np.max(np.abs(Atr@c-btr))); rte=float(np.max(np.abs(Ate@c-bte)))
  out['certificate_candidate']={'max_train_residual':rtr,'max_test_residual':rte,'c_nonzero_count':int(np.sum(c>1e-10)),'c_max':float(c.max())}
  out['c']=c.tolist()
  print('FEASIBLE residuals',rtr,rte,'nonzero',out['certificate_candidate']['c_nonzero_count'],flush=True)
  # try rational reconstruct simple
  from fractions import Fraction
  cr=[Fraction(float(x)).limit_denominator(1000000) for x in c]
  # evaluate residuals in float
  cf=np.array([float(x) for x in cr]); out['rational_candidate']={'max_train_residual':float(np.max(np.abs(Atr@cf-btr))),'max_test_residual':float(np.max(np.abs(Ate@cf-bte))),'c_rational':[str(x) for x in cr]}
  print('rational residual',out['rational_candidate']['max_train_residual'],out['rational_candidate']['max_test_residual'],flush=True)
 else:
  # dual marginals available in res.eqlin.marginals?
  try:
   y=np.asarray(res.eqlin.marginals); out['dual']={'y_norm2':float(y@y),'y_min':float(y.min())}
  except Exception as e: out['dual_error']=str(e)
 out['seconds']=round(time.time()-t,2)
 with open(os.path.join(OUT,'01_handelman_lp.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
