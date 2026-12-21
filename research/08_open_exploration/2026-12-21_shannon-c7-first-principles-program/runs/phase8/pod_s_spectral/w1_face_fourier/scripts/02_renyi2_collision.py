"""02_renyi2_collision.py -- adaptive linear-oracle search for max collision
probability ||p||_2^2 on u1 face P_n (n=2,3), and exact hyperplane fixed point.

Run pinned python -u -B -W error.
"""
import itertools,json,math,os,time
import numpy as np
from scipy.optimize import linprog
P=7
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')

def build(n):
 xs=list(itertools.product(range(P),repeat=n)); B=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(B,repeat=n):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(n))/P for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 A=np.array(rows); Aeq=np.vstack([np.ones(len(xs)),A]); beq=np.concatenate([[1.0],np.zeros(A.shape[0])])
 return xs,Aeq,beq

def oracle(c,Aeq,beq):
 res=linprog(-c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*len(c),method='highs')
 if not res.success: return None
 p=np.where(res.x<1e-11,0,res.x); return p/p.sum()

def main():
 rng=np.random.default_rng(20261221); out={'n_results':{}}
 for n,starts in [(2,60),(3,12)]:
  xs,Aeq,beq=build(n); N=len(xs); best=(0,None,None); t=time.time()
  for s in range(starts):
   p=oracle(rng.normal(size=N),Aeq,beq)
   if p is None: continue
   for it in range(8):
    q=oracle(p,Aeq,beq)
    if q is None: break
    p=q; col=float(np.sum(p*p)); H=-sum(v*math.log(v) for v in p if v>0)
    if col>best[0]: best=(col,float(H),p.copy())
  out['n_results'][str(n)]={'starts':starts,'best_collision':best[0],'entropy_at_best':best[1],
    'support':int(np.sum(best[2]>1e-9)) if best[2] is not None else None,
    'renyi2_target':7**(-2*n/3),'below_target':best[0]<=7**(-2*n/3)+1e-12,
    'entropy_floor':(2/3)*n*math.log(7),'entropy_above_floor':(best[1] is not None and best[1]>=(2/3)*n*math.log(7)-1e-9),
    'seconds':round(time.time()-t,2)}
  print('n',n,out['n_results'][str(n)],flush=True)
 # hyperplane n=3 fixed point
 xs,Aeq,beq=build(3); N=len(xs)
 Hl=[i for i,x in enumerate(xs) if (x[0]+2*x[1]+3*x[2])%7==0]
 p0=np.zeros(N); p0[Hl]=1/len(Hl); c=np.zeros(N); c[Hl]=1.0
 q=oracle(c,Aeq,beq)
 out['hyperplane_n3']={'support':len(Hl),'collision':float(np.sum(p0*p0)),'target':7**(-2.0),
   'oracle_obj':float(q[Hl].sum()),'oracle_collision':float(np.sum(q*q)),
   'max_abs_oracle_minus_p0':float(np.max(np.abs(q-p0))),'fixed_point':bool(np.max(np.abs(q-p0))<1e-9)}
 with open(os.path.join(OUT,'02_renyi2_collision.json'),'w') as f: json.dump(out,f,indent=1)
 print(out['hyperplane_n3']); print('wrote',os.path.join(OUT,'02_renyi2_collision.json'))
if __name__=='__main__': main()
