"""02_theta_primal_check.py -- build the explicit translation-invariant theta
matrix X from the Delsarte LP solution for every orbit rep and check
Tr X=1, X_edge=0, X PSD, objective=N*mu0. This certifies theta>=LP value and
resolves the discrepancy for reps (0,1,1,2),(0,1,1,3)."""
import itertools,json,math,os
import numpy as np
from scipy.optimize import linprog
P=7; D4=[s for s in itertools.product([0,1,6],repeat=4)]
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
def ck(x,H): return min(tuple((x[i]-c*H[i])%P for i in range(4)) for c in range(P))
def check(H):
 sd={ck(s,H):s for s in D4 if any(s)}; Sreps=[sd[k] for k in sorted(sd)]
 verts=sorted({ck(x,H) for x in itertools.product(range(P),repeat=4)}); N=len(verts); idx={v:i for i,v in enumerate(verts)}
 Hp=[k for k in itertools.product(range(P),repeat=4) if sum(k[i]*H[i] for i in range(4))%P==0]
 seen=set();pairs=[]
 for k in Hp:
  if not any(k): continue
  ng=tuple((-x)%P for x in k)
  if k in seen or ng in seen: continue
  seen.add(k);seen.add(ng);pairs.append(k)
 m=1+len(pairs); rows=[[1.0]*m]; rhs=[1.0]
 for sp in Sreps: rows.append([1.0]+[math.cos(2*math.pi*sum(pairs[j][i]*sp[i] for i in range(4))/P) for j in range(len(pairs))]); rhs.append(0.0)
 res=linprog(np.r_[-1.0,np.zeros(len(pairs))],A_eq=np.array(rows),b_eq=np.array(rhs),bounds=[(0,None)]*m,method='highs')
 x=res.x; theta=N*x[0]
 mu={(0,0,0,0):x[0]}
 for j,k in enumerate(pairs):
  ng=tuple((-a)%P for a in k); mu[k]=x[j+1]/2; mu[ng]=x[j+1]/2
 def hval(z):
  return sum(val*math.cos(2*math.pi*sum(k[t]*z[t] for t in range(4))/P) for k,val in mu.items() if val)
 hcache={z:hval(z) for z in itertools.product(range(P),repeat=4)}
 X=np.empty((N,N))
 for i,u in enumerate(verts):
  for j,v in enumerate(verts): X[i,j]=hcache[tuple((v[t]-u[t])%P for t in range(4))]/N
 ev=np.linalg.eigvalsh(X)
 A=np.zeros((N,N),dtype=bool)
 for i,u in enumerate(verts):
  for s in Sreps: A[i,idx[ck(tuple((u[t]+s[t])%P for t in range(4)),H)]]=True
 return {'theta_LP':float(theta),'X_objective':float(X.sum()),'trace':float(np.trace(X)),
   'X_eig_min':float(ev.min()),'X_eig_max':float(ev.max()),'max_abs_X_on_edges':float(np.max(np.abs(X[A]))) if A.any() else 0.0,
   'mu_min':float(min(x)),'sum_mu':float(sum(mu.values())),'edge_zero_residual':float(np.max(np.abs(X[A]))) if A.any() else 0.0}
if __name__=='__main__':
 reps=[[0,0,1,2],[0,1,1,2],[0,1,1,3],[0,1,2,3],[1,1,1,2],[1,1,1,3],[1,1,2,2],[1,1,2,3]]
 out={}
 for r in reps:
  v=check(tuple(r)); out[''.join(map(str,r))]=v; print(r,v,flush=True)
 with open(os.path.join(OUT,'02_theta_primal_check.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote',os.path.join(OUT,'02_theta_primal_check.json'))
