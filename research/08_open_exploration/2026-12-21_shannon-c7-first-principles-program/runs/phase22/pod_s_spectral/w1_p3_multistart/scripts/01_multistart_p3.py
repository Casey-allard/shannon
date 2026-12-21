"""01_multistart_p3.py -- broad multistart search for L_C0*(p)<0 or R_full<=0 on P3.
C0*=0.404881748688 (w4). L=1-lnC0-Cfull/C0-target. Analytic grad used for SLSQP.
"""
import itertools,json,math,os,sys,time
import numpy as np
from scipy.optimize import linprog,minimize
from scipy.linalg import null_space
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import q_lib as q, jfull_lib as jf
P=7; C0=0.404881748688; N=343
def build_face():
 xs=list(itertools.product(range(7),repeat=3)); Bset=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(Bset,repeat=3):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(3))/7 for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 Aeq=np.vstack([np.ones(N),np.array(rows)]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0; B=null_space(Aeq)
 Hidx=[i for i,x in enumerate(xs) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(N); pH[Hidx]=1/49
 return xs,Aeq,beq,B,pH
def main():
 t0=time.time(); xs,Aeq,beq,B,pH=build_face(); uniform=np.ones(N)/N
 W3,_,_,_=jf.BUILD(); M=jf.M; m3=jf.M
 rng=np.random.default_rng(20261222)
 def val(p): return float(q.Q3(p,C0)['Q_over_m2'])
 def valgrad(p):
  r=q.Q3(p,C0,need_grad=True); return float(r['Q_over_m2']), r['grad_Q']/(M*M)
 out={'C0star':C0,'known_H_L':val(pH),'known_uniform_L':val(uniform)}
 best=(val(pH),pH.copy(),'H')
 def consider(v,p,tag):
  nonlocal best
  feasible = np.all(p>=-1e-8) and abs(float(p.sum())-1.0)<1e-8 and float(np.max(np.abs(Aeq@p-beq)))<1e-8 and float(np.max(np.abs(W3@p-M)))<1e-8 and np.isfinite(v)
  if feasible and v<best[0]-1e-14: best=(v,p.copy(),tag)
 # 1. LP vertex sampling
 t=time.time(); verts=[]; cost_kinds={}
 def addcost(c,kind):
  res=linprog(c,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method='highs')
  if not res.success: return
  p=np.where(res.x<1e-11,0,res.x); p/=p.sum(); v=val(p); sup=int(np.sum(p>1e-9)); verts.append((v,sup,p.copy(),kind)); consider(v,p,'vertex_'+kind)
 # random dense
 for k in range(60): addcost(rng.normal(size=N),'dense')
 # sparse costs, supports 1..12
 for k in range(50):
  supp=rng.choice(N,size=int(rng.integers(1,13)),replace=False); c=np.zeros(N); c[supp]=rng.normal(size=len(supp)); addcost(c,'sparse')
 # coordinate +/- objectives
 for k in range(20):
  c=np.zeros(N); c[int(rng.integers(0,N))]=rng.choice([-1.0,1.0]); addcost(c,'coord')
 # gradients at H, uniform, pstar-ish: addcost directly from analytic grad
 for nm,p in [('H',pH),('uniform',uniform)]:
  vv,g=valgrad(p); addcost(g,'grad_'+nm); addcost(-g,'grad_'+nm)
 out['vertices']={'n':len(verts),'min_L':min(z[0] for z in verts),'max_L':max(z[0] for z in verts),'min_L_vertex':min(z[0] for z in verts),'min_L_support':min(z[1] for z in verts if z[0]==min(z[0] for z in verts)),'min_support_seen':min(z[1] for z in verts),'supports_small':sorted([(z[1],z[0],z[3]) for z in verts])[:10],'seconds':round(time.time()-t,2)}
 print('vertices',out['vertices'],flush=True)
 # 2. random mixtures of H,uniform,selected vertices
 mix=[]
 pool=[pH,uniform]+[z[2] for z in sorted(verts,key=lambda z:z[0])[:8]]+[z[2] for z in verts if z[1]<=10][:8]
 for k in range(100):
  idx=rng.choice(len(pool),size=int(rng.integers(2,min(5,len(pool))+1)),replace=False); w=rng.dirichlet(np.ones(len(idx))); p=sum(w[j]*pool[idx[j]] for j in range(len(idx))); v=val(p); mix.append((v,k)); consider(v,p,'mixture')
 out['mixtures']={'n':len(mix),'min_L':min(mix),'max_L':max(mix)}
 print('mix min',min(mix),flush=True)
 # 3. perturbation scans near H toward random vertices / mixtures
 scan=[]
 for k in range(12):
  qv=verts[int(rng.integers(0,len(verts)))][2]
  for eps in [1e-4,1e-3,1e-2,0.05,0.1]:
   p=(1-eps)*pH+eps*qv; v=val(p); scan.append((v,eps,k)); consider(v,p,'Hray')
 out['H_ray_scan']={'n':len(scan),'min_L':min(scan),'max_L':max(scan)}
 print('Hray min',min(scan),flush=True)
 # 4. SLSQP multistarts
 runs=[]
 starts=[('uniform',uniform)]+[(f'H_eps{eps}',(1-eps)*pH+eps*uniform) for eps in [0.001,0.01,0.05,0.2]]+[(f'vertex{i}',verts[i][2]) for i in range(min(10,len(verts)))]+[(f'mix{i}',pool[i%len(pool)]) for i in range(5)]
 def solve(start):
  cache={'k':None,'v':None,'g':None}
  def ev(z):
   key=z.tobytes()
   if cache['k']!=key:
    p=pH+B@z; v,g=valgrad(p); cache.update(k=key,v=v,g=g)
   return cache
  cons={'type':'ineq','fun':lambda z: pH+B@z,'jac':lambda z:B}
  res=minimize(lambda z: ev(z)['v'], B.T@(start-pH), jac=lambda z: B.T@ev(z)['g'], method='SLSQP',constraints=[cons],options={'maxiter':60,'ftol':1e-11,'disp':False})
  p=pH+B@res.x; v=val(p); return v,p,res
 for k,(nm,st) in enumerate(starts):
  t=time.time(); v,p,res=solve(st); runs.append({'name':nm,'success':bool(res.success),'status':int(res.status),'nit':int(res.nit),'L':v,'p_min':float(p.min()),'p_max':float(p.max()),'seconds':round(time.time()-t,2)}); consider(v,p,'SLSQP_'+nm)
  print('SLSQP',nm,runs[-1],flush=True)
 out['slsqp']={'n':len(runs),'min_L':min(z['L'] for z in runs),'runs':runs}
 # best point verify
 vbest,pbest,tag=best
 out['best']={'L':float(vbest),'tag':tag,'min_p':float(pbest.min()),'max_p':float(pbest.max()),'sum_p':float(pbest.sum()),'Aeq_residual':float(np.max(np.abs(Aeq@pbest-beq))),'Wp_minus_m1_residual':float(np.max(np.abs(W3@pbest-M))),'support_le1e-9':int(np.sum(pbest>1e-9)),'R_full':float(-math.log(q.stats3(pbest)['Cfull'])-q.stats3(pbest)['target'])}
 np.save(os.path.join(OUT,'best_p.npy'),pbest)
 out['negative_found']=bool(vbest<0); out['seconds_total']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'01_multistart_p3.json'),'w') as f: json.dump(out,f,indent=1)
 print('BEST',out['best'],'negative',out['negative_found'],'total',out['seconds_total']); print('wrote')
if __name__=='__main__': main()
