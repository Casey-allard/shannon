"""02_optimize_jfull.py -- gradients/SLSQP for R_J,R_full over P3 at u1."""
import itertools,json,math,os,sys,time
import numpy as np
from scipy.optimize import minimize,linprog
from scipy.linalg import null_space
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import jfull_lib as jf
P=7
def face():
 xs=list(itertools.product(range(7),repeat=3)); Bset=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(Bset,repeat=3):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(3))/7 for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 Aeq=np.vstack([np.ones(343),np.array(rows)]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
 B=null_space(Aeq); Hidx=[i for i,x in enumerate(xs) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
 return xs,Aeq,beq,B,pH
def solve(kind,B,pH,start,maxiter=80):
 cache={'k':None,'r':None}
 def ev(z):
  key=z.tobytes()
  if cache['k']!=key:
   p=pH+B@z; cache['r']=jf.jfull(p,need_grad=True); cache['k']=key
  return cache['r']
 def fun(z): return ev(z)[kind]
 def jac(z): return B.T@ev(z)['grad_'+('R_J' if kind=='R_J' else 'R_full')]
 cons={'type':'ineq','fun':lambda z: pH+B@z,'jac':lambda z: B}
 z0=B.T@(start-pH); t=time.time(); res=minimize(fun,z0,jac=jac,method='SLSQP',constraints=[cons],options={'maxiter':maxiter,'ftol':1e-10,'disp':False})
 p=pH+B@res.x; r=jf.jfull(p,need_grad=False)
 return {'kind':kind,'success':bool(res.success),'status':int(res.status),'nit':int(res.nit),'fun':float(res.fun),'R_J':r['R_J'],'R_full':r['R_full'],'p_min':float(p.min()),'p_max':float(p.max()),'seconds':round(time.time()-t,2),'p':p}
def main():
 xs,Aeq,beq,B,pH=face(); u=jf.U1; uniform=np.ones(343)/343
 out={'face_dim':int(B.shape[1]),'grad_check':{},'slsqp':[],'random_vertices':{}}
 # gradient check at uniform along 2 random directions
 rng=np.random.default_rng(20261221); r0=jf.jfull(uniform,need_grad=True)
 for j in range(2):
  v=rng.normal(size=343); v/=np.linalg.norm(v); eps=1e-6
  rp=jf.jfull(uniform+eps*v,need_grad=False); rm=jf.jfull(uniform-eps*v,need_grad=False)
  out['grad_check'][str(j)]={'R_J_FD':float((rp['R_J']-rm['R_J'])/(2*eps)),'R_J_an':float(r0['grad_R_J']@v),'R_full_FD':float((rp['R_full']-rm['R_full'])/(2*eps)),'R_full_an':float(r0['grad_R_full']@v)}
 print('gradcheck',out['grad_check'],flush=True)
 for kind in ['R_J','R_full']:
  for nm,start in [('H_eps1e-2',0.99*pH+0.01*uniform),('H_eps1e-3',0.999*pH+0.001*uniform)]:
   r=solve(kind,B,pH,start); rp=r.pop('p'); r['name']=nm; r['p_after_RJ']=None; out['slsqp'].append(r); print('SLSQP',r,flush=True)
 # random LP vertices
 rec=[]; slopes=[]
 for k in range(12):
  res=linprog(rng.normal(size=343),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*343,method='highs')
  if not res.success: continue
  q=np.where(res.x<1e-11,0,res.x); q/=q.sum(); rq=jf.jfull(q,need_grad=False)
  rec.append((rq['R_J'],rq['R_full'],k))
  eps=1e-4; rmix=jf.jfull(pH+eps*(q-pH),need_grad=False); rH=jf.jfull(pH,need_grad=False)
  slopes.append(((rmix['R_J']-rH['R_J'])/eps,(rmix['R_full']-rH['R_full'])/eps,k))
 out['random_vertices']={'rows':rec,'min_RJ':min(rec,key=lambda z:z[0]),'min_Rfull':min(rec,key=lambda z:z[1]),'n':len(rec)}
 out['H_to_vertices_slopes']={'rows':slopes,'min_RJ':min(slopes,key=lambda z:z[0]),'min_Rfull':min(slopes,key=lambda z:z[1])}
 # H to uniform slopes
 rH=jf.jfull(pH,need_grad=False); eps=1e-4; ru=jf.jfull(pH+eps*(uniform-pH),need_grad=False)
 out['H_to_uniform_slopes']={'R_J':(ru['R_J']-rH['R_J'])/eps,'R_full':(ru['R_full']-rH['R_full'])/eps}
 print('random min',out['random_vertices']['min_RJ'],out['random_vertices']['min_Rfull']); print('slopes',out['H_to_vertices_slopes']['min_RJ'],out['H_to_vertices_slopes']['min_Rfull']); print('H->uniform',out['H_to_uniform_slopes'])
 with open(os.path.join(OUT,'02_optimize_jfull.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
