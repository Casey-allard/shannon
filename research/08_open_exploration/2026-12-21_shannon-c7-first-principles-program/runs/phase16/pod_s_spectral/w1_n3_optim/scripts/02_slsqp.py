"""02_slsqp.py -- SLSQP on P3 at u1: p=pH+B z (B orthonormal nullspace of face
constraints, dim218), p>=0 linear constraints. Optimize R2 (smooth) and then
R_phi from starts; analytic gradients from 00_objective.py (cached per z)."""
import itertools,json,math,os,time,sys,importlib.util
import numpy as np
from scipy.optimize import minimize,linprog
from scipy.linalg import null_space
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('obj',os.path.join(HERE,'00_objective.py')); obj=importlib.util.module_from_spec(spec); spec.loader.exec_module(obj)
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'; CRP=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')

def build_face():
 xs=list(itertools.product(range(7),repeat=3)); Bset=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(Bset,repeat=3):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(3))/7 for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 Aeq=np.vstack([np.ones(343),np.array(rows)]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
 B=null_space(Aeq)
 Hidx=[i for i,x in enumerate(xs) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
 return xs,Aeq,beq,B,pH,None

def optimizer(kind,B,pH,maxiter,start,ftol=1e-9):
 cache={'key':None,'r':None}
 def ev(z):
  key=z.tobytes()
  if cache['key']!=key:
   p=pH+B@z; r=obj.objective(p,kind='both',need_grad=True)
   cache['key']=key; cache['r']=r
  return cache['r']
 def fun(z): return ev(z)[kind]
 def jac(z): return B.T@ev(z)['grad_'+('Rphi' if kind=='Rphi' else 'R2')]
 # linear inequality pH+B z >=0
 cons={'type':'ineq','fun':lambda z: pH+B@z,'jac':lambda z: B}
 z0=B.T@(start-pH)
 t=time.time(); res=minimize(fun,z0,jac=jac,method='SLSQP',constraints=[cons],options={'maxiter':maxiter,'ftol':ftol,'disp':False})
 p=pH+B@res.x
 r=obj.objective(p,need_grad=True)
 return {'kind':kind,'success':bool(res.success),'status':int(res.status),'message':str(res.message),'nit':int(res.nit),'nfev':int(res.nfev),'fun':float(res.fun),'Rphi':float(r['Rphi']),'R2':float(r['R2']),'p_min':float(p.min()),'p_max':float(p.max()),'p_sum':float(p.sum()),'seconds':round(time.time()-t,2),'p':p,'z':res.x,'gradRphi':r['grad_Rphi'],'gradR2':r['grad_R2']}

def main():
 xs,Aeq,beq,B,pH,_=build_face(); print('B shape',B.shape,flush=True)
 u1=obj.U1; den=5-u1-u1*u1; a=1/den; b=(1-u1)/den; c=(1+u1-u1*u1)/den; p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
 uniforms=np.ones(343)/343
 starts={'H_eps1e-2':0.99*pH+0.01*uniforms,'H_eps1e-3':0.999*pH+0.001*uniforms,'uniform':uniforms}
 out={'face_dim':int(B.shape[1]),'runs':[]}
 # one R2 run first (H_eps1e-2), maxiter maybe 60
 for name,start in starts.items():
  if name=='uniform': continue
  r=optimizer('R2',B,pH,60,start); rp=r.pop('p'); r.pop('z'); r.pop('gradRphi'); r.pop('gradR2'); r['name']=name; out['runs'].append(r); print('R2 run',r,flush=True)
 # best R2 result; also optimize Rphi from best p or start
 best=min([r for r in out['runs'] if r['R2'] is not None],key=lambda r:r['R2'])
 # rerun best to recover p? recompute by running again cheap? stored runs lack p; just evaluate Rphi at known? skip; use H_eps start Rphi
 rphi=optimizer('Rphi',B,pH,40,starts['H_eps1e-2']); rp=rphi.pop('p'); rphi.pop('z'); rphi.pop('gradRphi'); rphi.pop('gradR2'); rphi['name']='H_eps1e-2'; out['runs'].append(rphi); print('Rphi run',rphi,flush=True)
 with open(os.path.join(OUT,'02_slsqp.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
