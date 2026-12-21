"""02_min_Q.py -- search P3 for Q_C0(p)<0 (n3 cubic tangent polynomial)."""
import itertools,json,math,os,sys,time
import numpy as np
from scipy.optimize import minimize,linprog
from scipy.linalg import null_space
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); sys.path.insert(0,HERE)
import q_lib as q; import jfull_lib as jf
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
def main():
 xs,Aeq,beq,B,pH=face(); CH=q.stats3(pH)['Cfull']; Cstar=0.6542492418192016  # arbitrary midpoint of H Q>=0 interval, not w4 maximin .4048817487
 u=jf.U1; den=5-u-u*u; a=1/den; b=(1-u)/den; c=(1+u-u*u)/den; p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]; p1cub=np.kron(np.kron(p1,p1),p1); uniform=np.ones(343)/343
 out={'C_H':CH,'Cstar':Cstar,'Cstar_definition':'arbitrary midpoint of H Q>=0 interval [0.402908845676,0.905589637962]; NOT w4 maximin C0*=.4048817487','runs':[],'random_vertices':{},'known':{}}
 # known at both C0
 for label,C0 in [('C_H',CH),('Cstar',Cstar)]:
  out['known'][label]={}
  for nm,p in [('H',pH),('uniform',uniform),('p1^3',p1cub)]:
   out['known'][label][nm]=q.Q3(p,C0)['Q_over_m2']
 # random vertices at C_H
 rng=np.random.default_rng(20261221); rec=[]
 for k in range(30):
  res=linprog(rng.normal(size=343),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*343,method='highs')
  if not res.success: continue
  p=np.where(res.x<1e-11,0,res.x); p/=p.sum(); v=q.Q3(p,CH)['Q_over_m2']; rec.append((v,k))
 out['random_vertices']={'C0':'C_H','min':min(rec),'max':max(rec),'n':len(rec)}
 print('random min',min(rec),flush=True)
 # SLSQP minimize Q for each C0 from uniform and random-ish H_eps
 for label,C0 in [('C_H',CH),('Cstar',Cstar)]:
  for startname,start in [('uniform',uniform),('H_eps1e-2',0.99*pH+0.01*uniform)]:
   cache={'k':None,'r':None}
   def ev(z):
    key=z.tobytes()
    if cache['k']!=key:
     p=pH+B@z; r=q.Q3(p,C0,need_grad=True); cache['r']=r; cache['k']=key
    return cache['r']
   def fun(z): return ev(z)['Q_over_m2']
   def jac(z): return B.T@ev(z)['grad_Q']/(jf.M*jf.M)
   cons={'type':'ineq','fun':lambda z: pH+B@z,'jac':lambda z:B}
   z0=B.T@(start-pH); t=time.time(); res=minimize(fun,z0,jac=jac,method='SLSQP',constraints=[cons],options={'maxiter':50,'ftol':1e-11,'disp':False})
   p=pH+B@res.x; val=q.Q3(p,C0)['Q_over_m2']
   rec2={'label':label,'start':startname,'success':bool(res.success),'status':int(res.status),'nit':int(res.nit),'min_Q_over_m2':float(val),'p_min':float(p.min()),'p_max':float(p.max()),'seconds':round(time.time()-t,2)}
   out['runs'].append(rec2); print(rec2,flush=True)
 with open(os.path.join(OUT,'02_min_Q.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
