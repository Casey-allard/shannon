"""01_face_points.py -- evaluate R_phi,R2 at known u1 P3 points and random
face vertices/mixtures; build face nullspace basis."""
import itertools,json,math,os,time,importlib.util
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import null_space
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('obj',os.path.join(HERE,'00_objective.py')); obj=importlib.util.module_from_spec(spec); spec.loader.exec_module(obj)
ROOT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon'; CRP=os.path.join(ROOT,'research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program')
P=7
def face_Ab():
 xs=list(itertools.product(range(7),repeat=3)); B=[0,1,2,5,6]; rows=[]
 for xi in itertools.product(B,repeat=3):
  if not any(xi): continue
  first=next(v for v in xi if v!=0)
  if first in (5,6): continue
  ang=[2*math.pi*sum(xi[k]*x[k] for k in range(3))/7 for x in xs]
  rows.append([math.cos(a) for a in ang]); rows.append([math.sin(a) for a in ang])
 Aeq=np.vstack([np.ones(len(xs)),np.array(rows)]); beq=np.zeros(Aeq.shape[0]); beq[0]=1.0
 return xs,Aeq,beq
def main():
 xs,Aeq,beq=face_Ab(); B=null_space(Aeq); print('Aeq',Aeq.shape,'B',B.shape,'rank',np.linalg.matrix_rank(Aeq))
 Hidx=[i for i,x in enumerate(xs) if (x[0]+2*x[1]+3*x[2])%7==0]; pH=np.zeros(343); pH[Hidx]=1/49
 u1=obj.U1; den=5-u1-u1*u1; a=1/den; b=(1-u1)/den; c=(1+u1-u1*u1)/den; p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
 with open(os.path.join(CRP,'runs/phase0/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json')) as f: rows=json.load(f)
 p2=np.array([r['p'] for r in rows if abs(r['s']-u1)<1e-12][0],float); p2/=p2.sum()
 points={'H':pH,'p1^3':np.kron(np.kron(p1,p1),p1),'p1xp2':np.kron(p1,p2),'uniform':np.ones(343)/343}
 print('known:')
 vals={}
 for nm,p in points.items():
  t=time.time(); r=obj.objective(p,need_grad=False); vals[nm]={'Rphi':r['Rphi'],'R2':r['R2'],'target':r['target']}; print(nm,r['Rphi'],r['R2'],'time',round(time.time()-t,2),flush=True)
 # random LP vertices
 rng=np.random.default_rng(20261221); Aeq2=np.vstack([Aeq]); verts={}
 for k in range(25):
  res=linprog(rng.normal(size=343),A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*343,method='highs')
  if res.success:
   p=np.where(res.x<1e-11,0,res.x); p/=p.sum(); verts[k]=p
 print('LP vertices',len(verts))
 # sort by entropy roughly then evaluate maybe all 25
 rec=[]
 for k,p in verts.items():
  r=obj.objective(p,need_grad=False); rec.append((r['Rphi'],r['R2'],k))
 print('random vertex Rphi min',min(rec),'max',max(rec))
 # mixtures H with uniform and with vertices
 mix=[]
 for k,p in verts.items():
  for lam in [0.05,0.2,0.5,0.8]:
   q=(1-lam)*pH+lam*p; r=obj.objective(q,need_grad=False); mix.append((r['Rphi'],r['R2'],k,lam))
 print('mixtures min Rphi',min(mix)); print('mixtures min R2',min(mix,key=lambda z:z[1]))
 out={'face_rank':int(np.linalg.matrix_rank(Aeq)),'nullity':int(B.shape[1]),'known':vals,
      'random_vertices':{'Rphi_min':min(rec),'Rphi_max':max(rec)},'mixture_min_Rphi':min(mix),'mixture_min_R2':min(mix,key=lambda z:z[1]),'n_vertices':len(verts)}
 with open(os.path.join(OUT,'01_face_points.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
