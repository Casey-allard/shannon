#!/usr/bin/env python3
"""First-order feasible tangent cone LP at p2 for Q_C0* (boundary support21)."""
import itertools,json,math,os,sys
import numpy as np
from scipy.optimize import linprog
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0,os.path.join(HERE,'scripts'))
import seq_lib as S
P=7;N=49;C0=.4048817698891116;U=S.U1;m2=S.TH**(-2);LOG=math.log(1/U);W2=S.build_W(2);AE2=S.build_Aexp(2);M2=m2*m2
pts=list(itertools.product(range(P),repeat=2));rows=[np.ones(N)];seen=set()
for xi in itertools.product([0,1,2,5,6],repeat=2):
 if all(z==0 for z in xi):continue
 neg=tuple((-z)%P for z in xi)
 if xi in seen or neg in seen:continue
 seen.add(xi);seen.add(neg);ang=np.array([2*math.pi*sum(xi[i]*x[i] for i in range(2))/P for x in pts]);rows.append(np.cos(ang));rows.append(np.sin(ang))
A=np.array(rows);b=np.r_[1.,np.zeros(len(rows)-1)]
with open(os.path.join(HERE,'..','..','..','phase8','pod_s_spectral','w3_extreme_face','outputs','01_face_sampling.json')) as f:d=json.load(f)
p=np.array(d['n2']['best_p'])
gB=np.sum((p[None,:]**2)*W2**2,axis=1)+2*p*np.sum(p[:,None]*W2**2,axis=0);gSa=2*np.sum(p[None,:]*W2*AE2,axis=1)
g=-(1/C0)*gB/M2-LOG/m2*gSa
Sidx=np.nonzero(p>1e-12)[0];Oidx=np.nonzero(p<=1e-12)[0]
lb=np.full(N,-1.);ub=np.ones(N);lb[Oidx]=0.;row=np.zeros(N);row[Oidx]=1
Aeq=np.vstack([A,row[None,:]]);beq=np.r_[np.zeros(A.shape[0]),1.]
res=linprog(g,A_eq=Aeq,b_eq=beq,bounds=list(zip(lb,ub)),method='highs')
out={'support':int(len(Sidx)),'min_grad_dot_d_feasible':float(res.fun) if res.success else None,'LP_success':bool(res.success),'first_order_local_min':bool(res.success and res.fun>0),'note':'normalized feasible tangent cone d in ker A, d_out>=0, sum_out d=1'}
with open(os.path.join(HERE,'outputs','02_p2_cone.json'),'w') as f:
 json.dump(out,f,indent=2)
print(json.dumps(out,indent=2))
