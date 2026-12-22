#!/usr/bin/env python3
"""Phase-15 audit support-size bound Sgap and inequality EH>=E L(a)."""
import numpy as np, math, itertools, json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]; ln=math.log
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1)
den=5-u1-u1*u1; a1=1/den; b1=(1-u1)/den; c1=(1+u1-u1*u1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a1,b1,b1,a1,c1]
n2=json.load(open(RUNS/'phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json')); p2=np.array(n2[0]['p'],dtype=float); p2=np.where(p2<0,0,p2); p2/=p2.sum()
def prod(a,b): return np.multiply.outer(a,b).reshape(-1)
def Wmat(s,n):
 W=np.eye(7)
 for i in range(7): W[i,(i+1)%7]+=s; W[i,(i-1)%7]+=s
 M=np.array([[1.0]])
 for _ in range(n): M=np.kron(M,W)
 return M
def a_metrics(p,n,s,name):
 p=np.asarray(p,dtype=float); p/=p.sum(); W=Wmat(s,n); m=float(p@W@p); q=np.outer(p,p)*W/m; Hp=-float(np.sum(np.where(p>0,p*np.log(np.where(p>0,p,1)),0)))
 # a(x,y)=# coordinates diff±1; enumerate x,y support
 supp=np.where(p>1e-15)[0]; V=list(itertools.product(range(7),repeat=n)); dist=np.zeros(n+1); EHjoint=0.0; Hq=0.0
 # compute q entropy H(Y|X)=H(q)-H(p)
 qnz=q[q>0]; Hq=-float(np.sum(qnz*np.log(qnz))); EH=Hq-Hp
 for i in supp:
  for j in supp:
   if q[i,j]<=0: continue
   x=V[i]; y=V[j]; aa=sum(1 for k in range(n) if (x[k]-y[k])%7 in (1,6)); dist[aa]+=q[i,j]
 mu=float(np.sum(np.arange(n+1)*dist)); EL=float(sum(dist[k]*(math.log(math.comb(n,k)) if k>0 else 0.0)+dist[k]*k*math.log(2) for k in range(n+1)))
 target=mu*math.log(1/s); Sgap=EL-target; kappa=math.log(2)-math.log(1/u1)
 return {'name':name,'n':n,'s':s,'m':m,'a_distribution':dist.tolist(),'mu_Ea':mu,'Lambda':mu/n,'EL':EL,'target':target,'Sgap':Sgap,'Sgap_minus_kappa_mu':Sgap-kappa*mu,'EH':EH,'EH_minus_EL':EH-EL,'EH_ge_EL':EH>=EL-1e-12,'gap_HminusL':Hp+math.log(m),'Sgap_ge_0':Sgap>=0}
rows=[]
rows.append(a_metrics(p1,1,u1,'p1 n1 u1'))
rows.append(a_metrics(p2,2,u1,'p2 n2 u1'))
rows.append(a_metrics(prod(p1,p1),2,u1,'p1^2 n2 u1'))
rows.append(a_metrics(prod(prod(p1,p1),p1),3,u1,'p1^3 n3 u1'))
rows.append(a_metrics(prod(p1,p2),3,u1,'p1xp2 n3 u1'))
H=np.zeros(343)
for x0 in range(7):
 for x1 in range(7):
  for x2 in range(7):
   if (x0+2*x1+3*x2)%7==0:H[x0*49+x1*7+x2]=1/49
rows.append(a_metrics(H,3,u1,'H n3 u1'))
rows.append(a_metrics(H,3,0.6,'H n3 s=.6'))
for n in [1,2,3]: rows.append(a_metrics(np.ones(7**n)/7**n,n,u1,f'uniform n{n} u1'))
# synthetic refutation of general EH>=EL: n=3, X constant, a uniform0,1,2, Y deterministic given a
n=3; ELsyn=sum(math.log(math.comb(n,k))+k*math.log(2) for k in [0,1,2])/3; Hsyn=math.log(3); p_a=[1/3]*3
# HxH n=6 via tensor factorization: q_a convolution of H a-dist; EH adds; gap adds
Hrow=[r for r in rows if r['name']=='H n3 u1'][0]
qd=Hrow['a_distribution']; p0,p3=qd[0],qd[3]
qa6={0:p0*p0,3:2*p0*p3,6:p3*p3}
EL6=sum(qa6[a]*(math.log(math.comb(6,a))+a*math.log(2)) for a in qa6)
EH6=2*Hrow['EH']; mu6=2*Hrow['mu_Ea']; target6=mu6*math.log(1/u1); Sgap6=EL6-target6; gap6=2*Hrow['gap_HminusL']
HxH={'name':'HxH n6 u1','n':6,'s':u1,'mu_Ea':mu6,'EL':EL6,'target':target6,'Sgap':Sgap6,'EH':EH6,'EH_minus_EL':EH6-EL6,'EH_ge_EL':EH6>=EL6-1e-12,'gap_HminusL':gap6,'Sgap_le_gap':Sgap6<=gap6,'support_bound_holds':EH6>=EL6-1e-12}
out={'script':'scripts/audit_support_bound_phase15.py','phase':15,'kappa':math.log(2)-math.log(1/u1),'rows':rows,'HxH_n6_global_counterexample':HxH,'pilot_EH_ge_EL_all':all(r['EH_ge_EL'] for r in rows),'min_Sgap_row':min(rows,key=lambda r:r['Sgap']),'synthetic_general_counterexample':{'n':n,'description':'X constant; a uniform on {0,1,2}; Y deterministic given a (so H(Y|X)=ln3 while support upper bound EL(a) averages ln C(3,a)+a ln2)','EL':ELsyn,'EH':Hsyn,'EL_gt_EH':ELsyn>Hsyn,'note':'General claim H(Y|X)>=E[L(a)] is FALSE: conditioning reduces entropy H(Y|X)>=H(Y|X,a), but H(Y|X,a)<=E L(a) is an upper bound, not lower. EL is expected log support size; deterministic Y within each a-class gives EH=H(a)<EL. Actual q pilot points may still satisfy EH>=EL numerically (check). Proof relying on EH>=EL general invalid; Sgap positivity empirical/unproved, Sgap>=kappa*mu uses EL>=mu ln2 true but does not by itself lower bound H(Y|X).'}}
(ROOT/'outputs'/'support_bound_phase15_audit.json').write_text(json.dumps(out,indent=2)+'\n')
for r in rows: print(r['name'],'mu',round(r['mu_Ea'],6),'EL',round(r['EL'],6),'target',round(r['target'],6),'Sgap',round(r['Sgap'],6),'EH',round(r['EH'],6),'EH>=EL?',r['EH_ge_EL'],'EH-EL',round(r['EH_minus_EL'],6),'Sgap-kmu',round(r['Sgap_minus_kappa_mu'],8))
print('synthetic',ELsyn,Hsyn,ELsyn>Hsyn)
print('pilot EH>=EL all?',all(r['EH_ge_EL'] for r in rows)); print('HxH',HxH)
