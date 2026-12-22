#!/usr/bin/env python3
"""Phase-16 independent audit: actual E_q[Z], candidate row-collision formula, R_rep, R2, identity failure."""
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
def calc(p,n,s,name):
 p=np.asarray(p,dtype=float); p/=p.sum(); W=Wmat(s,n); m=float(p@W@p); Hp=-float(np.sum(np.where(p>0,p*np.log(np.where(p>0,p,1)),0)))
 # target via a distribution
 V=list(itertools.product(range(7),repeat=n)); supp=np.where(p>1e-15)[0]; mu=0.0
 for i in supp:
  for j in supp:
   if p[j]>0 and W[i,j]>0:
    a=sum(1 for k in range(n) if (V[i][k]-V[j][k])%7 in (1,6)); mu+=p[i]*p[j]*W[i,j]/m*a
 target=mu*math.log(1/s); gap=Hp+math.log(m)
 EZ=0.0; Erow=0.0; R2sum=0.0
 for i in supp:
  row=(p*W[i]/m).reshape([7]*n); row=row.ravel()
  Erow+=p[i]*float(np.sum(row*row))
  # DP over prefixes: probs[prefix]=p_x*P(prefix); wprod[prefix]=p_x*P(prefix)*prod_{j<i} C_j
  probs={():p[i]}; wprod={():p[i]}
  for lev in range(n):
   newp={}; neww={}
   # group prefixes by iterating
   for pre,pr in probs.items():
    sl=tuple(pre)+(slice(None),)+(slice(None),)*(n-lev-1)
    marg=row.reshape([7]*n)[sl].sum(axis=tuple(range(1,n-lev))) if n-lev-1>0 else row.reshape([7]*n)[sl]
    mass=float(np.sum(marg))
    if mass<=1e-300: continue
    r=marg/mass; C=float(np.sum(r*r)); R2sum+=pr*(-math.log(C))
    w=wprod[pre]*C
    for yi in range(7):
     if r[yi]<=0: continue
     key=pre+(yi,); newp[key]=newp.get(key,0)+pr*float(r[yi]); neww[key]=neww.get(key,0)+w*float(r[yi])
   probs=newp; wprod=neww
  # after all levels, sum wprod
  EZ+=sum(wprod.values())
 R2=R2sum-target; R_rep=-math.log(EZ)-target
 return {'name':name,'n':n,'s':s,'m':m,'Hp':Hp,'gap':gap,'mu':mu,'target':target,'EZ_actual':EZ,'EZ_candidate_rowcoll':Erow,'EZ_candidate_minus_actual':Erow-EZ,'identity_holds':bool(abs(Erow-EZ)<1e-10*max(1,abs(EZ))),'R2':R2,'R_rep':R_rep,'Jensen_gap_R2_minus_Rrep':R2-R_rep,'R_rep_positive':bool(R_rep>0)}
rows=[]
rows.append(calc(p1,1,u1,'p1 n1 u1'))
rows.append(calc(p2,2,u1,'p2 n2 u1'))
rows.append(calc(prod(p1,p1),2,u1,'p1^2 n2 u1'))
rows.append(calc(prod(prod(p1,p1),p1),3,u1,'p1^3 n3 u1'))
rows.append(calc(prod(p1,p2),3,u1,'p1xp2 n3 u1'))
H=np.zeros(343)
for x0 in range(7):
 for x1 in range(7):
  for x2 in range(7):
   if (x0+2*x1+3*x2)%7==0:H[x0*49+x1*7+x2]=1/49
rows.append(calc(H,3,u1,'H n3 u1'))
rows.append(calc(H,3,0.6,'H n3 s=.6'))
for n in [1,2,3]: rows.append(calc(np.ones(7**n)/7**n,n,u1,f'uniform n{n} u1'))
# HxH via factor: E Z multiplicative? EZ_HH = EZ_H^2; R2 additive, target doubles; Rrep additive
Hrow=[r for r in rows if r['name']=='H n3 u1'][0]
HxH={'name':'HxH n6 u1','n':6,'s':u1,'EZ_actual_from_H_factor':Hrow['EZ_actual']**2,'EZ_candidate_rowcoll_from_H_factor':Hrow['EZ_candidate_rowcoll']**2,'R2':2*Hrow['R2'],'R_rep_from_H_factor':-math.log(Hrow['EZ_actual']**2)-2*Hrow['target'],'Jensen_gap':2*Hrow['R2']-(-math.log(Hrow['EZ_actual']**2)-2*Hrow['target']),'R_rep_positive':bool((-math.log(Hrow['EZ_actual']**2)-2*Hrow['target'])>0)}
out={'script':'scripts/audit_rrep_phase16.py','phase':16,'rows':rows,'HxH_n6_factorization':HxH,'verdict':'Actual E[Z] = E_q[prod_i C_i] computed by prefix DP; candidate m^-2 sum p_x p_y^2 W_xy^2 equals E[x] row collision sum K_x(y)^2. Identity fails at p2 (see own numbers); R_rep=-ln EZ-target <= R2 by Jensen; R2<=Rphi? (Rphi>=R2). Pilot R_rep values checked; all positive in tested points; no proof of uniform positivity; HxH R_rep additive by tensor factorization.'}
(ROOT/'outputs'/'rrep_phase16_audit.json').write_text(json.dumps(out,indent=2)+'\n')
for r in rows: print(r['name'],'EZ',round(r['EZ_actual'],9),'cand',round(r['EZ_candidate_rowcoll'],9),'diff',round(r['EZ_candidate_minus_actual'],9),'R_rep',round(r['R_rep'],8),'R2',round(r['R2'],8),'Jgap',round(r['Jensen_gap_R2_minus_Rrep'],8),'identity',r['identity_holds'])
print('HxH',HxH)
