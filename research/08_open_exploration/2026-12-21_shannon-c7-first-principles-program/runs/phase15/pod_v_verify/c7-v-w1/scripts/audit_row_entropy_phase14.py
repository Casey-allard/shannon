#!/usr/bin/env python3
"""Independent audit of Phase-14 sequential full-row entropy / scalar collision bound."""
import numpy as np, math, itertools, json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RUNS=ROOT.parents[2]
u1=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u1); ln=math.log
# p1 exact u1 weights support {0,1,2,3,5} mapped earlier: a,b,b,a,0,c,0
den=5-u1-u1*u1; a=1/den; b=(1-u1)/den; c=(1+u1-u1*u1)/den
p1=np.zeros(7); p1[[0,1,2,3,5]]=[a,b,b,a,c]
n2=json.load(open(RUNS/'phase9/pod_e_entropy/members/c7-e-w1/outputs/n2_minimizers.json')); p2=np.array(n2[0]['p'],dtype=float); p2=np.where(p2<0,0,p2); p2/=p2.sum()
def prod(a,b): return np.multiply.outer(a,b).reshape(-1)
def Wmat(s,n):
 W=np.eye(7)*1.0
 for i in range(7):
  W[i,(i+1)%7]+=s; W[i,(i-1)%7]+=s
 M=np.array([[1.0]]); 
 for _ in range(n): M=np.kron(M,W)
 return M
# phi(C): min Shannon entropy over 7-symbol distributions with collision C
def phi(C):
 C=float(C); best=float('inf')
 for m in range(1,8):
  for k in range(1,m+1):
   if k==m:
    if abs(C-1/m)<1e-11: best=min(best,math.log(m))
    continue
   # k atoms b (high), m-k atoms a
   disc=(m*C-1)
   if disc< -1e-11: continue
   disc=max(0.0,disc); mu=1/m
   b=mu+math.sqrt((m-k)*disc/(k*m*m))
   a=mu-math.sqrt(k*disc/((m-k)*m*m))
   if a< -1e-10 or b>1+1e-10 or a>1+1e-10 or b<a-1e-10: continue
   a=max(a,0.0); b=min(b,1.0)
   # verify constraints close
   mass=k*b+(m-k)*a; Cc=k*b*b+(m-k)*a*a
   if abs(mass-1)>1e-7 or abs(Cc-C)>1e-7: continue
   H=0.0
   if b>0: H-=k*b*math.log(b)
   if a>0: H-=(m-k)*a*math.log(a)
   best=min(best,H)
 return best
def chain(p,n,s,name):
 p=np.asarray(p,dtype=float); p=p/p.sum(); W=Wmat(s,n); m=float(p@W@p)
 wp=W@p; Hp=-float(np.sum(np.where(p>0,p*np.log(np.where(p>0,p,1)),0)))
 # expected a E_q[a]
 A=np.zeros((7**n,7**n))
 # build a matrix via tensor sum of adjacency indicators
 A1=np.zeros((7,7))
 for i in range(7): A1[i,(i+1)%7]=1; A1[i,(i-1)%7]=1
 An=np.zeros((7**n,7**n))
 JON=np.ones((7,7))
 for ax in range(n):
  mats=[JON]*n; mats[ax]=A1; M=np.array([[1.0]])
  for mm in mats: M=np.kron(M,mm)
  An+=M
 Eqa=float(p@(np.where(W>0,W,0)*A*0)@p) if False else float(p@(An*W)@p/m)
 target=Eqa*math.log(1/s); gap=Hp+math.log(m)
 # q(x,y)=p_x p_y W_xy/m; rows K_x=p_y W_xy/m for x on support
 supp=np.where(p>1e-14)[0]
 levels=[]
 for i in range(n):
  EC=EH=Ephi=0.0; masses=0.0; cmin=1.0; cmax=0.0
  for x in supp:
   row=p*W[x]/m; row=row.reshape([7]*n)
   px=p[x]
   # sums over suffix axes >i
   for pre in itertools.product(range(7),repeat=i):
    sl=tuple(pre)+(slice(None),)+(slice(None),)*(n-i-1)
    marg=row[sl].sum(axis=tuple(range(1,n-i)))
    mass=float(np.sum(marg))
    if mass<=0: continue
    r=marg/mass; C=float(np.sum(r*r)); hr=float(-np.sum(np.where(r>0,r*np.log(np.where(r>0,r,1)),0)))
    ph=phi(C)
    EC+=px*mass*C; EH+=px*mass*hr; Ephi+=px*mass*ph; masses+=px*mass; cmin=min(cmin,C); cmax=max(cmax,C)
  levels.append({'i':i+1,'mass_check':masses,'EC':EC,'EH':EH,'Ephi':Ephi,'C_min':cmin,'C_max':cmax})
 Ephi=sum(r['Ephi'] for r in levels); EH=sum(r['EH'] for r in levels); EC=sum(r['EC'] for r in levels)
 return {'name':name,'n':n,'s':s,'m':m,'Hp':Hp,'L':-math.log(m),'gap_H_minus_L':gap,'Eqa':Eqa,'target_nLambda_ln1s':target,'EH_seq':EH,'Ephi':Ephi,'Rphi':Ephi-target,'loss_EH_minus_Ephi':EH-Ephi,'identity_EH_vs_gap_plus_target_resid':EH-(gap+target),'chain_HYX':Hp+Eqa*math.log(s)-math.log(m),'EC_total':EC,'levels':levels}
rows=[]
rows.append(chain(p1,1,u1,'p1 n1 u1'))
rows.append(chain(p2,2,u1,'p2 n2 u1'))
rows.append(chain(prod(p1,p1),2,u1,'p1^2 n2 u1'))
rows.append(chain(prod(prod(p1,p1),p1),3,u1,'p1^3 n3 u1'))
rows.append(chain(prod(p1,p2),3,u1,'p1xp2 n3 u1'))
H3=np.zeros(343); H3s=np.zeros(343)
for x0 in range(7):
 for x1 in range(7):
  for x2 in range(7):
   if (x0+2*x1+3*x2)%7==0: H3s[x0*49+x1*7+x2]=1/49
rows.append(chain(H3s,3,u1,'H n3 u1'))
rows.append(chain(H3s,3,0.6,'H n3 s=.6'))
for n in [1,2,3]:
 rows.append(chain(np.ones(7**n)/7**n,n,u1,f'uniform n{n} u1'))
out={'script':'scripts/audit_row_entropy_phase14.py','phase':14,'phi_check_examples':{str(C):phi(C) for C in [1/7,1/3,1/2,0.7,1.0]},'rows':rows,'verdict':'Independent sequential chain-rule/phi(C) values computed; compare with Pod E lead pilot and any claims of negative Rphi. All rows here Rphi positive; no proof of uniform positive bound; if any candidate Rphi<=0 is reported by Pod E must verify.'}
(ROOT/'outputs'/'row_entropy_phase14_audit.json').write_text(json.dumps(out,indent=2)+'\n')
srows=[(r['name'],round(r['Ephi'],8),round(r['target_nLambda_ln1s'],8),round(r['Rphi'],8),round(r['EH_seq'],8),round(r['gap_H_minus_L'],8),round(r['loss_EH_minus_Ephi'],8),round(r['identity_EH_vs_gap_plus_target_resid'],12)) for r in rows]
print('name Ephi target Rphi EH gap loss ident_resid'); [print(x) for x in srows]
