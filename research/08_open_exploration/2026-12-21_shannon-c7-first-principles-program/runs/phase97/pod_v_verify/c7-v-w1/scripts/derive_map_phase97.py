#!/usr/bin/env python3
"""Independently derive H_A maps from actual n21/n12 coset rows, exact q vectors/fixed points; verify recurrence formula map; print asymptotic per-length slopes (recurrence-only)."""
import pickle,gzip,json,time,math
from decimal import Decimal,getcontext
from pathlib import Path
import numpy as np
getcontext().prec=200
P=Path('outputs');root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';U=Decimal(1)/(Decimal(2)*Decimal(str(math.cos(math.pi/7))))
# exact u via high precision cos? math cos limited float; use phase87 own constant? read from source or compute Decimal pi? use known exact Decimal from phase96 closure tokens maybe
import sys;sys.path.insert(0,'scripts');import own_exact_n9_phase87 as ex9
U=ex9.U;LN1U=ex9.LN1U
D30,W30=pickle.load(gzip.open(root+'/runs/phase94/pod_v_verify/c7-v-w1/outputs/own_n30_candidate_D_phase94.pkl.gz','rb'))
D33,W33=pickle.load(gzip.open(root+'/runs/phase95/pod_v_verify/c7-v-w1/outputs/own_n33_candidate_D_phase95.pkl.gz','rb'))
def extract(D,W,prefix_cols,keycol,targets,n):
 prefs=list({tuple(int(v) for v in row) for row in D[:,:prefix_cols]});rep={s:next(p for p in prefs if p[keycol]==s) for s in targets};out={}
 for s,nm in targets.items():
  a=np.array(rep[s],dtype=np.int8);mask=np.all(D[:,:prefix_cols]==a,axis=1);X=D[mask,prefix_cols:];wt=W[mask]-int(np.count_nonzero(a));out[nm]=(X,wt);print('coset',n,nm,'size',len(X),'Z',str(sum(U**int(x) for x in wt))[:60],flush=True)
 return out
c21=extract(D30,W30,9,5,{0:'zero',1:'plus'},21);c12=extract(D33,W33,21,10,{0:'zero',-1:'plus'},12)
def qvec(X,wt,n):
 z=[U**int(w) for w in wt];Z=sum(z);q=[]
 for k in range(n):
  num=sum(z[i] for i in range(len(X)) if X[i,k]!=0);q.append(num/Z)
 return q,Z
Q={}
for Aname,cs,n in [('n21',c21,21),('n12',c12,12)]:
 q0,Z0=qvec(*cs['zero'],n);qt,Zt=qvec(*cs['plus'],n);assert abs(Z0-Zt)<Decimal('1e-185');Q[Aname]={'q0':q0,'qt':qt,'Z':Z0};print(Aname,'Z',str(Z0)[:70]);print(' q0',[str(x)[:25] for x in q0]);print(' qt',[str(x)[:25] for x in qt]);print(' q0 max',max(q0),'arg',int(np.argmax([float(x) for x in q0])),'qt max',max(qt),'arg',int(np.argmax([float(x) for x in qt])),flush=True)
# H maps/fixed points
out={'precision':200,'A':{},'atoms':{}}
for Aname in ['n21','n12']:
 qs=Q[Aname];q0=qs['q0'];qt=qs['qt'];n=len(q0)
 # roots p_k=q0/(1-qt+q0), condition slope each line; check H(p)=max(p,Ls)
 roots=[]
 for k in range(n):
  den=1-qt[k]+q0[k];p=q0[k]/den if den!=0 else Decimal('inf');roots.append((k,p,q0[k],qt[k],qt[k]-q0[k]))
 kmax=max(roots,key=lambda x:x[1]);pstar=kmax[1]
 # check all lines L_k(p*)<=p*, slopes negative (so H(p)>p for p<p*), H(p*)=p*
 vals=[(1-pstar)*q0[k]+pstar*qt[k] for k in range(n)];viol=[(k,str(vals[k]-pstar)[:30]) for k in range(n) if vals[k]>pstar+Decimal('1e-180')]
 slopes_neg=all(qt[k]-q0[k]-1<0 for k in range(n))
 print(Aname,'pstar',str(pstar)[:100],'coord',kmax[0],'viol',viol[:2],'slopes_neg',slopes_neg,flush=True)
 # iterate from selected p values
 def H(p):return max(p,max((1-p)*q0[k]+p*qt[k] for k in range(n)))
 it={}
 for p0 in ['0.254749','0.386131','0.453888','0.481912','0.496853','0.510190','0.522738']:
  p=Decimal(p0);hist=[]
  for _ in range(30):p=H(p);hist.append(str(p)[:35])
  it[p0]=hist[-1]
 out['A'][Aname]={'q0':[str(x) for x in q0],'qt':[str(x) for x in qt],'Z':str(qs['Z']),'pstar':str(pstar),'pstar_coord':kmax[0],'roots':[(k,str(p),str(q0k),str(qtk)) for k,p,q0k,qtk,_ in roots],'all_slopes_negative':slopes_neg,'fixed_point_check_viol':viol,'iteration_samples':it}
# atoms exact R,pmax from Phase96 w2 receipt
w2=json.load(open('outputs/source_w2_recursive_closure_exact180.json'));print('atoms w2 keys',w2['atoms'].keys());
for k,r in w2['atoms'].items():
 out['atoms'][k]={'R':r['R'],'pmax':r['pmax'],'rank':r.get('rank'),'D':r.get('D')}
# asymptotic recurrence slopes: F2 step A length nA cost R_A0 - delta_A*pstar
for Aname in ['n21','n12']:
 qs=Q[Aname];pstar=Decimal(out['A'][Aname]['pstar']);# delta from Phase96 exact receipt? use own coset Rphi values from prior phase receipts or w2 deltas
 # load own phase95 exact coset Rphi? n21 own_n30 exact file not copied; read root
 if Aname=='n21':r=json.load(open(root+'/runs/phase94/pod_v_verify/c7-v-w1/outputs/own_n30_candidate_exact_phase94.json'));ce=r.get('coset_exact_Rphi');print('n21 ce keys',ce.keys() if ce else None);R0=Decimal(ce['0']);Rt=Decimal(ce['1'])
 else:r=json.load(open(root+'/runs/phase95/pod_v_verify/c7-v-w1/outputs/own_n33_candidate_exact_phase95.json'));ce=r.get('coset_exact_Rphi');print('n12 ce keys',ce.keys() if ce else None);R0=Decimal(ce['0']);Rt=Decimal(ce['1'])
 delta=R0-Rt;cost=R0-delta*pstar;n=21 if Aname=='n21' else 12;print('ASY',Aname,'R0',str(R0)[:60],'delta',str(delta)[:50],'cost',str(cost)[:70],'rate',str(cost/n)[:70],'pstar',str(pstar)[:60],flush=True);out['A'][Aname]['R0']=str(R0);out['A'][Aname]['delta']=str(delta);out['A'][Aname]['tower_step_cost']=str(cost);out['A'][Aname]['tower_rate_per_length']=str(cost/n)
json.dump(out,open(P/'own_map_fixedpoints_phase97.json','w'),indent=1)
