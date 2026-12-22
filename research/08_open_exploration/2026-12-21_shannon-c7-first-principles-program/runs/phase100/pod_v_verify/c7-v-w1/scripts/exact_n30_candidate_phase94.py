#!/usr/bin/env python3
"""Exact Decimal200 direct statistics of valid new n30 candidate D355543 natural y-first order, using actual independently built D: decompose by D9 rows and x-cosets; exact levels with own dphi; independent of worker evaluator."""
import sys,json,gzip,pickle,time,math
from decimal import Decimal,getcontext
from collections import Counter
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent));import own_exact_n9_phase87 as ex9
D0=ex9.D0;U=ex9.U;LN1U=ex9.LN1U;dphi=ex9.dphi
getcontext().prec=200
P=Path('outputs');D,wt=pickle.load(gzip.open(P/'own_n30_candidate_D_phase94.pkl.gz','rb'));print('D',D.shape,'wt',wt.shape,flush=True)
# extract cosets by representative y rows
y5=D[:,5].astype(np.int64) if False else None
# find unique y rows and x cosets by y5 groups
import numpy as np
yvals_unique,idx=np.unique(D[:,:9],axis=0,return_index=True);print('unique y',len(yvals_unique),'y5 dist',{int(v):int(c) for v,c in zip(*np.unique(yvals_unique[:,5],return_counts=True))},flush=True)
reps={0:yvals_unique[np.where(yvals_unique[:,5]==0)[0][0]],1:yvals_unique[np.where(yvals_unique[:,5]==1)[0][0]],-1:yvals_unique[np.where(yvals_unique[:,5]==-1)[0][0]]}
cosets={}
for key,y in reps.items():
 mask=np.all(D[:,:9]==y,axis=1);X=D[mask,9:];W=wt[mask]-int(np.count_nonzero(y));cosets[key]=(X,W);print('coset key',key,'y',y.tolist(),'yw',int(np.count_nonzero(y)),'count',len(X),'xweight_hist',{int(v):int(c) for v,c in zip(*np.unique(W,return_counts=True))},flush=True)
def exact_levels(X,w,n):
 t0=time.time();items=[(tuple(int(x) for x in X[i]),int(w[i]),U**int(w[i])) for i in range(len(X))];Z=sum(U**int(w[i]) for i in range(len(X)));Ea=sum(Decimal(int(w[i]))*(U**int(w[i])) for i in range(len(X)))/Z;target=Ea*LN1U;Cfull=sum(U**(2*int(w[i])) for i in range(len(X)))/(Z*Z)
 EC=[D0]*n;EL=[D0]*n;EP=[D0]*n;cache={}
 def phc(C):
  v=cache.get(C)
  if v is None:v=dphi(C);cache[C]=v
  return v
 def rec(elems,depth,den):
  groups={}
  for it in elems:
   z=it[0][depth];groups[z]=groups.get(z,D0)+it[2]
  mass=den/Z;qs=[v/den for v in groups.values()];C=sum(v*v for v in qs);EC[depth]+=mass*C;EL[depth]+=-mass*C.ln();EP[depth]+=mass*phc(C)
  if depth==n-1:return
  for z,v in groups.items():rec([it for it in elems if it[0][depth]==z],depth+1,v)
 rec(items,0,Z);print('  exact n',n,'wall',round(time.time()-t0,2),'phi_cache',len(cache),flush=True);return {'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EL':EL,'EP':EP}
cstats={}
for key,(X,W) in cosets.items():
 print('computing coset',key,flush=True);cstats[key]=exact_levels(X,W,21)
# D9 y rows from unique y and D9 weights = count nonzero digits, not wt of first row? all y signed rows weight=|y|; get w_y = nonzero count
Y=yvals_unique.astype(np.int64);wy=np.array([np.count_nonzero(y) for y in Y],dtype=np.int64);ykeys=np.where(Y[:,5]==0,0,np.where(Y[:,5]==1,1,-1));print('Y',len(Y),'wy hist',{int(v):int(c) for v,c in zip(*np.unique(wy,return_counts=True))},flush=True)
S_t={k:cstats[k]['Z'] for k in cstats};wbar=[U**int(wy[i])*S_t[int(ykeys[i])] for i in range(len(Y))];Zcand=sum(wbar);print('Zcand',str(Zcand)[:100],'worker Z', '18.92239902041133',flush=True)
Ea_c=sum(wbar[i]*(Decimal(int(wy[i]))+cstats[int(ykeys[i])]['Ea']) for i in range(len(Y)))/Zcand;target_c=Ea_c*LN1U;Cfull_c=sum((wbar[i]/Zcand)**2*cstats[int(ykeys[i])]['Cfull'] for i in range(len(Y)))
# y-prefix exact levels 0..8: S_t equal across cosets, so y-prefix law equals D9 natural order; own exact_levels on actual D9 rows/weights.
yst=exact_levels(Y.astype(np.int64),wy.astype(np.int64),9)
EPy=yst['EP'];ELy=yst['EL'];ECy=yst['EC'];print('y exact Rphi',str(sum(EPy)-yst['target'])[:100],'expected .4189652872167109784','cache',flush=True)
# combine x levels weighted by P_t = sum_{y:t} wbar_y / Zcand
Pt={k:sum(wbar[i] for i in range(len(Y)) if int(ykeys[i])==k)/Zcand for k in cstats};print('Pt', {k:str(v)[:100] for k,v in Pt.items()},flush=True)
EP=EPy[:];EL=ELy[:];EC=ECy[:]
for j in range(21):
 EP.append(sum(Pt[k]*cstats[k]['EP'][j] for k in cstats));EL.append(sum(Pt[k]*cstats[k]['EL'][j] for k in cstats));EC.append(sum(Pt[k]*cstats[k]['EC'][j] for k in cstats))
Rphi=sum(EP)-target_c;R2=sum(EL)-target_c;RJ=-sum(x.ln() for x in EC)-target_c;Rfull=-Cfull_c.ln()-target_c;HminusL=Zcand.ln()
out={'precision':200,'candidate':'PodE w1 n30 F2 B-first candidate actual full D355543 y-first order','D_size':len(D),'D_unique':355543,'rank':10,'pivots':[0,2,4,5,9,10,11,12,13,20],'coset_counts':{str(k):len(cosets[k][0]) for k in cosets},'coset_exact_Rphi':{str(k):str(sum(cstats[k]['EP'])-cstats[k]['target']) for k in cstats},'coset_Z':{str(k):str(cstats[k]['Z']) for k in cstats},'y_weight_distribution':{str(int(k)):int(c) for k,c in zip(*np.unique(wy,return_counts=True))},'Pt':{str(k):str(v) for k,v in Pt.items()},'exact':{k:str(v) for k,v in {'R_phi':Rphi,'R2':R2,'RJ':RJ,'Rfull':Rfull,'Ea':Ea_c,'target':target_c,'Cfull':Cfull_c,'Z':Zcand,'HminusL':HminusL}.items()},'levels':{'EP':[str(x) for x in EP],'EL':[str(x) for x in EL],'EC':[str(x) for x in EC]}}
json.dump(out,open(P/'own_n30_candidate_exact_phase94.json','w'),indent=1)
print('EXACT CANDIDATE',json.dumps(out['exact'],indent=1),flush=True)
base=json.load(open(P/'own_baseline_n30_phase94.json'))['exact'];print('DELTA Rphi vs baseline exact',Decimal(out['exact']['R_phi'])-Decimal(base['R_phi']),flush=True);print('DELTA R2',Decimal(out['exact']['R2'])-Decimal(base['R2']),'RJ',Decimal(out['exact']['RJ'])-Decimal(base['RJ']),'Rfull',Decimal(out['exact']['Rfull'])-Decimal(base['Rfull']),'Ea',Decimal(out['exact']['Ea'])-Decimal(base['Ea']),'target',Decimal(out['exact']['target'])-Decimal(base['target']),'Cfull',Decimal(out['exact']['Cfull'])-Decimal(base['Cfull']),'Z',Decimal(out['exact']['Z'])-Decimal(base['Z']),flush=True)
