#!/usr/bin/env python3
"""Exact Decimal200 stats for independently built n33 candidate D=1,158,705 natural a(21)-then-b(12) order via coset decomposition; K12 cosets zero153,±2e3 size149; K21 D7721."""
import sys,json,gzip,pickle,time,math
from decimal import Decimal,getcontext
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));import own_exact_n9_phase87 as ex9
D0=ex9.D0;U=ex9.U;LN1U=ex9.LN1U;dphi=ex9.dphi
getcontext().prec=200
P=Path('outputs');D,wt=pickle.load(gzip.open(P/'own_n33_candidate_D_phase95.pkl.gz','rb'));print('D',D.shape,flush=True)
# unique a rows and b coset arrays
Arows,idx=np.unique(D[:,:21],axis=0,return_index=True);WA=np.array([np.count_nonzero(a) for a in Arows],dtype=np.int64);print('unique a',len(Arows),'a10 dist',{int(v):int(c) for v,c in zip(*np.unique(Arows[:,10],return_counts=True))},flush=True)
# representatives for coset targets: a10 values 0,+1,-1; extract b columns
cosets={}
for key in [0,1,-1]:
 a=Arows[np.where(Arows[:,10]==key)[0][0]];mask=np.all(D[:,:21]==a,axis=1);B=D[mask,21:];W=wt[mask]-int(np.count_nonzero(a));cosets[key]=(B,W);print('coset key a10',key,'size',len(B),'b weights hist',{int(v):int(c) for v,c in zip(*np.unique(W,return_counts=True))},flush=True)
def exact_levels_generic(rows,weights,n):
 # rows array signed, weights list Decimal (not necessarily normalized); returns normalized EP/EL/EC per level plus Z, Ea
 Z=sum(weights);Ea=sum(weights[i]*Decimal(int(np.count_nonzero(rows[i]))) for i in range(len(rows)))/Z;target=Ea*LN1U;Cfull=sum((weights[i]/Z)**2 for i in range(len(rows)))
 items=[(tuple(int(x) for x in rows[i]),weights[i]) for i in range(len(rows))];EC=[D0]*n;EL=[D0]*n;EP=[D0]*n;cache={}
 def phc(C):
  v=cache.get(C)
  if v is None:v=dphi(C);cache[C]=v
  return v
 def rec(elems,depth,den):
  groups={}
  for d,w in elems:
   z=d[depth];groups[z]=groups.get(z,D0)+w
  mass=den/Z;qs=[v/den for v in groups.values()];C=sum(v*v for v in qs);EC[depth]+=mass*C;EL[depth]+=-mass*C.ln();EP[depth]+=mass*phc(C)
  if depth==n-1:return
  for z,v in groups.items():rec([it for it in elems if it[0][depth]==z],depth+1,v)
 rec(items,0,Z);return {'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'EC':EC,'EL':EL,'EP':EP}
cst={}
for key,(B,W) in cosets.items():
 t0=time.time();weights=[U**int(w) for w in W];cst[key]=exact_levels_generic(B,weights,12);print('coset',key,'exact wall',round(time.time()-t0,2),'Rphi',str(sum(cst[key]['EP'])-cst[key]['target'])[:80],'Ea',str(cst[key]['Ea'])[:50],'Z',str(cst[key]['Z'])[:60],flush=True)
# a-prefix weights wbar=U^|a| * S_t where t target based a10: a10 0->zero, +1->minus, -1->plus
keys=np.where(Arows[:,10]==0,0,np.where(Arows[:,10]==1,-1,1));S={0:cst[0]['Z'],1:cst[1]['Z'],-1:cst[-1]['Z']};wbar=[U**int(WA[i])*S[int(keys[i])] for i in range(len(Arows))];Zcand=sum(wbar);print('Zcand',str(Zcand)[:100],flush=True)
t0=time.time();yst=exact_levels_generic(Arows,[wbar[i] for i in range(len(Arows))],21);print('a-prefix exact wall',round(time.time()-t0,2),'levels EP',str(yst['EP'][:5]),flush=True)
Ea_c=sum(wbar[i]*(Decimal(int(WA[i]))+cst[int(keys[i])]['Ea']) for i in range(len(Arows)))/Zcand;target_c=Ea_c*LN1U;Cfull_c=sum((wbar[i]/Zcand)**2*cst[int(keys[i])]['Cfull'] for i in range(len(Arows)));Pt={k:sum(wbar[i] for i in range(len(Arows)) if int(keys[i])==k)/Zcand for k in [0,1,-1]};print('Pt',{k:str(v)[:90] for k,v in Pt.items()},flush=True)
EP=yst['EP'][:];EL=yst['EL'][:];EC=yst['EC'][:]
for j in range(12):
 EP.append(sum(Pt[k]*cst[k]['EP'][j] for k in Pt));EL.append(sum(Pt[k]*cst[k]['EL'][j] for k in Pt));EC.append(sum(Pt[k]*cst[k]['EC'][j] for k in Pt))
Rphi=sum(EP)-target_c;R2=sum(EL)-target_c;RJ=-sum(x.ln() for x in EC)-target_c;Rfull=-Cfull_c.ln()-target_c;HminusL=Zcand.ln()
out={'precision':200,'candidate':'PodS w2 best single-column n33 F2 mixed candidate K=[[U,K12],[K21,0]], U[3,10]=2 (j=10,c=1,t=[0,0,0,2]); B-first? natural a21 then b12 order','D_size':len(D),'D_unique':1158705,'rank':11,'pivots':[0,1,2,3,4,7,10,11,21,22,23],'a10_counts':{str(int(k)):int(c) for k,c in zip(*np.unique(Arows[:,10],return_counts=True))},'coset_counts':{str(k):len(cosets[k][0]) for k in cosets},'coset_exact_Rphi':{str(k):str(sum(cst[k]['EP'])-cst[k]['target']) for k in cst},'Pt':{str(k):str(v) for k,v in Pt.items()},'exact':{k:str(v) for k,v in {'R_phi':Rphi,'R2':R2,'RJ':RJ,'Rfull':Rfull,'Ea':Ea_c,'target':target_c,'Cfull':Cfull_c,'Z':Zcand,'HminusL':HminusL}.items()}}
json.dump(out,open(P/'own_n33_candidate_exact_phase95.json','w'),indent=1);print('EXACT N33',json.dumps(out['exact'],indent=1),flush=True)
# current n33 exact = n21+n12 factors
f=json.load(open(P/'own_factors_additive_phase89.json'));n21=f['factors_exact']['n21'];n12=f['factors_exact']['n12'];old={k:str(Decimal(n21[k])+Decimal(n12[k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target']};old['Cfull']=str(Decimal(n21['Cfull'])*Decimal(n12['Cfull']));old['Z']=str(Decimal(n21['Z'])*Decimal(n12['Z']));old['HminusL']=str(Decimal(old['Z']).ln());print('OLD N33 exact',json.dumps(old,indent=1),flush=True);print('DELTA old-new',{k:str(Decimal(old[k])-Decimal(out['exact'][k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z']},flush=True);out['old_n33_exact']=old;out['delta_old_minus_new']={k:str(Decimal(old[k])-Decimal(out['exact'][k])) for k in ['R_phi','R2','RJ','Rfull','Ea','target','Cfull','Z']};json.dump(out,open(P/'own_n33_candidate_exact_phase95.json','w'),indent=1)
