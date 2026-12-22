#!/usr/bin/env python3
"""Urgent Phase96 nested F2 audit: B = Phase95 new base code, A=n21/n12, U single col -tA. Reconstruct explicit K rows, rank/piv, D via B coord counts x A cosets, hitting factor theorem, exact Decimal200 full metrics using exact B own metrics + exact A coset levels and B coordinate category probabilities/squares."""
import sys,json,itertools,time,math,pickle,gzip
from decimal import Decimal,getcontext
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));import own_exact_n9_phase87 as ex9
from own_n18new_eval import rref,D_mitm,phi as phi_own
D0=ex9.D0;U=ex9.U;LN1U=ex9.LN1U;dphi=ex9.dphi
getcontext().prec=200
P=Path('outputs');root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';load=lambda p:json.load(open(p));rl=lambda p:json.load(open(root+'/'+p))
E=rl('runs/phase95/pod_v_verify/c7-v-w1/outputs/own_eight_base_records_exact_phase95.json');recs={r['n']:r for r in E['records']};w2=rl('runs/phase95/pod_e_entropy/members/c7-e-w2/submission.json');w2recs={r['n']:r for r in w2['new_records']};PR=rl('runs/phase95/pod_v_verify/c7-v-w1/outputs/own_expanded_eight_and_propagation_phase95.json');oldby={r['n']:r for r in PR['propagation']}
# K factors
F=rl('runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json');K21=np.array(F['n21_D7721']['K'],dtype=np.int64)%7;K18=np.array(F['n18_D2069']['K'],dtype=np.int64)%7;K15=np.array(F['n15_D563']['K'],dtype=np.int64)%7;K12=np.array(F['n12_D153']['K'],dtype=np.int64)%7;K9=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64);K3=np.array([[1,2,3]],dtype=np.int64)
# D sets base factors
D15=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D15'];A15=np.array([d for d,w,t in D15],dtype=np.int8);W15=np.array([w for d,w,t in D15],dtype=np.int16)
D21raw=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D21'];A21=np.array([d for d,w,t in D21raw],dtype=np.int8);W21=np.array([w for d,w,t in D21raw],dtype=np.int16)
D18=D_mitm(K18.tolist());A18=np.array([d for d,w,t in D18],dtype=np.int8);W18=np.array([w for d,w,t in D18],dtype=np.int16)
def signed_kernel(K):
 rows=[];ww=[]
 for y in itertools.product((-1,0,1),repeat=K.shape[1]):
  yy=np.array(y,dtype=np.int64)
  if np.all((yy@K.T)%7==0):rows.append(y);ww.append(int(np.count_nonzero(yy)))
 return np.array(rows,dtype=np.int8),np.array(ww,dtype=np.int16)
A3,W3=signed_kernel(K3);A9,W9=signed_kernel(K9)
D30,W30=pickle.load(gzip.open(root+'/runs/phase94/pod_v_verify/c7-v-w1/outputs/own_n30_candidate_D_phase94.pkl.gz','rb'))
# old n24, n27 Cartesian
A24=np.vstack([np.concatenate([np.tile(a21,(len(A3),1)),A3],axis=1) for a21 in A21]);W24=np.concatenate([W21[i]+W3 for i in range(len(A21))])
A27=np.vstack([np.concatenate([np.tile(a18,(len(A9),1)),A9],axis=1) for a18 in A18]);W27=np.concatenate([W18[i]+W9 for i in range(len(A18))])
DB0map={3:(A3,W3),15:(A15,W15),18:(A18,W18),21:(A21,W21),24:(A24,W24),27:(A27,W27),30:(D30,W30)}
# exact levels generic
def exact_levels_generic(rows,weights,n):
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
# extract A cosets from saved full D pickles
D33,W33=pickle.load(gzip.open(root+'/runs/phase95/pod_v_verify/c7-v-w1/outputs/own_n33_candidate_D_phase95.pkl.gz','rb'))
# n21 cosets: D30 y first9, x last21; category y5: 0->zero,1->plus t*, -1->minus
c21rows={};c21w={};prefs=list({tuple(int(v) for v in row) for row in D30[:,:9]})
# choose one representative prefix per coordinate5 value s
rep={s:next(p for p in prefs if p[5]==s) for s in [0,1,-1]}
for s,nm in [(0,'zero'),(1,'plus'),(-1,'minus')]:
 y=np.array(rep[s],dtype=np.int8);mask=np.all(D30[:,:9]==y,axis=1);X=D30[mask,9:];W=W30[mask]-int(np.count_nonzero(y));c21rows[nm]=X;c21w[nm]=W;print('n21 coset',nm,'count',len(X),'Z',str(sum(U**int(x) for x in W))[:70],flush=True)
# n12 cosets: D33 first21 a, last12 b; a10=0->zero, a10=1->minus(target [0,0,0,5] t12), a10=-1->plus(target -t12)
c12rows={};c12w={};prefs12=list({tuple(int(v) for v in row) for row in D33[:,:21]});rep12={s:next(p for p in prefs12 if p[10]==s) for s in [0,1,-1]}
for s,nm in [(0,'zero'),(1,'minus'),(-1,'plus')]:
 a=np.array(rep12[s],dtype=np.int8);mask=np.all(D33[:,:21]==a,axis=1);X=D33[mask,21:];W=W33[mask]-int(np.count_nonzero(a));c12rows[nm]=X;c12w[nm]=W;print('n12 coset',nm,'count',len(X),'Z',str(sum(U**int(x) for x in W))[:70],flush=True)
print('computing exact A coset levels...',flush=True);cstats={'n21':{},'n12':{}}
for nm in ['zero','plus','minus']:
 t0=time.time();cstats['n21'][nm]=exact_levels_generic(c21rows[nm],[U**int(x) for x in c21w[nm]],21);print('n21',nm,'Rphi',str(sum(cstats['n21'][nm]['EP'])-cstats['n21'][nm]['target'])[:75],round(time.time()-t0,2),flush=True)
for nm in ['zero','plus','minus']:
 cstats['n12'][nm]=exact_levels_generic(c12rows[nm],[U**int(x) for x in c12w[nm]],12)
print('A exact done',flush=True)
# coset Q/count and squared category fractions
def cq(label,coset,c):
 X=c12rows[coset] if label=='n12' else c21rows[coset];W=(c12w if label=='n12' else c21w)[coset];wt=[U**int(x) for x in W];Z=sum(wt);nz=sum(wt[i] for i in range(len(X)) if X[i,c]!=0);cnt0=int(np.sum(X[:,c]==0));sq0=sum((wt[i]/Z)**2 for i in range(len(X)) if X[i,c]==0);sqnz=sum((wt[i]/Z)**2 for i in range(len(X)) if X[i,c]!=0);return {'Qnz':nz/Z,'cnt0':cnt0,'cnt_nz':len(X)-cnt0,'size':len(X),'sq0':sq0,'sqnz':sqnz}
# B0 exact normalized coordinate category probs and squares for each base record
base_info={}
for n,r in recs.items():
 B0=r['B'];j0=r['j'];DB,wB=DB0map[B0];wB=np.array(wB,dtype=np.int64);Zb=sum(U**int(w) for w in wB);vals=DB[:,j0].astype(np.int64)
 cat={}
 for s in [0,1,-1]:
  mask=(vals==s);wt=[U**int(wB[i]) for i in range(len(DB)) if mask[i]];cat[s]={'count':int(mask.sum()),'P':sum(wt)/Zb,'P2':sum((x/Zb)**2 for x in wt)}
 base_info[n]={'B0':B0,'j0':j0,'A_B':r['A'],'nB':n,'D_B_count':int(len(DB)),'cat0':cat,'rB':r['rank'],'K_B':w2recs[n]['K_new'],'Z_B':r['exact']['Z'],'metrics_B':r['exact']}
 print('base',n,'B0',B0,'j0',j0,'A_B',r['A'],'counts',{s:cat[s]['count'] for s in cat},'P0',str(cat[0]['P'])[:55],flush=True)
# nested candidate list (best per n + alt n54)
cands=[(45,21,24,13),(54,21,33,31),(57,21,36,28),(60,21,39,31),(63,21,42,34),(54,12,42,34),(66,21,45,37),(69,21,48,40),(72,21,51,43)]
# A zero/plus baseline metrics for Rphi formula
A0={'n21':Decimal(str(sum(cstats['n21']['zero']['EP'])-cstats['n21']['zero']['target'])),'n12':Decimal(str(sum(cstats['n12']['zero']['EP'])-cstats['n12']['zero']['target']))};Aplus={'n21':Decimal(str(sum(cstats['n21']['plus']['EP'])-cstats['n21']['plus']['target'])),'n12':Decimal(str(sum(cstats['n12']['plus']['EP'])-cstats['n12']['plus']['target']))};deltaA={k:A0[k]-Aplus[k] for k in A0};print('A0',{k:str(v)[:70] for k,v in A0.items()},'deltaA',{k:str(v)[:70] for k,v in deltaA.items()},flush=True)
out={'A_baseline_exact':{k:{'Rphi0':str(A0[k]),'Rphi_nonzero_coset':str(Aplus[k]),'delta':str(deltaA[k]),'coset_sizes':{'zero':len(cstats[k]['zero']['EP']) and (153 if k=='n12' else 7721),'plus':149 if k=='n12' else 7517}} for k in A0},'nested_candidates':[]}
for (n,A,B,j) in cands:
 Ar='n'+str(A);rA=4 if A==12 else 7;rB=base_info[B]['rB'];nB=B;nA=A;KB=np.array(base_info[B]['K_B'],dtype=np.int64)%7;KA=K12 if A==12 else K21;tA=np.array(w2recs[B]['tA'],dtype=np.int64) if False else None
 # tA depends on A: n21 tstar=[0,0,3,0,0,6,0]; n12 t12? w2 n33 record tA=[0,0,0,5]
 tAv=np.array([0,0,0,5] if A==12 else [0,0,3,0,0,6,0],dtype=np.int64)
 K=np.zeros((rA+rB,nB+nA),dtype=np.int64);K[:rA,:nB]=0;K[:rA,j]=(-tAv)%7;K[:rA,nB:]=KA;K[rA:,:nB]=KB
 R,piv=rref(K.tolist());print('=== nested n',n,'A',Ar,'B new',B,'j',j,'rank',len(R),'piv',piv,flush=True)
 # B coordinate j in x part?
 nB0=base_info[B]['B0'];# B0 length equals base_info[B]['B0']? map names lengths
 off=nB0;c=j-off;assert 0<=c<(12 if base_info[B]['A_B']==12 else 21), (B,j,off)
 ABkey='n12' if base_info[B]['A_B']==12 else 'n21'
 # B coordinate category distribution under B new: categories s of y0_j0 -> coset t_s of A_B; x0_c category
 catB=base_info[B]['cat0'];q0=np.zeros(2);p2B=np.zeros(2) # index0 zero,1 nonzero
 # category probs for A_B coset coordinate c: zero/nonzero
 qAB={};sqAB={}
 for nm in ['zero','plus']:
  qd=cq(ABkey,nm,c);qAB[nm]=qd;sqAB[nm]=qd
 # s=0 maps to AB coset zero; s=±1 maps plus (plus/minus symmetric)
 pnz=sum(catB[s]['P']*(qAB['zero']['Qnz'] if s==0 else qAB['plus']['Qnz']) for s in [0,1,-1])
 p2nz=sum(catB[s]['P2']*(qAB['zero']['sqnz'] if s==0 else qAB['plus']['sqnz']) for s in [0,1,-1]);p20=sum(catB[s]['P2']*(qAB['zero']['sq0'] if s==0 else qAB['plus']['sq0']) for s in [0,1,-1])
 # D counts: count B rows y_j zero/nonzero
 cntBzero=sum(catB[s]['count']*(qAB['zero']['cnt0'] if s==0 else qAB['plus']['cnt0']) for s in [0,1,-1]);cntBtotal=sum(catB[s]['count']*(qAB['zero']['size'] if s==0 else qAB['plus']['size']) for s in [0,1,-1]);cntBnz=cntBtotal-cntBzero
 Asize0=cq(Ar,'zero',0)['size'];Asizeplus=cq(Ar,'plus',0)['size'];Dsize=cntBzero*Asize0+cntBnz*Asizeplus
 # exact metrics nested
 mB=base_info[B]['metrics_B'];q0p=1-pnz
 Rphi=Decimal(mB['R_phi'])+q0p*A0[Ar]+pnz*Aplus[Ar]
 R2=Decimal(mB['R2'])+q0p*Decimal(str(sum(cstats[Ar]['zero']['EL'])-cstats[Ar]['zero']['target']))+pnz*Decimal(str(sum(cstats[Ar]['plus']['EL'])-cstats[Ar]['plus']['target']))
 Ea=Decimal(mB['Ea'])+q0p*cstats[Ar]['zero']['Ea']+pnz*cstats[Ar]['plus']['Ea'];target=Ea*LN1U
 Cfull=p20*cstats[Ar]['zero']['Cfull']+p2nz*cstats[Ar]['plus']['Cfull'];Z=Decimal(mB['Z'])*cstats[Ar]['zero']['Z'];Rfull=-Cfull.ln()-target;HminusL=Z.ln()
 # RJ mix: B levels + A levels weighted coset EC; target_B + weighted target_A
 ECmix=[q0p*cstats[Ar]['zero']['EC'][k]+pnz*cstats[Ar]['plus']['EC'][k] for k in range(A)];targetA=q0p*cstats[Ar]['zero']['target']+pnz*cstats[Ar]['plus']['target'];RJ=Decimal(mB['RJ'])+(-sum(x.ln() for x in ECmix)-targetA)
 ex={'R_phi':str(Rphi),'R2':str(R2),'RJ':str(RJ),'Rfull':str(Rfull),'Ea':str(Ea),'target':str(target),'Cfull':str(Cfull),'Z':str(Z),'HminusL':str(HminusL)}
 rec={'n':n,'A':Ar,'B_new':B,'j':j,'rank':len(R),'pivots':piv,'D_size':Dsize,'D_formula':f'{cntBzero}*{Asize0}+{cntBnz}*{Asizeplus}','B_coord_category_counts':{'zero':cntBzero,'nonzero':cntBnz},'P_nonzero_B_coord':str(pnz),'P2_nonzero':str(p2nz),'P2_zero':str(p20),'exact':ex}
 print(' rank',len(R),'D',Dsize,'pnz',str(pnz)[:80],'Rphi',str(Rphi)[:110],flush=True);out['nested_candidates'].append(rec)
json.dump(out,open(P/'own_nested_first_layer_phase96.json','w'),indent=1)
print('written nested receipt',flush=True)
