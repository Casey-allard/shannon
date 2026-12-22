#!/usr/bin/env python3
"""Independently verify all eight PodE w2 Phase95 base F2 single-column records n24,33,36,39,42,45,48,51 exact Decimal200 via factor mixture; rank/U/K_A/K_B/D counts and exact strict comparisons."""
import sys,json,itertools,time,math,pickle,gzip
from decimal import Decimal,getcontext
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));import own_exact_n9_phase87 as ex9
from own_n18new_eval import rref,D_mitm,hitfull
D0=ex9.D0;U=ex9.U;LN1U=ex9.LN1U;dphi=ex9.dphi
getcontext().prec=200
P=Path('outputs');root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';load=lambda p:json.load(open(p))
w2=load(root+'/runs/phase95/pod_e_entropy/members/c7-e-w2/submission.json');w5=load(root+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json');w5by={int(x['n']):x for x in w5['single_column_candidates']}
F=load(P/'own_factors_additive_phase89.json');K21=np.array(load(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json')['n21_D7721']['K'],dtype=np.int64)%7;K18=np.array(load(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json')['n18_D2069']['K'],dtype=np.int64)%7;K15=np.array(load(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json')['n15_D563']['K'],dtype=np.int64)%7;K12=np.array(load(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json')['n12_D153']['K'],dtype=np.int64)%7
# known K9 KORDER from phase94 candidate bottom rows
K9=np.array(load(root+'/runs/phase94/pod_e_entropy/members/c7-e-w1/outputs/03_candidate_new_best.json')['candidate_rows'][7:10][:3],dtype=np.int64)[:,:9]%7
# correct K9 KORDER from brief/phase94 candidate bottom rows
K9=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)
K3=np.array(load(root+'/runs/phase95/pod_e_entropy/members/c7-e-w2/submission.json')['new_records'][0]['K_new'],dtype=np.int64)[-1:,:3]%7;print('K3',K3.tolist(),flush=True)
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
# factor D sets
D15=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D15'];A15=np.array([d for d,w,t in D15],dtype=np.int8);W15=np.array([w for d,w,t in D15],dtype=np.int16)
D18=D_mitm(K18.tolist());A18=np.array([d for d,w,t in D18],dtype=np.int8);W18=np.array([w for d,w,t in D18],dtype=np.int16)
D21raw=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D21'];A21=np.array([d for d,w,t in D21raw],dtype=np.int8);W21=np.array([w for d,w,t in D21raw],dtype=np.int16)
# D9 and D3 signed kernels enumerate
A9=[];W9=[]
for y in itertools.product((-1,0,1),repeat=9):
 yy=np.array(y,dtype=np.int64)
 if np.all((yy@K9.T)%7==0):A9.append(y);W9.append(int(np.count_nonzero(yy)))
A9=np.array(A9,dtype=np.int8);W9=np.array(W9,dtype=np.int16);print('D9',len(A9),flush=True)
A3=[];W3=[]
for y in itertools.product((-1,0,1),repeat=3):
 yy=np.array(y,dtype=np.int64)
 if np.all((yy@K3.T)%7==0):A3.append(y);W3.append(int(np.count_nonzero(yy)))
A3=np.array(A3,dtype=np.int8);W3=np.array(W3,dtype=np.int16);print('D3',len(A3),flush=True)
D30,W30=pickle.load(gzip.open(root+'/runs/phase94/pod_v_verify/c7-v-w1/outputs/own_n30_candidate_D_phase94.pkl.gz','rb'));print('D30',D30.shape,flush=True)
# B own exact levels cache
print('computing B levels...',flush=True);levelsB={};t0=time.time()
levelsB[3]=exact_levels_generic(A3,[U**int(w) for w in W3],3);print('B3',round(time.time()-t0,2),flush=True)
levelsB[15]=exact_levels_generic(A15,[U**int(w) for w in W15],15);print('B15',round(time.time()-t0,2),flush=True)
levelsB[18]=exact_levels_generic(A18,[U**int(w) for w in W18],18);print('B18',round(time.time()-t0,2),flush=True)
levelsB[21]=exact_levels_generic(A21,[U**int(w) for w in W21],21);print('B21',round(time.time()-t0,2),flush=True)
levelsB[9]=exact_levels_generic(A9,[U**int(w) for w in W9],9)
levelsB[24]={k:levelsB[21][k]+levelsB[3][k] for k in ['EP','EL','EC']};levelsB[27]={k:levelsB[18][k]+levelsB[9][k] for k in ['EP','EL','EC']}
# D30 levels from saved phase94 own exact candidate receipt
n30rec=load(root+'/runs/phase94/pod_v_verify/c7-v-w1/outputs/own_n30_candidate_exact_phase94.json');levelsB[30]={k:[Decimal(x) for x in n30rec['levels'][k]] for k in ['EP','EL','EC']};print('B30 levels loaded',len(levelsB[30]['EP']),flush=True)
# A coset levels: MITM generic for K_A target sets
def mitm_cosets(KA,targets,split):
 r,n=KA.shape;Lh={};Rh={}
 colsL=list(range(split));colsR=list(range(split,n))
 for vals in itertools.product((-1,0,1),repeat=split):
  v=np.array(vals,dtype=np.int64);sy=tuple(int(x%7) for x in (v@KA[:,colsL].T));Lh.setdefault(sy,[]).append((v,int(np.count_nonzero(v))))
 for vals in itertools.product((-1,0,1),repeat=n-split):
  v=np.array(vals,dtype=np.int64);sy=tuple(int(x%7) for x in (v@KA[:,colsR].T));Rh.setdefault(sy,[]).append((v,int(np.count_nonzero(v))))
 out={}
 for name,tv in targets.items():
  t=np.array(tv,dtype=np.int64)%7;arr=[];ww=[]
  for sy,ls in Lh.items():
   need=tuple(int((t[i]-sy[i])%7) for i in range(r));rs=Rh.get(need)
   if not rs:continue
   for v1,w1 in ls:
    for v2,w2 in rs:arr.append(v1.tolist()+v2.tolist());ww.append(w1+w2)
  out[name]=(np.array(arr,dtype=np.int8),np.array(ww,dtype=np.int16))
 return out
t0=time.time();c12=mitm_cosets(K12,{'zero':[0,0,0,0],'plus':[0,0,0,2],'minus':[0,0,0,5]},6);print('A12 cosets',{k:len(v[0]) for k,v in c12.items()},round(time.time()-t0,2),flush=True)
t0=time.time();c21=mitm_cosets(K21,{'zero':[0]*7,'plus':[0,0,3,0,0,6,0],'minus':[0,0,4,0,0,1,0]},10);print('A21 cosets',{k:len(v[0]) for k,v in c21.items()},round(time.time()-t0,2),flush=True)
cosL={}
for label,Kc,tg in [('n12',K12,[0,0,0,2]),('n21',K21,[0,0,3,0,0,6,0])]:
 t0=time.time();st={}
 cs=c12 if label=='n12' else c21
 for nm in ['zero','plus','minus']:
  arr,w=cs[nm];st[nm]=exact_levels_generic(arr,[U**int(x) for x in w],12 if label=='n12' else 21);print('coset exact',label,nm,'Rphi',str(sum(st[nm]['EP'])-st[nm]['target'])[:70],'Z',str(st[nm]['Z'])[:55],round(time.time()-t0,2),flush=True)
 cosL[label]=st
# build D_B mapping and validate K_B
def blockdiag(Ks):
 rows=[];n=sum(len(K[0]) for K in Ks);off=0
 for K in Ks:
  m=len(K[0])
  for r in K:rows.append([0]*off+list(r)+[0]*(n-off-m))
  off+=m
 return np.array(rows,dtype=np.int64)%7
D_B_map={3:(A3,W3),15:(A15,W15),18:(A18,W18),21:(A21,W21)}
# correct n24 cartesian: A21 repeated per A3
A24=np.concatenate([np.tile(a,(len(A3),1)) for a in A21],axis=0);W24=np.concatenate([np.repeat(W21,len(A3))+np.tile(W3,len(A21))]) # ordering mismatch check below
# easier Cartesian standard order: for each a21 block, all a3
A24=np.vstack([np.concatenate([np.tile(a21,(len(A3),1)),A3],axis=1) for a21 in A21]);W24=np.concatenate([W21[i]+W3 for i in range(len(A21))]);D_B_map[24]=(A24,W24)
A27=np.vstack([np.concatenate([np.tile(a18,(len(A9),1)),A9],axis=1) for a18 in A18]);W27=np.concatenate([W18[i]+W9 for i in range(len(A18))]);D_B_map[27]=(A27,W27);D_B_map[30]=(D30,W30)
print('D_B sizes',{k:len(v[0]) for k,v in D_B_map.items()},flush=True)
out={'records':[],'checks':[]}
for rec in w2['new_records']:
 n=rec['n'];A=rec['A'];B=rec['B'];rA=rec['rA'];rB=rec['rB'];j=rec['j'];Knew=np.array(rec['K_new'],dtype=np.int64)%7
 Umat=Knew[:rA,:B];KA=Knew[:rA,B:];KB=Knew[rA:,:B]
 print('=== n',n,'A',A,'B',B,'rA',rA,'rB',rB,'j',j,flush=True)
 # validate structure
 expU=np.zeros((rA,B),dtype=np.int64);tA=np.array(rec['tA'],dtype=np.int64);expU[:,j]=(-tA)%7
 KAok=np.array_equal(KA,(K12 if A==12 else K21));KBok=None
 if B==3:KBexp=K3
 elif B==15:KBexp=K15
 elif B==18:KBexp=K18
 elif B==21:KBexp=K21
 elif B==24:KBexp=blockdiag([K21,K3])
 elif B==27:KBexp=blockdiag([K18,K9])
 elif B==30:KBexp=np.array(load(P/'own_n30new_build_phase94.json')['K'],dtype=np.int64)%7
 else:KBexp=None
 R,piv=rref(Knew.tolist());rankl=len(R);rankok=rankl==rA+rB;Uok=np.array_equal(Umat,expU);KAok=bool(KAok);KBok=bool(KBexp is not None and np.array_equal(KB,KBexp));print(' rank',rankl,'rankok',rankok,'piv',piv,'Uok',Uok,'KAok',KAok,'KBok',KBok,'piv_match',piv==rec['pivots'],flush=True)
 DB,wB=D_B_map[B];keyj=int(j);dj=DB[:,keyj];wB=np.array(wB,dtype=np.int64);print(' D_B',len(DB),'coordj dist',{int(v):int(c) for v,c in zip(*np.unique(dj,return_counts=True))},'weight sum',int(wB.sum()),flush=True)
 # y values count & D size
 pass
 # compute coset partition equality and P_t/P2_t exact
 Akey='n12' if A==12 else 'n21';Zc={nm:cosL[Akey][nm]['Z'] for nm in ['zero','plus','minus']};Zeq=max(abs(Zc['zero']-Zc[nm]) for nm in Zc);print(' coset Z equality maxdiff',Zeq,flush=True)
 # weights y probability
 wgt=[U**int(w) for w in wB];Z=sum(wgt);Pt={};P2={}
 for val,nm in [(0,'zero'),(1,'plus'),(-1,'minus')]:
  mask=(dj==val);Pt[val]=sum(wgt[i] for i in range(len(DB)) if mask[i])/Z;P2[val]=sum((wgt[i]/Z)**2 for i in range(len(DB)) if mask[i])
 # metrics combine
 stA=cosL[Akey];EaB=levelsB[B]['Ea'] if 'Ea' in levelsB[B] else None
 # compute EaB from D_B/B own levels? store B Ea from D_B distribution directly
 EaB=sum(Decimal(int(wB[i]))*wgt[i] for i in range(len(DB)))/Z;CfullB=sum((wgt[i]/Z)**2 for i in range(len(DB)))
 Ea=EaB+sum(Pt[v]*stA[nm]['Ea'] for v,nm in [(0,'zero'),(1,'plus'),(-1,'minus')]);target=Ea*LN1U;Cfull=sum(P2[v]*stA[nm]['Cfull'] for v,nm in [(0,'zero'),(1,'plus'),(-1,'minus')]);Zcand=Z*Zc['zero']
 EP=levelsB[B]['EP'][:];EL=levelsB[B]['EL'][:];EC=levelsB[B]['EC'][:]
 for lev in range(A):
  EP.append(sum(Pt[v]*stA[nm]['EP'][lev] for v,nm in [(0,'zero'),(1,'plus'),(-1,'minus')]));EL.append(sum(Pt[v]*stA[nm]['EL'][lev] for v,nm in [(0,'zero'),(1,'plus'),(-1,'minus')]));EC.append(sum(Pt[v]*stA[nm]['EC'][lev] for v,nm in [(0,'zero'),(1,'plus'),(-1,'minus')]))
 Rphi=sum(EP)-target;R2=sum(EL)-target;RJ=-sum(x.ln() for x in EC)-target;Rfull=-Cfull.ln()-target;HminusL=Zcand.ln()
 Dcounts={int(v):int(c) for v,c in zip(*np.unique(dj,return_counts=True))};Dsize=sum(Dcounts.get(v,0)*len((c21 if Akey=='n21' else c12)[{'plus':'plus','minus':'minus','zero':'zero'}[nm]][0]) for v,nm in [(-1,'minus'),(0,'zero'),(1,'plus')]);print(' Dsize formula',Dsize,'w2 D',rec['D_size'],'Rphi own',str(Rphi)[:110],'w5',str(w5by[n]['R_phi_decimal230'])[:110],flush=True);print(' diff own-w5',Decimal(str(Rphi))-Decimal(w5by[n]['R_phi_decimal230']),flush=True)
 out['records'].append({'n':n,'A':A,'B':B,'j':j,'rank':rankl,'rank_ok':rankok,'pivots':piv,'pivots_match_w2':piv==rec['pivots'],'U_matches_single_col_-tA':Uok,'K_A_matches_known_factor':KAok,'K_B_matches_known_factor':KBok,'D_B':len(DB),'D_coordj_counts':Dcounts,'coset_sizes_A':{'zero':len((c21 if Akey=='n21' else c12)['zero'][0]),'plus':len((c21 if Akey=='n21' else c12)['plus'][0]),'minus':len((c21 if Akey=='n21' else c12)['minus'][0])},'D_formula':Dsize,'D_size_w2':rec['D_size'],'D_size_match':Dsize==rec['D_size'],'D_B_Z':str(Z),'Z':str(Zcand),'Pt':{str(k):str(v)[:80] for k,v in Pt.items()},'exact':{k:str(v) for k,v in {'R_phi':Rphi,'R2':R2,'RJ':RJ,'Rfull':Rfull,'Ea':Ea,'target':target,'Cfull':Cfull,'Z':Zcand,'HminusL':HminusL}.items()},'w5_Rphi':w5by[n]['R_phi_decimal230'],'own_minus_w5_Rphi':str(Decimal(str(Rphi))-Decimal(w5by[n]['R_phi_decimal230'])),'w2_baseline_Rphi':rec['baseline_decimal'],'delta_vs_baseline':str(Decimal(str(Rphi))-Decimal(rec['baseline_decimal']))})
json.dump(out,open(P/'own_eight_base_records_exact_phase95.json','w'),indent=1)
