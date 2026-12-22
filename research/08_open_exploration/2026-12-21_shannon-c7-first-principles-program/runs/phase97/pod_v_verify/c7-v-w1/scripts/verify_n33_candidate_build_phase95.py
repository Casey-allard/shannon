#!/usr/bin/env python3
"""Independent reconstruction/eval of PodS w2 best single-column F2 n12+n21 -> n33 candidate: K=[[U,K12],[K21,0]] U row3 col10=2; full D33 via signed cosets; float/rank/hitting theorem."""
import sys,json,itertools,time,math,pickle,gzip
from decimal import Decimal,getcontext
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import rref,hitfull,phi as phi_own
P=Path('outputs');root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program'
F=json.load(open(root+'/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json'));K21=np.array(F['n21_D7721']['K'],dtype=np.int64)%7;K12own=F['n12_D153']['K'];spec12=json.load(open(root+'/runs/phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'));K12=np.array(spec12['K12_rows'],dtype=np.int64)%7
print('K12 own==PodS?',K12own==K12.tolist());print('K21 rank own',len(rref(K21.tolist())[0]),'K12 rank',len(rref(K12.tolist())[0]),'hit12',hitfull(K12.tolist()),'hit21',hitfull(K21.tolist()),flush=True)
# choose best single col candidate U row3,col10=2 (PodS 03_mix_n33_search single_col_best j=10,c=1,tcode686)
U=np.zeros((4,21),dtype=np.int64);U[3,10]=2
K=np.zeros((11,33),dtype=np.int64);K[:4,:21]=U;K[:4,21:]=K12;K[4:,:21]=K21;R,piv=rref(K.tolist());print('K33 rank',len(R),'piv',piv,'RREF==K',R==K.tolist(),flush=True)
# D21 signed kernel from own pkl
D21=pickle.load(open(root+'/runs/phase81/pod_v_verify/c7-v-w1/outputs/own_Dsets_phase81.pkl','rb'))['D21'];A=np.array([d for d,w,t in D21],dtype=np.int8);WA=np.array([w for d,w,t in D21],dtype=np.int16);print('D21',len(A),'a10 dist',{int(v):int(c) for v,c in zip(*np.unique(A[:,10],return_counts=True))},flush=True)
# MITM enumerate b in F7^12 signed with K12 b = targets {0,+t,-t}, t=[0,0,0,2]
K12a=np.array(K12,dtype=np.int64)%7;cut=6;tstar=np.array([0,0,0,2],dtype=np.int64)
def syn(v,cols):return tuple(int(x%7) for x in (v@K12a[:,cols].T))
def half(cols):
 d={}
 for vals in itertools.product((-1,0,1),repeat=len(cols)):
  v=np.array(vals,dtype=np.int64);d.setdefault(syn(v,cols),[]).append((v,int(np.count_nonzero(v))))
 return d
Lh=half(list(range(cut)));Rh=half(list(range(cut,12)))
def coset(tv):
 t=np.array(tv,dtype=np.int64)%7;out=[]
 for sy,ls in Lh.items():
  need=tuple(int((t[r]-sy[r])%7) for r in range(4));rs=Rh.get(need)
  if not rs:continue
  for v1,w1 in ls:
   for v2,w2 in rs:out.append((v1.tolist()+v2.tolist(),w1+w2))
 return out
targets={'zero':[0,0,0,0],'plus':tstar.tolist(),'minus':(((-tstar)%7).tolist())};cosets={}
for nm,tv in targets.items():
 c=coset(tv);arr=np.array([x for x,w in c],dtype=np.int8);w=np.array([w for x,w in c],dtype=np.int16);badrows=int(np.count_nonzero(np.any(((arr.astype(np.int64)@K12a.T)-np.array(tv))%7!=0,axis=1)));cosets[nm]=(arr,w);print('coset12',nm,tv,'size',len(c),'weightsum',int(w.sum()),'rows_bad',badrows,'hist',{int(v):int(cnt) for v,cnt in zip(*np.unique(w,return_counts=True))},flush=True)
# build D33 rows (a then b)
parts=[];wts=[];total=0
for i in range(len(A)):
 a=A[i];a10=int(a[10]);nm='zero' if a10==0 else ('minus' if a10==1 else 'plus') # Ua=2*a10; K12 b=-Ua: a10=1 -> -2=5 (minus); a10=-1 -> +2 (plus)
 B,wb=cosets[nm];m=len(B);parts.append(np.concatenate([np.broadcast_to(a,(m,21)),B],axis=1).astype(np.int8));wts.append(wb+WA[i]);total+=m
D=np.concatenate(parts);wt=np.concatenate(wts).astype(np.int16);print('D33 built',D.shape,'total',total,flush=True)
t0=time.time();bad=int(np.count_nonzero(np.any((D.astype(np.int64)@K.T)%7!=0,axis=1)));print('kernel bad rows',bad,'sec',round(time.time()-t0,2),flush=True)
cat=D.astype(np.int64)+1;codes=cat@np.array([3**(32-i) for i in range(33)],dtype=np.int64);uniq=int(len(np.unique(codes)));print('unique',uniq,'D_unique',uniq==len(D),flush=True)
# float stats vectorized
u=1/(2*math.cos(math.pi/7));p=np.array([u**int(x) for x in wt],dtype=np.float64);Z=float(p.sum());p=p/Z;parent=np.zeros(len(D),dtype=np.int64);mass=np.array([1.0]);EP=0.0;EL=0.0;ECs=[]
for lev in range(33):
 key=parent*3+(D[:,lev].astype(np.int64)+1);uk,inv=np.unique(key,return_inverse=True);mc=np.bincount(inv,weights=p,minlength=len(uk));par=(uk//3).astype(np.int64);mp=mass[par];ratio=mc/mp;C=np.clip(np.bincount(par,weights=ratio*ratio,minlength=len(mass)),1/3,1.0);pv=np.array([phi_own(float(c)) for c in C]);EP+=float(mass@pv);EL+=float(mass@(-np.log(C)));ECs.append(float(mass@C));parent=inv;mass=mc
Ea=float((wt*p).sum());target=Ea*math.log(1/u);Cfull=float((p*p).sum());out={'K':K.tolist(),'U':U.tolist(),'rank':len(R),'pivots':piv,'RREF_equals_K':R==K.tolist(),'hitting_theorem':'block triangular; message p∈F7^4 nonzero -> last12=pK12 hits by K12 hit2400bad0; p=0,q≠0 -> first21=qK21 hits by K21 hit823542bad0; all7^11−1 nonzero hit bad0','D_size':len(D),'D_unique':uniq,'kernel_bad_rows':bad,'coset_counts':{k:len(v[0]) for k,v in cosets.items()},'a10_counts':{int(v):int(c) for v,c in zip(*np.unique(A[:,10],return_counts=True))},'weight_hist':{int(v):int(c) for v,c in zip(*np.unique(wt,return_counts=True))},'float_own':{'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'R_phi':EP-target,'R2':EL-target,'RJ':-sum(math.log(x) for x in ECs)-target,'Rfull':-math.log(Cfull)-target}}
print('float own',out['float_own'],'PodS formula target 1.5042213188874203; current n33 1.5059860904577344',flush=True);json.dump(out,open(P/'own_n33_candidate_build_phase95.json','w'),indent=1)
with gzip.open(P/'own_n33_candidate_D_phase95.pkl.gz','wb') as f:pickle.dump((D,wt),f)
print('saved D')
