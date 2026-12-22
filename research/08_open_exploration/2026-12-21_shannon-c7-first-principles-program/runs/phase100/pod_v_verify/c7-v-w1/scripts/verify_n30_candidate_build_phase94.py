#!/usr/bin/env python3
"""Independently reconstruct PodE w1 n30 candidate K, rank, full signed kernel D via complete MITM cosets, count/uniqueness/kernel, float stats."""
import sys,json,itertools,time,math,pickle
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent));from own_n18new_eval import rref,phi as phi_own
P=Path('outputs');root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program';cand=json.load(open(root+'/runs/phase94/pod_e_entropy/members/c7-e-w1/outputs/03_candidate_new_best.json'));K=np.array(cand['candidate_rows'],dtype=np.int64)%7
R,piv=rref(K.tolist());print('candidate K shape',K.shape,'rank',len(R),'pivots',piv,'RREF==K',R==K.tolist(),'piv matches worker',piv==cand['pivots'],flush=True)
F=json.load(open('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase79/pod_v_verify/c7-v-w1/outputs/own_factors_phase79.json'));K21=F['n21_D7721']['K'];K9=F['n15_D563'].get('K') if False else None
K9=K[7:,:9].tolist()  # candidate bottom rows are KORDER; use actual candidate bottom rows
# expected structure B-first: top rows [U|K21], bottom [K9|0]
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64);U=np.zeros((7,9),dtype=np.int64);U[:,5]=(-tstar)%7
Kexp=np.zeros((10,30),dtype=np.int64);Kexp[:7,9:]=K21;Kexp[7:,:9]=K9;Kexp[:7,:9]=U
print('matches F2 B-first expected structure?',np.array_equal(K%7,Kexp%7),flush=True)
# MITM enumerate ternary x in F7^21 for targets 0,tstar,-tstar
K21a=np.array(K21,dtype=np.int64)%7;n=21;cut=10
def syndrome(vs,cols):
 return tuple(int(x%7) for x in (vs@K21a[:,cols].T))
def enum_half(cols):
 d={}
 for vals in itertools.product((-1,0,1),repeat=len(cols)):
  v=np.array(vals,dtype=np.int64);w=int(np.count_nonzero(v));sy=syndrome(v,cols);d.setdefault(sy,[]).append((v,w))
 return d
t0=time.time();Lh=enum_half(list(range(cut)));Rh=enum_half(list(range(cut,n)));print('MITM halves',sum(len(v) for v in Lh.values()),sum(len(v) for v in Rh.values()),'sec',round(time.time()-t0,2),flush=True)
def coset(tvec):
 t=np.array(tvec,dtype=np.int64)%7;out=[];cnt=0
 for sy,ls in Lh.items():
  need=tuple(int((t[r]-sy[r])%7) for r in range(7));rs=Rh.get(need)
  if not rs:continue
  for v1,w1 in ls:
   for v2,w2 in rs:
    out.append((v1,v2,w1+w2));cnt+=1
 return out
targets=[('zero',[0]*7),('plus',tstar.tolist()),('minus',((-(tstar))%7).tolist())];cosets={}
for name,tv in targets:
 t0=time.time();c=coset(tv);cosets[name]=c;arr=np.array([v1.tolist()+v2.tolist() for v1,v2,w in c],dtype=np.int8);w=np.array([w for v1,v2,w in c],dtype=np.int16);tv=np.array(tv,dtype=np.int64)%7;bad=int(np.count_nonzero(np.any(((arr.astype(np.int64)@K21a.T-tv)%7)!=0,axis=1)));print('coset',name,'count',len(c),'weightsum',int(w.sum()),'rows_bad_syndrome',bad,'target',tv.tolist(),'sec',round(time.time()-t0,2),flush=True);cosets[name]=(arr,w)
# verify zero coset equals own D21 count7721 and hist
print('zero count expected7721',len(cosets['zero'][0]),'weights hist',dict(zip(*np.unique(cosets['zero'][1],return_counts=True))),flush=True)
# D9 signed kernel enumerate complete
D9=[];w9=[]
for y in itertools.product((-1,0,1),repeat=9):
 yy=np.array(y,dtype=np.int64)
 if np.all((yy@np.array(K9,dtype=np.int64).T)%7==0):D9.append(yy);w9.append(int(np.count_nonzero(yy)))
D9=np.array(D9,dtype=np.int64);w9=np.array(w9);print('D9 count',len(D9),'y5 distribution',{int(v):int(c) for v,c in zip(*np.unique(D9[:,5],return_counts=True))},'weight hist',{int(v):int(c) for v,c in zip(*np.unique(w9,return_counts=True))},flush=True)
# candidate exact D rows y then x; target = y5*tstar
partsD=[];partsw=[];total=0
for i in range(len(D9)):
 y=D9[i];y5=int(y[5]);name='zero' if y5==0 else ('plus' if y5==1 else 'minus');X,W=cosets[name];m=len(X);Y=np.broadcast_to(y,(m,9));partsD.append(np.concatenate([Y,X],axis=1).astype(np.int8));partsw.append(W+w9[i]);total+=m
D=np.concatenate(partsD);wt=np.concatenate(partsw).astype(np.int16)
print('D built shape',D.shape,'total',total,'expected355543',len(D)==355543,flush=True)
# verify kernel and uniqueness
t0=time.time();bad=int(np.count_nonzero(np.any((D.astype(np.int64)@K.T)%7!=0,axis=1)));print('kernel bad rows',bad,'sec',round(time.time()-t0,2),flush=True)
cat=D.astype(np.int64)+1;codes=cat@np.array([3**(29-i) for i in range(30)],dtype=np.int64);uniq=int(len(np.unique(codes)));print('unique',uniq,'D_unique',uniq==len(D),flush=True)
# float stats own
u=1/(2*math.cos(math.pi/7));p=np.array([u**int(x) for x in wt],dtype=np.float64);Z=float(p.sum());p=p/Z
parent=np.zeros(len(D),dtype=np.int64);mass=np.array([1.0]);EP=0.0;EL=0.0;ECs=[];groupsizes=[]
for lev in range(30):
 key=parent*3+(D[:,lev].astype(np.int64)+1);uk,inv=np.unique(key,return_inverse=True);mc=np.bincount(inv,weights=p,minlength=len(uk));par=(uk//3).astype(np.int64);mp=mass[par];ratio=mc/mp;C=np.clip(np.bincount(par,weights=ratio*ratio,minlength=len(mass)),1/3,1.0);ph=np.array([phi_own(float(c)) for c in C]);EP+=float(mass@ph);EL+=float(mass@(-np.log(C)));ECs.append(float(mass@C));groupsizes.append(len(uk));parent=inv;mass=mc
Ea=float((wt*p).sum());target=Ea*math.log(1/u);Cfull=float((p*p).sum());out={'K':K.tolist(),'rank':len(R),'pivots':piv,'RREF_equals_K':R==K.tolist(),'hitting_theorem':'F2 block-triangular B-first [[U,K21],[K9,0]]: for message a!=0 x=aK21 hits all coordinates by K21 hit; a=0,b!=0 bottom y=bK9 hits by K9 hit; factors own hit n21 823542bad0,n9 342bad0; all7^10−1 nonzero hit bad0 (inductive direct-sum outer proof; no 282M brute needed)','D_size':len(D),'D_unique':uniq,'kernel_bad':bad,'coset_counts':{k:len(v[0]) for k,v in cosets.items()},'D9_count':len(D9),'weight_hist':{int(v):int(c) for v,c in zip(*np.unique(wt,return_counts=True))},'float_own':{'Z':Z,'Ea':Ea,'target':target,'Cfull':Cfull,'R_phi':EP-target,'R2':EL-target,'RJ':-sum(math.log(x) for x in ECs)-target,'Rfull':-math.log(Cfull)-target},'groupsizes':groupsizes}
print('own float',out['float_own'],'worker full',cand['full_float'],flush=True);json.dump(out,open(P/'own_n30_candidate_build_phase94.json','w'),indent=1)
# save D compact npy/pickle for next exact step inside our outputs? npy allowed only "no PodV pycache/npy" from prior? instructions earlier said no PodV pycache/npy for role? Phase94 prompt doesn't repeat no npy, but avoid npy; save compressed npz? It's binary not npy; better pickle in outputs maybe readable; save D/wt pickle? policy "no PodV pycache/npy"; pickle okay maybe. We'll save outputs/own_n30_candidate_D_phase94.pkl.gz? gzip pickle; use for next. 
import gzip
with gzip.open(P/'own_n30_candidate_D_phase94.pkl.gz','wb') as gf: pickle.dump((D,wt),gf)
print('saved D')
