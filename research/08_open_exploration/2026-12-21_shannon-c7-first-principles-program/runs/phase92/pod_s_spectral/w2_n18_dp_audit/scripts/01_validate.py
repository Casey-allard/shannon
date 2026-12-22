#!/usr/bin/env python3
import itertools,json,math,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
def ev(D,w,n=18):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([T.phi(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
D9box=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); D9i=D9box.astype(np.int16)
NEG=np.zeros(7**6,dtype=np.int64); tt=np.arange(7**6,dtype=np.int64); pl=1
for _ in range(6): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM18(K):
 K=np.asarray(K,dtype=np.int64)%7; SL=np.zeros(len(D9box),dtype=np.int64); SR=np.zeros(len(D9box),dtype=np.int64)
 for r in K: SL=SL*7+((D9i@r[:9].astype(np.int16))%7); SR=SR*7+((D9i@r[9:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D9box[o[li]].astype(np.int64),D9box[ri].astype(np.int64)],axis=1)
K=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
D=DM18(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w)
raw=json.load(open(OUT/'dp18_raw.json')); target=base['target']; print('raw',{k:raw[k] for k in ['dp_Phi','dp_Neg','dp_J','ways_optimal_Rphi','min_R2_order','min_J_order']}); print('base',base['Rphi'],base['R2'],base['RJ'],'target',target); print('implied',raw['dp_Phi']-target,raw['dp_Neg']-target,raw['dp_J']-target)
samples=raw['optimal_orders_sample']; allfirst9=all(o[:9]==list(range(9)) for o in samples); alltailperm=all(sorted(o[9:])==list(range(9,18)) for o in samples); print('samples',len(samples),allfirst9,alltailperm)
vals=[]
for o in samples[:5]:
 rr=ev(D[:,o],w); vals.append((rr['Rphi'],rr['R2'],rr['RJ']))
print('opt sample vals',vals)
rR2=ev(D[:,raw['min_R2_order']],w); rRJ=ev(D[:,raw['min_J_order']],w)
print('minR2 direct',rR2['Rphi'],rR2['R2'],rR2['RJ']); print('minRJ direct',rRJ['Rphi'],rRJ['R2'],rRJ['RJ'])
out={'independent_exact_dp':{'method':'C++ bottom-up subset DP over all2^18=262144 masks using exact projection partitions/parent refinement; independent implementation from w1; phi7 closed-form active branch; DP costs all N*18; forward+backward; optimal path count.','raw':raw,'target_python_trie':target,'implied_Rphi':raw['dp_Phi']-target,'implied_R2':raw['dp_Neg']-target,'implied_RJ':raw['dp_J']-target,'agreement_with_w1_mincost':abs(raw['dp_Phi']-4.56522267466744)},'base_python':{k:base[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'optimal_class':{'ways':raw['ways_optimal_Rphi'],'9fact':math.factorial(9),'first9_fixed':allfirst9,'last9_any_perm':alltailperm,'sample_count':len(samples),'description':'all sampled optimal Rphi orders have first9 coordinates exactly [0..8]; last9 coordinates9..17 in any order; count=9!=362880.'},'secondary_direct':{'min_R2_order':raw['min_R2_order'],'min_R2_direct':{k:rR2[k] for k in ['Rphi','R2','RJ','target','Ea','Cfull']},'min_J_order':raw['min_J_order'],'min_J_direct':{k:rRJ[k] for k in ['Rphi','R2','RJ','target','Ea','Cfull']}},'no_lower_Rphi':(raw['dp_Phi']-target)>=base['Rphi']-1e-8,'improvement_Rphi':(raw['dp_Phi']-target)-base['Rphi']}
json.dump(out,open(OUT/'01_dp_validation.json','w'),indent=2); print('saved')
