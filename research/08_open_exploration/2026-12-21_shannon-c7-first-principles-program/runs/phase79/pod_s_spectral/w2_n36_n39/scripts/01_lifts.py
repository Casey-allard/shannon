#!/usr/bin/env python3
r"""Phase79 independent n36=n21(D7721)⊕n15final, n39=n21⊕n18new lifts."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
# MITM n21
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
NEG=np.zeros(7**7,dtype=np.int64); tmp=np.arange(7**7,dtype=np.int64); place=1
for _ in range(7): dig=tmp%7; NEG+=((7-dig)%7)*place; tmp//=7; place*=7
D10i=D10.astype(np.int64); D11i=D11.astype(np.int64)
def DM21(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
 for r in K: SL=SL*7+((D10i@r[:10])%P); SR=SR*7+((D11i@r[10:])%P)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,21),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D10[o[li]].astype(np.int64),D11[ri].astype(np.int64)],axis=1)
# MITM n15 split7+8
D7=np.array(list(itertools.product([0,1,6],repeat=7)),dtype=np.int8); D8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int8); D7i=D7.astype(np.int64); D8i=D8.astype(np.int64)
def DM15(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D7),dtype=np.int64); SR=np.zeros(len(D8),dtype=np.int64)
 for r in K: SL=SL*7+((D7i@r[:7])%P); SR=SR*7+((D8i@r[7:])%P)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); neg=np.zeros(7**5,dtype=np.int64); tt=np.arange(7**5,dtype=np.int64); pl=1
 for _ in range(5): dg=tt%7; neg+=((7-dg)%7)*pl; tt//=7; pl*=7
 need=neg[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,15),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D7[o[li]].astype(np.int64),D8[ri].astype(np.int64)],axis=1)
# MITM n18 split9+9
D9box=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); D9i=D9box.astype(np.int64)
def DM18(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D9box),dtype=np.int64); SR=np.zeros(len(D9box),dtype=np.int64)
 for r in K: SL=SL*7+((D9i@r[:9])%P); SR=SR*7+((D9i@r[9:])%P)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); neg=np.zeros(7**6,dtype=np.int64); tt=np.arange(7**6,dtype=np.int64); pl=1
 for _ in range(6): dg=tt%7; neg+=((7-dg)%7)*pl; tt//=7; pl*=7
 need=neg[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,18),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D9box[o[li]].astype(np.int64),D9box[ri].astype(np.int64)],axis=1)
def prod(A,B): return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
b=json.load(open(root/'phase69/pod_s_spectral/w5_phase69_audit/outputs/phase69_baselines.json'))['n15_final_D563']; K15=np.array(b['K15_rows'],dtype=np.int64)
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
t0=time.time(); D21=DM21(K21); D15=DM15(K15); D18=DM18(K18)
r21=ev(D21,U1**np.sum(D21!=0,axis=1),21); r15=ev(D15,U1**np.sum(D15!=0,axis=1),15); r18=ev(D18,U1**np.sum(D18!=0,axis=1),18)
print('factor D',len(D21),len(D15),len(D18),'Rphi',r21['Rphi'],r15['Rphi'],r18['Rphi'],'sec',round(time.time()-t0,1),flush=True)
# factor full hitting & rank
co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16); co5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int16); co6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16)
def hit(K,co):
 V=(co@np.asarray(K,dtype=np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
h21=hit(K21,co7); h15=hit(K15,co5); h18=hit(K18,co6)
print('hits',h21,h15,h18,flush=True)
out={'factors':{'n21':{'K_rows':K21.tolist(),'rank':T.rank_mod(K21.tolist(),21),'hitting':h21[0],'hitting_bad':h21[1],'Z':float((U1**np.sum(D21!=0,axis=1)).sum()),**{k:r21[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n15final':{'K_rows':K15.tolist(),'rank':T.rank_mod(K15.tolist(),15),'hitting':h15[0],'hitting_bad':h15[1],'Z':float((U1**np.sum(D15!=0,axis=1)).sum()),**{k:r15[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n18new':{'K_rows':K18.tolist(),'rank':T.rank_mod(K18.tolist(),18),'hitting':h18[0],'hitting_bad':h18[1],'Z':float((U1**np.sum(D18!=0,axis=1)).sum()),**{k:r18[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}}}
def liftrec(K1,K2,r1,r2):
 K=np.zeros((K1.shape[0]+K2.shape[0],K1.shape[1]+K2.shape[1]),dtype=np.int64); K[:K1.shape[0],:K1.shape[1]]=K1; K[K1.shape[0]:,K1.shape[1]:]=K2
 return {'K_rows':K.tolist(),'rank_sum':T.rank_mod(K1.tolist(),K1.shape[1])+T.rank_mod(K2.tolist(),K2.shape[1]),'D_product':len(D21)* (len(D15) if K2.shape[1]==15 else len(D18)),'Z_product':(float((U1**np.sum(D21!=0,axis=1)).sum())* float((U1**np.sum((D15 if K2.shape[1]==15 else D18)!=0,axis=1)).sum())),'hitting_method':'direct sum of two hitting codes: if first-block coefficient vector nonzero K1 nonzero hits first block; else K2 nonzero hits second block; factor hits fully verified; all product nonzero/0bad','Rphi':r1['Rphi']+r2['Rphi'],'R2':r1['R2']+r2['R2'],'RJ':r1['RJ']+r2['RJ'],'Rfull':r1['Rfull']+r2['Rfull'],'Ea':r1['Ea']+r2['Ea'],'target':r1['target']+r2['target'],'Cfull':r1['Cfull']*r2['Cfull'],'EC_concat':r1['EC']+r2['EC']}
out['n36']=liftrec(K21,K15,r21,r15); out['n39']=liftrec(K21,K18,r21,r18)
out['comparison']={'n36_Rphi':out['n36']['Rphi'],'n36_previous_additive_min':1.6402974073200598,'n36_improvement':1.6402974073200598-out['n36']['Rphi'],'n39_Rphi':out['n39']['Rphi'],'n39_previous_additive_min':1.7808284354017636,'n39_improvement':1.7808284354017636-out['n39']['Rphi']}
print('n36', {k:out['n36'][k] for k in ['rank_sum','D_product','Z_product','Rphi','R2','RJ','Rfull','Ea','target','Cfull']},flush=True)
print('n39', {k:out['n39'][k] for k in ['rank_sum','D_product','Z_product','Rphi','R2','RJ','Rfull','Ea','target','Cfull']},flush=True)
print('comparison',out['comparison'],flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_lifts.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
