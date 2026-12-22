#!/usr/bin/env python3
r"""Phase91 verify n57=n21(D7721)^2⊕n15final(D563) additive blockdiag lift."""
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
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8); D10i=D10.astype(np.int16); D11i=D11.astype(np.int16)
NEG21=np.zeros(7**7,dtype=np.int64); tt=np.arange(7**7,dtype=np.int64); pl=1
for _ in range(7): dg=tt%7; NEG21+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM21(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
 for r in K: SL=SL*7+((D10i@r[:10].astype(np.int16))%7); SR=SR*7+((D11i@r[10:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG21[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,21),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D10[o[li]].astype(np.int64),D11[ri].astype(np.int64)],axis=1)
D7=np.array(list(itertools.product([0,1,6],repeat=7)),dtype=np.int8); D8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int8); D7i=D7.astype(np.int16); D8i=D8.astype(np.int16)
NEG15=np.zeros(7**5,dtype=np.int64); tt=np.arange(7**5,dtype=np.int64); pl=1
for _ in range(5): dg=tt%7; NEG15+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM15(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D7),dtype=np.int64); SR=np.zeros(len(D8),dtype=np.int64)
 for r in K: SL=SL*7+((D7i@r[:7].astype(np.int16))%7); SR=SR*7+((D8i@r[7:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG15[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,15),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D7[o[li]].astype(np.int64),D8[ri].astype(np.int64)],axis=1)
t0=time.time(); n27=json.load(open(root/'phase79/pod_s_spectral/w1_n27_n33/outputs/01_n27_n33_build.json'))['n27_new']; K21=np.array(n27['K_rows'],dtype=np.int64)[:7,:21]
n15=json.load(open(root/'phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json'))['factors']['n15final']; K15=np.array(n15['K_rows'],dtype=np.int64)
D21=DM21(K21); D15=DM15(K15); r21=ev(D21,U1**np.sum(D21!=0,axis=1),21); r15=ev(D15,U1**np.sum(D15!=0,axis=1),15)
# full hitting factors
co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16); co5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int16)
def hit(K,co):
 V=(co@np.asarray(K,dtype=np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
h21=hit(K21,co7); h15=hit(K15,co5); print('factors D',len(D21),len(D15),'Rphi',r21['Rphi'],r15['Rphi'],'hits',h21,h15,flush=True)
# blockdiag K57
K57=np.zeros((19,57),dtype=np.int64); K57[:7,:21]=K21; K57[7:14,21:42]=K21; K57[14:,42:57]=K15
rank=T.rank_mod(K57.tolist(),57);
# additive
add={'Rphi':2*r21['Rphi']+r15['Rphi'],'R2':2*r21['R2']+r15['R2'],'RJ':2*r21['RJ']+r15['RJ'],'Rfull':2*r21['Rfull']+r15['Rfull'],'Ea':2*r21['Ea']+r15['Ea'],'target':2*r21['target']+r15['target'],'Cfull':r21['Cfull']**2*r15['Cfull'],'Z':(float((U1**np.sum(D21!=0,axis=1)).sum())**2)*float((U1**np.sum(D15!=0,axis=1)).sum())}
Dprod=len(D21)**2*len(D15); print('K57 rank',rank,'D',Dprod,'Z',add['Z'],'Rphi',add['Rphi'],'R2',add['R2'],'RJ',add['RJ'],'Rfull',add['Rfull'],'Ea',add['Ea'],'target',add['target'],'Cfull',add['Cfull'],'sec',round(time.time()-t0,1),flush=True)
out={'factors':{'n21':{'K_rows':K21.tolist(),'rank':T.rank_mod(K21.tolist(),21),'hitting_bad':h21[1],'D':len(D21),'Z':float((U1**np.sum(D21!=0,axis=1)).sum()),**{k:r21[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n15final':{'K_rows':K15.tolist(),'rank':T.rank_mod(K15.tolist(),15),'hitting_bad':h15[1],'D':len(D15),'Z':float((U1**np.sum(D15!=0,axis=1)).sum()),**{k:r15[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}},'K57':{'K57_rows':K57.tolist(),'rank':rank,'D_product':Dprod,'Z_product':add['Z'],'hitting_method':'direct sum of three hitting codes (two n21, one n15): any nonzero coefficient vector has first nonzero block whose factor codeword hits coord3/4; each factor fully hit0bad verified; only all-zero gives zero codeword; all7^19-1 nonzero/0bad by theorem; full D 33.56B not enumerated','Rphi':add['Rphi'],'R2':add['R2'],'RJ':add['RJ'],'Rfull':add['Rfull'],'Ea':add['Ea'],'target':add['target'],'Cfull':add['Cfull'],'Z':add['Z'],'EC_concat':r21['EC']+r21['EC']+r15['EC']},'expected_assignment':{'Rphi':2.5812805763872247,'R2':1.6321934624568008,'RJ':1.1403015761585352,'Rfull':-1.2113256133350826,'Ea':20.219142380038307,'target':12.906296868175767},'comparison':{'our_Rphi':add['Rphi'],'diff_vs_assignment':add['Rphi']-2.5812805763872247,'prior_additive_min_status':'No explicit n57 additive record/min found in prior Phase79-81 recorded lift outputs; Phase84 grep n57 hits were candidate-count strings, not n57 records. This is newly recorded additive min from available factors, not an improvement over a previously recorded n57 additive min.','n57_combo':'n15final⊕n21⊕n21 = B+M²; per refreshed DP without new n9 this combo is optimal.'},'seconds_total':round(time.time()-t0,1)}
out['factors_sum_check']={'Rphi_sum':2*r21['Rphi']+r15['Rphi'],'R2_sum':2*r21['R2']+r15['R2']}
json.dump(out,open(OUT/'01_n57_lift.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
