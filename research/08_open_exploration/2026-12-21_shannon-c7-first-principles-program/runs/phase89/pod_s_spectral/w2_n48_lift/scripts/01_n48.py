#!/usr/bin/env python3
r"""Phase89 verify n48=n21(D7721)⊕n18(D2069)⊕n9Kopt(D47), direct small products, structural lift."""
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
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
def prod(A,B): return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
# MITM n21 split10+11, n18 split9+9, n9 split4+5 (reuse compact code)
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8); D10i=D10.astype(np.int16); D11i=D11.astype(np.int16)
def negtab(k):
 n=7**k; out=np.zeros(n,dtype=np.int64); tt=np.arange(n,dtype=np.int64); pl=1
 for _ in range(k): dg=tt%7; out+=((7-dg)%7)*pl; tt//=7; pl*=7
 return out
NEG21=negtab(7); NEG18=negtab(6); NEG9=negtab(3)
def mitm(K,nl,nr,neg):
 A=np.array(list(itertools.product([0,1,6],repeat=nl)),dtype=np.int8); B=np.array(list(itertools.product([0,1,6],repeat=nr)),dtype=np.int8); Ai=A.astype(np.int16); Bi=B.astype(np.int16)
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(A),dtype=np.int64); SR=np.zeros(len(B),dtype=np.int64)
 for r in K: SL=SL*7+((Ai@r[:nl].astype(np.int16))%7); SR=SR*7+((Bi@r[nl:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=neg[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,nl+nr),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([A[o[li]].astype(np.int64),B[ri].astype(np.int64)],axis=1)
def DM21(K): return mitm(K,10,11,NEG21)
def DM18(K): return mitm(K,9,9,NEG18)
def DM9(K): return mitm(K,4,5,NEG9)
# K rows
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K9=np.array(json.load(open(root/'phase88/pod_e_entropy/PHASE88_RESULTS.json'))['new_records']['n9_order_optimized_record']['K'],dtype=np.int64)
t0=time.time(); D21=DM21(K21); D18=DM18(K18); D9=DM9(K9)
r21=ev(D21,U1**np.sum(D21!=0,axis=1),21); r18=ev(D18,U1**np.sum(D18!=0,axis=1),18); r9=ev(D9,U1**np.sum(D9!=0,axis=1),9)
print('factor D',len(D21),len(D18),len(D9),'Rphi',r21['Rphi'],r18['Rphi'],r9['Rphi'],'sec',round(time.time()-t0,1),flush=True)
# full hitting factors
co={9:np.array(list(itertools.product(range(7),repeat=3)),dtype=np.int16),18:np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16),21:np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16)}
def hit(K,key):
 V=(co[key]@np.asarray(K,dtype=np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
h21=hit(K21,21); h18=hit(K18,18); h9=hit(K9,9); print('hits',h21,h18,h9,flush=True)
out={'factors':{'n21':{'K_rows':K21.tolist(),'rank':T.rank_mod(K21.tolist(),21),'hitting_bad':h21[1],'D':len(D21),'Z':float((U1**np.sum(D21!=0,axis=1)).sum()),**{k:r21[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n18':{'K_rows':K18.tolist(),'rank':T.rank_mod(K18.tolist(),18),'hitting_bad':h18[1],'D':len(D18),'Z':float((U1**np.sum(D18!=0,axis=1)).sum()),**{k:r18[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n9opt':{'K_rows':K9.tolist(),'rank':T.rank_mod(K9.tolist(),9),'hitting_bad':h9[1],'D':len(D9),'Z':float((U1**np.sum(D9!=0,axis=1)).sum()),**{k:r9[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}}}
# direct small products n27=n18⊕n9 D97243 and n30=n21⊕n9 D362887
D27=prod(D18,D9); w27=U1**np.sum(D27!=0,axis=1); r27=ev(D27,w27,27); print('direct n18+n9 D',len(D27),'Rphi',r27['Rphi'],'R2',r27['R2'],'sec',round(time.time()-t0,1),flush=True)
out['direct_n18_plus_n9']={'D':len(D27),'Z':float(w27.sum()),'access':'direct product D array full','Rphi':r27['Rphi'],'R2':r27['R2'],'RJ':r27['RJ'],'Rfull':r27['Rfull'],'Ea':r27['Ea'],'target':r27['target'],'Cfull':r27['Cfull'],'additive_Rphi':r18['Rphi']+r9['Rphi'],'diff_Rphi':r27['Rphi']-(r18['Rphi']+r9['Rphi']),'additive_R2':r18['R2']+r9['R2'],'diff_R2':r27['R2']-(r18['R2']+r9['R2']),'EC_concat':r18['EC']+r9['EC']}
D30=prod(D21,D9); w30=U1**np.sum(D30!=0,axis=1); r30=ev(D30,w30,30); print('direct n21+n9 D',len(D30),'Rphi',r30['Rphi'],'R2',r30['R2'],'sec',round(time.time()-t0,1),flush=True)
out['direct_n21_plus_n9']={'D':len(D30),'Z':float(w30.sum()),'access':'direct product D array full','Rphi':r30['Rphi'],'R2':r30['R2'],'RJ':r30['RJ'],'Rfull':r30['Rfull'],'Ea':r30['Ea'],'target':r30['target'],'Cfull':r30['Cfull'],'additive_Rphi':r21['Rphi']+r9['Rphi'],'diff_Rphi':r30['Rphi']-(r21['Rphi']+r9['Rphi']),'additive_R2':r21['R2']+r9['R2'],'diff_R2':r30['R2']-(r21['R2']+r9['R2']),'EC_concat':r21['EC']+r9['EC']}
# n48 structural blockdiag
K48=np.zeros((16,48),dtype=np.int64); K48[:7,:21]=K21; K48[7:13,21:39]=K18; K48[13:,39:48]=K9
Dprod=len(D21)*len(D18)*len(D9); add={'Rphi':r21['Rphi']+r18['Rphi']+r9['Rphi'],'R2':r21['R2']+r18['R2']+r9['R2'],'RJ':r21['RJ']+r18['RJ']+r9['RJ'],'Rfull':r21['Rfull']+r18['Rfull']+r9['Rfull'],'Ea':r21['Ea']+r18['Ea']+r9['Ea'],'target':r21['target']+r18['target']+r9['target'],'Cfull':r21['Cfull']*r18['Cfull']*r9['Cfull'],'Z':float((U1**np.sum(D21!=0,axis=1)).sum())*(float((U1**np.sum(D18!=0,axis=1)).sum()))*(float((U1**np.sum(D9!=0,axis=1)).sum()))}
out['n48']={'K48_rows':K48.tolist(),'rank':16,'D_product':Dprod,'Z_product':add['Z'],'hitting_method':'direct sum of three hitting codes: nonzero coefficient vector has first nonzero block whose K factor hits a coord 3/4; each factor full bad0 checked; only all-zero coefficient gives zero codeword (allowed); all7^16-1 nonzero/0bad by theorem','Rphi':add['Rphi'],'R2':add['R2'],'RJ':add['RJ'],'Rfull':add['Rfull'],'Ea':add['Ea'],'target':add['target'],'Cfull':add['Cfull'],'EC_concat':r21['EC']+r18['EC']+r9['EC']}
# equivalence sums
out['equivalences']={'n39_plus_n9':{'n39_Rphi':r21['Rphi']+r18['Rphi'],'plus_n9':r21['Rphi']+r18['Rphi']+r9['Rphi'],'D':Dprod//47*3 if False else Dprod,'note':'same n48'},'n30_plus_n18':{'n30_Rphi':r21['Rphi']+r9['Rphi'],'plus_n18':r21['Rphi']+r9['Rphi']+r18['Rphi']}}
out['comparison']={'new_n48_Rphi':add['Rphi'],'old_n48_record':2.1906430246775965,'improvement':2.1906430246775965-add['Rphi'],'expected_assignment_Rphi':2.18601180104486}
print('N48 Rphi',add['Rphi'],'R2',add['R2'],'RJ',add['RJ'],'Rfull',add['Rfull'],'Ea',add['Ea'],'target',add['target'],'Cfull',add['Cfull'],'Z',add['Z'],'D',Dprod,'sec',round(time.time()-t0,1),flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_n48_lift.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
