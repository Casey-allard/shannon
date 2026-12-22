#!/usr/bin/env python3
r"""Phase68 independent n21/n24 products and additive factor lattice."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); code=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i]; pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); mp=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); mq=np.bincount(invpair,weights=w); j=np.searchsorted(upref,upair//7); grp=(mq/np.maximum(mp[j],1e-300))**2
  C=np.bincount(j,weights=grp,minlength=len(upref)); C=np.clip(C,1/7,1)
  EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN)
 return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
def kern(rows,n):
 D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int64); mask=np.ones(len(D),bool)
 for r in rows: mask &= ((D@np.array(r,dtype=np.int64))%P)==0
 return D[mask]
def prod(A,B): return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
D7=np.array(list(itertools.product([0,1,6],repeat=7)),dtype=np.int64); D8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int64)
def D15_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D7),dtype=np.int64); SR=np.zeros(len(D8),dtype=np.int64)
 for r in K: SL=SL*P+((D7@r[:7])%P); SR=SR*P+((D8@r[7:])%P)
 by={}
 for i,c in enumerate(SL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(SR.tolist()):
  t=c; ds=[0]*5
  for q in range(4,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(5): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),15),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:7]=D7[i]; D[q,7:]=D8[j]
 return D
t0=time.time(); K15=np.array([[1,0,0,0,0,2,0,0,0,0,0,4,2,0,0],[0,1,0,0,0,0,3,5,6,2,0,0,0,1,0],[0,0,1,0,0,0,0,0,2,0,0,0,0,3,0],[0,0,0,1,0,0,0,5,0,0,4,0,0,0,0],[0,0,0,0,1,0,0,0,2,5,0,0,3,2,2]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64); K9=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64); Kline=np.array([[1,2,3]],dtype=np.int64)
D15=D15_MITM(K15); D6=kern(K6,6); D9=kern(K9,9); Dline=kern(Kline,3)
w15=U1**np.sum(D15!=0,axis=1); w6=U1**np.sum(D6!=0,axis=1); w9=U1**np.sum(D9!=0,axis=1); wl=U1**np.sum(Dline!=0,axis=1)
r15=evald(D15,w15,15); r6=evald(D6,w6,6); r9=evald(D9,w9,9); rl=evald(Dline,wl,3)
print('factors D',len(D15),len(D6),len(D9),len(Dline),'Rphi',r15['Rphi'],r6['Rphi'],r9['Rphi'],rl['Rphi'],flush=True)
out={'factors':{'n15new':{'K_rows':K15.tolist(),'rank':T.rank_mod(K15.tolist(),15),'D':len(D15),'Z':float(w15.sum()),**{k:r15[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n6min':{'K_rows':K6.tolist(),'D':len(D6),'Z':float(w6.sum()),**{k:r6[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull']}},'n9C1':{'K_rows':K9.tolist(),'D':len(D9),'Z':float(w9.sum()),**{k:r9[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull']}},'H3':{'K_rows':Kline.tolist(),'D':len(Dline),'Z':float(wl.sum()),**{k:rl[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull']}}}}
# full hitting n15 factor check
co5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int64); V=(co5@K15)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; out['factors']['n15new']['hitting_bad']=int(np.sum(~ok)); print('n15 hit bad',int(np.sum(~ok)),flush=True)
# n21 product
D21=prod(D15,D6); w21=U1**np.sum(D21!=0,axis=1); r21=evald(D21,w21,21); K21=np.zeros((7,21),dtype=np.int64); K21[:5,:15]=K15; K21[5:,15:]=K6
print('n21 D',len(D21),'Rphi',r21['Rphi'],'R2',r21['R2'],flush=True)
co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16); V21=(co7@K21.astype(np.int16))%7; ok21=np.any((V21==3)|(V21==4),axis=1); ok21[0]=True; bad21=int(np.sum(~ok21)); print('n21 hit bad',bad21,'rank',T.rank_mod(K21.tolist(),21),flush=True)
out['n21']={'K_rows':K21.tolist(),'rank':T.rank_mod(K21.tolist(),21),'D':len(D21),'Z':float(w21.sum()),'hitting_all823542':bool(ok21.all()),'hitting_bad':bad21,**{k:r21[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
# n24 product stats additive (no direct n24 evald int64 overflow)
D24=prod(D15,D9); w24=U1**np.sum(D24!=0,axis=1); K24=np.zeros((8,24),dtype=np.int64); K24[:5,:15]=K15; K24[5:,15:]=K9
print('n24 D',len(D24),'Z',float(w24.sum()),'rank',T.rank_mod(K24.tolist(),24),flush=True)
Rphi24=r15['Rphi']+r9['Rphi']; R224=r15['R2']+r9['R2']; RJ24=r15['RJ']+r9['RJ']; Rfull24=r15['Rfull']+r9['Rfull']; Ea24=r15['Ea']+r9['Ea']; target24=r15['target']+r9['target']; Cfull24=r15['Cfull']*r9['Cfull']
out['n24']={'K_rows':K24.tolist(),'rank':T.rank_mod(K24.tolist(),24),'D':len(D24),'Z':float(w24.sum()),'hitting_note':'Direct sum of two hitting codes: every nonzero c has first5 part nonzero (hits first15 via K15) or next3 part nonzero (hits last9 via K9); expected all5764800/0bad; full 5.76M enumeration not run','Rphi_additive':Rphi24,'R2_additive':R224,'RJ_additive':RJ24,'Rfull_additive':Rfull24,'Ea_additive':Ea24,'target_additive':target24,'Cfull_additive':Cfull24,'EC_additive':r15['EC']+r9['EC'],'direct_eval_note':'n=24 prefix code overflows int64; additive prediction only'}
print('n24 additive',Rphi24,R224,RJ24,Rfull24,Ea24,target24,Cfull24,flush=True)
# additivity diffs n21
out['n21_additivity']={'diff_Rphi':r21['Rphi']-(r15['Rphi']+r6['Rphi']),'diff_R2':r21['R2']-(r15['R2']+r6['R2']),'diff_RJ':r21['RJ']-(r15['RJ']+r6['RJ']),'diff_Rfull':r21['Rfull']-(r15['Rfull']+r6['Rfull']),'Rphi_sum':r15['Rphi']+r6['Rphi'],'R2_sum':r15['R2']+r6['R2'],'RJ_sum':r15['RJ']+r6['RJ'],'Rfull_sum':r15['Rfull']+r6['Rfull']}
print('additivity21',out['n21_additivity'],flush=True)
# lattice DP lengths15..30 factors (len,Krow,Rphi,R2,Rfull,RJ,Ea,target,Cfull)
factors=[('H3',3,rl['Rphi'],rl['R2'],rl['Rfull'],rl['RJ'],rl['Ea'],rl['target'],rl['Cfull']),('n6min',6,r6['Rphi'],r6['R2'],r6['Rfull'],r6['RJ'],r6['Ea'],r6['target'],r6['Cfull']),('n9C1',9,r9['Rphi'],r9['R2'],r9['Rfull'],r9['RJ'],r9['Ea'],r9['target'],r9['Cfull']),('n12new',12,.5590882802896164,.3340663669789663,-.1444046802902026,None,None,None,None),('n15new',15,r15['Rphi'],r15['R2'],r15['Rfull'],r15['RJ'],r15['Ea'],r15['target'],r15['Cfull'])]
# DP Rphi minimal for length n; allow repeat; reconstruct list
NMAX=30; dp={0:(0.0,[])}
for n in range(1,NMAX+1):
 best=None
 for nm,L,v,_,_,_,_,_,_ in factors:
  if n>=L and (n-L) in dp:
   cand=dp[n-L][0]+v; combo=dp[n-L][1]+[nm]
   if best is None or cand<best[0]-1e-15: best=(cand,combo)
 if best is not None: dp[n]=best
table={}
current={15:.7000072712166161,18:.8524971950493065,21:.9887710714387765,24:1.118176560579}
for n in range(15,31):
 if n not in dp: continue
 val,combo=dp[n]; row={'additive_min_Rphi':val,'combo':combo}; 
 if n in current: row['current_record_reference']=current[n]; row['additive_vs_current']=val-current[n]
 table[str(n)]=row
out['additive_lattice']={'table':table,'note':'Exact DP over available factors H3(3),n6min(6),n9C1(9),n12new(12),n15new(15); additive identity-order Rphi; n18 current ordered record beats additive identity by .0000007391.'}
print('LATTICE',json.dumps(table,indent=1),flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_products_lattice.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
