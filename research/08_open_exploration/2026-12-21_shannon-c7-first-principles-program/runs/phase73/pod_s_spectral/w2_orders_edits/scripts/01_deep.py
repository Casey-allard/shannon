#!/usr/bin/env python3
r"""Phase73 n21 D7317 full-kernel MITM orders/edits/shears. No kernel slicing."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=21):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
# full-kernel MITM n21 split 10+11
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
# negcode table for 7^7 codes
NEG=np.empty(7**7,dtype=np.int64); place=1; # build digitwise
for _ in range(7):
 # placeholder build below
 break
tmp=np.arange(7**7,dtype=np.int64); NEG[:]=0; place=1
for _ in range(7):
 dig=tmp%7; NEG+=((7-dig)%7)*place; tmp//=7; place*=7
print('MITM tables ready D10',len(D10),'D11',len(D11),flush=True)
def D21_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P
 SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
 for r in K:
  SL=SL*7+((D10@r[:10].astype(np.int64))%P); SR=SR*7+((D11@r[10:].astype(np.int64))%P)
 orderL=np.argsort(SL,kind='stable'); sortedL=SL[orderL]; uniqL,starts,cnts=np.unique(sortedL,return_index=True,return_counts=True)
 need=NEG[SR]; pos=np.searchsorted(uniqL,need); valid=(pos<len(uniqL)); posv=pos.copy(); posv[~valid]=0; valid &= (uniqL[posv]==need)
 idxR=np.nonzero(valid)[0]; countsR=cnts[posv[idxR]]
 if len(idxR)==0: return np.zeros((0,21),dtype=np.int64)
 total=int(countsR.sum()); starts_r=np.repeat(starts[posv[idxR]],countsR); offs=np.arange(total)-np.repeat(np.cumsum(countsR)-countsR,countsR); li=starts_r+offs; ri=np.repeat(idxR,countsR)
 return np.concatenate([D10[orderL[li]].astype(np.int64),D11[ri].astype(np.int64)],axis=1)
co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16)
def hit(K):
 V=(co7@(np.asarray(K,dtype=np.int16))%7); ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
K=np.array([[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,1,0,0,0,2,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,0,1,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,0,1,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]],dtype=np.int64)
t0=time.time(); D=D21_MITM(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),21)
print('BASE full MITM D',len(D),'rank',rank,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],'sec',round(time.time()-t0,1),flush=True)
ok,bad=hit(K); print('baseline hitting',ok,bad,flush=True)
out={'K21_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_bad':bad}
BUDGET=90.0; rng=np.random.default_rng(20261273)
# sign flip
Ds=D.copy(); Ds[:,0]=(-Ds[:,0])%P; rs=ev(Ds,w); out['sign_flip_col0']={'Rphi':rs['Rphi'],'R2':rs['R2'],'Rphi_diff':rs['Rphi']-base['Rphi'],'R2_diff':rs['R2']-base['R2']}; print('signflip',out['sign_flip_col0'],flush=True)
# orders
cache={}
def evp(p):
 p=tuple(int(x) for x in p)
 if p not in cache: cache[p]=ev(D[:,p],w)
 return cache[p]
best=(base['Rphi'],tuple(range(21)),base); bestR2=(base['R2'],tuple(range(21)),base); bestRJ=(base['RJ'],tuple(range(21)),base)
for a in range(21):
 for b in range(a+1,21):
  p=list(range(21)); p[a],p[b]=p[b],p[a]; rr=evp(p)
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('SWAP BEST',best[0],p,flush=True)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
print('210 swaps done',len(cache),'best',best[0],'bestR2',bestR2[0],'sec',round(time.time()-t0,1),flush=True)
for _ in range(40):
 if time.time()-t0>BUDGET*0.45: break
 p=rng.permutation(21).tolist(); rr=evp(p)
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('RAND BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
perm=list(best[1]); cur=best[0]; aev=0
for st in range(80):
 if time.time()-t0>BUDGET*0.58: break
 a,b=rng.choice(21,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=evp(p); aev+=1; temp=.0015*(1-st/80)+1e-5
 if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('ANNEAL BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
out['order_search']={'unique_evals':len(cache),'swaps':210,'random_perms':40,'anneal_evals':aev,'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']},'seconds':round(time.time()-t0,1)}
print('ORDER DONE',out['order_search'],flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# single edits free columns sample (free = [5,6,7,9,10,11,13,14,15,16,17,18,19,20])
piv={0,1,2,3,4,8,12}; free=[j for j in range(21) if j not in piv]; print('free',free,flush=True)
te=time.time(); edits=[]; tried=0; rankok=0; hitc=0
while tried<24 and time.time()-te<25:
 i=int(rng.integers(0,7)); j=int(rng.choice(free)); val=int(rng.integers(0,P));
 if val==K[i,j]: val=(val+1)%P
 tried+=1; K2=K.copy(); K2[i,j]=val
 if T.rank_mod(K2.tolist(),21)!=7: continue
 rankok+=1; ok2,bad2=hit(K2)
 if not ok2: continue
 hitc+=1; D2=D21_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=ev(D2,w2); edits.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist()})
edits.sort(key=lambda z:z['Rphi']); out['single_edits_sample']={'tried':tried,'rankok':rankok,'hitting':hitc,'seconds':round(time.time()-te,1),'best_Rphi':edits[0] if edits else None,'top5':[{k:v for k,v in e.items() if k!='K_rows'} for e in edits[:5]]}; print('edits done',tried,rankok,hitc,edits[0]['Rphi'] if edits else None,'sec',round(time.time()-te,1),flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# row replacements random sample10 full MITM
te=time.time(); rows=[]; trr=0; hitr=0
while trr<10 and time.time()-te<15:
 trr+=1; i=int(rng.integers(0,7)); K2=K.copy(); K2[i]=rng.integers(0,P,size=21)
 if T.rank_mod(K2.tolist(),21)!=7: continue
 ok2,bad2=hit(K2)
 if not ok2: continue
 hitr+=1; D2=D21_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=ev(D2,w2); rows.append({'row':i,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'K_rows':K2.tolist()})
rows.sort(key=lambda z:z['Rphi']); out['row_replacements_sample']={'tried':trr,'hitting':hitr,'seconds':round(time.time()-te,1),'best_Rphi':rows[0] if rows else None}; print('rows done',trr,hitr,rows[0]['Rphi'] if rows else None,flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_deep.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
