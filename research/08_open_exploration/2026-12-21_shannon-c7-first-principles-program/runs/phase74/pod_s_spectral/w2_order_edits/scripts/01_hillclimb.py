#!/usr/bin/env python3
r"""Phase74 n21 D7317 current-ordered greedy swap hillclimb + edits. FULL MITM only."""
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
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
NEG=np.zeros(7**7,dtype=np.int64); tmp=np.arange(7**7,dtype=np.int64); place=1
for _ in range(7):
 dig=tmp%7; NEG+=((7-dig)%7)*place; tmp//=7; place*=7
def DM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
 for r in K: SL=SL*7+((D10@r[:10].astype(np.int64))%P); SR=SR*7+((D11@r[10:].astype(np.int64))%P)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,21),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D10[o[li]].astype(np.int64),D11[ri].astype(np.int64)],axis=1)
co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16)
def hit(K):
 V=(co7@(np.asarray(K,dtype=np.int16))%7); ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
def rref(K):
 A=np.asarray(K,dtype=np.int64)%P; rows,cols=A.shape; r=0; piv=[]
 for c in range(cols):
  p=None
  for i in range(r,rows):
   if A[i,c]%P!=0: p=i; break
  if p is None: continue
  A[[r,p]]=A[[p,r]]; inv=pow(int(A[r,c]),-1,P); A[r]=(A[r]*inv)%P
  for i in range(rows):
   if i!=r and A[i,c]%P!=0: A[i]=(A[i]-A[i,c]*A[r])%P
  r+=1; piv.append(c)
  if r==rows: break
 return A,piv
K=np.array([[1,0,0,0,0,0,0,1,0,4,0,0,0,1,2,0,0,5,3,0,0],[0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,0,2,0,0,0,3],[0,1,0,0,0,0,0,3,0,0,0,0,0,6,0,0,0,0,2,3,0],[0,0,1,0,0,0,0,0,0,0,0,3,0,0,5,5,0,0,0,0,0],[0,0,0,0,0,1,2,0,0,0,0,0,0,0,0,0,0,3,0,2,0],[0,0,0,0,0,0,0,0,1,0,2,1,0,0,0,0,4,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,0,0,3,0]],dtype=np.int64)
t0=time.time(); D=DM(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),21)
print('BASE D',len(D),'rank',rank,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],'sec',round(time.time()-t0,1),flush=True)
out={'K_current_ordered_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank}
BUDGET=105.0; rng=np.random.default_rng(20261274)
cache={tuple(range(21)):base}
def evp(p):
 p=tuple(int(x) for x in p)
 if p not in cache: cache[p]=ev(D[:,p],w)
 return cache[p]
best=(base['Rphi'],tuple(range(21)),base); bestR2=(base['R2'],tuple(range(21)),base); bestRJ=(base['RJ'],tuple(range(21)),base)
# greedy steepest swap hillclimb
cur=tuple(range(21)); rounds=[]
for rd in range(8):
 if time.time()-t0>BUDGET*0.62: rounds.append({'stopped':'budget'}); break
 b=(1e9,None,None); br=(1e9,None,None); bj=(1e9,None,None); n0=len(cache)
 for a in range(21):
  for bb in range(a+1,21):
   p=list(cur); p[a],p[bb]=p[bb],p[a]; rr=evp(p)
   if rr['Rphi']<b[0]-1e-14: b=(rr['Rphi'],tuple(p),rr)
   if rr['R2']<br[0]-1e-14: br=(rr['R2'],tuple(p),rr)
   if rr['RJ']<bj[0]-1e-14: bj=(rr['RJ'],tuple(p),rr)
   if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
   if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
   if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
 delta=(base['Rphi']-b[0]) if rd==0 else (cache[cur]['Rphi']-b[0])
 print('ROUND',rd,'cur',cache[cur]['Rphi'],'bestswap',b[0],'delta',delta,'evals',len(cache),'sec',round(time.time()-t0,1),flush=True)
 rounds.append({'round':rd,'cur_Rphi':cache[cur]['Rphi'],'best_swap_Rphi':b[0],'best_swap_perm':list(b[1]),'delta':delta,'evals':len(cache)})
 if b[0]<cache[cur]['Rphi']-1e-14: cur=b[1]
 else: print('LOCAL OPTIMUM any swap no improve',cur,flush=True); break
out['swap_hillclimb']={'rounds':rounds,'local_optimum_perm':list(cur),'local_optimum_Rphi':cache[cur]['Rphi'],'unique_evals':len(cache),'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']}}
print('HILL DONE best',best[0],best[1],'bestR2',bestR2[0],bestR2[1],'sec',round(time.time()-t0,1),flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# random full perms from best/current and annealing if budget remains
perm=list(best[1]); curval=best[0]; randN=0; aev=0
while time.time()-t0<BUDGET*0.80 and randN<30:
 p=rng.permutation(21).tolist(); rr=evp(p); randN+=1
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); perm=p; curval=rr['Rphi']; print('RAND BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
for st in range(100):
 if time.time()-t0>BUDGET*0.95: break
 a,b=rng.choice(21,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=evp(p); aev+=1; temp=.001*(1-st/100)+1e-5
 if rr['Rphi']<curval or rng.random()<math.exp(-(rr['Rphi']-curval)/temp): perm=p; curval=rr['Rphi']
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('ANNEAL BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
out['random_anneal_after']={'random_perms':randN,'anneal_evals':aev,'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']},'unique_evals':len(cache),'seconds':round(time.time()-t0,1)}
print('RAND ANNEAL DONE',out['random_anneal_after'],flush=True)
# validate best order full MITM/hitting
Kb=K[:,list(best[1])]; Db=DM(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit(Kb); rankb=T.rank_mod(Kb.tolist(),21)
out['best_order_validated']={'perm':list(best[1]),'K_ordered_rows':Kb.tolist(),'D':len(Db),'rank':rankb,'hitting_all823542':bool(okb.all()),'hitting_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
print('VALIDATED',len(Db),rankb,badb,rb['Rphi'],rb['R2'],flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_deep.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
