#!/usr/bin/env python3
r"""Phase77 n21 ordered D7633 full-MITM order hillclimb, random/anneal, local edits."""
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
for _ in range(7): dig=tmp%7; NEG+=((7-dig)%7)*place; tmp//=7; place*=7
D10i=D10.astype(np.int64); D11i=D11.astype(np.int64)
def DM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
 for r in K: SL=SL*7+((D10i@r[:10])%P); SR=SR*7+((D11i@r[10:])%P)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,21),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D10[o[li]].astype(np.int64),D11[ri].astype(np.int64)],axis=1)
co7f=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.float32)
def hit(K):
 V=np.rint(co7f@(np.asarray(K,dtype=np.float32))).astype(np.int32)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
K=np.array([[1,0,0,0,0,0,3,0,0,0,5,0,1,0,4,0,0,2,0,1,0],[0,1,0,0,0,0,2,0,0,0,0,0,6,0,0,0,0,0,3,3,0],[0,0,1,0,0,0,0,0,5,0,0,3,0,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,4,0,3,0,4,6,0,0,2,0,0,6,0,1],[0,0,0,0,1,0,0,0,0,0,3,0,0,2,0,0,0,0,2,0,0],[0,0,0,0,0,1,0,2,0,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,5,0,0,0,1,0,3,0,0]],dtype=np.int64)
t0=time.time(); D=DM(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),21); okb,badb=hit(K)
print('BASE D',len(D),'rank',rank,'hitbad',badb,'Rphi',base['Rphi'],'R2',base['R2'],'sec',round(time.time()-t0,1),flush=True)
out={'K_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_all823542':bool(okb),'hitting_bad':badb}
BUDGET=100.0; rng=np.random.default_rng(20261276); cache={tuple(range(21)):base}
def evp(p):
 p=tuple(int(x) for x in p)
 if p not in cache: cache[p]=ev(D[:,p],w)
 return cache[p]
best=(base['Rphi'],tuple(range(21)),base); bestR2=(base['R2'],tuple(range(21)),base); bestRJ=(base['RJ'],tuple(range(21)),base)
# greedy steepest swap hillclimb until no improving any-swap
cur=tuple(range(21)); rounds=[]
for rd in range(8):
 if time.time()-t0>BUDGET*0.55: rounds.append({'stopped':'budget'}); break
 b=(1e9,None,None); n0=len(cache)
 for a in range(21):
  for bb in range(a+1,21):
   p=list(cur); p[a],p[bb]=p[bb],p[a]; rr=evp(p)
   if rr['Rphi']<b[0]-1e-14: b=(rr['Rphi'],tuple(p),rr)
   if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
   if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
   if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
 curval=cache[cur]['Rphi']; delta=curval-b[0]
 print('ROUND',rd,'cur',curval,'bestswap',b[0],'delta',delta,'evals',len(cache),'sec',round(time.time()-t0,1),flush=True)
 rounds.append({'round':rd,'cur_Rphi':curval,'best_swap_Rphi':b[0],'best_swap_perm':list(b[1]),'delta':delta,'evals':len(cache)})
 if delta>1e-14: cur=b[1]
 else: print('LOCAL OPTIMUM',cur,curval,flush=True); break
out['swap_hillclimb']={'rounds':rounds,'local_optimum_perm':list(cur),'local_optimum_Rphi':cache[cur]['Rphi'],'unique_evals':len(cache),'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']}}
print('HILL DONE best',best[0],list(best[1]),'bestR2',bestR2[0],list(bestR2[1]),'sec',round(time.time()-t0,1),flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# random perms then anneal from best
perm=list(best[1]); bval=best[0]; randN=0; aev=0
while time.time()-t0<BUDGET*0.72 and randN<50:
 p=rng.permutation(21).tolist(); rr=evp(p); randN+=1
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); perm=p; bval=rr['Rphi']; print('RAND BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
for st in range(120):
 if time.time()-t0>BUDGET*0.88: break
 a,b=rng.choice(21,2,replace=False); p=perm[:]; p[a],p[b]=p[b],p[a]; rr=evp(p); aev+=1; temp=.0008*(1-st/120)+1e-5
 if rr['Rphi']<bval or rng.random()<math.exp(-(rr['Rphi']-bval)/temp): perm=p; bval=rr['Rphi']
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('ANNEAL BEST',best[0],p,flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
out['random_anneal']={'random_perms':randN,'anneal_evals':aev,'unique_evals':len(cache),'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi']}}
print('RAND ANNEAL DONE',out['random_anneal'],flush=True); json.dump(out,open(OUT/'01_deep.json','w'),indent=2)
# local edits: scan free columns with full MITM/hitting, time-limited
# canonical RREF pivots/free of current ordered rowspace
A=K.copy()%P; pivset=[]; r=0
for c in range(21):
 pp=None
 for ii in range(r,7):
  if A[ii,c]%P: pp=ii; break
 if pp is None: continue
 A[[r,pp]]=A[[pp,r]]; inv=pow(int(A[r,c]),-1,P); A[r]=(A[r]*inv)%P
 for ii in range(7):
  if ii!=r and A[ii,c]%P: A[ii]=(A[ii]-A[ii,c]*A[r])%P
 r+=1; pivset.append(c)
 if r==7: break
free=[j for j in range(21) if j not in set(pivset)]; print('rref pivots',pivset,'free',free,flush=True)
out['rref_pivots']=pivset; out['free_cols']=free
edits=[]; tried=0; rankok=0; hitc=0; te=time.time()
for i in range(7):
 for j in free:
  for val in range(P):
   if val==K[i,j]: continue
   if time.time()-t0>BUDGET: break
   tried+=1; K2=K.copy(); K2[i,j]=val
   if T.rank_mod(K2.tolist(),21)!=7: continue
   rankok+=1; ok,bad=hit(K2)
   if not ok: continue
   hitc+=1; D2=DM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=ev(D2,w2); edits.append({'edit':[i,j,val],'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist()})
  if time.time()-t0>BUDGET: break
 if time.time()-t0>BUDGET: break
edits.sort(key=lambda z:z['Rphi']); out['single_edits_free_scan']={'tried':tried,'rankok':rankok,'hitting':hitc,'seconds':round(time.time()-te,1),'best_Rphi':edits[0] if edits else None,'top5':[{k:v for k,v in e.items() if k!='K_rows'} for e in edits[:5]]}
print('EDITS DONE tried',tried,'rankok',rankok,'hit',hitc,'best',edits[0]['Rphi'] if edits else None,'sec',round(time.time()-te,1),flush=True)
# validate best order full MITM + hitting
Kb=K[:,list(best[1])]; Db=DM(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit(Kb); rankb=T.rank_mod(Kb.tolist(),21)
out['best_order_validated']={'perm':list(best[1]),'K_ordered_rows':Kb.tolist(),'D':len(Db),'rank':rankb,'hitting_all823542':bool(okb),'hitting_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
print('VALIDATED',len(Db),rankb,badb,rb['Rphi'],rb['R2'],flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_deep.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
