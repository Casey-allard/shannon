#!/usr/bin/env python3
r"""Phase86 exhaustive n12 D153 single-entry/column shear/replacement + orders; full MITM/hitting."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=12):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
D6=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int16)
NEG=np.zeros(7**4,dtype=np.int64); tt=np.arange(7**4,dtype=np.int64); pl=1
for _ in range(4): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM12(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D6),dtype=np.int64); SR=np.zeros(len(D6),dtype=np.int64)
 for r in K: SL=SL*7+((D6@r[:6].astype(np.int16))%7); SR=SR*7+((D6@r[6:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,12),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D6[o[li]].astype(np.int64),D6[ri].astype(np.int64)],axis=1)
co4=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int16)
def hit12(K):
 V=(co4@np.asarray(K,dtype=np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
K=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
t0=time.time(); D=DM12(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),12); okh,badh=hit12(K)
print('BASE D',len(D),'rank',rank,'hitbad',badh,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],flush=True)
out={'K12_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_all2400':bool(okh),'hitting_bad':badh,'Z':float(w.sum())}
BUDGET=80.0; rng=np.random.default_rng(20261286); Dmin=len(D); Dmax=len(D); archive=[]; counters={}
def consider(cat,K2,perm=None,use_Dperm=False):
 global Dmin,Dmax
 if time.time()-t0>BUDGET: return None
 counters.setdefault(cat,{'tried':0,'rank4':0,'hitting':0,'pass':0}); counters[cat]['tried']+=1
 if T.rank_mod(K2.tolist(),12)!=4: return None
 counters[cat]['rank4']+=1; ok,bad=hit12(K2)
 if not ok: return None
 counters[cat]['hitting']+=1
 if use_Dperm:
  D2=D[:,perm]; w2=w
 else:
  D2=DM12(K2); w2=U1**np.sum(D2!=0,axis=1)
 rr=ev(D2,w2); counters[cat]['pass']+=1; Dmin=min(Dmin,rr['D']); Dmax=max(Dmax,rr['D'])
 rec={'cat':cat,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'K_rows':K2.tolist(),'perm':perm}
 archive.append(rec)
 if rr['Rphi']<base['Rphi']-1e-10: print('LOWER?',cat,rr['Rphi'],rr['D'],flush=True)
 return rec
# 1 all single-entry edits 288
for r in range(4):
 for c in range(12):
  for v in range(P):
   if v==K[r,c]: continue
   K2=K.copy(); K2[r,c]=v; consider('single_entry',K2)
print('single done',counters.get('single_entry'),len(archive),'sec',round(time.time()-t0,1),flush=True)
# 2 all column shears j != k, c=1..6
for j in range(12):
 for k in range(12):
  if j==k: continue
  for c in range(1,P):
   K2=K.copy(); K2[:,j]=(K2[:,j]+c*K2[:,k])%P; consider('col_shear',K2)
print('shear done',counters.get('col_shear'),len(archive),'sec',round(time.time()-t0,1),flush=True)
# 3 column replacements: linear combo of two other cols with ±1 coeffs
for j in range(12):
 others=[k for k in range(12) if k!=j]
 for k,l in itertools.combinations(others,2):
  for a in [1,6]:
   for b in [1,6]:
    K2=K.copy(); K2[:,j]=(a*K[:,k]+b*K[:,l])%P; consider('col_replace_2combo_pm1',K2)
print('combo done',counters.get('col_replace_2combo_pm1'),len(archive),'sec',round(time.time()-t0,1),flush=True)
# 4 column replacement by unit vectors; column scalings
for j in range(12):
 for r in range(4):
  K2=K.copy(); K2[:,j]=0; K2[r,j]=1; consider('col_replace_unit',K2)
for j in range(12):
 for c in range(2,P):
  K2=K.copy(); K2[:,j]=(c*K2[:,j])%P; consider('col_scale',K2)
print('unit/scale done',counters.get('col_replace_unit'),counters.get('col_scale'),'sec',round(time.time()-t0,1),flush=True)
# 5 order: all66 swaps, all24 perms of contiguous 4-blocks, random100 full12, SA150
for a in range(12):
 for b in range(a+1,12):
  perm=list(range(12)); perm[a],perm[b]=perm[b],perm[a]; K2=K[:,perm]; consider('order_swap66',K2,perm=perm,use_Dperm=True)
for idx in [list(range(0,4)),list(range(4,8)),list(range(8,12))]:
 for pp in itertools.permutations(idx):
  perm=list(range(12))
  for pos,v in zip(idx,pp): perm[pos]=v
  K2=K[:,perm]; consider('order_4block24',K2,perm=perm,use_Dperm=True)
print('structured orders done',counters.get('order_swap66'),counters.get('order_4block24'),len(archive),'sec',round(time.time()-t0,1),flush=True)
for _ in range(100):
 if time.time()-t0>BUDGET: break
 perm=rng.permutation(12).tolist(); K2=K[:,perm]; consider('order_random100',K2,perm=perm,use_Dperm=True)
perm=list(range(12)); curperm=perm[:]; curval=base['Rphi']; aev=0
for st in range(150):
 if time.time()-t0>BUDGET: break
 typ=int(rng.integers(0,3)); p=curperm[:]
 if typ==0:
  a,b=rng.choice(12,2,replace=False); p[a],p[b]=p[b],p[a]
 elif typ==1:
  a=int(rng.integers(0,12)); x=p.pop(a); b=int(rng.integers(0,12)); p.insert(b,x)
 else:
  a,b=sorted(rng.choice(12,2,replace=False)); p[a:b+1]=reversed(p[a:b+1])
 K2=K[:,p]; rr=consider('order_SA150',K2,perm=p,use_Dperm=True); aev+=1
 if rr is None: continue
 temp=.0008*(1-st/150)+1e-5
 if rr['Rphi']<curval or rng.random()<math.exp(-(rr['Rphi']-curval)/temp): curperm=p; curval=rr['Rphi']
print('orders done all',len(archive),'sec',round(time.time()-t0,1),flush=True)
# summarize
archive.sort(key=lambda z:z['Rphi']); archR2=sorted(archive,key=lambda z:z['R2']); archRJ=sorted(archive,key=lambda z:z['RJ'])
best=archive[0]; bestR2=archR2[0]; bestRJ=archRJ[0]
out['exhaustive_counts']=counters; out['evaluated_total']=len(archive); out['D_range']=[Dmin,Dmax]
out['best_Rphi']=best; out['best_R2']={k:v for k,v in bestR2.items() if k!='K_rows'}; out['best_RJ']={k:v for k,v in bestRJ.items() if k!='K_rows'}
out['top10_Rphi']=[{k:v for k,v in e.items() if k!='K_rows'} for e in archive[:10]]
out['lower_count']=sum(1 for z in archive if z['Rphi']<base['Rphi']-1e-9)
# validate best full MITM + hitting (order best or edit)
Kb=np.array(best['K_rows'],dtype=np.int64); Db=DM12(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit12(Kb); rankb=T.rank_mod(Kb.tolist(),12)
out['best_validated']={'K_rows':Kb.tolist(),'perm':best.get('perm'),'D':len(Db),'rank':rankb,'hitting_all2400':bool(okb),'hitting_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
newlow=rb['Rphi']<base['Rphi']-1e-9
out['propagation']={'genuine_lower':bool(newlow),'n33_n21D7721_plus_n12':.9468978101681191+rb['Rphi'],'current_n33_ref':1.5059860904577516,'note':'if genuine lower, lowering by Δ=base-new'}
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_exhaustive.json','w'),indent=2); print('DONE sec',out['seconds_total'],'eval',len(archive),'best',best['cat'],best['Rphi'],'lower',out['lower_count'],'counts',counters,flush=True)
