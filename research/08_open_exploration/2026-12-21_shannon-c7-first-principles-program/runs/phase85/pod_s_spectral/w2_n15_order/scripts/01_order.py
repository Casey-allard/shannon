#!/usr/bin/env python3
r"""Phase85 n15 D563 exhaustive 5! block perms + swaps/SA order search."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=15):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
D7=np.array(list(itertools.product([0,1,6],repeat=7)),dtype=np.int8); D8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int8); D7i=D7.astype(np.int16); D8i=D8.astype(np.int16)
NEG=np.zeros(7**5,dtype=np.int64); tt=np.arange(7**5,dtype=np.int64); pl=1
for _ in range(5): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM15(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D7),dtype=np.int64); SR=np.zeros(len(D8),dtype=np.int64)
 for r in K: SL=SL*7+((D7i@r[:7].astype(np.int16))%7); SR=SR*7+((D8i@r[7:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,15),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D7[o[li]].astype(np.int64),D8[ri].astype(np.int64)],axis=1)
co5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int16)
def hit15(K):
 V=(co5@np.asarray(K,dtype=np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
build=json.load(open(root/'phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json'))['factors']['n15final']; K=np.array(build['K_rows'],dtype=np.int64)
t0=time.time(); D=DM15(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),15); okh,badh=hit15(K)
print('BASE D',len(D),'rank',rank,'hitbad',badh,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],flush=True)
out={'K15_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_all16806':bool(okh),'hitting_bad':badh,'Z':float(w.sum())}
BUDGET=50.0; rng=np.random.default_rng(20261285); invcache={}
def evp(p):
 p=tuple(int(x) for x in p)
 if p not in invcache: invcache[p]=ev(D[:,p],w)
 return invcache[p]
best=(base['Rphi'],tuple(range(15)),base); bestR2=(base['R2'],tuple(range(15)),base); bestRJ=(base['RJ'],tuple(range(15)),base)
def track(rr,p):
 global best,bestR2,bestRJ
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('NEW BEST Rphi',best[0],list(p),flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
# all 5!=120 perms of each contiguous 5-block [0..4],[5..9],[10..14]
blocks={}
for bn,idx in [('block0_4',list(range(0,5))),('block5_9',list(range(5,10))),('block10_14',list(range(10,15)))]:
 b=(1e9,None,None); bR2=(1e9,None,None); bRJ=(1e9,None,None); ts=time.time()
 for perm in itertools.permutations(idx):
  p=list(range(15))
  for pos,v in zip(idx,perm): p[pos]=v
  rr=evp(p); track(rr,p)
  if rr['Rphi']<b[0]-1e-14: b=(rr['Rphi'],tuple(p),rr)
  if rr['R2']<bR2[0]-1e-14: bR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bRJ[0]-1e-14: bRJ=(rr['RJ'],tuple(p),rr)
 blocks[bn]={'tested':120,'seconds':round(time.time()-ts,1),'best_Rphi':b[0],'best_perm':list(b[1]),'best_R2':bR2[0],'best_R2_perm':list(bR2[1]),'Rphi_at_bestR2':bR2[2]['Rphi'],'best_RJ':bRJ[0],'best_RJ_perm':list(bRJ[1]),'Rphi_at_bestRJ':bRJ[2]['Rphi']}
 print(bn,blocks[bn],flush=True)
out['all120_fiveblocks']=blocks
# all105 swaps
for a in range(15):
 for b in range(a+1,15):
  p=list(range(15)); p[a],p[b]=p[b],p[a]; track(evp(p),p)
print('swaps done unique',len(invcache),'best',best[0],flush=True)
for _ in range(100):
 if time.time()-t0>BUDGET*0.75: break
 p=rng.permutation(15).tolist(); track(evp(p),p)
perm=list(best[1]); cur=best[0]; aev=0; insN=0; revN=0
for st in range(150):
 if time.time()-t0>BUDGET*0.95: break
 typ=int(rng.integers(0,3)); p=perm[:]
 if typ==0:
  a,b=rng.choice(15,2,replace=False); p[a],p[b]=p[b],p[a]
 elif typ==1:
  a=int(rng.integers(0,15)); x=p.pop(a); b=int(rng.integers(0,15)); p.insert(b,x); insN+=1
 else:
  a,b=sorted(rng.choice(15,2,replace=False)); p[a:b+1]=reversed(p[a:b+1]); revN+=1
 rr=evp(p); aev+=1; temp=.001*(1-st/150)+1e-5
 if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
 track(rr,p)
out['search']={'unique_evals':len(invcache),'swaps':105,'random_perms':100,'sa_evals':aev,'insertions':insN,'reversals':revN,'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2'],'RJ':best[2]['RJ']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi'],'RJ':bestR2[2]['RJ']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi'],'R2':bestRJ[2]['R2']}}
print('SEARCH',out['search'],flush=True)
# validate best order full MITM + hitting
Kb=K[:,list(best[1])]; Db=DM15(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit15(Kb); rankb=T.rank_mod(Kb.tolist(),15)
out['best_order_validated']={'perm':list(best[1]),'K_ordered_rows':Kb.tolist(),'D':len(Db),'rank':rankb,'hitting_all16806':bool(okb),'hitting_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
print('VALIDATED',len(Db),rankb,badb,rb['Rphi'],rb['R2'],flush=True)
# propagation if improvement vs baseline assignment 0.6874849560509868
newlow=rb['Rphi']<.6874849560509868-1e-9
out['propagation']={'new_lower_genuine':bool(newlow),'n30_2R15':2*rb['Rphi'],'n36_n21D7721_plus_n15':.9468978101681191+rb['Rphi'],'current_n30_ref':1.3749699121019736,'current_n36_ref':1.6343827662191059,'note':'if lower genuine; see summary'}
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_order.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
