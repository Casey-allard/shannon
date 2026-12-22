#!/usr/bin/env python3
r"""Phase84 n18 D2069 exhaustive order search: all720 perms of 6-blocks, 153 swaps, SA/random."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def ev(D,w,n=18):
 w=np.asarray(w,float); w=w/w.sum(); ml=len(w); gid=np.zeros(ml,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pair=gid*7+D[:,i]; up,g=np.unique(pair,return_inverse=True); nold=int(gid.max())+1 if ml else 0; mp=np.bincount(gid,weights=w,minlength=nold); mq=np.bincount(g,weights=w,minlength=len(up)); op=up//7; grp=(mq/np.maximum(mp[op],1e-300))**2; C=np.clip(np.bincount(op,weights=grp,minlength=nold),1/7,1); EC.append(float(np.sum(mp*C))); Eneg.append(float(np.sum(mp*(-np.log(C))))); ph=np.array([phic(round(float(c),11)) for c in C]); Ephi.append(float(np.sum(mp*ph))); gid=g
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); return {'D':ml,'R2':float(np.sum(Eneg)-target),'Rphi':float(np.sum(Ephi)-target),'RJ':-float(np.sum(np.log(EC)))-target,'Rfull':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'Cfull':float(np.sum(w*w)),'EC':EC}
D9box=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int8); D9i=D9box.astype(np.int16)
NEG=np.zeros(7**6,dtype=np.int64); tt=np.arange(7**6,dtype=np.int64); pl=1
for _ in range(6): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM18(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D9box),dtype=np.int64); SR=np.zeros(len(D9box),dtype=np.int64)
 for r in K: SL=SL*7+((D9i@r[:9].astype(np.int16))%7); SR=SR*7+((D9i@r[9:].astype(np.int16))%7)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,18),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D9box[o[li]].astype(np.int64),D9box[ri].astype(np.int64)],axis=1)
co6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16)
def hit18(K):
 V=(co6@np.asarray(K,dtype=np.float32).T) if False else (co6.astype(np.float32)@np.asarray(K,dtype=np.float32))
 V=np.rint(V).astype(np.int16)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(ok.all()),int(np.sum(~ok))
build=json.load(open(root/'phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json'))['factors']['n18new']; K=np.array(build['K_rows'],dtype=np.int64)
t0=time.time(); D=DM18(K); w=U1**np.sum(D!=0,axis=1); base=ev(D,w); rank=T.rank_mod(K.tolist(),18); okh,badh=hit18(K)
print('BASE D',len(D),'rank',rank,'hitbad',badh,'Rphi',base['Rphi'],'R2',base['R2'],'RJ',base['RJ'],'EC',base['EC'],flush=True)
out={'K18_identity_rows':K.tolist(),'base':{k:base[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'rank':rank,'hitting_all117648':bool(okh),'hitting_bad':badh,'Z':float(w.sum())}
BUDGET=85.0; rng=np.random.default_rng(20261284); invcache={}
def evp(p):
 p=tuple(int(x) for x in p)
 if p not in invcache: invcache[p]=ev(D[:,p],w)
 return invcache[p]
best=(base['Rphi'],tuple(range(18)),base); bestR2=(base['R2'],tuple(range(18)),base); bestRJ=(base['RJ'],tuple(range(18)),base)
def track(rr,p):
 global best,bestR2,bestRJ
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr); print('NEW BEST Rphi',best[0],list(p),flush=True)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<bestRJ[0]-1e-14: bestRJ=(rr['RJ'],tuple(p),rr)
# all720 permutations of last6 block [12..17] and first6 block [0..5]
for blockname,idx in [('last6_12_17',list(range(12,18))),('first6_0_5',list(range(0,6)))]:
 b=(1e9,None,None); bR2=(1e9,None,None); bRJ=(1e9,None,None); cnt=0; ts=time.time()
 for perm in itertools.permutations(idx):
  p=list(range(18))
  for pos,v in zip(idx,perm): p[pos]=v
  rr=evp(p); cnt+=1; track(rr,p)
  if rr['Rphi']<b[0]-1e-14: b=(rr['Rphi'],tuple(p),rr)
  if rr['R2']<bR2[0]-1e-14: bR2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<bRJ[0]-1e-14: bRJ=(rr['RJ'],tuple(p),rr)
  if time.time()-t0>BUDGET*0.55: break
 out[blockname]={'tested':cnt,'seconds':round(time.time()-ts,1),'best_Rphi':b[0],'best_perm':list(b[1]),'best_R2':bR2[0],'best_R2_perm':list(bR2[1]),'Rphi_at_bestR2':bR2[2]['Rphi'],'best_RJ':bRJ[0],'best_RJ_perm':list(bRJ[1]),'Rphi_at_bestRJ':bRJ[2]['Rphi']}
 print(blockname,out[blockname],flush=True)
# all153 swaps +72 random perms + SA 150 swaps/insertions/reversals
for a in range(18):
 for b in range(a+1,18):
  p=list(range(18)); p[a],p[b]=p[b],p[a]; track(evp(p),p)
print('swaps done unique',len(invcache),'best',best[0],flush=True)
for _ in range(100):
 if time.time()-t0>BUDGET*0.78: break
 p=rng.permutation(18).tolist(); track(evp(p),p)
perm=list(best[1]); cur=best[0]; aev=0; insN=0; revN=0
for st in range(150):
 if time.time()-t0>BUDGET*0.95: break
 typ=int(rng.integers(0,3)); p=perm[:]
 if typ==0:
  a,b=rng.choice(18,2,replace=False); p[a],p[b]=p[b],p[a]
 elif typ==1:
  a=int(rng.integers(0,18)); x=p.pop(a); b=int(rng.integers(0,18)); p.insert(b,x); insN+=1
 else:
  a,b=sorted(rng.choice(18,2,replace=False)); p[a:b+1]=reversed(p[a:b+1]); revN+=1
 rr=evp(p); aev+=1; temp=.0012*(1-st/150)+1e-5
 if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
 track(rr,p)
out['search']={'unique_evals':len(invcache),'swaps':153,'random_perms':100,'sa_evals':aev,'insertions':insN,'reversals':revN,'seconds':round(time.time()-t0,1),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2'],'RJ':best[2]['RJ']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi'],'RJ':bestR2[2]['RJ']},'best_RJ':{'value':bestRJ[0],'perm':list(bestRJ[1]),'Rphi':bestRJ[2]['Rphi'],'R2':bestRJ[2]['R2']}}
print('SEARCH',out['search'],flush=True)
# validate best order full MITM + hitting
Kb=K[:,list(best[1])]; Db=DM18(Kb); wb=U1**np.sum(Db!=0,axis=1); rb=ev(Db,wb); okb,badb=hit18(Kb); rankb=T.rank_mod(Kb.tolist(),18)
out['best_order_validated']={'perm':list(best[1]),'K_ordered_rows':Kb.tolist(),'D':len(Db),'rank':rankb,'hitting_all117648':bool(okb),'hitting_bad':badb,**{k:rb[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
print('VALIDATED',len(Db),rankb,badb,rb['Rphi'],rb['R2'],flush=True)
# note additive propagation thresholds if new lower (likely none)
out['additive_propagation']={'n36_Rphi_if_n18_plus_n21':rb['Rphi']+.9468978101681191,'n39_Rphi_if_n18_plus_n21':rb['Rphi']+.9468978101681191,'note':'n36=n21⊕n18 or n39=n21⊕n18?; n18 baseline used in n39; only if lower; see summary'}
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_order.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
