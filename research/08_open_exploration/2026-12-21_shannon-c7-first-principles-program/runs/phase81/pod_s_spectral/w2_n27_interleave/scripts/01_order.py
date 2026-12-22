#!/usr/bin/env python3
r"""Phase81 n27=n21(D7721)⊕n6min order search; full D product; factorized exact screening + direct verification."""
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
D10=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8); D10i=D10.astype(np.int64); D11i=D11.astype(np.int64)
NEG=np.zeros(7**7,dtype=np.int64); tt=np.arange(7**7,dtype=np.int64); pl=1
for _ in range(7): dg=tt%7; NEG+=((7-dg)%7)*pl; tt//=7; pl*=7
def DM21(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D10),dtype=np.int64); SR=np.zeros(len(D11),dtype=np.int64)
 for r in K: SL=SL*7+((D10i@r[:10])%P); SR=SR*7+((D11i@r[10:])%P)
 o=np.argsort(SL,kind='stable'); ss=SL[o]; uq,starts,cnts=np.unique(ss,return_index=True,return_counts=True); need=NEG[SR]; pos=np.searchsorted(uq,need); pv=pos.copy(); pv[pos>=len(uq)]=0; valid=(pos<len(uq))&(uq[pv]==need); idxR=np.nonzero(valid)[0]; cr=cnts[pv[idxR]]
 if len(idxR)==0: return np.zeros((0,21),dtype=np.int64)
 total=int(cr.sum()); st=np.repeat(starts[pv[idxR]],cr); offs=np.arange(total)-np.repeat(np.cumsum(cr)-cr,cr); li=st+offs; ri=np.repeat(idxR,cr); return np.concatenate([D10[o[li]].astype(np.int64),D11[ri].astype(np.int64)],axis=1)
build=json.load(open(root/'phase79/pod_s_spectral/w1_n27_n33/outputs/01_n27_n33_build.json'))['n27_new']; K27=np.array(build['K_rows'],dtype=np.int64)
K21=K27[:7,:21]; K6=K27[7:,21:]
t0=time.time(); D21=DM21(K21); D6=kern(K6,6); D27=prod(D21,D6); w27=U1**np.sum(D27!=0,axis=1)
r21=ev(D21,U1**np.sum(D21!=0,axis=1),21); r6=ev(D6,U1**np.sum(D6!=0,axis=1),6); r27=ev(D27,w27,27)
print('FACTOR D',len(D21),len(D6),'D27',len(D27),'Rphi',r21['Rphi'],r6['Rphi'],r27['Rphi'],'R2',r27['R2'],'sec',round(time.time()-t0,1),flush=True)
rank=T.rank_mod(K27.tolist(),27); out={'K27_identity_rows':K27.tolist(),'D27':len(D27),'rank':rank,'base_direct':{k:r27[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']},'factor_sum_check':{'Rphi_sum':r21['Rphi']+r6['Rphi'],'R2_sum':r21['R2']+r6['R2'],'RJ_sum':r21['RJ']+r6['RJ']}}
print('rank',rank,'addcheck',out['factor_sum_check'],flush=True)
BUDGET=90.0; rng=np.random.default_rng(20261281)
# n6 all720 internal orders
best6=[]; cache6={}
for p in itertools.permutations(range(6)):
 rr=ev(D6[:,p],r6['D'] if False else U1**np.sum(D6!=0,axis=1),6); cache6[p]=rr; best6.append((rr['Rphi'],rr['R2'],rr['RJ'],list(p)))
best6.sort(); print('n6 min',best6[0],best6[1],'max',best6[-1][0],flush=True)
out['n6_all720']={'count':720,'min_Rphi':best6[0][0],'min_perm':best6[0][3],'max_Rphi':best6[-1][0],'identity':cache6[tuple(range(6))]['Rphi'],'top5':best6[:5]}
# n21 order cache/search: exhaustive210 swaps from identity, random perms, anneal/insertion
cache21={}; cache21[tuple(range(21))]=r21
def e21(p):
 p=tuple(int(x) for x in p)
 if p not in cache21: cache21[p]=ev(D21[:,p],U1**np.sum(D21!=0,axis=1),21)
 return cache21[p]
b21=(r21['Rphi'],tuple(range(21)),r21); b21R2=(r21['R2'],tuple(range(21)),r21); b21RJ=(r21['RJ'],tuple(range(21)),r21)
for a in range(21):
 for b in range(a+1,21):
  p=list(range(21)); p[a],p[b]=p[b],p[a]; rr=e21(p)
  if rr['Rphi']<b21[0]-1e-14: b21=(rr['Rphi'],tuple(p),rr)
  if rr['R2']<b21R2[0]-1e-14: b21R2=(rr['R2'],tuple(p),rr)
  if rr['RJ']<b21RJ[0]-1e-14: b21RJ=(rr['RJ'],tuple(p),rr)
print('n21 swaps done unique',len(cache21),'best',b21[0],b21[1],'bestR2',b21R2[0],'sec',round(time.time()-t0,1),flush=True)
# random n21 internal perms
for _ in range(120):
 if time.time()-t0>BUDGET*0.55: break
 p=rng.permutation(21).tolist(); rr=e21(p)
 if rr['Rphi']<b21[0]-1e-14: b21=(rr['Rphi'],tuple(p),rr)
 if rr['R2']<b21R2[0]-1e-14: b21R2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<b21RJ[0]-1e-14: b21RJ=(rr['RJ'],tuple(p),rr)
# SA/insertion on n21 from best (swap/insertion/reversal)
perm=list(b21[1]); cur=b21[0]; aev=0; revN=0; insN=0
for st in range(80):
 if time.time()-t0>BUDGET*0.88: break
 typ=rng.integers(0,3); p=perm[:]
 if typ==0:
  a,b=rng.choice(21,2,replace=False); p[a],p[b]=p[b],p[a]
 elif typ==1:
  a=int(rng.integers(0,21)); x=p.pop(a); b=int(rng.integers(0,21)); p.insert(b,x); insN+=1
 else:
  a,b=sorted(rng.choice(21,2,replace=False)); p[a:b+1]=reversed(p[a:b+1]); revN+=1
 rr=e21(p); aev+=1; temp=.0007*(1-st/80)+1e-5
 if rr['Rphi']<cur or rng.random()<math.exp(-(rr['Rphi']-cur)/temp): perm=p; cur=rr['Rphi']
 if rr['Rphi']<b21[0]-1e-14: b21=(rr['Rphi'],tuple(p),rr); print('N21 SA BEST',b21[0],p,flush=True)
 if rr['R2']<b21R2[0]-1e-14: b21R2=(rr['R2'],tuple(p),rr)
 if rr['RJ']<b21RJ[0]-1e-14: b21RJ=(rr['RJ'],tuple(p),rr)
out['n21_order']={'unique_evals':len(cache21),'swaps':210,'random_perms':120,'anneal_evals':aev,'insertions':insN,'reversals':revN,'best_Rphi':{'value':b21[0],'perm':list(b21[1]),'R2':b21[2]['R2']},'best_R2':{'value':b21R2[0],'perm':list(b21R2[1]),'Rphi':b21R2[2]['Rphi']},'best_RJ':{'value':b21RJ[0],'perm':list(b21RJ[1]),'Rphi':b21RJ[2]['Rphi']}}
print('N21 SEARCH',out['n21_order'],flush=True); json.dump(out,open(OUT/'01_order.json','w'),indent=2)
# global n27 permutations screened factorized: best n21 order + any n6 order + interleavings
best27_rphi=b21[0]+best6[0][0]; best27_R2=b21[2]['R2']+best6[0][1]; best27_RJ=b21[2]['RJ']+best6[0][2]
# build global permutation with given induced orders and interleaving mask preserving order
def interleave_order(p21,p6,mask):
 # mask list of 0/1 length27 with 21 zeros,6 ones; use given relative orders
 out=[]; i=j=0
 for m in mask:
  if m==0: out.append(p21[i]); i+=1
  else: out.append(21+p6[j]); j+=1
 return out
masks=[]
masks.append([0]*21+[1]*6)
masks.append([1]*6+[0]*21)
for _ in range(15):
 m=[0]*21+[1]*6; rng.shuffle(m); masks.append(m)
inter_results=[]
for mask in masks:
 gp=interleave_order(list(range(21)),list(range(6)),mask)
 # factorized eval = r21 identity + r6 identity; direct D27 for first few
 inter_results.append({'mask':mask,'global_perm':gp,'Rphi_factor':r21['Rphi']+r6['Rphi'],'R2_factor':r21['R2']+r6['R2'],'RJ_factor':r21['RJ']+r6['RJ']})
out['interleaving_hypotheses']={'count':len(masks),'all_factorized_Rphi':[z['Rphi_factor'] for z in inter_results],'maxdiff':max(abs(z['Rphi_factor']-(r21['Rphi']+r6['Rphi'])) for z in inter_results),'examples':inter_results[:3]}
print('interleavings maxdiff',out['interleaving_hypotheses']['maxdiff'],flush=True)
# global random full27 permutations: factorized screen (choose random 21 internal, random6 internal, random interleave)
top=[]
# candidate block9-11 n21 order with identity n6 and block order
p_block=list(range(21)); p_block[9],p_block[10],p_block[11]=p_block[11],p_block[10],p_block[9] # reverse9-11
for _ in range(80):
 if time.time()-t0>BUDGET: break
 # random n21 induced perm and random n6 induced perm, random shuffle mask
 p21=rng.permutation(21).tolist(); p6=rng.permutation(6).tolist(); mask=[0]*21+[1]*6; rng.shuffle(mask); gp=interleave_order(p21,p6,mask)
 r21x=e21(p21); r6x=cache6[tuple(p6)]
 top.append({'global_perm':gp,'Rphi':r21x['Rphi']+r6x['Rphi'],'R2':r21x['R2']+r6x['R2'],'RJ':r21x['RJ']+r6x['RJ'],'internal21':p21,'internal6':p6})
top.sort(key=lambda z:z['Rphi']); out['random_global27']={'screened':len(top),'best':top[0] if top else None,'top5':[{k:v for k,v in z.items() if k!='internal21'} for z in top[:5]]}
# structured candidates
structured=[('block_identity',list(range(27))),('n6_first',list(range(21,27))+list(range(21))),('block9_11swap_n6last',p_block+list(range(21,27)))]
for nm,gp in structured:
 r21x=e21(gp[:21]) if False else None
 # evaluate factorized directly from gp induced
 ind21=[x for x in gp if x<21]; ind6=[x-21 for x in gp if x>=21]
 rr21=e21(ind21); rr6=cache6[tuple(ind6)]; sumphi=rr21['Rphi']+rr6['Rphi']; sumR2=rr21['R2']+rr6['R2']; sumRJ=rr21['RJ']+rr6['RJ']
 out.setdefault('structured_n27',{})[nm]={'global_perm':gp,'Rphi_factor':sumphi,'R2_factor':sumR2,'RJ_factor':sumRJ}
# direct full D27 eval for block identity, n6_first, block9_11swap, and one random interleaving/one random global top
direct=[]
for nm,gp in structured:
 Dp=D27[:,gp]; wp=U1**np.sum(Dp!=0,axis=1); rr=ev(Dp,wp,27); direct.append({'name':nm,'perm':gp,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'EC':rr['EC']})
print('direct structured',[(z['name'],z['Rphi'],z['R2']) for z in direct],flush=True)
out['direct_D27_structured']=direct
# direct one random interleave global candidate
gp=inter_results[2]['global_perm']; Dp=D27[:,gp]; wp=U1**np.sum(Dp!=0,axis=1); rr=ev(Dp,wp,27); out['direct_D27_random_interleave']={'perm':gp,'D':rr['D'],'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ']}
print('direct interleave',rr['Rphi'],rr['R2'],flush=True)
# best global candidate from factorized search (likely block9-11 n6identity or baseline)
best_cand=min([{'name':'baseline','perm':list(range(27)),'Rphi':r27['Rphi'],'R2':r27['R2'],'RJ':r27['RJ']}]+[{'name':d['name'],'perm':d['perm'],'Rphi':d['Rphi'],'R2':d['R2'],'RJ':d['RJ']} for d in direct]+top[:1],key=lambda z:z['Rphi'])
out['best_candidate']=best_cand
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_order.json','w'),indent=2); print('DONE sec',out['seconds_total'],'best',best_cand,flush=True)
