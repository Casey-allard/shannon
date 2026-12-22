#!/usr/bin/env python3
r"""Phase66 independent n18=n15new⊕line construction, additivity/products/alternatives."""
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
def prod(A,B):
 return np.array([np.concatenate([a,b]) for a in A for b in B],dtype=np.int64)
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
t0=time.time(); K15=np.array([[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],dtype=np.int64)
D15=D15_MITM(K15); w15=U1**np.sum(D15!=0,axis=1); r15=evald(D15,w15,15); print('D15',len(D15),'Rphi',r15['Rphi'],'R2',r15['R2'],flush=True)
Dline=kern([[1,2,3]],3); D18=prod(D15,Dline); w18=U1**np.sum(D18!=0,axis=1); r18=evald(D18,w18,18); print('D18',len(D18),'Rphi',r18['Rphi'],'R2',r18['R2'],flush=True)
out={'n15new':{'K15_rows':K15.tolist(),'rank':T.rank_mod(K15.tolist(),15),'D':len(D15),**{k:r15[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n18_new':{'K18_rows':([list(map(int,K15[i]))+[0,0,0] for i in range(5)]+[[0]*15+[1,2,3]]),'D':len(D18),**{k:r18[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}}
# rank/hitting n15,n18
K15l=K15.tolist(); K18l=[list(map(int,K15[i]))+[0,0,0] for i in range(5)]+[[0]*15+[1,2,3]]
co5=np.array(list(itertools.product(range(7),repeat=5)),dtype=np.int64); V=(co5@K15)%7; ok5=np.any((V==3)|(V==4),axis=1); ok5[0]=True
out['n15new']['rank']=T.rank_mod(K15l,15); out['n15new']['hitting_all16806']=bool(ok5.all()); out['n15new']['hitting_bad']=int(np.sum(~ok5))
co6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int64); V6=(co6@np.array(K18l,dtype=np.int64))%7; ok6=np.any((V6==3)|(V6==4),axis=1); ok6[0]=True
out['n18_new']['rank']=T.rank_mod(K18l,18); out['n18_new']['hitting_all117648']=bool(ok6.all()); out['n18_new']['hitting_bad']=int(np.sum(~ok6)); print('ranks/hits',out['n15new']['rank'],out['n15new']['hitting_bad'],out['n18_new']['rank'],out['n18_new']['hitting_bad'],flush=True)
# additivity check vs H3 line
H=evald(Dline,U1**np.sum(Dline!=0,axis=1),3); out['H3_line']={k:H[k] for k in ['D','Rphi','R2','RJ','Rfull','Ea','target','Cfull']}
out['additivity']={'Rphi_sum':r15['Rphi']+H['Rphi'],'R2_sum':r15['R2']+H['R2'],'RJ_sum':r15['RJ']+H['RJ'],'Rfull_sum':r15['Rfull']+H['Rfull'],'Ea_sum':r15['Ea']+H['Ea'],'target_sum':r15['target']+H['target'],'diff_Rphi':r18['Rphi']-(r15['Rphi']+H['Rphi'])}
print('additivity',out['additivity'],flush=True); json.dump(out,open(OUT/'01_products.json','w'),indent=2)
# hitting lines in F7^3
hitting_lines=[]
for a,b,c in itertools.product(range(P),repeat=3):
 if (a,b,c)==(0,0,0): continue
 # projective normalize first nonzero to1
 first=next(x for x in (a,b,c) if x!=0)
 if first!=1: continue
 v=[a,b,c]; hitline=all(any((t*x)%P in (3,4) for x in v) for t in range(1,P))
 if hitline:
  Dk=kern([v],3); rr=evald(Dk,U1**np.sum(Dk!=0,axis=1),3); hitting_lines.append({'line':v,'D':len(Dk),'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull'],'Ea':rr['Ea'],'target':rr['target']})
print('hitting lines count',len(hitting_lines),hitting_lines[:2],flush=True); out['hitting_lines_F7_3']=hitting_lines; json.dump(out,open(OUT/'01_products.json','w'),indent=2)
# additive product alternatives
Rphi15=r15['Rphi']; R215=r15['R2']; RJ15=r15['RJ']; Rfull15=r15['Rfull']; Ea15=r15['Ea']; target15=r15['target']
alts={'n15new_plus_n6min':{'n':21,'Rphi_pred':Rphi15+.2968474043464955,'R2_pred':R215+.1719547899495635,'D_pred':len(D15)*11},'n15new_plus_n9bestRphi':{'n':24,'Rphi_pred':Rphi15+.42968279113892316,'R2_pred':R215+.2614514876514804,'D_pred':len(D15)*41},'n15new_plus_2L3':{'n':21,'Rphi_pred':Rphi15+2*H['Rphi'],'R2_pred':R215+2*H['R2'],'D_pred':len(D15)*9},'n15new_squared':{'n':30,'Rphi_pred':2*Rphi15,'R2_pred':2*R215,'D_pred':len(D15)**2},'n15new_plus_n12new':{'n':27,'Rphi_pred':Rphi15+.5590882802896164,'R2_pred':R215+.3340663669789663,'D_pred':len(D15)*153}}
# actually evaluate n21=n15new+n6min and n24=n15new+n9bestRphi if D small enough
D6=kern([[0,0,0,1,2,3],[3,1,2,0,0,1]],6); Dp=prod(D15,D6); rr=evald(Dp,U1**np.sum(Dp!=0,axis=1),21); alts['n15new_plus_n6min'].update({'D_eval':len(Dp),'Rphi_eval':rr['Rphi'],'R2_eval':rr['R2']}); print('n21 alt',alts['n15new_plus_n6min'],flush=True)
D9=kern([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],9); Dp=prod(D15,D9); rr=evald(Dp,U1**np.sum(Dp!=0,axis=1),24); alts['n15new_plus_n9bestRphi'].update({'D_eval':len(Dp),'Rphi_eval':rr['Rphi'],'R2_eval':rr['R2']}); print('n24 alt',alts['n15new_plus_n9bestRphi'],flush=True)
Dp=prod(D15,prod(Dline,Dline)); rr=evald(Dp,U1**np.sum(Dp!=0,axis=1),21); alts['n15new_plus_2L3'].update({'D_eval':len(Dp),'Rphi_eval':rr['Rphi'],'R2_eval':rr['R2']}); print('n21 2L3',alts['n15new_plus_2L3'],flush=True)
out['alternatives']=alts; json.dump(out,open(OUT/'01_products.json','w'),indent=2)
# order tests on n18 new: block interleavings5; all153 single swaps; random100
w=w18; cache={}
def ev(perm):
 p=tuple(int(x) for x in perm)
 if p not in cache: cache[p]=evald(D18[:,p],w,18)
 return cache[p]
rng=np.random.default_rng(20261266)
idiffs=[]
for _ in range(5):
 labels=[0]*15+[1]*3; rng.shuffle(labels); ia=ib=0; perm=[]
 for lab in labels:
  if lab==0: perm.append(ia); ia+=1
  else: perm.append(15+ib); ib+=1
 rr=ev(perm); idiffs.append((rr['Rphi']-r18['Rphi'],rr['R2']-r18['R2']))
best=(r18['Rphi'],tuple(range(18)),r18); bestR2=(r18['R2'],tuple(range(18)),r18); swaps=0
for a in range(18):
 for b in range(a+1,18):
  p=list(range(18)); p[a],p[b]=p[b],p[a]; rr=ev(p); swaps+=1
  if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
  if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
for _ in range(100):
 p=rng.permutation(18).tolist(); rr=ev(p)
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],tuple(p),rr)
 if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],tuple(p),rr)
out['order_tests']={'interleave_maxdiff_Rphi':max(abs(x[0]) for x in idiffs),'interleave_maxdiff_R2':max(abs(x[1]) for x in idiffs),'swaps_153':swaps,'random_perms':100,'unique_evals':len(cache),'best_Rphi':{'value':best[0],'perm':list(best[1]),'R2':best[2]['R2']},'best_R2':{'value':bestR2[0],'perm':list(bestR2[1]),'Rphi':bestR2[2]['Rphi']}}
print('orders',out['order_tests'],'sec',round(time.time()-t0,1),flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_products.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
