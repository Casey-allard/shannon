#!/usr/bin/env python3
r"""Phase63 products/orders/shears/twists from n12new D153 record."""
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
def prod(*Ds):
 out=Ds[0]
 for B in Ds[1:]: out=np.array([np.concatenate([a,b]) for a in out for b in B],dtype=np.int64)
 return out
K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
K6=[[0,0,0,1,2,3],[3,1,2,0,0,1]]; K6star=[[0,2,3,1,1,0],[1,5,3,2,0,2]]; K6best=[[0,1,0,1,2,3],[1,2,2,0,5,3]]; two_lines=[[1,2,3,0,0,0],[0,0,0,1,2,3]]; K9phi=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]; K9best=[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]]
D12=kern(K12,12); D6=kern(K6,6); D9=kern(K9phi,9); Dline=kern([[1,2,3]],3); Dalt=kern([[1,3,2]],3)
print('D sizes',len(D12),len(D6),len(D9),len(Dline),flush=True)
t0=time.time(); out={'K12_rows':K12.tolist(),'products':{},'n15_shear_scan':{},'n18_twists':{}}
# direct products
D15=prod(D12,Dline); w=U1**np.sum(D15!=0,axis=1); r15=evald(D15,w,15)
D18=prod(D12,D6); w=U1**np.sum(D18!=0,axis=1); r18=evald(D18,w,18)
D21=prod(D12,D9); w=U1**np.sum(D21!=0,axis=1); r21=evald(D21,w,21)
print('products D15',len(D15),r15['Rphi'],r15['R2'],'D18',len(D18),r18['Rphi'],r18['R2'],'D21',len(D21),r21['Rphi'],r21['R2'],flush=True)
out['products']={'n15_D12plusline':{'D':len(D15),**{k:r15[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n18_D12plusK6min':{'D':len(D18),**{k:r18[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n21_D12plusn9phi':{'D':len(D21),**{k:r21[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}}
# factor alternatives
alts={}
for nm,K6a in [('K6star',K6star),('K6bestR2',K6best),('two_lines',two_lines)]:
 Da=kern(K6a,6); D=prod(D12,Da); w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,18); alts[nm]={'D':len(D),'Rphi':rr['Rphi'],'R2':rr['R2']}
D=prod(D12,kern(K9best,9)); w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,21); alts['n9bestR2']={'D':len(D),'Rphi':rr['Rphi'],'R2':rr['R2']}
D=prod(D12,Dalt); w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,15); alts['line_alt_132']={'D':len(D),'Rphi':rr['Rphi'],'R2':rr['R2']}
out['factor_alts']=alts; print('alts',alts,flush=True)
# order/interleave invariance tests and single-swap searches
rng=np.random.default_rng(20261263)
def interleave(na,nb,rng):
 # perm of na+nb preserving internal order
 c=[i for i in range(na)]+[i for i in range(nb)]; order=list(range(na+nb)); # interleave labels A/B
 labels=[0]*na+[1]*nb; rng.shuffle(labels); outidx=[0]*na; # build indices
 ia=ib=0; perm=[]
 for lab in labels:
  if lab==0: perm.append(ia); ia+=1
  else: perm.append(na+ib); ib+=1
 return perm
out['order_tests']={}
for nm,D,n,na,nb in [('n15',D15,15,12,3),('n18',D18,18,12,6),('n21',D21,21,12,9)]:
 w=U1**np.sum(D!=0,axis=1); rb=evald(D,w,n); vals=[]
 for _ in range(5):
  p=interleave(na,nb,rng); rr=evald(D[:,p],w,n); vals.append((rr['Rphi'],rr['R2']))
 out['order_tests'][nm]={'base_Rphi':rb['Rphi'],'interleave_maxdiff_Rphi':max(abs(v[0]-rb['Rphi']) for v in vals),'interleave_maxdiff_R2':max(abs(v[1]-rb['R2']) for v in vals)}
 print('interleave',nm,out['order_tests'][nm],flush=True)
# single swap scans n15 all105, n18 all153 if budget (skip n21 full; sample80)
for nm,D,n in [('n15',D15,15),('n18',D18,18)]:
 w=U1**np.sum(D!=0,axis=1); rb=evald(D,w,n); best=(rb['Rphi'],list(range(n)),rb); bestR2=(rb['R2'],list(range(n)),rb); swaps=0
 for a in range(n):
  for b in range(a+1,n):
   p=list(range(n)); p[a],p[b]=p[b],p[a]; rr=evald(D[:,p],w,n); swaps+=1
   if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],p,rr)
   if rr['R2']<bestR2[0]-1e-14: bestR2=(rr['R2'],p,rr)
 out['order_tests'][nm]['single_swaps']={'evals':swaps,'base_Rphi':rb['Rphi'],'best_Rphi':best[0],'best_perm':best[1],'bestR2_value':bestR2[0],'bestR2_perm':bestR2[1],'Rphi_at_bestR2':bestR2[2]['Rphi']}
 print('swaps',nm,out['order_tests'][nm]['single_swaps'],'sec',round(time.time()-t0,1),flush=True)
# n21 sample swaps 80
w=U1**np.sum(D21!=0,axis=1); rb=evald(D21,w,21); best=(rb['Rphi'],list(range(21)),rb); vals=[]
for _ in range(80):
 a,b=rng.choice(21,2,replace=False); p=list(range(21)); p[a],p[b]=p[b],p[a]; rr=evald(D21[:,p],w,21); vals.append(rr['Rphi'])
 if rr['Rphi']<best[0]-1e-14: best=(rr['Rphi'],p,rr)
out['order_tests']['n21']['sampled_swaps']={'evals':80,'base_Rphi':rb['Rphi'],'best_Rphi':best[0],'best_perm':best[1],'min_sampled':min(vals)}
print('n21 sample swaps',out['order_tests']['n21']['sampled_swaps'],'sec',round(time.time()-t0,1),flush=True)
json.dump(out,open(OUT/'01_products.json','w'),indent=2)
# n15 all2401 shear scan: K15 rows=(K12_i|s_i e1), row5=(0|L3)
D12box=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int64); syn=np.zeros(len(D12box),dtype=np.int64)
for r in K12: syn=syn*P+((D12box@np.array(r,dtype=np.int64))%P)
oi=np.argsort(syn,kind='stable'); ss=syn[oi]; bd=np.searchsorted(ss,np.arange(P**4+1)); S=[D12box[oi[bd[c]:bd[c+1]]] for c in range(P**4)]
v=np.array([1,1,6],dtype=np.int64); d3=[np.zeros((1,3),dtype=np.int64),v[None,:],((-v)%P)[None,:]]; baseD=np.concatenate([S[0],np.zeros((len(S[0]),3),dtype=np.int64)],axis=1)
tS=time.time(); bestS=(r15['Rphi'],None,r15); bestSR2=(r15['R2'],None,r15); top=[]; tested=0
for s in itertools.product(range(P),repeat=4):
 cn=0;cp=0
 for d in s: cn=cn*P+((-d)%P)
 for d in s: cp=cp*P+d
 A1=S[cn];A2=S[cp]; D=np.concatenate([baseD,np.concatenate([A1,np.tile(d3[1],(len(A1),1))],axis=1),np.concatenate([A2,np.tile(d3[2],(len(A2),1))],axis=1)],axis=0)
 w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,15); tested+=1; top.append((rr['Rphi'],list(s),rr['R2'],len(D),rr))
 if rr['Rphi']<bestS[0]-1e-14: bestS=(rr['Rphi'],list(s),rr); print('SHEAR new best',bestS[0],s,flush=True)
 if rr['R2']<bestSR2[0]-1e-14: bestSR2=(rr['R2'],list(s),rr)
top.sort(key=lambda z:z[0]); out['n15_shear_scan']={'tested':tested,'seconds':round(time.time()-tS,1),'split_s0_Rphi':r15['Rphi'],'best_Rphi':{'value':bestS[0],'s':bestS[1],'D':bestS[2]['D'],'R2':bestS[2]['R2'],'RJ':bestS[2]['RJ'],'Rfull':bestS[2]['Rfull'],'Ea':bestS[2]['Ea']},'best_R2':{'value':bestSR2[0],'s':bestSR2[1],'Rphi':bestSR2[2]['Rphi'],'D':bestSR2[2]['D']},'top5':[{'Rphi':a,'s':s,'R2':b,'D':d} for a,s,b,d,rr in top[:5]]}
print('n15 scan done',out['n15_shear_scan']['best_Rphi'],out['n15_shear_scan']['best_R2'],'sec',round(time.time()-tS,1),flush=True); json.dump(out,open(OUT/'01_products.json','w'),indent=2)
# n18 twists with K6min: Phi 4x6; D=union d6 in D6 S12[-Phi d6] x d6
def buildD18(Phi):
 comps=[]
 for d6 in D6:
  t=(-(Phi@d6))%P; code=0
  for x in t: code=code*P+int(x)
  G=S[code]
  if len(G): comps.append(np.concatenate([G,np.tile(d6,(len(G),1))],axis=1))
 return np.concatenate(comps,axis=0)
tW=time.time(); bestW=(r18['Rphi'],np.zeros((4,6),dtype=np.int64),r18); bestW2=(r18['R2'],np.zeros((4,6),dtype=np.int64),r18); wcount=0
for tr in range(80):
 if tr%2==0: Phi=rng.integers(0,P,size=(4,6))
 else:
  wv=rng.integers(0,P,size=6); sv=rng.integers(0,P,size=4); Phi=(sv[:,None]*wv[None,:])%P
 D=buildD18(Phi); w=U1**np.sum(D!=0,axis=1); rr=evald(D,w,18); wcount+=1
 if rr['Rphi']<bestW[0]-1e-14: bestW=(rr['Rphi'],Phi.copy(),rr); print('TWIST new best',bestW[0],flush=True)
 if rr['R2']<bestW2[0]-1e-14: bestW2=(rr['R2'],Phi.copy(),rr)
out['n18_twists']={'evals':wcount,'seconds':round(time.time()-tW,1),'base_Rphi':r18['Rphi'],'best_Rphi':{'value':bestW[0],'Phi':bestW[1].tolist(),'D':len(buildD18(bestW[1])),'R2':bestW[2]['R2'],'RJ':bestW[2]['RJ'],'Rfull':bestW[2]['Rfull'],'Ea':bestW[2]['Ea']},'best_R2':{'value':bestW2[0],'Phi':bestW2[1].tolist(),'Rphi':bestW2[2]['Rphi']}}
print('n18 twists done',out['n18_twists']['best_Rphi'],'sec',round(time.time()-tW,1),flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_products.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
