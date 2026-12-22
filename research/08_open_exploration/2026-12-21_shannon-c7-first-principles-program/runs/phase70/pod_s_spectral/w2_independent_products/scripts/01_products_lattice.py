#!/usr/bin/env python3
r"""Phase70 independent n21=n18new(D2069)⊕line, n24=n18new⊕K6min, lattice."""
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
D9box=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int64)
def D18_MITM(K):
 K=np.asarray(K,dtype=np.int64)%P; SL=np.zeros(len(D9box),dtype=np.int64); SR=np.zeros(len(D9box),dtype=np.int64)
 for r in K: SL=SL*P+((D9box@r[:9])%P); SR=SR*P+((D9box@r[9:])%P)
 by={}
 for i,c in enumerate(SL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(SR.tolist()):
  t=c; ds=[0]*6
  for q in range(5,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(6): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),18),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:9]=D9box[i]; D[q,9:]=D9box[j]
 return D
t0=time.time(); K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=np.int64)
K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=np.int64); KL=np.array([[1,2,3]],dtype=np.int64)
D18=D18_MITM(K18); D6=kern(K6,6); Dline=kern(KL,3)
w18=U1**np.sum(D18!=0,axis=1); r18=evald(D18,w18,18); r6=evald(D6,U1**np.sum(D6!=0,axis=1),6); rl=evald(Dline,U1**np.sum(Dline!=0,axis=1),3)
co6=np.array(list(itertools.product(range(7),repeat=6)),dtype=np.int16); V=(co6@K18.astype(np.int16))%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; bad18=int(np.sum(~ok))
print('FINAL n18 D',len(D18),'rank',T.rank_mod(K18.tolist(),18),'hitbad',bad18,'Rphi',r18['Rphi'],'R2',r18['R2'],flush=True)
out={'factors':{'n18new':{'K_rows':K18.tolist(),'rank':T.rank_mod(K18.tolist(),18),'D':len(D18),'Z':float(w18.sum()),'hitting_bad':bad18,**{k:r18[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}},'n6min':{'D':len(D6),**{k:r6[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull']}},'H3':{'D':len(Dline),**{k:rl[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull']}}}}
# all8 hitting lines check
lines=[]
for a,b,c in itertools.product(range(P),repeat=3):
 if (a,b,c)==(0,0,0): continue
 first=next(x for x in (a,b,c) if x!=0)
 if first!=1: continue
 v=[a,b,c]
 if all(any((t*x)%P in (3,4) for x in v) for t in range(1,P)):
  Dk=kern([v],3); rr=evald(Dk,U1**np.sum(Dk!=0,axis=1),3); lines.append({'line':v,'Rphi':rr['Rphi'],'R2':rr['R2'],'RJ':rr['RJ'],'Rfull':rr['Rfull']})
out['all8_lines']=lines
# n21
D21=prod(D18,Dline); w21=U1**np.sum(D21!=0,axis=1); r21=evald(D21,w21,21); K21=np.zeros((7,21),dtype=np.int64); K21[:6,:18]=K18; K21[6,18:]=[1,2,3]
co7=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int16); V21=(co7@K21.astype(np.int16))%7; ok21=np.any((V21==3)|(V21==4),axis=1); ok21[0]=True; bad21=int(np.sum(~ok21))
out['n21']={'K_rows':K21.tolist(),'rank':T.rank_mod(K21.tolist(),21),'D':len(D21),'Z':float(w21.sum()),'hitting_all823542':bool(ok21.all()),'hitting_bad':bad21,**{k:r21[k] for k in ['Rphi','R2','RJ','Rfull','Ea','target','Cfull','EC']}}
out['n21_additivity']={'Rphi_sum':r18['Rphi']+rl['Rphi'],'diff_Rphi':r21['Rphi']-(r18['Rphi']+rl['Rphi']),'R2_sum':r18['R2']+rl['R2'],'diff_R2':r21['R2']-(r18['R2']+rl['R2']),'Rfull_sum':r18['Rfull']+rl['Rfull'],'diff_Rfull':r21['Rfull']-(r18['Rfull']+rl['Rfull'])}
print('n21 D',len(D21),'rank',out['n21']['rank'],'bad',bad21,'Rphi',r21['Rphi'],'R2',r21['R2'],'RJ',r21['RJ'],'Rfull',r21['Rfull'],'Ea',r21['Ea'],'target',r21['target'],'Cfull',r21['Cfull'],flush=True)
print('add21',out['n21_additivity'],flush=True)
# n24 additive
D24=prod(D18,D6); w24=U1**np.sum(D24!=0,axis=1); K24=np.zeros((8,24),dtype=np.int64); K24[:6,:18]=K18; K24[6:,18:]=K6
out['n24']={'K_rows':K24.tolist(),'rank':T.rank_mod(K24.tolist(),24),'D':len(D24),'Z':float(w24.sum()),'hitting_note':'direct sum of hitting K18 (first18) and hitting K6min (last6) => all5764800/0bad expected; full5.76M enumeration not run','Rphi_additive':r18['Rphi']+r6['Rphi'],'R2_additive':r18['R2']+r6['R2'],'RJ_additive':r18['RJ']+r6['RJ'],'Rfull_additive':r18['Rfull']+r6['Rfull'],'Ea_additive':r18['Ea']+r6['Ea'],'target_additive':r18['target']+r6['target'],'Cfull_additive':r18['Cfull']*r6['Cfull'],'EC_additive':r18['EC']+r6['EC'],'direct_eval_note':'n=24 prefix code overflows int64; additive only'}
print('n24 D',len(D24),'rank',out['n24']['rank'],'Z',float(w24.sum()),'Rphi_add',out['n24']['Rphi_additive'],'R2',out['n24']['R2_additive'],'RJ',out['n24']['RJ_additive'],'Rfull',out['n24']['Rfull_additive'],'Ea',out['n24']['Ea_additive'],'target',out['n24']['target_additive'],'Cfull',out['n24']['Cfull_additive'],flush=True)
# lattice
factors=[('H3',3,.1524906629536505),('n6min',6,.2968474043413578),('n9C1',9,.429682791149131),('n12new',12,.5590882802896164),('n15final',15,.6874849560509868),('n18new',18,r18['Rphi'])]
dp={0:(0.0,[])}
for n in range(1,31):
 best=None
 for nm,L,v in factors:
  if n>=L and n-L in dp:
   cand=dp[n-L][0]+v; combo=dp[n-L][1]+[nm]
   if best is None or cand<best[0]-1e-15: best=(cand,combo)
 if best is not None: dp[n]=best
refs={15:.6874849560509868,18:.8201487036600299,21:.9726393666136804,24:1.1169961080013877,27:1.2465732363406032,30:1.3749699121019736}
tab={}
for n in range(15,31):
 if n in dp:
  val,combo=dp[n]; row={'additive_min_Rphi':val,'combo':combo}
  if n in refs: row['reference_Rphi']=refs[n]; row['diff']=val-refs[n]
  tab[str(n)]=row
out['additive_lattice']={'table':tab,'factors':[f[0] for f in factors]}; print('LATTICE',json.dumps(tab),flush=True)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_products_lattice.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
