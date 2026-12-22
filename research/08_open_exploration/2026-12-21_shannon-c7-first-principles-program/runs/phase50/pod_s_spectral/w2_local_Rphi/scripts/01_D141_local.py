#!/usr/bin/env python3
r"""Phase50: local edits/orders around n12 D141 Rphi record .569253308209."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
def evald(D,w,n=12):
 w=np.asarray(w,float); w=w/w.sum(); mlen=len(w); code=np.zeros(mlen,dtype=np.int64); EC=[];Eneg=[];Ephi=[]
 for i in range(n):
  pref=code; digit=D[:,i]; pair=pref*7+digit
  upref,invpref=np.unique(pref,return_inverse=True); masspref=np.bincount(invpref,weights=w)
  upair,invpair=np.unique(pair,return_inverse=True); masspair=np.bincount(invpair,weights=w)
  jpair=np.searchsorted(upref,upair//7); grp=(masspair/np.maximum(masspref[jpair],1e-300))**2
  Csum=np.bincount(jpair,weights=grp,minlength=len(upref)); Csum=np.clip(Csum,1.0/7.0,1.0)
  EC.append(float(np.sum(masspref*Csum))); Eneg.append(float(np.sum(masspref*(-np.log(Csum)))))
  ph=np.array([T.phi(round(float(c),11)) for c in Csum]); Ephi.append(float(np.sum(masspref*ph))); code=pair
 target=float(np.sum(w*np.sum(D!=0,axis=1))*LN); eC=np.array(EC)
 return {'Dsize':mlen,'R2':float(np.sum(Eneg)-target),'R_phi':float(np.sum(Ephi)-target),'R_J':-float(np.sum(np.log(eC)))-target,'R_full':-math.log(float(np.sum(w*w)))-target,'Ea':target/LN,'target':target,'C_full':float(np.sum(w*w))}
D6arr=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64)
def D12_MITM(K):
 K=np.array(K,dtype=np.int64)%P; SL=(D6arr@K[:,:6].T)%P; SR=(D6arr@K[:,6:].T)%P; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
 for i,c in enumerate(cL.tolist()): by.setdefault(c,[]).append(i)
 pairs=[]
 for j,c in enumerate(cR.tolist()):
  t=c; ds=[0]*4
  for q in range(3,-1,-1): ds[q]=t%7; t//=7
  need=0
  for q in range(4): need=need*7+((-ds[q])%7)
  if need in by:
   for i in by[need]: pairs.append((i,j))
 D=np.empty((len(pairs),12),dtype=np.int64)
 for q,(i,j) in enumerate(pairs): D[q,:6]=D6arr[i]; D[q,6:]=D6arr[j]
 return D
coeff=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)
def hit(K):
 V=(coeff@K)%7; ok=np.any((V==3)|(V==4),axis=1); ok[0]=True; return bool(np.all(ok)),int(np.sum(~ok))
K=np.array(json.load(open(root/'phase47/pod_s_spectral/w4_Rphi_search/outputs/01_Rphi_perms.json'))['n12_seeds']['best_Rphi_phase29']['best']['Kperm'],dtype=np.int64)
D=D12_MITM(K); w=U1**np.sum(D!=0,axis=1); base=evald(D,w); print('START D141 Rphi',base['R_phi'],'R2',base['R2'],'D',len(D),'hit',hit(K),'rank',T.rank_mod(K.tolist(),12),flush=True)
out={'start':{'K':K.tolist(),**{k:base[k] for k in ['Dsize','R2','R_phi','R_J','R_full','Ea','target','C_full']}},'rank':T.rank_mod(K.tolist(),12),'hitting_note':'2400 check'}
coeffv=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64)
# sign flip test via D coordinates? flip K col0; D' sign? simply evaluate D with col0 negated (equivalent)
Ds=D.copy(); Ds[:,0]=(-Ds[:,0])%7; rsg=evald(Ds,w); out['sign_flip_col0']={'Rphi':rsg['R_phi'],'R2':rsg['R2'],'diff':rsg['R_phi']-base['R_phi']}; print('sign flip diff',out['sign_flip_col0'],flush=True)
# single-entry edits original
t0=time.time(); edits=[]; hitcnt=0; rankok=0; bestE={'Rphi':(base['R_phi'],None,None),'R2':(base['R2'],None,None)}
for i in range(4):
 for j in range(12):
  for val in range(P):
   if val==K[i,j]: continue
   K2=K.copy(); K2[i,j]=val
   if T.rank_mod(K2.tolist(),12)!=4: continue
   rankok+=1; ok,bad=hit(K2)
   if not ok: continue
   hitcnt+=1; D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2); rec={'edit':[i,j,val],'D':len(D2),'R_phi':rr['R_phi'],'R2':rr['R2'],'R_J':rr['R_J'],'R_full':rr['R_full']}; edits.append(rec)
   if rr['R_phi']<bestE['Rphi'][0]-1e-14: bestE['Rphi']=(rr['R_phi'],K2.tolist(),rr)
   if rr['R2']<bestE['R2'][0]-1e-14: bestE['R2']=(rr['R2'],K2.tolist(),rr)
edits.sort(key=lambda z:z['R_phi']); out['single_edits']={'rankok':rankok,'hitting':hitcnt,'tested':len(edits),'seconds':round(time.time()-t0,1),'best_Rphi':bestE['Rphi'][0],'best_Rphi_K':bestE['Rphi'][1],'best_Rphi_R2':bestE['Rphi'][2]['R2'] if bestE['Rphi'][2] else None,'best_Rphi_J':bestE['Rphi'][2]['R_J'] if bestE['Rphi'][2] else None,'best_Rphi_Rfull':bestE['Rphi'][2]['R_full'] if bestE['Rphi'][2] else None,'best_Rphi_D':bestE['Rphi'][2]['Dsize'] if bestE['Rphi'][2] else None,'top_Rphi':edits[:10],'best_R2':bestE['R2'][0],'best_R2_edit':bestE['R2'][2]}
print('edits', {k:v for k,v in out['single_edits'].items() if k not in ['best_Rphi_K','top_Rphi','best_R2_edit']},flush=True)
# greedy multi-edit hillclimb from best Rphi K (if improved; else K)
Kcur=np.array(bestE['Rphi'][1] if bestE['Rphi'][1] is not None else K.tolist(),dtype=np.int64); Dcur=D12_MITM(Kcur); wcur=U1**np.sum(Dcur!=0,axis=1); rcur=evald(Dcur,wcur); traj=[]
for step in range(5):
    best=(rcur['R_phi'],None,None,None)
    # evaluate all edits of Kcur; break if time>...
    for i in range(4):
     for j in range(12):
      for val in range(P):
       if val==Kcur[i,j]: continue
       K2=Kcur.copy(); K2[i,j]=val
       if T.rank_mod(K2.tolist(),12)!=4: continue
       ok,bad=hit(K2)
       if not ok: continue
       D2=D12_MITM(K2); w2=U1**np.sum(D2!=0,axis=1); rr=evald(D2,w2)
       if rr['R_phi']<best[0]-1e-14: best=(rr['R_phi'],K2,rr,(i,j,val))
    if best[1] is None: break
    rcur=best[2]; Kcur=best[1]; traj.append({'step':step,'edit':list(best[3]),'R_phi':rcur['R_phi'],'R2':rcur['R2'],'D':rcur['Dsize']}); print('greedy',traj[-1],flush=True)
if traj:
    out['greedy']={'trajectory':traj,'best_K':Kcur.tolist(),'best':{k:rcur[k] for k in ['Dsize','R_phi','R2','R_J','R_full','Ea','target','C_full']},'hitting':hit(Kcur),'rank':T.rank_mod(Kcur.tolist(),12)}
else: out['greedy']={'trajectory':[],'note':'no improving single edit from best single-edit K'}
# coordinate swap scan from Kcur (after greedy) track Rphi
bestperm=(rcur['R_phi'],list(range(12))); evals=0
for a in range(12):
 for b in range(a+1,12):
  p=list(range(12)); p[a],p[b]=p[b],p[a]; rr=evald(Dcur[:,p],wcur); evals+=1
  if rr['R_phi']<bestperm[0]-1e-14: bestperm=(rr['R_phi'],p,rr)
out['swap_after_greedy']={'evals':evals,'best_Rphi':bestperm[0],'perm':bestperm[1],'R2_at':bestperm[2]['R2'] if len(bestperm)>2 else None}
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_D141_local.json','w'),indent=2); print('DONE',flush=True)
