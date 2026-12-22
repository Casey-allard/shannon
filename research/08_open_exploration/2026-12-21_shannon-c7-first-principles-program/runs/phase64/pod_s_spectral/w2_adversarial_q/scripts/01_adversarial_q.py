#!/usr/bin/env python3
r"""Phase64 adversarial Iq/Rphi over n9 coset simplex q; vertices for n9/n12 planes."""
import itertools,json,math,sys,time,functools
from pathlib import Path
import numpy as np
from scipy.optimize import minimize
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/'outputs'; OUT.mkdir(exist_ok=True)
root=Path('/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs')
sys.path.insert(0,str(root/'phase29/pod_s_spectral/w2_n12_shears/scripts')); import trie_lib as T
P=7; U1=T.U1; LN=T.LN; TH=7/(1+2*U1); M9=7**6; logM9=math.log(M9); M12=7**8; logM12=math.log(M12)
@functools.lru_cache(maxsize=None)
def phic(Cr): return T.phi(Cr)
D9=np.array(list(itertools.product([0,1,6],repeat=9)),dtype=np.int64); W9=U1**np.sum(D9!=0,axis=1); wt9=np.sum(D9!=0,axis=1)
cos_digits=np.array([[(c//49)%7,(c//7)%7,c%7] for c in range(343)],dtype=np.int64)
def make_K(rows):
 digs=np.zeros((len(D9),3),dtype=np.int64)
 for j,r in enumerate(rows): digs[:,j]=(D9@np.array(r,dtype=np.int64))%P
 return digs
def evalq(q,digs):
 items=[(int(a),float(w)) for a,w in q.items() if w>1e-16]; tot=sum(w for a,w in items); items=[(a,w/tot) for a,w in items]
 qarr=np.zeros(343)
 for a,w in items: qarr[a]=w
 Hq=-sum(w*math.log(w) for a,w in items)
 sumEphi=np.zeros(9); sumEneg=np.zeros(9); sumEadj=0.0; sumHrow=0.0; sumCfull=0.0; ECavg=np.zeros(9)
 for a,qa in items:
  ad=cos_digits[a]; shifted=(digs+ad[None,:])%P; codes=shifted[:,0]*49+shifted[:,1]*7+shifted[:,2]; w=qarr[codes]*W9; mask=w>0
  if not np.any(mask): return None
  d=D9[mask]; ww=w[mask]; wt=wt9[mask]; Z=float(ww.sum()); p=ww/Z
  Hrow=-float(np.sum(p*np.log(p))); sumHrow+=qa*Hrow; sumEadj+=qa*float(np.sum(p*wt)); sumCfull+=qa*float(np.sum(p*p))
  code=np.zeros(len(p),dtype=np.int64)
  for i in range(9):
   pref=code; pair=pref*7+d[:,i]; up,inv=np.unique(pref,return_inverse=True); mp=np.bincount(inv,weights=p); ua,ia=np.unique(pair,return_inverse=True); mq=np.bincount(ia,weights=p); j=np.searchsorted(up,ua//7); grp=(mq/np.maximum(mp[j],1e-300))**2; C=np.bincount(j,weights=grp,minlength=len(up)); C=np.clip(C,1/7,1)
   ECavg[i]+=qa*float(np.sum(mp*C)); sumEneg[i]+=qa*float(np.sum(mp*(-np.log(C)))); sumEphi[i]+=qa*float(np.sum(mp*np.array([phic(round(float(c),11)) for c in C]))); code=pair
 target=sumEadj*LN; Rphi=float(np.sum(sumEphi)-target); R2=float(np.sum(sumEneg)-target); Iq=logM9+Hq-sumHrow; ratio=Iq/Rphi if Rphi>0 else (float('inf') if Iq>0 else float('nan'))
 return {'Iq':Iq,'Rphi':Rphi,'R2':R2,'ratio':ratio,'Hq':Hq,'Hrow':sumHrow,'Ea':sumEadj,'target':target,'Cfull':sumCfull,'Z':Z,'R_J':-float(np.sum(np.log(ECavg)))-target,'R_full':-math.log(sumCfull)-target,'EC':ECavg.tolist(),'Hrow_weighted':sumHrow}
planes={'C0_n9bestR2':[[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]],'C1_n9bestRphi':[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],'C2_orbit6':[[1,1,2,4,6,4,0,0,0],[5,3,2,1,5,6,0,0,0],[0,0,0,0,0,0,1,2,3]],'C3_orbit5':[[0,2,3,1,1,0,0,0,0],[1,5,3,2,0,2,0,0,0],[0,0,0,0,0,0,1,2,3]],'C4_bestgap':[[4,5,0,2,5,1,1,3,4],[5,3,4,5,5,6,5,3,1],[0,0,0,0,0,0,1,2,3]]}
# n12 vertex ratios
def D12_MITM(K):
 K=np.array(K,dtype=np.int64)%P; D6=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int64); SL=(D6@K[:,:6].T)%P; SR=(D6@K[:,6:].T)%P; cL=((SL[:,0]*7+SL[:,1])*7+SL[:,2])*7+SL[:,3]; cR=((SR[:,0]*7+SR[:,1])*7+SR[:,2])*7+SR[:,3]; by={}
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
 for q,(i,j) in enumerate(pairs): D[q,:6]=D6[i]; D[q,6:]=D6[j]
 return D
K12_D141=np.array(json.load(open(root/'phase50/pod_s_spectral/w2_local_Rphi/outputs/01_D141_local.json'))['start']['K'],dtype=np.int64)
K12_D153=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=np.int64)
K12_D149=np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],dtype=np.int64)
K12_D171=np.array(json.load(open(root/'phase46/pod_s_spectral/w2_K9_mut_shears/outputs/02_verified_negative.json'))['verified_negative_R2']['K12_rows'],dtype=np.int64)
out={'definitions':{'M9':M9,'logM9':logM9,'M12':M12,'logM12':logM12,'Iq_formula':'Iq=logM+H(q)-sum_a q_a H(row_a)'},'n12_vertices':{},'n9_vertices':{},'n9_searches':{}}
for nm,K in [('D141_ordered',K12_D141),('D153_new',K12_D153),('D149',K12_D149),('D171_negativeR2',K12_D171)]:
 D=D12_MITM(K); wt=np.sum(D!=0,axis=1); Z=float(np.sum(U1**wt)); target=float(np.sum((U1**wt)*wt)*LN/Z); # need Rphi true? vertex Iq logM-logZ-target; Rphi compute via trie? use known approx or kernel W
 # Rphi vertex = sum over D conditional entropy cost; compute using prefix DP
 w=U1**wt; ww=w/Z; Ephi=0.0; code=np.zeros(len(D),dtype=np.int64)
 for i in range(12):
  pref=code; pair=pref*7+D[:,i]; up,inv=np.unique(pref,return_inverse=True); mp=np.bincount(inv,weights=ww); ua,ia=np.unique(pair,return_inverse=True); mq=np.bincount(ia,weights=ww); j=np.searchsorted(up,ua//7); grp=(mq/np.maximum(mp[j],1e-300))**2; C=np.bincount(j,weights=grp,minlength=len(up)); C=np.clip(C,1/7,1); Ephi+=float(np.sum(mp*np.array([phic(round(float(c),11)) for c in C]))); code=pair
 Rphi=Ephi-target; Iq=logM12-math.log(Z)-target; out['n12_vertices'][nm]={'D':len(D),'Z':Z,'target':target,'Iq':Iq,'Rphi':Rphi,'ratio':Iq/Rphi if Rphi>0 else None}
 print('N12 vertex',nm,out['n12_vertices'][nm],flush=True)
t0=time.time()
# n9 vertices
for nm,K in planes.items():
 digs=make_K(K); rr=evalq({0:1.0},digs); out['n9_vertices'][nm]={k:rr[k] for k in ['Iq','Rphi','R2','ratio','Hq','Hrow','Ea','target','Cfull','Z']}; print('N9 vertex',nm,out['n9_vertices'][nm],flush=True)
json.dump(out,open(OUT/'01_adversarial.json','w'),indent=2)
# search primary C1 and maybe C0,C2 for max ratio; sparse/pairs/SLSQP
rng=np.random.default_rng(20261264)
def opt_plane(nm,digs,budget=22.0):
 t0p=time.time(); best=out['n9_vertices'][nm].copy(); bestq={0:1.0}; ev=0; rays=[]; best_ray=(-1,None)
 # all342 rays at selected t values (small, moderate, near1)
 for t in [1e-5,1e-3,0.05,0.2,0.5,0.9]:
  b_this=(-1,None,None); evc=0
  for c in range(1,343):
   rr=evalq({0:1.0-t,c:t},digs); ev+=1
   if rr['ratio']>b_this[0]: b_this=(rr['ratio'],c,rr)
  rays.append({'t':t,'best_ratio':b_this[0],'c':b_this[1],'Rphi':b_this[2]['Rphi'] if b_this[2] else None,'Iq':b_this[2]['Iq'] if b_this[2] else None}); 
  if b_this[0]>best['ratio']: best=b_this[2]; bestq={0:1.0-t,b_this[1]:t}; best_ray=(t,b_this[1])
 print('rays',nm,'done',ev,'sec',round(time.time()-t0p,1),'best_ray',rays[-1],flush=True)
 # random sparse dirichlet
 for k,ns in [(2,20),(3,20),(5,30),(10,20),(20,10),(50,3)]:
  for _ in range(ns):
   if time.time()-t0p>budget*0.6: break
   sup=rng.choice(343,k,replace=False); ws=rng.dirichlet(np.ones(k)); q={int(a):float(w) for a,w in zip(sup,ws)}; rr=evalq(q,digs); ev+=1
   if rr and rr['ratio']>best['ratio']: best=rr; bestq=q; best_ray=('random',k)
 # random dense/uniform
 for q in [{a:1/343 for a in range(343)}]:
  rr=evalq(q,digs); ev+=1
  if rr and rr['ratio']>best['ratio']: best=rr; bestq=q; best_ray=('uniform',None)
 # SLSQP ratio on supports k=5 and 10, softmax logits, starts random & near vertex
 for k in [3,5,10]:
  if time.time()-t0p>budget: break
  sup=[0]+[int(x) for x in rng.choice(np.arange(1,343),k-1,replace=False)]; kk=len(sup); bestloc=None
  def unpack(z):
   z=np.asarray(z); z=z-z.max(); e=np.exp(z); w=e/e.sum(); return {sup[i]:float(w[i]) for i in range(kk)}
  def obj(z):
   q=unpack(z); rr=evalq(q,digs)
   if rr is None or rr['Rphi']<=1e-12: return 1e9
   return -rr['ratio']
  for start in [np.zeros(kk), rng.normal(0,2,kk), np.array([3.0]+[-3.0]*(kk-1))]:
   try:
    res=minimize(obj,start,method='SLSQP',options={'maxiter':18,'ftol':1e-8,'disp':False}); q=unpack(res.x); rr=evalq(q,digs); ev+=1
    if rr and rr['ratio']>best['ratio']: best=rr; bestq=q; best_ray=('SLSQP',k)
    if rr and (bestloc is None or rr['ratio']>bestloc): bestloc=rr['ratio']
   except Exception as e: pass
 print('opt',nm,'ev',ev,'sec',round(time.time()-t0p,1),'best ratio',best['ratio'],'Rphi',best['Rphi'],'Iq',best['Iq'],'q',bestq,'ray',best_ray,flush=True)
 return {'best':{k:best[k] for k in ['Iq','Rphi','R2','ratio','Hq','Hrow','Ea','target','Cfull','Z']},'q':{str(k):v for k,v in bestq.items()},'evals':ev,'seconds':round(time.time()-t0p,1),'rays':rays,'best_ray':str(best_ray)}
for nm in ['C1_n9bestRphi','C0_n9bestR2','C2_orbit6']:
 digs=make_K(planes[nm]); out['n9_searches'][nm]=opt_plane(nm,digs,budget=12.0); json.dump(out,open(OUT/'01_adversarial.json','w'),indent=2)
out['seconds_total']=round(time.time()-t0,1); json.dump(out,open(OUT/'01_adversarial.json','w'),indent=2); print('DONE sec',out['seconds_total'],flush=True)
