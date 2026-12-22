#!/usr/bin/env python3
"""Phase 96: multi-column rank1 U=t*⊗w F2 mixing search for n24,n45,n48 using full n21 coset spectrum."""
import importlib.util,itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(ROOT,'runs/phase72/pod_e_entropy/members/c7-e-w1/scripts/n21_lib.py'));lib=importlib.util.module_from_spec(spec);spec.loader.exec_module(lib)
spec18=importlib.util.spec_from_file_location('n18lib',os.path.join(ROOT,'runs/phase69/pod_e_entropy/members/c7-e-w2/scripts/n18_lib.py'));lib18=importlib.util.module_from_spec(spec18);spec18.loader.exec_module(lib18)
U=lib.U1;ln7=math.log(7);P=7
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K18=np.array(json.load(open(os.path.join(ROOT,'runs/phase79/pod_s_spectral/w2_n36_n39/outputs/01_lifts.json')))['factors']['n18new']['K_rows'],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]],dtype=np.int64)
K3=np.array([[1,2,3]],dtype=np.int64)
D21,wt21=lib.buildD(K21);D18,wt18=lib18.buildD(K18)
D3all=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int8);D3=D3all[np.all((D3all@K3.T)%7==0,axis=1)];wt3=np.sum(D3!=0,axis=1).astype(np.int8)
D9all=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int8);D9=D9all[np.all((D9all@K9.T)%7==0,axis=1)];wt9=np.sum(D9!=0,axis=1).astype(np.int8)
def product(Da,wa,Db,wb):
 D=np.hstack([np.repeat(Da,len(Db),axis=0),np.tile(Db,(len(Da),1))]).astype(np.uint8);wt=(wa[:,None].astype(np.int16)+wb[None,:].astype(np.int16)).reshape(-1).astype(np.uint8);return D,wt
D24,wt24=product(D21,wt21,D3,wt3);D27,wt27=product(D18,wt18,D9,wt9)
print('sizes D21',D21.shape,'D18',D18.shape,'D3',D3.shape,D3.tolist(),'D9',D9.shape,'D24',D24.shape,'D27',D27.shape,flush=True)
R21=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy'));R2_21=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/R21_R2.npy'));RJ_21=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/R21_RJ.npy'));Rfull21=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/R21_Rfull.npy'));Ea21=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/R21_Ea.npy'))
assert len(R21)==7**7
R21base=0.9468978101681191;R21min=float(R21.min());mins=np.flatnonzero(np.abs(R21-R21min)<1e-12);print('R21 min',R21min,'argmins',mins.tolist(),'delta',R21base-R21min,flush=True)
# R21 at multiples of t* code100989
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64);pows=np.array([7**i for i in range(7)],dtype=np.int64)
def codevec(t):return int((np.asarray(t,dtype=np.int64)%7)@pows)
print('multiples t*',[(k,codevec(k*tstar),float(R21[codevec(k*tstar)])) for k in range(7)],flush=True)
# base Rphi factors via additive known/direct
R3base=0.15249066295365005; R24base=1.0993884731217713; R27base=1.2391139908767395; R18base=0.8201487036600299
# weighted score for rank1 U=t*⊗w on B D rows; returns Rphi and gain vs U=0
def search(B,nm,w0=None,nex=0,nrand=0,seed=960):
 w=np.array(w0 if w0 is not None else np.zeros(B.shape[1],dtype=np.int64),dtype=np.int64)
 p=U**Wt.astype(float);p/=p.sum()
 def score(w):
  t=(B@(w%7))%7 # ell(y) in F7
  codes=(t[:,None]*tstar[None,:])%7@ (np.array([7**i for i in range(7)],dtype=np.int64)); vals=R21[codes]; return float(np.dot(p,vals))
 baseScore=float(R21base)
 best=w.copy();bs=score(best)
 # single coordinate exhaustive
 for j in range(B.shape[1]):
  for c in range(1,7):
   ww=np.zeros_like(w);ww[j]=c;ss=score(ww)
   if ss<bs-1e-15:bs=ss;best=ww.copy()
 print(nm,'after single',bs,'w',best.tolist(),flush=True)
 rng=np.random.default_rng(seed)
 for it in range(nrand):
  ww=rng.integers(0,7,size=len(w));
  if not ww.any():continue
  ss=score(ww)
  if ss<bs-1e-15:bs=ss;best=ww.copy();print(nm,'rand improve',bs,best.tolist(),flush=True)
 # coordinate descent from best
 improved=True
 while improved:
  improved=False
  for j in range(len(best)):
   old=int(best[j])
   for c in range(7):
    if c==old:continue
    ww=best.copy();ww[j]=c;ss=score(ww)
    if ss<bs-1e-15:bs=ss;best=ww.copy();improved=True
 return bs,best
T0=time.time()
# n24 B=D3
p0=U**wt3.astype(float);p0/=p0.sum();Wt=wt3;B=D3;nm='n24';bs,best3=search(B,nm,nex=343,nrand=0,seed=960);Rphi24=R3base+bs;print('n24 Rphi',Rphi24,'current',R24base,'gain',R24base-Rphi24,'w',best3.tolist(),flush=True)
# n45 B=D24
Wt=wt24;B=D24;bs,best24=search(B,'n45',nex=0,nrand=400,seed=961);Rphi45=R24base+bs;print('n45 Rphi',Rphi45,'current',R24base+R21base,'gain',(R24base+R21base)-Rphi45,'w',best24.tolist(),flush=True)
# n48 B=D27
Wt=wt27;B=D27;bs,best27=search(B,'n48',nex=0,nrand=250,seed=962);Rphi48=R27base+bs;print('n48 Rphi',Rphi48,'current',R27base+R21base,'gain',(R27base+R21base)-Rphi48,'w',best27.tolist(),flush=True)
print('search sec',round(time.time()-T0,2),flush=True)
out={'R21base':R21base,'R21min':R21min,'delta':R21base-R21min,'tstar':tstar.tolist(),'multiples_tstar':{str(k):float(R21[codevec(k*tstar)]) for k in range(7)},'current':{'n24':R24base,'n45':R24base+R21base,'n48':R27base+R21base},'candidates':{'n24':{'w':best3.tolist(),'Rphi':Rphi24,'gain':R24base-Rphi24},'n45':{'w':best24.tolist(),'Rphi':Rphi45,'gain':R24base+R21base-Rphi45},'n48':{'w':best27.tolist(),'Rphi':R48 if False else Rphi48,'gain':R27base+R21base-Rphi48}},'seconds':round(time.time()-T0,2)}
json.dump(out,open(os.path.join(OUT,'01_rank1_search.json'),'w'),indent=1);print('saved')
