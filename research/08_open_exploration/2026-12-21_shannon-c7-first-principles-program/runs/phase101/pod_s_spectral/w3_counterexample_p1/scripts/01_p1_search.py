#!/usr/bin/env python3
"""Phase101 w3: aggressive P1(v)=Pr(v.y in +-1) search on B=n21,n24new,n30new; full coset-cost check."""
import json,math,os,sys,time
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
U1=1/(2*math.cos(math.pi/7));pstar=0.5260475418008436;gamma=.04507545880914533
R=np.load(os.path.join(ROOT,'runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel();tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64);pows=np.array([7**i for i in range(7)],dtype=np.int64);tab=np.array([R[int(((c*tstar)%7)@pows)] for c in range(7)]);R0=float(tab[0]);Rmin=float(tab[1]);delta=R0-Rmin
def rref(A):
 A=np.array(A,dtype=np.int64)%7;m,n=A.shape;r=0;piv=[]
 for c in range(n):
  idx=np.flatnonzero(A[r:,c])
  if len(idx)==0:continue
  pr=r+int(idx[0])
  if pr!=r:A[[r,pr]]=A[[pr,r]]
  A[r]=A[r]*pow(int(A[r,c]),-1,7)%7
  rows=np.flatnonzero(A[r+1:,c])+r+1
  if len(rows):A[rows]=(A[rows]-A[rows,c,None]*A[r][None,:])%7
  piv.append(c);r+=1
  if r==m:break
 return A[:r],np.array(piv,dtype=int)
def loadB(name):
 if name=='n21':z=np.load(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz'))
 elif name=='n24new':z=np.load(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'))
 else:D=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy'));wt=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy'));z={'D':D,'wt':wt}
 D=z['D'].astype(np.int64);wt=z['wt'].astype(int);return D,wt
out={'pstar':pstar,'gamma':gamma,'Rtab':tab.tolist(),'cost_target':21*gamma,'B':{}}
for name in ['n21','n24new','n30new']:
 t0=time.time();D,wt=loadB(name);w=U1**wt.astype(float);Z=float(w.sum());p=w/Z
 R,piv=rref(D);d=len(piv);V=(D[:,piv]%7).astype(np.int16);p=p.astype(np.float64)
 print(name,'D',D.shape,'d',d,'Z',Z,'pmax_coord',float(np.max([p[(V[:,j]%7)==1].sum()+p[(V[:,j]%7)==6].sum() for j in range(d)])),flush=True)
 # precompute V rows? eval via matmul int16
 def score(v):
  v=np.asarray(v,dtype=np.int16)%7;return float(p[((V@v)%7==1)|((V@v)%7==6)].sum())
 rng=np.random.default_rng(10100+(0 if name=='n21' else 1 if name=='n24new' else 2))
 starts=[]
 # coordinate lower basis/dense; random
 for j in range(d):
  for c in range(1,7):
   v=np.zeros(d,dtype=np.int16);v[j]=c;starts.append(v)
 nrand=180 if name!='n30new' else 35
 for _ in range(nrand):
  v=rng.integers(0,7,size=d,dtype=np.int16);
  if not v.any():v[0]=1
  starts.append(v)
 best=None;bs=-1;evals=0;t1=time.time()
 for si,v0 in enumerate(starts):
  v=v0.copy();s=score(v);evals+=1
  if s>bs:bs=s;best=v.copy()
  # hillclimb sweeps single-coordinate
  for sweep in range(6):
   imp=False
   order=rng.permutation(d)
   for j in order:
    old=int(v[j]);bv=old;bscore=s
    for c in range(7):
     if c==old:continue
     vv=v.copy();vv[j]=c;ss=score(vv);evals+=1
     if ss>bscore+1e-15:bscore=ss;bv=c
    if bv!=old:v[j]=bv;s=bscore;imp=True
   if s>bs:bs=s;best=v.copy()
   if not imp:break
   if time.time()-t1>35:break
  if time.time()-t1>35:break
 # local random restart perturb best
 for it in range(50):
  if time.time()-t1>45:break
  v=best.copy();idx=rng.choice(d,size=min(3,d),replace=False);v[idx]=rng.integers(0,7,size=len(idx));s=score(v);evals+=1
  for sweep in range(4):
   imp=False
   for j in rng.permutation(d):
    old=int(v[j]);bv=old;bscore=s
    for c in range(7):
     if c==old:continue
     vv=v.copy();vv[j]=c;ss=score(vv);evals+=1
     if ss>bscore+1e-15:bscore=ss;bv=c
    if bv!=old:v[j]=bv;s=bscore;imp=True
   if s>bs:bs=s;best=v.copy()
   if not imp:break
 # full distribution for best
 vals=(V@best)%7;pi=np.array([float(p[vals==c].sum()) for c in range(7)])
 cost=float(pi@tab);rate=cost/21;gain=R0-cost;beats=cost<21*gamma
 rec={'D':int(len(D)),'Z':Z,'span_rank':d,'best_P1':float(bs),'best_v_coords':best.tolist(),'gap_P1_minus_pstar':float(bs-pstar),'evals':evals,'seconds':round(time.time()-t0,2),'distribution_pi':pi.tolist(),'full_cost':cost,'full_rate':rate,'cost_target_21gamma':21*gamma,'full_cost_minus_target':cost-21*gamma,'full_rate_minus_gamma':rate-gamma,'beats_gamma_full_cost':bool(beats),'P1_gt_pstar':bool(bs>pstar)}
 out['B'][name]=rec;print(name,rec,flush=True)
json.dump(out,open(os.path.join(OUT,'01_p1_search.json'),'w'),indent=1);print('saved')
