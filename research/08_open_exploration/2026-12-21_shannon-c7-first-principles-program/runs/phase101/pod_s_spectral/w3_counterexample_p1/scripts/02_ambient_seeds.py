#!/usr/bin/env python3
"""Phase101 w3 supplement: include ambient coordinate functionals as P1 seeds; hillclimb; full coset cost."""
import json,math,os,sys,time
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
U1=1/(2*math.cos(math.pi/7));pstar=.5260475418008436;gamma=.04507545880914533
Rspec=np.load(os.path.join(ROOT,'runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel();tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64);pows=np.array([7**i for i in range(7)],dtype=np.int64);tab=np.array([Rspec[int(((c*tstar)%7)@pows)] for c in range(7)])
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
out={}
for name in ['n24new','n30new']:
 if name=='n24new':z=np.load(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'))
 else:D=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy'));wt=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy'));z={'D':D,'wt':wt}
 D=z['D'].astype(np.int64);wt=z['wt'].astype(int);w=U1**wt.astype(float);Z=float(w.sum());p=w/Z
 Rb,piv=rref(D);d=len(piv);V=(D[:,piv]%7).astype(np.int16);p=p.astype(np.float64)
 def score(v):return float(p[((V@(np.asarray(v,dtype=np.int16)%7))%7==1)|((V@(np.asarray(v,dtype=np.int16)%7))%7==6)].sum())
 # ambient coordinate functional y_j = V @ R[:,j]; R basis rows d x n
 starts=[]
 for j in range(D.shape[1]):
  v=Rb[:,j]%7
  if v.any():starts.append(v.astype(np.int16))
 # plus pair sums of ambient coords? try only coords & random dense already done
 best=None;bs=-1;evals=0;rng=np.random.default_rng(10200+(1 if name=='n24new' else 2));t0=time.time()
 for v0 in starts:
  v=v0.copy();s=score(v);evals+=1
  if s>bs:bs=s;best=v.copy()
  for sweep in range(3):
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
  if time.time()-t0>20:break
 vals=(V@best)%7;pi=np.array([float(p[vals==c].sum()) for c in range(7)]);cost=float(pi@tab);rate=cost/21
 out[name]={'best_P1':bs,'gap_P1_minus_pstar':bs-pstar,'best_v_coords':best.tolist(),'evals':evals,'seconds':round(time.time()-t0,2),'distribution_pi':pi.tolist(),'full_cost':cost,'full_rate':rate,'full_rate_minus_gamma':rate-gamma,'beats_gamma_full_cost':bool(cost<21*gamma),'P1_gt_pstar':bool(bs>pstar)}
 print(name,out[name],flush=True)
json.dump(out,open(os.path.join(OUT,'02_ambient_seeds.json'),'w'),indent=1);print('saved')
