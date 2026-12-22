#!/usr/bin/env python3
"""Phase102 w3: exact data audit + best-known full-cost verification + MILP/BnB coverage status."""
import json,math,os,sys,time
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
U1=1/(2*math.cos(math.pi/7));pstar=.5260475418008436;gamma=.04507545880914533
R=np.load(os.path.join(ROOT,'runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel();tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64);pows=np.array([7**i for i in range(7)],dtype=np.int64);tab=np.array([R[int(((c*tstar)%7)@pows)] for c in range(7)])
def rref_echelon(A):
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
def load(name):
 if name=='n24new':z=np.load(os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'))
 else:D=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy'));wt=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy'));z={'D':D,'wt':wt}
 return z['D'].astype(np.int64),z['wt'].astype(int)
out={'pstar':pstar,'gamma':gamma,'threshold_cost':21*gamma,'Rtab':tab.tolist(),'B':{},'solver_status':{}}
# Phase101 saved best coords n24
p101=json.load(open(os.path.join(ROOT,'runs/phase101/pod_s_spectral/w3_counterexample_p1/outputs/01_p1_search.json')))
for name in ['n24new','n30new']:
 D,wt=load(name);w=U1**wt.astype(float);Z=float(w.sum());p=w/Z
 if name=='n24new':
  v=np.array(p101['B']['n24new']['best_v_coords'],dtype=np.int64);Rr,piv=rref_echelon(D);V=(D[:,piv]%7);vals=(V@v)%7;pi=np.array([float(p[vals==c].sum()) for c in range(7)]);cost=float(pi@tab);P1=float(pi[1]+pi[6]);vdesc={'coords_rref_basis':v.tolist()}
 else:
  vals=D[:,22]%7;pi=np.array([float(p[vals==c].sum()) for c in range(7)]);cost=float(pi@tab);P1=float(pi[1]+pi[6]);vdesc={'ambient_col':22}
 out['B'][name]={'D':int(len(D)),'Z':Z,'rank_span':int(len(rref_echelon(D)[1])),'best_P1':P1,'pstar_minus_P1':pstar-P1,'distribution_pi':pi.tolist(),'full_cost':cost,'cost_minus_threshold':cost-21*gamma,'full_rate':cost/21,'rate_minus_gamma':cost/21-gamma,'v':vdesc,'P1_gt_pstar':bool(P1>pstar),'full_cost_below_threshold':bool(cost<21*gamma)}
 print(name,out['B'][name],flush=True)
# exact MILP model sizes / status (formulated, not solved to proof here)
m24=22755;m30=355543;d24=14;d30=19
out['solver_status']={'milp_available':'scipy1.18.1/highspy installed','formulation':'integer v in F7^d, per-row q/r integer residue, u/v binaries indicator r=+-1; n24 vars ~5m, n30 ~5m (1.78M) sparse; not solved to completion; no rigorous upper proof claimed','n24_partial_bnb_ref':{'source':'Phase101 w1 06_bnb_n24new_partial','nodes':3145728,'complete':False,'leaves':0},'n30_partial_bnb_ref':{'source':'Phase101 w1 06_bnb_n30new_partial','nodes':300001,'complete':False,'leaves':0},'independent_status':'partial; no complete MILP/BnB certificate; best-known empirical gaps reported'}
out['honest_status']='PARTIAL: verified D/Z/rank and best-known P1/full-cost gaps; no rigorous P1 upper bound and no counterexample; MILP/BnB not completed; n24/n30 full-domain gaps remain open'
json.dump(out,open(os.path.join(OUT,'01_attack.json'),'w'),indent=1);print('saved')
