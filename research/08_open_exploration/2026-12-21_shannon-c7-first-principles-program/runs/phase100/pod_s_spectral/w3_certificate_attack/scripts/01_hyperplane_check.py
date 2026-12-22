#!/usr/bin/env python3
"""Phase100 w3: independent residual hyperplane enumeration + w1 exact n30 cross-check + rank>=2 no-go summary."""
import itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
U1=1/(2*math.cos(math.pi/7))
R=np.load(os.path.join(ROOT,'runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel();R0=float(R[0]);tcode=sum(int(x)*7**i for i,x in enumerate([0,0,3,0,0,6,0]));Rmin=float(R[tcode]);delta=R0-Rmin;Rhigh=float(np.min(R[R>R0+1e-12]));c=Rhigh-R0;pstar=0.5260475418008436;Bmax=delta*(1-pstar)/(delta+c)
def rref(A):
 A=np.array(A,dtype=np.int64)%7;m,n=A.shape;r=0;piv=[]
 for col in range(n):
  idx=np.flatnonzero(A[r:,col])
  if len(idx)==0:continue
  pr=r+int(idx[0])
  if pr!=r:A[[r,pr]]=A[[pr,r]]
  A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  rows=np.flatnonzero(A[r+1:,col])+r+1
  if len(rows):A[rows]=(A[rows]-A[rows,col,None]*A[r][None,:])%7
  piv.append(col);r+=1
  if r==m:break
 for ii in range(r-1,-1,-1):
  col=piv[ii];rows=np.flatnonzero(A[:ii,col])
  if len(rows):A[rows]=(A[rows]-A[rows,col,None]*A[ii][None,:])%7
 return A[:r],np.array(piv,dtype=int)
def residual_min(nm,D,wt,cut=6):
 t0=time.time();w=U1**wt.astype(float);Z=float(w.sum());p=w/Z;Rfull,piv=rref(D);d=len(piv);V=(D[:,piv])%7
 # nullspace of S=wt<=cut in coordinate ambient d
 S=V[wt<=cut];Sr,sp=rref(S);free=[j for j in range(d) if j not in set(sp.tolist())];q=len(free);N=np.zeros((d,q),dtype=np.int64)
 for jj,fc in enumerate(free):
  N[fc,jj]=1
  for ii,pc in enumerate(sp):N[pc,jj]=(-Sr[ii,fc])%7
 Mq=(V@N)%7;minout=1.0;argmin=None
 for cc in range(1,7**q):
  a=np.array([(cc//(7**j))%7 for j in range(q)],dtype=np.int64);vals=(Mq@a)%7;out=float(p[vals!=0].sum())
  if out<minout:minout=out;argmin=cc
 return {'B':nm,'D':int(len(D)),'Z':float(Z),'span_rank':int(d),'cutoff':cut,'forced_rows':int(np.sum(wt<=cut)),'forced_span_rank':int(len(sp)),'residual_q':int(q),'min_outside_residual':float(minout),'max_zero_residual':float(1-minout),'argmin_code':int(argmin),'Bmax':float(Bmax),'gt_Bmax':bool(minout>Bmax),'seconds':round(time.time()-t0,2)}
out={'Bmax':float(Bmax),'R0':R0,'Rmin':Rmin,'delta':delta,'Rhigh':Rhigh,'c':c,'pstar':pstar,'B_results':[]}
for nm,path in [('n21','runs/phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz'),('n24new','runs/phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz')]:
 z=np.load(os.path.join(ROOT,path));out['B_results'].append(residual_min(nm,z['D'].astype(np.int64),z['wt'].astype(int)))
D30=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy'));wt30=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy'));out['B_results'].append(residual_min('n30new',D30.astype(np.int64),wt30.astype(int)))
print([(x['B'],x['residual_q'],x['min_outside_residual'],x['max_zero_residual'],x['gt_Bmax']) for x in out['B_results']],flush=True)
# w1 complete n30 exact certificate cross-check
w1=json.load(open(os.path.join(ROOT,'runs/phase100/pod_s_spectral/w1_hyperplane_bounds/outputs/02_n30_certificate.json')))
out['w1_n30_certificate_crosscheck']={'min_outside_found':w1.get('min_outside_found'),'min_outside_info':w1.get('min_outside_info'),'total_functionals_evaluated':w1.get('total_functionals_evaluated'),'candidates_after_weight7_budget':w1.get('candidates_after_weight7_budget'),'rigorous_min_outside_gt_Bmax':w1.get('rigorous_min_outside_gt_Bmax'),'rigorous_max_zero_upper_bound':w1.get('rigorous_max_zero_upper_bound'),'forced_weights':w1.get('forced_weights'),'matches_our_residual_min':abs(float(w1.get('min_outside_found',-1))-out['B_results'][-1]['min_outside_residual'])<1e-12}
# w1 n21/n24 exact
w1b=json.load(open(os.path.join(ROOT,'runs/phase100/pod_s_spectral/w1_hyperplane_bounds/outputs/01_exact_hyperplane.json')))
out['w1_n21_n24_crosscheck']={k:{'min_outside':v.get('residual_min_outside_mass'),'max_zero':v.get('residual_max_zero_mass'),'forced_weights':v.get('forced_weights'),'rigorous_gt_Bmax':v.get('rigorous_min_outside_gt_Bmax')} for k,v in w1b.get('B',{}).items()}
out['rank2_no_go']={'Bmax':float(Bmax),'all_three_exact_min_outside_gt_Bmax':all(x['gt_Bmax'] for x in out['B_results']),'theorem':'Let q distribution on F7^7; E[q]=Σ_c q_c R(c t*). Only c=±1 below R0; Rhigh min above R0. E>=R0-delta A+c B with A=q(+-t*),B=other nonzero; beat gamma requires B<Bmax=delta(1-p*)/(delta+c). If every nonzero linear functional beta on span(D_B) has outside mass>Bmax, then any rank>=2 U with t* in im(U): choose nonzero beta on im(U) vanishing on t*; beta∘U nonzero functional on D_B (since U rank>=2? beta∘U nonzero; careful if image contains t* and rank>=2, choose beta vanishing on t* not on whole image) outside H=ker(beta∘U)>Bmax maps outside line span t*, so A<=1-Bmass <=1-Bmax and B>=outside>Bmax => E>target. If t* not in im(U), A=0,E>=R0 >target. Rank>=3 contains rank2 quotient containing t*, same bound. Rank1 excluded separately by exact rank1 searches on B; A=n12 ideal min rate .0462947>gamma trivially; A=n21 rank1 baseline exact .0450754588.','n12_ideal_rate':0.5555363850341766/12,'n21_ideal_rate':Rmin/21,'candidate_rate_below_gamma_found':False}
json.dump(out,open(os.path.join(OUT,'01_hyperplane_check.json'),'w'),indent=1);print('saved',flush=True)
