#!/usr/bin/env python3
import os,sys,json,time,math
import numpy as np
CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
# load rewards exactly as prior search
arr21=np.load(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')
w1=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json'))
def code(t):
 s=0
 for i,x in enumerate(t): s+=int(x%7)*(7**i)
 return s
t21=[0,0,3,0,0,6,0]; R21=[float(arr21[code([(s*x)%7 for x in t21])]) for s in range(7)]; RA21=float(w1['Bdec_Rphi']['n21']); RE=np.array([RA21-x for x in R21])
n12=json.load(open(CR+'/runs/phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))['spectrum']; R12=[float(n12[code([(s*x)%7 for x in [0,0,0,5]])]['Rphi_coset']) for s in range(7)]; RA12=float(w1['Bdec_Rphi']['n12']); RN=np.array([RA12-x for x in R12])
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: u=float(json.load(f)['u'])
RB={k:float(v) for k,v in w1['Bdec_Rphi'].items()}
rng=np.random.default_rng(960708)
def loadD(nm): return np.load(MY+'/outputs/_phase96_D_'+nm+'.npy').astype(np.int16)
def evalr(D,w,reward,a):
 r=(D@a)%7; return float(np.dot(w,reward[r]))
def cd(D,w,reward,a,maxiter=50,rand=True):
 r=(D@a)%7; sc=float(np.dot(w,reward[r])); nc=D.shape[1]
 for it in range(maxiter):
  imp=False; js=list(rng.permutation(nc)) if rand else range(nc)
  for j in js:
   y=D[:,j]; olda=int(a[j]); besta=olda; bestsc=sc; bestr=None
   for val in range(7):
    if val==olda: continue
    rr=(r+(val-olda)*y)%7; s=float(np.dot(w,reward[rr]))
    if s>bestsc+1e-16: bestsc=s; besta=val; bestr=rr
   if besta!=olda: a[j]=besta; r=bestr; sc=bestsc; imp=True
  if not imp: break
 return a,sc
out={'phase':96,'method':'follow-up rank1 starts from top single columns + coordinate descent/SA; random rank>1 general U tests with full n21/n12 coset spectrum arrays','n30_and_secondary':{},'multicol_rank2':{}}
for nm,reward,sec in [('n30new',RE,False),('n21',RN,True)]:
 D=loadD(nm); w=u**(D!=0).sum(1); w=w/w.sum(); nc=D.shape[1]
 singles=[(evalr(D,w,reward,(lambda a: (a.__setitem__(j,1),a)[1])(np.zeros(nc,dtype=np.int64))),j) for j in range(nc)]; singles.sort(reverse=True)
 best=-1e9; besta=None; t0=time.time()
 # start top 6 coords plus random; SA/coordinate descent with time
 for s0,j in singles[:8]:
  a=np.zeros(nc,dtype=np.int64); a[j]=1; a,sc=cd(D,w,reward,a,rand=False)
  if sc>best: best=sc; besta=a.copy()
 for _ in range(5):
  a=np.zeros(nc,dtype=np.int64); a[int(rng.integers(nc))]=1; a,sc=cd(D,w,reward,a,rand=True)
  if sc>best: best=sc; besta=a.copy()
 a=besta.copy(); cur=best; it=0
 while time.time()-t0<5.0:
  j=int(rng.integers(nc)); nv=int(rng.integers(0,7));
  if nv==a[j]: continue
  a2=a.copy(); a2[j]=nv; s=evalr(D,w,reward,a2); it+=1
  if s>cur: a=a2; cur=s
  if s>best: best=s; besta=a2.copy()
 res={'n':nm,'A':'n12' if sec else 'n21','B':'n21' if sec else 'n30new','top_single':singles[:6],'single_max':singles[0][0],'best_gain':best,'best_minus_single':best-singles[0][0],'best_ell':besta.tolist(),'upper_bound':float(max(reward)*float(w[np.any(D!=0,axis=1)].sum())),'Rphi_single':RB[nm]+(RA12 if sec else RA21)-singles[0][0],'Rphi_best':RB[nm]+(RA12 if sec else RA21)-best,'SA_iters':it,'seconds':round(time.time()-t0,2)}
 out['n30_and_secondary'][nm]=res; print('FOLLOW',nm,'single_max',singles[0],'best',best,'diff',best-singles[0][0],'ell',besta.tolist(),'Rphi',res['Rphi_best'],'sec',res['seconds'],flush=True)
# Rank>1 general U random local tests against current single column for A=n21 B factors and A=n12 B=n21
def code_batch(D,U,weights7):
 T=(-(D.astype(np.int64)@U.T))%7; return T@weights7
w7=np.array([7**i for i in range(7)],dtype=np.int64); w4=np.array([7**i for i in range(4)],dtype=np.int64)
def test_multi(nm,Akey,Bkey,j,reward,arr,weights7,n_trials=160):
 D=loadD(Bkey); w=u**(D!=0).sum(1); w=w/w.sum(); nc=D.shape[1]; rA=7 if Akey=='n21' else 4; RA0=RA21 if Akey=='n21' else RA12; tstar=np.array([0,0,3,0,0,6,0]) if Akey=='n21' else np.array([0,0,0,5]); U0=np.zeros((rA,nc),dtype=np.int64); U0[:,j]=(-tstar)%7
 T0=code_batch(D,U0,weights7); R0=np.array([arr[int(c)] for c in T0]); cur=float(np.dot(w,RA0-R0)); best=cur; bestU=U0.copy(); t0=time.time(); hist=[]
 # random rank2 perturbations: add v a^T with v random nonzero, a sparse/random; and random matrices with sparse rows
 for trial in range(n_trials):
  typ=trial%4
  U=U0.copy()
  if typ==0:
   v=rng.integers(0,7,size=rA,dtype=np.int64); a=np.zeros(nc,dtype=np.int64); idx=rng.choice(nc,size=int(rng.integers(1,min(4,nc)+1)),replace=False); a[idx]=rng.integers(1,7,size=len(idx)); U=(U+np.outer(v,a))%7
  elif typ==1:
   v=rng.integers(0,7,size=rA,dtype=np.int64); a=rng.integers(0,7,size=nc,dtype=np.int64); U=(U+np.outer(v,a))%7
  elif typ==2:
   U=rng.integers(0,7,size=(rA,nc),dtype=np.int64)
  else:
   U=U0.copy(); idx=rng.choice(nc,size=int(rng.integers(1,min(3,nc)+1)),replace=False)
   for jj in idx: U[:,jj]=rng.integers(0,7,size=rA,dtype=np.int64)
  T=code_batch(D,U,weights7); R=np.array([arr[int(c)] for c in T]); val=float(np.dot(w,RA0-R)); hist.append(cur-val)
  if val>best: best=val; bestU=U.copy()
 return {'n':sum(1 for _ in [0]) if False else (int(w1['Bdec_Rphi'] and 0)),'B':Bkey,'A':Akey,'j':j,'trials':n_trials,'current_gain_float':cur,'best_gain_float':best,'improvement':best-cur,'best_Rphi_float':float(RB[Bkey])+(RA0-best) if False else None,'Rphi_current_formula':RB[Bkey]+(RA0-cur),'Rphi_best_formula':RB[Bkey]+(RA0-best),'best_U':bestU.tolist(),'max_hist_improvement':max(hist),'seconds':round(time.time()-t0,2)}
for nm,Bkey,Akey,j,reward,arr,wts in [('n24_B_n3','n3','n21',0,RE,arr21,w7),('n36_B_n15','n15','n21',8,RE,arr21,w7),('n39_B_n18','n18','n21',16,RE,arr21,w7),('n42_B_n21','n21','n21',10,RE,arr21,w7),('n45_B_n24','n24','n21',10,RE,arr21,w7),('n33_B_n21_A12','n21','n12',10,RN,np.array([float(n12[i]['Rphi_coset']) for i in range(2401)]),w4)]:
 r=test_multi(nm,Akey,Bkey,j,reward,arr,wts,n_trials=120); out['multicol_rank2'][nm]=r; print('MULTI',nm,'cur',r['current_gain_float'],'best',r['best_gain_float'],'impr',r['improvement'],'Rphi best',r['Rphi_best_formula'],'sec',r['seconds'],flush=True)
json.dump(out,open(MY+'/outputs/audit_phase96_search_followup_clean.json','w'),indent=2); print('DONE')
