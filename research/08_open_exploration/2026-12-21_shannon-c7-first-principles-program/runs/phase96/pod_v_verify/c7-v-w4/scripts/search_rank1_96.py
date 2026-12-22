#!/usr/bin/env python3
import os,sys,json,time,math,itertools
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..'))
# coset line rewards
w1=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/06_decimal_candidates.json'))
# exact-ish tokens for R values use float; n21 line from full float spectrum array if available
arr21=np.load(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')
def code(t):
 s=0
 for i,x in enumerate(t): s+=int(x%7)*(7**i)
 return s
t21=[0,0,3,0,0,6,0]
R21=[]; codes=[]
for sm in range(7):
 t=[(sm*x)%7 for x in t21]; c=code(t); codes.append(c); R21.append(float(arr21[c]))
print('R21line codes',codes,'vals',R21,flush=True)
n12=json.load(open(CR+'/runs/phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))['spectrum']
R12=[]
for sm in range(7): R12.append(float(n12[code([(sm*x)%7 for x in [0,0,0,5]])]['Rphi_coset']))
print('R12line vals',R12,flush=True)
# baseline R_A(0) from w1 factor tokens exact float
RA0={'n21':float(w1['Bdec_Rphi']['n21']),'n12':float(w1['Bdec_Rphi']['n12'])}; RB={k:float(v) for k,v in w1['Bdec_Rphi'].items()}
# reward[s]=R_A(0)-R_A(s*tA); positive good
rew={'n21':[RA0['n21']-x for x in R21],'n12':[RA0['n12']-x for x in R12]}
print('rew n21',rew['n21'],'rew n12',rew['n12'],flush=True)
u=float(w1['factor_tokens']['n3'].get('u',0)) if False else 0.5549581320873712
# use exact u from phase94 receipt

with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as _f: u=float(json.load(_f)['u'])
Ds={nm:np.load(MY+'/outputs/_phase96_D_'+nm+'.npy').astype(np.int16) for nm in ('n3','n15','n18','n21','n24','n27','n30new')}
# weights float from exact u
Ws={nm:(u**(D!=0).sum(1)).astype(np.float64) for nm,D in Ds.items()}; Ws={k:v/v.sum() for k,v in Ws.items()}
RE=np.array(rew['n21'],dtype=np.float64); RN12=np.array(rew['n12'],dtype=np.float64)
def score_of(D,w,a,reward):
 r=(D@a)%7; return float(np.dot(w,reward[r]))
# search results
res={}; rng=np.random.default_rng(960704)
def coordinate_descent(D,w,reward,a,maxiter=40,order=None):
 r=(D@a)%7; sc=float(np.dot(w,reward[r])); nc=D.shape[1]
 for it in range(maxiter):
  improved=False
  js=list(rng.permutation(nc)) if order is None else order
  for j in js:
   y=D[:,j]; olda=int(a[j]); besta=olda; bestsc=sc; bestr=None
   for val in range(7):
    if val==olda: continue
    rr=(r+((val-olda)*y))%7; s=float(np.dot(w,reward[rr]))
    if s>bestsc+1e-16: bestsc=s; besta=val; bestr=rr
   if besta!=olda: a[j]=besta; r=bestr; sc=bestsc; improved=True
  if not improved: break
 return a,sc
def search(nm,D,w,reward,exhaustive=False,seconds=18.0):
 t0=time.time(); nc=D.shape[1]; N=D.shape[0]; pnz=float(w[np.any(D!=0,axis=1)].sum()); upper=float(max(reward)*pnz)
 if exhaustive:
  bsc=-1e9; ba=None
  for a in itertools.product(range(7),repeat=nc):
   a=np.array(a,dtype=np.int64); s=score_of(D,w,a,reward)
   if s>bsc: bsc=s; ba=a.copy()
  return {'best_score':bsc,'best_ell':ba.tolist(),'upper_bound':upper,'elapsed':time.time()-t0,'method':'exhaustive 7^%d'%nc}
 # starts: best single coordinate e_j; uniform; random; local
 starts=[]
 for j in range(nc):
  a=np.zeros(nc,dtype=np.int64); a[j]=1; starts.append(a)
 for _ in range(8): starts.append(rng.integers(0,7,size=nc,dtype=np.int64))
 bestsc=-1e9; besta=None
 for st_i,a0 in enumerate(starts):
  if st_i%5==0 and time.time()-t0>seconds*0.6 and besta is not None: break
  a,wsc=coordinate_descent(D,w,reward,a0.copy(),maxiter=30)
  if wsc>bestsc: bestsc=wsc; besta=a.copy()
 # SA kicks from best
 a=besta.copy(); cur=bestsc; T0=0.00015; it=0; noimp=0
 while time.time()-t0<seconds:
  j=int(rng.integers(0,nc)); newval=int(rng.integers(0,7))
  if newval==a[j]: continue
  y=D[:,j]; delta=(newval-int(a[j]))*y; r=(D@a)%7; r2=(r+delta)%7; s=float(np.dot(w,reward[r2])); it+=1
  T=max(1e-9,T0*(1-(time.time()-t0)/seconds))
  if s>cur or rng.random()<math.exp((s-cur)/T):
   a[j]=newval; cur=s
   if s>bestsc+1e-16:
    bestsc=s; besta=a.copy(); noimp=0
    # immediate coordinate descent
    a2,s2=coordinate_descent(D,w,reward,a.copy(),maxiter=8)
    if s2>bestsc: bestsc=s2; besta=a2.copy(); a=a2.copy(); cur=s2
  else: noimp+=1
 return {'best_score':bestsc,'best_ell':besta.tolist(),'upper_bound':upper,'elapsed':time.time()-t0,'method':'multi-start coordinate descent + SA kicks','SA_iters':it}
for nm in ('n3','n15','n18','n21','n24','n27','n30new'):
 D=Ds[nm]; w=Ws[nm]; t0=time.time(); r=search(nm,D,w,RE,exhaustive=(nm=='n3'),seconds=(4 if nm in ('n15','n18') else (8 if nm in ('n21','n24') else 14)))
 # single-col current max
 scmax=max(float(np.dot(w,RE[((D[:,j])%7)])) for j in range(D.shape[1]))
 r['n']=nm; r['single_col_max_gain']=scmax; r['best_minus_single']=r['best_score']-scmax; r['Rphi_current_new_float']=RB[nm]+RA0['n21']-scmax; r['Rphi_best_float']=RB[nm]+RA0['n21']-r['best_score']; r['current_Rphi_expected_float']=RB[nm]+RA0['n21']-scmax; r['upper_bound_gain']=float(max(RE)*float(w[np.any(D!=0,axis=1)].sum())); r['upper_bound_Rphi']=RB[nm]+RA0['n21']-r['upper_bound_gain']
 res[nm]=r; print('SEARCH',nm,'best_gain',r['best_score'],'single',scmax,'diff',r['best_minus_single'],'upper',r['upper_bound_gain'],'Rphi best',r['Rphi_best_float'],'cur',r['current_Rphi_expected_float'],'ell',r['best_ell'],'sec',round(r['elapsed'],2),flush=True)
# secondary A=n12,B=n21
D=Ds['n21']; w=Ws['n21']; r=search('n12_B_n21',D,w,RN12,exhaustive=False,seconds=12); scmax=max(float(np.dot(w,RN12[((D[:,j])%7)])) for j in range(D.shape[1])); r.update({'n':'n12_B_n21','A':'n12','B':'n21','single_col_max_gain':scmax,'best_minus_single':r['best_score']-scmax,'Rphi_current_new_float':RB['n21']+RA0['n12']-scmax,'Rphi_best_float':RB['n21']+RA0['n12']-r['best_score'],'upper_bound_gain':float(max(RN12)*float(w[np.any(D!=0,axis=1)].sum())),'upper_bound_Rphi':RB['n21']+RA0['n12']-float(max(RN12)*float(w[np.any(D!=0,axis=1)].sum()))})
res['n12_B_n21']=r; print('SEARCH n12_B_n21 best_gain',r['best_score'],'single',scmax,'diff',r['best_minus_single'],'Rphi best',r['Rphi_best_float'],'cur',r['Rphi_current_new_float'],'ell',r['best_ell'],'sec',round(r['elapsed'],2),flush=True)
out={'phase':96,'method':'rank1 U=t_A ell^T objective reward[s]=R_A(0)-R_A(s*t_A) weighted p_B(y)=u^wt(y)/Z_B; pB weights derived; exhaustive n3 7^3; multi-start coordinate descent + SA for others; upper bound max reward*P_nonzero','R_A_line':{'R21':R21,'codes21':codes,'R12':R12},'u':u,'results':res}
json.dump(out,open(MY+'/outputs/audit_phase96_rank1_search_clean.json','w'),indent=2); print('DONE')
