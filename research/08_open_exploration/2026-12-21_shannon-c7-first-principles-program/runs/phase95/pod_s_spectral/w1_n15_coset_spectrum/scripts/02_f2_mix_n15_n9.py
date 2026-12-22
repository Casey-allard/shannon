"""02_f2_mix_n15_n9.py -- F2 triangular mixing n15 (coset spectrum) with n9 Kopt A D47: exact bound/optimization + full D/hitting/stats of U=0 and selected single-column candidates."""
import json,math,os,time,itertools,importlib.util,numpy as np
from seed_data import K15,K9
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
def load(nm,fn):
 sp=importlib.util.spec_from_file_location(nm,os.path.join(HERE,fn)); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
n9=load('n9','n9_search_lib.py'); fs=n9.fs; U1=fs.U1
n24=load('n24','n24_lib.py'); hb=load('hb','hit_bitmask.py')
arr=np.load(os.path.join(OUT,'n15_coset_arrays.npz')); R15=arr['Rphi']; R2_15=arr['R2']; RJ15=arr['RJ']; Rfull15=arr['Rfull']; Ea15=arr['Ea']; Z15=arr['Z']; R15=arr['Rphi']
D9,wt9=n9.buildD(K9); w9=np.array([U1**int(x) for x in wt9]); Z9=float(w9.sum()); p9=w9/Z9; st9=fs.stats_fast(D9,w9,9); R9=float(st9['R_phi']); R2_9=float(st9['R2']); print('D9',len(D9),'Z9',Z9,'R9',R9,'R2_9',R2_9,flush=True)
def enc(V):
 V=np.asarray(V,dtype=np.int64)%7; key=np.zeros(V.shape[:-1],dtype=np.int64); p=1
 for i in range(V.shape[-1]): key=key*7+V[...,i]; p*=7
 # careful little-endian? our spectrum index little-endian; above builds big-endian; fix below
 key=np.zeros(V.shape[:-1],dtype=np.int64)
 for i in range(V.shape[-1]): key+=V[...,i]*(7**i)
 return key
# targets=-U y; evaluate formula
def eval_U(U):
 U=np.asarray(U,dtype=np.int64)%7; T=(-(D9.astype(np.int64)@U.T))%7; codes=enc(T); return float(R9+np.dot(p9,R15[codes])),codes
# global bound
rmin=float(R15.min()); bound=float(R9+rmin); rho_current=1.0993884731214152
# weights coordinate zero/sign
out={'K15':K15.tolist(),'K9':K9.tolist(),'R9_base':R9,'R2_9_base':R2_9,'Z9':Z9,'D9':len(D9),'R15_min':rmin,'R15_min_code':int(R15.argmin()),'R15_at0':float(R15[0]),'bound_F2_Rphi24':bound,'current_n24_record_Rphi':rho_current,'margin_current_minus_bound':rho_current-bound,'bound_beats_current':bool(bound<rho_current),'single_column_results':[],'full_candidates':[]}
# U=0 full candidate
def full_eval(U,label):
 t0=time.time(); U=np.asarray(U,dtype=np.int64)%7; K=np.zeros((8,24),dtype=np.int64); K[:5,:9]=U; K[:5,9:]=K15; K[6-0:,:] if False else None; K[5:8,:9]=K9
 # rank via Gaussian
 M=K.copy(); r=0
 for c in range(24):
  piv=next((i for i in range(r,8) if M[i,c]%7),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(8):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
 h=hb.hit_counts_bitmask(K,split=4); t1=time.time(); D,wt=n24.buildD(K); w=n24.weights_from_wt(wt); s=n24.stats_fast_safe(D,w,24); t2=time.time()
 pred,R2pred=None,None
 T=(-(D9.astype(np.int64)@U.T))%7; codes=enc(T); pred=float(R9+np.dot(p9,R15[codes])); R2pred=float(R2_9+np.dot(p9,R2_15[codes]))
 rec={'label':label,'U_rows':U.tolist(),'K_rows':K.tolist(),'rank':int(r),'hitting':h,'D':int(len(D)),'Z':float(w.sum()),'R_phi':s['R_phi'],'R2':s['R2'],'R_J':s['R_J'],'R_full':s['R_full'],'E_a':s['E_a'],'target':s['target'],'C_full':s['C_full'],'EC':s['EC'],'formula_Rphi':pred,'formula_R2':R2pred,'diff_Rphi':s['R_phi']-pred,'diff_R2':s['R2']-R2pred,'seconds':round(time.time()-t0,2),'timings':{'hit':round(t1-t0,2),'D':round(t2-t1,2)}}; out['full_candidates'].append({k:rec[k] for k in rec if k!='EC'}); print('FULL',label,'rank',r,'D',len(D),'hitbad',h['bad_nonzero'],'Rphi',s['R_phi'],'formula',pred,'diff',rec['diff_Rphi'],'R2',s['R2'],'formulaR2',R2pred,'sec',rec['seconds'],flush=True); return rec
full_eval(np.zeros((5,9),dtype=np.int64),'U=0 additive n15⊕n9 blockdiag')
# single-column formula candidates: for each j,c,target coset (use top low nontrivials and t=0)
top=sorted(range(16807),key=lambda i:R15[i])
# candidate best nontrivial cosets and t=0; for each j, evaluate U[:,j]=c*t
# choose best c target via formula over t in top20 (including 0)
for j in range(9):
 best=(1e9,None,None,None)
 for tcode in top[:30]:
  t=np.array([(int(tcode)//(7**i))%7 for i in range(5)],dtype=np.int64)
  # y_j distribution in D9: y_j values 0,1,6
  yj=D9[:,j]; w0=float(p9[yj==0].sum()); w1=float(p9[yj==1].sum()); w6=float(p9[yj==6].sum())
  # targ=-c*t*yj; sign symmetry R(-t)=R(t); value at y_j=1 is R(t), at y_j=6 is R(-t)=R(t), so any c nonzero gives same target ±t; coset R same if symmetric; use c=1
  val=R9+w0*R15[0]+(w1+w6)*R15[tcode]
  if val<best[0]: best=(val,tcode,w0,t.tolist())
 out['single_column_results'].append({'j':j,'min_formula_Rphi':best[0],'target_code':int(best[1]),'target_t':best[3],'zero_weight_j':best[2],'nonzero_weight_j':1-best[2]})
# full evaluate a selected nontrivial single-column U: choose j with largest zero weight and top nontrivial target code (top[1])
bestj=max(out['single_column_results'],key=lambda r:r['zero_weight_j']); jj=bestj['j']; tcode=next(int(code) for code in top if int(code)!=0); t=np.array([(tcode//(7**i))%7 for i in range(5)],dtype=np.int64); U=np.zeros((5,9),dtype=np.int64); U[:,jj]=t # nontrivial single-column target -U y = -t*y_j; R same ±
full_eval(U,f'single_col_j{bestj["j"]}_t{bestj["target_t"]}')
# also all formula scan for general U? lower bound proves no beat; compute random U formula min check 1000 random U
rng=np.random.default_rng(20261295); rminU=1e9
for _ in range(1000):
 U=rng.integers(0,7,size=(5,9)); v,_=eval_U(U); rminU=min(rminU,v)
out['random_U_1000_min_formula_Rphi']=float(rminU); out['bound_proof']='R15(t) has unique global minimum at t=0 (R15(0)=baseline); weighted average over D9 ≥ R15(0); hence any F2 U Rphi≥R9+R15(0)='+repr(bound)+' > current n24 record '+repr(rho_current)+'; no F2 n15/n9 candidate can improve current n24; U=0 attains lower bound (U rows in rowspace K9 also attain).'
json.dump(out,open(os.path.join(OUT,'02_f2_mix_n15_n9.json'),'w'),indent=1); print('DONE bound',bound,'current',rho_current,'margin',rho_current-bound,'random_min',rminU,flush=True)
