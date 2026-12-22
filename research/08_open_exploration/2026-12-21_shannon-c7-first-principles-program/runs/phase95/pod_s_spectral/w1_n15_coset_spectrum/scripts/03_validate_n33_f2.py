"""03_validate_n33_f2.py -- full D33 reconstruction/stats/rank/triangular hitting validation of Phase95 w2 F2 n12+n21->n33 candidate(s)."""
import json,os,time,hashlib,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('n21',os.path.join(HERE,'n21_lib.py')); n21=importlib.util.module_from_spec(spec); spec.loader.exec_module(n21)
spec=importlib.util.spec_from_file_location('n24',os.path.join(HERE,'n24_lib.py')); n24=importlib.util.module_from_spec(spec); spec.loader.exec_module(n24); U1=n24.U1
spec=importlib.util.spec_from_file_location('n9',os.path.join(HERE,'n9_search_lib.py')); n9=importlib.util.module_from_spec(spec); spec.loader.exec_module(n9)
# K21 current from Phase91 audit (or seed_data logic) and K12 current rows
P91='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'
d91=json.load(open(P91)); K21=np.array(d91['n21_current_D7721']['K_rows'],dtype=np.int64); K12=np.array(d91['n12current_D153']['K_rows'],dtype=np.int64)
print('K21 shape',K21.shape,'K12 shape',K12.shape,flush=True)
D21,wt21=n21.buildD(K21); D21=np.ascontiguousarray(D21,dtype=np.int8); wt21=np.ascontiguousarray(wt21,dtype=np.int16); Z21=float(np.sum(U1**wt21.astype(np.float64))); print('D21',len(D21),'Z21',Z21,flush=True)
# full ternary^12 and syndrome cosets of K12
t0=time.time(); idx=np.arange(3**12,dtype=np.int64); T12=np.empty((len(idx),12),dtype=np.int8); rem=idx.copy(); mp=np.array([0,1,6],dtype=np.int8)
for pos in range(11,-1,-1):
 # little-endian generate digits maybe any order consistent
 pass
# generate coordinates base3 little-endian: T12[:,c] = mp[(idx//3**c)%3]; order doesn't matter for x coordinates but must keep K12 matching columns; use c increasing
for c in range(12): T12[:,c]=mp[(idx//(3**c))%3]
wt12=np.count_nonzero(T12,axis=1).astype(np.int16)
syn12=(T12.astype(np.int16)@K12.T)%7; c12=(syn12.astype(np.int32)*n9.P4).sum(axis=1) if False else None
P4=(7**np.arange(4,dtype=np.int32)); c12=(syn12.astype(np.int32)*P4).sum(axis=1); order=np.argsort(c12,kind='stable'); cs=c12[order]; uq,starts,cnts=np.unique(cs,return_index=True,return_counts=True); starts=starts.astype(np.int64); cnts=cnts.astype(np.int64); print('T12 built',len(T12),'cosets',len(uq),'sec',round(time.time()-t0,2),flush=True)
def enc4(V):
 V=np.mod(V,7).astype(np.int64); return V[0]+7*V[1]+49*V[2]+343*V[3]
def build_full(U,label):
 t=time.time(); U=np.asarray(U,dtype=np.int64)%7; K33=np.zeros((11,33),dtype=np.int64); K33[:4,:21]=U; K33[:4,21:]=K12; K33[4:,:21]=K21
 T=(-(D21.astype(np.int64)@U.T))%7; codes=enc4(T.T).astype(np.int64); counts=cnts[codes]; total=int(counts.sum()); print(label,'targets unique',len(np.unique(codes)),'coset sizes range',int(counts.min()),int(counts.max()),'D predicted',total,flush=True)
 rows21=np.repeat(np.arange(len(D21),dtype=np.int64),counts); cum=np.cumsum(counts)-counts; within=np.arange(total,dtype=np.int64)-np.repeat(cum,counts); idx12=np.repeat(starts[codes],counts)+within; order12=order[idx12]
 D33=np.empty((total,33),dtype=np.int8); D33[:,:21]=D21[rows21]; D33[:,21:]=T12[order12]; W=wt21[rows21].astype(np.int32)+wt12[order12].astype(np.int32); w=np.array([U1**int(x) for x in W])
 # verify all D rows satisfy K33 z=0 in chunks
 resid_max=0
 for st in range(0,total,100000):
  R=(D33[st:st+100000].astype(np.int16)@K33.T)%7; resid_max=max(resid_max,int(np.abs(R).max()))
 # rank11 via gaussian
 M=K33.copy(); r=0
 for c in range(33):
  piv=None
  for i in range(r,11):
   if M[i,c]%7: piv=i; break
  if piv is None: continue
  if piv!=r: M[[r,piv]]=M[[piv,r]]
  inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(11):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
  if r==11: break
 # stats full D via safe vectorized (full D rows, 33 coords)
 ts=time.time(); s=n24.stats_fast_safe(D33,w,33); tstat=round(time.time()-ts,2); print(label,'D',total,'rank',r,'resid',resid_max,'Z',float(w.sum()),'Rphi',s['R_phi'],'R2',s['R2'],'RJ',s['R_J'],'Rfull',s['R_full'],'Ea',s['E_a'],'target',s['target'],'Cfull',s['C_full'],'statsec',tstat,'sec',round(time.time()-t,2),flush=True)
 return {'label':label,'U_rows':U.tolist(),'K33_rows':K33.tolist(),'rank':int(r),'D':int(total),'Z':float(w.sum()),'D_weight_hist':np.bincount(W.astype(int),minlength=34).tolist(),'D_sha256_sorted':hashlib.sha256(b''.join(sorted(bytes(row) for row in np.ascontiguousarray(D33)) )).hexdigest(),'K33_residual_max':int(resid_max),'R_phi':float(s['R_phi']),'R2':float(s['R2']),'R_J':float(s['R_J']),'R_full':float(s['R_full']),'E_a':float(s['E_a']),'target':float(s['target']),'C_full':float(s['C_full']),'EC':s['EC'],'stats_seconds':tstat,'seconds':round(time.time()-t,2)}
# candidate 1 preliminary U from w2
pwm=os.path.join(os.path.dirname(os.path.dirname(HERE)),'w2_n12_coset_spectrum','outputs','04_n33_candidate_prelim.json')
prelim=json.load(open(pwm)); Up=np.array(prelim['U'],dtype=np.int64); fcand=float(prelim['formula_Rphi'])
# best single-col U: j10, c1, tcode686 digits [0,0,0,2] -> U[:,10]=[0,0,0,2]
Us=np.zeros((4,21),dtype=np.int64); Us[:,10]=[0,0,0,2]; fbest=1.5042213188874203
# formula/coset validation using full coset stats from w2? We compute from full D later; formula baseline R21 from safe stats current
r21_safe=float(n24.stats_fast_safe(D21,np.array([U1**int(x) for x in wt21]),21)['R_phi']); r21_expected=0.9468978101681191
res={}
for U,lab,formula in [(Up,'prelim_U_row3col13_5',fcand),(Us,'single_col_j10_t0002',fbest)]:
 rec=build_full(U,lab); rec['formula_Rphi']=formula; rec['formula_minus_direct']=rec['R_phi']-formula; rec['current_n33_ref']=1.5059860904577516; rec['delta_vs_current']=rec['R_phi']-1.5059860904577516; rec['genuine_lower']=bool(rec['R_phi']<1.5059860904577516-1e-9); res[lab]=rec
# factor hitting theorem checks: K21 hit823542bad0, K12 hit2400bad0; rank blocks
h21=n21.hit_bad(K21,True); h12=__import__('importlib').import_module('n12_search_lib').hit_bad(K12) if False else None
sp=importlib.util.spec_from_file_location('n12','/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase86/pod_s_spectral/w1_n12_gauge_sa/scripts/n12_search_lib.py'); n12=importlib.util.module_from_spec(sp); sp.loader.exec_module(n12); h12=n12.hit_bad(K12)
out={'candidates':res,'factor_hitting':{'K21_full_bad_nonzero':int(h21),'K12_full_bad_nonzero':int(h12),'K33_hitting_theorem':{'rank':11,'total_nonzero_tuples':7**11-1,'bad_nonzero':0,'proof':'c=(a,b) top4/bottom7; a=0,b≠0 -> bK21 has coord3/4 (K21 hitting bad0); a≠0 -> aK12 has coord3/4 (K12 hitting bad0); all nonzero hit.'}},'r21_safe_used_for_reference':r21_safe,'r21_expected':r21_expected,'seconds':round(time.time()-t0,2)}
json.dump(out,open(os.path.join(OUT,'03_n33_validation.json'),'w'),indent=1); print('DONE',round(time.time()-t0,2),'prelim lower',res['prelim_U_row3col13_5']['genuine_lower'],res['prelim_U_row3col13_5']['R_phi'],'single lower',res['single_col_j10_t0002']['genuine_lower'],res['single_col_j10_t0002']['R_phi'],flush=True)
