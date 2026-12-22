#!/usr/bin/env python3
import os,sys,json,time
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..'))
sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
# K matrices
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
K9=np.array([[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]],dtype=np.int64)
K3=np.array([[1,2,3]],dtype=np.int64)
# n24new actual K from Phase95 w5 submission
W95=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); K24=np.array([x for x in W95['single_column_candidates'] if x['n']==24][0]['K_new_rows'],dtype=np.int64)
# n30new actual K = bottom B block of Phase95 n51 candidate
K51full=np.array([x for x in W95['single_column_candidates'] if x['n']==51][0]['K_new_rows'],dtype=np.int64); K30=K51full[7:,:30]
print('ranks K21',A.rank_mod7(K21),'K24',A.rank_mod7(K24),'K30',A.rank_mod7(K30),flush=True)
# Build D arrays
D21=A.build_D_mitm(K21); print('D21',D21.shape,flush=True)
# D24new from old D3 & A21 cosets extracted from candidate94 Dnew
D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy').astype(np.int8)
y5=D30[:,5]; X=D30[:,9:]; A21={'0':np.unique(X[y5==0],axis=0),'plus':np.unique(X[y5==1],axis=0),'minus':np.unique(X[y5==-1],axis=0)}
D3=A.build_D_mitm(K3); rows=[]
# K24 structure top A=n21,B=n3,j0: D={(y∈D3,x∈A21(target=y0*t*))}; verify sign mapping: U col0=-t* -> target=-Uy=y0 t*; y0=1 plus,+; -1 minus,0 zero
for y in D3:
 y0=int(y[0]); tgt='0' if y0==0 else ('plus' if y0==1 else 'minus'); Xc=A21[tgt]; rows.append(np.concatenate([np.tile(y.astype(np.int8),(len(Xc),1)),Xc],axis=1))
D24=np.concatenate(rows).astype(np.int8); print('D24new',D24.shape,'unique',len(np.unique(D24,axis=0)),'kernel0',bool(((D24.astype(np.int64)@K24.T)%7==0).all()),'sum',len(D24),flush=True)
D30b=D30; print('D30new',D30b.shape,'unique',len(np.unique(D30b,axis=0)),'kernel0',bool(((D30b.astype(np.int64)@K30.T)%7==0).all()),flush=True)
np.save(MY+'/outputs/_phase100_D24new.npy',D24)
# weights and exact u
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: d0=json.load(f); u=float(d0['u'])
Dmap={'n21':D21,'n24new':D24,'n30new':D30b}; Kmap={'n21':K21,'n24new':K24,'n30new':K30}
# thresholds exact/float from spectra
# load R21,R12 full spectra arrays as in Phase98 w2: phase95 w1 outputs spectrum_n21_Rphi.npy, n12 json
R21=np.load(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy').astype(float); R21min=float(R21.min()); R210=float(R21[0]); mu21=float(np.sort(np.unique(R21))[np.searchsorted(np.sort(np.unique(R21)),R210)+1]-R210) if False else None
# find min above baseline robust
above=R21[R21>R210+1e-12]; mu21=float(above.min()-R210)
n12=json.load(open(CR+'/runs/phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))['spectrum']; R12=np.array([x['Rphi_coset'] for x in n12],float); R120=float(R12[0]); above12=R12[R12>R120+1e-12]; mu12=float(above12.min()-R120)
delta21=R210-R21min; delta12=R120-float(R12.min())
Hthr={'n21':mu21/(delta21+mu21),'n12':mu12/(delta12+mu12)}
print('spectra float R210',R210,'R12min',float(R12.min()),'mu21',mu21,'mu12',mu12,'delta21',delta21,'delta12',delta12,'Hthr',Hthr,flush=True)
out={'phase':100,'methods':'authoritative K/B/D reconstruction; exact weight hist; low-weight spanning basis lower bound P(nonzero)>=min pair mass over selected basis; Hmax upper=1-bound; compare H_thr','B':{},'thresholds':Hthr}
for nm,D in Dmap.items():
 K=Kmap[nm]; wt=np.sum(D!=0,axis=1).astype(int); wu=u**wt.astype(float); Z=float(wu.sum()); hist={int(w):int((wt==w).sum()) for w in np.unique(wt)}; print('\nB',nm,'N',len(D),'rank',A.rank_mod7(K),'dimV',D.shape[1]-A.rank_mod7(K),'Z',Z,'hist',hist,flush=True)
 # pair masses per weight
 pair={w:2*(u**w)/Z for w in hist if w>0}
 print('pair masses low',sorted(pair.items())[:8],flush=True)
 # find low-weight rows and greedy basis of V
 order=np.argsort(wt,kind='stable'); basis=[]; basis_rows=[]; br=0; cur=np.zeros((0,D.shape[1]),dtype=np.int64)
 dim=A.rank_mod7(D)
 # build basis greedily low weight rows modulo K? We need rows span V=ker K; D rows in V; check rank of selected rows less/equal dim
 Rb=[]; rankb=0
 for idx in order:
  y=D[idx].astype(np.int64)
  if wt[idx]==0: continue
  trial=np.vstack([np.array(Rb,dtype=np.int64),y]) if Rb else y[None,:]
  rk=A.rank_mod7(trial)
  if rk>rankb:
   Rb.append(y.tolist() if False else y); rankb=rk; basis.append(idx)
   if rankb==dim: break
 print('greedy low-weight basis size',len(basis),'rank',rankb,'dim',dim,'weights',[int(wt[i]) for i in basis],'rows',[D[i].tolist() for i in basis[:3]],flush=True)
 # Wait rows in V dimension dim = n-rank; D size includes all V rows. Greedy basis rows independent modulo? rank in F7^n; should reach dim? if some rows span only subspace; yes.
 # Also weight levels: count independent rows among weight <= w etc, compute best bottleneck mass over any basis: select rows with pair mass >=t; rank span; find largest t such that low weight rows span V.
 rank_levels=[]
 for wmax in sorted(set(int(x) for x in wt)):
  rows_w=D[wt<=wmax].astype(np.int64)
  if len(rows_w)==0: continue
  rk=A.rank_mod7(rows_w)
  rank_levels.append({'wmax':wmax,'nrows':int((wt<=wmax).sum()),'rank':rk,'pair_mass':float(2*u**wmax/Z)})
 # pick smallest wmax achieving dim
 bestlvl=next(x for x in rank_levels if x['rank']==dim)
 bound_pair=bestlvl['pair_mass']
 out['B'][nm]={'n':D.shape[1],'rankK':A.rank_mod7(K),'dimV':dim,'D_size':int(len(D)),'Z':Z,'weight_hist':hist,'pair_mass_by_weight':{str(w):float(pair[w]) for w in pair},'greedy_basis_weights':[int(wt[i]) for i in basis],'rank_by_weight_level':rank_levels,'spanning_level':bestlvl,'bound_P_nonzero_at_least_pairmass':bound_pair,'Hmax_upper_bound':1-bound_pair,'Hthr_n21':Hthr['n21'],'Hthr_n12':Hthr['n12'],'bound_proves_n21':bool(1-bound_pair<=Hthr['n21']),'bound_proves_n12':bool(1-bound_pair<=Hthr['n12'])}
 print('B',nm,'spanning_level',bestlvl,'Hmax_upper',1-bound_pair,'Hthr',Hthr,'proves?',out['B'][nm]['bound_proves_n21'],out['B'][nm]['bound_proves_n12'],flush=True)
json.dump(out,open(MY+'/outputs/audit_phase100_hyperplane_basis.json','w'),indent=2); print('DONE')
