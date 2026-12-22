#!/usr/bin/env python3
import os,sys,json,time
import numpy as np
MY=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); CR=os.path.abspath(os.path.join(os.path.dirname(__file__),'../../../../..')); sys.path.insert(0,CR+'/runs/phase86/pod_e_entropy/members/c7-e-w5/scripts'); import audit_lib as A
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,2],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,1,0,0,0,0,5],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,5,0,0,4,0,0,5,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,2,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=np.int64)
W95=json.load(open(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w5/submission.json')); K24=np.array([x for x in W95['single_column_candidates'] if x['n']==24][0]['K_new_rows'],dtype=np.int64); K51=np.array([x for x in W95['single_column_candidates'] if x['n']==51][0]['K_new_rows'],dtype=np.int64); K30=K51[7:,:30]
D21=A.build_D_mitm(K21).astype(np.int16); D24=np.load(MY+'/outputs/_phase100_D24new.npy'); D30=np.load(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/candidate94_Dnew.npy').astype(np.int16)
Dmap={'n21':D21,'n24new':D24,'n30new':D30}; Kmap={'n21':K21,'n24new':K24,'n30new':K30}
def rank7_fast(M):
 M=M.astype(np.int64)%7; nr,nc=M.shape; row=0
 for col in range(nc):
  piv=np.nonzero(M[row:,col])[0]
  if len(piv)==0: continue
  i=row+int(piv[0]); M[[row,i]]=M[[i,row]]
  inv=pow(int(M[row,col]),-1,7); M[row]=(M[row]*inv)%7
  mask=np.nonzero(M[:,col])[0]; mask=mask[mask!=row]
  if len(mask): M[mask]=(M[mask]-M[mask,col][:,None]*M[row][None,:])%7
  row+=1
  if row==nr: break
 return row
with open(CR+'/runs/phase94/pod_v_verify/c7-v-w4/outputs/_exact94_A0_dec.json') as f: d0=json.load(f); u=float(d0['u'])
out={'phase':100,'B':{},'thresholds':{}}
# thresholds from Phase98 arrays
R21=np.load(CR+'/runs/phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy').astype(float); R210=float(R21[0]); mu21=float(R21[R21>R210+1e-12].min()-R210); delta21=R210-float(R21.min()); R12=np.array([x['Rphi_coset'] for x in json.load(open(CR+'/runs/phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'))['spectrum']],float); R120=float(R12[0]); mu12=float(R12[R12>R120+1e-12].min()-R120); delta12=R120-float(R12.min()); Hthr={'n21':mu21/(delta21+mu21),'n12':mu12/(delta12+mu12)}; out['thresholds']={'mu21':mu21,'mu12':mu12,'delta21':delta21,'delta12':delta12,'Hthr':Hthr}; print('THR',Hthr,flush=True)
for nm,D in Dmap.items():
 t0=time.time(); wt=np.sum(D!=0,axis=1).astype(int); w=u**wt.astype(float); Z=float(w.sum()); hist={int(ww):int((wt==ww).sum()) for ww in np.unique(wt)}; dim=rank7_fast(D); vals=sorted(int(x) for x in np.unique(wt)); 
 def rank_le(W): return rank7_fast(D[wt<=W])
 # find minimal weight spanning level binary search over weight values
 lo,hi=0,len(vals)-1; assert rank_le(vals[hi])==dim
 while lo<hi:
  mid=(lo+hi)//2
  if rank_le(vals[mid])==dim: hi=mid
  else: lo=mid+1
 wspan=vals[lo]; rk=rank_le(wspan)
 pair=2*(u**wspan)/Z; Hbound=1-pair
 out['B'][nm]={'N':int(len(D)),'rankK':A.rank_mod7(Kmap[nm]),'n':D.shape[1],'dim_eff_spanD':dim,'Z':Z,'weight_hist':hist,'wspan_min_spanning_weight':wspan,'rank_at_wspan':rk,'pair_mass_at_wspan':float(pair),'P_nonzero_lower_bound':float(pair),'Hmax_upper_bound':float(Hbound),'Hthr_n21':Hthr['n21'],'Hthr_n12':Hthr['n12'],'proves_n21_threshold':bool(Hbound<=Hthr['n21']),'proves_n12_threshold':bool(Hbound<=Hthr['n12']),'pair_mass_by_weight_low':{str(ww):float(2*u**ww/Z) for ww in vals[:8]},'seconds':round(time.time()-t0,2)}
 print('B',nm,out['B'][nm],flush=True)
json.dump(out,open(MY+'/outputs/audit_phase100_basis_fast.json','w'),indent=2); print('DONE')
