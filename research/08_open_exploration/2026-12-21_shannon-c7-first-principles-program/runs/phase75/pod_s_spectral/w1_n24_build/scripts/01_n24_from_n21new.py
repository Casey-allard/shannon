"""01_n24_from_n21new.py -- full-kernel MITM n24 = CURRENT n21new D7633 ⊕ L3 verification."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1; LN7=math.log(7)
spec=importlib.util.spec_from_file_location('n21',os.path.join(HERE,'n21_lib.py')); n21=importlib.util.module_from_spec(spec); spec.loader.exec_module(n21)
D12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); D13=np.array(list(itertools.product([0,1,6],repeat=13)),dtype=np.int8); D11=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8); D3=np.array(list(itertools.product([0,1,6],repeat=3)),dtype=np.int8)
W12=np.sum(D12!=0,axis=1); W13=np.sum(D13!=0,axis=1); W11=np.sum(D11!=0,axis=1); P8=(7**np.arange(8,dtype=np.int32))
def buildD_general(K,left,right,wl,wr):
 K=np.array(K,dtype=int)%7; synL=(left.astype(np.int16)@K[:,:left.shape[1]].T)%7; synR=(right.astype(np.int16)@K[:,left.shape[1]:].T)%7; cL=(synL.astype(np.int32)*P8).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*P8).sum(axis=1); oL=np.argsort(cL,kind='stable'); oR=np.argsort(cR,kind='stable'); cl=cL[oL]; cr=cR[oR]; i=j=0; parts=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1;continue
  if cl[i]>cr[j]: j+=1;continue
  v=cl[i];ii=i
  while i<len(cl) and cl[i]==v:i+=1
  jj=j
  while j<len(cr) and cr[j]==v:j+=1
  iL=oL[ii:i];iR=oR[jj:j]; A=left[iL];B=right[iR];nb=len(B); parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(wl[iL],nb)+np.tile(wr[iR],len(A))))
 if not parts: return np.zeros((0,left.shape[1]+right.shape[1]),dtype=np.int8),np.zeros(0,dtype=int)
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
def hitting_stats(K):
 r=K.shape[0]; co=np.array(list(itertools.product(range(7),repeat=r)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; hit=np.any((Kv==3)|(Kv==4),axis=1); total=len(co); good=int(np.sum(hit)); bad=total-good; return {'rank_rows':r,'total_coeff_tuples':total,'nonzero_coeffs':total-1,'good_all':good,'bad_all_incl_zero':bad,'bad_nonzero':bad-1,'all_nonzero_hit':bool(bad-1==0),'hit_flags':hit}
def main():
 t0=time.time()
 K21=np.array([[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]],dtype=int)
 K3=np.array([[1,2,3]],dtype=int); K24=np.zeros((8,24),dtype=int); K24[:7,:21]=K21; K24[7,21:]=[1,2,3]
 # factor n21new full validation
 h21=[]; # full hitting check via n21 lib
 t=time.time(); hb21=n21.hit_bad(K21,True); D21,wt21=n21.buildD(K21); w21=np.array([U1**int(x) for x in wt21]); st21=p36.stats(D21,w21,range(21),21); Z21=float(w21.sum()); print('N21 FACTOR hitting_bad',hb21,'D',len(D21),'Z',Z21,'Rphi',st21['R_phi'],'R2',st21['R2'],'RJ',st21['R_J'],'Rfull',st21['R_full'],'Ea',st21['E_a'],'target',st21['target'],'Cfull',st21['C_full'],'sec',round(time.time()-t,2),flush=True)
 # line factor direct
 mask3=np.all((D3.astype(np.int16)@K3.T)%7==0,axis=1); D3f=D3[mask3]; w3=np.array([U1**int(x) for x in np.sum(D3f!=0,axis=1)]); st3=p36.stats(D3f,w3,range(3),3); Z3=float(w3.sum()); print('L3 FACTOR D',len(D3f),'Z',Z3,'Rphi',st3['R_phi'],flush=True)
 # hitting K24 exact via full factor flags outer product over all coeff tuples
 co21=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8); co3=np.array(list(itertools.product(range(7),repeat=1)),dtype=np.int8)
 Kv21=(co21.astype(np.int16)@K21)%7; hit21=np.any((Kv21==3)|(Kv21==4),axis=1); Kv3=(co3.astype(np.int16)@K3)%7; hit3=np.any((Kv3==3)|(Kv3==4),axis=1)
 arr=hit21[:,None]|hit3[None,:]; total=int(arr.size); good=int(np.sum(arr)); bad=total-good; hit24={'rank':8,'total_coeff_tuples':total,'nonzero_coeffs':total-1,'good_all':good,'bad_all_incl_zero':bad,'bad_nonzero':bad-1,'all_nonzero_hit':bool(bad-1==0),'factor_flags_formula':'hit21(cA) OR hit3(cB)'}
 print('HITTING24',hit24,flush=True)
 # direct hitting full on K24 maybe chunk verify 5.76M? use block flags is exact; additionally verify K24 rank
 M=K24.copy(); rank=0
 for c in range(24):
  piv=next((i for i in range(rank,8) if M[i,c]%7),None)
  if piv is None: continue
  M[[rank,piv]]=M[[piv,rank]]; inv=pow(int(M[rank,c]),-1,7); M[rank]=M[rank]*inv%7
  for i in range(8):
   if i!=rank and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[rank])%7
  rank+=1
 # full MITM split12+12
 t=time.time(); D24,wt24=buildD_general(K24,D12,D12,W12,W12); w24=np.array([U1**int(x) for x in wt24]); Z24=float(w24.sum()); st24=p36.stats(D24,w24,range(24),24); t1212=round(time.time()-t,2); print('MITM12+12 D',len(D24),'Z',Z24,'statssec',t1212,flush=True)
 # independent split13+11 (left13 right11)
 t=time.time(); D24b,wt24b=buildD_general(K24,D13,D11,W13,W11); w24b=np.array([U1**int(x) for x in wt24b]); Z24b=float(w24b.sum()); st24b=p36.stats(D24b,w24b,range(24),24); t1311=round(time.time()-t,2); print('MITM13+11 D',len(D24b),'Z',Z24b,'Rphi',st24b['R_phi'],'sec',t1311,flush=True)
 # factor Cartesian D21×D3 direct stats
 Dcart=np.hstack([np.repeat(D21,len(D3f),axis=0),np.tile(D3f,(len(D21),1))]); Wcart=np.repeat(wt21,len(D3f))+np.tile(np.sum(D3f!=0,axis=1),len(D21)); wcart=np.array([U1**int(x) for x in Wcart]); stc=p36.stats(Dcart,wcart,range(24),24); print('CART D',len(Dcart),'Z',float(wcart.sum()),'Rphi',stc['R_phi'],flush=True)
 exp={'R_phi':st21['R_phi']+st3['R_phi'],'R2':st21['R2']+st3['R2'],'R_J':st21['R_J']+st3['R_J'],'R_full':st21['R_full']+st3['R_full'],'E_a':st21['E_a']+st3['E_a'],'target':st21['target']+st3['target'],'C_full':st21['C_full']*st3['C_full'],'D':len(D21)*len(D3f),'Z':Z21*Z3}
 out={'K21new_factor':{'K':K21.tolist(),'rank':7,'hitting_bad':hb21,'D':int(len(D21)),'Z':Z21,'R_phi':st21['R_phi'],'R2':st21['R2'],'R_J':st21['R_J'],'R_full':st21['R_full'],'E_a':st21['E_a'],'target':st21['target'],'C_full':st21['C_full'],'EC':st21['EC']},'L3_factor':{'K':K3.tolist(),'D':len(D3f),'Z':Z3,'R_phi':st3['R_phi'],'R2':st3['R2'],'R_J':st3['R_J'],'R_full':st3['R_full'],'E_a':st3['E_a'],'target':st3['target'],'C_full':st3['C_full'],'EC':st3['EC']},'K24_rows':K24.tolist(),'order':list(range(24)),'rank_mod7':rank,'hitting24':hit24,'D_MITM12_12':int(len(D24)),'D_MITM13_11':int(len(D24b)),'D_cartesian':int(len(Dcart)),'D_expected':exp['D'],'D_all_match':int(len(D24))==int(len(D24b))==int(len(Dcart))==exp['D'],'Z_MITM12_12':Z24,'Z_MITM13_11':Z24b,'Z_cartesian':float(wcart.sum()),'Z_expected':exp['Z'],'R_phi':st24['R_phi'],'R2':st24['R2'],'R_J':st24['R_J'],'R_full':st24['R_full'],'E_a':st24['E_a'],'target':st24['target'],'C_full':st24['C_full'],'EC':st24['EC'],'Rphi_13_11':st24b['R_phi'],'Rphi_cartesian':stc['R_phi'],'additive_expected':exp,'differences':{k:float(st24[k]-exp[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']},'previous_n24_record':1.1169961080013877,'improvement_vs_previous_n24':1.1169961080013877-st24['R_phi'],'all8_lines':[]}
 # all hitting lines quick stats
 for L in [(1,2,3),(1,2,4),(1,3,2),(1,3,5),(1,4,2),(1,4,5),(1,5,3),(1,5,4)]:
  KL=np.array([L]); maskL=np.all((D3.astype(np.int16)@KL.T)%7==0,axis=1); DL=D3[maskL]; wL=np.array([U1**int(x) for x in np.sum(DL!=0,axis=1)]); sL=p36.stats(DL,wL,range(3),3); out['all8_lines'].append({'L':L,'D':len(DL),'R_phi':sL['R_phi'],'Z':float(wL.sum())})
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_n24_from_n21new.json'),'w'),indent=1); print('DONE',out['seconds'],'Rphi',st24['R_phi'],'vs prev',out['improvement_vs_previous_n24'],flush=True)
if __name__=='__main__': main()
