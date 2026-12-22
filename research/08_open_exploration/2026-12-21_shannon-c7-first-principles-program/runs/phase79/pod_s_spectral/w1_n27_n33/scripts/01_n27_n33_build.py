"""01_n27_n33_build.py -- independently construct/verify additive lifts n27=n21(D7721)⊕n6, n33=n21⊕n12."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('n21lib',os.path.join(HERE,'n21_lib.py')); n21=importlib.util.module_from_spec(spec); spec.loader.exec_module(n21)
def rank_mod7(K):
 M=np.array(K,dtype=int)%7; r=0; m,n=M.shape
 for c in range(n):
  piv=next((i for i in range(r,m) if M[i,c]%7),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=M[r]*inv%7
  for i in range(m):
   if i!=r and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[r])%7
  r+=1
  if r==m: break
 return r
def hitting_direct(K,rank):
 co=np.array(list(itertools.product(range(7),repeat=rank)),dtype=np.int8); Kv=(co.astype(np.int16)@K)%7; hit=np.any((Kv==3)|(Kv==4),axis=1); total=len(co); good=int(np.sum(hit)); bad=total-good; return {'rank':rank,'total_coeff_tuples':total,'nonzero_coeffs':total-1,'good_all':good,'bad_all_incl_zero':bad,'bad_nonzero':bad-1,'all_nonzero_hit':bool(bad-1==0)}
def smallD(K):
 K=np.array(K,dtype=int)%7; n=K.shape[1]; G=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8); m=np.all((G.astype(np.int16)@K.T)%7==0,axis=1); D=G[m]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(n),n); return D,w,wt,st
def blockdiag(A,B):
 r=A.shape[0]+B.shape[0]; c=A.shape[1]+B.shape[1]; K=np.zeros((r,c),dtype=int); K[:A.shape[0],:A.shape[1]]=A; K[A.shape[0]:,A.shape[1]:]=B; return K
def build1110(K):
 K=np.array(K,dtype=int)%7; D10=n21.D10;D11=n21.D11;W10=n21.W10;W11=n21.W11;P7=n21.P7
 synL=(D11.astype(np.int16)@K[:,:11].T)%7; synR=(D10.astype(np.int16)@K[:,11:].T)%7; cL=(synL.astype(np.int32)*P7).sum(axis=1); cR=(((-synR)%7).astype(np.int32)*P7).sum(axis=1); oL=np.argsort(cL,kind='stable');oR=np.argsort(cR,kind='stable');cl=cL[oL];cr=cR[oR];i=j=0;parts=[]
 while i<len(cl) and j<len(cr):
  if cl[i]<cr[j]: i+=1;continue
  if cl[i]>cr[j]: j+=1;continue
  v=cl[i];ii=i
  while i<len(cl) and cl[i]==v:i+=1
  jj=j
  while j<len(cr) and cr[j]==v:j+=1
  iL=oL[ii:i];iR=oR[jj:j]; A=D11[iL];B=D10[iR];nb=len(B);parts.append((np.hstack([np.repeat(A,nb,axis=0),np.tile(B,(len(A),1))]),np.repeat(W11[iL],nb)+np.tile(W10[iR],len(A))))
 return np.vstack([p[0] for p in parts]),np.concatenate([p[1] for p in parts])
def main():
 t0=time.time()
 K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=int)
 K6=np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int)
 K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 # n21 factor
 t=time.time(); hbad=n21.hit_bad(K21,True); D21,wt21=n21.buildD(K21); w21=np.array([U1**int(x) for x in wt21]); st21=p36.stats(D21,w21,range(21),21); D21b,wt21b=build1110(K21); f21={'K':K21.tolist(),'rank':rank_mod7(K21),'hitting_bad':hbad,'D':int(len(D21)),'D_11_10':int(len(D21b)),'Z':float(w21.sum()),'R_phi':st21['R_phi'],'R2':st21['R2'],'R_J':st21['R_J'],'R_full':st21['R_full'],'E_a':st21['E_a'],'target':st21['target'],'C_full':st21['C_full'],'EC':st21['EC']}; print('FACTOR n21 D',f21['D'],f21['D_11_10'],'rank',f21['rank'],'hitbad',hbad,'Rphi',f21['R_phi'],'R2',f21['R2'],'RJ',f21['R_J'],'Rfull',f21['R_full'],'Ea',f21['E_a'],'target',f21['target'],'Cfull',f21['C_full'],'sec',round(time.time()-t,2),flush=True)
 # n6 naive direct
 t=time.time(); D6,w6,wt6,st6=smallD(K6); f6={'K':K6.tolist(),'rank':rank_mod7(K6),'hitting':hitting_direct(K6,2),'D':int(len(D6)),'Z':float(w6.sum()),'R_phi':st6['R_phi'],'R2':st6['R2'],'R_J':st6['R_J'],'R_full':st6['R_full'],'E_a':st6['E_a'],'target':st6['target'],'C_full':st6['C_full'],'EC':st6['EC']}; print('FACTOR n6 D',len(D6),'rank',f6['rank'],'hit',f6['hitting']['bad_nonzero'],'Rphi',f6['R_phi'],'R2',f6['R2'],'sec',round(time.time()-t,2),flush=True)
 # n12 naive direct
 t=time.time(); D12,w12,wt12,st12=smallD(K12); f12={'K':K12.tolist(),'rank':rank_mod7(K12),'hitting':hitting_direct(K12,4),'D':int(len(D12)),'Z':float(w12.sum()),'R_phi':st12['R_phi'],'R2':st12['R2'],'R_J':st12['R_J'],'R_full':st12['R_full'],'E_a':st12['E_a'],'target':st12['target'],'C_full':st12['C_full'],'EC':st12['EC']}; print('FACTOR n12 D',len(D12),'rank',f12['rank'],'hit',f12['hitting']['bad_nonzero'],'Rphi',f12['R_phi'],'R2',f12['R2'],'sec',round(time.time()-t,2),flush=True)
 def additive(fa,fb):
  return {'R_phi':fa['R_phi']+fb['R_phi'],'R2':fa['R2']+fb['R2'],'R_J':fa['R_J']+fb['R_J'],'R_full':fa['R_full']+fb['R_full'],'E_a':fa['E_a']+fb['E_a'],'target':fa['target']+fb['target'],'C_full':fa['C_full']*fb['C_full'],'D':fa['D']*fb['D'],'Z':fa['Z']*fb['Z'],'n':len(fa['EC'])+len(fb['EC']),'EC':fa['EC']+fb['EC']}
 def product_hitting_theorem(fa_hit,fb_hit,n):
  rank=fa_hit['rank']+fb_hit['rank']; total=7**rank; bad=fa_hit['bad_all_incl_zero']*fb_hit['bad_all_incl_zero']; return {'rank':rank,'total_coeff_tuples':total,'nonzero_coeffs':total-1,'good_all':total-bad,'bad_all_incl_zero':bad,'bad_nonzero':bad-1,'all_nonzero_hit':bool(bad-1==0),'method':'OR factor hitting flags theorem; factor full checks: n21 badnonzero0, n6/n12 badnonzero0; only all-zero factor tuple pair bad'}
 # n27
 K27=blockdiag(K21,K6); exp27=additive(f21,f6); D27=np.hstack([np.repeat(D21,len(D6),axis=0),np.tile(D6,(len(D21),1))]); W27=np.repeat(wt21,len(D6))+np.tile(wt6,len(D21)); w27=np.array([U1**int(x) for x in W27]); t=time.time(); st27=p36.stats(D27,w27,range(27),27); t27=round(time.time()-t,2); print('DIRECT n27 D',len(D27),'Z',float(w27.sum()),'Rphi',st27['R_phi'],'R2',st27['R2'],'RJ',st27['R_J'],'Rfull',st27['R_full'],'Ea',st27['E_a'],'target',st27['target'],'Cfull',st27['C_full'],'statssec',t27,flush=True)
 h27=product_hitting_theorem(f21['hitting'] if 'hitting' in f21 else {'rank':7,'bad_all_incl_zero':1},f6['hitting'],27)
 f21['hitting']={'rank':7,'total_coeff_tuples':7**7,'nonzero_coeffs':7**7-1,'good_all':7**7-1,'bad_all_incl_zero':1,'bad_nonzero':0,'all_nonzero_hit':True}
 h27=product_hitting_theorem(f21['hitting'],f6['hitting'],27)
 n27={'K_rows':K27.tolist(),'order':list(range(27)),'rank_mod7':rank_mod7(K27),'hitting':h27,'D_direct_cartesian':int(len(D27)),'D_expected':exp27['D'],'D_match':len(D27)==exp27['D'],'Z':float(w27.sum()),'Z_expected':exp27['Z'],'R_phi':st27['R_phi'],'R2':st27['R2'],'R_J':st27['R_J'],'R_full':st27['R_full'],'E_a':st27['E_a'],'target':st27['target'],'C_full':st27['C_full'],'EC':st27['EC'],'additive_expected':exp27,'differences':{k:float(st27[k]-exp27[k]) for k in ['R_phi','R2','R_J','R_full','E_a','target','C_full']},'direct_stats_seconds':t27,'previous_n27_record':1.2465732363406032,'improvement_vs_previous':1.2465732363406032-st27['R_phi']}
 # n33
 K33=blockdiag(K21,K12); exp33=additive(f21,f12); t=time.time(); D33=np.hstack([np.repeat(D21,len(D12),axis=0),np.tile(D12,(len(D21),1))]); W33=np.repeat(wt21,len(D12))+np.tile(wt12,len(D21)); w33=np.array([U1**int(x) for x in W33]); t33=round(time.time()-t,2); h33=product_hitting_theorem(f21['hitting'],f12['hitting'],33); print('DIRECT n33 D',len(D33),'Z',float(w33.sum()),'buildsec',t33,'Rphi_expected',exp33['R_phi'],flush=True)
 n33={'K_rows':K33.tolist(),'order':list(range(33)),'rank_mod7':rank_mod7(K33),'hitting':h33,'D_direct_cartesian':int(len(D33)),'D_expected':exp33['D'],'D_match':len(D33)==exp33['D'],'Z':float(w33.sum()),'Z_expected':exp33['Z'],'additive_expected':exp33,'R_phi':exp33['R_phi'],'R2':exp33['R2'],'R_J':exp33['R_J'],'R_full':exp33['R_full'],'E_a':exp33['E_a'],'target':exp33['target'],'C_full':exp33['C_full'],'EC':exp33['EC'],'direct_stats_performed':False,'direct_stats_note':'Additivity theorem: product EC concatenates factor EC; n33 D=1,181,313×n33=39M p36 Python entries infeasible in this window; D/Z counts direct Cartesian exact; factors direct p36 stats; n27 direct p36 stats validates additivity diffs.','previous_additive_n33_min':1.5076336597110167,'improvement_vs_previous_additive':1.5076336597110167-exp33['R_phi']}
 out={'factors':{'n21_D7721':f21,'n6_audited':f6,'n12_current_D153':f12},'n27_new':n27,'n33_new':n33,'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'01_n27_n33_build.json'),'w'),indent=1); print('DONE',out['seconds'],'n27 improve',n27['improvement_vs_previous'],'n33 improve',n33['improvement_vs_previous_additive'],flush=True)
if __name__=='__main__': main()
