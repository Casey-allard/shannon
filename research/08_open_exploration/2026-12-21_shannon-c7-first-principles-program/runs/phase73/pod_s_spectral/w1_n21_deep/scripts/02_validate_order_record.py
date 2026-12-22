"""02_validate_order_record.py -- validate order-improved n21 record from D7317 full MITM."""
import itertools,json,math,os,time,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n21_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
CO=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
def main():
 d=json.load(open(os.path.join(OUT,'01_order_hillclimb.json'))); K=np.array(d['K_original'],dtype=int)%7; order=d['best_order']; t0=time.time()
 # full hitting check all823542 nonzero
 t=time.time(); hbad=lib.hit_bad(K,True); print('hitting bad',hbad,'sec',round(time.time()-t,2),flush=True)
 # rank
 M=K.copy(); rank=0
 for c in range(21):
  piv=next((i for i in range(rank,7) if M[i,c]%7),None)
  if piv is None: continue
  M[[rank,piv]]=M[[piv,rank]]; inv=pow(int(M[rank,c]),-1,7); M[rank]=M[rank]*inv%7
  for i in range(7):
   if i!=rank and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[rank])%7
  rank+=1
 D,wt=lib.buildD(K); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D[:,order],w,range(21),21)
 # K permuted columns by order, identity stats
 Kperm=K[:,order]; Dp,wtp=lib.buildD(Kperm); wp=np.array([U1**int(x) for x in wtp]); stp=p36.stats(Dp,wp,range(21),21)
 # verify split11+10 D size for original
 # (reuse from validation inline quickly)
 out={'K21_original_rows':K.tolist(),'order_best':order,'K21_columns_reordered_by_order':Kperm.tolist(),'rank_mod7':rank,'hitting_nonzero':len(CO),'hitting_bad':hbad,'D':int(len(D)),'Z':float(w.sum()),'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full'],'EC':st['EC'],'Kperm_identity_R_phi':stp['R_phi'],'Kperm_identity_matches':abs(stp['R_phi']-st['R_phi'])<1e-12,'below_D7317_baseline':bool(st['R_phi']<0.9694505041325705-1e-9),'baseline':0.9694505041325705,'improvement_vs_baseline':0.9694505041325705-st['R_phi'],'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'02_validate_order_record.json'),'w'),indent=1); print('rank',rank,'bad',hbad,'D',len(D),'Z',out['Z'],'Rphi',st['R_phi'],'R2',st['R2'],'RJ',st['R_J'],'Rfull',st['R_full'],'Ea',st['E_a'],'target',st['target'],'Cfull',st['C_full'],'Kperm_match',out['Kperm_identity_matches'],'sec',out['seconds'],flush=True)
if __name__=='__main__': main()
