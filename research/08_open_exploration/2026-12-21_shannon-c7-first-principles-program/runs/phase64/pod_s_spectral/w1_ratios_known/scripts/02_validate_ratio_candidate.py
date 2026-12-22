"""02_validate_ratio_candidate.py -- validate archive adversarial max Iq/Rphi candidate D133."""
import itertools,json,math,os
import numpy as np
import importlib.util
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('m','01_iq_ratios.py') if False else None
# copy minimal statsK
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1; LN7=math.log(7)
G12=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); CO=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int8); CO=CO[np.any(CO!=0,axis=1)]
def main():
 d=json.load(open(os.path.join(OUT,'01_iq_ratios.json'))); cand=d['archive_candidates']['top10'][0]; K=np.array(cand['K'],dtype=int)%7
 # rank
 M=K.copy(); rr=0
 for c in range(12):
  piv=next((i for i in range(rr,4) if M[i,c]%7),None)
  if piv is None: continue
  M[[rr,piv]]=M[[piv,rr]]; inv=pow(int(M[rr,c]),-1,7); M[rr]=M[rr]*inv%7
  for i in range(4):
   if i!=rr and M[i,c]%7: M[i]=(M[i]-int(M[i,c])*M[rr])%7
  rr+=1
 Kv=(CO.astype(np.int16)@K)%7; bad=int(np.sum(~np.any((Kv==3)|(Kv==4),axis=1)))
 mask=np.all((G12.astype(np.int16)@K.T)%7==0,axis=1); D=G12[mask]; wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); st=p36.stats(D,w,range(12),12); logM=(12-rr)*LN7; HYX=math.log(Z)+st['target']; Iq=logM-HYX
 out={'source_archive':cand['state'],'K12_rows':K.tolist(),'order':list(range(12)),'rank_mod7':rr,'hitting_nonzero':len(CO),'hitting_bad':bad,'D_direct':int(len(D)),'M':7**(12-rr),'Hp':logM,'Z':Z,'H_Y_given_X':HYX,'Iq':Iq,'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'Ea':st['E_a'],'target':st['target'],'C_full':st['C_full'],'ratio_Iq_Rphi':Iq/st['R_phi'],'EC':st['EC']}
 json.dump(out,open(os.path.join(OUT,'02_adversarial_ratio_candidate.json'),'w'),indent=1); print('rank',rr,'bad',bad,'D',len(D),'Rphi',st['R_phi'],'Iq',Iq,'ratio',out['ratio_Iq_Rphi'],'R2',st['R2'],'RJ',st['R_J'],'Rfull',st['R_full'],'target',st['target'],'Z',Z,flush=True)
if __name__=='__main__': main()
