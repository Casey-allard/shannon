"""02_verify_hitting_eval.py -- verify greedy systematic n21 hitting G, MITM D21,
and evaluate R2/Rphi/RJ/Rfull/E/target via Phase36 prefix-DP evaluator."""
import importlib.util,itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36)
P=7; U1=p36.U1
def syndromes(D,cols):
 # D shape N x len(cols) int; cols shape7 x m
 return (D.astype(np.int16)@cols.T)%7
def main():
 t0=time.time(); ex=json.load(open(os.path.join(OUT,'01_explore_greedy.json'))); chosen=np.array(ex['chosen'],dtype=int) # 14 x7 columns
 G=np.zeros((7,21),dtype=int); G[:,:7]=np.eye(7,dtype=int); G[:,7:]=chosen.T%7
 # verify all nonzero coefficient vectors
 coeff=np.array(list(itertools.product(range(7),repeat=7)),dtype=np.int8); K=(coeff.astype(np.int16)@G)%7
 zero=np.all(K==0,axis=1); bad=np.sum((~zero)&(~np.any((K==3)|(K==4),axis=1)))
 hitting={'size':int(len(coeff)),'nonzero':int(np.sum(~zero)),'hitting_bad':int(bad),'all_nonzero_hit':bool(bad==0),'G':G.tolist(),'extra_columns':chosen.tolist()}
 print('HITTING',hitting['size'],hitting['nonzero'],hitting['hitting_bad'],flush=True)
 # MITM D=Kperp∩{0,±1}^21 = {d: G d=0}
 DL=np.array(list(itertools.product([0,1,6],repeat=10)),dtype=np.int8); DR=np.array(list(itertools.product([0,1,6],repeat=11)),dtype=np.int8)
 SL=syndromes(DL,G[:,:10]); SR=syndromes(DR,G[:,10:])
 SD={}
 for i,row in enumerate(SL): SD.setdefault(tuple(int(x) for x in row),[]).append(i)
 pairs=[]
 for j,row in enumerate(SR):
  need=tuple(int(x) for x in ((-row)%7));
  if need in SD:
   for i in SD[need]: pairs.append((i,j))
 D=np.empty((len(pairs),21),dtype=np.int8)
 for q,(i,j) in enumerate(pairs): D[q,:10]=DL[i]; D[q,10:]=DR[j]
 # verify G D^T=0
 res=int(np.max(np.abs(((G@D.T)%7).astype(int)))) if len(D) else None
 wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); pd=w/Z; Ea=float(np.sum(pd*wt)); Cfull=float(np.sum(pd*pd)); target=Ea*math.log(1/U1)
 print('D size',len(D),'res',res,'Ea',Ea,'target',target,'Cfull',Cfull,flush=True)
 st=p36.stats(D,w,range(21),21); print('STATS R2',st['R2'],'Rphi',st['R_phi'],'RJ',st['R_J'],'Rfull',st['R_full'],'time',round(time.time()-t0,2),flush=True)
 out={'hitting':hitting,'D_via_MITM':{'size':int(len(D)),'weight_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'Z':Z,'max_GDt':res,'seconds':round(time.time()-t0,2)},'stats':st,'seconds':round(time.time()-t0,2)}
 np.savez_compressed(os.path.join(OUT,'n21_greedy_D.npz'),D=D)
 with open(os.path.join(OUT,'02_verify_hitting_eval.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote')
if __name__=='__main__': main()
