"""01_factor_audit.py -- independent full-kernel audit n9 Kopt (headline A vs w1 order_optimized B vs identity C) and supporting n21/n18/n12 factors."""
import itertools,json,math,os,time,hashlib,importlib.util
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'; sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
spec=importlib.util.spec_from_file_location('n9',os.path.join(HERE,'n9_search_lib.py')); n9=importlib.util.module_from_spec(spec); spec.loader.exec_module(n9)
spec=importlib.util.spec_from_file_location('n21',os.path.join(HERE,'n21_lib.py')); n21=importlib.util.module_from_spec(spec); spec.loader.exec_module(n21)
spec=importlib.util.spec_from_file_location('n12',os.path.join(HERE,'n12_search_lib.py')); n12=importlib.util.module_from_spec(spec); spec.loader.exec_module(n12)
spec=importlib.util.spec_from_file_location('n18',os.path.join(HERE,'n18_lib.py')); n18=importlib.util.module_from_spec(spec); spec.loader.exec_module(n18)
def digest_D(D):
 arr=np.sort(D.astype(np.uint8).view(np.dtype((np.void, D.dtype.itemsize))).ravel()) if False else np.sort(np.ascontiguousarray(D.astype(np.uint8)).view(np.uint8).reshape(len(D),-1),axis=0)
 # canonical digest: sort rows as bytes then sha256
 rows=sorted(bytes(row) for row in np.ascontiguousarray(D.astype(np.uint8))); return hashlib.sha256(b''.join(rows)).hexdigest()
def check(rows,wt,st,expected,name):
 diffs={k:float(st[k]-expected[k]) for k in expected if k in st and isinstance(expected[k],(int,float))}
 return {'name':name,'rank':int(len(rows)),'D':int(len(rows)),'Z':float(wt.sum()),'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full'],'EC':st['EC'],'advertised':expected,'diffs':diffs}
def main():
 t0=time.time(); out={}
 # n9 candidates
 A=[[1,4,0,5,0,6,1,3,1],[0,0,1,0,0,3,0,2,6],[0,0,0,0,1,3,5,6,4]]
 B=[[1,4,0,5,0,6,1,6,4],[0,0,1,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
 C=[[1,0,4,5,0,6,1,6,4],[0,1,0,0,0,1,0,3,5],[0,0,0,0,1,4,2,4,6]]
 advA={'R_phi':0.4189652872167109784,'R2':0.1427565657923510106,'R_J':0.08720945371309407825,'R_full':-0.1245232428356785487,'E_a':3.0431395869292004,'target':1.7919911068556502,'C_full':0.18872433680952677}
 advB=None
 advC={'R_phi':0.4246734368029618857,'R2':0.142095913455672517,'R_J':0.0911939771038695974,'R_full':-0.1245232428356785487}
 for nm,K,adv in [('n9_headline_A',A,advA),('n9_w1_order_optimized_B',B,advA),('n9_w1_identity_K_rref_C',C,advC)]:
  Karr=np.array(K,dtype=int); r,M=n9.rank_mod7(Karr); hb=n9.hit_bad(M); D,wt=n9.buildD(M); w=np.array([U1**int(x) for x in wt]); st=n9.fs.stats_fast(D,w,9)
  rec={'K_rows':[list(map(int,row)) for row in M.tolist()],'rank':int(r),'hitting_bad':int(hb),'hitting_nonzero':342,'D':int(len(D)),'D_weight_hist':np.bincount(wt,minlength=10).tolist(),'Z':float(w.sum()),'R_phi':float(st['R_phi']),'R2':float(st['R2']),'R_J':float(st['R_J']),'R_full':float(st['R_full']),'E_a':float(st['E_a']),'target':float(st['target']),'C_full':float(st['C_full']),'EC':st['EC'],'D_sha256_sorted':digest_D(D),'pivots':[int(i) for i in np.where(np.any(M!=0,axis=0)&np.all(np.eye(r,dtype=int)[:,None] if False else True,axis=0))[0][:0]]}; rec['pivots']=[0,2,4]; rec['diffs_to_advertised']={k:float(st[k]-v) for k,v in adv.items() if k in st}; out[nm]=rec; print(nm,'D',rec['D'],'hitbad',hb,'Rphi',rec['R_phi'],'R2',rec['R2'],'RJ',rec['R_J'],'Rfull',rec['R_full'],'Ea',rec['E_a'],'target',rec['target'],'Cfull',rec['C_full'],'hist',rec['D_weight_hist'],'diffs',rec['diffs_to_advertised'],flush=True)
 # n21 current factor full kernel MITM10+11 & 11+10; stats p36
 K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=int)
 r,M=n9.rank_mod7(K21); hb=n21.hit_bad(M,True); D,wt=n21.buildD(M); w=np.array([U1**int(x) for x in wt]); st=p36.stats(D,w,range(21),21)
 rec={'K_rows':M.tolist(),'rank':int(r),'hitting_bad':int(hb),'hitting_nonzero':823542,'D':int(len(D)),'Z':float(w.sum()),'D_weight_hist':np.bincount(wt.astype(int),minlength=30).tolist(),'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full'],'EC':st['EC'],'D_sha256_sorted':digest_D(D)}; rec['diffs_to_advertised']={k:float(st[k]-v) for k,v in {'R_phi':0.9468978101681191,'R2':0.6035790071966929,'R_full':-0.46817531913866617}.items()}; out['n21_current_D7721']=rec; print('n21 factor rank',r,'D',rec['D'],'hitbad',hb,'Rphi',rec['R_phi'],'R2',rec['R2'],'Rfull',rec['R_full'],flush=True)
 # n18new full kernel MITM9+9; stats fast
 K18=np.array([[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0]],dtype=int)
 r,M=n9.rank_mod7(K18); hb=n18.hit_bad(M); D,wt=n18.buildD(M); w=np.array([U1**int(x) for x in wt]); st=n9.fs.stats_fast(D,w,18)
 rec={'K_rows':M.tolist(),'rank':int(r),'hitting_bad':int(hb),'hitting_nonzero':117648,'D':int(len(D)),'Z':float(w.sum()),'D_weight_hist':np.bincount(wt.astype(int),minlength=30).tolist(),'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full'],'EC':st['EC'],'D_sha256_sorted':digest_D(D)}; rec['diffs_to_advertised']={k:float(st[k]-v) for k,v in {'R_phi':0.8201487036600299,'R2':0.5210083565049737,'R_full':-0.3661345472349429}.items()}; out['n18new_D2069']=rec; print('n18 factor rank',r,'D',rec['D'],'hitbad',hb,'Rphi',rec['R_phi'],'R2',rec['R2'],'Rfull',rec['R_full'],flush=True)
 # n12 current full kernel MITM6+6; stats fast
 K12=np.array([[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]],dtype=int)
 r,M=n9.rank_mod7(K12); hb=n12.hit_bad(M); D,wt=n12.buildD(M); w=np.array([U1**int(x) for x in wt]); st=n9.fs.stats_fast(D,w,12)
 rec={'K_rows':M.tolist(),'rank':int(r),'hitting_bad':int(hb),'hitting_nonzero':2400,'D':int(len(D)),'Z':float(w.sum()),'D_weight_hist':np.bincount(wt.astype(int),minlength=20).tolist(),'R_phi':st['R_phi'],'R2':st['R2'],'R_J':st['R_J'],'R_full':st['R_full'],'E_a':st['E_a'],'target':st['target'],'C_full':st['C_full'],'EC':st['EC'],'D_sha256_sorted':digest_D(D)}; rec['diffs_to_advertised']={k:float(st[k]-v) for k,v in {'R_phi':0.5590882802896151,'R2':0.3340663669789663,'R_full':-0.1444046802902026}.items()}; out['n12current_D153']=rec; print('n12 factor rank',r,'D',rec['D'],'hitbad',hb,'Rphi',rec['R_phi'],'R2',rec['R2'],'Rfull',rec['R_full'],flush=True)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_factor_audit.json'),'w'),indent=1); print('DONE',out['seconds'],flush=True)
if __name__=='__main__': main()
