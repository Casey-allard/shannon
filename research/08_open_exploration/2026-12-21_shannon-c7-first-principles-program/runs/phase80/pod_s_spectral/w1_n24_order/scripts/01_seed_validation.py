"""01_seed_validation.py -- build current n24 D23163 full-kernel MITM, validate seed stats/hitting/order baseline."""
import json,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n24_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'; sp=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(sp); sp.loader.exec_module(p36); U1=p36.U1
K21=np.array([[1,0,0,0,0,0,1,0,0,0,0,0,0,0,5,0,1,0,4,3,5],[0,1,0,0,0,0,3,0,0,0,0,0,0,0,0,0,6,3,0,2,0],[0,0,1,0,0,0,0,0,2,0,5,0,0,4,0,6,0,0,0,0,2],[0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0],[0,0,0,0,1,0,0,0,0,2,0,0,4,0,0,2,6,1,0,0,0],[0,0,0,0,0,0,0,1,4,0,0,0,0,1,0,5,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,1,0,0,0,0,5,3,0,0,0]],dtype=int)
K24=np.zeros((8,24),dtype=int); K24[:7,:21]=K21; K24[7,21:]=[1,2,3]
t0=time.time(); D,wt=lib.buildD(K24); w=lib.weights_from_wt(wt); Z=float(w.sum()); t_build=round(time.time()-t0,2); print('BUILD12+12 D',len(D),'Z',Z,'sec',t_build,flush=True)
t=time.time(); D2,wt2=lib.buildD_13_11(K24); print('BUILD13+11 D',len(D2),'Z',float(lib.weights_from_wt(wt2).sum()),'sec',round(time.time()-t,2),flush=True)
t=time.time(); ssf=lib.stats_fast_safe(D,w,24); print('SAFE stats sec',round(time.time()-t,2),'Rphi',ssf['R_phi'],'R2',ssf['R2'],'RJ',ssf['R_J'],flush=True)
t=time.time(); sp36=p36.stats(D,w,range(24),24); print('P36 stats sec',round(time.time()-t,2),'Rphi',sp36['R_phi'],'R2',sp36['R2'],'RJ',sp36['R_J'],flush=True)
safer={'R_phi':ssf['R_phi']-sp36['R_phi'],'R2':ssf['R2']-sp36['R2'],'R_J':ssf['R_J']-sp36['R_J']}
print('safe-p36 diffs',safer,flush=True)
# hitting direct full over all7^8 tuples (chunked 7^7 groups)
t=time.time(); h=lib.hit_bad_full(K24); print('FULL HITTING',h,'sec',round(time.time()-t,2),flush=True)
out={'K24_original':K24.tolist(),'order':list(range(24)),'rank':8,'D_12_12':int(len(D)),'D_13_11':int(len(D2)),'Z':Z,'stats_safe':ssf,'stats_p36':sp36,'safe_p36_diffs':safer,'hitting_direct':h,'timings':{'build_12_12':t_build},'seconds':round(time.time()-t0,2)}; json.dump(out,open(os.path.join(OUT,'01_seed_validation.json'),'w'),indent=1); print('DONE',round(time.time()-t0,2),flush=True)
