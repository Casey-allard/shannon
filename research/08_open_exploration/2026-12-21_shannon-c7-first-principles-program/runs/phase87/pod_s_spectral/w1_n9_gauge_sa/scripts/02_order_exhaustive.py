import itertools,json,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n9_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
K=lib.K9seed; shard=int(os.environ.get('SHARD','0')); nsh=int(os.environ.get('NSHARD','4')); t0=time.time(); bestphi=None; bestR2=None; bestRJ=None; n=0; fails=0; total=0
for idx,perm in enumerate(itertools.permutations(range(9))):
 if idx%nsh!=shard: continue
 rec,info=lib.eval_full(K[:,perm]); n+=1; total+=1
 if rec is None: fails+=1; continue
 rec['order']=list(perm)
 if bestphi is None or rec['R_phi']<bestphi['R_phi']: bestphi=rec
 if bestR2 is None or rec['R2']<bestR2['R2']: bestR2=rec
 if bestRJ is None or rec['R_J']<bestRJ['R_J']: bestRJ=rec
 if n%2000==0:
  print('SHARD',shard,'n',n,'best',bestphi['R_phi'],'D',bestphi['D'],'R2best',bestR2['R2'],'RJbest',bestRJ['R_J'],'sec',round(time.time()-t0,1),flush=True)
  tmp=os.path.join(OUT,f'02_order_shard_{shard}.json.tmp'); json.dump({'shard':shard,'nshard':nsh,'n_evaluated':n,'fails':fails,'best_Rphi':bestphi,'best_R2':bestR2,'best_RJ':bestRJ,'seconds':round(time.time()-t0,2)},open(tmp,'w'),indent=1); os.replace(tmp,os.path.join(OUT,f'02_order_shard_{shard}.json'))
json.dump({'shard':shard,'nshard':nsh,'n_evaluated':n,'fails':fails,'best_Rphi':bestphi,'best_R2':bestR2,'best_RJ':bestRJ,'seconds':round(time.time()-t0,2)},open(os.path.join(OUT,f'02_order_shard_{shard}.json'),'w'),indent=1); print('DONE SHARD',shard,'n',n,'best',bestphi['R_phi'],'D',bestphi['D'],'order',bestphi['order'],'R2best',bestR2['R2'],'RJbest',bestRJ['R_J'],'sec',round(time.time()-t0,2),flush=True)
