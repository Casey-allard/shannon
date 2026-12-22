import itertools,json,os,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('lib',os.path.join(HERE,'n18_search_lib.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
K=lib.K18seed; t0=time.time(); recs=[]; fails=0
for idx,perm in enumerate(itertools.permutations(range(18)),1):
 rec,info=lib.eval_full(K[:,perm])
 if rec is None: fails+=1; continue
 rec['order']=list(perm); recs.append(rec)
 if idx%60==0:
  best=min(recs,key=lambda r:r['R_phi']); print('PROGRESS',idx,'best',best['R_phi'],'D',best['D'],'sec',round(time.time()-t0,1),flush=True)
  tmp=os.path.join(OUT,'02_order_all720.json.tmp'); json.dump({'progress_permutations':idx,'fails':fails,'best_Rphi':best,'best_R2':min(recs,key=lambda r:r['R2']),'best_RJ':min(recs,key=lambda r:r['R_J']),'seconds':round(time.time()-t0,2)},open(tmp,'w'),indent=1); os.replace(tmp,os.path.join(OUT,'02_order_all720.json'))
best=min(recs,key=lambda r:r['R_phi']); br2=min(recs,key=lambda r:r['R2']); brj=min(recs,key=lambda r:r['R_J']); out={'n_permutations':720,'n_evaluated':len(recs),'fails':fails,'best_Rphi':best,'best_R2':br2,'best_RJ':brj,'top_Rphi':sorted(recs,key=lambda r:r['R_phi'])[:20],'seconds':round(time.time()-t0,2)}; json.dump(out,open(os.path.join(OUT,'02_order_all720.json'),'w'),indent=1); print('DONE720 bestRphi',best['R_phi'],'D',best['D'],'order',best['order'],'bestR2',br2['R2'],'Rphi_at_bestR2',br2['R_phi'],'bestRJ',brj['R_J'],'sec',out['seconds'],flush=True)
