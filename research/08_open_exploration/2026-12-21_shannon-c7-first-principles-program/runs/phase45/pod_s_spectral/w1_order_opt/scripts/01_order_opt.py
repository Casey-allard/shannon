"""01_order_opt.py -- order/permutation optimization and sign-flip checks for Phase44 n12 witness."""
import importlib.util,itertools,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
P36='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase36/pod_s_spectral/w1_n21_direct/scripts/01_n21_products.py'
spec=importlib.util.spec_from_file_location('p36',P36); p36=importlib.util.module_from_spec(spec); spec.loader.exec_module(p36); U1=p36.U1
K12=np.array([[4,5,0,2,5,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]],dtype=int)
def main():
 t0=time.time(); D12all=np.array(list(itertools.product([0,1,6],repeat=12)),dtype=np.int8); mask=np.all((D12all.astype(np.int16)@K12.T)%7==0,axis=1); D=D12all[mask].astype(np.int8); wt=np.sum(D!=0,axis=1); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum())
 out={'K12':K12.tolist(),'D_size':int(len(D)),'Z':Z,'weight_hist':{str(int(k)):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},'target_invariant':float(p36.stats(D,w,range(12),12)['target']),'Rfull_invariant':float(p36.stats(D,w,range(12),12)['R_full']),'sections':{}}
 base=p36.stats(D,w,range(12),12); out['baseline']=base; print('base',{k:base[k] for k in ['R2','R_phi','R_J','R_full']},'sec',round(time.time()-t0,2),flush=True)
 best={'R2':(base['R2'],list(range(12)),base),'R_phi':(base['R_phi'],list(range(12)),base),'R_J':(base['R_J'],list(range(12)),base)}
 def ev(order,tag=None):
  st=p36.stats(D,w,order,12)
  for key in best:
   if st[key]<best[key][0]: best[key]=(st[key],list(order),st)
  return st
 # all single swaps
 t1=time.time(); sw=[]
 for i in range(12):
  for j in range(i+1,12):
   o=list(range(12)); o[i],o[j]=o[j],o[i]; st=ev(o); sw.append({'swap':[i,j],'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J']})
 out['sections']['single_swaps']={'count':len(sw),'best_R2':min(sw,key=lambda x:x['R2']),'best_Rphi':min(sw,key=lambda x:x['R_phi']),'best_RJ':min(sw,key=lambda x:x['R_J']),'seconds':round(time.time()-t1,2),'rows':sw}
 print('single swaps',len(sw),'sec',round(time.time()-t1,2),'bestR2',min(sw,key=lambda x:x['R2']),flush=True)
 # random permutations
 rng=np.random.default_rng(20261245); t1=time.time(); rr=[]
 for _ in range(120):
  o=rng.permutation(12).tolist(); st=ev(o); rr.append({'order':o,'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J']})
 out['sections']['random']={'count':len(rr),'best_R2':min(rr,key=lambda x:x['R2']),'best_Rphi':min(rr,key=lambda x:x['R_phi']),'seconds':round(time.time()-t1,2),'rows':rr}
 print('random',len(rr),'sec',round(time.time()-t1,2),'bestR2',min(rr,key=lambda x:x['R2']),'bestRphi',min(rr,key=lambda x:x['R_phi']),flush=True)
 # greedy swap hillclimb from several starts for each objective
 t1=time.time(); hills={}
 starts=[('identity',list(range(12)))]+[(f'rand{k}',rng.permutation(12).tolist()) for k in range(4)]
 for key in ['R2','R_phi','R_J']:
  keybest=(9,None,None); runs=[]
  for sn,order in starts:
   cur=list(order); st=p36.stats(D,w,cur,12); val=st[key]; it=0
   while it<8:
    it+=1; improved=False; bestv=val; besto=None; bestst=None
    for i in range(12):
     for j in range(i+1,12):
      o=cur.copy(); o[i],o[j]=o[j],o[i]; s2=p36.stats(D,w,o,12)
      if s2[key]<bestv-1e-13: bestv=s2[key]; besto=o; bestst=s2; improved=True
    if not improved: break
    cur=besto; val=bestv; st=bestst
   runs.append({'start':sn,'final_value':val,'order':cur,'iters':it,'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J']})
   for k2 in best:
    if st[k2]<best[k2][0]: best[k2]=(st[k2],cur,st)
   if val<keybest[0]: keybest=(val,cur,st)
  hills[key]={'best_value':keybest[0],'best_order':keybest[1],'best_stats':keybest[2],'runs':runs}
 out['sections']['hillclimb']={'seconds':round(time.time()-t1,2),'by_objective':hills}
 print('hillclimb sec',round(time.time()-t1,2),'best',{k:(hills[k]['best_value'],hills[k]['best_order']) for k in hills},flush=True)
 # global best across all
 out['best']={k:{'value':best[k][0],'order':best[k][1],'stats':best[k][2]} for k in best}
 # sign flips / reflections at baseline order (and at best R2 order)
 t1=time.time(); sgn=[]
 for i in range(12):
  Ds=D.copy(); Ds[:,i]=(Ds[:,i]*6)%7; st=p36.stats(Ds,w,range(12),12); sgn.append({'flip':[i],'R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J']})
 Ds=((-D)%7).astype(np.int8); st=p36.stats(Ds,w,range(12),12); sgn.append({'flip':'global_negation','R2':st['R2'],'R_phi':st['R_phi'],'R_J':st['R_J']})
 mx=max(max(abs(s[k]-base[k]) for k in ['R2','R_phi','R_J']) for s in sgn)
 out['sections']['sign_flips']={'tests':sgn,'max_abs_diff_vs_baseline':float(mx),'all_invariant':bool(mx<1e-9),'seconds':round(time.time()-t1,2)}
 print('sign maxdiff',mx,flush=True)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_order_opt.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
