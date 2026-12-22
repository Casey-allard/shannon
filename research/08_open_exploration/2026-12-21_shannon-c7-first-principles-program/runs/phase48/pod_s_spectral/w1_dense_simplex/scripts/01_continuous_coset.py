"""01_continuous_coset.py -- continuous optimization of R_phi over n9 coset simplex
q in Delta343 for C0/C1. Uses Phase37 w4 CosetEval. Validates vertices/sparse,
computes all342 directional slopes at vertices, random multic-coset perturbations,
and continuous weight optimization on sparse supports (SLSQP softmax)."""
import importlib.util,json,os,time,math
import numpy as np
from scipy.optimize import minimize
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('cl',os.path.join(HERE,'coset_lib.py')); cl=importlib.util.module_from_spec(spec); spec.loader.exec_module(cl)
K0=np.array([[4,5,0,2,5,1,1,0,0],[5,3,4,5,5,6,6,1,1],[0,0,0,0,0,0,1,2,3]])
K1=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]])
def main():
 t0=time.time(); out={'validation':{},'directions':{},'multi_perturb':{},'optimization':{},'N':343}
 evs={'C0':cl.CosetEval(K0),'C1':cl.CosetEval(K1)}
 for nm,ev in evs.items():
  r=ev.evaluate({0:1.0}); out['validation'][nm]={'vertex':{k:r[k] for k in ['R2','R_phi','R_J','R_full','E','target','C_full','EC']},'num_q_evals':1}; print('VALID',nm,'R2',r['R2'],'Rphi',r['R_phi'],flush=True)
 # read 2 known sparse points from w4 random output if present
 w4f='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase37/pod_s_spectral/w4_other_P9/outputs/03_random_q.json'
 try:
  w4=json.load(open(w4f));
  for nm,key in [('C0','K0'),('C1','K1')]:
   arr=w4.get(key,{}).get('random_sparse',[]) if isinstance(w4.get(key),dict) else []
   out['validation'][nm]['w4_random_count']=len(arr)
   if arr:
    rec=arr[0]; q=dict(zip(rec.get('support',[]),rec.get('weights',[]))) if 'support' in rec else rec.get('q',{})
    if q:
     rr=evs[nm].evaluate(q); out['validation'][nm]['sparse_check']={'phase37_R2':rec.get('R2'),'phase37_Rphi':rec.get('R_phi'),'own_R2':rr['R2'],'own_Rphi':rr['R_phi'],'match':bool(abs(rr['R2']-rec.get('R2',-9))<1e-10 and abs(rr['R_phi']-rec.get('R_phi',-9))<1e-10)}; print('SPARSE VAL',nm,out['validation'][nm]['sparse_check'],flush=True)
 except Exception as e: print('w4 read skip',e)
 # all342 directional slopes from vertex coset0 at eps=1e-5 for Rphi & R2
 for nm,ev in evs.items():
  base=ev.evaluate({0:1.0}); slopes=[]; t=time.time()
  for c in range(1,343):
   q={0:1-1e-5,c:1e-5}; r=ev.evaluate(q); slopes.append({'c':c,'dRphi':(r['R_phi']-base['R_phi'])/1e-5,'dR2':(r['R2']-base['R2'])/1e-5,'Rphi':r['R_phi'],'R2':r['R2']})
  out['directions'][nm]={'eps':1e-5,'count':len(slopes),'min_dRphi':min(slopes,key=lambda x:x['dRphi']),'max_dRphi':max(slopes,key=lambda x:x['dRphi']),'all_dRphi_positive':bool(all(x['dRphi']>0 for x in slopes)),'min_dR2':min(slopes,key=lambda x:x['dR2']),'all_dR2_positive':bool(all(x['dR2']>0 for x in slopes)),'seconds':round(time.time()-t,2),'rows':slopes}
  print('DIRS',nm,'min dRphi',out['directions'][nm]['min_dRphi'],'allpos',out['directions'][nm]['all_dRphi_positive'],'sec',out['directions'][nm]['seconds'],flush=True)
  json.dump(out,open(os.path.join(OUT,'01_continuous_coset.json'),'w'),indent=1)
 # random multi-coset perturbations near vertex and global random sparse support samples
 rng=np.random.default_rng(20261248)
 for nm,ev in evs.items():
  base=ev.evaluate({0:1.0}); recs=[]; t=time.time()
  # near-vertex multi-coset directions q=(1-eps)delta0+eps*w, supports k=2..20
  for eps in [1e-4,0.001,0.01,0.05,0.1,0.25,0.5]:
   for k in [2,5,10,20]:
    for _ in range(2):
     cs=np.concatenate([[0],rng.choice(np.arange(1,343),size=k-1,replace=False)]); w=rng.dirichlet(np.ones(k)); q={int(int(c)):float(1-eps)*w[0] if False else 0.0} if False else {int(c):float((1-eps)*(1.0 if i==0 else 0.0)+eps*wi) for i,(c,wi) in enumerate(zip(cs,w))}
     q[int(0)]=(1-eps)*1.0+eps*float(w[0]); r=ev.evaluate(q); recs.append({'kind':'near_vertex','eps':eps,'support':int(k),'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'support_list':[int(c) for c in cs],'weights':list(q.values())})
  # global random sparse supports k=2..20 Dirichlet
  for k in [2,3,5,8,12,20]:
   for _ in range(8):
    cs=rng.choice(np.arange(343),size=k,replace=False); w=rng.dirichlet(np.ones(k)); q={int(c):float(x) for c,x in zip(cs,w)}; r=ev.evaluate(q); recs.append({'kind':'random_sparse','support':int(k),'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'support_list':[int(c) for c in cs],'weights':list(w)})
  bestphi=min(recs,key=lambda x:x['R_phi']); bestr2=min(recs,key=lambda x:x['R2']); out['multi_perturb'][nm]={'count':len(recs),'seconds':round(time.time()-t,2),'best_Rphi':bestphi,'best_R2':bestr2,'any_below_vertex_Rphi':bool(bestphi['R_phi']<base['R_phi']-1e-12),'any_Rphi_le0':bool(any(x['R_phi']<=0 for x in recs)),'any_R2_le0':bool(any(x['R2']<=0 for x in recs)),'rows':recs}
  print('PERT',nm,'n',len(recs),'bestRphi',bestphi['R_phi'],'bestR2',bestr2['R2'],'sec',round(time.time()-t,2),flush=True)
  json.dump(out,open(os.path.join(OUT,'01_continuous_coset.json'),'w'),indent=1)
 # continuous weight optimization on sparse supports with SLSQP (softmax), for Rphi
 for nm,ev in evs.items():
  base=ev.evaluate({0:1.0}); runs=[]; t=time.time()
  for k in [3,5,8]:
   for start in range(2):
    cs=np.concatenate([[0],rng.choice(np.arange(1,343),size=k-1,replace=False)]); w0=rng.dirichlet(np.ones(k)); z0=np.log(w0)
    def unpack(z):
     zz=z-np.max(z); ex=np.exp(zz); return ex/ex.sum()
    evals=[0]
    def fun(z):
     w=unpack(z); q={int(c):float(wi) for c,wi in zip(cs,w)}; r=ev.evaluate(q); evals[0]+=1; return r['R_phi']
    res=minimize(fun,z0,method='SLSQP',options={'maxiter':25,'ftol':1e-10,'disp':False})
    w=unpack(res.x); q={int(c):float(wi) for c,wi in zip(cs,w)}; r=ev.evaluate(q); runs.append({'support':int(k),'count_nonzero':int(np.sum(w>1e-8)),'success':bool(res.success),'nfev':evals[0],'R2':r['R2'],'R_phi':r['R_phi'],'R_J':r['R_J'],'R_full':r['R_full'],'weights':w.tolist(),'support_list':[int(c) for c in cs]})
    print('OPT',nm,'k',k,'start',start,'nfev',evals[0],'Rphi',r['R_phi'],'R2',r['R2'],'nonzero',runs[-1]['count_nonzero'],flush=True)
  out['optimization'][nm]={'runs':runs,'seconds':round(time.time()-t,2),'best_Rphi':min(runs,key=lambda x:x['R_phi']),'any_below_vertex':bool(min(runs,key=lambda x:x['R_phi'])['R_phi']<base['R_phi']-1e-10),'any_Rphi_le0':bool(any(x['R_phi']<=0 for x in runs)),'any_R2_le0':bool(any(x['R2']<=0 for x in runs))}
  json.dump(out,open(os.path.join(OUT,'01_continuous_coset.json'),'w'),indent=1)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'01_continuous_coset.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
