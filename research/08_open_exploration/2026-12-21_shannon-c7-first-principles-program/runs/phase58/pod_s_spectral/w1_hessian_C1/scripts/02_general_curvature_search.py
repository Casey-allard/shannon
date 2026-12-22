"""02_general_curvature_search.py -- summarize non-C2 ray curvature, test multic-coset
directions (random/targeted) near vertex and all342 rays over t grid; seek lower Rphi."""
import importlib.util,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('cl',os.path.join(HERE,'coset_lib.py')); cl=importlib.util.module_from_spec(spec); spec.loader.exec_module(cl)
K1=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]])
def main():
 t0=time.time(); ev=cl.CosetEval(K1); r0=ev.evaluate({0:1.0}); f0=r0['R_phi']; r20=r0['R2']; rays=json.load(open(os.path.join(OUT,'01_ray_nonanalytic.json'))); rows=rays['rows']
 out={'base':{'R_phi':f0,'R2':r20,'K1':K1.tolist()},'ray_summary':{'count':len(rows),'all_C_log_positive':all(r['C_log']>0 for r in rows),'C_log_min':min(rows,key=lambda r:r['C_log']),'C_log_max':max(rows,key=lambda r:r['C_log']),'A_min':min(rows,key=lambda r:r['A']),'A_max':max(rows,key=lambda r:r['A']),'R2_B_range':[min(r['R2_B'] for r in rows),max(r['R2_B'] for r in rows)],'generalized_curvature_t1e-5':{'all_negative':all(-r['C_log']/1e-5<0 for r in rows),'min':min(-r['C_log']/1e-5 for r in rows),'max':max(-r['C_log']/1e-5 for r in rows)},'finite_diff_slope_t1e-7_range':[min(r['slope_t1e-7'] for r in rows),max(r['slope_t1e-7'] for r in rows)],'finite_diff_slope_t3e-4_range':[min(r['slope_t3e-4'] for r in rows),max(r['slope_t3e-4'] for r in rows)]},'ray_t_scan':{},'multic_search':{},'random_direction_log':[]}
 # all342 rays scan over moderate t grid (separate from small-t fit)
 ts=[1e-6,1e-5,1e-4,1e-3,1e-2,0.05,0.1,0.25,0.5,0.9]
 ray_scan=[]; best={'R_phi':f0,'q':{0:1.0},'note':'vertex'}
 for c in range(1,343):
  for t in ts:
   r=ev.evaluate({0:1-t,c:t});
   if r['R_phi']<best['R_phi']-1e-13: best={'R_phi':r['R_phi'],'R2':r['R2'],'q':{0:1-t,c:t},'note':'ray'}
  # recompute values list for two selected ts plus min
  vals=[]
  for t in [1e-4,1e-2,0.1,0.5]:
   r=ev.evaluate({0:1-t,c:t}); vals.append({'t':t,'R_phi':r['R_phi'],'R2':r['R2']})
  ray_scan.append({'c':c,'samples':vals})
 out['ray_t_scan']={'ts':ts,'count_rays':342,'best_below_vertex':best,'min_Rphi_over_all_samples':min(min(s['R_phi'] for s in rr['samples']) for rr in ray_scan),'rows':ray_scan}
 print('ray scan done',round(time.time()-t0,2),'best',best,flush=True)
 # random multi-coset directions
 rng=np.random.default_rng(20261258); recs=[]; bestM={'R_phi':f0,'q':{0:1.0}}
 # targeted supports using lowest C_log and lowest A cosets
 lowC=[r['c'] for r in sorted(rows,key=lambda x:x['C_log'])[:40]]; lowA=[r['c'] for r in sorted(rows,key=lambda x:x['A'])[:40]]
 cand_dirs=[]
 for k in [2,3,5,8,12,20]:
  for _ in range(5):
   cs=rng.choice(np.arange(1,343),size=k,replace=False); w=rng.dirichlet(np.ones(k)); cand_dirs.append((f'rand_k{k}',cs,w))
 for label,basecs in [('lowC',lowC),('lowA',lowA)]:
  for k in [5,10,20]:
   for _ in range(3):
    cs=rng.choice(basecs,size=k,replace=False); w=rng.dirichlet(np.ones(k)); cand_dirs.append((f'{label}_k{k}',cs,w))
 for nm,cs,w in cand_dirs:
  for t in [1e-5,1e-4,1e-3,1e-2,0.05,0.2,0.5]:
   q={int(c):float(t*wi) for c,wi in zip(cs,w)}; q[0]=q.get(0,0.0)+float(1-t); r=ev.evaluate(q); rec={'kind':nm,'k':len(cs),'t':t,'R_phi':r['R_phi'],'R2':r['R2'],'D':r.get('support',None),'q_nonzero':[(int(k),float(v)) for k,v in q.items() if v>1e-14]};
   if r['R_phi']<bestM['R_phi']-1e-13: bestM={'R_phi':r['R_phi'],'R2':r['R2'],'q':q,'kind':nm,'t':t}
   recs.append(rec)
 print('multi search done',len(recs),'best',bestM['R_phi'],'sec',round(time.time()-t0,2),flush=True)
 out['multic_search']={'evals':len(recs),'best':bestM,'all_above_vertex':bool(bestM['R_phi']>=f0-1e-12),'rows':recs}
 # random sparse direction log fit check for a few directions
 for idx,(nm,cs,w) in enumerate(cand_dirs[:10]):
  tvals=np.array([1e-7,3e-7,1e-6,3e-6,1e-5,3e-5,1e-4,3e-4]); L=np.log(1/tvals); ys=[]; r2=[]
  for t in tvals:
   q={int(c):float(t*wi) for c,wi in zip(cs,w)}; q[0]=1-t; r=ev.evaluate(q); ys.append(r['R_phi']); r2.append(r['R2'])
  ys=np.array(ys); slope=(ys-f0)/tvals; X=np.vstack([np.ones(len(tvals)),L,tvals]).T; coef=np.linalg.lstsq(X,slope,rcond=None)[0]
  out['random_direction_log'].append({'name':nm,'k':len(cs),'C_log':float(coef[1]),'A':float(coef[0]),'resid':float(np.max(np.abs(slope-X@coef))),'slope_t1e-7':float(slope[0]),'slope_t3e-4':float(slope[-1])}); print('dirlog',nm,'C',float(coef[1]),'A',float(coef[0]),'resid',float(np.max(np.abs(slope-X@coef))),flush=True)
 out['seconds']=round(time.time()-t0,2); json.dump(out,open(os.path.join(OUT,'02_general_curvature_search.json'),'w'),indent=1); print('wrote',out['seconds'])
if __name__=='__main__': main()
