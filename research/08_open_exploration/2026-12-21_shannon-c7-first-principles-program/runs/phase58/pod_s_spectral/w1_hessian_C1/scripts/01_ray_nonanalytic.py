"""01_ray_nonanalytic.py -- fit R(t)=R0+A t+C t log(1/t)+B t^2 along all342 rays
at C1 n9bestRphi coset vertex; detect non-C2 log singularity and generalized curvature."""
import importlib.util,json,math,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('cl',os.path.join(HERE,'coset_lib.py')); cl=importlib.util.module_from_spec(spec); spec.loader.exec_module(cl)
K1=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]])
def main():
 t0=time.time(); ev=cl.CosetEval(K1); r0=ev.evaluate({0:1.0}); f0=r0['R_phi']; r20=r0['R2']; print('f0',f0,'R20',r20,flush=True)
 ts=np.array([1e-7,3e-7,1e-6,3e-6,1e-5,3e-5,1e-4,3e-4]); L=np.log(1/ts)
 rows=[]
 for c in range(1,343):
  ys=[]; r2s=[]
  for t in ts:
   r=ev.evaluate({0:float(1-t),c:float(t)}); ys.append(r['R_phi']); r2s.append(r['R2'])
  ys=np.array(ys); r2s=np.array(r2s); slope=(ys-f0)/ts; r2slope=(r2s-r20)/ts
  # fit slope=A+C*log(1/t)+B*t ; design [1,L,t]
  X=np.vstack([np.ones(len(ts)),L,ts]).T; coef=np.linalg.lstsq(X,slope,rcond=None)[0]; pred=X@coef; resid=float(np.max(np.abs(slope-pred)))
  # R2 fit quadratic slope=a+b*t
  X2=np.vstack([np.ones(len(ts)),ts]).T; c2=np.linalg.lstsq(X2,r2slope,rcond=None)[0]
  rows.append({'c':c,'A':float(coef[0]),'C_log':float(coef[1]),'B_t':float(coef[2]),'resid_slope':resid,'slope_t1e-7':float(slope[0]),'slope_t3e-4':float(slope[-1]),'R2_A':float(c2[0]),'R2_B':float(c2[1]),'general_curv_at_t1e-7_-C_over_t':float(-coef[1]/ts[0]),'general_curv_at_t3e-4':float(-coef[1]/ts[-1])})
 vals=sorted(rows,key=lambda r:r['C_log']); out={'R0':f0,'R20':r20,'t_grid':ts.tolist(),'fits':'slope(t)=A+C log(1/t)+B t; R(t)=R0+A t+C t log(1/t)+0.5 B t^2 approx; C>0 implies second derivative ~ -C/t -> -inf, slope -> +inf as t->0','count':len(rows),'C_log_min':vals[0],'C_log_max':vals[-1],'all_C_positive':bool(all(r['C_log']>0 for r in rows)),'C_log_range':[vals[0]['C_log'],vals[-1]['C_log']],'A_range':[min(r['A'] for r in rows),max(r['A'] for r in rows)],'max_resid':max(r['resid_slope'] for r in rows),'rows':rows,'seconds':round(time.time()-t0,2)}
 json.dump(out,open(os.path.join(OUT,'01_ray_nonanalytic.json'),'w'),indent=1); print('all C>0',out['all_C_positive'],'C range',out['C_log_range'],'A range',out['A_range'],'maxresid',out['max_resid'],'sec',out['seconds'],'minC',vals[0],'maxC',vals[-1],flush=True)
if __name__=='__main__': main()
