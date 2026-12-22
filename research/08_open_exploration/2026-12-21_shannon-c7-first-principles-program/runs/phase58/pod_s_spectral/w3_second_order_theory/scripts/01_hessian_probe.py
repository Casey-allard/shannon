#!/usr/bin/env python3
"""Phase 58: C1 vertex ray first/second derivatives and mixed-direction curvature via Phase37 quotient evaluator."""
import importlib.util,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
S=os.path.join(ROOT,'runs/phase37/pod_s_spectral/w2_mixtures_opt/scripts/01_coset_mixture.py')
spec=importlib.util.spec_from_file_location('mix',S);mix=importlib.util.module_from_spec(spec);spec.loader.exec_module(mix)
K=mix.K1;digs,code=mix.make_K(K);syn=digs
def eval_q(q):return mix.evaluate_q(q,syn)
base=eval_q({0:1.0});f0=base['R_phi'];r20=base['R2'];print('base',f0,r20)
def fit_ray(qfun,ts):
 vals=[];R2s=[]
 for t in ts:
  q=qfun(t);r=eval_q(q);vals.append(r['R_phi']);R2s.append(r['R2'])
 # polynomial fit degree4 with t,t^2... ; intercept fixed? use all incl0 if t includes0
 A=np.vstack([np.ones(len(ts)),ts,np.array(ts)**2,np.array(ts)**3,np.array(ts)**4]).T
 co=np.linalg.lstsq(A,np.array(vals),rcond=None)[0];co2=np.linalg.lstsq(A,np.array(R2s),rcond=None)[0]
 return {'t':ts,'Rphi':vals,'R2':R2s,'fit_Rphi':co.tolist(),'fit_R2':co2.tolist(),'Rphi_slope':float(co[1]),'Rphi_second':float(2*co[2]),'R2_slope':float(co2[1]),'R2_second':float(2*co2[2])}
ts=[0.0,0.0005,0.001,0.002,0.004,0.008,0.016,0.032]
out={'base':{'Rphi':f0,'R2':r20},'rays':{}}
for g in [1,2,3,11,13,57,89,112,153,307]:
 r=fit_ray(lambda t,g=g:{0:1-t,g:t},ts);out['rays'][str(g)]=r;print('ray',g,'slope',r['Rphi_slope'],'second',r['Rphi_second'],'R2 slope',r['R2_slope'],'second',r['R2_second'],flush=True)
# mixed direction v with components (g,h) both +t: q=(1-2t)delta0+t deltag+t deltah
pairs=[(1,11),(11,89),(11,112),(1,89),(11,153)]
out['mixed']={}
for g,h in pairs:
 r=fit_ray(lambda t,g=g,h=h:{0:1-2*t,g:t,h:t},ts);out['mixed'][f'{g},{h}']=r;print('mixed',g,h,'slope',r['Rphi_slope'],'second',r['Rphi_second'],flush=True)
# 4-component direction equal weights t each
out['multi4']=fit_ray(lambda t:{0:1-4*t,1:t,11:t,89:t,153:t},ts);print('multi4 slope',out['multi4']['Rphi_slope'],'second',out['multi4']['Rphi_second'])
with open(os.path.join(OUT,'01_hessian_probe.json'),'w') as f:json.dump(out,f,indent=2)
print('done')
