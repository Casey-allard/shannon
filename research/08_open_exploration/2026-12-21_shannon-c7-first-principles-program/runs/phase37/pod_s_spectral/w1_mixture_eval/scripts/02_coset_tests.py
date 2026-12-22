"""02_coset_tests.py -- coset-translate mixture tests (same/different crystals)."""
import importlib.util,json,os,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
spec=importlib.util.spec_from_file_location('mixlib',os.path.join(HERE,'01_mixture_curves.py')); lib=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib)
def run_pair(name,Ka,ca,Kb,cb,weights):
 infa=lib.crystal_info(np.array(Ka,dtype=int),np.array(ca,dtype=int)); infb=lib.crystal_info(np.array(Kb,dtype=int),np.array(cb,dtype=int)); t=time.time(); prep=lib.prepare([infa,infb]); curve=[]
 for tt in weights:
  st=lib.eval_prepared(prep,[tt,1-tt]); curve.append({'t':tt,**{k:st[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full','row_support_avg_weighted']}})
 return {'prep':{'H_dim':prep['H_dim'],'H_size':prep['H_size'],'reps':prep['reps']},'seconds':round(time.time()-t,2),'curve':curve}
def main():
 t0=time.time(); out={'tests':{},'note':'coset shifts; uniform on affine coset c+K^perp.'}
 K0=lib.comps_raw['C0']; K1=lib.comps_raw['C1']; K4=lib.comps_raw['C4']; zero=[0]*9
 # same crystal disjoint coset (C0 shifted by e0) and same-support coset (shift by a Kperp vector)
 out['tests']['C0_plus_shifted_C0_disjoint']=run_pair('same-disjoint',K0,zero,K0,[1,0,0,0,0,0,0,0,0],[0,.25,.5,.75,1]); print('same disjoint',out['tests']['C0_plus_shifted_C0_disjoint']['prep'],out['tests']['C0_plus_shifted_C0_disjoint']['curve'],flush=True)
 Kp0=lib.rref_null(np.array(K0,dtype=int)); sh=[int(x) for x in Kp0[0]]
 out['tests']['C0_plus_shifted_C0_same_support']=run_pair('same-same',K0,zero,K0,sh,[0,.5,1]); print('same support',out['tests']['C0_plus_shifted_C0_same_support']['prep'],out['tests']['C0_plus_shifted_C0_same_support']['curve'],flush=True)
 c0=[1,2,3,4,5,6,0,1,2]; c1=[3,1,4,1,5,2,6,0,2]
 out['tests']['C0_c1_shifted_plus_C1_c1_shifted']=run_pair('diff-shift',K0,c0,K1,c1,[0,.25,.5,.75,1]); print('diff shifted',out['tests']['C0_c1_shifted_plus_C1_c1_shifted']['prep'],out['tests']['C0_c1_shifted_plus_C1_c1_shifted']['curve'],flush=True)
 out['tests']['C0_zero_plus_C4_shifted']=run_pair('C0-C4-shift',K0,zero,K4,[2,1,0,3,6,4,5,1,2],[0,.25,.5,.75,1]); print('C0C4 shifted',out['tests']['C0_zero_plus_C4_shifted']['prep'],out['tests']['C0_zero_plus_C4_shifted']['curve'],flush=True)
 out['seconds']=round(time.time()-t0,2)
 with open(os.path.join(OUT,'02_coset_tests.json'),'w') as f: json.dump(out,f,indent=1)
 print('wrote',out['seconds'])
if __name__=='__main__': main()
