import json,math,os,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); z=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz')); D=z['D']; wt=z['wt']; U1=1/(2*math.cos(math.pi/7)); w=np.array([U1**int(x) for x in wt]); p=w/w.sum(); Dm=D.astype(np.int64); rng=np.random.default_rng(20261298)
R0=float(R[0]); tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64); tcode=sum(int(tstar[i])*7**i for i in range(7)); Rmin=float(R[tcode]); delta=R0-Rmin; high=(R>R0+1e-12); Rhighmin=float(R[high].min()); ratio=(Rhighmin-R0)/delta; pstar=0.5260475418008436
def enc(V):
 c=np.zeros(V.shape[:-1],dtype=np.int64); V=V%7
 for i in range(7): c+=V[...,i]*7**i
 return c
def evalU(U):
 t=(-(Dm@(U%7).T))%7; codes=enc(t); vals=R[codes]; return float(p@vals),float(p[np.isin(codes,[0,tcode,int(enc(((-tstar)%7)[None,:])[0])])].sum()),float(p[(vals>=Rhighmin-1e-15)].sum()),codes
res=[]; t0=__import__('time').time()
for rank in [1,2,3,4,7]:
 best=(1e9,None,None,None)
 for _ in range(40):
  U=rng.integers(0,7,size=(7,24));
  if rank==1:
   a=rng.integers(0,7,size=24); v=rng.integers(0,7,size=7); U=np.outer(v,a)
  elif rank==2:
   a=rng.integers(0,7,size=(2,24)); v=rng.integers(0,7,size=(7,2)); U=v@a
  elif rank==3:
   a=rng.integers(0,7,size=(3,24)); v=rng.integers(0,7,size=(7,3)); U=v@a
  elif rank==4:
   a=rng.integers(0,7,size=(4,24)); v=rng.integers(0,7,size=(7,4)); U=v@a
  eff,a_mass,b_mass,codes=evalU(U)
  if eff<best[0]: best=(eff,a_mass,b_mass)
 res.append({'rank':rank,'samples':40,'best_Eff':best[0],'best_bad_mass':best[2],'best_pm_mass':best[1]})
 print('rank',rank,'best sample',best,'sec',round(__import__('time').time()-t0,2),flush=True)
out={'R0':R0,'Rmin':Rmin,'delta':delta,'Rhigh_min':Rhighmin,'ratio_high_penalty_over_delta':ratio,'pstar':pstar,'allowed_bad_mass_to_beat_single_at_pstar':(1-pstar)/ratio,'random_rank_samples':res,'ideal_lower_bound_Rmin':Rmin,'ideal_rate_correct':Rmin/21,'single_fixed_rate':(R0-delta*pstar)/21,'task_target_rate':0.04507545880914533}
json.dump(out,open(os.path.join(OUT,'02_bounds_samples.json'),'w'),indent=1); print('DONE correct ideal rate',Rmin/21,'single', (R0-delta*pstar)/21,flush=True)
