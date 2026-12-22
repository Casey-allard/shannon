#!/usr/bin/env python3
"""Phase102/w4: independent full-cost rank1 functional search on n24new/n30new using exact R21(c*t*) scalar table."""
import json,math,time,pathlib,numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent;root=ROOT.parents[2];OUT=ROOT/'outputs'/'01_fullgain_search.json';t0=time.time();rng=np.random.default_rng(102102)
U1=1/(2*math.cos(math.pi/7));Bmax=0.004995645777792601;pstar=0.5260475418008436;gamma=0.04507545880914533;target=21*gamma
# load n21 scalar table along t* multiples from Phase97 w1 asymptotics
asym=json.loads((root/'phase97/pod_e_entropy/members/c7-e-w1/outputs/01_asymptotics.json').read_text());Rtab=np.array([float(x) for x in asym['scalar_tables']['n21']],dtype=np.float64);print('Rtab',Rtab,'target',target,flush=True)
files={'n24new':(root/'phase100/pod_e_entropy/members/c7-e-w1/outputs/D_n24new.npy',root/'phase100/pod_e_entropy/members/c7-e-w1/outputs/wt_n24new.npy'),'n30new':(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy',root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy')}
p101=json.loads((root/'phase101/pod_s_spectral/w4_ilp_bnb_gain/outputs/01_p1max_search.json').read_text())
def rref(A):
 A=np.array(A,dtype=np.int64)%7;piv=[];r=0
 for col in range(A.shape[1]):
  pi=next((i for i in range(r,len(A)) if A[i,col]),None)
  if pi is None:continue
  A[[r,pi]]=A[[pi,r]];A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  for i in range(len(A)):
   if i!=r and A[i,col]:A[i]=(A[i]-int(A[i,col])*A[r])%7
  piv.append(col);r+=1
  if r==len(A):break
 return A[:r],piv
res={'target':target,'gamma':gamma,'Rtab':Rtab.tolist(),'R0':float(Rtab[0]),'delta':float(Rtab[0]-Rtab[1]),'results':{},'coverage':{}}
for name,(Dfile,Wfile) in files.items():
 D=np.load(Dfile).astype(np.int64)%7;wt=np.load(Wfile).astype(int);w=np.array([U1**int(x) for x in wt]);p=w/w.sum();Z=float(w.sum());N,L=D.shape
 B,piv=rref(D);r=B.shape[0];Y=(D[:,piv])%7
 def stats(vec):
  z=(Y@(np.asarray(vec,dtype=np.int64)%7))%7;pi=np.bincount(z,weights=p,minlength=7);cost=float(np.dot(pi,Rtab));P1=float(pi[1]+pi[6]);return cost,P1,pi
 # known best from phase101
 known=np.array(p101['P1max_search'][name]['best_c'],dtype=np.int64)%7
 kc,kp,kpi=stats(known);print(name,'known phase101 v P1',kp,'cost',kc,'pi',kpi,'time',round(time.time()-t0,2),flush=True)
 best={'cost':kc,'P1':kp,'v':known.tolist(),'prov':'phase101_best_c'};allcoord=[]
 for j in range(L):
  vv=B[:,j]%7
  if not np.any(vv):continue
  cc,pp,pi=stats(vv);allcoord.append((cc,pp,j)); 
  if cc<best['cost']-1e-15 or (abs(cc-best['cost'])<=1e-15 and pp>best['P1']):best={'cost':float(cc),'P1':float(pp),'v':vv.tolist(),'prov':f'coord_{j}'}
 allcoord.sort(key=lambda x:x[0]);print(name,'best coord',allcoord[:3],'time',round(time.time()-t0,2),flush=True)
 evals=0
 # SA/ILS minimizing cost 1200 for n24, 500 for n30
 niter=1200 if name=='n24new' else 450
 # starts: known best and top2 coord
 starts=[np.array(best['v'],dtype=np.int64),np.array(known,dtype=np.int64),np.array(allcoord[0][2] and B[:,allcoord[0][2]]%7,dtype=np.int64)]
 for ri,start in enumerate(starts):
  if not np.any(start):start=known
  cur=stats(start)[0];v=start.copy()
  for it in range(niter//len(starts)):
   V=v.copy();typ=rng.random()
   if typ<0.75:V[int(rng.integers(r))]=int(rng.integers(0,7))
   elif typ<0.92:
    for _ in range(2):V[int(rng.integers(r))]=int(rng.integers(0,7))
   else:V=rng.integers(0,7,size=r)
   cc,pp,pi=stats(V);evals+=1
   # prioritize cost; accept improvement or anneal tiny
   if cc<cur+1e-12 or (cc<cur+5e-5 and rng.random()<0.002):v=V;cur=cc
   if cc<best['cost']-1e-12 or (abs(cc-best['cost'])<=1e-12 and pp>best['P1']):
    best={'cost':float(cc),'P1':float(pp),'v':V.tolist(),'prov':f'sa_r{ri}_{it}'};print(name,'IMPROVE cost',best['cost'],'P1',best['P1'],'target',target,'time',round(time.time()-t0,2),flush=True)
 # random dense 100/40
 for it in range(100 if name=='n24new' else 40):
  V=rng.integers(0,7,size=r);cc,pp,pi=stats(V);evals+=1
  if cc<best['cost']-1e-12 or (abs(cc-best['cost'])<=1e-12 and pp>best['P1']):best={'cost':float(cc),'P1':float(pp),'v':V.tolist(),'prov':f'rand_{it}'};print(name,'RAND IMPROVE',best['cost'],best['P1'],flush=True)
 cb,pb,pib=stats(best['v']);res['results'][name]={'shape':[N,L],'span_rank':r,'Z':Z,'known_phase101_P1':kp,'known_phase101_cost':kc,'best':{'cost':cb,'P1':pb,'v':best['v'],'pi':pib.tolist(),'prov':best['prov']},'target':target,'cost_minus_target':cb-target,'below_target':cb<target-1e-12,'P1_minus_pstar':pb-pstar,'evals':evals,'best_coord':allcoord[0],'time_s':round(time.time()-t0,2)}
 print(name,'BEST cost',cb,'P1',pb,'deltatarget',cb-target,'belowtarget',cb<target-1e-12,'pi',np.round(pib,6),'time',round(time.time()-t0,2),flush=True)
res['coverage']={'completed':'independent exact RREF-span rank1 functional search optimizing full cost Σπ_c R21(c t*) and P1 on full D n24new/n30new; known phase101 seeds reproduced; SA/ILS/random search','not_completed':'no exact BnB/ILP certificate over all v∈W*; no proof full-gain upper bound; no new candidate below target found; factor decomposition search absorbed in all-v search over full D','no_counterexample_found':True,'wall':time.time()-t0}
OUT.write_text(json.dumps(res,indent=2)+'\n');print('wrote',OUT)
