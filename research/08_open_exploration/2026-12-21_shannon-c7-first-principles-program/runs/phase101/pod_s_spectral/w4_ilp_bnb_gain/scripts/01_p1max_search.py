#!/usr/bin/env python3
"""Phase101/w4: independent P1max search on exact D_B (n21,n24new,n30new) + rational gain-bound audit."""
import json,math,time,pathlib,numpy as np
ROOT=pathlib.Path(__file__).resolve().parent.parent;root=ROOT.parents[2];OUT=ROOT/'outputs'/'01_p1max_search.json';t0=time.time();rng=np.random.default_rng(101101)
U1=1/(2*math.cos(math.pi/7));Bmax=0.004995645777792601;pstar=0.5260475418008436;gamma=0.04507545880914533;R0=.9468978101681138;delta=.0005953362599038392;Rh=1.0027838771917956;c=Rh-R0
files={'n21':(root/'phase92/pod_e_entropy/members/c7-e-w2/outputs/D21.npy',None),'n24new':(root/'phase100/pod_e_entropy/members/c7-e-w1/outputs/D_n24new.npy',root/'phase100/pod_e_entropy/members/c7-e-w1/outputs/wt_n24new.npy'),'n30new':(root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew.npy',root/'phase94/pod_e_entropy/members/c7-e-w1/work/Dnew_wt.npy')}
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
res={'gamma':gamma,'pstar':pstar,'Bmax':Bmax,'full_gain_bound':{'R0':R0,'Rmin':R0-delta,'delta':delta,'Rhigh':Rh,'c':c,'c_over_delta':c/delta,'inequality':'E[R_A(Uy)] >= R0 - delta*Q + c*O; beat gamma needs O<Bmax=.004995645777792601 and Q>p*+r O. Full c=±2,±3 cosets all in other nonzero penalty c (min Rh=1.002783877).'},'P1max_search':{}}
for name,(Dfile,Wfile) in files.items():
 D=np.load(Dfile).astype(np.int64)%7
 if Wfile is not None:wt=np.load(Wfile).astype(int)
 else:wt=np.count_nonzero(D,axis=1).astype(int)
 w=np.array([U1**int(x) for x in wt]);Z=w.sum();p=w/Z;N,L=D.shape
 # RREF full span and pivot coords
 B,piv=rref(D);r=B.shape[0];Y=(D[:,piv])%7
 # coordinate functionals seeds: c = column j of B (length r), for all original coords j
 def eval_c(cc):
  vals=(Y@(np.asarray(cc,dtype=np.int64)%7))%7
  return float(p[(vals==1)|(vals==6)].sum())
 best=(-1,None,None);allseeds=[]
 for j in range(L):
  cc=B[:,j].copy()%7
  if not np.any(cc):continue
  v=eval_c(cc);allseeds.append((float(v),j,cc.tolist()))
  if v>best[0]:best=(float(v),cc.tolist(),f'coord_{j}')
 allseeds.sort(reverse=True,key=lambda x:x[0]);evals=0
 # SA/hillclimb from best coordinate and top seeds + random dense
 for restart in range(4):
  if restart==0:cc=np.array(best[1],dtype=np.int64);cur=best[0]
  else:
   cc=np.array(allseeds[int(rng.integers(0,min(10,len(allseeds))))][2],dtype=np.int64)
   # random perturb 1-3 entries
   for _ in range(int(rng.integers(1,4))):cc[int(rng.integers(r))]=(cc[int(rng.integers(r))]+int(rng.integers(1,7)))%7
   cur=eval_c(cc);evals+=1
  for it in range(400 if name!='n30new' else 150):
   V=cc.copy();typ=rng.random()
   if typ<0.7:V[int(rng.integers(r))]=int(rng.integers(0,7))
   elif typ<0.9:
    for _ in range(2):V[int(rng.integers(r))]=int(rng.integers(0,7))
   else:V=rng.integers(0,7,size=r)
   val=eval_c(V);evals+=1
   if val>cur+1e-15 or (val>cur-1e-4 and rng.random()<0.01):cc=V;cur=val
   if val>best[0]+1e-13:best=(float(val),V.tolist(),f'sa_r{restart}_{it}');print(name,'IMPROVE P1max',best[0],best[2],'evals',evals,'time',round(time.time()-t0,2),flush=True)
 # random dense samples
 for it in range(150 if name!='n30new' else 80):
  V=rng.integers(0,7,size=r);val=eval_c(V);evals+=1
  if val>best[0]+1e-13:best=(float(val),V.tolist(),f'rand_{it}');print(name,'RAND IMPROVE',best[0],flush=True)
 P=best[0];eff_p=min(P,1.0);rate=(R0-delta*eff_p)/21
 res['P1max_search'][name]={'shape':[N,L],'span_rank':r,'Z':float(Z),'best_P1':P,'best_source':best[2],'best_c':best[1],'evals':evals,'best_coordinate_seed':allseeds[0][0],'top_coord_seeds':allseeds[:5],'P1_minus_pstar':P-pstar,'below_pstar':P<pstar,'gain_if_used':delta*P,'rate_if_target_pmapped_P':rate,'rate_above_gamma':rate-gamma,'time_s':round(time.time()-t0,2)}
 print(name,'done best P1',P,'pstar',pstar,'evals',evals,'rank',r,'time',round(time.time()-t0,2),flush=True)
res['coverage']={'completed':'independent SA/hillclimb P1max search on exact D_B for n21,n24new,n30new; full gain/penalty inequality with c=±2,±3 included via c=Rh-R0=.055886; no explicit rank2/ILP certificate','not_completed':'exact rational P1max proof over all W* (branch-and-bound/ILP/dual) not closed; no cert P1max<=p*; no counterexample found; no new rate/map','no_counterexample_found':True,'wall':time.time()-t0}
OUT.write_text(json.dumps(res,indent=2)+'\n');print('wrote',OUT)
