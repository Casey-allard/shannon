#!/usr/bin/env python3
"""Phase99 w3: rank2/multi-coset U search on explicit B n21/n30new + n63 outer-A audit."""
import itertools,json,os,sys,time
import numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'runs/phase96/pod_e_entropy/members/c7-e-w1/scripts'));import lib96 as L
U1=L.U;tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64);pows=np.array([7**i for i in range(7)],dtype=np.int64)
R21=np.load(os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work/R21_spec.npy'))
def code(t):return int((np.asarray(t,dtype=np.int64)%7)@pows)
tab=np.array([R21[code((c*tstar)%7)] for c in range(7)]);R0=float(tab[0]);Rmin=float(R21.min());delta=R0-Rmin;target=.04507545880914533
DIG=np.array([0,1,6],dtype=np.int64);rng=np.random.default_rng(991)
# explicit B sets
B21=L.build_B('n21');W=os.path.join(ROOT,'runs/phase94/pod_e_entropy/members/c7-e-w1/work');Bsets=[('n21',B21['D'],B21['wt']),('n30new',np.load(os.path.join(W,'Dnew.npy')),np.load(os.path.join(W,'Dnew_wt.npy')))]
vlist=[]
for k in range(7):
 v=np.zeros(7,dtype=np.int64);v[k]=1;vlist.append(v)
for _ in range(5):vlist.append(rng.integers(0,7,size=7))
def catw(D,p,i,j):
 vals=[]
 for di in (0,1,6):
  for dj in (0,1,6):
   vi=0 if di==0 else (1 if di==1 else -1);vj=0 if dj==0 else (1 if dj==1 else -1)
   vals.append(float(p[(D[:,i]==vi)&(D[:,j]==vj)].sum()))
 return np.array(vals).reshape(3,3)
def costcol(c1,c2,W):
 return sum(W[a,b]*tab[(c1*DIG[a]+c2*DIG[b])%7] for a in range(3) for b in range(3))
def costgen(u1,u2,W):
 return sum(W[a,b]*R21[code((-(DIG[a]*u1+DIG[b]*u2))%7)] for a in range(3) for b in range(3))
out={'target':target,'R21min':Rmin,'R21_0':R0,'delta':delta,'coverage':'explicit B n21/n30new; n24new not separately rebuilt here; n63 structured cited w2 Phase99 verified output','B_results':[]}
for name,D,wt in Bsets:
 w=U1**wt.astype(float);w/=w.sum();pnz=np.array([w[D[:,j]!=0].sum() for j in range(D.shape[1])]);bestj=int(np.argmax(pnz));single=float(R0-delta*pnz[bestj])
 pairs=[(i,j) for i in range(D.shape[1]) for j in range(i+1,D.shape[1])] if name=='n21' else []
 if name=='n30new':
  for _ in range(80):
   i,j=int(rng.integers(D.shape[1])),int(rng.integers(D.shape[1]));
   if i!=j:pairs.append((min(i,j),max(i,j)))
 pairs=list(dict.fromkeys(pairs));bestcol=(1e9,None);bestgen=(1e9,None);t0=time.time()
 for i,j in pairs:
  Wc=catw(D,w,i,j)
  for c1 in range(1,7):
   for c2 in range(1,7):
    s=costcol(c1,c2,Wc)
    if s<bestcol[0]:bestcol=(s,(i,j,c1,c2))
  for c1 in (1,2,3,6):
   u1=c1*tstar%7
   for vi,v in enumerate(vlist):
    if any((v==c*tstar%7).all() for c in range(7)):continue
    s=costgen(u1,v,Wc)
    if s<bestgen[0]:bestgen=(s,(i,j,c1,vi))
 r={'B':name,'D':int(len(D)),'pmax':float(pnz.max()),'single_best_cost':single,'single_best_rate':single/21,'single_best_j':bestj,'pairs_checked':len(pairs),'rank2_collinear_best_cost':bestcol[0],'rank2_collinear_rate':bestcol[0]/21,'rank2_collinear_params':bestcol[1],'rank2_noncollinear_best_cost':bestgen[0],'rank2_noncollinear_rate':bestgen[0]/21,'rank2_noncollinear_params':bestgen[1],'below_target':bool(min(bestcol[0],bestgen[0],single)/21<target),'seconds':round(time.time()-t0,2)};out['B_results'].append(r);print(r,flush=True)
# n63 audit: our corrected ideal outer-A42/B21 bound + w2 Phase99 exact structured results
R21_0_exact=.9468978101682337;R42min=1.8929044891785722;R42_0=1.89349982543634;tgt63=target*63;cur63=2.8400864301790016
out['n63']={'target_R63':tgt63,'current63':cur63,'our_outer_A42_B21_corrected_ideal_lb':R21_0_exact+R42min,'our_corrected_lb_minus_target':R21_0_exact+R42min-tgt63,'outer_A42_B21_pure_kernel_lb_cannot_beat':bool(R21_0_exact+R42min>=tgt63),'note':'pure kernel B=n21 has base R21(0), so outer A42 bound is R21(0)+minR42=2.8398022993 >target2.839753905; corrected vs Phase98 minR42+minR21 double-optimistic. w2 Phase99 structured current nested coset min2.8394910939225, effective rate at p*=.04507576595247>gamma, reqp=.5585502307; blockdiag min achievable2.83920696308904, effective rate .04507573468658>gamma, reqp=.5406445685. No rate lower.','w2_phase99':{'current_nested_structured_min':2.8394910939225193,'current_nested_eff_rate_at_pstar':.04507576595247,'current_nested_req_p':.5585502307,'blockdiag_min_achievable':2.8392069630890404,'blockdiag_eff_rate_at_pstar':.04507573468658,'blockdiag_req_p':.5406445685,'r2':.5260475418008436,'formula_minus_gamma_current':.04507576595247-target,'formula_minus_gamma_blockdiag':.04507573468658-target}}
print('n63',out['n63'],flush=True);json.dump(out,open(os.path.join(OUT,'01_rank2_n63.json'),'w'),indent=1);print('saved',flush=True)
