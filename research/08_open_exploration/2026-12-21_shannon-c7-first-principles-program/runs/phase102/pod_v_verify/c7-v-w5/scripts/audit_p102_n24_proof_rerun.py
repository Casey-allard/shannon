"""02_forced_rank1_enum.py -- rigorous enumeration of all rank1 functionals on B=n24new with bad-symbol mass<=Pbad_max (necessary to improve full gain)."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase102/pod_v_verify/c7-v-w5/outputs'; root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
U=1/(2*math.cos(math.pi/7)); z=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz')); D=z['D'].astype(np.int64)%7; wt=z['wt'].astype(int); N,L=D.shape; w=np.array([U**int(x) for x in wt]); Z0=float(w.sum()); p=w/Z0; Z=Z0
R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); R0=float(R[0]); tstar=np.array([0,0,3,0,0,6,0]);
def enc(t): return sum(int(t[i])*7**i for i in range(7))
lineR=np.array([float(R[enc(((c*tstar)%7))]) for c in range(7)]); delta=R0-lineR[1]; pstar=.5260475418008436; Effstar=R0-delta*pstar; penalty_min=float(np.min(lineR[2:6]-R0)); Pbad_max=delta*(1-pstar)/penalty_min
print('R0',R0,'delta',delta,'Effstar',Effstar,'penalty_min',penalty_min,'Pbad_max',Pbad_max,'Z',Z0,flush=True)
def rref(A):
 A=np.array(A,dtype=np.int64)%7; piv=[]; r=0
 for col in range(A.shape[1]):
  pi=next((i for i in range(r,len(A)) if A[i,col]),None)
  if pi is None: continue
  A[[r,pi]]=A[[pi,r]]; A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  for i in range(len(A)):
   if i!=r and A[i,col]: A[i]=(A[i]-int(A[i,col])*A[r])%7
  piv.append(col); r+=1
  if r==len(A): break
 return A[:r],piv
# basis low weight
order=np.argsort(wt,kind='stable'); chosen=[]; chosen_idx=[]; cur=np.zeros((0,L),dtype=np.int64); rank_cur=0
for i in order:
 if rank_cur==14: break
 y=D[i]; rr,_=rref(np.vstack([cur,y]) if rank_cur else y[None,:]); r=len(rr)
 if r>rank_cur: cur=rr; rank_cur=r; chosen.append(y.copy()); chosen_idx.append(int(i))
B=np.array(chosen,dtype=np.int64); Rb,pivB=rref(B); M=np.hstack([B%7,np.eye(len(B),dtype=np.int64)]); Mr,_=rref(M); T=Mr[:,L:]%7; assert np.all((T@B)%7==Rb%7); coords=(D[:,pivB]%7)@T%7; assert np.all((coords@B-D)%7==0)
print('basis idx',chosen_idx,'weights',[int(wt[i]) for i in chosen_idx],flush=True)
# verify grouping: first8 wt<=5, next4 wt6, last2 wt7
assert all(wt[i]<=5 for i in chosen_idx[:8]) and all(wt[i]==6 for i in chosen_idx[8:12]) and all(wt[i]==7 for i in chosen_idx[12:])
m6=float(U**6/Z); m7=float(U**7/Z); print('m6',m6,'m7',m7,'max bad6',int(math.floor(Pbad_max/m6)),'max bad7',int(math.floor(Pbad_max/m7)),flush=True)
mask5=wt<=5; mask6=wt==6; mask7=wt==7; maskrest=wt>=8; C5=coords[mask5]; C6=coords[mask6]; C7=coords[mask7]; p7=p[mask7]; C6base=C6[:,:8]; C6mid=C6[:,8:12]; C7base=C7[:,:12]; C7last=C7[:,12:]; Crest=coords[maskrest]; prest=p[maskrest]; wtrest=wt[maskrest]
t0=time.time(); vals8=np.array(list(itertools.product([0,1,6],repeat=8)),dtype=np.int64); print('val8',len(vals8),flush=True)
# check allowed wt<=5
Z5=(C5[:,:8]@vals8.T)%7; ok5=np.all((Z5==0)|(Z5==1)|(Z5==6),axis=0); surv8=vals8[ok5]; print('surv8',len(surv8),'sec',round(time.time()-t0,2),flush=True)
# patterns for 4 wt6 basis values with at most1 bad (bad values 2,3,4,5)
pats=[]
for vals in itertools.product(range(7),repeat=4):
 bad=sum(1 for x in vals if x in (2,3,4,5));
 if bad<=1: pats.append(vals)
pats=np.array(pats,dtype=np.int64); print('pat4',len(pats),flush=True)
surv12=[]; bad6s=[]; t0=time.time()
for idx,v8 in enumerate(surv8):
 base=(C6base@v8)%7; Z=(base[:,None]+C6mid@pats.T)%7; bad6=np.count_nonzero((Z>=2)&(Z<=5),axis=0); good=np.nonzero(bad6*m6<=Pbad_max+1e-15)[0]
 for gi in good: surv12.append(np.concatenate([v8,pats[gi]])); bad6s.append(int(bad6[gi]))
 if idx%1000==0: print('v8',idx,'surv12 so far',len(surv12),'sec',round(time.time()-t0,1),flush=True)
print('surv12',len(surv12),'sec',round(time.time()-t0,2),flush=True)
bestP1=(0,None); bestCost=(1e9,None); tested=0; passed7=0; qualified=0
lastpairs=[(a,b) for a in range(7) for b in range(7)]
for i,v12 in enumerate(surv12):
 base7=(C7base@v12)%7; b6=bad6s[i]; Z7=(base7[:,None]+C7last@np.array(lastpairs,dtype=np.int64).T)%7; bad7=np.count_nonzero((Z7>=2)&(Z7<=5),axis=0); totalbad=b6*m6+bad7*m7; good=np.nonzero(totalbad<=Pbad_max+1e-15)[0]
 for gi in good:
  v=np.concatenate([v12,lastpairs[gi]]); zrest=(Crest@v)%7; badrest=float(np.sum(prest[(zrest>=2)&(zrest<=5)])); tested+=1; passed7+=1
  # full distribution for exact total/ P1
  zfull=(coords@v)%7; P=np.bincount(zfull,weights=p,minlength=7); bad=float(P[2:6].sum()); P1=float(P[1]+P[6])
  if bad<=Pbad_max+1e-15:
   qualified+=1; cost=float(np.dot(P,lineR))
   if P1>bestP1[0]: bestP1=(P1,v.tolist(),bad,cost)
   if cost<bestCost[0]: bestCost=(cost,v.tolist(),bad,P1)
 if (i+1)%2000==0: print('surv12 progress',i+1,'/',len(surv12),'tested',tested,'qualified',qualified,'sec',round(time.time()-t0,1),flush=True)
print('DONE surv8',len(surv8),'surv12',len(surv12),'tested after wt7 prune',tested,'qualified',qualified,'bestP1',bestP1,'bestCost',bestCost,'sec',round(time.time()-t0,2),flush=True)
out={'N':N,'L':L,'Z':Z0,'lineR':lineR.tolist(),'R0':R0,'delta':delta,'pstar':pstar,'Effstar':Effstar,'penalty_min':penalty_min,'Pbad_max':Pbad_max,'basis_idx':chosen_idx,'basis_weights':[int(wt[i]) for i in chosen_idx],'vals8_total':int(len(vals8)),'surv8':int(len(surv8)),'pat4_count':int(len(pats)),'surv12':int(len(surv12)),'extensions_tested_after_wt7_prune':int(tested),'qualified_bad_le_max':int(qualified),'best_P1_among_qualified':list(bestP1),'best_cost_among_qualified':list(bestCost),'rigorous_no_rank1_full_gain_improvement':bool(bestCost[0]>Effstar+1e-15),'seconds':round(time.time()-t0,2),'coverage_note':'all functionals with bad mass<=Pbad_max must map wt<=5 rows to {0,±1}; basis first8 wt<=5 values enumerated6561; all 4 wt6 basis values with at most1 bad (bad6 budget) 513 patterns; tested all; wt7 prune; every functional with bad<=Pbad_max included.'}
json.dump(out,open(os.path.join(OUT,'independent_p102_n24_forced_enum.json'),'w'),indent=1); print('SAVED',flush=True)
