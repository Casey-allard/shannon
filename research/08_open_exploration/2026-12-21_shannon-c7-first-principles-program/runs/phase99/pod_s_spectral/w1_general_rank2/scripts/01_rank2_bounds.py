"""01_rank2_bounds.py -- exact gain/penalty budget & searches over hyperplanes/rank2 maps for B=n24new,n21."""
import json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
U1=1/(2*math.cos(math.pi/7)); pstar=0.5260475418008436
R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); R0=float(R[0]); tstar=np.array([0,0,3,0,0,6,0]); tcode=sum(int(tstar[i])*7**i for i in range(7)); Rmin=float(R[tcode]); delta=R0-Rmin; Rhigh=float(np.min(R[R>R0+1e-12])); c=Rhigh-R0; Ftarget=delta*pstar; Bmax_allowed=delta*(1-pstar)/(delta+c)
# exact token delta/R0 correction use spectrum here; report both tokens later in docs
print('R0',R0,'Rmin',Rmin,'delta',delta,'Rhigh',Rhigh,'c',c,'Ftarget',Ftarget,'Bmax_allowed_A1',Bmax_allowed,flush=True)
rng=np.random.default_rng(20261299)
def load(path):
 z=np.load(os.path.join(root,path)); D=z['D'].astype(np.int64); wt=z['wt']; w=np.array([U1**int(x) for x in wt]); p=w/w.sum(); return D,p
def rref_basis(D):
 A=np.array(D,dtype=np.int64)%7; r=0
 for col in range(A.shape[1]):
  piv=next((i for i in range(r,len(A)) if A[i,col]),None)
  if piv is None: continue
  A[[r,piv]]=A[[piv,r]]; A[r]=A[r]*pow(int(A[r,col]),-1,7)%7
  for i in range(len(A)):
   if i!=r and A[i,col]: A[i]=(A[i]-int(A[i,col])*A[r])%7
  r+=1
  if r==len(A): break
 return A[:r]
def rank2_mod(a,b,basis):
 M=np.vstack([a@basis.T,b@basis.T])%7; r=0
 for col in range(M.shape[1]):
  piv=next((i for i in range(r,2) if M[i,col]),None)
  if piv is None: continue
  M[[r,piv]]=M[[piv,r]]; inv=pow(int(M[r,col]),-1,7); M[r]=M[r]*inv%7
  if r==0: M[1]=(M[1]-int(M[1,col])*M[0])%7
  r+=1
 return r
def stats_pair(D,p,a,b):
 za=(D@a)%7; zb=(D@b)%7; P=np.bincount(za*7+zb,weights=p,minlength=49).reshape(7,7)
 A=float(P[1,0]+P[6,0]); B=float(1.0-(P[0,0]+A)); F=delta*A-c*B
 return F,A,B,P
def stats_h(D,p,beta,basis):
 if not np.any((beta@basis.T)%7): return -1.0
 z=(D@beta)%7; return float(np.sum(p[z==0]))
out={}
for nm,path in [('n24new','phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'),('n21','phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz')]:
 D,p=load(path); L=D.shape[1]; basis=rref_basis(D); t0=time.time(); print('\nB',nm,'shape',D.shape,'rankV',len(basis),flush=True)
 pm=np.array([p[D[:,j]!=0].sum() for j in range(L)]); jbest=int(pm.argmax()); h_coord=1-pm[jbest]
 # max hyperplane h=Pr(beta.y=0): coordinate, weight2 exhaustive, random dense, SA
 best_h=(h_coord,'coord',None); best_pair_rank2=None; rank2_evals=0
 for i in range(L):
  for j in range(i+1,L):
   for s in range(1,7):
    beta=np.zeros(L,dtype=np.int64); beta[i]=1; beta[j]=s; h=stats_h(D,p,beta,basis)
    if h>best_h[0]+1e-15: best_h=(h,'wt2',beta.tolist())
 # random dense
 for _ in range(200):
  beta=rng.integers(0,7,size=L); h=stats_h(D,p,beta,basis)
  while h<0:
   beta=rng.integers(0,7,size=L); h=stats_h(D,p,beta,basis)
  if h>best_h[0]+1e-15: best_h=(h,'random',beta.tolist())
 # SA dense maximize h
 for restart in range(4):
  beta=rng.integers(0,7,size=L); h=stats_h(D,p,beta,basis)
  while h<0:
   beta=rng.integers(0,7,size=L); h=stats_h(D,p,beta,basis)
  for it in range(500):
   b2=beta.copy(); typ=rng.random()
   if typ<.8:
    i=int(rng.integers(L)); b2[i]=(b2[i]+int(rng.integers(1,7)))%7
   else:
    for _ in range(2): i=int(rng.integers(L)); b2[i]=(b2[i]+int(rng.integers(1,7)))%7
   h2=stats_h(D,p,b2,basis)
   if h2>h or rng.random()<math.exp((h2-h)/.01): beta=b2; h=h2
   if h>best_h[0]+1e-15: best_h=(h,'SA',b2.tolist())
 print('max hyperplane h',best_h[0],'outside',1-best_h[0],'type',best_h[1],'sec',round(time.time()-t0,2),'Bmax_allowed',Bmax_allowed,flush=True)
 # rank2 coordinate pairs exhaustive, plus random/SA maximize F
 bestF=(-1e9,None,None,None); bestA=0; bestB=1
 for i in range(L):
  for j in range(L):
   if i==j: continue
   a=np.zeros(L,dtype=np.int64); b=np.zeros(L,dtype=np.int64); a[i]=1; b[j]=1
   if rank2_mod(a,b,basis)<2: continue
   F,A,B,P=stats_pair(D,p,a,b); rank2_evals+=1
   if F>bestF[0]: bestF=(F,A,B,(a.tolist(),b.tolist()))
 print('coord pair best F',bestF[0],'A',bestF[1],'B',bestF[2],'beats?',bestF[0]>Ftarget,flush=True)
 # SA over independent pairs starting from coord pairs and random; objective F (can fall to rank1-like but enforce rank2)
 seeds=[]
 for i in range(min(L,8)):
  for j in range(min(L,8)):
   if i!=j:
    a=np.zeros(L,dtype=np.int64); b=np.zeros(L,dtype=np.int64); a[i]=1; b[j]=1; seeds.append((a,b))
 for _ in range(5):
  seeds.append((rng.integers(0,7,size=L),rng.integers(0,7,size=L)))
 for a0,b0 in seeds:
  a=a0.copy(); b=b0.copy()
  if rank2_mod(a,b,basis)<2: continue
  F,A,B,P=stats_pair(D,p,a,b); rank2_evals+=1
  if F>bestF[0]: bestF=(F,A,B,(a.tolist(),b.tolist())); print('seed rank2 best F',F,'A',A,'B',B,'beats',F>Ftarget,flush=True)
  for it in range(120):
   a2=a.copy(); b2=b.copy(); typ=rng.random()
   if typ<.4:
    i=int(rng.integers(L)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
   elif typ<.8:
    i=int(rng.integers(L)); b2[i]=(b2[i]+int(rng.integers(1,7)))%7
   else:
    i=int(rng.integers(L)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7; j=int(rng.integers(L)); b2[j]=(b2[j]+int(rng.integers(1,7)))%7
   if rank2_mod(a2,b2,basis)<2: continue
   F2,A2,B2,P2=stats_pair(D,p,a2,b2); rank2_evals+=1
   if F2>bestF[0]: bestF=(F2,A2,B2,(a2.tolist(),b2.tolist())); print('rank2 SA best F',F2,'A',A2,'B',B2,'beats',F2>Ftarget,flush=True)
   if F2>F or rng.random()<math.exp((F2-F)/max(1e-9,abs(F)*.12)): a,b,F=a2,b2,F2
 print('rank2 best F',bestF[0],'A',bestF[1],'B',bestF[2],'targetF',Ftarget,'beats?',bestF[0]>Ftarget,'evals',rank2_evals,'sec',round(time.time()-t0,2),flush=True)
 out[nm]={'shape':list(D.shape),'rank_span':len(basis),'pmax_B':float(pm[jbest]),'jbest':jbest,'single_col_Eff_B':float(R0-delta*pm[jbest]),'single_col_rate_B':float((R0-delta*pm[jbest])/21),'max_hyperplane_zero_mass':best_h[0],'max_hyperplane_outside_mass':1-best_h[0],'max_hyperplane_type':best_h[1],'Bmax_allowed_to_beat_gamma_A1':Bmax_allowed,'rank2_search':{'best_lower_F':bestF[0],'best_A':bestF[1],'best_B':bestF[2],'best_pair':bestF[3],'beats_gamma_lower_bound':bool(bestF[0]>Ftarget),'Ftarget':Ftarget,'evals':rank2_evals,'seconds':round(time.time()-t0,2)}}
 print('single Eff',out[nm]['single_col_Eff_B'],'rate',out[nm]['single_col_rate_B'],'maxhyper',best_h[0],'rank2 best F',bestF[0],flush=True)
out.update({'R0':R0,'Rmin':Rmin,'delta':delta,'Rhigh':Rhigh,'c_high_penalty':c,'pstar':pstar,'Ftarget_delta_pstar':Ftarget,'gamma':Ftarget/21 if False else (R0-delta*pstar)/21,'Bmax_allowed_A1':Bmax_allowed,'gain_penalty_ratio_c_over_delta':c/delta,'coverage':'B=n24new D22755 and B=n21 D7721; max hyperplane h: coordinate+weight2 exhaustive+200 random dense+4x500 SA; rank2 pair F: coordinate pairs exhaustive + seeds/SA ~ evals in output; rank>=3 has same A/B lower bound (image contains rank2 projection containing t*), so no rank>=3 can beat if no rank2 pair beats.'})
json.dump(out,open(os.path.join(OUT,'01_rank2_bounds.json'),'w'),indent=1); print('DONE',flush=True)
