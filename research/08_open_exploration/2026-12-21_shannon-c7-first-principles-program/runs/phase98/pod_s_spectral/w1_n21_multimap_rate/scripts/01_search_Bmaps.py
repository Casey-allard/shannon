"""Search linear maps from exact B=n24new (n45 source, D=22755) into n21 cosets; evaluate Eff/rate vs single-col fixed-point target."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); D=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'))['D']; wt=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz'))['wt']
U1=1/(2*math.cos(math.pi/7)); L=len(D); w=np.array([U1**int(x) for x in wt]); Z=float(w.sum()); p=w/Z; Bn=D.shape[1]; print('B',D.shape,'Z',Z,'R0',R[0],'Rmin',R.min(),'argmin',R.argmin(),flush=True)
def enc(V):
 V=np.mod(V,7).astype(np.int64); c=np.zeros(V.shape[:-1],dtype=np.int64)
 for i in range(7): c+=V[...,i]*(7**i)
 return c
tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64); tcode=int(enc(tstar[None,:])[0]); R0=float(R[0]); Rmin=float(R[tcode]); delta=R0-Rmin; Rhigh=float(np.min(R[(R>R0+1e-12)]))
print('tcode',tcode,'Rmin',Rmin,'delta',delta,'Rhigh',Rhigh,flush=True)
# coordinate single-column exact
pm=[]; effs=[]
for j in range(Bn):
 y=D[:,j]; p0=float(p[y==0].sum()); pn=float(p[y!=0].sum()); pm.append(pn); eff=p0*R0+pn*Rmin; effs.append(eff)
bj=int(np.argmax(pm)); print('single col best j',bj,'pmax',pm[bj],'Eff',effs[bj],'rate/21',effs[bj]/21,'R0-delta*pmax',R0-delta*pm[bj],flush=True)
pstar=0.5260475418008436; single_star=R0-delta*pstar; print('fixed point single Eff*',single_star,'rate*',single_star/21,'ideal rate',Rmin/21,'target',0.04507545880914533,flush=True)
# line cosets R(c*t*)
lineR=[float(R[int(enc(((c*tstar)%7)[None,:])[0])]) for c in range(7)]; print('lineR',lineR,flush=True)
def eff_dist(P,c):
 # U=v a^T with v=c*t*, target=-c*(a.y)t*; over z in F7, k=-c*z mod7
 return float(sum(P[z]*lineR[(-c*z)%7] for z in range(7)))
# rank1 dense functional SA over a in F7^24; evaluate exact line best c
Dm=D.astype(np.int64); rng=np.random.default_rng(20261298); t0=time.time(); best=(1e9,None,None,None); ev=0
seeds=[]
for j in range(Bn):
 a=np.zeros(Bn,dtype=np.int64); a[j]=1; seeds.append(a)
for _ in range(100): seeds.append(rng.integers(0,7,size=Bn,dtype=np.int64))
for a in seeds:
 z=(Dm@a)%7; P=np.bincount(z,weights=p,minlength=7); val,c=min((eff_dist(P,c),c) for c in range(1,7)); ev+=1
 if val<best[0]-1e-15: best=(val,a.copy(),c,P.copy())
print('rank1 seeds best',best[0],best[2],best[1].tolist(),'sec',round(time.time()-t0,2),flush=True)
for restart in range(6):
 cur=best[1].copy() if restart==0 else rng.integers(0,7,size=Bn,dtype=np.int64); z=(Dm@cur)%7; P=np.bincount(z,weights=p,minlength=7); curv,c=min((eff_dist(P,c),c) for c in range(1,7))
 for it in range(1200):
  a2=cur.copy(); typ=rng.random()
  if typ<.7:
   i=int(rng.integers(Bn)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
  elif typ<.9:
   for _ in range(2): i=int(rng.integers(Bn)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
  else: a2=rng.integers(0,7,size=Bn,dtype=np.int64)
  z=(Dm@a2)%7; P=np.bincount(z,weights=p,minlength=7); v,cc=min((eff_dist(P,c),c) for c in range(1,7)); ev+=1
  if v<best[0]-1e-15: best=(v,a2.copy(),cc,P.copy()); print('rank1 SA best',best[0],best[2],'sec',round(time.time()-t0,1),flush=True)
  temp=.0005*(1-it/1200)+2e-6
  if v<curv or rng.random()<math.exp(-(v-curv)/temp): cur=a2; curv=v; c=cc
print('rank1 done best',best[0],'rate/21',best[0]/21,'a',best[1].tolist(),'c',best[2],'P',best[3].tolist(),'evals',ev,'sec',round(time.time()-t0,2),flush=True)
# rank1 pair functionals a=e_j+s e_k exhaustively
bestpair=(1e9,None,None,None,None); cnt=0
for j in range(Bn):
 for k in range(j+1,Bn):
  yj=Dm[:,j]; yk=Dm[:,k]
  for s in range(1,7):
   z=(yj+s*yk)%7; P=np.bincount(z,weights=p,minlength=7); val,c=min((eff_dist(P,c),c) for c in range(1,7)); cnt+=1
   if val<bestpair[0]-1e-15: bestpair=(val,j,k,s,c); print('pair best',bestpair[0],'j,k,s,c',j,k,s,c,flush=True)
print('pair search done best',bestpair,'count',cnt,flush=True)
# lower bound accounting: Eff >= R0 - a*delta + b*(Rhigh-R0), a+b<=1; single Eff_single=R0-pmaxB*delta; improvement needs a-pmaxB > b*(Rhigh-R0)/delta
ratio=(Rhigh-R0)/delta
print('penalty ratio (Rhigh-R0)/delta',ratio,'max allowed bad mass for a=1 beat single ~',(1-pm[bj])/ratio,flush=True)
out={'B':'n24new D22755 (source B for n45)','D':int(L),'Z':Z,'R0':R0,'Rmin':Rmin,'tcode':tcode,'tstar':tstar.tolist(),'delta':delta,'Rhigh':Rhigh,'lineR':lineR,'single_col_best':{'j':bj,'pmax_B':pm[bj],'Eff':effs[bj],'rate21':effs[bj]/21},'pmax_all':pm,'single_star':single_star,'single_star_rate':single_star/21,'ideal_Rmin':Rmin,'ideal_rate':Rmin/21,'target_rate':0.04507545880914533,'rank1_best':{'Eff':best[0],'rate21':best[0]/21,'a':best[1].tolist(),'c':int(best[2]),'P':best[3].tolist(),'evals':ev,'sec':round(time.time()-t0,2)},'pair_rank1_best':{'Eff':bestpair[0],'rate21':bestpair[0]/21,'j':bestpair[1],'k':bestpair[2],'s':bestpair[3],'c':bestpair[4]},'penalty_ratio':ratio,'max_allowed_bad_mass_if_a1':(1-pm[bj])/ratio,'coverage':'single cols24 exhaustive; dense rank1 SA seed+7200 proposals; rank1 pair functionals 1656 exhaustive; general rank>=2 not beaten; analytic penalty bound'}
json.dump(out,open(os.path.join(OUT,'01_Bmaps.json'),'w'),indent=1); print('DONE',flush=True)
