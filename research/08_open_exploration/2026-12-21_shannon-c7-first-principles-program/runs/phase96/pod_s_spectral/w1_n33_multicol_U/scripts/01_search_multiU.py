"""01_search_multiU.py -- multi-column U4x21 F2 coset mixing n12+n21->n33 objective from exact n12 spectrum."""
import itertools,json,math,os,random,time,importlib.util,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs')
root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
w2=os.path.join(root,'phase95/pod_s_spectral/w2_n12_coset_spectrum/outputs/01_n12_coset_spectrum.json'); spec=json.load(open(w2)); R12=np.array([z['Rphi_coset'] for z in spec['spectrum']],dtype=float); print('R12 min',R12.min(),'argmin',R12.argmin(),'R12[0]',R12[0],flush=True)
d91=json.load(open(os.path.join(root,'phase91/pod_s_spectral/w1_factor_audit/outputs/01_factor_audit.json'))); K21=np.array(d91['n21_current_D7721']['K_rows'],dtype=np.int64)
spec=importlib.util.spec_from_file_location('n21','n21_lib.py'); n21=importlib.util.module_from_spec(spec); spec.loader.exec_module(n21)
D21,wt21=n21.buildD(K21); D21=np.asarray(D21,dtype=np.int64); U1=1/(2*math.cos(math.pi/7)); w21=np.array([U1**int(x) for x in wt21]); Z21=float(w21.sum()); p21=w21/Z21; R21base=0.9468978101681351; target_best=1.5042213188829896; print('D21',len(D21),'Z',Z21,'R21base',R21base,flush=True)
def enc4(V):
 V=np.mod(V,7).astype(np.int64); return V[:,0]+7*V[:,1]+49*V[:,2]+343*V[:,3]
def avg_U(U):
 T=(-(D21@np.asarray(U,dtype=np.int64).T))%7; return float(p21@R12[enc4(T)])
def score_U(U): return R21base+avg_U(U)
# precompute multiples table M[v,k]=R12(enc(k*v)) for rank1 search
allv=np.array(list(itertools.product(range(7),repeat=4)),dtype=np.int64); M=np.empty((len(allv),7),dtype=float)
for k in range(7): M[:,k]=R12[enc4((allv*k)%7)]
def best_v_for_dist(P):
 # P length7 probabilities of z in F7; target -k v; R same as k v over all k; weighted sum P[k]*R12(k*v)
 vals=M@P; i=int(np.argmin(vals)); return float(vals[i]),allv[i]
# benchmark
rng=np.random.default_rng(20261296); Ubase=np.zeros((4,21),dtype=np.int64); Ubase[:,10]=[0,0,0,2]; print('single best avg',avg_U(Ubase),'Rphi',score_U(Ubase),flush=True)
t=time.time(); n=1000
for _ in range(n): avg_U(Ubase)
print('avg_U per eval',(time.time()-t)/n*1e6,'us',flush=True)
# single col check best all cols via formula
best=(1e9,None)
for j in range(21):
 for tc in range(2401):
  # vector v col; compute U col; maybe use batches? simple for now skip; use precomputed column distributions to get best? already single col best known; skip expensive
  pass
# Rank1 dense-functional search: SA over a in F7^21, choose best v via P distribution
def eval_a(a):
 z=(D21@np.asarray(a,dtype=np.int64))%7; P=np.bincount(z,weights=p21,minlength=7); vv,v=best_v_for_dist(P); return float(vv),v,P
t=time.time(); va,v,P=eval_a(np.zeros(21,dtype=np.int64)); print('zero a avg',va,'v',v,'P',P,'sec',round(time.time()-t,4),flush=True)
# random sample rank1 a search
best_r1=(1e9,None,None); t0=time.time(); evals=0
# include unit vectors and random/dense
seeds=[]
for j in range(21):
 a=np.zeros(21,dtype=np.int64); a[j]=1; seeds.append(a)
for _ in range(100): seeds.append(rng.integers(0,7,size=21,dtype=np.int64))
for a in seeds:
 vv,v,P=eval_a(a); evals+=1
 if vv<best_r1[0]-1e-14: best_r1=(vv,a.copy(),v.copy()); print('R1 best',best_r1[0], 'a',a.tolist(),'v',v.tolist(),'sec',round(time.time()-t0,2),flush=True)
# SA ILS over a from best seeds (multi-restarts short)
for restart in range(8):
 if restart==0: cur=best_r1[1].copy()
 else: cur=rng.integers(0,7,size=21,dtype=np.int64)
 curv,vc,Pc=eval_a(cur); T0=.0008
 for it in range(1500):
  a2=cur.copy(); typ=rng.random()
  if typ<.7:
   i=int(rng.integers(21)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
  elif typ<.9:
   for _ in range(2): i=int(rng.integers(21)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
  else: a2=rng.integers(0,7,size=21,dtype=np.int64)
  vv,v,P=eval_a(a2); evals+=1; temp=T0*(1-it/1500)+1e-5
  if vv<best_r1[0]-1e-14: best_r1=(vv,a2.copy(),v.copy()); print('R1 SA best',best_r1[0],'a',a2.tolist(),'v',v.tolist(),'sec',round(time.time()-t0,1),flush=True)
  if vv<curv or rng.random()<math.exp(-(vv-curv)/temp): cur=a2; curv=vv
print('R1 done best avg',best_r1[0],'Rphi',R21base+best_r1[0],'evals',evals,'sec',round(time.time()-t0,2),flush=True)
out={'R12min':float(R12.min()),'R12_at0':float(R12[0]),'R12_argmin':int(R12.argmin()),'R21base':R21base,'target_best_old_n33':target_best,'lower_bound':R21base+float(R12.min()),'room':target_best-(R21base+float(R12.min())),'single_best_avg':avg_U(Ubase),'single_best_Rphi':score_U(Ubase),'rank1_best_avg':best_r1[0],'rank1_best_Rphi':R21base+best_r1[0],'rank1_best_a':best_r1[1].tolist(),'rank1_best_v':best_r1[2].tolist(),'rank1_evals':evals,'rank1_seconds':round(time.time()-t0,2)}; json.dump(out,open(os.path.join(OUT,'01_rank1_search.json'),'w'),indent=1)
