"""01_search_P1.py -- exploratory exact searches for P1max(B=n21) and full rank1 gain."""
import json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
U=1/(2*math.cos(math.pi/7)); z=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_21.npz')); D=z['D'].astype(np.int64)%7; wt=z['wt'].astype(int); N,L=D.shape; w=np.array([U**int(x) for x in wt]); Z=float(w.sum()); p=w/Z; R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); tstar=np.array([0,0,3,0,0,6,0]);
def enc(t): return sum(int(t[i])*7**i for i in range(7))
lineR=[float(R[enc(((c*tstar)%7))]) for c in range(7)]; R0=lineR[0]; Rmin=lineR[1]; delta=R0-Rmin; pstar=.5260475418008436; gamma=(R0-delta*pstar)/21; c_pen=1.0027838771917956-R0
print('N,L',N,L,'Z',Z,'lineR',lineR,'delta',delta,'gamma',gamma,flush=True)
rng=np.random.default_rng(202612101); t0=time.time()
def dist(a):
 z=(D@a)%7; P=np.bincount(z,weights=p,minlength=7); return P
def P1(a): P=dist(a); return float(P[1]+P[6])
def cost(a): P=dist(a); return float(np.dot(P,np.array(lineR)))
coords=[]
for j in range(L):
 a=np.zeros(L,dtype=np.int64); a[j]=1; coords.append((P1(a),j,cost(a)))
coords.sort(reverse=True); print('coord best',coords[:5],'coord worst',coords[-3:],flush=True)
# weight2 exhaustive best P1 and best cost
bestP=(0,None); bestC=(1e9,None); count=0
for i in range(L):
 for j in range(i+1,L):
  for s in range(1,7):
   a=np.zeros(L,dtype=np.int64); a[i]=1; a[j]=s; v=P1(a); cc=cost(a); count+=1
   if v>bestP[0]: bestP=(v,(i,j,s))
   if cc<bestC[0]: bestC=(cc,(i,j,s))
print('wt2 best P1',bestP,'best cost',bestC,'count',count,flush=True)
# random dense and SA maximizing P1
best=(coords[0][0],None); bestc=(coords[0][2],None)
for _ in range(300):
 a=rng.integers(0,7,size=L); v=P1(a); cc=cost(a)
 if v>best[0]: best=(v,a.tolist())
 if cc<bestc[0]: bestc=(cc,a.tolist())
for restart in range(6):
 a=rng.integers(0,7,size=L); cur=P1(a); curc=cost(a)
 for it in range(1200):
  a2=a.copy(); typ=rng.random()
  if typ<.8:
   i=int(rng.integers(L)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
  else:
   for _ in range(2): i=int(rng.integers(L)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
  v=P1(a2); cc=cost(a2)
  if v>best[0]-1e-15: best=(v,a2.tolist()); print('P1 best',v,'a',a2.tolist(),'sec',round(time.time()-t0,1),flush=True)
  if cc<bestc[0]-1e-15: bestc=(cc,a2.tolist())
  if v>cur or rng.random()<math.exp((v-cur)/.005): a=a2; cur=v
print('FINAL bestP1',best,'coordsbest',coords[0],'bestCost',bestc,'bestcoordcost',min(coords,key=lambda x:x[2]),'sec',round(time.time()-t0,2),flush=True)
out={'N':N,'L':L,'Z':Z,'lineR':lineR,'R0':R0,'Rmin':Rmin,'delta':delta,'pstar':pstar,'gamma':gamma,'coord_best_P1':coords[0],'weight2_best_P1':list(bestP),'bestCost_found':list(bestc),'best_P1_found':list(best),'weight2_count':count,'coverage':'coords21 exhaustive, weight2 1260 exhaustive, random dense300 +6x1200 SA maxP1; cost sampled same'}
json.dump(out,open(os.path.join(OUT,'01_search_P1.json'),'w'),indent=1); print('DONE',flush=True)
