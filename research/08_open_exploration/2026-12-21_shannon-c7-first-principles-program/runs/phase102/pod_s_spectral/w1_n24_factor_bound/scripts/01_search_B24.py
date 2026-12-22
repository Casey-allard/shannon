"""01_search_B24.py -- search P1/full cost on B=n24new D22755 and verify factor decomposition."""
import json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(os.path.dirname(HERE),'outputs'); root='/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs'
U=1/(2*math.cos(math.pi/7)); z=np.load(os.path.join(root,'phase96/pod_e_entropy/members/c7-e-w2/work/D_24new.npz')); D=z['D'].astype(np.int64); wt=z['wt'].astype(int); N,L=D.shape; w=np.array([U**int(x) for x in wt]); Z=float(w.sum()); p=w/Z; R=np.load(os.path.join(root,'phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')).ravel(); tstar=np.array([0,0,3,0,0,6,0]);
def enc(t): return sum(int(t[i])*7**i for i in range(7))
lineR=np.array([float(R[enc(((c*tstar)%7))]) for c in range(7)]); R0=lineR[0]; delta=R0-lineR[1]; pstar=.5260475418008436; Effstar=R0-delta*pstar; penalty_min=float(np.min(lineR[2:6]-R0)); Pbad_max=delta*(1-pstar)/penalty_min
print('N,L,Z',N,L,Z,'lineR',lineR,'Pbadmax',Pbad_max,flush=True)
# factor structure first3 and syndromes last21
from collections import Counter
c3=Counter(map(tuple,D[:,:3])); print('first3 patterns',c3,'weights',[(k,float(np.sum(p[np.all(D[:,:3]==k,axis=1)]))) for k in c3],flush=True)
# verify rows last21 satisfy K21 x = -U y? just report counts per y and weight sums; factor partition
for k,kk in c3.items():
 m=np.all(D[:,:3]==k,axis=1); print(' y',k,'rows',int(m.sum()),'Zsum',float(w[m].sum()),'wt range',int(wt[m].min()),int(wt[m].max()),flush=True)
# search functionals
rng=np.random.default_rng(202612102); t0=time.time()
def dist(a):
 v=(D@a)%7; P=np.bincount(v,weights=p,minlength=7); return P
def P1(a): P=dist(a); return float(P[1]+P[6])
def cost(a): P=dist(a); return float(np.dot(P,lineR))
coords=[]
for j in range(L):
 a=np.zeros(L,dtype=np.int64); a[j]=1; coords.append((P1(a),j,cost(a)))
coords.sort(reverse=True); print('coord best',coords[:6],flush=True)
bestP=(coords[0][0],None); bestC=(coords[0][2],None); count=0
for i in range(L):
 for j in range(i+1,L):
  for s in range(1,7):
   a=np.zeros(L,dtype=np.int64); a[i]=1; a[j]=s; v=P1(a); cc=cost(a); count+=1
   if v>bestP[0]: bestP=(v,(i,j,s))
   if cc<bestC[0]: bestC=(cc,(i,j,s))
print('wt2 bestP',bestP,'bestC',bestC,'count',count,flush=True)
for _ in range(200):
 a=rng.integers(0,7,size=L); v=P1(a); cc=cost(a)
 if v>bestP[0]: bestP=(v,a.tolist()); print('rand bestP',v,flush=True)
 if cc<bestC[0]: bestC=(cc,a.tolist())
for restart in range(6):
 a=rng.integers(0,7,size=L); cur=P1(a)
 for it in range(1000):
  a2=a.copy(); typ=rng.random()
  if typ<.8:
   i=int(rng.integers(L)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
  else:
   for _ in range(2): i=int(rng.integers(L)); a2[i]=(a2[i]+int(rng.integers(1,7)))%7
  v=P1(a2); cc=cost(a2)
  if v>bestP[0]-1e-15: bestP=(v,a2.tolist()); print('SA bestP',v,'a',a2.tolist(),flush=True)
  if cc<bestC[0]-1e-15: bestC=(cc,a2.tolist())
  if v>cur or rng.random()<math.exp((v-cur)/.005): a=a2; cur=v
print('FINAL',bestP,bestC,flush=True)
out={'N':N,'L':L,'Z':Z,'lineR':lineR.tolist(),'R0':R0,'delta':delta,'pstar':pstar,'Effstar':Effstar,'penalty_min':penalty_min,'Pbad_max':Pbad_max,'coord_best':coords[0],'coord_top6':coords[:6],'weight2_best_P1':list(bestP),'weight2_best_cost':list(bestC),'weight2_count':count,'random_dense':200,'SA_evals':6000,'first3_patterns':{str(k):{'rows':int(np.all(D[:,:3]==k,axis=1).sum()),'Zsum':float(w[np.all(D[:,:3]==k,axis=1)].sum())} for k in c3},'seconds':round(time.time()-t0,2)}
json.dump(out,open(os.path.join(OUT,'01_search_B24.json'),'w'),indent=1); print('DONE',flush=True)
