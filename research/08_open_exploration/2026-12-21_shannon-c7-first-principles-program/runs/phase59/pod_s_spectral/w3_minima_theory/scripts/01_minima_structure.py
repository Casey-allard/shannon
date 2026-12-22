#!/usr/bin/env python3
"""Phase 59: n21 n9phi^2 shear structural counts, D distribution, symmetry orbits, selected metric probes."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U)
K1=np.array([[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]],dtype=np.int64)
D9=np.array(list(itertools.product((0,1,6),repeat=9)),dtype=np.int16);a9=np.sum(D9!=0,axis=1);w9=U**a9.astype(float)
groups={}
for idx,d in enumerate(D9):groups.setdefault(tuple(int(x) for x in ((K1@d)%7)),[]).append(idx)
cnt={f:len(ids) for f,ids in groups.items()};print('c distribution', {v:list(cnt.values()).count(v) for v in sorted(set(cnt.values()))})
# product counts over all pairs
from collections import Counter
prod=Counter();Ddist=Counter();examples={}
for sa,ca in cnt.items():
 for sb,cb in cnt.items():
  pr=ca*cb;prod[pr]+=1;D=1681+2*pr;Ddist[D]+=1
  if D not in examples:examples[D]={'s':[list(sa),list(sb)],'cA':ca,'cB':cb}
print('minD',min(Ddist),'maxD',max(Ddist),'D5043count',Ddist.get(5043),'cprod0?',None);print('D distribution',dict(sorted(Ddist.items())))
# orbits under Z2xZ2 sign flips A/B: Burnside
N=343*343;orbits=(N+343+343+1)//4
print('N',N,'orbits Z2xZ2',orbits,'orbits global sign',(N+1)//2)
# metric probe function build D21(s) and evaluate
def phi(C):
 C=max(1/7,min(1,C));best=1e9
 for m in range(1,8):
  if abs(C-1/m)<1e-12:best=min(best,math.log(m))
  if m==1:continue
  for k in range(1,m):
   var=C/m-1/(m*m)
   if var<-1e-14:continue
   d=math.sqrt(max(0,var)/(k/m*(1-k/m)));bb=1/m+(1-k/m)*d;aa=1/m-(k/m)*d
   if aa<-1e-12 or bb<-1e-12:continue
   aa=max(0,aa);bb=max(0,bb);H=0
   if bb>0:H-=k*bb*math.log(bb)
   if aa>0:H-=(m-k)*aa*math.log(aa)
   if H<best:best=H
 return best
def build(sA,sB):
 gA0=groups.get(tuple(sA),[]);gB0=groups.get(tuple(sB),[])
 nmA=tuple((-x)%7 for x in sA);nmB=tuple((-x)%7 for x in sB)
 rows=[];ws=[]
 # base
 for i in groups[(0,0,0)]:
  for j in groups[(0,0,0)]:
   rows.append(list(D9[i])+list(D9[j])+[0,0,0]);ws.append(w9[i]*w9[j])
 # +v target -s
 for i in groups.get(nmA,[]):
  for j in groups.get(nmB,[]):
   rows.append(list(D9[i])+list(D9[j])+[1,1,6]);ws.append(w9[i]*w9[j]*(U**3))
 # -v target s
 for i in groups.get(tuple(sA),[]):
  for j in groups.get(tuple(sB),[]):
   rows.append(list(D9[i])+list(D9[j])+[6,6,1]);ws.append(w9[i]*w9[j]*(U**3))
 return np.array(rows,dtype=np.int16),np.array(ws)
def metrics(ds,weights,n=21):
 Z=float(weights.sum());pr=weights/Z;C=float((pr*pr).sum());aa=np.sum(ds!=0,axis=1).astype(float);E=float((pr*aa).sum());target=E*LN;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
 def rec(ids,l):
  by={}
  for i in ids:by.setdefault(int(ds[i,l]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());EC[l]+=tot*Cc;Elog[l]+=tot*(-math.log(Cc));Ephi[l]+=tot*phi(Cc)
  if l+1<n:
   for arr in by.values():rec(arr,l+1)
 rec(list(range(len(ds))),0)
 return {'D':len(ds),'Z':Z,'R2':float(Elog.sum()-target),'R_phi':float(Ephi.sum()-target),'R_J':float(-np.log(EC).sum()-target),'R_full':float(-math.log(C)-target),'E_a':E,'target':target,'C_full':C}
# pick examples: minD pair first by counts 39, s0
s39A=next(f for f,c in cnt.items() if c==39);s39B=next((f for f,c in cnt.items() if c==39),None)
# choose two distinct 39 groups if available
val39=[f for f,c in cnt.items() if c==39];print('num c39',len(val39),'example',val39[:2]);sA=val39[0];sB=val39[1] if len(val39)>1 else val39[0]
sel=[('s0',(0,0,0),(0,0,0)),('minD_39_39',sA,sB),('pair_39_41',sA,(0,0,0)),('negA_of_minD',tuple((-x)%7 for x in sA),sB)]
out={'c_values_sorted':sorted(cnt.values()),'c_distribution':{str(v):list(cnt.values()).count(v) for v in sorted(set(cnt.values()))},'product_c_distribution':{str(k):v for k,v in sorted(prod.items())},'D_distribution':{str(k):v for k,v in sorted(Ddist.items())},'examples_by_D':{str(k):v for k,v in sorted(examples.items())},'minD':min(Ddist),'maxD':max(Ddist),'sum_D_counts':sum(Ddist.values()),'orbits_Z2xZ2':orbits,'orbits_global_sign':(N+1)//2,'probes':{},'seconds':0}
t0=time.time()
for nm,sA,sB in sel:
 t=time.time();D,w=build(sA,sB);r=metrics(D,w);out['probes'][nm]={'sA':list(sA),'sB':list(sB),'Dformula':1681+2*cnt.get(tuple(sA),0)*cnt.get(tuple(sB),0),'Dbuilt':len(D),'metrics':r,'sec':round(time.time()-t,2)};print(nm,out['probes'][nm]['Dformula'],len(D),{k:r[k] for k in ['R2','R_phi','R_J','R_full']},'sec',round(time.time()-t,2),flush=True)
out['seconds']=round(time.time()-t0,2)
with open(os.path.join(OUT,'01_minima_structure.json'),'w') as f:json.dump(out,f,indent=2)
