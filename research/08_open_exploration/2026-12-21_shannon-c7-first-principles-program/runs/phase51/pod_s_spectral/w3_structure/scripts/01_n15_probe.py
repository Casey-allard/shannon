#!/usr/bin/env python3
"""Phase 51: D141 -> n15 12+3 shear structure; sample effective s in F7^4; block ranks/MI."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));TH=7/(1+2*U);LN=math.log(1/U)
K12=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=np.int64)
D12all=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int16);a12=np.sum(D12all!=0,axis=1);w12=U**a12.astype(float)
# D3 cap Lperp for L=(1,2,3): 0, +-v, v=(1,1,6), weight U^3
v=np.array([1,1,6]);D3all=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int16);a3=np.sum(D3all!=0,axis=1);w3=U**a3.astype(float)
L=np.array([1,2,3]);mask3=((D3all@L)%7==0);D3s=D3all[mask3];w3s=w3[mask3];print('D3cap',D3s.tolist(),w3s)

def phi(C):
 C=max(1/7,min(1,C));best=1e9
 for m in range(1,8):
  if abs(C-1/m)<1e-12:best=min(best,math.log(m))
  if m==1:continue
  for k in range(1,m):
   var=C/m-1/(m*m)
   if var<-1e-14:continue
   d=math.sqrt(max(0,var)/(k/m*(1-k/m)));b=1/m+(1-k/m)*d;a=1/m-(k/m)*d
   if a<-1e-12 or b<-1e-12:continue
   a=max(0,a);b=max(0,b);H=0
   if b>0:H-=k*b*math.log(b)
   if a>0:H-=(m-k)*a*math.log(a)
   best=min(best,H)
 return best
def metrics(ds,weights,n):
 Z=float(weights.sum());pr=weights/Z;C=float((pr*pr).sum());a=np.sum(ds!=0,axis=1).astype(float);E=float((pr*a).sum());target=E*LN;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
 def rec(ids,l):
  by={}
  for i in ids:by.setdefault(int(ds[i,l]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());EC[l]+=tot*Cc;Elog[l]+=tot*(-math.log(Cc));Ephi[l]+=tot*phi(Cc)
  if l+1<n:
   for arr in by.values():rec(arr,l+1)
 rec(list(range(len(ds))),0)
 return {'R2':float(Elog.sum()-target),'R_phi':float(Ephi.sum()-target),'R_J':float(-np.log(EC).sum()-target),'R_full':float(-math.log(C)-target),'E_a':E,'target':target,'C_full':C,'EC':EC.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist()}
# functional f=d.K12 rows
fvals=np.array([tuple(int((row@d)%7) for row in K12) for d in D12all],dtype=np.int8)
# group indices by f
groups={}
for idx,f in enumerate(map(tuple,fvals.tolist())):groups.setdefault(f,[]).append(idx)
print('num groups',len(groups),'size f0',len(groups.get((0,0,0,0),[])))
Dzero=groups[(0,0,0,0)]
def build(s):
 rows=[];ws=[]
 for idx in Dzero:rows.append(list(D12all[idx])+[0,0,0]);ws.append(w12[idx])
 s=tuple(int(x)%7 for x in s);negs=tuple((-x)%7 for x in s)
 for sign,f in [(1,negs),(-1,s)]:
  for idx in groups.get(f,[]):rows.append(list(D12all[idx])+[int(sign*x) for x in v]);ws.append(w12[idx]*(U**3))
 return np.array(rows,dtype=np.int16),np.array(ws)
t0=time.time();s0=(0,0,0,0);D,w=build(s0);print('split D',len(D),'Z',w.sum());rs=metrics(D,w,15);print('split metrics',{k:rs[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full']},'EC',rs['EC'])
# neighbors and random sample
scans=[]
for axis in range(4):
 for delta in range(1,7):
  ss=[0,0,0,0];ss[axis]=delta;D,w=build(ss);rr=metrics(D,w,15);scans.append({'s':ss,'delta':delta,'axis':axis,'D':len(D),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J']})
print('neighbors done',time.time()-t0)
rng=np.random.default_rng(51);rands=[]
for it in range(120):
 s=[int(x) for x in rng.integers(0,7,size=4)];D,w=build(s);rr=metrics(D,w,15);rands.append({'s':s,'D':len(D),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'E_a':rr['E_a'],'target':rr['target']})
rands.sort(key=lambda x:x['R_phi']);neigh_sorted=sorted(scans,key=lambda x:x['R_phi'])
print('random done',time.time()-t0,'top Rphi',rands[:6]);print('neighbor top',neigh_sorted[:4])
# ranks/MI n15 split/shear
def rank7(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  piv=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return r
# K15(s=0): rows K12 basis [...,0], extra [0,L]
K15split=np.vstack([np.hstack([K12,np.zeros((4,3),dtype=int)]),np.hstack([np.zeros((1,12),dtype=int),[L]])])
K15shear=np.vstack([np.hstack([K12,np.array([[4,0,0],[2,0,0],[2,0,0],[4,0,0]])]),np.hstack([np.zeros((1,12),dtype=int),[L]])])
out={'split_s0':{'D':len(D),'R2':metrics(*build(s0),15)['R2'],'Rphi':metrics(*build(s0),15)['R_phi'],'metrics':metrics(*build([0,0,0,0]),15)},'neighbors':scans,'random_sample':{'count':120,'topRphi':rands[:10],'minR2':min(rands,key=lambda x:x['R2']),'minRphi':rands[0]},'ranks':{'split':{'K15_rank':rank7(K15split),'rankA12':rank7(K15split[:,:12]),'rankB3':rank7(K15split[:,12:]),'MI_over_ln7':rank7(K15split[:,:12])+rank7(K15split[:,12:])-rank7(K15split)},'shear_s_example':{'K15_rank':rank7(K15shear),'rankA12':rank7(K15shear[:,:12]),'rankB3':rank7(K15shear[:,12:]),'MI_over_ln7':rank7(K15shear[:,:12])+rank7(K15shear[:,12:])-rank7(K15shear)}},'seconds':round(time.time()-t0,2)}
with open(os.path.join(OUT,'01_n15_probe.json'),'w') as f:json.dump(out,f,indent=2)
