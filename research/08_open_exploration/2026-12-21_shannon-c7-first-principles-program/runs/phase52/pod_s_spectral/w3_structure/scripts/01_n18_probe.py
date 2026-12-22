#!/usr/bin/env python3
"""Phase 52: n18 15+3 shear extension from D141+H3: formula, ranks, sample shears."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U)
K12=np.array([[6,4,4,0,0,3,1,4,0,2,0,6],[6,6,1,0,0,0,2,4,4,2,0,3],[0,0,0,0,0,1,0,0,3,0,0,2],[2,2,4,1,2,2,1,2,4,0,3,6]],dtype=np.int64)
L=np.array([1,2,3]);v=np.array([1,1,6])
D12=np.array(list(itertools.product((0,1,6),repeat=12)),dtype=np.int16);a12=np.sum(D12!=0,axis=1);w12=U**a12.astype(float)
D3=np.array(list(itertools.product((0,1,6),repeat=3)),dtype=np.int16);a3=np.sum(D3!=0,axis=1);w3=U**a3.astype(float)
# groups f4 over D12
g4={}
for idx,d in enumerate(D12):g4.setdefault(tuple(int(x) for x in ((K12@d)%7)),[]).append(idx)
g3={}
for idx,d in enumerate(D3):g3.setdefault(int(L@d)%7,[]).append(idx)
print('g4 size f0',len(g4.get((0,0,0,0),[])),'g3 counts',{k:len(v) for k,v in sorted(g3.items())})
# D15base = f4=0 x g3 f5=0
D15base=[]
for i12 in g4[(0,0,0,0)]:
 for i3 in g3[0]:
  D15base.append((i12,i3))
print('D15base',len(D15base))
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
 Z=float(weights.sum());pr=weights/Z;C=float((pr*pr).sum());aa=np.sum(ds!=0,axis=1).astype(float);E=float((pr*aa).sum());target=E*LN;EC=np.zeros(n);Elog=np.zeros(n);Ephi=np.zeros(n)
 def rec(ids,l):
  by={}
  for i in ids:by.setdefault(int(ds[i,l]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());EC[l]+=tot*Cc;Elog[l]+=tot*(-math.log(Cc));Ephi[l]+=tot*phi(Cc)
  if l+1<n:
   for arr in by.values():rec(arr,l+1)
 rec(list(range(len(ds))),0)
 return {'R2':float(Elog.sum()-target),'R_phi':float(Ephi.sum()-target),'R_J':float(-np.log(EC).sum()-target),'R_full':float(-math.log(C)-target),'E_a':E,'target':target,'C_full':C,'EC':EC.tolist(),'Elog':Elog.tolist(),'Ephi':Ephi.tolist()}
def build(s):
 s=tuple(int(x)%7 for x in s);s4=s[:4];s5=s[4];negs4=tuple((-x)%7 for x in s4);negs5=(-s5)%7
 # base d3(last3new)=0: d15 in D15base
 rows=[];ws=[]
 for i12,i3 in D15base:
  rows.append(list(D12[i12])+list(D3[i3])+[0,0,0]);ws.append(w12[i12]*w3[i3])
 # extra +v_new for f15=-s ; -v_new for f15=s
 for sign,(f4,f5) in [(1,(negs4,negs5)),(-1,(s4,s5))]:
  for i12 in g4.get(f4,[]):
   for i3 in g3.get(f5,[]):
    rows.append(list(D12[i12])+list(D3[i3])+[int(sign*x) for x in v]);ws.append(w12[i12]*w3[i3]*(U**3))
 return np.array(rows,dtype=np.int16),np.array(ws)
t0=time.time();s0=(0,0,0,0,0);D0,w0=build(s0);r0=metrics(D0,w0,18);D0size=len(D0);Z0=float(w0.sum());print('s0 D',len(D0),'Z',w0.sum(),'metrics',{k:r0[k] for k in ['R2','R_phi','R_J','R_full','E_a','target','C_full']})
sc=[]
for axis in range(5):
 for delta in [1,2,3]:
  ss=[0]*5;ss[axis]=delta;D,w=build(ss);rr=metrics(D,w,18);sc.append({'s':ss,'axis':axis,'delta':delta,'D':len(D),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full']})
print('neighbors done',time.time()-t0)
rng=np.random.default_rng(52);rs=[]
for it in range(15):
 ss=[int(x) for x in rng.integers(0,7,size=5)];D,w=build(ss);rr=metrics(D,w,18);rs.append({'s':ss,'D':len(D),'R2':rr['R2'],'R_phi':rr['R_phi'],'R_J':rr['R_J'],'R_full':rr['R_full'],'E_a':rr['E_a'],'target':rr['target']})
print('random done',time.time()-t0,'topRphi',sorted(rs,key=lambda x:x['R_phi'])[:5]);print('topR2',sorted(rs,key=lambda x:x['R2'])[:3]);print('neigh topRphi',sorted(sc,key=lambda x:x['R_phi'])[:3])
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
out={'s0':{'D':D0size,'Z':Z0,'metrics':r0},'neighbors':sc,'random':rs,'rankMI_note':'split s0 K18=D141 xor H3 xor H3: rank6, rank first12=4,last6=2? block products MI0; generic nonzero s first15 rank5,last3 rank2,k6 => MI=ln7','seconds':round(time.time()-t0,2)}
with open(os.path.join(OUT,'01_n18_probe.json'),'w') as f:json.dump(out,f,indent=2)
