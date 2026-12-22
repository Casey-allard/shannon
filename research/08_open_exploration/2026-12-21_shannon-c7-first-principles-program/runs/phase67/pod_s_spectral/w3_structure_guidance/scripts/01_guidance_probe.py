#!/usr/bin/env python3
"""Phase 67: n15new/n18 symmetry orbit, local single-entry mutation probe with hitting check, bounds summary."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U);ln7=math.log(7)
K15=np.array([[1,0,0,3,0,0,3,6,0,1,0,4,0,2,5],[0,1,0,0,0,0,0,3,0,0,0,2,0,1,0],[0,0,1,0,0,0,6,2,2,5,0,6,0,3,0],[0,0,0,0,1,0,0,0,0,0,5,2,3,0,0],[0,0,0,0,0,1,2,0,0,3,0,0,0,0,0]],dtype=np.int64)
def rref(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  piv=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if piv is None:continue
  M[[r,piv]]=M[[piv,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return M
orb=set()
for mask in range(1<<15):
 K=K15.copy()
 for j in range(15):
  if (mask>>j)&1:K[:,j]=(-K[:,j])%7
 orb.add(tuple(map(tuple,rref(K).tolist())))
print('sign orbit',len(orb),'stabilizer',(1<<15)//len(orb),flush=True)
# hitting vector cache
pars=np.array([x for x in itertools.product(range(7),repeat=5) if any(x)],dtype=np.int64)
def hit_bad(K):
 vals=(pars@K)%7;return int(np.sum(~np.any((vals==3)|(vals==4),axis=1)))
# D build via pivot cols [0,1,2,4,5], free [3]+range6..15
piv=[0,1,2,4,5];free=[3]+list(range(6,15));Kpiv=K15[:,piv]
pieces=[(np.array(vals,dtype=np.int16) if False else None) for vals in []]
free_vals=list(itertools.product((0,1,6),repeat=10))
def build_D(K):
 # K has same pivot identity columns? if mutated only free cols, yes; pivot identity remains
 rows=[];ws=[]
 for vals in free_vals:
  rhs=(-(K[:,free]@np.array(vals,dtype=np.int64)))%7
  if np.any((rhs!=0)&(rhs!=1)&(rhs!=6)):continue
  d=np.zeros(15,dtype=np.int16);d[free]=vals;d[piv]=rhs.astype(np.int16);rows.append(d);ws.append(U**int(np.sum(d!=0)))
 return np.array(rows,dtype=np.int16),np.array(ws,float)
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
   best=min(best,H)
 return best
def metrics(rows,ws):
 n=15;pr=ws/ws.sum();Cf=float((pr*pr).sum());a=np.sum(rows!=0,axis=1).astype(float);E=float((pr*a).sum());target=E*LN;Elog=np.zeros(n);Ephi=np.zeros(n)
 def rec(ids,l):
  by={}
  for i in ids:by.setdefault(int(rows[i,l]),[]).append(i)
  tot=sum(float(pr[i]) for i in ids);Cc=sum((sum(float(pr[i]) for i in arr)/tot)**2 for arr in by.values());Elog[l]+=tot*(-math.log(Cc));Ephi[l]+=tot*phi(Cc)
  if l+1<n:
   for arr in by.values():rec(arr,l+1)
 rec(list(range(len(rows))),0);return {'D':len(rows),'Z':float(ws.sum()),'R2':float(Elog.sum()-target),'Rphi':float(Ephi.sum()-target),'Rfull':float(-math.log(Cf)-target),'R_J':float(-np.sum(np.log(np.exp(-Elog)))-target) if True else None}
rng=np.random.default_rng(67);trials=60;valid=[];best=[]
t0=time.time()
for it in range(trials):
 K=K15.copy();j=int(rng.choice(free));i=int(rng.integers(0,5));old=int(K[i,j]);new=int(rng.choice([x for x in range(7) if x!=old]));K[i,j]=new
 bad=hit_bad(K);rec={'trial':it,'entry':[i,j],'old':old,'new':new,'hitting_bad':bad}
 if bad==0:
  rows,ws=build_D(K);mm=metrics(rows,ws);rec.update(mm);valid.append(rec)
  print('VALID',it,'change',i,j,old,'->',new,mm,flush=True)
 else:print('invalid',it,'bad',bad,flush=True)
 if time.time()-t0>60:break
out={'sign_orbit':len(orb),'sign_stabilizer':(1<<15)//len(orb),'mutations_tried':it+1,'valid_mutations':valid,'valid_count':len(valid),'seconds':round(time.time()-t0,2),'pivot_columns':piv,'free_columns':free,'rref_free_degrees':50,'bounds':{'n15_bstar_margin':0.571280043657687,'n15_gap':0.2727747101449518,'n15_Iq':15.028887974890448,'n15_Iq_ratio':21.410314002741334,'n18_bstar_margin':0.723765169950,'n18_gap':0.3440141620099516,'n18_Iq_ratio':'~21.27'}}
with open(os.path.join(OUT,'01_guidance_probe.json'),'w') as f:json.dump(out,f,indent=2)
print('done',out['valid_count'],out['seconds'])
