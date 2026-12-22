#!/usr/bin/env python3
"""Phase 69: final D563 D1689 guidance; canonical PodE K15; sign orbit; single-entry probe."""
import itertools,json,math,os,time,numpy as np
HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)));OUT=os.path.join(HERE,'outputs');os.makedirs(OUT,exist_ok=True)
P=7;U=1/(2*math.cos(math.pi/7));LN=math.log(1/U);ln7=math.log(7)
K=np.array([[1,0,0,3,4,0,0,1,0,0,2,0,1,0,0],[0,1,0,2,0,0,0,3,0,0,0,0,6,0,3],[0,0,1,0,0,0,2,0,0,0,0,5,0,3,0],[0,0,0,0,0,1,0,0,5,0,5,3,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,0,5,0,3]],dtype=np.int64)
piv=[0,1,2,5,9];free=[3,4,6,7,8,10,11,12,13,14];assert np.array_equal(K[:,piv],np.eye(5,dtype=int))
def rref(M):
 M=np.array(M,dtype=int)%7;r=0
 for c in range(M.shape[1]):
  p=next((i for i in range(r,M.shape[0]) if M[i,c]%7),None)
  if p is None:continue
  M[[r,p]]=M[[p,r]];inv=pow(int(M[r,c]),-1,7);M[r]=M[r]*inv%7
  for i in range(M.shape[0]):
   if i!=r and M[i,c]%7:M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
 return M
orb=set()
for mask in range(1<<15):
 KK=K.copy()
 for j in range(15):
  if (mask>>j)&1:KK[:,j]=(-KK[:,j])%7
 orb.add(tuple(map(tuple,rref(KK).tolist())))
print('sign orbit',len(orb),'stab',(1<<15)//len(orb),flush=True)
pars=np.array([x for x in itertools.product(range(7),repeat=5) if any(x)],dtype=np.int64)
def hit_bad(K):
 vals=(pars@K)%7;return int(np.sum(~np.any((vals==3)|(vals==4),axis=1)))
free_vals=list(itertools.product((0,1,6),repeat=10))
def build_D(K):
 rows=[];ws=[]
 for vals in free_vals:
  rhs=(-(K[:,free]@np.array(vals,dtype=np.int64)))%7
  if np.any((rhs!=0)&(rhs!=1)&(rhs!=6)):continue
  d=np.zeros(15,dtype=np.int16);d[piv]=rhs.astype(np.int16);d[free]=vals;rows.append(d);ws.append(U**int(np.sum(d!=0)))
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
 rec(list(range(len(rows))),0);return {'D':len(rows),'Z':float(ws.sum()),'R2':float(Elog.sum()-target),'Rphi':float(Ephi.sum()-target),'Rfull':float(-math.log(Cf)-target)}
rows0,ws0=build_D(K);base=metrics(rows0,ws0);print('base',base,flush=True)
rng=np.random.default_rng(69);valid=[];t0=time.time()
for it in range(60):
 KK=K.copy();j=int(rng.choice(free));i=int(rng.integers(0,5));old=int(KK[i,j]);new=int(rng.choice([x for x in range(7) if x!=old]));KK[i,j]=new
 bad=hit_bad(KK);rec={'trial':it,'entry':[i,j],'old':old,'new':new,'hitting_bad':bad}
 if bad==0:
  rr,ww=build_D(KK);mm=metrics(rr,ww);rec.update(mm);valid.append(rec);print('VALID',it,i,j,old,'->',new,mm,flush=True)
 else:print('invalid',it,'bad',bad,flush=True)
 if time.time()-t0>70:break
out={'sign_orbit':len(orb),'sign_stabilizer':(1<<15)//len(orb),'pivots':piv,'free_cols':free,'rref_free_degrees':50,'base':base,'mutations_tried':it+1,'valid_count':len(valid),'valid_mutations':valid,'seconds':round(time.time()-t0,2)}
with open(os.path.join(OUT,'01_final_probe.json'),'w') as f:json.dump(out,f,indent=2)
print('done valid',len(valid),'tried',it+1,'sec',out['seconds'])
