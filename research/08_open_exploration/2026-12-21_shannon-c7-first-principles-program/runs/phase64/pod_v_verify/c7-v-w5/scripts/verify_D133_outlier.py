import numpy as np,itertools,math,json,os
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
u=1/(2*math.cos(math.pi/7)); ln=math.log(1/u)
K=np.array([[1,0,0,0,2,0,0,2,0,4,5,4],[0,1,0,0,2,0,0,0,0,3,5,0],[0,0,1,0,2,4,0,0,0,0,0,0],[0,0,0,1,3,0,5,3,4,6,4,4]],dtype=np.int64)
def rref(M):
 M=M.copy()%7; rows,cols=M.shape; r=0
 for c in range(cols):
  f=None
  for i in range(r,rows):
   if M[i,c]%7: f=i;break
  if f is None: continue
  M[[r,f]]=M[[f,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
  for i in range(rows):
   if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
  r+=1
  if r==rows: break
 return r
def phi(C):
 C=min(1.0,max(1/7.0,float(C))); best=1e9
 for mm in range(1,8):
  if abs(C-1/mm)<1e-12: best=min(best,math.log(mm))
  if mm==1: continue
  for k in range(1,mm):
   pp=k/mm; var=C/mm-1/(mm*mm)
   if var<-1e-14: continue
   var=max(0.0,var); d=math.sqrt(var/(pp*(1-pp))); bb=1/mm+(1-pp)*d; aa=1/mm-pp*d
   if aa<-1e-12 or bb<-1e-12: continue
   aa=max(aa,0.0); bb=max(bb,0.0); H=0.0
   if bb>0: H-=k*bb*math.log(bb)
   if aa>0: H-=(mm-k)*aa*math.log(aa)
   best=min(best,H)
 return best
coeff=np.array([c for c in itertools.product(range(7),repeat=4) if any(c)],dtype=np.int64); V=(coeff@K)%7; bad=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
offs=np.array(list(itertools.product([6,0,1],repeat=12)),dtype=np.int16); offs[offs==6]=-1; wts=np.sum(offs!=0,axis=1); ww=np.array([u**int(w) for w in wts]); mask=np.all((offs%7)@K.T%7==0,axis=1); DD=offs[mask]; wt=wts[mask]; w=ww[mask]; Z=w.sum(); q=w/Z; Ea=float((q*wt).sum()); target=Ea*ln; Cfull=float((q*q).sum()); Rfull=-math.log(Cfull)-target
EC=[]; Elog=[]; Ephi=[]
for i in range(12):
 g={}
 for j,d in enumerate(DD): g.setdefault(tuple(d[:i]),{}); g[tuple(d[:i])][int(d[i])]=g[tuple(d[:i])].get(int(d[i]),0.0)+float(q[j])
 ec=en=ep=0.0
 for kk,mp in g.items():
  tot=sum(mp.values()); C=sum((v/tot)**2 for v in mp.values()); ec+=tot*C; en+=tot*(-math.log(C)); ep+=tot*phi(C)
 EC.append(ec); Elog.append(en); Ephi.append(ep)
R2=sum(Elog)-target; Rphi=sum(Ephi)-target; RJ=-sum(math.log(x) for x in EC)-target
out=dict(K=K.tolist(),rank=int(rref(K)),pivots=[int(np.argmax(K[i])) for i in range(4)],num_codewords=2401,hitting_bad=bad,D=len(DD),Z=float(Z),Ea=Ea,target=target,Cfull=Cfull,EC=EC,Elog=Elog,Ephi=Ephi,R2=R2,Rphi=Rphi,RJ=RJ,Rfull=Rfull,weight_hist={int(k):int(v) for k,v in zip(*np.unique(wt,return_counts=True))},Iq=float((12-4)*math.log(7)-math.log(float(Z))-target))
print(json.dumps(out,indent=1))
with open(os.path.join(W,'outputs','independent_phase64_D133_outlier.json'),'w') as f: json.dump(out,f,indent=1)
