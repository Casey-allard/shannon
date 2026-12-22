import numpy as np,itertools,math,json,os
W=os.path.dirname(os.path.dirname(os.path.abspath(__file__))); u=1/(2*math.cos(math.pi/7)); ln=math.log(1/u)
K=np.array([[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]],dtype=np.int64)
perm=[0,1,2,4,5,9,3,8,11,6,7,10]
def evalk(K,perm=None):
 if perm is not None: K=K[:,perm]
 def rref(M):
  M=M.copy()%7; rows,cols=M.shape; r=0
  for c in range(cols):
   f=next((i for i in range(r,rows) if M[i,c]%7),None)
   if f is None: continue
   M[[r,f]]=M[[f,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
   for i in range(rows):
    if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
   r+=1
  return r
 def phi(C):
  C=min(1.0,max(1/7.0,float(C))); best=1e9
  for mm in range(1,8):
   if abs(C-1/mm)<1e-12: best=min(best,math.log(mm))
   if mm==1: continue
   for k in range(1,mm):
    pp=k/mm; var=C/mm-1/(mm*mm)
    if var<-1e-14: continue
    d=math.sqrt(max(0.0,var)/(pp*(1-pp))); bb=1/mm+(1-pp)*d; aa=1/mm-pp*d
    if aa<-1e-12 or bb<-1e-12: continue
    aa=max(aa,0.0); bb=max(bb,0.0); H=0.0
    if bb>0: H-=k*bb*math.log(bb)
    if aa>0: H-=(mm-k)*aa*math.log(aa)
    best=min(best,H)
  return best
 coeff=np.array([c for c in itertools.product(range(7),repeat=4) if any(c)],dtype=np.int64); V=(coeff@K)%7; bad=int(np.sum(~np.any((V==3)|(V==4),axis=1)))
 off=np.array(list(itertools.product([6,0,1],repeat=12)),dtype=np.int16); off[off==6]=-1; wts=off!=0; wts=np.sum(wts,axis=1); mask=np.all((off%7)@K.T%7==0,axis=1); DD=off[mask]; wt=wts[mask]; ww=np.array([u**int(w) for w in wt]); Z=ww.sum(); q=ww/Z; Ea=float((q*wt).sum()); target=Ea*ln; Cfull=float((q*q).sum()); Rfull=-math.log(Cfull)-target
 EC=[]; El=[]; Ep=[]
 for i in range(12):
  g={}
  for j,d in enumerate(DD): g.setdefault(tuple(d[:i]),{}); g[tuple(d[:i])][int(d[i])]=g[tuple(d[:i])].get(int(d[i]),0.0)+float(q[j])
  ec=en=ep=0.0
  for kk,mp in g.items():
   tot=sum(mp.values()); C=sum((v/tot)**2 for v in mp.values()); ec+=tot*C; en+=tot*(-math.log(C)); ep+=tot*phi(C)
  EC.append(ec); El.append(en); Ep.append(ep)
 R2=sum(El)-target; Rphi=sum(Ep)-target; RJ=-sum(math.log(x) for x in EC)-target
 return dict(K=K.tolist(),rank=int(rref(K)),hitting_bad=bad,nonzero_cw=2400,D=int(mask.sum()),Z=float(Z),Ea=Ea,target=target,Cfull=Cfull,EC=EC,Elog=El,Ephi=Ep,R2=R2,Rphi=Rphi,RJ=RJ,Rfull=Rfull)
out={}
for name,p in [('base',None),('new_perm',perm)]:
 r=evalk(K,p); out[name]=r; print(name,'perm',p,'rank',r['rank'],'bad',r['hitting_bad'],'D',r['D'],'R2',r['R2'],'Rphi',r['Rphi'],'RJ',r['RJ'],'Rfull',r['Rfull'],flush=True)
with open(os.path.join(W,'outputs','independent_order_candidate.json'),'w') as f: json.dump(out,f,indent=1)
