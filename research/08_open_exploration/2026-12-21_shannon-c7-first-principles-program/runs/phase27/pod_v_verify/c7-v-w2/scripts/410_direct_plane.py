import itertools, math, sys, json, numpy as np
u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); ln=math.log(1/u)
def phi(C):
    if C<=1/7+1e-14: return math.log(7)
    if C>=1-1e-14: return 0.0
    best=float('inf')
    for m in range(2,8):
        if m*C<1-1e-12: continue
        for k in range(1,m):
            d2=(m*C-1)/(k*(m-k))
            if d2<-1e-12: continue
            d=math.sqrt(max(0,d2)); a=(1-k*d)/m; b=a+d
            if a<-1e-12 or b>1+1e-12: continue
            a=max(a,0); b=min(b,1); H=0.0
            if b>0: H-=k*b*math.log(b)
            if a>0: H-=(m-k)*a*math.log(a)
            if H<best: best=H
    return best
def W1mat(s):
 W=np.zeros((7,7))
 for i in range(7): W[i,i]=1; W[i,(i+1)%7]=s; W[i,(i-1)%7]=s
 return W
def compute(v1,v2):
 v1=np.array(v1)%7; v2=np.array(v2)%7
 K=[tuple(int((a*v1+b*v2)[j]%7) for j in range(6)) for a in range(7) for b in range(7)]
 Kset=set(K); hit=all(any(x in (3,4) for x in k) for k in K if any(k))
 states=np.array([s for s in itertools.product(range(7),repeat=6) if (np.dot(v1,s)%7==0 and np.dot(v2,s)%7==0)],dtype=np.int8)
 n=len(states); print("v1",v1.tolist(),"v2",v2.tolist(),"Ksize",len(Kset),"hit34",hit,"Kperp size",n)
 W=W1mat(u)
 # direct W tensor for membership/Cfull/Ea
 def apply(P,M,n=6):
  Q=P.copy()
  for ax in range(n): Q=np.moveaxis(np.tensordot(M,Q,axes=(1,ax)),0,ax)
  return Q
 p=np.zeros(7**6); idx=[int(np.ravel_multi_index(tuple(s), (7,)*6)) for s in states]; p[idx]=1/n
 P=p.reshape((7,)*6); Wp=apply(P,W).reshape(-1); m=float(p@Wp); print("m",m,"theta^-6",theta**-6,"max|Wp-m|",float(np.max(np.abs(Wp-m))),"min Wp",float(Wp.min()))
 D1=np.zeros((7,7))
 for i in range(7): D1[i,(i+1)%7]=u; D1[i,(i-1)%7]=u
 sumD=0.
 for ax in range(6):
  Q=P.copy()
  for j in range(6): Q=np.moveaxis(np.tensordot(D1 if j==ax else W,Q,axes=(1,j)),0,j)
  sumD+=float(p@Q.reshape(-1))
 mu=sumD/m; target=mu*ln; print("Ea",mu,"target",target)
 W2=W1mat(u*u); Cfull=float(p@apply((p*p).reshape((7,)*6),W2).reshape(-1))/m**2; Rfull=-math.log(Cfull)-target; print("Cfull",Cfull,"Rfull",Rfull)
 # direct sequential EC,Elog,Ephi over support Kperp; conditional row K_x(y)=p_y W_xy/m; row sums1
 # build W_sub matrix via coordinate factors
 W1=np.zeros((7,7))
 W1[:] = W
 F=None
 for c in range(6):
  Fc=W1[np.ix_(states[:,c],states[:,c])]
  F=Fc if F is None else F*Fc
 # F[x,y]=W_xy; Kmat = (1/n)*F/m ; rows sum1
 Kmat=(1.0/n)*F/m
 print("row sum minmax",float(Kmat.sum(axis=1).min()),float(Kmat.sum(axis=1).max()))
 EC=[0.0]*6; Elog=[0.0]*6; Ephi=[0.0]*6
 # prefix codes for each level (first i coords)
 codes=[]; 
 for i in range(1,7):
  c=np.zeros(n,dtype=np.int64)
  for j in range(i): c=c*7+states[:,j]
  codes.append(c)
 # process rows in chunks? per x loop 2401
 for x in range(n):
  krow=Kmat[x]
  masses=[]
  for i in range(1,7):
   masses.append(np.bincount(codes[i-1],weights=krow,minlength=7**i))
  mm_prev=np.array([1.0])
  for i in range(6):
   mchild=masses[i].reshape(-1,7); mpar=mchild.sum(axis=1)
   good=mpar>1e-300
   ratios=np.zeros_like(mchild); ratios[good]=mchild[good]/mpar[good][:,None]
   C=float((ratios*ratios).sum()) # sum over all prefixes weighted? Wait E over prefix distribution: sum_pre mpar*Σa ratio² = sum(mchild²/mpar)
   # actually C effective = Σ_pre mpar * Σa p_a² = Σ mchild²/mpar
   denom=mpar.copy(); denom[denom<1e-300]=1.0; Cpref=((mchild/denom[:,None])**2).sum(axis=1)
   Ceff=float((mpar*Cpref).sum())
   EC[i]+=Ceff/n
   nz=mpar>1e-300
   if nz.any():
    Elog[i]+=float((mpar[nz]*(-np.log(Cpref[nz]))).sum())/n
    Ephi[i]+=float(sum(mpar[j]*phi(float(Cpref[j])) for j in np.where(nz)[0]))/n
 RJ=-sum(math.log(x) for x in EC)-target; R2=sum(Elog)-target; Rphi=sum(Ephi)-target
 print("EC",EC,"Elog",Elog,"Ephi",Ephi); print("RJ",RJ,"R2",R2,"Rphi",Rphi,"sumEC?",sum(EC))
 return {"Ea":mu,"target":target,"Cfull":Cfull,"Rfull":Rfull,"RJ":RJ,"R2":R2,"Rphi":Rphi,"EC":EC}
if __name__=="__main__":
 v1=[int(x) for x in sys.argv[1].split(',')]; v2=[int(x) for x in sys.argv[2].split(',')]
 compute(v1,v2)
