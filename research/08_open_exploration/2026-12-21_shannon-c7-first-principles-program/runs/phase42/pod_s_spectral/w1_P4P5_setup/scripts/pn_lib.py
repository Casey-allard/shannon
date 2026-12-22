"""pn_lib.py -- Pn face A=Wsel^{otimes n}, uniform hitting-line crystals and arbitrary-p Pn evaluator for n<=5."""
import itertools,math,time
import numpy as np
from scipy.sparse import csr_matrix,kron
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1); P=7
W0=np.eye(7)
for i in range(7): W0[i,(i+1)%7]=W0[i,(i-1)%7]=U1
S5=W0[:5,:].copy()
_cache={}
def build_A(n):
 B=csr_matrix(S5); A=B
 for _ in range(n-1): A=kron(A,B,format='csr')
 A.sort_indices(); return A
def offsets(n):
 key=('D',n)
 if key not in _cache:
  D=np.array(list(itertools.product([0,1,6],repeat=n)),dtype=np.int8); wt=np.sum(D!=0,axis=1); WD=np.array([U1**int(w) for w in wt]); pw=np.array([7**i for i in range(n-1,-1,-1)],dtype=int); _cache[key]=(D,wt,WD,pw)
 return _cache[key]
def rref_null(M):
 M=np.array(M,dtype=int).copy()%7; rows,cols=M.shape; piv=[]; r=0
 for c in range(cols):
  find=None
  for i in range(r,rows):
   if M[i,c]%7!=0: find=i; break
  if find is None: continue
  M[[r,find]]=M[[find,r]]; inv=pow(int(M[r,c]),-1,7); M[r]=(M[r]*inv)%7
  for i in range(rows):
   if i!=r and M[i,c]%7!=0:
    fac=M[i,c]%7; M[i]=(M[i]-fac*M[r])%7
  piv.append(c); r+=1
  if r==rows: break
 free=[c for c in range(cols) if c not in piv]; basis=[]
 for f in free:
  v=np.zeros(cols,dtype=int); v[f]=1
  for i,pc in enumerate(piv): v[pc]=(-M[i,f])%7
  basis.append(v)
 return np.array(basis,dtype=int)
def hitting_line_p(L):
 n=len(L); K=np.array([L],dtype=int); Kp=rref_null(K); pts=[]
 for coefs in itertools.product(range(7),repeat=len(Kp)):
  x=(np.array(coefs,dtype=int)@Kp)%7; v=0
  for z in x: v=7*v+int(z)
  pts.append(v)
 p=np.zeros(7**n); p[pts]=1/len(pts); return p
def digits_n(idx,n):
 idx=np.array(idx,dtype=int,copy=True); out=np.empty((len(idx),n),dtype=int)
 for j in range(n-1,-1,-1): out[:,j]=idx%7; idx//=7
 return out
def phi7(C):
 C=min(1.0,max(1.0/7.0,float(C))); best=float('inf')
 for mm in range(1,8):
  if abs(C-1.0/mm)<1e-12: best=min(best,math.log(mm))
  if mm==1: continue
  for k in range(1,mm):
   pp=k/mm; var=C/mm-1/(mm*mm)
   if var<-1e-14: continue
   var=max(0.0,var); d=math.sqrt(var/(pp*(1-pp))); b=1/mm+(1-pp)*d; a=1/mm-pp*d
   if a<-1e-12 or b<-1e-12: continue
   a=max(a,0.0); b=max(b,0.0); H=-(k*b*math.log(b) if b>0 else 0.0)
   if a>0: H-=(mm-k)*a*math.log(a)
   best=min(best,H)
 return best
def eval_pn(p,n,thresh=1e-14):
 p=np.asarray(p,float); M=TH**(-n); D,WT,WD,PW=offsets(n); supp=np.where(p>thresh)[0]; xd=digits_n(supp,n)
 rows_y=[]; rows_q=[]; maxrowres=0.0; Ea=0.0; Cfull=0.0
 for si,xidx in enumerate(supp):
  yd=(xd[si][None,:]+D)%7; yidx=(yd*PW).sum(axis=1); py=p[yidx]; msk=py>1e-300
  if not np.any(msk): rows_y.append(None); rows_q.append(None); continue
  q=py[msk]*WD[msk]/M; tot=float(q.sum()); maxrowres=max(maxrowres,abs(tot-1.0)); q/=tot
  rows_y.append(yidx[msk]); rows_q.append(q); Ea+=p[xidx]*float(np.sum(q*WT[msk])); Cfull+=p[xidx]*float(np.sum(q*q))
 EC=np.zeros(n); Eneg=np.zeros(n); Ephi=np.zeros(n)
 for si,xidx in enumerate(supp):
  if rows_y[si] is None: continue
  ysel=rows_y[si]; q=rows_q[si]; ydig=digits_n(ysel,n)
  for i in range(n):
   groups={}
   for j,pv in enumerate(q):
    pref=tuple(ydig[j,:i].tolist()); sym=int(ydig[j,i]); gg=groups.setdefault(pref,{})
    gg[sym]=gg.get(sym,0.0)+float(pv)
   ec=en=ep=0.0
   for mp in groups.values():
    probs=np.array(list(mp.values())); t=float(probs.sum()); C=float(np.sum((probs/t)**2))
    ec+=t*C; en+=t*(-math.log(C)); ep+=t*phi7(C)
   EC[i]+=p[xidx]*ec; Eneg[i]+=p[xidx]*en; Ephi[i]+=p[xidx]*ep
 target=Ea*LN; R2=float(np.sum(Eneg)-target); RJ=float(-np.sum(np.log(EC))-target); Rphi=float(np.sum(Ephi)-target); Rfull=float(-math.log(Cfull)-target)
 return {'support':int(len(supp)),'maxrowres':float(maxrowres),'E_a':float(Ea),'target':float(target),'C_full':float(Cfull),'EC':EC.tolist(),'R_J':RJ,'R2':R2,'R_phi':Rphi,'R_full':Rfull}
