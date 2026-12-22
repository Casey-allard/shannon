"""P6 face matrix builder, known crystals, and arbitrary p in P6 evaluator."""
import itertools,math,time
import numpy as np
from scipy.sparse import kron,csr_matrix
from scipy.sparse.linalg import svds
U1=1/(2*math.cos(math.pi/7)); TH=7/(1+2*U1); LN=math.log(1/U1); M=TH**(-6)
P=7; N=7**6
W0=np.eye(7)
for i in range(7): W0[i,(i+1)%7]=W0[i,(i-1)%7]=U1
B5=W0[:5,:].copy()  # selected 5 independent local rows
POW7=np.array([7**i for i in range(5,-1,-1)],dtype=int)
D6=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int8); WT6=np.sum(D6!=0,axis=1); WD6=np.array([U1**int(w) for w in WT6])
def build_A():
 B=csr_matrix(B5); A=B
 for _ in range(5): A=kron(A,B,format='csr')
 A.sort_indices(); return A
def known_basis(name):
 if name=='Kstar_orig': return np.array([[0,2,3,1,1,0],[1,5,3,2,0,2]],dtype=int)
 if name=='n6_R2min': return np.array([[0,1,0,1,2,3],[1,2,2,0,5,3]],dtype=int)
 if name=='leadK': return np.array([[1,1,2,4,6,4],[5,3,2,1,5,6]],dtype=int)
 if name=='Rphi_min_orbit1': return np.array([[0,0,0,1,2,3],[3,1,2,0,0,1]],dtype=int)
 raise KeyError(name)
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
def crystal_p(K):
 # full K^perp affine linear subspace size 7^(6-rank K) = 7^4 =2401
 Kp=rref_null(K); pts=[]
 for coefs in itertools.product(range(7),repeat=len(Kp)):
  x=(np.array(coefs,dtype=int)@Kp)%7; v=0
  for z in x: v=7*v+int(z)
  pts.append(v)
 p=np.zeros(N); p[pts]=1.0/len(pts)
 # D offsets for reporting/trie
 grid=np.array(list(itertools.product([0,1,6],repeat=6)),dtype=np.int8); mask=np.all((grid.astype(int)@K.T)%7==0,axis=1); D=grid[mask].astype(int)
 return p,D,np.array(pts,dtype=int)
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
def digits6(idx):
 idx=np.asarray(idx,dtype=int); out=np.empty((len(idx),6),dtype=int)
 for j in range(5,-1,-1): out[:,j]=idx%7; idx//=7
 return out
def eval_p6(p,thresh=1e-14,order=None):
 p=np.asarray(p,float); supp=np.where(p>thresh)[0]; S=len(supp); xd=digits6(supp); order=list(range(6)) if order is None else list(order)
 rows_y=[]; rows_w=[]; rows_a=[]; maxrowres=0.0; Ea=0.0; Cfull=0.0
 for si,xidx in enumerate(supp):
  yd=(xd[si][None,:]+D6)%7; yidx=(yd*POW7).sum(axis=1); py=p[yidx]; msk=py>1e-300
  if not np.any(msk): continue
  ysel=yidx[msk]; q=py[msk]*WD6[msk]/M; tot=float(q.sum()); maxrowres=max(maxrowres,abs(tot-1.0)); q/=tot
  rows_y.append(ysel); rows_w.append(q); rows_a.append(WT6[msk].astype(float)); Ea+=p[xidx]*float(np.sum(q*WT6[msk])); Cfull+=p[xidx]*float(np.sum(q*q))
 EC=np.zeros(6); Eneg=np.zeros(6); Ephi=np.zeros(6)
 for si,xidx in enumerate(supp):
  if si>=len(rows_y): continue
  ysel=rows_y[si]; q=rows_w[si]; ydig=digits6(ysel)
  for i in range(6):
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
 return {'support':int(S),'maxrowres':float(maxrowres),'E_a':float(Ea),'target':float(target),'C_full':float(Cfull),'EC':EC.tolist(),'R_J':RJ,'R2':R2,'R_phi':Rphi,'R_full':Rfull}
