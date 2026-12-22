import sys, json, time
from pathlib import Path
from decimal import Decimal, getcontext
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
HERE=Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]/"phase99/pod_e_entropy/members/c7-e-w3/scripts"))
import w3_lib as L
import importlib.util
spec=importlib.util.spec_from_file_location("lib94_copy", str(HERE.parents[4]/"phase95/pod_e_entropy/members/c7-e-w1/scripts/lib94_copy.py"))
lib94=importlib.util.module_from_spec(spec); spec.loader.exec_module(lib94)
K21=L.K21.copy()%7; TSTAR=L.TSTAR
getcontext().prec=80
C=L.dec_consts(75); uD=C["u"]

def build(name):
    cos={}
    for c in [0,1,6]:
        Dc,wtc=L.coset_rows(c); cos[c]=(Dc.astype(np.int8),wtc.astype(np.int16))
    if name=="n21":
        D,wt=cos[0]; D=D.astype(np.int8); wt=wt.astype(np.int16)
    elif name=="n24new":
        D3=np.array([[-1,-1,1],[0,0,0],[1,1,-1]],dtype=np.int64); w3=np.abs(D3).sum(1)
        chunks=[]; wts=[]
        for y,w_y in zip(D3,w3):
            Dc,wtc=cos[int(y[0])%7]; yy=np.broadcast_to(y.astype(np.int8),(len(Dc),3)).copy()
            chunks.append(np.hstack([yy,Dc])); wts.append(wtc+w_y)
        D=np.vstack(chunks).astype(np.int8); wt=np.concatenate(wts).astype(np.int16)
    elif name=="n30new":
        K9=np.array(lib94.K9,dtype=np.int64)%7
        D9=[]
        for x in range(3**9):
            y=np.empty(9,dtype=np.int64); xx=x
            for j in range(9): y[j]=(xx%3)-1; xx//=3
            if np.all((y@K9.T)%7==0): D9.append(y)
        D9=np.array(D9,dtype=np.int64); w9=np.abs(D9).sum(1)
        chunks=[]; wts=[]
        for y,w_y in zip(D9,w9):
            Dc,wtc=cos[int(y[5])%7]; yy=np.broadcast_to(y.astype(np.int8),(len(Dc),9)).copy()
            chunks.append(np.hstack([yy,Dc])); wts.append(wtc+w_y)
        D=np.vstack(chunks).astype(np.int8); wt=np.concatenate(wts).astype(np.int16)
    # pair reps positive first nonzero
    Di=D.astype(np.int64); nz=Di!=0; first=np.argmax(nz,axis=1); val=Di[np.arange(len(Di)),first]
    keep=val>0; Drep=Di[keep]; wtrep=wt[keep]
    return Drep,wtrep

def rref(M):
    M=np.array(M,dtype=np.int64)%7; rows,cols=M.shape; r=0; piv=[]
    for c in range(cols):
        p=None
        for i in range(r,rows):
            if M[i,c]%7: p=i;break
        if p is None: continue
        M[[r,p]]=M[[p,r]]; M[r]=(M[r]*pow(int(M[r,c]),5,7))%7
        for i in range(rows):
            if i!=r and M[i,c]%7: M[i]=(M[i]-M[i,c]*M[r])%7
        piv.append(c); r+=1
        if r==rows: break
    return M[:r],piv

def coords_in_basis(D,basis):
    # basis rows (d x n); find T s.t. T @ basis = D
    # compute left inverse: solve basis^T? Use RREF of basis to get pivot cols; select pivot columns P where basis[:,P] invertible.
    Rb,piv=rref(basis)
    # basis rows independent; pick first d pivot columns of RREF
    P=piv[:basis.shape[0]]
    Bsub=basis[:,P]%7  # d x d
    # inverse
    aug=np.hstack([Bsub, np.eye(Bsub.shape[0],dtype=np.int64)])%7
    for c in range(Bsub.shape[0]):
        p=None
        for i in range(c,Bsub.shape[0]):
            if aug[i,c]%7: p=i;break
        assert p is not None
        aug[[c,p]]=aug[[p,c]]
        aug[c]=(aug[c]*pow(int(aug[c,c]),5,7))%7
        for i in range(Bsub.shape[0]):
            if i!=c and aug[i,c]%7: aug[i]=(aug[i]-aug[i,c]*aug[c])%7
    Binv=aug[:,Bsub.shape[0]:]%7
    T=(D[:,P]%7)@Binv%7
    # verify T@basis==D
    assert np.array_equal((T@basis)%7, D%7)
    return T

def milp_min(name, maxw=7, ctarget=None, timelimit=30):
    Drep,wtrep=build(name)
    sel=wtrep<=maxw
    Ds=Drep[sel].astype(np.int64); ws=wtrep[sel].astype(int)
    cw=np.bincount(wtrep.astype(int),minlength=100)
    Z=1.0+2.0*sum(float(uD)**w*cc for w,cc in enumerate(cw))
    q=np.array([2*float(uD)**w/Z for w in ws])
    # full W basis from all Drep (greedy independent rows)
    bfull=[]; cur=np.zeros((0,Drep.shape[1]),dtype=np.int64)
    for v in Drep:
        if len(bfull)==0:
            rk=1
        else:
            Rr,pv=rref(np.vstack([cur, v.astype(np.int64)[None,:]]))
            rk=len(Rr)
        if rk>len(bfull):
            bfull.append(v.astype(np.int64)); cur=np.array(bfull,dtype=np.int64)
    d=len(bfull)
    basis=np.array(bfull,dtype=np.int64)
    T=coords_in_basis(Ds,basis)  # m x d
    m=len(Ds)
    # variables: a (d ints 0..6), t_e (m ints), r_e (m cont 0..6), z_e (m binary)
    nv=d+3*m
    # objective r z
    c=np.zeros(nv); c[d+2*m:]=q
    integrality=np.zeros(nv); integrality[:d]=1; integrality[d:d+m]=1; integrality[d+2*m:]=1
    lb=np.zeros(nv); ub=np.full(nv,np.inf)
    ub[:d]=6; ub[d:d+m]=6*m; ub[d+m:d+2*m]=6; ub[d+2*m:]=1
    # constraints: for each e: sum_j T[e,j] a_j -7 t_e - r_e =0
    # r_e -6 z_e <=0 ; -r_e + z_e <=0? r>=z => -r+z<=0
    # sum z >=1
    ncon=3*m+1
    A=lil_matrix((ncon,nv))
    bL=np.full(ncon,-np.inf); bU=np.full(ncon,np.inf)
    for e in range(m):
        for j in range(d):
            if T[e,j]%7: A[e,j]=int(T[e,j])
        A[e,d+e]=-7; A[e,d+m+e]=-1
        bL[e]=0; bU[e]=0
        # r -6z <=0
        A[m+e,d+m+e]=1; A[m+e,d+2*m+e]=-6; bU[m+e]=0
        # -r + z <=0
        A[2*m+e,d+m+e]=-1; A[2*m+e,d+2*m+e]=1; bU[2*m+e]=0
    A[3*m,d+2*m:]=1; bL[3*m]=1; bU[3*m]=np.inf
    cons=LinearConstraint(A.tocsr(),bL,bU)
    t0=time.time()
    res=milp(c=c,integrality=integrality,bounds=Bounds(lb,ub),constraints=cons,
             options={"time_limit":timelimit,"mip_rel_gap":0.0,"presolve":True})
    out=dict(name=name,maxw=maxw,m=m,d=d,status=int(res.status),message=str(res.message)[:200],
             fun=float(res.fun) if res.fun is not None else None,elapsed=time.time()-t0,
             ctarget=ctarget)
    if res.x is not None:
        a=np.rint(res.x[:d]).astype(int)%7
        out["a"]=a.tolist()
        # exact outside mass for a over selected E and full pairs
        vals=(a@T.T)%7
        out["support_E"]=int((vals!=0).sum())
        out["outside_E_float"]=float(q[vals!=0].sum())
        # full D outside mass
        Tall=coords_in_basis(Drep,basis)
        vall=(a@Tall.T)%7
        qall=np.array([2*float(uD)**w/Z for w in wtrep]) if False else None
        # compute Z same; use weights convert
        wS=wtrep.astype(int); qfull=2*float(uD)**np.array(wS)/Z
        out["outside_full"]=float(qfull[vall!=0].sum())
    print(json.dumps(out,indent=1))
    return out

if __name__=="__main__":
    name=sys.argv[1]; maxw=int(sys.argv[2]); tl=int(sys.argv[3]) if len(sys.argv)>3 else 30
    c12=0.068175732940405814
    milp_min(name,maxw,c12,tl)
