import numpy as np, cvxpy as cp, math
from scipy.optimize import milp, LinearConstraint, Bounds

c_par=0.30685
c0=1/(7*math.cos(math.pi/7)/(1+math.cos(math.pi/7)))

def cycle(n):
    A=np.zeros((n,n),dtype=int)
    for i in range(n): A[i,(i+1)%n]=A[(i+1)%n,i]=1
    return A
def complement(A):
    n=len(A); B=1-A-np.eye(n,dtype=int); np.fill_diagonal(B,0); return B
def strong(A,B):
    na,nb=len(A),len(B); S=np.kron(A,np.eye(nb,dtype=int))+np.kron(np.eye(na,dtype=int),B)+np.kron(A,B); np.fill_diagonal(S,0); return (S>0).astype(int)
def path(n):
    A=np.zeros((n,n),dtype=int)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=1
    return A

def petersen():
    A=np.zeros((10,10),dtype=int)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=1
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=1
    for i in range(5): A[i,5+i]=A[5+i,i]=1
    return A

A5=cycle(5); B5=complement(A5)
A7=cycle(7); B7=complement(A7)
A9=cycle(9); B9=complement(A9)
Pet=petersen(); Petb=complement(Pet)
P6=path(6); P6b=complement(P6)
GRAPHS={'C5':A5,'C7':A7,'Cbar7':B7,'C9':A9,'Pet':Pet,'P6':P6}
# body descriptors: ('theta', H) means C(G)=TH(H) (H intended bar G); special 'C7','Cbar7'
BODY={'C5':('theta',B5),'C7':('C7',None),'Cbar7':('Cbar7',None),'C9':('theta',B9),'Pet':('theta',Petb),'P6':('theta',P6b)}

def _theta_sdp(w,H,sumbound=None, sumobj=False):
    w=np.asarray(w,float); N=len(H)
    edges=[(i,j) for i in range(N) for j in range(i+1,N) if H[i,j]]
    X=cp.Variable((N+1,N+1),symmetric=True); a=cp.diag(X)[1:]
    cons=[X>>0,X[0,0]==1.0,X[0,1:]==a,a>=0]
    if edges:
        ii=[i+1 for i,j in edges]; jj=[j+1 for i,j in edges]; cons.append(X[ii,jj]==0)
    if sumbound is not None: cons.append(cp.sum(a)<=sumbound)
    prob=cp.Problem(cp.Maximize(w@a),cons); prob.solve(solver=cp.CLARABEL)
    if prob.status not in ('optimal','optimal_inaccurate'):
        raise RuntimeError('sdp '+str(prob.status))
    return float(prob.value), np.array(a.value,dtype=float).ravel()

_cache={}
def theta_support(w,H,sumbound=None):
    # no cache to avoid memory; optional
    return _theta_sdp(w,H,sumbound)

def support(w, bodyname):
    kind,H=BODY[bodyname]
    w=np.maximum(np.asarray(w,float),0.0)
    if kind=='theta':
        return theta_support(w,H)
    if kind=='C7':
        val,a=theta_support(w,B7)
        apex=c_par*float(w.sum())
        if apex>val:
            return apex, c_par*np.ones(7)
        return val,a
    if kind=='Cbar7':
        return theta_support(w,A7,sumbound=1.0/c_par)
    raise ValueError(bodyname)

def mwis(A,w,tl=5.0):
    N=len(A); w=np.asarray(w,float)
    edges=[(i,j) for i in range(N) for j in range(i+1,N) if A[i,j]]
    M=np.zeros((len(edges),N))
    for r,(i,j) in enumerate(edges): M[r,i]=1;M[r,j]=1
    res=milp(c=-w, integrality=np.ones(N), bounds=Bounds(0,1), constraints=LinearConstraint(M,-np.inf,np.ones(len(edges))), options={'time_limit':tl})
    if res.x is None:
        return 0.0, np.zeros(N,dtype=int), res
    x=np.rint(res.x).astype(int)
    return float(w@x), x, res

def search_pair(g,h,n_restarts=10,iters=30,seed=0,verbose=False):
    G=GRAPHS[g]; H=GRAPHS[h]; S=strong(G,H); nG,nH=len(G),len(H)
    rng=np.random.default_rng(seed)
    best=(0.0,None)
    for r in range(n_restarts):
        # random initial b via random weight support, random b' similarly or uniform
        wg=rng.random(nG); wh=rng.random(nH)
        if r==0:
            wg=np.ones(nG); wh=np.ones(nH)
        _,b=support(wg,g); _,bp=support(wh,h)
        I=None; val=0.0
        for it in range(iters):
            W=(b[:,None]*bp[None,:]).ravel()
            mw,Ii,_=mwis(S,W)
            if mw<=val+1e-12 and I is not None:
                # converged wrt I given weights: still could optimize b,bp for current I
                break
            I=Ii; val=mw
            # optimize b for fixed I,bp
            wp=(I.reshape(nG,nH).T@b)  # coefficient of bp_j = sum_i M_ij b_i
            # optimize b: coeff of b_i = sum_j M_ij bp_j
            wb=I.reshape(nG,nH)@bp
            _,b=support(wb,g)
            _,bp=support(wp,h)
            val=float(W@I) if False else float(b@(I.reshape(nG,nH)@bp))
        # final re-MWIS
        W=(b[:,None]*bp[None,:]).ravel()
        mw,Ii,_=mwis(S,W)
        if mw>val:
            val=mw; I=Ii
        if val>best[0]:
            best=(val,(b.copy(),bp.copy(),I.copy() if I is not None else None))
            if verbose: print(' pair',g,h,'restart',r,'val',val)
    return best

if __name__=='__main__':
    import sys,time
    pairs=[('C5','C5')]
    if len(sys.argv)>1: pairs=[tuple(x.split('x')) for x in sys.argv[1:]]
    for g,h in pairs:
        t=time.time(); out=search_pair(g,h,8,20,seed=1,verbose=True)
        print(g,h,'BEST',out[0],'time',time.time()-t)
        if out[1]:
            b,bp,I=out[1]; print(' b',b); print(' bp',bp); print(' Isize',I.sum(),'I',np.where(I>0)[0].tolist())
