import numpy as np, itertools, math, sys, warnings, time
warnings.filterwarnings('ignore')
from scipy.spatial import ConvexHull, HalfspaceIntersection
sys.path.insert(0,'/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/pod2_vrana')
import graphlib as gl

def w_of(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.diag(np.linalg.matrix_power(N,4)); c5=np.diag(np.linalg.matrix_power(N,5))
    return (c4**3)*(c5**(-2.23))

G={'K2':gl.clique_graph(2),'K1':gl.empty_graph(1),'P3':gl.path(3),'P4':gl.path(4),'C4':gl.cycle(4),'C5':gl.cycle(5),'P5':gl.path(5),'P6':gl.path(6),'C7':gl.cycle(7),'Cbar7':gl.complement(gl.cycle(7)),'C9':gl.cycle(9),'Pet':gl.petersen(),'Cbar5':gl.complement(gl.cycle(5))}

def qstab_vertices(A,w):
    n=A.shape[0]
    V=[np.zeros(n)]
    for K in gl.maximal_cliques(A):
        if len(K)==0: continue
        x=np.zeros(n)
        for v in K: x[v]=w[v]
        V.append(x)
    V=np.array(V)
    return V

def cone_hr(A,w):
    n=A.shape[0]
    Vq=qstab_vertices(A,w)
    # dedupe
    Vq=np.unique(np.round(Vq,12),axis=0)
    if n==1:
        # 1D segment 0..w0
        rows=np.array([[1.0]]); rhs=np.array([w[0]])
    else:
        hull=ConvexHull(Vq)
        eqs=hull.equations  # a.x+b<=0
        rows=eqs[:,:-1]; rhs=-eqs[:,-1]
        # normalize rows
        norms=np.linalg.norm(rows,axis=1)
        rows=rows/norms[:,None]; rhs=rhs/norms
    # STAB constraints: maximal independent sets
    for I in gl.maximal_cliques(gl.complement(A)):
        if len(I)==0: continue
        r=np.zeros(n); r[list(I)]=1.0
        rows=np.vstack([rows,r]); rhs=np.append(rhs,1.0)
    return rows, rhs, Vq

def cone_vertices(A,w):
    n=A.shape[0]
    rows,rhs,Vq=cone_hr(A,w)
    hs=np.hstack([rows,-rhs[:,None]])
    # interior point: small uniform scaled to be strictly interior
    x0=np.full(n, 1e-4)
    # ensure strictly inside STAB and hull; shrink if needed
    while np.any(rows@x0>=rhs-1e-9) and np.min(x0)>1e-12:
        x0=x0*0.5
    if n==1:
        return np.array([[0.0],[min(rhs[0],1.0)]])
    inter=HalfspaceIntersection(hs,x0)
    V=np.unique(np.round(inter.intersections,10),axis=0)
    V=V[np.all(V>=-1e-8,axis=1)]
    V=V[np.all(V@rows.T<=rhs+1e-7,axis=1)]
    return V

if __name__=='__main__':
    V={}
    for k in G:
        t=time.time(); w=w_of(G[k]); v=cone_vertices(G[k],w); V[k]=v
        print(k,'n',G[k].shape[0],'verts',len(v),'time',round(time.time()-t,2),flush=True)

def max_indep_weight_enum(P, weights):
    # max weight independent set via MILP (hiGHS) robust
    from scipy.optimize import milp, LinearConstraint, Bounds
    from scipy.sparse import lil_matrix
    n=P.shape[0]; edges=gl.edge_list(P)
    M=lil_matrix((len(edges),n))
    for k,(i,j) in enumerate(edges): M[k,i]=1; M[k,j]=1
    res=milp(-weights,integrality=np.ones(n),bounds=Bounds(0,1),constraints=LinearConstraint(M.tocsr(),-np.inf,1.0))
    return float(-res.fun)

def check_pair(gn,hn, enumerate_MIS=True):
    A=G[gn]; B=G[hn]; wA=w_of(A); wB=w_of(B)
    VA=V.get(gn) if 'V' in globals() else cone_vertices(A,wA)
    VB=V.get(hn) if 'V' in globals() else cone_vertices(B,wB)
    P=gl.strong_product(A,B); nB=B.shape[0]
    MIS=gl.maximal_cliques(gl.complement(P))
    print('pair',gn,hn,'verts',len(VA),len(VB),'MIS',len(MIS),flush=True)
    t=time.time(); worst=0.0; best=None
    for cnt,I in enumerate(MIS):
        arr=np.array(I); ii=arr//nB; jj=arr%nB
        # score matrix over vertex pairs
        S=(VA[:,ii]@VB[:,jj].T)
        m=float(S.max())
        if m>worst:
            worst=m
            if m>1+1e-7:
                ij=np.unravel_index(np.argmax(S),S.shape)
                best=(I,VA[ij[0]],VB[ij[1]])
                print(' VIOLATION',m,'I',I); print(' b',VA[ij[0]]); print(' c',VB[ij[1]]); break
        if cnt%30000==0 and cnt: print('  ',cnt,'worst',worst,'t',round(time.time()-t,1),flush=True)
    print('RESULT',gn,hn,'worst',worst,'t',round(time.time()-t,1),'found',best is not None,flush=True)
    return worst,best

if __name__=='__main__':
    # test pairs of cycles first
    for gn,hn in [('C5','C7'),('C5','Cbar7'),('C4','C7'),('C7','Cbar7'),('Cbar7','Cbar7'),('C5','P3'),('P3','P3'),('C7','P3'),('P6','C5'),('P6','P6')]:
        check_pair(gn,hn)
