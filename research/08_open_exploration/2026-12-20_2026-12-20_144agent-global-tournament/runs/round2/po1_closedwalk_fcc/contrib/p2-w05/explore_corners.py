import numpy as np, math, time
from scipy.spatial import HalfspaceIntersection
from scipy.optimize import linprog

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=A[i,(i-1)%n]=True
    return A
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A
def complement(A):
    C=(~A).copy(); np.fill_diagonal(C,False); return C
def maximal_cliques(A):
    n=A.shape[0]; nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    out=[]
    def bk(R,P,X):
        if not P and not X:
            out.append(tuple(i for i in range(n) if R>>i&1)); return
        ux=P|X; bu=-1; bc=-1; u=ux
        while u:
            b=u&-u; v=b.bit_length()-1; cnt=(P&nbr[v]).bit_count()
            if cnt>bc: bc,bu=cnt,v
            u&=~b
        cand=P&~nbr[bu] if bu>=0 else P
        while cand:
            b=cand&-cand; v=b.bit_length()-1
            bk(R|b,P&nbr[v],X&nbr[v]); P&=~b; X|=b; cand&=~b
    bk(0,(1<<n)-1,0); return out

def max_indep_sets(A):
    # maximal independent sets = maximal cliques of complement
    return [C for C in maximal_cliques(complement(A)) if C]

def qstab_vertices(A):
    n=A.shape[0]
    cliques=[C for C in maximal_cliques(A) if C]
    # constraints: -x_i <=0 ; sum_{i in C} x_i <=1
    hs=[]
    for i in range(n):
        row=np.zeros(n); row[i]=-1.0; hs.append(np.concatenate([row,[0.0]]))
    for C in cliques:
        row=np.zeros(n); row[list(C)]=1.0; hs.append(np.concatenate([row,[-1.0]]))
    hs=np.array(hs)
    interior=np.full(n, 1.0/(2.0*(max(len(c) for c in cliques) if cliques else 1)))
    inter=HalfspaceIntersection(hs, interior)
    return inter.intersections, cliques

def closed_walk_weights(A):
    n=A.shape[0]; N=A.astype(float)+np.eye(n)
    c4=np.diag(np.linalg.matrix_power(N,4)).round(9)
    c5=np.diag(np.linalg.matrix_power(N,5)).round(9)
    return c4**3*c5**(-2.23)

def c_corner_vertices(A):
    n=A.shape[0]; w=closed_walk_weights(A)
    qverts,cliques=qstab_vertices(A)
    mis=max_indep_sets(A)
    # C(G) in b variables: b>=0; b(I)<=1; for each q in QSTAB vertices: sum_v q_v b_v/w_v <=1
    hs=[]
    for i in range(n):
        row=np.zeros(n); row[i]=-1.0; hs.append(np.concatenate([row,[0.0]]))
    for I in mis:
        row=np.zeros(n); row[list(I)]=1.0; hs.append(np.concatenate([row,[-1.0]]))
    for q in qverts:
        row=q/w
        if np.linalg.norm(row)>1e-12:
            hs.append(np.concatenate([row,[-1.0]]))
    hs=np.array(hs)
    # interior point for C(G): small uniform b; need b(I)<=1 and q·(b/w)<=1; radius small
    interior=np.full(n, 1e-4*float(np.min(w)))
    inter=HalfspaceIntersection(hs, interior)
    return inter.intersections, w, qverts, mis

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb7=complement(C7)
    graphs={'C5':C5,'C7':C7,'Cbar7':Cb7,'P6':path(6),'C9':cycle(9),'Pet':petersen()}
    for name,A in graphs.items():
        t=time.time()
        qv,cliques=qstab_vertices(A)
        print(f"{name}: n={A.shape[0]} maxcliques={len(cliques)} QSTAB vertices={len(qv)} ({time.time()-t:.2f}s)")
        t=time.time()
        verts,w,qv2,mis=c_corner_vertices(A)
        rmax=verts.min(axis=1).max()
        print(f"   C(G) vertices={len(verts)} max min_v b_v={rmax:.9f} phi={1/rmax:.9f} w={w} ({time.time()-t:.2f}s)")
