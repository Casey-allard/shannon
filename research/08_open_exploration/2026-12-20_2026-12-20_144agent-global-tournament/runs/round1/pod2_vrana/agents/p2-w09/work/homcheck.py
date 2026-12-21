import numpy as np, sys

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=True; A[i,(i-1)%n]=True
    return A
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def complement(A):
    C=~A.copy(); np.fill_diagonal(C,False); return C
def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    M=np.kron(A|np.eye(n,dtype=bool), B|np.eye(m,dtype=bool)); np.fill_diagonal(M,False); return M
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A

def has_hom(S,T,node_limit=2_000_000):
    """Existence of graph homomorphism S -> T (adjacency preserving). Backtracking with forward checking."""
    ns,nt=S.shape[0],T.shape[0]
    # neighbor lists
    Snbr=[np.flatnonzero(S[i]).tolist() for i in range(ns)]
    # allowed colors bitmask for each src vertex
    allmask=(1<<nt)-1
    # precompute neighborhood masks in T
    Tmask=[0]*nt
    for c in range(nt):
        m=0
        for d in range(nt):
            if T[c,d]: m|=1<<d
        Tmask[c]=m
    allowed=[allmask]*ns
    # if S has loopless, no self constraint; isolated vertices map anywhere
    assignment=[-1]*ns
    nodes=[0]
    def propagate_allowed():
        changed=True
        while changed:
            changed=False
            for v in range(ns):
                if assignment[v]>=0: continue
                # allowed[v] must be subset of union over neighbors u: (Tmask[color] for colors allowed to u)
                if Snbr[v]:
                    ok=0
                    for u in Snbr[v]:
                        if assignment[u]>=0:
                            ok|=Tmask[assignment[u]]
                        else:
                            # colors c for u such that c's neighbor set intersects allowed[v]? Actually constraint: exists color d for u adjacent to c
                            au=allowed[u]
                            for c in range(nt):
                                if (Tmask[c]&au): ok|=1<<c
                    new=allowed[v]&ok
                    if new!=allowed[v]:
                        if new==0: return False
                        allowed[v]=new; changed=True
        return True
    def rec(depth):
        nodes[0]+=1
        if nodes[0]>node_limit: raise RuntimeError("node limit")
        if depth==ns: return True
        # MRV
        v=-1; best=10**9
        for i in range(ns):
            if assignment[i]<0:
                m=allowed[i]
                if m==0: return False
                bc=m.bit_count()
                if bc<best: best=bc; v=i
                if bc==1: break
        m=allowed[v]
        # order colors
        colors=[c for c in range(nt) if m>>c&1]
        for c in colors:
            saved=allowed[:]
            assignment[v]=c
            ok=True
            for u in Snbr[v]:
                if assignment[u]>=0:
                    if not T[c,assignment[u]]: ok=False; break
                else:
                    new=allowed[u]&Tmask[c]
                    if new==0: ok=False; break
                    allowed[u]=new
            if ok and propagate_allowed() and rec(depth+1):
                return True
            assignment[v]=-1
            allowed[:]=saved
        return False
    return rec(0)

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); Cb7=complement(C7); C9=cycle(9); Pet=petersen()
    graphs={'C5':C5,'C7':C7,'Cb7':Cb7,'C9':C9,'Pet':Pet,'P6':path(6)}
    graphs['C5sq']=strong(C5,C5)
    graphs['C7sq']=strong(C7,C7)
    graphs['C7xCb7']=strong(C7,Cb7)
    # test hom in co-order: H <= G iff hom(complement(H), complement(G))
    names=list(graphs)
    for H in names:
        for G in names:
            if H==G: continue
            try:
                res=has_hom(complement(graphs[H]), complement(graphs[G]), node_limit=300_000)
            except RuntimeError:
                print(f"{H:8s} <= {G:8s} : TIMEOUT"); continue
            if res: print(f"{H:8s} <= {G:8s} : YES")
