from fractions import Fraction as F
from itertools import combinations

def solve_linear(M, b):
    """Solve M x = b over Fraction. M list of lists, b list. Return x or None if singular."""
    n=len(M)
    A=[[F(M[i][j]) for j in range(n)]+[F(b[i])] for i in range(n)]
    for col in range(n):
        piv=None
        for r in range(col,n):
            if A[r][col]!=0:
                piv=r; break
        if piv is None:
            return None
        A[col],A[piv]=A[piv],A[col]
        pv=A[col][col]
        A[col]=[v/pv for v in A[col]]
        for r in range(n):
            if r!=col and A[r][col]!=0:
                f=A[r][col]
                A[r]=[A[r][j]-f*A[col][j] for j in range(n+1)]
    return [A[i][n] for i in range(n)]

def kkt_candidate(Msub, rad, idxs):
    """Solve [Msub, -1; 1^T, 0][x;lam]=[0;1]. Return (x, lam) or None."""
    k=len(idxs)
    K=[[F(0)]*(k+1) for _ in range(k+1)]
    for a in range(k):
        for b in range(k):
            K[a][b]=F(Msub[a][b])
        K[a][k]=F(-1)
    for b in range(k):
        K[k][b]=F(1)
    rhs=[F(0)]*k+[F(1)]
    sol=solve_linear(K,rhs)
    if sol is None: return None
    return sol[:k], sol[k]

def q_exact_support(A, t=F(4,7), verbose=False):
    """Exact min of x^T(I+tA)x over simplex via KKT support enumeration (assumes nonsingular KKT)."""
    n=len(A)
    M=[[F(1) if i==j else (t if A[i][j] else F(0)) for j in range(n)] for i in range(n)]
    best=None; bestx=None; bestS=None; singular=0
    for k in range(1,n+1):
        for S in combinations(range(n),k):
            Msub=[[M[i][j] for j in S] for i in S]
            rc=kkt_candidate(Msub,A,S)
            if rc is None:
                singular+=1; continue
            xS,lam=rc
            if any(x<=0 for x in xS): continue
            # dual feasibility outside
            ok=True
            for j in range(n):
                if j in S: continue
                mj=sum(M[j][S[i]]*xS[i] for i in range(k))
                if mj < lam:
                    ok=False; break
            if not ok: continue
            if best is None or lam < best:
                best=lam; bestx=[F(0)]*n
                for i,v in zip(S,xS): bestx[i]=v
                bestS=S
    return best,bestx,bestS,singular

def graph_cycle(n):
    A=[[False]*n for _ in range(n)]
    for i in range(n):
        A[i][(i+1)%n]=A[(i+1)%n][i]=True
    return A

def graph_complement(A):
    n=len(A); return [[False if i==j else not A[i][j] for j in range(n)] for i in range(n)]

def graph_path(n):
    A=[[False]*n for _ in range(n)]
    for i in range(n-1): A[i][i+1]=A[i+1][i]=True
    return A

def strong(A,B):
    n=len(A); m=len(B); N=n*m
    C=[[False]*N for _ in range(N)]
    for i in range(n):
      for j in range(n):
        for k in range(m):
          for l in range(m):
            if i==j and k==l: continue
            if (i==j or A[i][j]) and (k==l or B[k][l]):
                C[i*m+k][j*m+l]=True
    return C

def petersen():
    n=10; A=[[False]*n for _ in range(n)]
    for i in range(5):
        for (u,v) in [(i,(i+1)%5),(5+i,5+(i+2)%5),(i,5+i)]:
            A[u][v]=A[v][u]=True
    return A

if __name__=="__main__":
    import sys
    graphs={"C5":graph_cycle(5),"C7":graph_cycle(7),"Cbar7":graph_complement(graph_cycle(7)),"C4":graph_cycle(4),"P3":graph_path(3),"P6":graph_path(6),"Pet":petersen()}
    for name,A in graphs.items():
        q,x,S,sing=q_exact_support(A)
        print(name,"q=",q,float(q),"1/q=",float(1/q), "support=",S,"sing=",sing)
        print("   x=",x)
