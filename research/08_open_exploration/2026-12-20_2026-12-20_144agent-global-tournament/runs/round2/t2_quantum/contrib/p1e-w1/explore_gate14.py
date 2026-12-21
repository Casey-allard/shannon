import json, itertools, numpy as np
from fractions import Fraction
from explore_patterns import cycle_adj, complement, strong, disjoint, pattern_tensor, rank_mod

def Kbar(m): return np.zeros((m,m),dtype=np.int64)
def path(n):
    A=np.zeros((n,n),dtype=np.int64)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=1
    return A
def petersen():
    V=list(itertools.combinations(range(5),2)); n=len(V)
    A=np.zeros((n,n),dtype=np.int64)
    for i in range(n):
        for j in range(n):
            if i!=j and set(V[i]).isdisjoint(V[j]): A[i,j]=1
    return A
C5=cycle_adj(5); C7=cycle_adj(7); Cb7=complement(C7)
G={
 'Kbar_2':Kbar(2),'Kbar_3':Kbar(3),'Kbar_4':Kbar(4),
 'P3':path(3),'C4':cycle_adj(4),'P6':path(6),'C9':cycle_adj(9),'Pet':petersen(),
 'C5':C5,'C7':C7,'Cbar7':Cb7,
 'C5_sq':strong(C5,C5),'C7_sq':strong(C7,C7),'C7_x_Cbar7':strong(C7,Cb7),
}
def rank_q(A):
    A=[[Fraction(int(x)) for x in row] for row in A]
    m=len(A); n=len(A[0]); r=0
    for c in range(n):
        if r>=m: break
        piv=None
        for i in range(r,m):
            if A[i][c]!=0: piv=i; break
        if piv is None: continue
        A[r],A[piv]=A[piv],A[r]
        pv=A[r][c]
        A[r]=[x/pv for x in A[r]]
        for i in range(m):
            if i!=r and A[i][c]!=0:
                f=A[i][c]
                A[i]=[a-f*b for a,b in zip(A[i],A[r])]
        r+=1
    return r

print('=== flattening rank values for P3-pattern tensor, party 0 vs rest (mod p) and exact ===')
vals={}
for name,A in G.items():
    n=A.shape[0]; N=A+np.eye(n,dtype=np.int64)
    T=pattern_tensor(N,[(0,1),(0,2)],3)  # star P3: center 0, leaves 1,2
    M=T.reshape(n,n*n)
    rp=rank_mod(M,1000003)
    rq=rank_q(N) if n<=10 else None
    vals[name]=rp
    print(f'{name:12s} n={n:2d} rank(N) exact={rq} flatten_rank_modp={rp} row_degree={int((M!=0).sum(axis=1).max())}')
print(json.dumps(vals))
# determinants det(N) for small graphs
def det_bareiss(M):
    A=[list(map(int,row)) for row in M]; n=len(A); sign=1; prev=1
    for k in range(n-1):
        if A[k][k]==0:
            piv=None
            for i in range(k+1,n):
                if A[i][k]!=0: piv=i; break
            if piv is None: return 0
            A[k],A[piv]=A[piv],A[k]; sign=-sign
        for i in range(k+1,n):
            for j in range(k+1,n):
                A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])//prev
        prev=A[k][k]
    return sign*A[n-1][n-1]
for nm in ['C5','C7','Cbar7','C9','Pet','P6','P3','C4']:
    A=G[nm]; N=A+np.eye(A.shape[0],dtype=np.int64)
    print('det N_'+nm+' =',det_bareiss(N))
# explicit hom C7 -> C5 and embedding C5 -> Cbar7
def hom_exists(A,B):
    na,nb=A.shape[0],B.shape[0]
    edges=[(i,j) for i in range(na) for j in range(i+1,na) if A[i,j]]
    for f in itertools.product(range(nb),repeat=na):
        if all(B[f[i],f[j]] for i,j in edges): return f
    return None
h=hom_exists(C7,C5); print('hom C7->C5:',h)
h2=hom_exists(C5,Cb7); print('hom C5->Cbar7:',h2)
h3=hom_exists(C5,C7); print('hom C5->C7:',h3)
h4=hom_exists(C7,Cb7); print('hom C7->Cbar7:',h4)
# check co-order claims: Cbar7 <= co C5 iff hom C7->C5 ; C5 <= co C7 iff hom C5->Cbar7
print('Cbar7 =',vals['Cbar7'],'C5 =',vals['C5'],'C7 =',vals['C7'])
