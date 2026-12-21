import itertools, numpy as np, math
from explore_patterns import cycle_adj, complement, pattern_tensor

def raw_quantum(T):
    # F_raw(I)=2^{(1/r) sum_j H(rho_j)} with rho_j normalized reduced density matrix (bits)
    T=np.asarray(T,dtype=float); r=T.ndim
    norm2=(T*T).sum()
    Hs=[]
    for j in range(r):
        # move axis j to front, reshape
        M=np.moveaxis(T,j,0).reshape(T.shape[j],-1)
        rho=(M@M.T)/norm2
        ev=np.linalg.eigvalsh(rho)
        ev=ev[ev>1e-14]
        H=float(-(ev*np.log2(ev)).sum())
        Hs.append(H)
    return 2**((sum(Hs)/r)), Hs, norm2

graphs={'C5':cycle_adj(5),'C7':cycle_adj(7),'Cbar7':complement(cycle_adj(7))}
patterns={'star/P3':[(0,1),(0,2)],'triangle K3':[(0,1),(0,2),(1,2)],'P3path':[(0,1),(1,2)]}
print("vartheta(C7)=3.3176672073940954; sqrt5=2.23606797749979")
for gname,A in graphs.items():
    N=A+np.eye(A.shape[0],dtype=np.int64)
    print('===',gname,'N regular? rowsums=',set(N.sum(axis=1).tolist()))
    for pname,E in patterns.items():
        T=pattern_tensor(N,E,3)
        val,Hs,n2=raw_quantum(T)
        print(f'  {pname}: |support|={int(n2)} rawF={val:.6f} H={["%.4f"%h for h in Hs]}')
