import itertools, numpy as np, math
from fractions import Fraction
from explore_patterns import cycle_adj, complement, pattern_tensor

VARTH=3.3176672073940954
def gersh_bound(T):
    """Rigorous lower bound F_raw >= prod_j (||T||^2 / rowsum_max(M_j M_j^T))^(1/r) using lambda_max <= max rowsum."""
    T=np.asarray(T,dtype=np.int64); r=T.ndim
    n2=int((T*T).sum()); prod=Fraction(1)
    for j in range(r):
        M=np.moveaxis(T,j,0).reshape(T.shape[j],-1).astype(np.int64)
        G=M@M.T
        rowsums=G.sum(axis=1)
        rmax=int(rowsums.max())
        # lambda_max(rho_j)=lambda_max(G)/n2 <= rmax/n2, H_j >= log2(n2/rmax)
        prod*=Fraction(n2,rmax)
    # bound = prod**(1/r) ; compare prod > varth**r
    return prod, (float(prod))**(1.0/r)

def connected_patterns(r):
    pairs=list(itertools.combinations(range(r),2)); uniq={}
    for mask in range(1,1<<len(pairs)):
        E=[pairs[i] for i in range(len(pairs)) if mask>>i&1]
        adj={i:set() for i in range(r)}
        for a,b in E: adj[a].add(b); adj[b].add(a)
        seen={0}; st=[0]
        while st:
            u=st.pop()
            for v in adj[u]:
                if v not in seen: seen.add(v); st.append(v)
        if len(seen)<r: continue
        canon=min(tuple(sorted(tuple(sorted((p[a],p[b]))) for a,b in E)) for p in itertools.permutations(range(r)))
        if canon not in uniq: uniq[canon]=canon
    return [list(c) for c in sorted(uniq)]

for gname,A in [('C7',cycle_adj(7))]:
    N=A+np.eye(7,dtype=np.int64)
    for r in [3,4,5]:
        pats=connected_patterns(r)
        below=0; vals=[]
        for E in pats:
            T=pattern_tensor(N,E,r)
            prod,bound=gersh_bound(T)
            vals.append(bound)
            if not (prod > Fraction(VARTH)**r): below+=1
        print(f'C7 r={r}: patterns={len(pats)} Gershgorin-bound below vartheta: {below}; min bound={min(vals):.6f}; max={max(vals):.6f}')
