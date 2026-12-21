import itertools, numpy as np, math
from fractions import Fraction
from explore_patterns import cycle_adj, complement, pattern_tensor

VARTH=3.3176672073940954
def renyi2_bound(T):
    """Exact rational lower bound: H(rho)>=H2(rho)=-log2 Tr(rho^2); F_raw >= prod_j (n2^2 / Tr(G_j^2))^(1/r)."""
    T=np.asarray(T,dtype=np.int64); r=T.ndim
    n2=int((T*T).sum()); prod=Fraction(1); details=[]
    for j in range(r):
        M=np.moveaxis(T,j,0).reshape(T.shape[j],-1).astype(np.int64)
        G=M@M.T
        trG2=int((G*G).sum())
        prod*=Fraction(n2*n2,trG2)
        details.append((float(n2*n2/trG2), float(n2/max(1,int(G.sum(axis=1).max())))))
    return prod, details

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

for gname,A in [('C7',cycle_adj(7)),('C5',cycle_adj(5)),('Cbar7',complement(cycle_adj(7)))]:
    N=A+np.eye(A.shape[0],dtype=np.int64)
    for r in [3,4,5]:
        pats=connected_patterns(r)
        below=0; vals=[]
        for E in pats:
            T=pattern_tensor(N,E,r)
            prod,det=renyi2_bound(T)
            bound=float(prod)**(1.0/r)
            vals.append(bound)
            if not (prod > Fraction(VARTH)**r): below+=1
        print(f'{gname} r={r}: patterns={len(pats)} exact-Renyi2 bound below vartheta: {below}; min bound={min(vals):.6f}; max={max(vals):.6f}')
