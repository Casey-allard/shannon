import itertools, numpy as np, math
from explore_patterns import cycle_adj, complement, pattern_tensor

def raw_quantum(T):
    T=np.asarray(T,dtype=float); r=T.ndim
    norm2=(T*T).sum(); Hs=[]
    for j in range(r):
        M=np.moveaxis(T,j,0).reshape(T.shape[j],-1)
        rho=(M@M.T)/norm2
        ev=np.linalg.eigvalsh(rho); ev=ev[ev>1e-12]
        Hs.append(float(-(ev*np.log2(ev)).sum()))
    return 2**((sum(Hs)/r)), Hs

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

graphs={'C5':cycle_adj(5),'C7':cycle_adj(7),'Cbar7':complement(cycle_adj(7))}
print('vartheta(C7)=3.3176672073940954')
for r in [3,4,5]:
    pats=connected_patterns(r)
    print(f'=== r={r}, {len(pats)} connected patterns ===')
    nbelow=0; ntot=0; worst=99
    for E in pats:
        vals={}
        for gname,A in graphs.items():
            N=A+np.eye(A.shape[0],dtype=np.int64)
            T=pattern_tensor(N,E,r)
            v,H=raw_quantum(T); vals[gname]=v
        flag='BELOW' if vals['C7']<=3.3176672073940954 else ''
        if vals['C7']<=3.3176672073940954: nbelow+=1
        worst=min(worst,vals['C7']); ntot+=1
        print(f'  E={E}: C5={vals["C5"]:.4f} C7={vals["C7"]:.4f} Cbar7={vals["Cbar7"]:.4f} {flag}')
    print(f'  summary r={r}: patterns with raw C7<=vartheta: {nbelow}/{ntot}; min raw C7={worst:.4f}')
