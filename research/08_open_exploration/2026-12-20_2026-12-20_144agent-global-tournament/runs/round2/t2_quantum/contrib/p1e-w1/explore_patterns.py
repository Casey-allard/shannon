import itertools, numpy as np
from math import prod

def cycle_adj(n):
    A=np.zeros((n,n),dtype=np.int64)
    for i in range(n):
        A[i,(i+1)%n]=1; A[i,(i-1)%n]=1
    return A

def complement(A):
    n=A.shape[0]; return np.ones((n,n),dtype=np.int64)-np.eye(n,dtype=np.int64)-A

def strong(A,B):
    na,nb=A.shape[0],B.shape[0]
    I_a=np.eye(na,dtype=np.int64); I_b=np.eye(nb,dtype=np.int64)
    return np.kron(A,B)+np.kron(A,I_b)+np.kron(I_a,B)

def disjoint(A,B):
    na,nb=A.shape[0],B.shape[0]
    M=np.zeros((na+nb,na+nb),dtype=np.int64); M[:na,:na]=A; M[na:,na:]=B; return M

def pattern_tensor(N, edges, r):
    # T[v1..vr] = prod_{ab in edges} N[v_a,v_b]
    n=N.shape[0]
    T=np.ones((n,)*r,dtype=np.int64)
    for (a,b) in edges:
        shape=[1]*r; shape[a]=n; shape[b]=n
        T=T*N.reshape(shape)
    return T

def rank_mod(M,p=1000003):
    M=np.array(M,dtype=np.int64)%p
    m,n=M.shape; r=0
    for c in range(n):
        if r>=m: break
        piv=np.flatnonzero(M[r:,c])
        if len(piv)==0: continue
        i=r+piv[0]
        if i!=r: M[[r,i]]=M[[i,r]]
        inv=pow(int(M[r,c]),p-2,p)
        M[r]=(M[r]*inv)%p
        # eliminate below and above
        col=M[:,c].copy()
        for j in range(m):
            if j!=r and col[j]!=0:
                M[j]=(M[j]-col[j]*M[r])%p
        r+=1
    return r

def flatten_rank(T, S, p=1000003):
    r=T.ndim
    S=tuple(sorted(S)); comp=tuple(i for i in range(r) if i not in S)
    M=np.transpose(T, S+comp).reshape(prod(T.shape[i] for i in S), -1)
    return rank_mod(M,p)

if __name__=='__main__':
    graphs={'C5':cycle_adj(5),'C7':cycle_adj(7),'Cbar7':complement(cycle_adj(7)),'Cbar5':complement(cycle_adj(5))}
    # all connected patterns on r=3,4,5 vertices
    for r in [3,4,5]:
        pairs=list(itertools.combinations(range(r),2))
        patterns=[]
        for mask in range(1,1<<len(pairs)):
            E=[pairs[i] for i in range(len(pairs)) if mask>>i&1]
            # connected?
            adj={i:set() for i in range(r)}
            for a,b in E: adj[a].add(b); adj[b].add(a)
            seen={0}; st=[0]
            while st:
                u=st.pop()
                for v in adj[u]:
                    if v not in seen: seen.add(v); st.append(v)
            if len(seen)<r: continue
            # canonical: skip non-isomorphic duplicates by comparing sorted degree seq+ edge count (rough); keep all and dedupe via brute perm for r<=5
            canon=None
            for perm in itertools.permutations(range(r)):
                Em=tuple(sorted(tuple(sorted((perm[a],perm[b]))) for a,b in E))
                if canon is None or Em<canon: canon=Em
            patterns.append((canon,E))
        # dedupe
        uniq={}
        for canon,E in patterns:
            if canon not in uniq: uniq[canon]=E
        print(f'=== r={r}: {len(uniq)} connected patterns ===')
        for canon,E in sorted(uniq.items()):
            row=[]
            for gname,A in graphs.items():
                N=A+np.eye(A.shape[0],dtype=np.int64)
                T=pattern_tensor(N,E,r)
                ranks={}
                # representative partitions up to complement: subsets containing 0
                for size in range(1,r//2+1):
                    for S in itertools.combinations(range(r),size):
                        if 0 not in S: continue
                        ranks[''.join(map(str,S))]=flatten_rank(T,S)
                row.append((gname,ranks))
            # print pattern + C7 ranks + values
            C5=dict(row)['C5']; C7=dict(row)['C7']; Cb7=dict(row)['Cbar7']
            print(f'  E={E}: C5={C5} C7={C7} Cbar7={Cb7}')
