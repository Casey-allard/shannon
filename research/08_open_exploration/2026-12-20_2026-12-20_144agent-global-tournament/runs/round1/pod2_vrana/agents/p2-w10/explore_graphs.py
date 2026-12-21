import sys, itertools, math
sys.path.insert(0, '../../shared')
import numpy as np
import graphlib as gl

G = gl.gate_graphs()

def induced_odd_cycles(A, lengths=(5,7,9)):
    """Find induced cycles of given lengths modulo dihedral symmetry, return (vertices tuple)."""
    n=A.shape[0]
    nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    found={L:set() for L in lengths}
    def is_induced_cycle(cyc):
        L=len(cyc)
        s=set(cyc)
        # edges exactly cycle consecutive
        for idx,u in enumerate(cyc):
            v=cyc[(idx+1)%L]
            if not A[u,v]: return False
        for i in range(L):
            for j in range(i+1,L):
                adj = A[cyc[i],cyc[j]]
                consecutive = (j==i+1) or (i==0 and j==L-1)
                if adj != consecutive: return False
        return True
    for L in lengths:
        if L>n: continue
        # brute DFS for small graphs
        for start in range(n):
            stack=[(start,[start])]
            while stack:
                v,path=stack.pop()
                if len(path)==L:
                    if A[v,start] and is_induced_cycle(path):
                        # canonical form under dihedral
                        cyc=path
                        rots=[]
                        for r in range(L):
                            c=cyc[r:]+cyc[:r]
                            rots.append(tuple(c)); rots.append(tuple([c[0]]+list(reversed(c[1:]))))
                        found[L].add(min(rots))
                    continue
                if len(path)>=L: continue
                cand = nbr[v] & ~sum(1<<u for u in path)
                x=cand
                while x:
                    b=x&-x; u=b.bit_length()-1; x&=~b
                    if u<start: continue
                    stack.append((u,path+[u]))
    return found

for name,A in G.items():
    n=A.shape[0]
    cl=gl.maximal_cliques(A)
    sizes={}
    for c in cl: sizes[len(c)]=sizes.get(len(c),0)+1
    holes = induced_odd_cycles(A, (5,7,9)) if n<=25 else None
    hs = {L:len(v) for L,v in holes.items()} if holes is not None else None
    print(f"{name:12s} n={n:3d} edges={int(A.sum()//2):3d} omega={gl.omega_exact(A) if n<=30 else '?':>3} alpha={gl.alpha_exact(A) if n<=30 else '?':>3} maxcliques={sizes} holes={hs}")
