import sys, time
sys.path.insert(0,'../../shared')
import graphlib as gl
from enumerate_holes import enumerate_induced_cycles
A7=gl.cycle(7)
A=gl.strong_product(gl.strong_product(A7,A7),A7)
t=time.time()
# check existence of induced C5 by limited DFS (use enumerate but stop early)
# reuse enumerate_induced_cycles with cap not supported; check by direct DFS quickly with timeout
import itertools
# simple DFS existence
n=A.shape[0]
nbr=[0]*n
for i in range(n):
    for j in range(n):
        if A[i,j]: nbr[i]|=1<<j
found=None
for start in range(n):
    higher=((1<<n)-1) & ~((1<<(start+1))-1)
    nonnbr=higher & ~nbr[start]
    first=nbr[start]&higher
    while first and found is None:
        b=first&-first; v=b.bit_length()-1; first^=b
        path=[start,v]
        def dfs(avail):
            global found
            if found is not None: return
            last=path[-1]
            if len(path)==4:
                pm=0
                for u in path: pm|=1<<u
                cand=nbr[last]&nbr[start]&higher&~pm
                for u in path[1:-1]: cand&=~nbr[u]
                if cand:
                    w=(cand&-cand).bit_length()-1
                    found=tuple(path+[w]); return
                return
            cand=nbr[last]&avail
            for u in path[:-1]: cand&=~nbr[u]
            while cand:
                bb=cand&-cand; w=bb.bit_length()-1; cand^=bb
                path.append(w); dfs(avail&~bb); path.pop()
                if found: return
        dfs(nonnbr&~b)
    if found: break
print("found C5 in C7^3:",found,"time",time.time()-t)
