import sys, time
sys.path.insert(0, '../../shared')
import numpy as np
import graphlib as gl

G = gl.gate_graphs()

def enumerate_induced_cycles(A, L):
    """All induced cycles of length L, canonical tuple (start=min vertex, one orientation)."""
    n=A.shape[0]
    nbr=[0]*n
    for i in range(n):
        for j in range(n):
            if A[i,j]: nbr[i]|=1<<j
    cycles=[]
    seen=set()
    allmask=(1<<n)-1
    for start in range(n):
        higher = allmask & ~((1<<(start+1))-1)   # vertices > start
        nonnbr = higher & ~nbr[start]
        first = nbr[start] & higher
        while first:
            b=first & -first; v=b.bit_length()-1; first^=b
            path=[start,v]
            def dfs(avail):
                last=path[-1]
                if len(path)==L-1:
                    # closing vertices adjacent to last and start, >start, not in path, nonadjacent to all path[1:-1]
                    pmask=0
                    for u in path: pmask |= 1<<u
                    cand = nbr[last] & nbr[start] & higher & ~pmask
                    for u in path[1:-1]:
                        cand &= ~nbr[u]
                    while cand:
                        bb=cand & -cand; w=bb.bit_length()-1; cand^=bb
                        t=tuple(path+[w])
                        rt=tuple([start]+list(reversed(path[1:]+[w])))
                        key=min(t,rt)
                        if key not in seen:
                            seen.add(key); cycles.append(key)
                    return
                cand = nbr[last] & avail
                for u in path[:-1]:
                    cand &= ~nbr[u]
                while cand:
                    bb=cand & -cand; w=bb.bit_length()-1; cand^=bb
                    path.append(w)
                    dfs(avail & ~bb)
                    path.pop()
            dfs(nonnbr & ~b)
    return cycles

if __name__=="__main__":
    for name in ["C5","C7","C5_sq","C7_sq","C7_x_Cbar7"]:
        A=G[name]
        for L in (5,7):
            t=time.time(); cyc=enumerate_induced_cycles(A,L); dt=time.time()-t
            print(f"{name:12s} L={L} count={len(cyc):8d} time={dt:.2f}s", flush=True)
            if name in ("C5_sq",) and L==5: print("  sample",cyc[:2])
