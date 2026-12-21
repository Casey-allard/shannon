from itertools import permutations
from fractions import Fraction as F
from explore import q_exact, Mmat
import numpy as np, json

def num_edges(n): return n*(n-1)//2

def mask_to_np(n,mask):
    A=np.zeros((n,n),dtype=bool); k=0
    for i in range(n):
        for j in range(i+1,n):
            if mask>>k&1: A[i,j]=A[j,i]=True
            k+=1
    return A

def canonical(n,mask):
    # return min bitmask over relabelings
    edges=[(i,j) for i in range(n) for j in range(i+1,n)]
    best=None
    for perm in permutations(range(n)):
        m=0; k=0
        for i,j in edges:
            a,b=perm[i],perm[j]
            if a>b: a,b=b,a
            # index in edges
            idx=edges.index((a,b))
            if mask>>k&1: m|=1<<idx
            k+=1
        if best is None or m<best: best=m
    return best

def all_unlabeled(n):
    seen={}
    for mask in range(1<<num_edges(n)):
        c=canonical(n,mask)
        if c not in seen:
            seen[c]=mask_to_np(n,c)
    return [seen[c] for c in sorted(seen)]

if __name__=='__main__':
    import sys
    for n in range(1,6):
        gs=all_unlabeled(n)
        print('n',n,'num unlabeled',len(gs))
        rows=[]
        for A in gs:
            val,best=q_exact(A)
            rows.append((val,A.sum()//2,best[1],A))
        rows.sort(key=lambda r:(r[0],r[1]))
        for val,ne,S,A in rows[:20]:
            print('  q=%s phi=%s edges=%d supp=%s'%(val,1/val,ne,S))
        # save summary
        json.dump([{'q':str(val),'phi':str(1/val),'edges':int(ne),'support':list(S),'A':A.astype(int).tolist()} for val,ne,S,A in rows],open(f'graphs_n{n}.json','w'),indent=1)
