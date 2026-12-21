import itertools, time, sys
import numpy as np

def cycle(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n): A[i,(i+1)%n]=A[(i+1)%n,i]=True
    return A
def comp(A):
    n=A.shape[0]; C=~A.copy(); np.fill_diagonal(C,False); return C
def path(n):
    A=np.zeros((n,n),dtype=bool)
    for i in range(n-1): A[i,i+1]=A[i+1,i]=True
    return A
def petersen():
    A=np.zeros((10,10),dtype=bool)
    for i in range(5):
        A[i,(i+1)%5]=A[(i+1)%5,i]=True
        A[5+i,5+(i+2)%5]=A[5+(i+2)%5,5+i]=True
        A[i,5+i]=A[5+i,i]=True
    return A
def empty(n): return np.zeros((n,n),dtype=bool)

def hom_count(A,B,limit_seconds=None):
    n,m=A.shape[0],B.shape[0]
    tadj=[0]*m
    for j in range(m):
        mask=0
        for k in range(m):
            if B[j,k]: mask|=1<<k
        tadj[j]=mask
    sadj=[0]*n
    for i in range(n):
        mask=0
        for j in range(n):
            if A[i,j]: mask|=1<<j
        sadj[i]=mask
    deg=[sadj[i].bit_count() for i in range(n)]
    full=(1<<m)-1
    # symmetry fix: if B vertex-transitive, fix image of source vertex with max degree to one vertex
    # detect vertex transitivity conservatively: regular and (we know our graphs) -> optional passed flag
    t0=time.monotonic()
    nodes=0
    def rec(domains, unassigned):
        nonlocal nodes
        nodes+=1
        if limit_seconds and (nodes & 1023)==0 and time.monotonic()-t0>limit_seconds:
            raise TimeoutError
        if unassigned==0:
            return 1
        # pick unassigned var with min domain, tie max degree
        best_v=-1; best_size=99
        u=unassigned
        while u:
            b=u&-u; v=b.bit_length()-1; u&=~b
            s=domains[v].bit_count()
            if s<best_size or (s==best_size and deg[v]>deg[best_v] if best_v>=0 else False):
                best_size=s; best_v=v
        if best_size==0: return 0
        v=best_v
        rem=unassigned & ~(1<<v)
        total=0
        d=domains[v]
        nbrs_un=sadj[v]&rem
        while d:
            b=d&-d; c=b.bit_length()-1; d&=~b
            nd=domains.copy()
            ok=True
            uu=nbrs_un
            while uu:
                bb=uu&-uu; w=bb.bit_length()-1; uu&=~bb
                nv=nd[w]&tadj[c]
                if nv==0: ok=False; break
                nd[w]=nv
            if ok:
                total+=rec(nd,rem)
        return total
    domains=[full]*n
    return rec(domains,(1<<n)-1), time.monotonic()-t0, nodes

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); C9=cycle(9); Pet=petersen()
    G={
      'K2':np.array([[False,True],[True,False]]),
      'P6':path(6),'C5':C5,'C7':C7,'Cbar7':comp(C7),'C9':C9,'Pet':Pet
    }
    for k,v in list(G.items()):
        if k!='P6' and k!='Cbar7':
            pass
    names=list(G.keys())
    print('names',names)
    for a in names:
        for b in names:
            if a==b: 
                print(f'{a:6s} -> {b:6s}: (self skipped)')
                continue
            try:
                c,t,nodes=hom_count(G[a],G[b],limit_seconds=20)
                print(f'{a:6s} -> {b:6s}: {c}  ({t:.3f}s, {nodes} nodes)', flush=True)
            except TimeoutError:
                print(f'{a:6s} -> {b:6s}: TIMEOUT(20s)', flush=True)
