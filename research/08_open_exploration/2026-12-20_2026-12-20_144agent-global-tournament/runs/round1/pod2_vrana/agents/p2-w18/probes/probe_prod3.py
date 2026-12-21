import numpy as np, time
from probe_hom import cycle, comp, path, petersen
from probe_prod import strong

def find_hom_fixed(A,B,seconds=30,fix0=True):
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
    t0=time.monotonic(); nodes=0
    domains=[full]*n
    unassigned=(1<<n)-1
    if fix0 and n>0:
        # fix vertex 0 to color 0
        domains[0]=1
        unassigned &= ~1
        uu=sadj[0]
        while uu:
            bb=uu&-uu; w=bb.bit_length()-1; uu&=~bb
            nv=domains[w]&tadj[0]
            if nv==0: return False,0,0
            domains[w]=nv
    def rec(domains,unassigned):
        nonlocal nodes
        nodes+=1
        if seconds and (nodes & 255)==0 and time.monotonic()-t0>seconds:
            raise TimeoutError
        if unassigned==0: return True
        best=-1; bs=999
        u=unassigned
        while u:
            b=u&-u; v=b.bit_length()-1; u&=~b
            s=domains[v].bit_count()
            if s<bs or (s==bs and deg[v]>deg[best] if best>=0 else False):
                bs=s; best=v
        if bs==0: return False
        v=best; rem=unassigned & ~(1<<v); d=domains[v]
        # candidate order: try colors with high support first
        while d:
            b=d&-d; c=b.bit_length()-1; d&=~b
            nd=domains.copy(); ok=True
            uu=sadj[v]&rem
            while uu:
                bb=uu&-uu; w=bb.bit_length()-1; uu&=~bb
                nv=nd[w]&tadj[c]
                if nv==0: ok=False; break
                nd[w]=nv
            if ok and rec(nd,rem): return True
        return False
    try:
        ok=rec(domains,unassigned)
        return ok,time.monotonic()-t0,nodes
    except TimeoutError:
        return None,time.monotonic()-t0,nodes

if __name__=='__main__':
    C5=cycle(5);C7=cycle(7);C9=cycle(9);Pet=petersen()
    G={'K2':np.array([[False,True],[True,False]]),'P6':path(6),'C5':C5,'C7':C7,'C9':C9,'Pet':Pet}
    T={'C9bar':comp(C9),'Petbar':comp(Pet)}
    for a,b,tname in [('C9','C9','C9bar'),('C9','Pet','C9bar'),('P6','C9','C9bar'),('C9','C9','Petbar')]:
        S=strong(G[a],G[b])
        ok,t,nodes=find_hom_fixed(S,T[tname],seconds=30)
        print(f'{a}x{b} n={S.shape[0]} -> {tname}: {ok} ({t:.2f}s,{nodes})',flush=True)
