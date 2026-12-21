import time, numpy as np
from probe_hom import hom_count, cycle, comp, path, petersen, empty

def strong(A,B):
    n,m=A.shape[0],B.shape[0]
    Aa=A|np.eye(n,dtype=bool); Bb=B|np.eye(m,dtype=bool)
    M=np.kron(Aa,Bb); np.fill_diagonal(M,False); return M

def find_hom(A,B,seconds=20,seed=0):
    n,m=A.shape[0],B.shape[0]
    rng=np.random.default_rng(seed)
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
    # AC-3 style propagation helper on domains
    t0=time.monotonic(); nodes=0
    # For existence, use DSATUR-like: pick unassigned var with min domain (prefer high degree)
    sol=[-1]*n
    def propagate(domains, assigned_mask):
        # arc consistency: for each unassigned w and each candidate c, need support in each assigned neighbor
        changed=True
        while changed:
            changed=False
            for w in range(n):
                if assigned_mask>>w & 1: continue
                d=domains[w]
                # for each neighbor v: candidates c must have some neighbour in dom[v]? hom constraint c must be adjacent to all assigned values
                # forward checking was done at assign. additional: if a source neighbor has domain subset, require c adjacent to some value there? Actually c needs support in neighbor's domain: tadj[c] & dom[v] !=0 for each neighbor v (unassigned) only needed for arc consistency
                nd=d
                u=sadj[w]
                while u:
                    b=u&-u; v=b.bit_length()-1; u&=~b
                    dv=domains[v]
                    # keep c in nd if tadj[c] & dv !=0
                    # compute union over c? loop candidates
                    nd2=0
                    x=d
                    # iterate bits of nd instead
                    x=nd
                    while x:
                        bc=x&-x; c=bc.bit_length()-1; x&=~bc
                        if tadj[c]&dv: nd2|=bc
                    nd=nd2
                if nd!=d:
                    domains[w]=nd
                    changed=True
                    if nd==0: return False
        return True
    def rec(domains, unassigned):
        nonlocal nodes
        nodes+=1
        if seconds and (nodes & 511)==0 and time.monotonic()-t0>seconds:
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
        v=best
        # order candidate values by frequency / target degree maybe
        d=domains[v]
        cand=[]
        while d:
            b=d&-d; cand.append(b.bit_length()-1); d&=~b
        for c in cand:
            nd=domains.copy()
            ok=True
            u=sadj[v]&unassigned&~(1<<v)
            while u:
                bb=u&-u; w=bb.bit_length()-1; u&=~bb
                nv=nd[w]&tadj[c]
                if nv==0: ok=False; break
                nd[w]=nv
            nd[v]=1<<c
            if ok and propagate(nd, unassigned & ~(1<<v) | (0,)): # assigned mask unused in propagate? bug: propagate uses assigned_mask to skip assigned; here unassigned passed
                pass
        return False
    # simpler: use naive backtracking with only forward checking as in hom_count but stop at first solution
    def rec2(domains, unassigned):
        nonlocal nodes
        nodes+=1
        if seconds and (nodes & 511)==0 and time.monotonic()-t0>seconds:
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
        v=best
        rem=unassigned & ~(1<<v)
        d=domains[v]
        while d:
            b=d&-d; c=b.bit_length()-1; d&=~b
            nd=domains.copy()
            ok=True
            uu=sadj[v]&rem
            while uu:
                bb=uu&-uu; w=bb.bit_length()-1; uu&=~bb
                nv=nd[w]&tadj[c]
                if nv==0: ok=False; break
                nd[w]=nv
            if ok and rec2(nd,rem):
                sol[v]=c
                return True
        return False
    domains=[full]*n
    try:
        ok=rec2(domains,(1<<n)-1)
        return ok, time.monotonic()-t0, nodes
    except TimeoutError:
        return None, time.monotonic()-t0, nodes

if __name__=='__main__':
    C5=cycle(5); C7=cycle(7); C9=cycle(9); Pet=petersen()
    Cbar7=comp(C7); C9bar=comp(C9); Petbar=comp(Pet)
    S={'C5^2':strong(C5,C5),'C7^2':strong(C7,C7),'C7xCbar7':strong(C7,Cbar7),'C9^2':strong(C9,C9)}
    T={'C9bar':C9bar,'Petbar':Petbar}
    for sn,A in S.items():
        for tn,B in T.items():
            ok,t,nodes=find_hom(A,B,seconds=25)
            print(f'{sn:9s} {A.shape[0]:2d} -> {tn:7s}: {ok} ({t:.2f}s,{nodes} nodes)', flush=True)
