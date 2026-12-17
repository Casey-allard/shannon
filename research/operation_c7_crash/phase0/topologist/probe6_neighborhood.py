import itertools, time

def build(n):
    V=[(a,b) for a in range(n) for b in range(n)]
    idx={v:i for i,v in enumerate(V)}
    N=len(V)
    neigh=[0]*N
    for i,(a,b) in enumerate(V):
        m=0
        for j,(c,d) in enumerate(V):
            if i==j: continue
            da=(c-a)%n; db=(d-b)%n
            if da in (0,1,n-1) and db in (0,1,n-1): m|=1<<j
        neigh[i]=m
    return V,idx,N,neigh

def neighborhood_complex(n):
    V,idx,N,neigh=build(n)
    faces=set()
    for v in range(N):
        m=neigh[v]
        # all nonempty subsets of m
        sub=m
        while sub:
            faces.add(sub); sub=(sub-1)&m
    bysz={}
    for f in faces:
        k=f.bit_count()
        bysz.setdefault(k,[]).append(f)
    return bysz

def rank_mod2(rows_list, cols_list):
    # rows and cols are masks; boundary of column = its codim-1 faces
    rix={m:i for i,m in enumerate(rows_list)}
    basis={}; rank=0
    for mask in cols_list:
        v=0; mm=mask; k=mask.bit_count()
        while mm:
            lsb=mm&-mm
            v|=1<<rix[mask^lsb]
            mm^=lsb
        while v:
            lsb=v&-v; r=lsb.bit_length()-1
            b=basis.get(r)
            if b is None: basis[r]=v; rank+=1; break
            v^=b
    return rank

for n in (5,7):
    t=time.time()
    bysz=neighborhood_complex(n)
    print('n',n,'faces by size', {k:len(v) for k,v in sorted(bysz.items())}, 'total', sum(len(v) for v in bysz.values()))
    # homology: chain C_k = faces of size k+1
    maxk=max(bysz)
    # reduced homology: use augmented d_1: C_0 -> C_{-1}? do ordinary betti via ranks r_k=rank d_k: d_k: C_k -> C_{k-1}
    ranks={}
    for k in range(2,maxk+1):
        ranks[k]=rank_mod2(bysz.get(k-1,[]), bysz.get(k,[]))
    # betti via alternating: b_0 = dim C_0 - r_1; r_1 = dim C_0 - #components; compute r_1 directly with augmentation
    # do explicit d_1 rank: rows = 1 empty face
    r1=rank_mod2([0], bysz[1]) if 1 in bysz else 0
    ranks[1]=r1
    betti={}
    betti[0]=len(bysz[1])-ranks[1]
    for k in range(1,maxk+1):
        # beta_k = dim C_k - r_k - r_{k+1}
        rk=ranks.get(k,0); rk1=ranks.get(k+1,0)
        betti[k]=len(bysz.get(k+1,[]))-rk-rk1
    print('n',n,'ranks',ranks)
    print('n',n,'betti', {k:v for k,v in betti.items() if v}, 'time',round(time.time()-t,2))
