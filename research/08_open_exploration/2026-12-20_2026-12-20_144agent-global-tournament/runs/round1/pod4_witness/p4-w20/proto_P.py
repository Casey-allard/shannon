import numpy as np, os, time, itertools, gc, sys
D=os.path.dirname(os.path.abspath(__file__))
C1=np.uint32(0x11111111); C8=np.uint32(0x88888888); C7=np.uint32(7)
def add7(a,b):
    x=(a+b).astype(np.uint32,copy=False)
    t=((x+C1)&C8)>>np.uint32(3)
    return (x-t*C7).astype(np.uint32,copy=False)
def swar_from_digits(P,d): # P (M,d) int
    out=np.zeros(len(P),dtype=np.uint32)
    for j in range(d): out |= (P[:,j].astype(np.uint32) << np.uint32(4*j))
    return out
def make_tables(d):
    N=7**d; powers=[7**j for j in range(max(d,4))]
    # 16-bit nibble transform tables
    idx=np.arange(65536,dtype=np.int64)
    lut_dense=np.zeros(65536,dtype=np.int64)
    lut_neg=np.zeros(65536,dtype=np.int64)
    lut_mul4=np.zeros(65536,dtype=np.int64)
    for j in range(4):
        nib=(idx>>(4*j))&15
        lut_dense += nib*powers[j]
        lut_neg |= ((7-nib)%7) << (4*j)
        lut_mul4 |= ((4*nib)%7) << (4*j)
    return N,powers,lut_dense.astype(np.int64),lut_neg.astype(np.uint32),lut_mul4.astype(np.uint32)
def to_dense_swar(S,lut_dense,d):
    lo=(S & np.uint32(0xFFFF)).astype(np.int64)
    hi=(S >> np.uint32(16)).astype(np.int64)
    out=lut_dense[lo]
    if d>4: out = out + lut_dense[hi]*(7**4)
    return out
def transform_swar(S,table):
    lo=(S & np.uint32(0xFFFF)).astype(np.int64)
    hi=(S >> np.uint32(16)).astype(np.int64)
    return (table[lo] | (table[hi] << np.uint32(16))).astype(np.uint32)
def build_pairdata(P,d,lut_dense,lut_neg,lut_mul4):
    M=len(P); N=7**d
    C=swar_from_digits(P,d)
    negC=transform_swar(C,lut_neg)
    halfC=transform_swar(C,lut_mul4) # (u)/2? we'll compute (u-v)/2 = add7(mul4(u), mul4(neg(v))) or transform diff
    chunk=max(1,min(M, 500_000//max(1,M)))
    sum_dense=np.empty(M*M,dtype=np.int32)
    diff_swar=np.empty(M*M,dtype=np.uint32)
    pos=0
    for i in range(0,M,chunk):
        A=C[i:i+chunk]
        Ssw=add7(A[:,None],C[None,:])
        Dsw=add7(A[:,None],negC[None,:])
        Dsw=transform_swar(Dsw.reshape(-1),lut_mul4).reshape(Dsw.shape)
        Sd=to_dense_swar(Ssw.reshape(-1),lut_dense,d)
        n=Sd.size
        sum_dense[pos:pos+n]=Sd.astype(np.int32)
        diff_swar[pos:pos+n]=Dsw.reshape(-1)
        pos+=n
    return sum_dense,diff_swar
def fiber_energy(A,d,N,lut_dense,powers):
    s=len(A)
    if s==1: return 1
    total=s*s
    def add_pairs_rows(start,end):
        # returns dense pair sums for rows [start,end)
        B=A[start:end]
        S=add7(B[:,None],A[None,:])
        return to_dense_swar(S.reshape(-1),lut_dense,d)
    if total > max(20000, N//8):
        counts=np.zeros(N,dtype=np.int64)
        cr=max(1, min(s, 2_000_000//max(1,s)))
        for i in range(0,s,cr):
            codes=add_pairs_rows(i,min(s,i+cr))
            counts += np.bincount(codes,minlength=N)
        return int(np.sum(counts*counts))
    else:
        if s<=32:
            # rows individually avoid big temp
            codes=add_pairs_rows(0,s)
        else:
            codes=add_pairs_rows(0,s)
        codes.sort()
        # run lengths
        if codes.size==0: return 0
        br=np.flatnonzero(codes[1:]!=codes[:-1])+1
        starts=np.empty(br.size+1,dtype=np.int64); starts[0]=0; starts[1:]=br
        ends=np.empty(br.size+1,dtype=np.int64); ends[:-1]=br; ends[-1]=codes.size
        cnt=ends-starts
        return int(np.sum(cnt*cnt))
def compute_P(P,d,verbose=False):
    t0=time.time()
    N,powers,lut_dense,lut_neg,lut_mul4=make_tables(d)
    sum_dense,diff_swar=build_pairdata(P,d,lut_dense,lut_neg,lut_mul4)
    counts=np.bincount(sum_dense,minlength=N).astype(np.int64)
    if verbose: print(' pairdata',round(time.time()-t0,2),'E from counts',int(np.sum(counts*counts)),flush=True)
    order=np.argsort(sum_dense,kind='stable')
    sorted_diffs=diff_swar[order]
    del order, sum_dense, diff_swar; gc.collect()
    sums_nz=np.nonzero(counts)[0]
    sizes=counts[sums_nz]
    # boundary positions
    cum=np.cumsum(sizes); starts=cum-sizes
    Pcount=0; trivial=0; nheavy=0
    t1=time.time()
    for k in range(len(sums_nz)):
        s=int(sizes[k]); a=int(starts[k]); b=a+s
        A=sorted_diffs[a:b]
        if s==1:
            e=1
        else:
            e=fiber_energy(A,d,N,lut_dense,powers)
        Pcount+=e
        trivial += 2*s*s-s
        if verbose and k>0 and k%100000==0:
            print('  fibers',k,'/',len(sums_nz),'time',round(time.time()-t1,1),'P',Pcount,flush=True)
    return dict(P=int(Pcount),trivial_diag=int(trivial),nontriv_excess=int(Pcount-trivial),time=round(time.time()-t0,2),nfibers=int(len(sums_nz)))
if __name__=='__main__':
    # validation d1,d2 brute
    for d,P in [(1,np.array([[0],[2],[4]])),(2,None)]:
        pass
    # brute validation on d1 set and a d2 10-set
    def brute_P(P,d):
        N=7**d
        x=np.zeros((7,)*d,dtype=np.int8)
        for row in P: x[tuple(row)]=1
        # loop h1,h2,h3 via mesh for d<=2
        cnt=0
        for h1 in itertools.product(range(7),repeat=d):
            for h2 in itertools.product(range(7),repeat=d):
                for h3 in itertools.product(range(7),repeat=d):
                    # count a
                    xr=x
                    # use roll to count all a where product true
                    # product of 8 shifted arrays
                    prod=np.ones_like(x)
                    for s1 in (0,1):
                        for s2 in (0,1):
                            for s3 in (0,1):
                                shift=tuple((s1*h1[j]+s2*h2[j]+s3*h3[j])%7 for j in range(d))
                                prod &= np.roll(x,shift=tuple(-s for s in shift),axis=tuple(range(d)))
                    cnt+=int(prod.sum())
        return cnt
    d=1; P=np.array([[0],[2],[4]]); print('d1 brute P',brute_P(P,1),'fiber',compute_P(P,1,verbose=True))
    d=2; P2=np.array([[int(x) for x in l.split()] for l in open(os.path.join(D,'inputs/seed_d5_367.txt'))][:0] if False else [[0,0]])
    # use small random 8-set in Z7^2 for brute check
    rng=np.random.default_rng(1); pts=rng.choice(49,size=8,replace=False); P2=np.array([(int(t//7),int(t%7)) for t in pts])
    print('d2 random8 brute P',brute_P(P2,2),'fiber',compute_P(P2,2,verbose=True))
    # records d4,d5,d6
    recs=[('d4_108',4,'inputs/seed_d4_108.txt'),('d5_367',5,'inputs/seed_d5_367.txt'),('d6_1109',6,'inputs/seed_d6_1109.txt')]
    for name,d,rel in recs:
        P=np.array([[int(x) for x in l.split()] for l in open(os.path.join(D,rel))],dtype=np.int64)
        print(name,compute_P(P,d,verbose=True),flush=True)
