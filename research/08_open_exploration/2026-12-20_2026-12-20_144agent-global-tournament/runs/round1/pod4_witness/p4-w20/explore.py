import numpy as np, hashlib, os, itertools, time
D=os.path.dirname(os.path.abspath(__file__))
files=[("d4_108","inputs/seed_d4_108.txt",4),("d5_367","inputs/seed_d5_367.txt",5),("d6_1109","inputs/seed_d6_1109.txt",6),("d7_3686","inputs/seed_d7_3686.txt",7),("d7_3670","inputs/d7_WIT_STRIKE3_3670_coords.txt",7),("d8_12143","inputs/d8_stage21_12143.txt",8)]
def load(path,d):
    rows=[]
    for line in open(path):
        line=line.strip()
        if not line or line.startswith('#'): continue
        rows.append([int(x) for x in line.split()])
    return np.array(rows,dtype=np.int64)
def verify(P,d):
    M=len(P); N=7**d
    unique=np.unique(P,axis=0); dups=M-len(unique)
    inrange=int(np.sum((P<0)|(P>=7)))
    t=time.time()
    masks=[[0]*7 for _ in range(d)]
    for i in range(M):
        for j in range(d): masks[j][P[i,j]] |= (1<<i)
    bad=0
    for i in range(M):
        inter=(1<<M)-1
        for j in range(d):
            a=int(P[i,j]); inter &= masks[j][(a-1)%7]|masks[j][a]|masks[j][(a+1)%7]
        inter &= ~(1<<i)
        # remove self? inter includes i since a in range; clear it
        bad += inter.bit_count()
    return dict(M=M,d=d,N=N,unique=len(unique),duplicates=int(dups),out_of_range=inrange,conflicting_ordered_pairs=int(bad),pass_=bool(bad==0 and dups==0 and inrange==0))
def eadd(P,d):
    M=len(P); N=7**d; t=time.time()
    powers=(7**np.arange(d,dtype=np.int64))
    counts=np.zeros(N,dtype=np.int64)
    B=P
    chunk=max(1,min(M, 2_000_000//max(1,M*d)))
    for s in range(0,M,chunk):
        A=P[s:s+chunk]
        S=(A[:,None,:]+B[None,:,:])%7
        codes=(S*powers).sum(axis=2)
        counts += np.bincount(codes.ravel(),minlength=N).astype(np.int64)
    E=int(np.sum(counts.astype(object)**2 if False else counts.astype(np.float64)**2))
    # exact python sum
    E=int(sum(int(c)*int(c) for c in counts))
    nz=np.nonzero(counts)[0]
    sv=counts[nz]
    return dict(E_add=E,E_over_M3=E/M**3,nnz=int(len(nz)),max_r=int(sv.max()),sum_r2=int(sum(int(c)*int(c) for c in sv)),top=[int(x) for x in np.sort(sv)[-8:][::-1]],time=time.time()-t)
for name,rel,d in files:
    P=load(os.path.join(D,rel),d)
    t=time.time(); v=verify(P,d); print(name,v,"verify_time",round(time.time()-t,2),flush=True)
    print(name,eadd(P,d),flush=True)
