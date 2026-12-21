import numpy as np, os, time
D=os.path.dirname(os.path.abspath(__file__))
recs=[("d4_108",4,108),("d5_367",5,367),("d6_1109",6,1109),("d7_3686",7,3686),("d7_3670",7,3670),("d8_12143",8,12143)]
def load(p,d):
    with open(p) as f:
        rows=[[int(x) for x in l.split()] for l in f if l.strip() and not l.startswith('#')]
    return np.array(rows,dtype=np.int64)
def paircounts(P,d):
    M=len(P); N=7**d; powers=(7**np.arange(d,dtype=np.int64))
    counts=np.zeros(N,dtype=np.int64)
    chunk=max(1,min(M,2_000_000//max(1,M*d)))
    Dg=P.astype(np.int8)
    for s in range(0,M,chunk):
        A=Dg[s:s+chunk]
        S=(A[:,None,:]+Dg[None,:,:])%7
        codes=(S.astype(np.int64)*powers).sum(axis=2)
        counts += np.bincount(codes.ravel(),minlength=N)
    return counts
for name,d,M in recs:
    if name.startswith('d8'): continue
    P=load(os.path.join(D,'inputs',f'{name if not name.startswith("d") or name in ("d4_108","d5_367","d6_1109","d7_3686") else name}.txt'),d) if False else None
# explicit map
paths={"d4_108":"inputs/seed_d4_108.txt","d5_367":"inputs/seed_d5_367.txt","d6_1109":"inputs/seed_d6_1109.txt","d7_3686":"inputs/seed_d7_3686.txt","d7_3670":"inputs/d7_WIT_STRIKE3_3670_coords.txt"}
for name,d,M in recs[:5]:
    P=load(os.path.join(D,paths[name]),d); t=time.time()
    c=paircounts(P,d); s=np.sort(c[c>0])[::-1]
    E=int(sum(int(x)*int(x) for x in s))
    print(name,'nnz',len(s),'sum s',int(s.sum()),'E',E,'max',int(s[0]),'time',round(time.time()-t,2))
    for thr in [1,2,3,5,10,20,50,100,200,500]:
        sel=s[s>=thr]
        print('  s>=',thr,'count',len(sel),'sum s2',int(sum(int(x)*int(x) for x in sel)),'frac',round(float(sum(int(x)*int(x) for x in sel))/E,4))
    # FFT stats
    x=np.zeros(7**d,dtype=np.float64)
    codes=(P.astype(np.int64)*np.array([7**(d-1-j) for j in range(d)],dtype=np.int64)).sum(axis=1)
    # note row order digits: we encode row as base7 big-endian here only for FFT array; group structure invariant
    x[codes]=1
    F=np.fft.fftn(x)
    S2=float(np.sum(np.abs(F)**2)); S4=float(np.sum(np.abs(F)**4)); S8=float(np.sum(np.abs(F)**8))
    N=7**d
    print('  L2 rel',S2/(N*M)-1,'L4 rel',S4/(N*E)-1,'S8=',S8,'L8norm=', (S8/N**8)**(1/8),'rho=',M/N)
    mag=np.abs(F)
    for q in [0.5,0.9,0.99,0.999]:
        thr=np.quantile(mag,q)
        print('   q',q,'thr',thr,'mass frac',float(np.sum(mag[mag>=thr]**2)/S2),'n',int(np.sum(mag>=thr)))
