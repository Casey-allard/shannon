import numpy as np, os, time, hashlib
from fractions import Fraction
from proto_P import compute_P
D=os.path.dirname(os.path.abspath(__file__))
def load(p):
    with open(p) as f:
        return np.array([[int(x) for x in l.split()] for l in f if l.strip() and not l.startswith('#')],dtype=np.int64)
def verify(P,d):
    M=len(P); uniq=len(np.unique(P,axis=0))
    masks=[[0]*7 for _ in range(d)]
    for i in range(M):
        for j in range(d): masks[j][int(P[i,j])] |= (1<<i)
    bad=0
    for i in range(M):
        inter=(1<<M)-1
        for j in range(d):
            a=int(P[i,j]); inter &= masks[j][(a-1)%7]|masks[j][a]|masks[j][(a+1)%7]
        inter &= ~(1<<i); bad+=inter.bit_count()
    return {'M':M,'d':d,'unique':uniq,'duplicates':M-uniq,'conflicting_ordered_pairs':int(bad),'pass':bad==0 and uniq==M}
def E_add(P,d):
    M=len(P); N=7**d; powers=(7**np.arange(d,dtype=np.int64))
    counts=np.zeros(N,dtype=np.int64); B=P.astype(np.int8)
    chunk=max(1,min(M,2_000_000//max(1,M*d)))
    for s in range(0,M,chunk):
        A=B[s:s+chunk]; S=(A[:,None,:]+B[None,:,:])%7
        codes=(S.astype(np.int64)*powers).sum(axis=2)
        counts+=np.bincount(codes.ravel(),minlength=N)
    E=int(sum(int(c)*int(c) for c in counts))
    return E,counts
def Erand(d,M):
    N=7**d; K=(N-1)//2
    def fall(n,k):
        p=1
        for i in range(k): p*=n-i
        return p
    num=Fraction(4*K*fall(M,2),fall(N,2))+Fraction(4*K*(K-1)*fall(M,4),fall(N,4))+Fraction(4*K*fall(M,3),fall(N,3))+Fraction(M,N)
    return N*num
# linear code
Lin=load(os.path.join(D,'inputs/linear_d5_343.txt'))
print('linear verify',verify(Lin,5),flush=True)
t=time.time(); E,_=E_add(Lin,5); print('linear E',E,'expected M^3',343**3,'time',round(time.time()-t,2),'ratio_rand',float(E/Erand(5,343)) / 1.0)
# P fiber
t=time.time(); r=compute_P(Lin,5,verbose=False); print('linear P',r,'expected M^4',343**4,'time',round(time.time()-t,2),flush=True)
# random d5 same M
rng=np.random.default_rng(20261220)
N=7**5
idx=rng.choice(N,size=367,replace=False)
R=np.array([(int(t//7**4),int(t//7**3)%7,int(t//7**2)%7,int(t//7)%7,int(t%7)) for t in idx],dtype=np.int64)
print('random verify(not independent expected)',verify(R,5),flush=True)
t=time.time(); Er,_=E_add(R,5); print('random E',Er,'Erand',float(Erand(5,367)),'ratio',Er/float(Erand(5,367)),'time',round(time.time()-t,2),flush=True)
t=time.time(); rr=compute_P(R,5,verbose=False); print('random P',rr,'time',round(time.time()-t,2),flush=True)
# MC 20 random d5 sets
t=time.time(); vals=[]
for seed in range(20261220,20261240):
    rg=np.random.default_rng(seed); ii=rg.choice(N,size=367,replace=False)
    # compute E by direct pair sum counts faster using digit decode
    P=np.array([(int(t//7**4),int(t//7**3)%7,int(t//7**2)%7,int(t//7)%7,int(t%7)) for t in ii],dtype=np.int64)
    e,_=E_add(P,5); vals.append(e)
print('MC20 d5 random mean',float(np.mean(vals)),'min',min(vals),'max',max(vals),'exact_expected',float(Erand(5,367)),'time',round(time.time()-t,2))
