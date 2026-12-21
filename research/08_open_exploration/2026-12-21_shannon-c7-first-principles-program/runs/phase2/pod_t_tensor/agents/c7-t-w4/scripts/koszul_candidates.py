"""Exact Koszul flattening ranks / border-rank lower bounds for selected order-3
sound fitting tensors (mod several primes; exact integer matrices)."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,math,time
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib_p2 import *
OUT=os.path.join(HERE,'..','outputs')
def koszul_matrix(T,p,mode=0):
    T=np.moveaxis(np.asarray(T,dtype=object),mode,0); n=T.shape[0]
    subs_p=list(itertools.combinations(range(n),p)); subs_p1=list(itertools.combinations(range(n),p+1))
    ip1={s:i for i,s in enumerate(subs_p1)}
    ncols=len(subs_p)*n; nrows=len(subs_p1)*n
    M=[[0]*ncols for _ in range(nrows)]
    for iI,I in enumerate(subs_p):
        Iset=set(I)
        for b in range(n):
            col=iI*n+b
            for a in range(n):
                if a in Iset: continue
                J=tuple(sorted(I+(a,))); sign=-1 if (sum(1 for t in I if t>a)%2) else 1
                r0=ip1[J]*n
                for c in range(n):
                    v=T[a][b][c]
                    if v!=0: M[r0+c][col]+=sign*int(v)
    return M
def rank_mod_slow(M,p):
    A=[[int(x)%p for x in row] for row in M]
    nr=len(A); nc=len(A[0]) if nr else 0
    r=0
    for col in range(nc):
        pr=None
        for i in range(r,nr):
            if A[i][col]%p: pr=i;break
        if pr is None: continue
        A[r],A[pr]=A[pr],A[r]
        inv=pow(A[r][col]%p,p-2,p)
        A[r]=[(x*inv)%p for x in A[r]]
        for i in range(nr):
            if i!=r and A[i][col]%p:
                f=A[i][col]%p; ri=A[i]; rr=A[r]
                A[i]=[(ri[j]-f*rr[j])%p for j in range(nc)]
        r+=1
        if r==nr: break
    return r
def to_array(T):
    A=np.zeros((P,P,P),dtype=object)
    for t,v in T.items(): A[t]=v
    return A
def koszul_lb(T,primes=(2,3,5)):
    A=to_array(T); out={}
    best=0
    for p in range(0,P-1):
        M=koszul_matrix(A,p)
        denom=math.comb(P-1,p)
        rr={}
        for pr in primes:
            rr[str(pr)]=rank_mod_slow(M,pr)
        lb=max(int(math.ceil(v/denom)) for v in rr.values())
        out[str(p)]={"shape":[len(M),len(M[0])],"ranks":rr,"denom":denom,"lb":lb}
        best=max(best,lb)
    return best,out
def main():
    # load tensors
    res={}
    q4=json.load(open(os.path.join(ROOT,'phase0','pod_t_tensor','agents','c7-t-w4','outputs','tensor_p3_rank4_Q4.json')))
    res['T_Q4']=build_tensor({tuple(t):int(v) for t,v in q4['nonzero_entries']})
    lead=json.load(open(os.path.join(ROOT,'phase0','pod_t_tensor','agents','c7-pod-t','outputs','minimal_hitting.json')))
    res['lead_O20_allones']=build_tensor({tuple(t):1 for t in lead['O']})
    h77=json.load(open(os.path.join(ROOT,'phase1','pod_t_tensor','agents','c7-t-w4','outputs','hitting77.json')))
    res['O34_allones_phase1']=build_tensor({tuple(t):1 for t in h77['O_max_degeneration_free']})
    res['O7_lead_coordblocking']=build_tensor({t:1 for t in [(1,0,1),(2,1,2),(3,3,2),(3,4,3),(4,4,5),(5,6,5),(6,6,0)]})
    M77=json.load(open(os.path.join(OUT,'escape77_milp.json')))
    # take four rank5 no-cert supports
    cnt=0
    for x in M77['supports']:
        if x['ranks_tuple']==[7,7,5] and not x['coord_cert'] and not x.get('block_cert_Q_ok'):
            cnt+=1
            res[f'rank5_77_support_{cnt}']=build_tensor({tuple(t):1 for t in x['O']})
            if cnt>=2: break
    P3=json.load(open(os.path.join(OUT,'escape_search_p3.json')))
    cnt=0
    for x in P3.get('rank_drop_records',[]):
        if x['ranks_tuple']==[7,6,7] and not x.get('coord_cert_allones') and not x.get('block_cert_Q_ok'):
            cnt+=1
            res[f'rank6_P3_support_{cnt}']=build_tensor({tuple(t):1 for t in x['O']})
            if cnt>=1: break
    out={}
    for name,T in res.items():
        t0=time.time(); lb,data=koszul_lb(T,primes=(2,3,5))
        out[name]={"nnz":sum(1 for v in T.values() if v!=0),"ranks_Q":ranks3_exact(T),"koszul_border_lower_bound":lb,"koszul_by_p":data}
        print(name,'nnz',out[name]['nnz'],'ranks',out[name]['ranks_Q'],'Koszul LB',lb,'time',round(time.time()-t0,1),flush=True)
    with open(os.path.join(OUT,'koszul_candidates.json'),'w') as fh: json.dump(out,fh,indent=1)
if __name__=='__main__': main()
