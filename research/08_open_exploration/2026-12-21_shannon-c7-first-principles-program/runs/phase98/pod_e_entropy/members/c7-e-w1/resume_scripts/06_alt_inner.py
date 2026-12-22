#!/usr/bin/env python3
"""Outer A=F2(C=n21,D=n21) with alternative inner functional a=coordinate j
of D. Compute R_A0, min coset (class0 over tD), delta_A, q vectors, p*_A, gamma_A."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
MEMBER=HERE.parent
P97=MEMBER.parents[3]/"phase97"/"pod_e_entropy"/"members"/"c7-e-w1"/"scripts"
sys.path.insert(0,str(P97))
import lib96 as L
OUT=MEMBER/"resume_outputs"; OUT.mkdir(exist_ok=True)
U=L.U

def digits_all(N,d):
    x=np.arange(N,dtype=np.int64); out=np.empty((N,d),dtype=np.int64)
    for i in range(d): out[:,i]=x%7; x//=7
    return out

def mu_fft(K,a):
    K=np.asarray(K,dtype=np.int64)%7; a=np.asarray(a,dtype=np.int64)%7
    r,n=K.shape; Ns=7**r
    val=(1.0+2.0*U*np.cos(2*np.pi*np.arange(7)/7.0))
    dig=digits_all(Ns,r); sK=(dig@K)%7
    H=np.empty((Ns,7),dtype=np.float64)
    for lam in range(7):
        v=(sK+lam*a[None,:])%7
        pr=np.ones(Ns,dtype=np.float64)
        for j in range(n): pr*=val[v[:,j]]
        H[:,lam]=pr
    W=np.fft.fftn(H.reshape((7,)*8)).real/(7**8); W=W.reshape(Ns,7)
    Z=(1.0+2.0*U)**n/(7**r)
    return W/Z

def q_coset(code):
    eng=L.L.N21CosetEngine(); rows,wt=eng.coset(int(code))
    w=U**np.asarray(wt).astype(np.float64); q=(w@(rows!=0).astype(np.float64))/w.sum()
    return q,w.sum(),len(rows)

def main():
    t0=time.time(); res={}
    R21=L.spectrum(21)["Rphi"].astype(np.float64); R0=float(R21[0])
    t21=L.TSTAR["n21"]
    def enc(v): return int(L.L.encode_mod7(np.asarray(v,dtype=np.int64)[None,:])[0])
    cstar=enc(t21); tab=np.array([float(R21[enc((c*t21)%7)]) for c in range(7)])
    delta=float(tab[0]-tab[1]); lossmin=float(R21[R21>R0+1e-13].min()-R0)
    print("R0",R0,"delta",delta,"lossmin",lossmin,flush=True)
    # q vectors n21 all cosets needed
    qstats={}
    with open(P97.parent/"outputs"/"01_asymptotics.json") as fh: Q=json.load(fh)["qstats"]
    qn21={c:np.array(Q['n21'][str(c)]['q05']) for c in range(7)}
    # tD argmin candidates: all tD where R21[tD] low; run full 823543 for each a
    dig7=digits_all(7**7,7)
    pw=7**np.arange(7)
    def shift(delta_t):
        dt=np.asarray(delta_t,dtype=np.int64)%7
        return ((dig7+dt[None,:])%7)@pw
    def code_of(v): return int((np.asarray(v,dtype=np.int64)%7)@pw)
    for j in (10,13,15,9,4,8,12):
        a=np.zeros(21,dtype=np.int64); a[j]=1
        mu=mu_fft(L.L.K21_NP,a)
        mu64=mu
        # per tD conv for c0 in span
        # support should be {0,1,6}; use columns
        m=mu64[:,[0,1,6]]
        cmat=np.array([[tab[(c0-c)%7] for c in (0,1,6)] for c0 in range(7)])
        conv=m@cmat.T   # (N,7)
        best_c=conv.argmin(axis=1); best_conv=conv[np.arange(len(conv)),best_c]
        tot=R21+best_conv
        order=np.argsort(tot); ii=int(order[0])
        R_A0=float(R0+conv[0,0])  # tD=0,c0=0 is zero coset of A? tC=tD=0
        R_Amax0=R0+float(m[0,0]*tab[0]+m[0,1]*tab[1]+m[0,2]*tab[6])
        minval=float(tot[ii]); delta_A=R_A0-minval
        # verify zero coset of A is tC=0,tD=0 -> value conv[0,0]
        tD_best=ii; c0_best=int(best_c[ii]); tC_best=(c0_best*t21)%7
        tD_vec=L.L.decode_mod7(int(tD_best),7)
        # q vectors
        def q_of_n21_coservec(vec):
            code=enc(np.asarray(vec,dtype=np.int64)%7)
            return q_coset(code)
        qB0,w0,sz0=q_coset(0)
        qBtD,wt_,sz=q_coset(tD_best)
        # x coords at t=(0,0) and t=(tC_best,tD_best)
        qx0=sum(m[0,ci]*qn21[(0-c)%7] for ci,c in enumerate((0,1,6)))
        # mu at tD_best: m[tD_best]
        mt=m[tD_best]
        qxt=sum(mt[ci]*qn21[(c0_best-c)%7] for ci,c in enumerate((0,1,6)))
        qA0=np.concatenate([qB0,qx0]); qAt=np.concatenate([qBtD,qxt])
        # fixed point of H(p)=max_k (1-p)qA0+p qAt
        lo,hi=0.0,1.0
        for _ in range(200):
            mid=0.5*(lo+hi)
            if float(((1-mid)*qA0+mid*qAt).max())<=mid: hi=mid
            else: lo=mid
        pstarA=hi
        gamma=(R_A0-delta_A*pstarA)/42.0
        rec=dict(j=int(j),R_A0=R_A0,min=minval,delta_A=delta_A,tD_best_vec=tD_vec,
                 c0_best=c0_best,tC_best=[int(x) for x in tC_best],
                 mu_tD=[float(x) for x in m[tD_best]],pstarA=pstarA,gamma=gamma,
                 gamma_minus_gamma21=gamma-0.04507545880914502,
                 qA0_max=float(qA0.max()),qAt_max=float(qAt.max()),
                 p_a=float(m[0,1]+m[0,2]),p_t=float(m[tD_best,1]+m[tD_best,2]))
        res[str(j)]=rec
        print(rec,flush=True)
    res["_elapsed"]=round(time.time()-t0,2)
    (OUT/"06_alt_inner.json").write_text(json.dumps(res,indent=1))
    print("elapsed",res["_elapsed"])
if __name__=="__main__": main()
