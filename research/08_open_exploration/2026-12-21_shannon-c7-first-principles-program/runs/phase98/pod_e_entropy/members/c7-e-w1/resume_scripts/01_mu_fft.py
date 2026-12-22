#!/usr/bin/env python3
"""Phase98 w1: exact conditional distributions mu_t(c)=P(a.y=c | coset t) of
atoms via Fourier pushforward of the ternary cube under y -> (Ky, a.y)."""
import json, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
MEMBER=HERE.parent
P97=MEMBER.parents[3]/"phase97"/"pod_e_entropy"/"members"/"c7-e-w1"/"scripts"
sys.path.insert(0,str(P97))
import lib96 as L
import lib95 as M
OUT=MEMBER/"resume_outputs"; OUT.mkdir(exist_ok=True)
U=L.U

def digits_all(N,d):
    x=np.arange(N,dtype=np.int64)
    out=np.empty((N,d),dtype=np.int64)
    for i in range(d):
        out[:,i]=x%7; x//=7
    return out

def mu_fft(K,a,verbose=True):
    """K: r x n kernel int; a: length n functional. Returns mu shape (7^r,7),
    R_coset_weight Z (constant), and shape info."""
    K=np.asarray(K,dtype=np.int64)%7
    a=np.asarray(a,dtype=np.int64)%7
    r,n=K.shape
    Ns=7**r
    val=(1.0+2.0*U*np.cos(2*np.pi*np.arange(7)/7.0))
    dig=digits_all(Ns,r)              # (Ns,r) digits s_i at column i
    sK=(dig@K)%7                      # (Ns,n)
    H=np.empty((Ns,7),dtype=np.float64)
    for lam in range(7):
        v=(sK+lam*a[None,:])%7
        pr=np.ones(Ns,dtype=np.float64)
        for j in range(n):
            pr*=val[v[:,j]]
        H[:,lam]=pr
    del sK,v
    H8=H.reshape((7,)*8)
    W=np.fft.fftn(H8).real/(7**8)
    W=W.reshape(Ns,7)
    Z=(1.0+2.0*U)**n/(7**r)
    mu=W/Z
    if verbose:
        print("mu_fft r",r,"n",n,"Ns",Ns,"Z",Z,"max|sum-1|",float(np.abs(mu.sum(axis=1)-1).max()),flush=True)
    return mu,Z

if __name__=="__main__":
    t0=time.time(); res={}
    # n21 with a = e_10 (best coordinate of n21)
    a=np.zeros(21,dtype=np.int64); a[10]=1
    if (OUT/"mu_n21_e10.npy").exists():
        mu=np.load(OUT/"mu_n21_e10.npy").astype(np.float64)
        Z=(1.0+2.0*U)**21/(7**7)
        print("loaded cached mu",mu.shape,flush=True)
    else:
        mu,Z=mu_fft(L.L.K21_NP,a)
        np.save(OUT/"mu_n21_e10.npy",mu.astype(np.float64))
    # verify zero coset against qstats
    R21=L.spectrum(21)["Rphi"].astype(np.float64); R12=L.spectrum(12)["Rphi"].astype(np.float64)
    t21=L.TSTAR["n21"]
    # find t* code
    cstar=int(L.L.encode_mod7(t21[None,:])[0])
    print("t* code n21",cstar,"R0",R21[0],"Rt*",R21[cstar],"delta",R21[0]-R21[cstar])
    # zero coset mu: compare q0[10]=0.496853 -> P(c=0)=1-p; P(+-1)=p/2
    m0=mu[0]
    print("mu_0:",[float(x) for x in m0], "support>1e-12:",np.flatnonzero(m0>1e-12).tolist())
    # support check all rows
    supp=np.abs(mu).max(axis=0)
    print("max over t of mu[:,c]:",[float(x) for x in supp])
    # q0 from mu for coordinate a.y = y_10: P(y_10 != 0)=mu0(1)+mu0(6)
    print("p from mu_0:",float(m0[1]+m0[6]))
    # R for n42 = F2(C=n21 outer, D=n21, a=e10, t*=t21)
    # R_A(tC,tD) = R_D(tD)+sum_c mu[tD,c] R_C(tC - c t*)
    # compute class0 conv: for each tD, mu0*R(tC)+mu1*R(tC - t*)+mu6*R(tC + t*)
    # wait sign: target tC - c t* per formula with c=a.y in {0,1,6}; c*t* shifts.
    # build code shifts for C=n21: code(t + s*t*)
    r=7; N=7**r
    dig=digits_all(N,r)
    def shift_code(delta_t):
        dt=(np.asarray(delta_t,dtype=np.int64))%7
        nd=(dig+dt[None,:])%7
        pw=7**np.arange(r)
        return nd@pw
    ps=shift_code(t21); nps=shift_code((-t21)%7)
    mu64=mu.astype(np.float64)
    # conv at tC=0: sum_c mu(c) R(-c t*) = mu0 R(0)+mu1 R(-t*)+mu6 R(t*)
    # values for c0 in span: tC = c0*t*, c0=0..6 -> R(c0 t* - c t*)
    tab21=np.array([R21[int(L.L.encode_mod7(((cc*t21)%7)[None,:])[0])] for cc in range(7)])
    print("tab21",tab21)
    # conv matrix: c0 x c weight R((c0-c) t*)
    cmat=np.array([[tab21[(c0-c)%7] for c in (0,1,6)] for c0 in range(7)])
    conv_c0=mu64[:,[0,1,6]]@cmat.T   # (N,7)
    best_c=np.argmin(conv_c0,axis=1)
    best_conv=conv_c0[np.arange(N),best_c]
    tot0=R21.astype(np.float64)+best_conv
    order=np.argsort(tot0)
    print("min R_A class0:",tot0[order[0]],"at tD code",int(order[0]),"vec",L.L.decode_mod7(int(order[0]),7),"c0",int(best_c[order[0]]))
    print("R_A(0,0) check: R21[0]+conv[0]:",R21[0]+conv_c0[0])
    print("argmin tD=0 conv0:",conv_c0[0])
    # reference closure n42 R
    print("closure target 1.8934998254350546")
    # look at top 8
    for ii in order[:8]:
        print("  tD",int(ii),"vec",L.L.decode_mod7(int(ii),7),"R_D",round(float(R21[ii]),12),"conv",round(float(best_conv[ii]),12),"c0",int(best_c[ii]),"tot",round(float(tot0[ii]),12))
    res["n42_class0_min"]=float(tot0[order[0]]); res["argmin_tD"]=int(order[0]); res["argmin_vec_tD"]=L.L.decode_mod7(int(order[0]),7)
    res["argmin_c0"]=int(best_c[order[0]]); res["R42_at_00"]=float(R21[0]+conv_c0[0,0]); res["R42_closure"]=1.8934998254350546; res["R42_min"]=float(tot0[order[0]]); res["delta42"]=float(R21[0]+conv_c0[0,0]-tot0[order[0]]); res["top8"]=[dict(tD=int(ii),vec=L.L.decode_mod7(int(ii),7),RD=float(R21[ii]),conv=float(best_conv[ii]),c0=int(best_c[ii]),tot=float(tot0[ii])) for ii in order[:8]]
    res["time_mu"]=round(time.time()-t0,2)
    (OUT/"01_mu_n21.json").write_text(json.dumps(res,indent=1))
    print("elapsed",round(time.time()-t0,2))
