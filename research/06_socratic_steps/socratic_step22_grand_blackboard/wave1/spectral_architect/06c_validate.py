import json, math
import numpy as np

def mat(q,off):
    M=np.zeros((q,q))
    for i in range(q): M[i,i]=1.0; M[i,(i+1)%q]=off; M[i,(i-1)%q]=off
    return M
U1=1.0/(2*math.cos(math.pi/7))
def apply_mixed(p,d,k,beta=1.0,q=7):
    L=mat(q,U1); Q=mat(q,beta); X=p.reshape((q,)*d)
    for ax in range(d):
        Mx=L if ax<d-k else Q
        X=np.tensordot(Mx,X,axes=([1],[ax])); X=np.moveaxis(X,0,ax)
    return X.reshape(-1)

d=json.load(open("../stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert_out.json")) if False else None
import os
p0="/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert_out.json"
dd=json.load(open(p0))
t=dd["thm_U21_1_mixed_spectrum_and_staircase"]
for key,dim in [("d3_k1_b1",3),("d3_k1_binf",3)]:
    v=t[key]; coords=np.array(v["witness_coords"]); psi=float(v["psi"]); E=1.0/psi
    d=3; k=1; beta=1.0 if key.endswith("b1") else 1.0/U1
    N=7**d; idx=np.zeros(len(coords),dtype=int)
    for ax in range(d): idx=idx*7+coords[:,ax]
    Mss=np.zeros((len(idx),len(idx)))
    for a in range(len(idx)):
        for b in range(len(idx)):
            df=np.abs(coords[a]-coords[b]); df=np.minimum(df,7-df); ok=np.all(df<=1)
            if ok:
                Mss[a,b]=U1**np.sum(df[:d-k])*beta**np.sum(df[d-k:])
    # solve Mss p = E * 1
    try:
        p=np.linalg.solve(Mss,E*np.ones(len(idx)))
        print(key,"p min",p.min(),"sum",p.sum(),"energy",p@Mss@p,"target E",E)
        print("indices",idx[:10], "p[:5]",p[:5])
    except Exception as ex: print("solve err",ex)
