"""w3_validate.py: validate fast apply_mixed and KKT support solve against cycle21 witnesses."""
import json, math
import numpy as np
import w3_mixed as wm

P0='/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle21_recovery/cycle21_ur1pp_cert_out.json'
d0=json.load(open(P0))['thm_U21_1_mixed_spectrum_and_staircase']

def build_M_SS(coords,d,k,beta=1.0,u1=None):
    if u1 is None: u1=wm.U1
    C=np.asarray(coords,int); m=len(C)
    M=np.ones((m,m))
    for ax in range(d):
        diff=(C[:,ax][:,None]-C[:,ax][None,:])%7
        diff=np.minimum(diff,7-diff)
        off=u1 if ax<d-k else beta
        M*=np.where(diff==0,1.0,np.where(diff==1,off,0.0))
    return M

for key,d,k,beta in [('d3_k1_b1',3,1,1.0),('d3_k1_binf',3,1,1.0/wm.U1),('d5_k4_b1_exact_closed_form',5,4,1.0)]:
    v=d0[key]; coords=v['witness_coords']; psi=float(v['psi']); E=1.0/psi
    M=build_M_SS(coords,d,k,beta)
    w=np.linalg.solve(M,np.ones(len(coords)))
    print(key,'psi',psi,'w min',w.min(),'sum',w.sum())
    if w.min()>0:
        p=np.zeros(7**d); idx=np.zeros(len(coords),dtype=int)
        for ax in range(d): idx=idx*7+np.asarray(coords)[:,ax]
        p[idx]=w/w.sum()
        E2=wm.energy(p,d,k,beta)
        print('   fast energy',E2,'target',E,'ratio',E2/E)
        g=wm.apply_mixed(p.reshape((7,)*d),d,k,beta).ravel()
        print('   kkt: gmin/E',g.min()/E,' (should be 1 at local min)')
