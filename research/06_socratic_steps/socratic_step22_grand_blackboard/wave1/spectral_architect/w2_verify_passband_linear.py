"""w2_verify_passband_linear.py: verify that P_pass >= (theta/7)^d is a Delsarte-LP consequence.

Derivation: h = product Lovasz dual; sum_m hhat_m N_m X_m = sum_t a_t (sum_m hhat_m K_m(t))
 = 7^d sum_t a_t h(t) = 7^d a_0  (edge types have a_t=0; h=0 on non-edges, h(0)=1).
Since X_m>=0 and hhat_m<=hhat_0 for m3=0, hhat=0 for m3>0:
  7^d = sum_{m3=0} hhat_m N_m X_m <= hhat_0 * 7^d P_pass -> P_pass >= 1/hhat_0 = (theta/7)^d.
Check numerically on witnesses and on LP optimal/min-Ppass solutions.
"""
import json, math, sys
import numpy as np
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask, pair_type_law_from_set

TH=7.0*math.cos(math.pi/7.0)/(1.0+math.cos(math.pi/7.0))
lam_min=2.0*math.cos(2.0*math.pi*3/7.0)   # -1.8019377
def hhat1(k):
    lk=2.0*math.cos(2.0*math.pi*k/7.0)
    return 1.0-lk/lam_min

def hhat_vec(ty):
    out=[]
    for t in ty:
        # representative: t0 zeros (freq 0), t1 of class 1 (freq +-1), ...
        v=hhat1(0)**t[0]*hhat1(1)**t[1]*hhat1(2)**t[2]*hhat1(3)**t[3]
        out.append(v)
    return np.array(out)

for d,nm in [(2,'witness_k2_10.json'),(3,'witness_k3_33.json'),(5,'witness_k5_367.json')]:
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0); K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]
    words=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/'+nm))['words']
    _,a=pair_type_law_from_set(words); a=np.array(a)
    X=phi@a; hh=hhat_vec(ty)
    print('d',d,'sum hhat N X =',float(hh@ (N*X)),'7^d=',7**d,
          ' Ppass=',float((N*X)[np.array([t[3]==0 for t in ty])].sum()/7**d),
          ' hhat0=',float(hh[ty.index(tuple([d]+[0]*3))]))
    # identity from a alone
    print('   sum_t a_t: h=1 only at t=0? contribution a0 =',a[ty.index(tuple([d]+[0]*3))], ' sum h_t a_t =',float(sum(a[i]*(1 if ty[i]==tuple([d]+[0]*3) else (1.0/(2*math.cos(math.pi/7.0)) if sum(ty[i][1:])==1 and ty[i][3]==0 else 0)) for i in range(len(ty)))))
