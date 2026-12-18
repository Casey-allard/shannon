import json, math, sys
import numpy as np
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, pair_type_law_from_set
for d,nm in [(2,'witness_k2_10.json'),(3,'witness_k3_33.json'),(5,'witness_k5_367.json')]:
    ex=build_K(d,exact=True); ty=ex['types']; N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0); K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]
    words=json.load(open('/home/callard/shannon/external/c7_proof_bundle/certificates/'+nm))['words']
    _,a=pair_type_law_from_set(words); a=np.array(a)
    c=1.0/(2*math.cos(math.pi/7.0))
    hv=np.array([1.0 if ty[i]==tuple([d]+[0]*3) else (c if (ty[i][1]==1 and sum(ty[i][2:])==0) else 0.0) for i in range(len(ty))])
    print(d,'sum a_t h_t=',float(a@hv),' (should be 1) ', 'edge mass',float(a[np.array([sum(t[1:])>0 and all(x==0 for x in t[2:]) for t in ty])].sum()))
