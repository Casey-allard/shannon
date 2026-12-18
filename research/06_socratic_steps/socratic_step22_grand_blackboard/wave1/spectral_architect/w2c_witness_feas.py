import json, math, sys
import numpy as np
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/type_lp_beyond')
from qpsi_lib import build_K, edge_mask, pair_type_law_from_set
CERT='/home/callard/shannon/external/c7_proof_bundle/certificates'
for d,nm in [(2,'witness_k2_10.json'),(3,'witness_k3_33.json')]:
    words=json.load(open(CERT+'/'+nm))['words']
    ty,a=pair_type_law_from_set(words); a=np.array(a)
    ex=build_K(d,exact=True); N=ex['N']; ka=ex['K_alg']
    al=2.0*math.cos(2.0*math.pi/7.0); K=ka[0].astype(float)+ka[1].astype(float)*al+ka[2].astype(float)*al**2
    phi=K/N[:,None]; em=edge_mask(ty); i0=ty.index(tuple([d]+[0]*3))
    print('d',d,'a0',a[i0],'sum a',a.sum(),'edge mass',a[em].sum(),'min phi.a',(phi@a).min(),'argmin',np.argmin(phi@a))
    print('   #negative phi entries', int((phi@a< -1e-9).sum()), 'num types',len(ty))
