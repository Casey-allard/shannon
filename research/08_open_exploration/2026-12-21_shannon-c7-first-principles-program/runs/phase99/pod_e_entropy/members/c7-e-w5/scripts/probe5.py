import sys,time,json
from pathlib import Path
from decimal import Decimal,getcontext
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent)); import lib94_copy as L, audit_lib as A
eng=L.N21CosetEngine(); tstar=np.array([0,0,3,0,0,6,0],dtype=int)
def code(t): return sum(int(x%7)*(7**i) for i,x in enumerate(t))
for name,tv in [('zero',np.zeros(7,int)),('tstar',tstar)]:
    rows,wt=eng.coset(tv); t0=time.time()
    res=A.trie_decimal(rows,prec=70)
    print(name,'prec70 time',round(time.time()-t0,2),'Rphi',str(res['R_phi'])[:80],flush=True)
    cache=json.load(open('../../../../../phase97/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase97_coset_cache.json'))
    c=code(tv)
    key=f'n21:{c}:330'
    if key in cache:
        ref=Decimal(cache[key]['R_phi'])
        print('cache diff',abs(res['R_phi']-ref),'cache R',str(ref)[:80])
    else:
        print('keys sample',list(cache.keys())[:10])
