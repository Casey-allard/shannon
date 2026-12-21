"""Generate additional 77-support escape supports (size up to 34) via random-weight
MILP independent-set solves on the hypergraph of feasible monomial-degeneration
hyperedges; compute exact all-ones ranks and certificate hits."""
import sys; sys.dont_write_bytecode=True
import os,json,time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib_p2 import *

OUT=os.path.join(HERE,'..','outputs')
def main():
    off,he,sup=load_hyperedges('77'); off=sorted(off); idx={t:i for i,t in enumerate(off)}
    A=np.zeros((len(he),len(off)))
    for r,e in enumerate(he):
        for t in e: A[r,idx[t]]=1
    ub=np.array([len(e)-1 for e in he],dtype=float)
    rng=np.random.default_rng(20261222)
    found={}
    t0=time.time()
    for trial in range(40):
        if trial==0: c=np.ones(len(off))
        else: c=0.3+rng.random(len(off))*0.7
        res=milp(c=-c,integrality=np.ones(len(off)),bounds=Bounds(0,1),
                 constraints=LinearConstraint(A,lb=np.full(len(he),-np.inf),ub=ub),
                 options={'time_limit':20})
        if res.x is None: print('trial',trial,'status',res.status,res.message,flush=True); continue
        O=frozenset(off[i] for i in range(len(off)) if res.x[i]>0.5)
        if not escape_free(O,he): print('bad',trial); continue
        if O not in found:
            found[O]=trial
            T=build_tensor({t:1 for t in O})
            r=ranks3_exact(T)
            qs=[r[k]['Q'] for k in ('(0,)','(1,)','(2,)')]
            coord=coordinate_cert(T)
            bc_ok=None; blocks=None
            if not coord:
                bc=block_cert_mod(T,p=101)
                if bc:
                    xq=verify_block_cert_Q(T,bc['blocks'])
                    bc_ok=xq is not None; blocks=bc['blocks']
            print('trial',trial,'new O size',len(O),'exact ranks',qs,'coord',coord,'block',bc_ok,flush=True)
            found[O]=(trial,{"size":len(O),"O":[list(t) for t in sorted(O)],"ranks":r,"ranks_tuple":qs,
                             "coord_cert":coord,"block_cert_blocks":blocks,"block_cert_Q_ok":bc_ok})
    rows=[v[1] for v in found.values() if isinstance(v,tuple)]
    hist={}
    for x in rows: hist[x['size']]=hist.get(x['size'],0)+1
    print('distinct supports',len(rows),'size hist',hist,'time',round(time.time()-t0,1),flush=True)
    with open(os.path.join(OUT,'escape77_milp.json'),'w') as fh:
        json.dump({"num_supports":len(rows),"size_hist":hist,"supports":rows},fh,indent=1)
if __name__=='__main__': main()
