"""Exact ranks / block-ansatz certificates for the new size-7 coordinate-blocking
escape supports (P3 and F357)."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
ROOT=os.path.abspath(os.path.join(HERE,'..','..','..','..','..'))
sys.path.insert(0,os.path.join(ROOT,'phase2','pod_t_tensor','agents','c7-t-w4','scripts'))
from lib_p2 import ranks3_exact, coordinate_cert, block_cert_mod, verify_block_cert_Q, build_tensor, P
OUT=os.path.join(HERE,'..','outputs')
out={}
for which in ('p3','77'):
    d=json.load(open(os.path.join(OUT,f'coord_blocking_{which}.json')))
    rows=[]
    for si,s in enumerate(d['supports']):
        O=[tuple(t) for t in s['O']]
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
        rows.append({"idx":si,"size":len(O),"ranks_tuple":qs,"ranks_exact":r,
                     "coordinate_cert":coord,"block_cert_blocks":blocks,"block_cert_Q_ok":bc_ok})
    hist={}
    for x in rows: hist[tuple(x['ranks_tuple'])]=hist.get(tuple(x['ranks_tuple']),0)+1
    cb=sum(1 for x in rows if x['block_cert_Q_ok'])
    print(which,'supports',len(rows),'rank hist',hist,'block certs',cb,flush=True)
    out[which]={"num_supports":len(rows),"rank_hist":{str(k):v for k,v in hist.items()},"num_block_cert":cb,"rows":rows}
with open(os.path.join(OUT,'coord_blocking_exact.json'),'w') as fh: json.dump(out,fh,indent=1)
