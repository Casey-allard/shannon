"""Generate additional sparse escape supports for P3 (<=20 offdiag) and 77
(<=34 offdiag), compute exact ranks and test coordinate/block D4 certificates."""
import sys; sys.dont_write_bytecode=True
import os,json,itertools,time
import numpy as np
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE)
from lib_p2 import *

OUT=os.path.join(HERE,'..','outputs')
def main():
    rng=np.random.default_rng(20261221)
    results={}
    for which,target,N in [('p3',20,60),('77',34,45)]:
        off,he,sup=load_hyperedges(which)
        off=list(off)
        print('===',which,'offdiag',len(off),'hyperedges',len(he),flush=True)
        supports={}
        for trial in range(N):
            O=random_max_escape(off,he,rng,target_size=target)
            assert escape_free(O,he)
            supports[frozenset(O)]=supports.get(frozenset(O),0)+1
        print(' distinct maximal escape supports:',len(supports),'size dist:',{k:sum(1 for s in supports if len(s)==k) for k in sorted(set(map(len,supports)))},flush=True)
        recs=[]
        maxrank_drop=0
        for si,(O,count) in enumerate(sorted(supports.items(),key=lambda kv:(-len(kv[0]),sorted(kv[0])))[:60]):
            T=build_tensor({t:1 for t in O})
            r=ranks3_exact(T)
            qs=[r[k]['Q'] for k in ('(0,)','(1,)','(2,)')]
            rec={'size':len(O),'O':sorted([list(t) for t in O]),'ranks_allones':r,'ranks_tuple':qs}
            if any(x<7 for x in qs):
                rec['coord_cert_allones']=coordinate_cert(T)
                if not rec['coord_cert_allones']:
                    bc=block_cert_mod(T,p=101)
                    if bc:
                        xq=verify_block_cert_Q(T,bc['blocks'])
                        rec['block_cert_Q_ok']=xq is not None
                        rec['block_cert_blocks']=bc['blocks']
                recs.append(rec)
                print(' rankdrop',si,'size',len(O),'ranks',qs,'coord',rec.get('coord_cert_allones'),'block',rec.get('block_cert_Q_ok'),flush=True)
            elif si<5:
                recs.append(rec)
        results[which]={'num_distinct_supports':len(supports),'rank_drop_records':recs}
        with open(os.path.join(OUT,f'escape_search_{which}.json'),'w') as fh:
            json.dump(results[which],fh,indent=1)
    print('done',flush=True)
if __name__=='__main__': main()
