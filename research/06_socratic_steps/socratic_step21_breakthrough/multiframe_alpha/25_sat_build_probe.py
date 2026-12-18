#!/usr/bin/env python3
"""Round 4: build CNF for "independent set >= 368 in U_lowe_K6" with several cardinality encodings; print sizes."""
import numpy as np, time, sys
from pysat.card import CardEnc, EncType
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P)
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
E=np.argwhere(np.triu(A,1)); print('n',n,'edges',len(E))
for nm in ['totalizer','seqcounter','cardnetwrk','sortnetwrk','kmtotalizer','mtotalizer','ladder']:
    enc=getattr(EncType,nm); t0=time.time()
    try:
        cnf=CardEnc.atleast(lits=list(range(1,n+1)), bound=368, top_id=n, encoding=enc)
        print(nm,'nv',cnf.nv,'clauses',len(cnf.clauses),'%.1fs'%(time.time()-t0), flush=True)
    except Exception as e: print(nm,'ERR',repr(e)[:200])