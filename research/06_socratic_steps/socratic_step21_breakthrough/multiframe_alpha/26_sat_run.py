#!/usr/bin/env python3
"""Round 4: SAT decision "alpha(U_lowe_K6)>=368" via pysat cardinality encoding + given solver."""
import numpy as np, time, sys, json, threading
from pysat.card import CardEnc, EncType
from pysat.solvers import Solver
R='/home/callard/shannon/research/06_socratic_steps/socratic_step21_breakthrough/multiframe_alpha'
T='/home/callard/shannon/research/06_socratic_steps/socratic_step19_blackboard/track_m'
solver_name=sys.argv[1]; enc_name=sys.argv[2]; tl=float(sys.argv[3]); tag=sys.argv[4] if len(sys.argv)>4 else ''
P=np.loadtxt(T+'/frames/U_lowe_K6.txt',dtype=np.int64); n=len(P)
D=np.abs(P[:,None,:]-P[None,:,:]); D=np.minimum(D,7-D); A=np.all(D<=1,axis=2); np.fill_diagonal(A,False)
E=np.argwhere(np.triu(A,1)).astype(int)
t0=time.time()
enc={'kmtotalizer':EncType.kmtotalizer,'mtotalizer':EncType.mtotalizer,'cardnetwrk':EncType.cardnetwrk,'totalizer':EncType.totalizer}[enc_name]
cnf=CardEnc.atleast(lits=list(range(1,n+1)), bound=368, top_id=n, encoding=enc)
clauses=[list(c) for c in cnf.clauses]+[[-int(a)-1,-int(b)-1] for a,b in E]
print(f'CNF nv={cnf.nv} clauses={len(clauses)} build {time.time()-t0:.1f}s', flush=True)
s=Solver(name=solver_name, bootstrap_with=clauses, use_timer=True)
def stop(): s.interrupt()
timer=threading.Timer(tl, stop); timer.start()
t1=time.time(); st=s.solve_limited(expect_interrupt=True); secs=time.time()-t1
timer.cancel()
res={'solver':solver_name,'enc':enc_name,'n':n,'nv':cnf.nv,'nclauses':len(clauses),'status': 'UNKNOWN' if st is None else ('SAT' if st else 'UNSAT'),'secs':secs}
if st is True:
    model=s.get_model(); sel=[i for i in range(n) if model[i]>0]
    res['sol_size']=len(sel)
    Q=P[sel]; dd=np.abs(Q[:,None,:]-Q[None,:,:]); dd=np.minimum(dd,7-dd); aa=np.all(dd<=1,axis=2); np.fill_diagonal(aa,False)
    res['independent']=bool(int(aa.sum())==0)
    np.savetxt(R+f'/results/sat_{solver_name}{tag}_sol.txt', Q, fmt='%d')
print(json.dumps(res), flush=True)
json.dump(res, open(R+f'/results/sat_{solver_name}{tag}.json','w'))