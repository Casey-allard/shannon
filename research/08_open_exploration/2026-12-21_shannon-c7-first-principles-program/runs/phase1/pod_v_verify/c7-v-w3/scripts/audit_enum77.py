#!/usr/bin/env python3
"""Audit Pod T phase-1 77-support monomial matching enumeration and hitting set."""
import json, os, sys, itertools
import numpy as np
from fractions import Fraction as F
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import coo_matrix, lil_matrix
HERE=os.path.dirname(os.path.abspath(__file__))
POD=os.path.normpath(os.path.join(HERE,'..','..','..','pod_t_tensor','agents'))
P=7
A7=[[1 if (i-j)%7 in (1,6) else 0 for j in range(7)] for i in range(7)]
def adj(u,v): return u==v or A7[u][v]==1
def mask(t):
    m=0
    if adj(t[0],t[1]): m|=1
    if adj(t[0],t[2]): m|=2
    if adj(t[1],t[2]): m|=4
    return m
def support(fam):
    ms={'357':(3,5,7),'367':(3,6,7),'567':(5,6,7)}[fam]
    return [t for t in itertools.product(range(7),repeat=3) if mask(t) in ms]
out={}
w4=json.load(open(os.path.join(POD,'c7-t-w4','outputs','enum77_F357.json')))
print('w4 F357 counts:', {k:w4[k] for k in ['support_size','num_4_matchings','num_orbit_reps','num_feasible_orbit_reps','num_feasible_D']})
# 1) verify representative weights all integral and satisfy w(D)=0, w(other)>=1 exactly
reps=w4['representative_weights']; bad_w=0; nonint=0
for key,rec in reps.items():
    D=set(tuple(t) for t in rec['D']); W=rec['weights']
    for row in W:
        for x in row:
            if abs(x-round(x))>1e-9: nonint+=1
    al,be,ga=[[round(x) for x in row] for row in W]
    for t in support('357'):
        v=al[t[0]]+be[t[1]]+ga[t[2]]
        if t in D:
            if v!=0: bad_w+=1; break
        else:
            if v<1: bad_w+=1; break
print('representative weights: count',len(reps),'nonintegral entries',nonint,'exact violations',bad_w)
# 2) verify w4 feasible_D == w2 matchings77_357 D, all distinct coord matchings in support
w2=json.load(open(os.path.join(POD,'c7-t-w2','outputs','matchings77_357.json')))
S357=set(support('357'))
D4=set(tuple(sorted(tuple(t) for t in D)) for D in w4['feasible_D'])
D2=set(tuple(sorted(tuple(t) for t in D)) for D in w2['D'])
print('w4==w2 D sets:',D4==D2,'w4',len(D4),'w2',len(D2))
okmatch=0; badmatch=0
for D in D4:
    if len(D)==4 and all(t in S357 for t in D) and len({t[0] for t in D})==4 and len({t[1] for t in D})==4 and len({t[2] for t in D})==4:
        okmatch+=1
    else: badmatch+=1
print('all feasible D are 4-tuples in support with distinct coords per mode:',okmatch,badmatch)
# 3) independent hyperedges + min hitting set for all three families
diag=set((v,v,v) for v in range(7))
res={}
for fam in ['357','367','567']:
    Sf=support(fam); OFF=[t for t in Sf if t not in diag]; idx={t:i for i,t in enumerate(OFF)}
    dat=json.load(open(os.path.join(POD,'c7-t-w2','outputs',f'matchings77_{fam}.json')))
    Ds=[tuple(tuple(t) for t in D) for D in dat['D']]
    E=sorted(set(frozenset(idx[t] for t in D if t not in diag) for D in Ds if any(t not in diag for t in D)))
    rows=[];cols=[];data=[]
    for r,e in enumerate(E):
        for j in e: rows.append(r);cols.append(j);data.append(1.0)
    A=coo_matrix((data,(rows,cols)),shape=(len(E),len(OFF))).tocsr()
    sol=milp(np.ones(len(OFF)), integrality=np.ones(len(OFF)), bounds=Bounds(0,1), constraints=LinearConstraint(A,1.0,np.inf))
    Z=[OFF[i] for i in range(len(OFF)) if sol.x[i]>0.5]
    res[fam]={'support':len(Sf),'offdiag':len(OFF),'n_D':len(Ds),'n_hyperedges':len(E),
              'size_hist':{k:sum(1 for e in E if len(e)==k) for k in range(1,5)},
              'min_hitting_status':int(sol.status),'min_hitting':int(round(sol.fun)),
              'Z_size':len(Z),'max_escape_offdiag':len(OFF)-len(Z),
              'hits_all':all(any(Z[j] is not None for j in []) or bool(e & {idx[z] for z in Z}) for e in E)}
# independent check of the 357 hyperedges/counts from w4 vs w2
print('all-family hitting results:',{k:{kk:vv for kk,vv in v.items() if kk!='hits_all'} for k,v in res.items()})
out={'w4_counts':{k:w4[k] for k in ['support_size','num_4_matchings','num_orbit_reps','num_feasible_orbit_reps','num_feasible_D']},'weights_nonintegral_entries':nonint,'weights_exact_violations':bad_w,'w4_eq_w2':D4==D2,'matching_ok':badmatch==0,'hitting':res}
json.dump(out,open(os.path.join(HERE,'..','outputs','audit_enum77.json'),'w'),indent=1)
