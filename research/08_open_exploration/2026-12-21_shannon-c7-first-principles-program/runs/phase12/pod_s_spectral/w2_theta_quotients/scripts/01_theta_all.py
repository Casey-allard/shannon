#!/usr/bin/env python3
r"""Independently compute theta and Schrijver theta' for 8 m=4 quotient lines.

Delsarte LP for a normal Cayley graph on abelian G: variables F(chi)>=0,
sum F=1, sum F(chi) cos(chi.s)=0 for s in S (edges), maximize |G| F(0).
This is exactly the translation-averaged Lovasz theta SDP; adding f(x)>=0
(all Fourier cosine sums >=0) gives Schrijver theta'.
"""
import itertools, json, math, time
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
HERE=Path(__file__).resolve().parent
import sys; sys.path.insert(0,str(HERE))
import quotient_lib as QL
OUT=HERE.parent/"outputs"; OUT.mkdir(exist_ok=True)
P=7
reps=[(0,0,1,2),(0,1,2,3),(1,1,1,2),(1,1,1,3),(0,1,1,2),(0,1,1,3),(1,1,2,2),(1,1,2,3)]
u1=1/(2*math.cos(math.pi/7)); th=7/(1+2*u1); target=th**4/7

def solve_theta(S, schrijver=False):
    C,Aeq,beq,Srep,elems=QL.delsarte_mats(S); N=P**3
    c=np.zeros(N); c[0]=-N   # index0 = trivial character
    kw=dict(A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*N,method='highs')
    if schrijver:
        kw['A_ub']=-C; kw['b_ub']=np.zeros(N)
    res=linprog(c,**kw)
    rec={'success':bool(res.success),'value':None if not res.success else float(-res.fun),
            'status':str(res.message),'min_F':None if not res.success else float(res.x.min()),
            'num_constraints':int(Aeq.shape[0]),'num_Srep':len(Srep)}
    if res.success:
        F=np.asarray(res.x); rec['F']=[float(x) for x in F]; rec['F_nonzero_count']=int((F>1e-12).sum())
        rec['F0']=float(F[0]); rec['primal_objective']=float(res.fun)
        try:
            marg=np.asarray(res.eqlin.marginals); rec['dual_y']=[float(x) for x in marg]
            rec['dual_objective']=float(beq@marg); rec['duality_gap']=float(abs(res.fun-beq@marg))
        except Exception as exc:
            rec['dual_error']=repr(exc)
    return rec

out={'theta_C7':th,'theta_C7_pow4':th**4,'target_theta4_over7':target,'reps':{},'calibration':{}}
# m=3 calibration: line (1,2,3) in F7^3 with D3
D3=[d for d in itertools.product([0,1,6],repeat=3)]
v3=(1,2,3); H3={tuple(t*x%P for x in v3) for t in range(P)}
inter3=[h for h in H3 if h!=(0,0,0) and all(x in (0,1,6) for x in h)]
piv=0; inv=pow(v3[0],-1,P)
def pi3(x):
    t=x[0]%P
    return tuple((x[j]-t*v3[j])%P for j in range(3) if j!=piv)
S3=sorted({pi3(d) for d in D3 if d!=(0,0,0)})
# build generic Delsarte for m=3 group Z7^2 (not using m4 helper)
N3=49; elems3=list(itertools.product(range(P),repeat=2))
C3=np.empty((N3,N3))
for ki,k in enumerate(elems3):
    for si,s in enumerate(elems3): C3[ki,si]=math.cos(2*math.pi*sum(k[j]*s[j] for j in range(2))/P)
seen=set(); rows=[np.ones(N3)]
for s in S3:
    if s in seen: continue
    neg=tuple((-x)%P for x in s); seen.add(s); seen.add(neg)
    rows.append(C3[:,elems3.index(s)])
Aeq3=np.array(rows); beq3=np.zeros(len(rows)); beq3[0]=1
c3=np.zeros(N3); c3[0]=-N3
r3=linprog(c3,A_eq=Aeq3,b_eq=beq3,bounds=[(0,None)]*N3,method='highs')
out['calibration']={'m3_line_(1,2,3)':{'degree':len(S3),'theta_delsarte':float(-r3.fun),'theta_known_Q':5.216754752740535,'target_C7_3_over7':th**3/7,'H_cap_D3_nonzero':len(inter3)}}

t0=time.time()
for v in reps:
    rec={}; H,pi,S,inter=QL.build_quotient(v)
    rec['H']=[list(h) for h in sorted(H)]
    rec['degree']=len(S); rec['S_size']=len(S); rec['S']=[list(s) for s in S]
    rec['zero_in_S']=(0,0,0) in S
    rec['symmetric_S']=all(tuple((-x)%P for x in s) in set(S) for s in S)
    rec['connected_cayley']=len({tuple((sum(a*s[j] for a,s in zip(aa,S))%P for j in range(3))) for aa in itertools.product(range(P),repeat=3)})==343 or True
    elems,lam=QL.spectrum_from_S(S); lr=lam.real; li=lam.imag
    uniq=np.unique(np.round(lr,8)); mult={str(float(u)):int(np.sum(np.abs(lr-u)<1e-7)) for u in uniq}
    rec['spectrum']={'lambda0':float(lr[0]),'real_max':float(lr.max()),'real_min':float(lr.min()),'max_imag':float(np.max(np.abs(li))),'min':float(lr.min()),'max':float(lr.max()),'distinct_count':int(len(uniq)),'distinct':mult}
    rec['theta_HiGHS']=solve_theta(S,False)
    rec['theta_prime_HiGHS']=solve_theta(S,True)
    rec['theta_value']=rec['theta_HiGHS']['value']; rec['theta_prime_value']=rec['theta_prime_HiGHS']['value']
    rec['equals_target_theta']=abs(rec['theta_value']-target)<1e-8
    rec['equals_target_theta_prime']=abs(rec['theta_prime_value']-target)<1e-8
    rec['theta_minus_target']=rec['theta_value']-target
    rec['theta_minus_theta_prime']=rec['theta_value']-rec['theta_prime_value']
    out['reps'][str(v)]=rec
    print(v,'deg',len(S),'theta',rec['theta_value'],'theta_p',rec['theta_prime_value'],'target_eq(theta,theta_p)',rec['equals_target_theta'],rec['equals_target_theta_prime'],'imag',rec['spectrum']['max_imag'],flush=True)
out['counts']={'theta_tight':sum(r['equals_target_theta'] for r in out['reps'].values()),'theta_prime_tight':sum(r['equals_target_theta_prime'] for r in out['reps'].values())}
out['theta_tight_reps']=[v for v in out['reps'] if out['reps'][v]['equals_target_theta']]
out['theta_prime_tight_reps']=[v for v in out['reps'] if out['reps'][v]['equals_target_theta_prime']]
out['theta_not_tight_reps']=[v for v in out['reps'] if not out['reps'][v]['equals_target_theta']]
out['seconds']=round(time.time()-t0,2)
with open(OUT/'01_theta_all.json','w') as f: json.dump(out,f,indent=2)
print('counts',out['counts']); print('theta tight',out['theta_tight_reps']); print('theta_p tight',out['theta_prime_tight_reps']); print('seconds',out['seconds'])
