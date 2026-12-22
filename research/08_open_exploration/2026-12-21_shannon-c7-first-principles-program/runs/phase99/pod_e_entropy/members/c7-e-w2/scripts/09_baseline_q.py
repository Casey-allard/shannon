#!/usr/bin/env python3
"""p99-w2: q0/qt vectors and H-map fixed point p* for n63 baseline j=34 and tie candidates."""
import json
from pathlib import Path
import numpy as np
sdir=Path(__file__).resolve().parent; W=sdir.parent; OUT=W/'outputs'
runs=sdir.parents[4]
# use float q vectors from phase97 exact tokens for consistency
tok=json.loads((runs/'phase97'/'pod_e_entropy'/'members'/'c7-e-w2'/'outputs'/'02_exact_tokens.json').read_text())
q0=np.array([float(x) for x in tok['A']['21']['q0']]); qt=np.array([float(x) for x in tok['A']['21']['qt']])
q10=q0[10]; q13=q0[13]; qt13=qt[13]
pstar=0.526047541800843515323827385989659804076866996857
# n42 j10 q vectors zero and t* coset
q42_z0=q0.copy(); q42_zt=qt.copy()
q42_x=(1-q10)*q0+q10*qt
q42_0=np.concatenate([q42_z0,q42_x])
q42_t=np.concatenate([q42_zt,q42_x])
# n42 j13 zero and t* coset
q42j13_x=(1-q13)*q0+q13*qt
q42j13_0=np.concatenate([q0,q42j13_x])
q42j13_t=np.concatenate([qt,(1-qt13)*q0+qt13*qt])
# n63 baseline j42=10,j63=34 (x13 of n42)
q34=(1-q10)*q0[13]+q10*qt[13]
q63_v=(1-q34)*q0+q34*qt
q63_base_0=np.concatenate([q42_0,q63_v])
q63_base_t=np.concatenate([q42_t,q63_v])
# n63 baseline j42=10,j63=j z-block generic (argmin t*):
def n63z_q(j):
    qv=(1-q0[j])*q0+q0[j]*qt
    return np.concatenate([q42_0,qv]), np.concatenate([q42_t,qv])
# n63 (j42=13,j63=13) z-block
q42j13_0_min= np.concatenate([q0,q42j13_x])
q42j13_t_min= np.concatenate([qt,(1-qt13)*q0+qt13*qt])
q63tie_v=(1-q0[13])*q0+q0[13]*qt
q63tie_0=np.concatenate([q42j13_0,q63tie_v])
q63tie_t=np.concatenate([q42j13_t,q63tie_v])
def pstar_of(q0v,qtv):
    diff=qtv-q0v
    cand=np.where(diff>0,q0v/(1-diff),q0v)
    k=int(cand.argmax()); return float(cand[k]),k,float(diff[k]),float(q0v[k]),float(qtv[k])
out={}
for name,(a,b) in {'n63_base_j34':(q63_base_0,q63_base_t),'n63j13_tie':(q63tie_0,q63tie_t),
                    'n42_j10':(q42_0,q42_t),'n42_j13':(q42j13_0,q42j13_t)}.items():
    ps,k,lam,qa,qb=pstar_of(a,b)
    Hval=float(np.max((1-pstar)*a+pstar*b)); Hmap=max(pstar,Hval)
    print(name,'p*',repr(ps),'diff p*21',ps-pstar,'k',k,'lam',lam,'q0k',qa,'qtk',qb,
          'max q0',float(a.max()),'H(p*21)=',Hmap,'diff',Hmap-pstar)
    out[name]=dict(pstar=ps,diff_pstar21=ps-pstar,k=k,lam=lam,q0k=qa,qtk=qb,
                   maxq0=float(a.max()),H_at_pstar21=Hmap,Hdiff=Hmap-pstar,
                   q0=a.tolist(),qt=b.tolist())
(OUT/'09_baseline_q.json').write_text(json.dumps(out,indent=1))
