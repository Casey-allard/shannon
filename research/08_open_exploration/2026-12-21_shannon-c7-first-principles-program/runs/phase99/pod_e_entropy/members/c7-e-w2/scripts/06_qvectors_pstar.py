#!/usr/bin/env python3
"""p99-w2: exact structural q0/qt vectors for n42new (any coupling j42) and n63new
(any pair j42,j63), then fixed point p*_A of H map, effective gamma=(R0-delta*p*_A)/n.
Looks for p*>p*21 and gamma<gamma21.
"""
import json
from pathlib import Path
import numpy as np
sdir=Path(__file__).resolve().parent
W=sdir.parent; OUT=W/'outputs'
sc=json.loads((OUT/'04_scan_j.json').read_text())
qscalar=np.array(sc['qscalar'])  # (7,21,3) order 0,+1,-1
qnz=qscalar[:,:,1]+qscalar[:,:,2] # (7,21) nonzero probabilities
pstar21=0.526047541800843515323827385989659804076866996857
g21=0.0450754588091453278950621047272676807100671097336
# sanity check n21 p*
q0=qnz[0]; qt=qnz[1]
cand=np.where(qt>q0,q0/(1-(qt-q0)),q0)
print('n21 p* recomputed',repr(float(cand.max())),'at k',int(cand.argmax()),'expected',pstar21)
def n42_qvec(j42,c_s,c_t):
    # z block coords 0..20 marginal at coset t=c_t*t*
    qz=qnz[c_t].copy()
    # x block coordinates l: x coset = c_s*t* + z_j42*t* = (c_s+w)t*
    A=qscalar[c_t,j42]  # w=0,+1,-1
    qx=np.zeros(21)
    for iw,w in enumerate((0,1,-1)):
        qx+=A[iw]*qnz[(c_s+w)%7]
    return np.concatenate([qz,qx])
def n63_qvec(j42,j63,c_u,c_s,c_t):
    qw=n42_qvec(j42,c_s,c_t)
    # distribution of n42 coord j63
    if j63<21:
        B=qscalar[c_t,j63]
    else:
        l=j63-21
        A=qscalar[c_t,j42]
        B=np.zeros(3)
        for iw,w in enumerate((0,1,-1)):
            B+=A[iw]*qscalar[(c_s+w)%7,l]
    qv=np.zeros(21)
    for iv,v in enumerate((0,1,-1)):
        qv+=B[iv]*qnz[(c_u+v)%7]
    return np.concatenate([qw,qv])
def pstar_of(q0,qt):
    diff=qt-q0
    cand=np.where(diff>0,q0/(1-diff),q0)
    k=int(cand.argmax())
    return float(cand[k]),k,float(diff[k]),float(q0[k]),float(qt[k])
# n42 candidates: zero coset (c_s=0,c_t=0); minimal coset for j13 is (c_s=0,c_t=1) likely; for general use scan data tcode
s05=json.loads((OUT/'05_scan_n42_pairs.json').read_text())
def decode_tcode(tcode):
    c=int(tcode); vec=[]
    for i in range(7): vec.append(c%7); c//=7
    return vec
print('\n--- n42 candidates q/p* ---')
n42p={}
for j in range(21):
    rec=s05['n42'][str(j)]
    tvec=decode_tcode(rec['tcode'])
    # tvec is 7-dim F7^7; only scalar c t* among our minima? check
    # find scalar c such that tvec == c*t* mod7
    ts=np.array([0,0,3,0,0,6,0])
    c_t=None
    for c in range(7):
        if np.array_equal(np.array(tvec), (c*ts)%7): c_t=c
    if c_t is None:
        print('n42 j',j,'tcode non-scalar, skip q',tvec); continue
    # need s argmin: stored? in s05 n42 rec no s_a; but minima at s=0? compute M arg not stored.
    # for j13 verify; TODO compute s arg if needed below
    c_s=0
    q0=n42_qvec(j,0,0); qt=n42_qvec(j,c_s,c_t)
    ps,k,lam,a,b=pstar_of(q0,qt)
    delta=rec['delta']; R0=rec['R0']
    geff=(R0-delta*ps)/42
    # also H(p21)
    Hval=float(np.max((1-pstar21)*q0+pstar21*qt))
    Hmap=max(pstar21,Hval)
    n42p[j]=dict(j=j,pstar=ps,k=k,lam=lam,q0k=a,qtk=b,gamma_eff_ps=geff,
                 diff_g21=geff-g21,H_at_pstar21=Hmap,
                 q0=q0.tolist(),qt=qt.tolist(),c_t=c_t)
    print(f'n42 j{j:2d}: p*={ps:.15f} k={k:2d} lam={lam:.9g} H(p*21)={Hmap:.15f} gamma(p*)={geff:.15f} diff={geff-g21:+.3e} c_t={c_t}')
print('\n--- n63 z-pairs q/p* (all 231 pairs) ---')
n63p={}
best=[]
for a in range(21):
    for b in range(a,21):
        rec=s05['n63z'][f'{a},{b}']
        tvec=decode_tcode(rec['tcode']); ts=np.array([0,0,3,0,0,6,0]); c_t=None
        for c in range(7):
            if np.array_equal(np.array(tvec),(c*ts)%7): c_t=c
        if c_t is None:
            continue
        q0=n63_qvec(a,b,0,0,0); qt=n63_qvec(a,b,0,0,c_t)
        ps,k,lam,qa,qb=pstar_of(q0,qt)
        R0=rec['R0']; delta=rec['delta']; geff=(R0-delta*ps)/63
        Hval=float(np.max((1-pstar21)*q0+pstar21*qt)); Hmap=max(pstar21,Hval)
        rec2=dict(j42=a,j63=b,pstar=ps,k=k,lam=lam,gamma_eff_ps=geff,
                  diff_g21=geff-g21,H_at_pstar21=Hmap,c_t=c_t,
                  R0=R0,delta=delta,q0=q0.tolist(),qt=qt.tolist())
        n63p[f'{a},{b}']=rec2
        if geff<=g21+1e-9 or ps>pstar21+1e-9 or Hmap>pstar21+1e-9:
            best.append(rec2)
print('number candidate n63 z pairs scanned',len(n63p))
print('interesting (gamma<=g21+tol or raises p):')
for r in sorted(best,key=lambda x:x['gamma_eff_ps'])[:30]:
    print(f"  j42={r['j42']} j63={r['j63']} p*={r['pstar']:.15f} diffp={r['pstar']-pstar21:+.3e} H(p*)={r['H_at_pstar21']-pstar21:+.3e} gamma(p*)={r['gamma_eff_ps']:.15f} dg={r['diff_g21']:+.3e}")
# overall extrema
allr=list(n63p.values())
print('max p*:',max(x['pstar'] for x in allr),'min gamma:',min(x['gamma_eff_ps'] for x in allr))
print('max H(p*21):',max(x['H_at_pstar21'] for x in allr)-pstar21)
res=dict(n42=n42p,n63z=n63p,n63z_interesting=best)
(OUT/'06_qvectors_pstar.json').write_text(json.dumps(res,indent=1))
