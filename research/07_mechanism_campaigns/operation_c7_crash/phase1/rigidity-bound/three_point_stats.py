#!/usr/bin/env python3
"""Equality-case statistics at n=2: 2-point/3-point counts, bias, complement, flat defect.
Compares the 980 exact optima with the level-2 Lasserre pseudo-moment.
"""
import numpy as np, itertools, json

q=7; n=2; N=49
coords=[(i//7,i%7) for i in range(N)]
D='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/'
codes=[tuple(map(int,l.split())) for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
assert len(codes)==980

# --- canonical orbit under translation + B2 ---
def canonical(verts):
    V=np.array([coords[v] for v in verts],dtype=int)
    best=None
    for a in range(len(verts)):
        sh=(V-V[a])%7
        for p in [(0,1),(1,0)]:
            sp=sh[:,p]
            for s0 in (1,-1):
                for s1 in (1,-1):
                    tr=(sp*np.array([s0,s1]))%7
                    idx=tuple(sorted(int(7*x+y) for x,y in tr))
                    if best is None or idx<best: best=idx
    return best if verts else ()

# load level-2 SDP solution from tight run
yopt=np.load(D+'las2_yopt.npy')
orbkeys=[tuple(k) for k in json.load(open(D+'las2_orbkeys.json'))]
orbmap={k:i for i,k in enumerate(orbkeys)}
print('yopt', yopt.shape, 'orbkeys', len(orbkeys))

def yval(verts):
    if len(verts)==0: return 1.0
    k=canonical(verts)
    return float(yopt[orbmap[k]])

# --- 2-point counts: r_C(t) = |C cap (C-t)|  ---
# per code
r_dist={}
for i,C in enumerate(codes):
    S=set(C)
    r=np.zeros(49,int)
    for c in C:
        for t in range(49):
            if ((c//7+t//7)%7, (c%7+t%7)%7) in S: pass
    # faster via set of flat indices
    Sset=set(C)
    for t in range(49):
        t0,t1=t//7,t%7
        cnt=0
        for c in C:
            a=((c//7+t0)%7)*7+((c%7+t1)%7)
            if a in Sset: cnt+=1
        r[t]=cnt
    if i==0: print('r(C0) sum',r.sum(),'hist',dict(zip(*np.unique(r,return_counts=True))))
print('first code r distribution done')
np.save(D+'r_hist_first.npy', None)

# aggregate over all 980
rall=np.zeros((980,49),int)
for i,C in enumerate(codes):
    Sset=set(C)
    for t in range(49):
        t0,t1=t//7,t%7
        cnt=0
        for c in C:
            if (((c//7+t0)%7)*7+((c%7+t1)%7)) in Sset: cnt+=1
        rall[i,t]=cnt
np.save(D+'r_all980.npy', rall)
print('rall diag mean',rall[:,0].mean(), 'offdiag sum total', rall.sum(1).mean())
print('offdiag r distribution (all codes):', dict(zip(*np.unique(rall[:,1:],return_counts=True))))

# SDP-implied N2(d)=7^n y_{0,d} for translation-invariant moment
N2=np.zeros(49)
for d in range(49):
    verts=[0,d] if d!=0 else [0]
    if d==0:
        # y_{0,0} = y_0 (single) = value / 49
        N2[0]=49*float(yopt[orbmap[canonical([0])]])
    else:
        # only valid if non-adjacent; for adjacent d y=0
        dd=(d//7,d%7); dd=(min(dd[0],7-dd[0]),min(dd[1],7-dd[1]))
        if max(dd)>=2:
            N2[d]=49*yval([0,d])
        else: N2[d]=0.0
print('N2 sum',N2.sum(), 'vs E|X|^2?')
print('SDP N2 offdiag distribution', dict(zip(*np.unique(np.round(N2[1:],6),return_counts=True))))

# --- 3-point counts T_C(d1,d2) ---
Tsum=np.zeros((49,49),int)
T_multiplicity_hist={}
Ts_all=[]
for i,C in enumerate(codes):
    Sset=set(C)
    T=np.zeros((49,49),int)
    for c in C:
        for d1 in range(49):
            a=(((c//7+d1//7)%7)*7+((c%7+d1%7)%7))
            if a not in Sset: continue
            for d2 in range(49):
                b=(((c//7+d2//7)%7)*7+((c%7+d2%7)%7))
                if b in Sset: T[d1,d2]+=1
    Ts_all.append(T)
    Tsum+=T
    if i==0:
        print('T0 sum',T.sum(),'max',T.max(),'hist',dict(zip(*np.unique(T,return_counts=True))))
np.save(D+'T_sum980.npy', Tsum)
Ts_all=np.array(Ts_all)
np.save(D+'T_all980.npy', Ts_all.astype(np.int16))
print('Tsum max',Tsum.max(),'T hist total', dict(zip(*np.unique(Tsum,return_counts=True))))
# per-code stats
maxT=Ts_all.reshape(980,-1).max(1)
nzT=(Ts_all.reshape(980,-1)>0).sum(1)
print('per-code max T: unique',np.unique(maxT,return_counts=True))
print('per-code nzT: quantiles',np.quantile(nzT,[0,.25,.5,.75,1]))
# exact per-code entropy-like
print('T mean total', Ts_all.mean())

# SDP 3-point value y_{0,d1,d2}*49 = N3(d1,d2)
N3=np.zeros((49,49))
for d1 in range(49):
    for d2 in range(49):
        vs={0,d1,d2}
        if len(vs)<3:
            # repeats: y_{0,d} etc; just use pair value
            if len(vs)==1:
                N3[d1,d2]=49*float(yopt[orbmap[canonical([0])]])*7  # not meaningful; skip
            else:
                pair=list(vs)[1]
                dd=(pair//7,pair%7); dd=(min(dd[0],7-dd[0]),min(dd[1],7-dd[1]))
                if max(dd)>=2: N3[d1,d2]=7*49*yval(list(vs))  # E|X| * ... rough
            continue
        # independent triple? all pairs nonedge:
        ok=True
        for a,b in itertools.combinations(vs,2):
            da=(a//7-b//7)%7; db=(a%7-b%7)%7
            if max(min(da,7-da),min(db,7-db))<=1: ok=False
        N3[d1,d2]=49*yval(list(vs)) if ok else 0.0
print('N3 total',N3.sum(), 'max',N3.max())
print('N3 nonzero count', (N3>1e-8).sum(), 'Tsum nonzero count',(Tsum>0).sum())
# compare on diagonal-ordered: only d1!=d2 etc; do correlation on all pairs
mask=(Tsum>0)|(N3>0)
print('corr on support',np.corrcoef(Tsum.ravel(),N3.ravel())[0,1])
print('N3 values top',np.round(np.sort(N3.ravel())[::-1][:20],3))
print('Tsum values top',np.sort(Tsum.ravel())[::-1][:20])
json.dump(dict(N2=N2.tolist(), N3=N3.tolist(),
               Tsum_max=int(Tsum.max()), N3_max=float(N3.max()),
               nzT=int((Tsum>0).sum()), nzN3=int((N3>1e-8).sum())),
          open(D+'three_point_sdp.json','w'))
print('saved')
