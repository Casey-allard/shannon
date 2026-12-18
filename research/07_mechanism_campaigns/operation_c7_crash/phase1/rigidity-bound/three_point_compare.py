#!/usr/bin/env python3
import numpy as np, itertools, json
q=7; D='/home/callard/shannon/research/07_mechanism_campaigns/operation_c7_crash/phase1/rigidity-bound/'
coords=[(i//7,i%7) for i in range(49)]
yopt=np.load(D+'las2_yopt.npy')
orbkeys=[tuple(k) for k in json.load(open(D+'las2_orbkeys.json'))]
orbmap={k:i for i,k in enumerate(orbkeys)}

def canonical(verts):
    verts=list(verts)
    if not verts: return ()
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
    return best

def yval(verts):
    verts=list(dict.fromkeys(verts))
    if len(verts)==0: return 1.0
    return float(yopt[orbmap[canonical(verts)]])

def indep(vs):
    for a,b in itertools.combinations(set(vs),2):
        da=(coords[a][0]-coords[b][0])%7; db=(coords[a][1]-coords[b][1])%7
        if max(min(da,7-da),min(db,7-db))<=1: return False
    return True

N3=np.zeros((49,49))
N2=np.zeros(49)
for d in range(49):
    N2[d]=49*yval([0,d]) if indep([0,d]) or d==0 else 0.0
for d1 in range(49):
    for d2 in range(49):
        vs=set([0,d1,d2])
        if indep(vs):
            N3[d1,d2]=49*yval(vs)
print('N3 sum',N3.sum(),'max',N3.max())
print('N3 top',np.round(np.sort(N3.ravel())[::-1][:20],3))
Tsum=np.load(D+'T_sum980.npy'); Ts=np.load(D+'T_all980.npy')
Tmean=Tsum/980.0
print('Tmean top',np.round(np.sort(Tmean.ravel())[::-1][:20],3))
print('Tsum top',np.sort(Tsum.ravel())[::-1][:20])
print('corr Tmean vs N3',np.corrcoef(Tmean.ravel(),N3.ravel())[0,1])
print('max|Tmean-N3|',np.abs(Tmean-N3).max())
# where big discrepancy?
dif=np.abs(Tmean-N3); ii=np.unravel_index(dif.argmax(),dif.shape)
print('argmax dif',ii,Tmean[ii],N3[ii])
print('# Tmean>N3', (Tmean>N3+1e-6).sum(), '# N3>Tmean', (N3>Tmean+1e-6).sum())
print('N3 nonzero',(N3>1e-8).sum(),'Tmean nonzero',(Tmean>1e-8).sum())
print('N3 range on nonzero',N3[N3>1e-8].min(),N3.max())
print('Tmean range on nonzero',Tmean[Tmean>1e-8].min(),Tmean.max())
print('N3 values: unique count',len(np.unique(np.round(N3,4))))
print('Tmean values: unique count',len(np.unique(np.round(Tmean,4))))
# distribution of number of nonzero configurations per code (earlier: ~505)
nz=(Ts.reshape(980,-1)>0).sum(1); print('nz per code', nz.min(), nz.mean(), nz.max())
print('SDP nz count', (N3>1e-8).sum())
# check exact counts distribution vs sdp
print('T histogram per code avg:');
vals,cnts=np.unique(Ts,return_counts=True)
print(dict(zip(vals.tolist(), (cnts/980).round(1).tolist())))
# Save corrected
json.dump(dict(N3=N3.tolist(), N2=N2.tolist()), open(D+'three_point_sdp_fixed.json','w'))
print('saved')
