import sys, numpy as np
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
eng=C7FFTWedderburnEngine(3)
N=343; pows=np.array([49,7,1]); coords=eng.coords.astype(int); bn=eng.bn_v
def canon_set(S):
    S=list(set(S)); k=len(S); best=None
    for a in S:
        d=[int(((coords[x]-coords[a])%7)@pows) for x in S if x!=a]
        for g in range(bn.shape[0]):
            im=tuple(sorted(int(bn[g,x]) for x in d)); key=(k,im)
            if best is None or key<best: best=key
    return best
# build canon->orbit id map for k<=3 by scanning VID
cmap={}
for r in range(eng.n_reps):
    s1,s2=eng.rep_pairs[r]; va1,vb1=int(eng.st_va[s1]),int(eng.st_vb[s1]); va2,vb2=int(eng.st_va[s2]),int(eng.st_vb[s2])
    for c in range(0,N):
        o=int(eng.VID_rep[r,c])
        if o<0 or eng.k_of_orb[o]>3: continue
        vs=set([va1,vb1,int(eng.sum_tab[va2,c]),int(eng.sum_tab[vb2,c])])
        kk=canon_set(list(vs)); cmap.setdefault(kk,o)
print('cmap size',len(cmap), 'distinct orbs', len(set(cmap.values())))
# also map all IS triples
cnt3={}; nclass=0
for d1 in range(1,N):
    c1=coords[d1]
    if not np.any(np.minimum(c1,7-c1)>=2): continue
    for d2 in range(1,N):
        if d2==d1: continue
        c2=coords[d2]
        if not np.any(np.minimum(c2,7-c2)>=2): continue
        d3=((c2-c1)%7)@pows; c3=coords[d3]
        if not np.any(np.minimum(c3,7-c3)>=2): continue
        kk=canon_set([0,d1,d2]); o=cmap[kk]; cnt3[o]=cnt3.get(o,0)+1; nclass+=1
print('nclass triples', nclass, 'orbs', len(cnt3), 'total classes', nclass/6)
w3=np.zeros(eng.n_vars); w3[list(cnt3)]=np.array(list(cnt3.values()))/6.0
print('w3 sum', w3.sum(), 'nonzero', (w3>0).sum())
w2d={}; n2=0
for d in range(1,N):
    cd=coords[d]
    if np.all(np.minimum(cd,7-cd)<=1): continue
    kk=canon_set([0,d]); o=cmap[kk]; w2d[o]=w2d.get(o,0)+1; n2+=1
w2=np.zeros(eng.n_vars); w2[list(w2d)]=np.array(list(w2d.values()))/2.0
print('w2 sum',w2.sum(),'orbs',len(w2d), 'verts', n2)
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/round6/archive_synth/il_n3_y.npy'); c=343*y
print('c1',c[0],'sum w2 c2', w2@c, 'c1^2',c[0]**2,'c1(c1-1)',c[0]*(c[0]-1))
print('sum w3 c3', w3@c, 'C(c1,3)', c[0]*(c[0]-1)*(c[0]-2)/6, 'C(34,3)', 34*33*32/6)
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/w3.npy', w3)
np.save('/home/callard/shannon/research/06_socratic_steps/socratic_step23_convocation/optimization_architect/w2.npy', w2)