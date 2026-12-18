import sys, numpy as np
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
eng=C7FFTWedderburnEngine(3)
N=343; pows=np.array([49,7,1]); coords=eng.coords.astype(int); bn=eng.bn_v
def canon_set(S):
    # S: list of vertex indices; canonical under translation + B3 (anchor at each elem)
    S=list(set(S)); k=len(S); best=None
    for a in S:
        d=[int(((coords[x]-coords[a])%7)@pows) for x in S if x!=a]
        for g in range(bn.shape[0]):
            im=sorted(int(bn[g,x]) for x in d)
            key=(k, tuple(im))
            if best is None or key<best: best=key
    return best
keys_k3=set(); keys_all=set()
for r in range(eng.n_reps):
    s1,s2=eng.rep_pairs[r]
    va1,vb1=int(eng.st_va[s1]),int(eng.st_vb[s1])
    va2, vb2 = int(eng.st_va[s2]), int(eng.st_vb[s2])
    for c in range(N):
        o=int(eng.VID_rep[r,c])
        if o<0: continue
        vs=set([va1,vb1])
        vs.add(int(eng.sum_tab[va2,c])); vs.add(int(eng.sum_tab[vb2,c]))
        k=eng.k_of_orb[o]
        if k==3:
            keys_k3.add(canon_set(list(vs)))
print('engine k3 distinct canonical sets:', len(keys_k3))
# enumerate all IS triples from scratch and their canon
IS=set()
for d1 in range(1,N):
    c1=coords[d1]
    if not np.any(np.minimum(c1,7-c1)>=2): continue
    for d2 in range(1,N):
        if d2==d1: continue
        c2=coords[d2]
        if not np.any(np.minimum(c2,7-c2)>=2): continue
        d3=((c2-c1)%7)@pows; c3=coords[d3]
        if not np.any(np.minimum(c3,7-c3)>=2): continue
        IS.add(canon_set([0,d1,d2]))
print('all IS triple orbits:', len(IS))
print('engine subset?', keys_k3<=IS, 'missing from engine', len(IS-keys_k3))
ex=list(IS-keys_k3)[:10]; print('example not in engine:', ex)
# check whether engine k3 are exactly 3-term-AP-type triples
def is_ap(key):
    k,im=key
    # {0,a,b} is 3AP iff one element is midpoint of other two: find anchors
    S=[0]+list(im)
    # reconstruct coords
    for i in range(3):
        for j in range(3):
            if i==j: continue
            kk=3-i-j
            if (coords[S[i]]+coords[S[j]])%7@np.array([1]) if False else True: pass
    return None
# simpler: count intersection and stats of orbit sizes
sizes={}
for r in range(eng.n_reps):
    s1,s2=eng.rep_pairs[r]; va1,vb1=int(eng.st_va[s1]),int(eng.st_vb[s1]); va2,vb2=int(eng.st_va[s2]),int(eng.st_vb[s2])
    for c in range(N):
        o=int(eng.VID_rep[r,c])
        if o>=0 and eng.k_of_orb[o]==3: sizes[o]=sizes.get(o,0)+1
print('num k3 orbs touched',len(sizes),'orb counts min/max',min(sizes.values()),max(sizes.values()))