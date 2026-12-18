import sys, numpy as np, itertools
sys.path.insert(0, '/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts')
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine
eng=C7FFTWedderburnEngine(3)
vmin=eng.v_bn_min
keys2=np.unique(vmin[1:]); print('n unique vmin', len(keys2), keys2[:30])
# count orbits directly by iterating all d: orbit id = min of bn_v[: , d]
# number of orbits under B3
seen=set(); orbs=[]
for d in range(1,343):
    if d in seen: continue
    orb=sorted(set(int(x) for x in eng.bn_v[:,d]))
    for x in orb: seen.add(x)
    orbs.append(orb)
print('direct orbits', len(orbs), [len(o) for o in orbs])
print('unique vmin', sorted(set(int(vmin[d]) for d in range(1,343))))
# do vmin values collide across orbits?
allv=[int(vmin[o[0]]) for o in orbs]; print('vmin reps', allv)