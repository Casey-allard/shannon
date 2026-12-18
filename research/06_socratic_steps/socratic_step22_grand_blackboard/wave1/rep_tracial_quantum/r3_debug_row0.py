
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n); m=od['m']; A=od['A']
orb_of_flat=np.full(m*m,-1,dtype=int); orb_of_flat[od['flat_sorted']]=np.repeat(np.arange(od['ntri']), od['ends']-od['starts'])
for j in range(m):
    print(j, A[j], '->', orb_of_flat[j])
