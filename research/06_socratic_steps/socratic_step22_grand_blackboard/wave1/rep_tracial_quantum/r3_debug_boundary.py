
import numpy as np, itertools, sys
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=2
od=S.orbit_data(n)
print('ntri',od['ntri'],'nr2',od['nr2'],'neq',len(od['eqs']))
x=np.array([od['A'][i] for i in od['rx']]); y=np.array([od['A'][i] for i in od['ry']])
zero=(0,)*n
bnd=(np.all(x==0,axis=1)|np.all(y==0,axis=1)|np.all(x==y,axis=1))
print('boundary reps',bnd.sum())
print('rx first few',od['rx'][:10], od['ry'][:10])
print('A[0]',od['A'][0])
# count orbits reached by pairs with x=0
m=od['m']; idxA={tuple(t):i for i,t in enumerate(od['A'])}
# compute keys for (0,y) pairs: could find via flat: flat index for pair (i,j) is i*m+j
f0=np.arange(m)  # i=0 row j=0..m-1
# inverse map orbit id for flat: build from flat_sorted
orb_of_flat=np.full(m*m,-1,dtype=int); orb_of_flat[od['flat_sorted']]=np.repeat(np.arange(od['ntri']), od['ends']-od['starts'])
print('orbit ids in row i=0:',len(set(orb_of_flat[0:m])), 'unique keys count?')
print('sample',sorted(set(orb_of_flat[0:m]))[:30])
print('boundary eqs',od['eqs'][:20])
