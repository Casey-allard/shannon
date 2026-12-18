
import numpy as np, sys, json
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
od=S.orbit_data(4); V=od['V']
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_code108_moment_y.npy')
print('y[0]',y[0]); print('y[1:10]',y[1:10]); print('y[30:36]',y[30:36])
print('sum y[1:31]',y[1:31].sum())
# compare with direct
w=json.load(open('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json'))
C=set(tuple(v) for v in w['vertices'])
for var in [1,2,3]:
    dl=od['ds_of_var'][var]
    cnt=[sum(1 for t in C if tuple((t[k]+V[j][k])%7 for k in range(4)) in C) for j in dl]
    print(var,'direct mean',np.mean(cnt)/2401,'y[var]',y[var])
