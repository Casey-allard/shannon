
import numpy as np, sys, json
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=4; od=S.orbit_data(n); N=2401
y=np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_code108_moment_y.npy')
eqs=od['eqs']
print('neq',len(eqs))
vals=[]
for k,(a,b) in enumerate(eqs):
    vals.append((abs(y[a]-y[b]),k,a,b,y[a],y[b]))
vals.sort(reverse=True)
for v in vals[:12]: print(v)
print('triple var ~ boundary examples:')
for k,(a,b) in enumerate(eqs[:8]):
    print(k,a,b,y[a],y[b])
