
import numpy as np, sys, json
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
od=S.orbit_data(4); V=od['V']
w=json.load(open('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json'))
C=[tuple(v) for v in w['vertices']]; Cset=set(C)
for var in [1,2,3]:
    dl=od['ds_of_var'][var]
    print('var',var,'len',len(dl),'d values',[V[j] for j in dl])
    cnt=[]
    for j in dl:
        xv=V[j]
        c=sum(1 for t in C if tuple((t[k]+xv[k])%7 for k in range(4)) in Cset)
        cnt.append(c)
    print('  cnts',cnt,'mean',np.mean(cnt)/2401)
