
import numpy as np, sys, json
sys.path.insert(0,'/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum')
import r3_sdp_min as S
n=4
od=S.orbit_data(n); A=od['A']; V=od['V']; m=od['m']
w=json.load(open('/home/callard/shannon/research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json'))
C=[tuple(v) for v in w['vertices']]; Cset=set(C)
masks=[]
for xv in V:
    mask=0
    for i,t in enumerate(C):
        if tuple((t[k]+xv[k])%7 for k in range(n)) in Cset: mask|=1<<i
    masks.append(mask)
v=2
fl=od['flat_sorted'][od['starts'][v]:od['ends'][v]]
print('slice len',len(fl))
for tt in fl[:24]:
    i=int(tt)//m; j=int(tt)%m
    T=(masks[i]&masks[j]).bit_count()
    print('pair',A[i],A[j],'T',T,'masks',masks[i].bit_count(),masks[j].bit_count())
print('mean T',np.mean([(masks[int(tt)//m]&masks[int(tt)%m]).bit_count() for tt in fl]))
print('y[33]',np.load('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/rep_tracial_quantum/r7_code108_moment_y.npy')[33])
