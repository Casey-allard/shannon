import numpy as np, itertools
from collections import Counter
lines=[l.strip() for l in open('/home/callard/shannon/research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt') if l.strip()]
C=set((int(t)//7,int(t)%7) for t in lines[0].split())
cnt=Counter()
for x in C:
    for y in C: cnt[((x[0]-y[0])%7,(x[1]-y[1])%7)]+=1
pts=[(i,j) for i in range(7) for j in range(7)]
B=set(d for d in itertools.product([0,1,6],repeat=2) if d!=(0,0))
cls=[]; seen=set()
for d in pts:
    if d in B or d==(0,0): continue
    neg=((-d[0])%7,(-d[1])%7); key=tuple(sorted([d,neg]))
    if key in seen: continue
    seen.add(key); cls.append(key)
def cosrow(xi):
    return np.array([np.cos(2*np.pi*(xi[0]*a[0][0]+xi[1]*a[0][1])/7)+np.cos(2*np.pi*(xi[0]*a[1][0]+xi[1]*a[1][1])/7) for a in cls])
avec=np.array([cnt[a[0]]/len(C) for a in cls])
print("avec sum",avec.sum(), "expected (sum-1)/2", (len(C)-1)/2)
viol=0
for xi in pts:
    v=1+cosrow(xi)@avec
    if v < -1e-6: viol+=1; print("viol",xi,v)
print("violations",viol)
print("min", min(1+cosrow(xi)@avec for xi in pts))
