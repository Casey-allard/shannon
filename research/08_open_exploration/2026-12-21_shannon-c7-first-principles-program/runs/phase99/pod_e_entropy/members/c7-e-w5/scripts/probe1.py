import numpy as np, math
from pathlib import Path
OUT=Path('outputs')
d=np.load(OUT/'n21_joint_marginals_10_13.npz')
R=np.load('../../../../phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')
u=1/(2*math.cos(math.pi/7))
tstar=np.array([0,0,3,0,0,6,0],dtype=int)
def code(t): return sum(int(x%7)*(7**i) for i,x in enumerate(t))
R0=float(R[code(np.zeros(7,dtype=int))]); Rt=float(R[code(tstar)])
print('R0',R0,'Rt',Rt,'delta',R0-Rt)
# J at t=0
c=code(np.zeros(7,int))
J={(a,b):float(d[f'J_{a}_{b}'][c]) for a in (-1,0,1) for b in (-1,0,1)}
q10={a:sum(J[(a,b)] for b in (-1,0,1)) for a in (-1,0,1)}
q13={b:sum(J[(a,b)] for a in (-1,0,1)) for b in (-1,0,1)}
print('q10',q10,'q13',q13,'sumJ',sum(J.values()))
Rline={0:R0,1:Rt,6:Rt}
R42=R0+sum(q10[w]*Rline[w%7] for w in (-1,0,1))
print('R42 naive sum',R42,'known 1.8934998254350486')
# naive R63 using untitled q13
R63_naive=R42+sum(q13[v]*Rline[v%7] for v in (-1,0,1))
print('R63 naive marginal',R63_naive)
# tilted
tilt={w:u**(-Rline[w%7]) for w in (-1,0,1)}
print('tilt',tilt)
for target in ['n63_new']:
    num={v:sum(tilt[w]*J[(w,v)] for w in (-1,0,1)) for v in (-1,0,1)}
    den=sum(tilt[w]*q10[w] for w in (-1,0,1))
    p={v:num[v]/den for v in (-1,0,1)}
    R63=R42+sum(p[v]*Rline[v%7] for v in (-1,0,1))
    print('p13 tilted',p,'R63',R63,'exact record 2.840086430179001913 diff',R63-2.8400864301790019)
# Also check R42 for all s line, t=0
for cs in range(7):
    R42c=R0+sum(q10[w]*Rline[(cs+w)%7] for w in (-1,0,1))
    print('R42(s=c t*,t=0)',cs,R42c)
