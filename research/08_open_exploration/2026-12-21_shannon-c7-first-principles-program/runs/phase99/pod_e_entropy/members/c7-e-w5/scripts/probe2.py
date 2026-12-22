import numpy as np, math
from pathlib import Path
d=np.load('outputs/n21_joint_marginals_10_13.npz')
R=np.load('../../../../phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')
u=1/(2*math.cos(math.pi/7)); tstar=np.array([0,0,3,0,0,6,0],dtype=int)
def code(t): return sum(int(x%7)*(7**i) for i,x in enumerate(t))
def Rl(c):
    c%=7
    return float(R[code((c*tstar)%7)])
R0=Rl(0); Rt=Rl(1); delta=R0-Rt
print('Rline',[Rl(c) for c in range(7)])
Rline=[Rl(c) for c in range(7)]
# q10, q13 at t=0,tstar
def marginals(tc):
    c=code(tc)
    q10={a:sum(float(d[f'J_{a}_{b}'][c]) for b in (-1,0,1)) for a in (-1,0,1)}
    q13={b:sum(float(d[f'J_{a}_{b}'][c]) for a in (-1,0,1)) for b in (-1,0,1)}
    return q10,q13
q10_0,q13_0=marginals(np.zeros(7,int)); q10_t,q13_t=marginals(tstar); q10_m,q13_m=marginals(-tstar)
print('q10_0',q10_0,'q13_0',q13_0)
print('q13_t',q13_t,'q13_m',q13_m)
# R42(s,t)=R(t)+sum_w q10_w(t) Rline[(c_s+w)%7]
def R42(cs,tc):
    q10,_=marginals(tc); Rt_=float(R[code(tc)])
    return Rt_+sum(q10[w]*Rline[(cs+w)%7] for w in (-1,0,1))
R42_00=R42(0,np.zeros(7,int))
print('R42_00',R42_00)
# x13 marginal in n42 coset (s=0,t=0): sum_w q10_w(0) q13_v(coset w t*)
def p_x13_n42(cs,tc):
    q10,_=marginals(tc)
    out={v:0.0 for v in (-1,0,1)}
    for w in (-1,0,1):
        cw=(cs+w)%7
        c=code((cw*tstar)%7)
        for v in (-1,0,1):
            p13=sum(float(d[f'J_{a}_{v}'][c]) for a in (-1,0,1))
            out[v]+=q10[w]*p13
    return out
p=p_x13_n42(0,np.zeros(7,int))
print('p x13 n42 at 0,0',p,'sum',sum(p.values()))
R63_0=R42_00+sum(p[v]*Rline[v%7] for v in (-1,0,1))
print('R63_0',R63_0,'record',2.8400864301790019,'diff',R63_0-2.8400864301790019)
# min over cs,tA with tc all? first t=0 line cs
for cs in range(7):
    R42c=R42(cs,np.zeros(7,int))
    pp=p_x13_n42(cs,np.zeros(7,int))
    Rs=[R42c+sum(pp[v]*Rline[(ca+v)%7] for v in (-1,0,1)) for ca in range(7)]
    print('cs',cs,'R42',R42c,'min over cA',min(Rs),'arg',int(np.argmin(Rs)),'R63_00?',Rs[cs] if False else '')
# w2 corrected R63min target 2.8394910939190785
print('w2 target Rmin',2.8394910939190785)
