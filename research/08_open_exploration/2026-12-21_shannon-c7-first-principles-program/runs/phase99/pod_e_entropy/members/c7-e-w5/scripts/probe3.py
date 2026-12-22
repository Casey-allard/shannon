import numpy as np, math
d=np.load('outputs/n21_joint_marginals_10_13.npz')
R=np.load('../../../../phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy')
tstar=np.array([0,0,3,0,0,6,0],dtype=int)
def code(t): return sum(int(x%7)*(7**i) for i,x in enumerate(t))
def Rl(c): return float(R[code((c%7*tstar)%7)])
Rline=[Rl(c) for c in range(7)]
def q10_at(tc):
    c=code(tc); return {a:sum(float(d[f'J_{a}_{b}'][c]) for b in (-1,0,1)) for a in (-1,0,1)}
def p13_line(c): # n21 coordinate13 marginal coset c t*
    c0=code((c%7*tstar)%7)
    return {v:sum(float(d[f'J_{a}_{v}'][c0]) for a in (-1,0,1)) for v in (-1,0,1)}
P13={c:p13_line(c) for c in range(7)}
print('P13 line', {c:{k:round(v,6) for k,v in P13[c].items()} for c in range(7)})
best=None; rows=[]
for tname,tv in [('0',np.zeros(7,int)),('t*',tstar),('m t*',(-tstar)%7)]:
    Rt=float(R[code(tv)]); q10=q10_at(tv)
    for cs in range(7):
        R42=Rt+sum(q10[w]*Rline[(cs+w)%7] for w in (-1,0,1))
        # p x13 = sum_w q10_w P13[(cs+w)%7]
        p={v:sum(q10[w]*P13[(cs+w)%7][v] for w in (-1,0,1)) for v in (-1,0,1)}
        for ca in range(7):
            val=R42+sum(p[v]*Rline[(ca+v)%7] for v in (-1,0,1))
            rows.append((val,tname,cs,ca,Rt,R42))
            if best is None or val<best[0]: best=(val,tname,cs,ca,Rt,R42)
print('BEST',best, 'w2',2.8394910939190785,'diff',best[0]-2.8394910939190785)
rows.sort()
for r in rows[:15]: print(r)
