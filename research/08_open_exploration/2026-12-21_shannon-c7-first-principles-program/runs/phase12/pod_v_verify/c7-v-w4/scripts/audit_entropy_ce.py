#!/usr/bin/env python3
"""Independent numeric verification of Pod A w3 Gibbs-coupling entropy lower bound (CE):
q_xy=p_x p_y M_xy/m; global minimizer KKT => marginals of q equal p; identity
H(p)-L = H(Y|X)-n Lambda ln(1/s) >= sum_x p_x h(p_x/m)-n Lambda ln(1/s).
Check at u1 hyperplane n=3."""
import itertools, json, math
P=7; u=1/(2*math.cos(math.pi/7)); theta=7/(1+2*u); m=theta**(-3); s=u
Hstates=[x for x in itertools.product(range(P),repeat=3) if (x[0]+2*x[1]+3*x[2])%P==0]
assert len(Hstates)==49
def a_of(x,y):
    a=0
    for i in range(3):
        d=(x[i]-y[i])%P
        if d==0: continue
        if d in (1,6): a+=1
        else: return None
    return a
N=len(Hstates); p=1/N; W=[[0.0]*N for _ in range(N)]; A=[[0]*N for _ in range(N)]
for i,x in enumerate(Hstates):
    for j,y in enumerate(Hstates):
        a=a_of(x,y)
        if a is not None: W[i][j]=s**a; A[i][j]=a
# q
q=[[p*p*W[i][j]/m for j in range(N)] for i in range(N)]
row=[sum(q[i]) for i in range(N)]; col=[sum(q[i][j] for i in range(N)) for j in range(N)]
max_marg_err=max(max(abs(r-p) for r in row),max(abs(c-p) for c in col))
# conditional entropy
HYX=0.0
for i in range(N):
    if p>0:
        for j in range(N):
            if q[i][j]>0: HYX-=q[i][j]*math.log(q[i][j]/p)
# Lambda
Ea=sum(q[i][j]*A[i][j] for i in range(N) for j in range(N)); Lam=Ea/3
H=math.log(N); L=3*math.log(theta)
# binary entropy h(p/m)
t=p/m
h=lambda x: -x*math.log(x)-(1-x)*math.log(1-x)
sum_ph=N*p*h(t)
nLamlog=3*Lam*math.log(1/s)
CE=sum_ph-nLamlog
# Renyi obstruction check: alpha=2 inequality sum p^2 <= m^2/m(s^2)? not needed
out={"u1":u,"theta":theta,"m":m,"m_theta^-3":m,"support":N,"p":p,"q_row_max_err":max(abs(r-p) for r in row),"q_col_max_err":max(abs(c-p) for c in col),"max_marginal_err":max_marg_err,
 "E_a":Ea,"Lambda":Lam,"H":H,"L":L,"actual_gap_H_minus_L":H-L,"HY_given_X":HYX,"nLambda_ln1s":nLamlog,
 "identity_HminusL_vs_HYX_minus_nLamlog":(H-L)-(HYX-nLamlog),"sum_p_h(p_over_m)":sum_ph,"CE_rhs":CE,"CE_positive":CE>0,
 "HYX_ge_sum_ph":HYX>=sum_ph-1e-12,"note":"KKT/Wp=m1 verified phase6 exact; this confirms q marginals=p, identity, CE lower bound at tightest candidate."}
print(json.dumps(out,indent=2))
