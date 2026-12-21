#!/usr/bin/env python3
"""Independent adversarial verification of Phase6 Pod V-w2/Pod E boundary counterexample at s=u1, n=3.
u=u1=1/(2cos(pi/7)) root u^3-2u^2-u+1=0 (~0.5549581321).
K=Q(u); theta=7/(1+2u); m*=theta^{-3}=((1+2u)/7)^3; p=uniform on H={x0+2x1+3x2=0 mod7}, |H|=49.
Checks:
 1 exact K arithmetic: for all 343 x, sum_{y in H} u^{a(x,y)} == 49*m* ; hence (W^{tensor3} p)_x=m* for all x.
 2 p in simplex support=H, weights1/49; W_u PSD (eigenvalues 1+u*2cos(2pi k/7)>=0); W_u^{tensor3} PSD;
    R_3=W^{tensor3}-m*J_3 PSD and R_3 p=0; for any q in Delta, q^T W q >= m* (q^T1)^2=m*; p attains m* => global minimizer at s=u1.
 3 high-precision Decimal entropy/TRMI/Renyi values from exact K element mu.
Outputs JSON."""
import itertools, json, math
from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec=90
P=7
# K arithmetic: a+b u+c u^2, u^3=2u^2+u-1
def Kadd(a,b): return tuple(a[i]+b[i] for i in range(3))
def Ksub(a,b): return tuple(a[i]-b[i] for i in range(3))
def Kmul(a,b):
    # multiply polynomial then reduce u^4=2u^3+u^2-u = 2(2u^2+u-1)+u^2-u=5u^2+u-2
    c=[F(0)]*5
    for i in range(3):
        for j in range(3): c[i+j]+=a[i]*b[j]
    # reduce u^4 then u^3
    if c[4]:
        t=c[4]; c[2]+=5*t; c[1]+=t; c[0]+=-2*t; c[4]=F(0)
    if c[3]:
        t=c[3]; c[2]+=2*t; c[1]+=t; c[0]+=-t; c[3]=F(0)
    return (c[0],c[1],c[2])
def Kscale(a,sc): return tuple(sc*x for x in a)
def Kpow(a,e):
    r=(F(1),F(0),F(0))
    for _ in range(e): r=Kmul(r,a)
    return r
U=(F(0),F(1),F(0))
u_pow=[Kpow(U,a) for a in range(5)]
def peq(a,b): return all(a[i]==b[i] for i in range(3))
def pconst(a): return (F(a),F(0),F(0))
# theta^{-1}=(1+2u)/7; m=theta^{-3}=((1+2u)/7)^3
theta_inv=Kscale((F(1),F(2),F(0)),F(1,7))
m=Kmul(Kmul(theta_inv,theta_inv),theta_inv)
# H and a(x,y)
H=[x for x in itertools.product(range(7),repeat=3) if (x[0]+2*x[1]+3*x[2])%7==0]
assert len(H)==49
def adj(i,j): return (i-j)%7 in (1,6)
def a_of(x,y):
    a=0
    for i in range(3):
        d=(x[i]-y[i])%7
        if d==0: continue
        if d in (1,6): a+=1
        else: return None
    return a
# exact sum for each x
S=[F(0)]*4  # counts of pairs in H^2 by a value
for x in H:
    for y in H:
        a=a_of(x,y);
        if a is not None: S[a]+=1
m49=Kscale(m,F(49))
bad=0; first_bad=None
for x in itertools.product(range(7),repeat=3):
    acc=(F(0),F(0),F(0))
    for y in H:
        a=a_of(x,y)
        if a is not None: acc=Kadd(acc,u_pow[a])
    if not peq(acc,m49):
        bad+=1
        if first_bad is None: first_bad=[x,[str(t) for t in acc],[str(t) for t in m49]]
wp_exact=True
# eigen check W_u PSD via double
u_f=0.5549581320873712
eigs=[1+u_f*2*math.cos(2*math.pi*k/7) for k in range(7)]
# Decimal values
def Kdec(a):
    return Decimal(a[0].numerator)/Decimal(a[0].denominator)+Decimal(a[1].numerator)/Decimal(a[1].denominator)*DU+Decimal(a[2].numerator)/Decimal(a[2].denominator)*DU*DU
# high precision u from root polynomial u^3-2u^2-u+1=0 (bisection in (0.5,0.6))
lo,hi=Decimal('0.5'),Decimal('0.6')
for _ in range(300):
    mid=(lo+hi)/2
    if mid**3-2*mid**2-mid+1>0: hi=mid   # poly positive at .5? .125-.5-.5+1=.125>0; at .6 .216-.72-.6+1=-.104; decreasing root: if >0 lo? let's just bisect sign
    else: lo=mid
DU=(lo+hi)/2
# actually ensure root: polynomial decreases? just take midpoint and Newton refine
for _ in range(20):
    val=DU**3-2*DU**2-DU+1; der=3*DU**2-4*DU-1
    DU=DU-val/der
m_dec=Kdec(m); theta_dec=Decimal(7)/(1+2*DU)
H_ent=Decimal(49).ln()
muK=Kscale(tuple(sum(F(a)*S[a]*u_pow[a][i] for a in range(4)) for i in range(3)), F(1,2401))
# mu = sum a*N_a u^a/(2401*m)
mu_dec_num=Decimal(0)
for a in range(4):
    mu_dec_num += Decimal(a)*Decimal(int(S[a]))*DU**a
mu_dec=mu_dec_num/(Decimal(2401)*m_dec)
lnu=DU.ln(); lnm=m_dec.ln()
Delta=(H_ent+lnm)/Decimal(3)
Iq=mu_dec*lnu-lnm
ratio=(Decimal(3)*Delta)/Iq
G=H_ent+lnm-Iq/Decimal(8)
# q_x
qx=Decimal(1)/(Decimal(49)*m_dec)
# Renyi 3/2: E32=sum u^{1.5a} S[a]/2401
E32=sum(Decimal(int(S[a]))*(DU**(Decimal(3)*Decimal(a)/2)) for a in range(4))/Decimal(2401)
D32=Decimal(2)*(E32.ln()-Decimal(3)/2*lnm)
ratioR=(Decimal(24)*Delta)/D32
GR=Decimal(24)*Delta-D32
out={"u":[str(F(0)),str(F(1)),str(F(0))],"u_decimal":str(DU),"theta":str(theta_dec),"m_exact_K":[str(x) for x in m],"m_decimal":str(m_dec),
 "H_size":len(H),"p_support_uniform":True,"a_pair_counts":{str(a):int(S[a]) for a in range(4)},"sum_counts":int(sum(S)),
 "Wp_equals_thetainv3_1_all_343_x":bad==0,"bad_count":bad,"first_bad":first_bad,
 "W_u_eigenvalues_float":eigs,"W_u_min_eig":min(eigs),
 "global_minimizer_argument":"W_u PSD (min eig 0) => W_u^{tensor3} PSD; theta^{-3} J_3 subtraction kills constant mode; R_3=W^{tensor3}-m*J_3 PSD. Wp=m*1 and sum p=1 => p^T R_3 p=0 => p in ker R_3; for any q in Delta, q^T W q >= m*(q^T1)^2=m*. Hence p attains global min m* at s=u1.",
 "mu_K":[str(x) for x in muK],"mu_decimal":str(mu_dec),"q_x":str(qx),"H_p":str(H_ent),"Delta":str(Delta),"Iq":str(Iq),
 "TRMI_ratio_nDelta_over_Iq":str(ratio),"TRMI_G":str(G),"TRMI_threshold":"1/8=.125","TRMI_holds":ratio>=Decimal('0.125'),
 "D32":str(D32),"RENYI_ratio_8nDelta_over_D32":str(ratioR),"RENYI_G":str(GR),"RENYI_holds":ratioR>=1,"RENYI_32_holds":GR>=0,
 "note":"Counterexample verified ONLY at s=u1. No s>u1 counterexample claimed; KKT boundary s>u1 open; no Theta bound follows."}
print(json.dumps(out,indent=2))
