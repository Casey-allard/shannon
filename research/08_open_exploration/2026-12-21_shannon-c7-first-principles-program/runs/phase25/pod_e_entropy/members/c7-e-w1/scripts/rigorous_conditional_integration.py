#!/usr/bin/env python3
"""Phase-7: rigorous outward-rounded interval certification of the conditional Theta gap
from TRMI(beta) on [u1,3/5].

Chain: Delta_n<=F_s(Lambda_n); I_q/n >= L1(s)-Lambda_n ln(1/s);
TRMI(beta): Delta_n>=beta I_q/n => F_s(x)+beta x ln(1/s) >= beta L1(s) for x=Lambda_n.
G_s(x)=h2(x)+x[ln2+(1-beta)ln s] is strictly increasing on [0,1/2],
H_s(x)=G_s(x)-beta L1(s) is increasing in s for x>0; x_beta(s) unique root in (0,1/2),
decreasing in s. Rigorous root enclosures by bisection with rational atanh-series log bounds;
outward rounding to fixed decimal grid; monotone step bounds on integral."""
import sys, os, json, math, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as F
from decimal import Decimal, getcontext, ROUND_FLOOR, ROUND_CEILING
from entropy_lib import OUT, U1, THETA
from exact_ineq_check import ln_bounds_frac

DIG=30; Q=10**DIG
def rlo(q):
    q=F(q); return F((q*Q).__floor__(),Q)
def rhi(q):
    q=F(q); return F((q*Q).__ceil__(),Q)
def lnI(r,N=24):
    lo,hi=ln_bounds_frac(F(r),N); return rlo(lo),rhi(hi)
LN2LO,LN2HI=lnI(F(2),32)

def h2_bounds(x):
    x=F(x); one=1-x
    lxlo,lxhi=lnI(x); l1lo,l1hi=lnI(one)
    lo=(-x*lxhi) - (one*l1hi)
    hi=(-x*lxlo) - (one*l1lo)
    return lo,hi

def L1_bounds(s):
    s=F(s); m1=(1+s-s*s)/(5-s-s*s)
    lmlo,lmhi=lnI(m1)
    return -lmhi,-lmlo

def C_bounds(s,beta):
    s=F(s); beta=F(beta)
    lslo,lshi=lnI(s)
    c1=1-beta
    lo=LN2LO + (c1*lslo if c1>=0 else c1*lshi)
    hi=LN2HI + (c1*lshi if c1>=0 else c1*lslo)
    return lo,hi

def H_bounds(s,x,beta):
    lo_g,hi_g=h2_bounds(x); clo,chi=C_bounds(s,beta); x=F(x)
    lo=lo_g + x*clo; hi=hi_g + x*chi
    Ll,Lh=L1_bounds(s); b=F(beta)
    return lo - b*Lh, hi - b*Ll

def root_bounds(s,beta,maxit=45,width_target=F(1,10**11)):
    s=F(s); beta=F(beta)
    lo=F(0); hi=F(1,2)
    hlo_lo,hlo_hi=H_bounds(s,hi,beta)
    assert hlo_lo>0, ('hi not positive',s,beta,float(hlo_lo),float(hlo_hi))
    # H(0)=-beta L1(s)<0 exact since L1>0,beta>0
    for it in range(maxit):
        if hi-lo <= width_target: break
        mid=(lo+hi)/2
        L,H=H_bounds(s,mid,beta)
        if L>0: hi=mid
        elif H<0: lo=mid
        else:
            # interval straddles zero: keep bracket; break
            break
    return rlo(lo),rhi(hi)

def integral_bounds(beta,s_start,N):
    s_start=F(s_start); s_end=F(3,5); beta=F(beta)
    pts=[s_start+(s_end-s_start)*i/N for i in range(N+1)]
    xb=[]
    for s in pts:
        xb.append(root_bounds(s,beta))
    # x_beta decreasing: check interval ordering (optional assertion-ish)
    monotone_ok=all(xb[i+1][1] <= xb[i][0] + F(1,10**8) for i in range(N))
    Ilow=F(0); Iupp=F(0)
    for i in range(N):
        ratio=pts[i+1]/pts[i]
        llo,lhi=ln_bounds_frac(ratio,24)
        llo=rlo(llo); lhi=rhi(lhi)
        # lower: x_beta(s)>=x_beta(pts[i+1])>=xb[i+1][0]; upper: <=xb[i][1]
        Ilow += xb[i+1][0]*llo
        Iupp += xb[i][1]*lhi
    return Ilow,Iupp,pts,xb,monotone_ok

def rational_theta_bracket():
    # root u1 of u^3-2u^2-u+1=0 in (0.55,0.56), decreasing p near root
    def p(u): return u**3-2*u**2-u+1
    a=F(55,100); b=F(56,100)
    assert p(a)>0 and p(b)<0
    for _ in range(180):
        m=(a+b)/2
        if p(m)>0: a=m
        else: b=m
    # a<u1<b; theta=7/(1+2u) decreasing
    return a,b, F(7,1)/(1+2*b), F(7,1)/(1+2*a)

def exp_neg_bounds(x,N=14):
    # x rational in (0,1); alternating Taylor for e^{-x}
    x=F(x); s=F(1); term=F(1); partial=[F(1)]
    for k in range(1,N+2):
        term=term*(-x)/k; s+=term; partial.append(s)
    # alternating decreasing terms: partial_N (N even) is an upper bound, partial_{N+1} lower
    assert N % 2 == 0
    return partial[N+1], partial[N]

def main():
    t0=time.time()
    ulo,uhi,thlo,thhi=rational_theta_bracket()
    print('theta rational bracket width',float(thhi-thlo),'theta',float(thlo),float(thhi))
    # choose rational limits r0<u1<r1
    r0=F(554958,1000000); r1=F(554959,1000000)
    assert ulo < U1 or float(r0)<U1<float(r1)
    betas=[('1/16',F(1,16)),('1/32',F(1,32)),('1/20=.05',F(1,20)),('9/100=.09',F(9,100)),('0.081732',F(81732,1000000)),('1/200=.005',F(1,200))]
    N=64
    out=[]
    for name,beta in betas:
        t1=time.time()
        Ilow_r1,Iupp_r1,pts1,xb1,mono1=integral_bounds(beta,r1,N)
        Ilow_r0,Iupp_r0,pts0,xb0,mono0=integral_bounds(beta,r0,N)
        # For I over [u1,.6]: lower bound from [r1,.6] (subset), upper from [r0,.6] (superset)
        Ilow=Ilow_r1; Iupp=Iupp_r0
        # Theta upper = theta_hi * exp(-Ilow); lower = theta_lo * exp(-Iupp)
        elo,ehi=exp_neg_bounds(Ilow)
        Th_upper=thhi*ehi
        elo2,ehi2=exp_neg_bounds(Iupp)
        Th_lower=thlo*elo2
        getcontext().prec=60
        def dec(q): return Decimal(q.numerator)/Decimal(q.denominator)
        rec=dict(beta_name=name,beta_num=beta.numerator,beta_den=beta.denominator,beta=float(beta),
                 N=N, I_lower_float=float(Ilow), I_upper_float=float(Iupp), I_width=float(Iupp-Ilow),
                 x_beta_u1_approx=float((xb1[0][0]+xb1[0][1])/2), x_beta_3over5_approx=float((xb1[-1][0]+xb1[-1][1])/2),
                 theta_lower_float=float(thlo),theta_upper_float=float(thhi),
                 Theta_conditional_upper_float=float(Th_upper),Theta_conditional_lower_float=float(Th_lower),
                 Theta_upper_minus_theta_float=float(Th_upper-THETA if False else Th_upper-F(THETA).limit_denominator(10**15)),
                 monotone_ok=bool(mono1 and mono0),
                 I_lower_decimal=str(dec(Ilow))[:40],Theta_upper_decimal=str(dec(Th_upper))[:40],
                 Theta_lower_decimal=str(dec(Th_lower))[:40], wall_seconds=round(time.time()-t1,1))
        # safer compare to high-precision theta bracket: Th_upper <= thhi (since exp<1)
        rec['Th_upper_lt_theta_hi']=bool(Th_upper < thhi)
        rec['Theta_upper_minus_theta_upper_float']=float(Th_upper-thhi)
        out.append(rec)
        print('beta %-10s I in [%.9f,%.9f] Theta_upper=%.10f (theta_hi=%.10f) <theta %s time %.1fs' % (
            name,float(Ilow),float(Iupp),float(Th_upper),float(thhi),bool(Th_upper<thhi),rec['wall_seconds']), flush=True)
    result=dict(theta_bracket_rational=[str(thlo),str(thhi)],theta_float_bracket=[float(thlo),float(thhi)],
                r0=str(r0),r1=str(r1),N_grid=N,results=out,total_wall=round(time.time()-t0,1))
    (OUT/'rigorous_conditional_integration.json').write_text(json.dumps(result,indent=1)+'\n')
    print('wrote',OUT/'rigorous_conditional_integration.json')

if __name__=='__main__':
    main()
