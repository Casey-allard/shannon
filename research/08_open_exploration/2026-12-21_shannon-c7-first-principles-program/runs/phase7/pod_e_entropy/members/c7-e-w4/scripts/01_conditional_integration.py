#!/usr/bin/env python3
"""Phase-7 task 1: rigorous rational interval verification of the conditional
integration implication  TRMI(beta) on [u1,3/5]  =>  Theta(C7) <= theta*exp(-I) < theta.
All interval enclosures use Fraction arithmetic and rational Taylor/atanh bounds
for log/exp.  No floating-point fact is used in a certificate; floats only choose
trial rationals that are then verified by interval inequalities.

Chain (phase-1 w3, R30-1):
  (1/n)ln alpha_n = ln theta - int_{u1}^1 Lambda_n(s) ds/s.
  TRMI(beta): Delta_n >= beta I_q/n for every global minimizer.
  Proved: Delta<=F_s(Lambda), I_q/n>=L1(s)-Lambda ln(1/s), Lambda<=1.
  => G_s(x):=F_s(x)+beta x ln(1/s) >= beta L1(s), x=Lambda_n(s).
  G_s concave in x, increasing on [0,2s/(1+2s)]; smallest positive root
  x_beta(s) in (0,2s/(1+2s)); G_s(x)>=beta L1(s) for x in [x_beta(s),1]
  (concavity + G_s(1)>=beta L1(s)).
  Hence Lambda_n(s)>=x_beta(s) and Theta<=theta exp(-int_{u1}^{3/5} x_beta ds/s).
"""
import json, math, time
from fractions import Fraction as F
from pathlib import Path
from scipy.optimize import brentq
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"
NLOG=18
def ln_int(q):
    """Rigorous [lo,hi] Fraction enclosure of ln(q), q>0 rational."""
    q=F(q); assert q>0
    if q==1: return F(0),F(0)
    k=0; t=q
    while t<1: t*=2; k-=1
    while t>=2: t/=2; k+=1
    # t in [1,2); atanh u=(t-1)/(t+1) in [0,1/3]
    u=(t-1)/(t+1)
    def atanh_bounds(u):
        # ln t = 2 sum_{j>=0} u^(2j+1)/(2j+1), remainder <= 2u^(2N+1)/((2N+1)(1-u^2))
        s=F(0); p=u
        for j in range(NLOG):
            s+=p/(2*j+1); p*=u*u
        rem=2*p/((2*NLOG+1)*(1-u*u)) if u>0 else F(0)
        return 2*s,2*s+rem
    def ln2_bounds():
        u=F(1,3); s=F(0); p=u
        for j in range(NLOG):
            s+=p/(2*j+1); p*=u*u
        rem=2*p/((2*NLOG+1)*(1-u*u))
        return 2*s,2*s+rem
    ltlo,lthi=atanh_bounds(u)
    if k==0: return ltlo,lthi
    l2lo,l2hi=ln2_bounds(); kk=F(k)
    if k>0: return kk*l2lo+ltlo, kk*l2hi+lthi
    return kk*l2hi+ltlo, kk*l2lo+lthi
def h2_int(x):
    """h2(x)=-x ln x -(1-x)ln(1-x), x in (0,1) rational."""
    x=F(x); assert 0<x<1
    lxlo,lxhi=ln_int(x); l1lo,l1hi=ln_int(1-x)
    # -x ln x interval
    a1lo=-x*lxhi; a1hi=-x*lxlo
    y=1-x; a2lo=-y*l1hi; a2hi=-y*l1lo
    return a1lo+a2lo, a1hi+a2hi
def ln_ratio_bounds(lo,hi):
    """For positive rationals lo<=hi, enclose [ln(lo),ln(hi)] (ln monotone)."""
    assert lo<=hi
    return ln_int(lo)[0], ln_int(hi)[1]
def L1_bounds(slo,shi):
    """L1(s)=-ln m1(s), m1=(1+s-s^2)/(5-s^2-s), s in [slo,shi] (within [u1,.6])."""
    slo=F(slo); shi=F(shi); crit=F(1,2)
    def num(s): return 1+s-s*s
    def den(s): return 5-s*s-s
    cand=[slo,shi]+([crit] if slo<=crit<=shi else [])
    nlo=min(num(s) for s in cand); nhi=max(num(s) for s in cand)
    # den decreasing on positive s
    dlo=den(shi); dhi=den(slo)
    mlo=nlo/dhi; mhi=nhi/dlo
    lm_lo,lm_hi=ln_int(mlo)[0],ln_int(mhi)[1]
    return -lm_hi,-lm_lo
def F_bounds(x,slo,shi):
    """F_s(x)=h2(x)+x ln(2s) for s in [slo,shi], x rational in [0,1]."""
    x=F(x); llo,lhi=ln_ratio_bounds(2*F(slo),2*F(shi))
    if x==1:
        return llo,lhi
    if x==0:
        return F(0),F(0)
    hlo,hhi=h2_int(x)
    return hlo+x*llo,hhi+x*lhi
def G_bounds(x,beta,slo,shi):
    x=F(x); beta=F(beta); flo,fhi=F_bounds(x,slo,shi)
    # ln(1/s) decreasing in s: ln(1/s) in [ln(1/shi),ln(1/slo)]
    llo,lhi=ln_ratio_bounds(F(1,shi),F(1,slo))
    tlo=beta*x*llo; thi=beta*x*lhi
    return flo+tlo,fhi+thi
def check_root_gt(x,beta,slo,shi):
    """True if rigorously x < x_beta(s) for all s in [slo,shi] (G increasing in x there)."""
    gu,_=G_bounds(x,beta,slo,shi)
    l1lo,_=L1_bounds(slo,shi)
    return gu < beta*l1lo
def check_root_lt(x,beta,slo,shi):
    """True if rigorously x > x_beta(s) for all s in [slo,shi]."""
    gl,_=G_bounds(x,beta,slo,shi)
    _,l1hi=L1_bounds(slo,shi)
    return gl > beta*l1hi
def xbeta_float(s,beta):
    # float root for choosing trial rationals
    def G(x):
        if x<=0: return 0.0
        h=-x*math.log(x)-(1-x)*math.log(1-x)
        return h+x*math.log(2*s)+beta*x*math.log(1/s)
    L1=-math.log((1+s-s*s)/(5-s*s-s))
    lo=1e-12; hi=2*s/(1+2*s)
    return brentq(lambda x:G(x)-beta*L1,lo,hi)
def exp_neg_bounds(I):
    """Rigorous [lo,hi] Fraction for exp(-I), I>=0 rational (alternating series)."""
    I=F(I)
    # partial sums alternating; for I<=1 terms decrease
    term=F(1); s=F(0); lo=None; hi=None
    for k in range(0,40):
        s+=term
        if k%2==0: hi=s  # even partial > true
        else: lo=s         # odd partial < true
        term*= -I/(k+1)
    assert lo is not None and hi is not None and lo<=hi
    # ensure next term is small and monotone; sufficient with I<=1
    return lo,hi
def find_u1_bounds():
    # c=2cos(pi/7) root of c^3-c^2-2c+1=0, c in [1.8019,1.8020]
    def poly(c): return c**3-c**2-2*c+1
    lo=F(18019,10000); hi=F(18020,10000)
    assert poly(lo)<0 and poly(hi)>0
    for _ in range(70):
        mid=(lo+hi)/2
        if poly(mid)<0: lo=mid
        else: hi=mid
    # c increasing root: lo < c < hi
    ulo=1/hi; uhi=1/lo
    return ulo,uhi
def compute_beta(beta,Ngrid=60,s_start=F(111,200)):
    beta=F(beta) if isinstance(beta,int) else beta
    ulo,uhi=find_u1_bounds()
    # theta=7/(1+2u1), decreasing in u1 -> upper bound at ulo
    theta_hi=7/(1+2*ulo)
    pts=[s_start+(F(3,5)-s_start)*j/Ngrid for j in range(Ngrid+1)]
    # verify G_s(1)>=beta L1 for all s [s_start,.6]
    g1lo,_=G_bounds(F(1),beta,s_start,F(3,5)); _,l1hi=L1_bounds(s_start,F(3,5))
    assert g1lo>=beta*l1hi, "G(1) endpoint check failed"
    # verify x in increasing region < 2s/(1+2s)
    xmax_region=2*s_start/(1+2*s_start)
    xlo_list=[]; xhi_list=[]; I_lo=F(0); I_hi=F(0)
    for j in range(Ngrid):
        a,b=pts[j],pts[j+1]
        rf=[xbeta_float(float(t),float(beta)) for t in (a,(a+b)/2,b)]
        xmin=min(rf); xmax=max(rf)
        margin=1e-5
        for _ in range(20):
            xv=max(0.0,xmin-margin); xlo=F(int(xv*10**9),10**9)
            if check_root_gt(xlo,beta,a,b): break
            margin*=2
        else: raise RuntimeError("could not certify lower root")
        margin_hi=1e-5
        for _ in range(20):
            xv=min(xmax_region-1e-9,xmax+margin_hi); xhi=F(int(xv*10**9)+1,10**9)
            if xhi<xmax_region and check_root_lt(xhi,beta,a,b): break
            margin_hi*=2
        else: xhi=None
        okhi=xhi is not None
        xlo_list.append(float(xlo)); xhi_list.append(float(xhi) if okhi else None)
        # integral lower/upper using xlo and xhi when ok
        ratio=b/a  # s_{j+1}/s_j >1
        lnlo,lnhi=ln_int(ratio)
        I_lo+=xlo*lnlo
        if okhi: I_hi+=xhi*lnhi
        else: I_hi=None
    # theta upper and exp upper
    elo,ehi=exp_neg_bounds(I_lo)
    Theta_hi=theta_hi*ehi
    Theta_lo=None
    if I_hi is not None:
        elo2,ehi2=exp_neg_bounds(I_hi)
        theta_lo=7/(1+2*uhi)
        Theta_lo=theta_lo*elo2
    # root certs at selected points (rigorous single-point brackets)
    root_table=[]
    for srat in [s_start,F(14,25),F(29,50),F(59,100),F(3,5)]:
        xf=xbeta_float(float(srat),float(beta))
        margin=1e-6
        while True:
            xv=max(0.0,xf-margin); xl=F(int(xv*10**9),10**9)
            if check_root_gt(xl,beta,srat,srat): break
            margin*=2
        margin=1e-6
        while True:
            xv=min(xmax_region-1e-9,xf+margin); xh=F(int(xv*10**9)+1,10**9)
            if xh<xmax_region and check_root_lt(xh,beta,srat,srat): break
            margin*=2
        root_table.append({"s":[srat.numerator,srat.denominator],"s_float":float(srat),
                           "x_lo":[xl.numerator,xl.denominator],"x_hi":[xh.numerator,xh.denominator],
                           "x_lo_float":float(xl),"x_hi_float":float(xh)})
    return {"beta":[beta.numerator,beta.denominator] if isinstance(beta,F) else beta,"beta_float":float(beta),
            "grid_intervals":Ngrid,"s_start":[s_start.numerator,s_start.denominator],"s_end":[3,5],
            "u1_bounds":[float(ulo),float(uhi)],"theta_upper_float":float(theta_hi),
            "I_lower_float":float(I_lo),"I_upper_float":float(I_hi) if I_hi is not None else None,
            "Theta_upper_float":float(Theta_hi),
            "Theta_interval_float":[float(Theta_lo) if Theta_lo is not None else None,float(Theta_hi)],
            "I_lower_fraction_bits":I_lo.numerator.bit_length(),
            "root_brackets":root_table,
            "status":"rigorous conditional interval (TRMI(beta) assumed; premise unproved for all beta>0)"}
if __name__=="__main__":
    t0=time.time(); res={}
    betas=[F(1,8),F(1,16),F(1,32),F(1,20),F(1,200),F(9,100),F(81732,1000000)]
    for b in betas:
        r=compute_beta(b,Ngrid=24); res[str(b)]=r
        print("beta %-9s Theta in [%.8f, %.8f]  I_low %.8f  x(.6)=[%.6f,%.6f] t=%.1f"%(
            str(b),r["Theta_interval_float"][0] if r["Theta_interval_float"][0] else -1,r["Theta_upper_float"],
            r["I_lower_float"],r["root_brackets"][-1]["x_lo_float"],r["root_brackets"][-1]["x_hi_float"],time.time()-t0),flush=True)
    with open(OUT/"conditional_integration.json","w") as f: f.write(json.dumps(res,indent=2)+"\n")
