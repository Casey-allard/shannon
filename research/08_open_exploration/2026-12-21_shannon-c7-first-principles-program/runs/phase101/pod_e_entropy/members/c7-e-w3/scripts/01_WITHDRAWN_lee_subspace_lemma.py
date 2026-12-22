# WITHDRAWN AS A PROOF FOR PHASE101 (scope correction):
# This lemma concerns u^{Lee-weight} on the full F7-subspace W, NOT the actual signed-ternary
# D_B = {y in {0,+-1}^n : K_B y = 0} distribution.  It is retained only as a labelled non-applicable
# lemma and is not used in any Phase101 claim.
#!/usr/bin/env python3
"""p101-w3 :: exact Fourier certificate + closed-form threshold.

THEOREM (proved here).  Let W <= F_7^n be ANY F_7-linear subspace and let
u = 1/(2 cos(pi/7)).  Put Z = sum_{y in W} u^{wt(y)} and for an F_7-linear
functional L: W -> F_7, put P_c = Z^{-1} sum_{y in W, L(y)=c} u^{wt(y)} and
P1 = P_1 + P_{-1}, P2 = P_2 + P_{-2}, P3 = P_3 + P_{-3}.
Then
        (1 + cos(pi/7)) P1  <  1 - (1 - cos(2pi/7)) P2 - (1 - cos(4pi/7)) P3 <= 1,
in particular   P1 < p* := 1/(1 + cos(pi/7))  for EVERY linear functional L
(including L = 0), with strict inequality.

Proof: single-coordinate Fourier transform  phi_s = sum_{x in F_7} u^{|x|}
zeta_7^{s x} = 1 + 2 sum_{x=1}^3 u^x cos(2 pi s x / 7) is computed EXACTLY as
an element of Q(cos(pi/7)) and certified > 0 on the isolating interval
[9/10, 901/1000]; hence u^{wt} is strictly positive definite on F_7^n.
Extending L to a in F_7^n and Fourier-inverting gives
  F(a) := sum_{y in W} u^{wt(y)} zeta_7^{a.y} = 7^{-(n-dimW)} sum_{v in W^perp} prod_i phi_{a_i+v_i} > 0.
For k=3, f_3 := F(3a)/Z = sum_c P_c cos(2pi*3c/7) > 0.  Expanding with
p_c = p_{-c} and P0 = 1-P1-P2-P3 gives the displayed inequality (cos(6pi/7)
= -cos(pi/7), cos(12pi/7)=cos(2pi/7), cos(18pi/7)=cos(4pi/7)).
p* equals the recurrence constant of Phase 99 to 50+ digits (checked below).
"""
from fractions import Fraction as F
from decimal import Decimal, getcontext
import json, math, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

# ---------- exact arithmetic in Q(c), c = cos(pi/7), relation c^3=(4c^2+4c-1)/8
def padd(a,b): return tuple(x+y for x,y in zip(a,b))
def pscale(a,s): return tuple(x*s for x in a)
def pmul(a,b):
    # degree <= 4, reduce modulo 8c^3-4c^2-4c+1
    raw=[F(0)]*5
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            raw[i+j]+=x*y
    # reduce high to low: c^k = c^{k-3} * (4c^2+4c-1)/8
    for k in range(4,2,-1):
        coef=raw[k]
        if coef:
            raw[k]=F(0)
            raw[k-1]+=coef*F(1,2)   # c^{k-3} * c^2 * 4/8
            raw[k-2]+=coef*F(1,2)   # * c * 4/8
            raw[k-3]-=coef*F(1,8)   # * 1 * -1/8
    return tuple(raw[:3])
ONE=(F(1),F(0),F(0)); C=(F(0),F(1),F(0))
# u = 1/(2c) = 2 + 2c - 4c^2  (from P(c)=0 divided by 2c)
U=(F(2),F(2),F(-4))
# verify inverse: (2c)*U = 1 mod P
assert pmul((F(0),F(2),F(0)),U)==ONE
# Chebyshev T_k(c)
T=[ONE,C]
for k in range(2,20):
    T.append(padd(pmul((F(0),F(2),F(0)),T[-1]), pscale(T[-2],F(-1))))
def cos_k(k):  # cos(k*pi/7) = T_k(c)
    return T[k]
u_pow=[ONE,U,pmul(U,U),pmul(pmul(U,U),U)]
phi={}
for s in range(7):
    acc=ONE
    for x in range(1,4):
        term=pmul(u_pow[x], cos_k((2*s*x)%14))  # T_n(cos th)=cos(n th); T_{-}=T_
        acc=padd(acc, pscale(term,F(2)))
    phi[s]=acc
# ---------- exact interval evaluation on c in [9/10, 901/1000]
LO=F(9,10); HI=F(901,1000)
def pmulF(a,b): return a*b
def eval_interval(poly, lo=LO, hi=HI):
    # returns exact rational [min,max] of a0+a1 c+a2 c^2 over c in [lo,hi], c>0
    pw=[(F(1),F(1)),(lo,hi),(lo*lo,hi*hi)]
    low=F(0); high=F(0)
    for coeff,(a,b) in zip(poly,pw):
        if coeff>=0: low+=coeff*a; high+=coeff*b
        else: low+=coeff*b; high+=coeff*a
    return low,high
# isolating interval for c: P(9/10)<0<P(901/1000), P'>0 on interval
P=lambda x: 8*x**3-4*x**2-4*x+1
assert P(LO)<0<P(HI)
for x in (LO,HI):
    assert 24*x*x-8*x-4>0
cert={}
for s in range(7):
    lo,hi=eval_interval(phi[s])
    cert[str(s)]={"poly_num":[str(x.numerator) for x in phi[s]],"poly_den":[str(x.denominator) for x in phi[s]],
                  "lo":str(lo),"hi":str(hi),"positive":bool(lo>0),
                  "float":float(phi[s][0])+float(phi[s][1])*math.cos(math.pi/7)+float(phi[s][2])*math.cos(math.pi/7)**2}
pstar_sym=1/(1+math.cos(math.pi/7))
# ---------- high-precision decimal check that p*_given = 1/(1+cos(pi/7))
getcontext().prec=120
def dec_pi(prec):
    getcontext().prec=prec+20
    def atan_inv(n):
        x=Decimal(1)/Decimal(n); x2=x*x; term=x; s=x; k=1
        eps=Decimal(10)**(-(prec+12))
        while True:
            term=-term*x2; add=term/Decimal(2*k+1)
            if abs(add)<eps: break
            s+=add; k+=1
        return s
    return Decimal(16)*atan_inv(5)-Decimal(4)*atan_inv(239)
def dec_cos(x,prec):
    getcontext().prec=prec+20
    term=Decimal(1); s=term; k=1
    eps=Decimal(10)**(-(prec+12))
    while True:
        term=-term*x*x/Decimal((2*k-1)*(2*k))
        if abs(term)<eps: break
        s+=term; k+=1
    return s
pi=dec_pi(100)
cD=dec_cos(pi/Decimal(7),100)
pstarD=Decimal(1)/(Decimal(1)+cD)
pstar_given=Decimal("0.52604754180084351532382738598965980407686699685761751725992123971346079495580994")
diff=abs(pstarD-pstar_given)
# p* vs 1/(1+cos(pi/7)) also equals 2u/(2u+1)?  cos = 1/(2u)
out={
 "theorem":"P1(L) < p* = 1/(1+cos(pi/7)) for every F7-linear functional L on every F7-linear subspace W <= F7^n, u=1/(2cos(pi/7)).",
 "proof_steps":["phi_s>0 exact for s=0..6 (certificate below) => u^{wt} positive definite on F7^n",
   "F(a)=7^{-(n-dimW)} sum_{v in W^perp} prod phi_{a_i+v_i} > 0",
   "f3=F(3a)/Z=1-(1+cos(pi/7))P1+(cos(2pi/7)-1)P2+(cos(4pi/7)-1)P3>0",
   "=> (1+cos(pi/7))P1 < 1-(1-cos(2pi/7))P2-(1-cos(4pi/7))P3 <= 1 => P1<p*."],
 "phi_exact":cert,
 "min_phi_lo":min(F(c["lo"]) for c in cert.values()).__str__(),
 "pstar_float_1_1pluscos":repr(pstar_sym),
 "pstar_decimal_90":"%s"%(str(pstarD)[:92]),
 "pstar_given":str(pstar_given),
 "pstar_abs_diff_to_given":"%.3e"%float(diff),
 "pstar_matches_50_digits":bool(diff<Decimal(10)**(-50)),
 "constants":{str(s):{"phi_float":cert[str(s)]["float"],"phi_lo_float":float(F(cert[str(s)]["lo"]))} for s in range(7)},
 "u_float":repr(1/(2*math.cos(math.pi/7))),
}
(OUT/"01_fourier_certificate.json").write_text(json.dumps(out,indent=1))
print("phi_lo values:",{s:float(F(cert[str(s)]["lo"])) for s in range(7)})
print("min phi lower bound:",float(F(out["min_phi_lo"])))
print("p* =",str(pstarD)[:105])
print("|p*_decimal - p*_given| =", "%.3e"%float(diff))
print("pstar_float",repr(pstar_sym))
assert all(cert[str(s)]["positive"] for s in range(7))
assert out["pstar_matches_50_digits"]
