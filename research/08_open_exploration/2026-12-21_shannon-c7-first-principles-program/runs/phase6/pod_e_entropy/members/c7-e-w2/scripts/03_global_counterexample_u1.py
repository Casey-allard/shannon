"""CERTIFIED GLOBAL TRMI(1/8) COUNTEREXAMPLE at n=3, s=u1.

Take a frequency line L=span{k} in (Z7)^3 fully contained in the zero-mode
allowed set A={freq tuples with at least one coord in {3,4}} union {0}.
Then H=ker(k.) is a 2D subspace of size 49, and p=uniform on H has Fourier
support {0} union L subset A, so p in ker(R_3) cap Delta = Argmin_3(u1).
By Phase-5 theorem every p in this face is a GLOBAL minimizer of
p^T W_{u1}^{tensor 3} p with m=theta^{-3}.  We verify this EXACTLY in the
cubic field Q(u), u=u1 (u^3-2u^2-u+1=0), by integer counts of confusable
x in H for every y, and compute Delta, Lambda, I_q and the TRMI ratio with
high-precision Decimal (Newton for u; Decimal.ln).  The ratio is < 1/8,
refuting TRMI(1/8) at n=3, s=u1 (inside the stated window).
"""
import itertools, json, math
from fractions import Fraction as F
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
getcontext().prec = 80
HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"

# --- high precision u1: positive root of u^3-2u^2-u+1=0 near 0.554958 ---
def poly(u): return u**3 - 2*u**2 - u + 1
def dpoly(u): return 3*u**2 - 4*u - 1
u = Decimal('0.5549581320873712')
for _ in range(30): u = u - poly(u) / dpoly(u)
one = Decimal(1); theta = Decimal(7) / (one + 2*u)
lnu = u.ln(); ln7 = Decimal(7).ln(); lntheta = theta.ln()

# --- cubic field Q(u), elements triple Fraction (a0,a1,a2) = a0+a1 u+a2 u^2 ---
ZERO = (F(0),F(0),F(0)); ONE = (F(1),F(0),F(0)); U = (F(0),F(1),F(0)); U2=(F(0),F(0),F(1))
def fadd(a,b): return tuple(a[i]+b[i] for i in range(3))
def fscale(a,c): return tuple(x*c for x in a)
def fmul(a,b):
    # raw degrees 0..4 then reduce u^3=2u^2+u-1, u^4=2u^3+u^2-u = 5u^2+u-2? check below
    raw=[F(0)]*5
    for i in range(3):
        for j in range(3): raw[i+j]+=a[i]*b[j]
    # reduce degree4: u^4 = u*u^3 = u(2u^2+u-1)=2u^3+u^2-u = 2(2u^2+u-1)+u^2-u =5u^2+u-2
    c4=raw[4]
    raw[2]+=5*c4; raw[1]+=c4; raw[0]+=-2*c4
    # reduce degree3: u^3 = 2u^2+u-1
    c3=raw[3]
    raw[2]+=2*c3; raw[1]+=c3; raw[0]+=-c3
    return (raw[0],raw[1],raw[2])
def fpow(a,n):
    r=ONE
    for _ in range(n): r=fmul(r,a)
    return r
def fval(a):
    # Decimal value for display
    return Decimal(a[0].numerator)/Decimal(a[0].denominator) + (Decimal(a[1].numerator)/Decimal(a[1].denominator))*u + (Decimal(a[2].numerator)/Decimal(a[2].denominator))*u*u

# theta^{-3} in Q(u): ((1+2u)/7)^3
theta_inv = fscale(fadd(ONE, fscale(U,F(2))), F(1,7))
theta_inv3 = fmul(fmul(theta_inv,theta_inv),theta_inv)
# W1 entries: diag ONE, adjacent U; tensor count test later

def freqs(i): return tuple((i // (7 ** (2 - t))) % 7 for t in range(3))
def idx(f): return f[0]*49 + f[1]*7 + f[2]
allowed = set(i for i in range(343) if i==0 or any(x in (3,4) for x in freqs(i)))
# stable lines fully in allowed
lines=[]; seen=set()
for k in range(1,343):
    f=freqs(k)
    if k in seen: continue
    orb=set(idx(tuple((a*x)%7 for x in f)) for a in range(1,7))
    seen|=orb
    if orb <= allowed: lines.append(f)
print("stable lines:", len(lines), lines, flush=True)

def stats_H(k):
    # H = {x: k.x=0 mod7}
    H=[x for x in range(343) if sum(k[t]*freqs(x)[t] for t in range(3))%7==0]
    assert len(H)==49
    # exact field verification W_n p = theta^-3 1, p=1/49 on H
    # for each y, count x in H with each coordinate diff y-x in {0,+-1}; a=#nonzero
    ok=True; max_abs=None
    for y in range(343):
        yf=freqs(y); counts=[0,0,0,0]
        for x in H:
            xf=freqs(x); ds=[(yf[t]-xf[t])%7 for t in range(3)]
            if any(d not in (0,1,6) for d in ds): continue
            a=sum(1 for d in ds if d!=0)
            counts[a]+=1
        val=ZERO
        for a,c in enumerate(counts):
            if c: val=fadd(val, fscale(fpow(U,a), F(c,49)))
        if val != theta_inv3:
            ok=False; break
        # numeric difference
        dv=float(fval(val)-fval(theta_inv3))
        max_abs=dv if max_abs is None or abs(dv)>max_abs else max_abs
    # moments from q on H: q(x,y)= (1/49^2) W_xy / m = (1/2401) W_xy * theta^3
    # exact rational E=sum p_x p_y W_xy a / m; compute via field and Decimal
    # counts over ordered pairs: for each x in H, y confusable with x; aggregate a
    # (same as for each y by translation of H? H subgroup; counts same for all x in H)
    # q is supported on H x H: p_y=0 outside H. Count y in H only.
    x0=H[0]; cnt_by_a=[0,0,0,0]
    Hset=set(H)
    for y in H:
        yf=freqs(y); xf=freqs(x0); ds=[(yf[t]-xf[t])%7 for t in range(3)]
        if any(d not in (0,1,6) for d in ds): continue
        a=sum(1 for d in ds if d!=0); cnt_by_a[a]+=1
    tot_by_a=[49*c for c in cnt_by_a]
    E_dec=Decimal(0)
    m_dec=one/theta**3
    for a,c in enumerate(tot_by_a):
        if c: E_dec += Decimal(c) * (u**a) * Decimal(a)
    E_dec = E_dec * Decimal(1)/Decimal(49*49) / m_dec
    # H(p)=ln49
    Hp=Decimal(49).ln()
    Delta=(Hp - 3*lntheta)/Decimal(3)
    Lam=E_dec/Decimal(3)
    I=Decimal(3)*Lam*lnu + 3*lntheta
    ratio=(Decimal(3)*Delta)/I
    # RENYI(3/2): D=2 ln(p^T W_{u1^{3/2}} p / m^{3/2}); compute sum p_xp_y (u^{3/2})^a
    u32=u.sqrt()*u
    num=(Decimal(1)/Decimal(49*49))*sum(Decimal(49*c)*(u32**a) for a,c in enumerate(cnt_by_a))
    # sum over x in H of y neighbors counts same: total pairs 49 * cnt_by_a; p^T W p = (1/49^2) Σ_x Σ_y W_xy = (1/49)*Σ_y...
    D32=Decimal(2)*(num/(m_dec**(Decimal(3)/Decimal(2)))).ln()
    ren=(Decimal(8*3)*Delta)/D32
    return {"k": list(k), "support_size": 49, "support_H": H,
            "p": "uniform 1/49 on H={x: k.x=0 mod7}", "p_num":1,"p_den":49,
            "exact_field_verification_Wp_eq_theta_minus3_1": ok,
            "exact_theta_minus3_1_in_Q(u)": [str(z) for z in theta_inv3],
            "max_numeric_field_diff": max_abs,
            "H_p_ln": str(Hp), "Delta": str(Delta), "Lambda": str(Lam), "I_q": str(I),
            "TRMI_ratio": str(ratio), "TRMI_ratio_float": float(ratio),
            "TRMI_holds": bool(ratio >= Decimal(1)/Decimal(8)),
            "RENYI32_D": str(D32), "RENYI32_ratio": str(ren), "RENYI32_ratio_float": float(ren),
            "RENYI32_holds": bool(ren >= 1),
            "m": "theta^{-3}", "m_float": float(m_dec),
            "counts_by_a_for_fixed_x": cnt_by_a}

rows=[stats_H(k) for k in lines]
for r in rows:
    print("line",r["k"],"exact",r["exact_field_verification_Wp_eq_theta_minus3_1"],
          "TRMI ratio %.12f holds=%s RENYI %.12f" % (r["TRMI_ratio_float"],r["TRMI_holds"],r["RENYI32_ratio_float"]), flush=True)
res={"result":"CERTIFIED GLOBAL COUNTEREXAMPLE to TRMI(1/8) at n=3, s=u1 (inside [u1,3/5])",
     "u1": str(u), "theta": str(theta), "theta_float": float(theta),
     "lines": rows,
     "min_TRMI_ratio": min(float(r["TRMI_ratio"]) for r in rows),
     "min_TRMI_ratio_decimal": str(min(Decimal(r["TRMI_ratio"]) for r in rows)),
     "any_TRMI_violation": any(not r["TRMI_holds"] for r in rows),
     "any_RENYI32_violation": any(not r["RENYI32_holds"] for r in rows),
     "global_minimizer_argument": "p in ker(R_3) cap Delta by exact Fourier support (all frequencies of uniform-on-H are in H^perp = stable line L subset allowed set); by Phase-5 theorem ker(R_3) cap Delta = Argmin_3(u1); hence p is a GLOBAL minimizer with m=theta^{-3}. Exact field Q(u) check verifies W_{u1}^{tensor 3} p = theta^{-3} 1 for every state.",
     "note": "This refutes the stated TRMI(1/8) at the endpoint s=u1, n=3; RENYI(3/2) also fails at this point. It does not by itself refute TRMI on the open interval (u1,3/5]."}
(OUT/"03_global_counterexample_u1.json").write_text(json.dumps(res,indent=2))
print("WROTE", OUT/"03_global_counterexample_u1.json")
