#!/usr/bin/env python3
"""Independent exact verification in Q(y)=Q[y]/(y^3-y^2-2y+1), y=2cos(pi/7), of the
circulant primal/dual theta(Q_H) certificates generated (read-only) by Pod V w1's
shannon_calib.quotient.theta_QH_certificate. Verifies every Fourier eigenvalue,
primal objective, dual objective, and dual stationarity for all eight H.
"""
import sys,os,json,math
from fractions import Fraction as F
from functools import reduce
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs')
ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
W1=os.path.join(ROOT,'runs','phase2','pod_v_verify','c7-v-w1')
sys.path.insert(0,W1)
from shannon_calib.quotient import theta_QH_certificate, qh_lines

# Own cubic field arithmetic: triple (a,b,c) = a+b*y+c*y^2; y^3=y^2+2y-1; y^4=3y^2+y-1
def norm(z):
    a,b,c=z
    return (F(a),F(b),F(c))
def add(x,y):
    return tuple(u+v for u,v in zip(x,y))
def sub(x,y):
    return tuple(u-v for u,v in zip(x,y))
def mul(x,y):
    a0,a1,a2=x; b0,b1,b2=y
    d0=a0*b0; d1=a0*b1+a1*b0; d2=a0*b2+a1*b1+a2*b0; d3=a1*b2+a2*b1; d4=a2*b2
    return (d0-d3-d4, d1+2*d3+d4, d2+d3+3*d4)
ZERO=(F(0),F(0),F(0)); ONE=(F(1),F(0),F(0)); Y=(F(0),F(1),F(0))
def scal(c,x): return tuple(F(c)*v for v in x)
def from_triple(t): return (F(t[0]),F(t[1]),F(t[2]))
def approx(z):
    yy=2*math.cos(math.pi/7); a,b,c=z; return float(a)+float(b)*yy+float(c)*yy*yy
# exact sign via rational interval bracket for y=2cos(pi/7): use tight decimal rational bracket
# y = 1.8019377358048382524722046390148901023318383242633265976...
YLO=F(18019377358048382524722046390148901023318383242633265976,10**55)
YHI=F(18019377358048382524722046390148901023318383242633265977,10**55)
def sign(z):
    a,b,c=z
    if b==0 and c==0: return (1 if a>0 else (-1 if a<0 else 0))
    # interval eval using rational bracket; y^2 interval
    ylo,yhi=YLO,YHI
    def imul(xlo,xhi,ylo,yhi):
        vals=[xlo*ylo,xlo*yhi,xhi*ylo,xhi*yhi]; return (min(vals),max(vals))
    # eval a+b*y+c*y^2
    blo,bhi=(b*ylo,b*yhi) if b>=0 else (b*yhi,b*ylo)
    y2lo,y2hi=imul(ylo,yhi,ylo,yhi)
    clo,chi=(c*y2lo,c*y2hi) if c>=0 else (c*y2hi,c*y2lo)
    lo=a+blo+clo; hi=a+bhi+chi
    if lo>0: return 1
    if hi<0: return -1
    raise ValueError(f'inconclusive sign for {z}')
# cosine table C[m]=2cos(2*pi*m/7)=2cos(m*pi/7) (since cos(2pi m/7)=cos(pi m/7)? no! 2pi*m/7 vs pi*m/7 differ! careful)
# y=2cos(pi/7): 2cos(2pi m/7)=c_{2m}, where c_n=2cos(n*pi/7), recurrence c_{n+1}=y*c_n-c_{n-1}
def cos_table():
    c=[scal(2,ONE),Y]
    for n in range(1,14): c.append(sub(mul(Y,c[-1]),c[-2]))
    # c[n]=2cos(n pi/7); need 2cos(2pi*m/7)=c[2m mod14]
    return [c[(2*m)%14] for m in range(7)]
COS=cos_table()
# verify numerically
yy=2*math.cos(math.pi/7)
print('cos table numeric check max err',max(abs(approx(COS[m])-2*math.cos(2*math.pi*m/7)) for m in range(7)))

def cos_value(m): return COS[m%7]

def verify_one(cert):
    B=cert['H_generator']; res={}
    target=(F(-35),F(98),F(-42))
    # primal
    pr=cert['primal']; x0=from_triple(pr['x0']); Np=[tuple(d) for d in pr['pair_reps']]
    xs=[from_triple(v) for v in pr['x_pair_values']]
    peigs=[]
    for u in range(7):
        for v in range(7):
            val=x0
            for x,d in zip(xs,Np):
                m=(u*d[0]+v*d[1])%7
                val=add(val,mul(x,cos_value(m)))
            peigs.append(val)
    psigns=[sign(z) for z in peigs]
    primal_nonneg=all(s>=0 for s in psigns)
    # objective 1 + 98 sum xs (x0=1/49)
    obj=add(ONE,scal(98,reduce(add,xs,ZERO)))
    # dual
    du=cert['dual']; c0=from_triple(du['c0']); Sp=[tuple(d) for d in du['pair_reps']]; cps=[from_triple(v) for v in du['c_pair_values']]
    deigs=[]
    for u in range(7):
        for v in range(7):
            val=c0
            for cp,d in zip(cps,Sp):
                m=(u*d[0]+v*d[1])%7
                val=add(val,mul(cp,cos_value(m)))
            for d in Np:
                m=(u*d[0]+v*d[1])%7
                val=sub(val,cos_value(m))
            deigs.append(val)
    dsigns=[sign(z) for z in deigs]
    dual_nonneg=all(s>=0 for s in dsigns)
    objd=add(c0,ONE)
    # dual stationarity: for each p in Np, sum_k deigs(k)*C_{k,p} == -98
    stat=[]
    for d in Np:
        s=ZERO
        for idx,(u,v) in enumerate([(u,v) for u in range(7) for v in range(7)]):
            m=(u*d[0]+v*d[1])%7
            s=add(s,mul(deigs[idx],cos_value(m)))
        stat.append(s)
    stat_ok=all(z==scal(-98,ONE) for z in stat)
    # normalization identity: sum deigs =49 c0 ; x0=1/49 gives x0*sum= c0
    sumde=reduce(add,deigs,ZERO)
    sum_ok=(sumde==scal(49,c0))
    res={'H':B,'primal_nonneg_all49':primal_nonneg,'primal_min_eig':min(approx(z) for z in peigs),
         'x0_is_1_over_49':x0==(F(1,49),F(0),F(0)),'primal_obj_triple':[str(v) for v in obj],'primal_obj_approx':approx(obj),
         'primal_obj_equals_target':obj==target,
         'dual_nonneg_all49':dual_nonneg,'dual_min_eig':min(approx(z) for z in deigs),
         'dual_obj_triple':[str(v) for v in objd],'dual_obj_equals_target':objd==target,'primal_dual_equal':obj==objd,
         'dual_stationarity_all_Np':stat_ok,'dual_normalization_sum_ok':sum_ok,
         'certified':bool(primal_nonneg and dual_nonneg and obj==target and objd==target and stat_ok and sum_ok and x0==(F(1,49),F(0),F(0)))}
    return res

if __name__=='__main__':
    allout={}; allok=True
    for B in qh_lines():
        cert=theta_QH_certificate(B)
        r=verify_one(cert)
        allout[str(B)]=r; allok=allok and r['certified']
        print(B,'certified',r['certified'],'primal_min',r['primal_min_eig'],'dual_min',r['dual_min_eig'],'obj',r['primal_obj_triple'])
        if not r['certified']:
            print(json.dumps(r,indent=1))
    out={'all_eight_certified':allok,'target_triple':['-35','98','-42'],'results':allout}
    with open(os.path.join(OUT,'exact_theta_certificates_verified.json'),'w') as fh: json.dump(out,fh,indent=1)
    print('ALL EIGHT CERTIFIED:',allok)
