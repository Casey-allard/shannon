#!/usr/bin/env python3
"""Independent exact + high-precision audit of Pod E s=u1,n=3 boundary counterexample.
p uniform on H={x1+2x2+3x3=0 mod7}, |H|=49. Exact arithmetic in Q(u), u=u1,
minpoly u^3-2u^2-u+1=0. Verify Wp = theta^-3 * 1 for all343 x, and compute
TRMI(1/8)/RENYI(3/2) margins in 90-digit Decimal.
"""
from decimal import Decimal, getcontext
from fractions import Fraction as F
import itertools, json, hashlib
from pathlib import Path
getcontext().prec=90
ROOT=Path(__file__).resolve().parents[1]
class UF:
    # a+b*u+c*u^2, u^3=2u^2+u-1
    def __init__(self,a=0,b=0,c=0): self.v=(F(a),F(b),F(c))
    def __add__(self,o):
        if not isinstance(o,UF): o=UF(o)
        return UF(*(self.v[i]+o.v[i] for i in range(3)))
    __radd__=__add__
    def __neg__(self): return UF(*(-x for x in self.v))
    def __sub__(self,o): return self+(-o if isinstance(o,UF) else UF(-o))
    def __rsub__(self,o): return UF(o)-self
    def __mul__(self,o):
        if not isinstance(o,UF): o=UF(o)
        a0,a1,a2=self.v; b0,b1,b2=o.v; c=[F(0)]*5
        for i in range(3):
            for j in range(3): c[i+j]+=(a0,a1,a2)[i]*(b0,b1,b2)[j]
        c[2]+=5*c[4]; c[1]+=c[4]; c[0]+=-2*c[4]
        c[2]+=2*c[3]; c[1]+=c[3]; c[0]+=-c[3]
        return UF(c[0],c[1],c[2])
    def __rmul__(self,o): return self*o
    def __pow__(self,n):
        r=UF(1)
        for _ in range(n): r=r*self
        return r
    def inv(self):
        cols=[]
        for basis in [UF(1),UF(0,1,0),UF(0,0,1)]: cols.append((self*basis).v)
        M=[[cols[j][i] for j in range(3)] for i in range(3)]; rhs=[F(1),F(0),F(0)]
        for col in range(3):
            piv=next(r for r in range(col,3) if M[r][col]!=0)
            M[col],M[piv]=M[piv],M[col]; rhs[col],rhs[piv]=rhs[piv],rhs[col]
            pv=M[col][col]; M[col]=[x/pv for x in M[col]]; rhs[col]/=pv
            for r in range(3):
                if r!=col and M[r][col]!=0:
                    fac=M[r][col]; M[r]=[M[r][j]-fac*M[col][j] for j in range(3)]; rhs[r]-=fac*rhs[col]
        return UF(*rhs)
    def __truediv__(self,o): return self*(o.inv() if isinstance(o,UF) else UF(o).inv())
    def __eq__(self,o): return isinstance(o,UF) and self.v==o.v
    def __hash__(self): return hash(self.v)
def main():
    u=UF(0,1,0); theta=UF(7)/(UF(1)+UF(2)*u); m=(theta**3).inv()
    H=[x for x in itertools.product(range(7),repeat=3) if (x[0]+2*x[1]+3*x[2])%7==0]
    vals=set(); bad=0
    for x in itertools.product(range(7),repeat=3):
        acc=UF(0)
        for y in H:
            a=0; ok=True
            for i in range(3):
                d=(x[i]-y[i])%7
                if d in (1,6): a+=1
                elif d!=0: ok=False; break
            if ok: acc=acc+u**a
        wp=acc/F(len(H)); vals.add(wp.v)
        if wp!=m: bad+=1
    ud=Decimal('0.554958132087371191422194871006410481067288862470910089376026')
    thd=Decimal(7)/(Decimal(1)+Decimal(2)*ud); md=thd**-3; sq=ud.sqrt()
    Eqa=Decimal(0); Z=Decimal(0)
    for x in H:
        for y in H:
            a=0; ok=True
            for i in range(3):
                d=(x[i]-y[i])%7
                if d in (1,6): a+=1
                elif d!=0: ok=False; break
            if ok:
                E=ud**a; Eqa+=E*a; Z+=E*sq**a
    Eqa=Eqa/(Decimal(49*49)*md); Z=Z/Decimal(49*49)
    Hent=Decimal(49).ln(); n=Decimal(3)
    Delta=(Hent+md.ln())/n; Iq=Eqa*ud.ln()-md.ln(); D32=Decimal(2)*(Z.ln()-Decimal(3)/2*md.ln())
    out={
      "script":"scripts/audit_boundary_trmi_counterexample.py","phase":6,
      "n":3,"s":"u1=1/(2cos(pi/7))","u_decimal":str(ud),"u_minpoly":"u^3-2u^2-u+1=0",
      "H":"{x in Z7^3: x1+2x2+3x3=0 mod7}","H_size":len(H),
      "p":"uniform 1/49 on H, 0 outside",
      "exact_Wp_equals_theta_minus3_1_in_Q_u":bool(bad==0 and len(vals)==1),
      "distinct_Wp_values":len(vals),"bad_x":bad,
      "theta_float":float(thd),"m_theta_minus3":str(md)[:80],
      "PSD_global_minimizer_logic":"W_{u1}=I+u1 A(C7) PSD (min eigenvalue 0), W=W_{u1}^{otimes3} PSD; p^T Wp=m and Wp=m*1 => q^TWq-m=(q-p)^TW(q-p)>=0 for all q in simplex, so p is global minimizer",
      "H_entropy_ln49":str(Hent),
      "Delta":str(Delta),"Lambda":str(Eqa/n),"E_q_a":str(Eqa),"I_q":str(Iq),
      "nDelta_over_Iq":str(n*Delta/Iq),"TRMI_1over8_holds":bool(n*Delta/Iq>=Decimal(1)/8),
      "8nDelta":"%s"%(8*n*Delta),"TRMI_margin_8nDelta_minus_Iq":str(8*n*Delta-Iq),
      "D32":str(D32),"8nDelta_over_D32":str(8*n*Delta/D32),"RENYI_3over2_holds":bool(8*n*Delta>=D32),
      "Delta_ge_ln_theta_over8":bool(Delta>=thd.ln()/8),"Delta_minus_ln_theta_over8":str(Delta-thd.ln()/8),
      "H_ge_9over8_3ln_theta":bool(Hent>=(Decimal(9)/8)*n*thd.ln()),
      "verdict":"Boundary s=u1,n=3 uniform-H p is an exact global minimizer (Wp=theta^-3*1 in Q(u)); TRMI(1/8) FAILS (ratio 0.09341109<0.125), RENYI(3/2) FAILS (ratio 0.718453<1). Therefore TRMI(1/8) over the closed window [u1,3/5] is FALSE; no all-n TRMI proof possible without changing domain/quantifier (e.g. s>u1 or excluding boundary face). No Theta(C7) bound from this counterexample."
    }
    # add receipt hash
    rp=ROOT.parents[1]/'pod_v_verify'/'c7-v-w2'/'outputs'/'71_face_counterexample_exact.txt'
    if rp.is_file():
        out["w2_receipt"]=str(rp); out["w2_receipt_sha256"]=hashlib.sha256(rp.read_bytes()).hexdigest()
    (ROOT/'outputs'/'boundary_trmi_counterexample_audit.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__': main()
