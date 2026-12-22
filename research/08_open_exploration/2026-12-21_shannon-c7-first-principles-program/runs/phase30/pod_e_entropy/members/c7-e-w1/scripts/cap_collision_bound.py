#!/usr/bin/env python3
"""Distributional lower bound on H(p) from atom cap p_x<=m and collision sum p^2=m qx.
Enumerates extreme distributions: k atoms at cap m, l atoms at r, one atom at t
(and zero elsewhere), satisfying sum=1 and sum p^2 = m qx. Compares with the
entropy required by TRMI: H_req = (1/8) Iq - ln m.  If minH > H_req, TRMI would
follow from these two distributional constraints alone (a universal bound beyond
Delta >= log(1/qx)/n)."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT

def min_entropy_cap_collision(m, C, maxk=80, maxl=120):
    best = float('inf'); info = None
    def ent(dist):
        h=0.0
        for v,c in dist:
            if c>0 and v>0: h += -c*v*math.log(v)
        return h
    # k full atoms at m only
    for k in range(0, maxk+1):
        rem = 1.0 - k*m
        if rem < -1e-12: break
        rem = max(0.0, rem)
        if abs(rem) < 1e-12:
            if abs(C-k*m*m) < 1e-10:
                h = -k*m*math.log(m) if m>0 else 0.0
                if h<best: best=h; info=('all_cap',k,0,0.0,0.0)
            continue
        # l=0: one atom rem
        if abs(C - k*m*m - rem*rem) < 1e-10 and rem <= m+1e-12:
            h = -k*m*math.log(m) - rem*math.log(rem) if k>0 else -rem*math.log(rem)
            if h<best: best=h; info=('k+one',k,0,rem,0.0)
        for l in range(1, maxl+1):
            # (l+l^2) r^2 - 2 l rem r + (k m^2 + rem^2 - C) =0, t=rem-l r
            A = l + l*l
            Bq = -2*l*rem
            Cq = k*m*m + rem*rem - C
            disc = Bq*Bq - 4*A*Cq
            if disc < -1e-12: continue
            disc = max(0.0, disc)
            sq = math.sqrt(disc)
            for sgn in (-1.0, 1.0):
                r = (-Bq + sgn*sq)/(2*A)
                t = rem - l*r
                if r < -1e-10 or t < -1e-10 or r > m+1e-9 or t > m+1e-9: continue
                r=max(0.0,r); t=max(0.0,t)
                # verify constraints
                s1=k*m+l*r+t; s2=k*m*m+l*r*r+t*t
                if abs(s1-1)>1e-7 or abs(s2-C)>1e-7: continue
                h = ent([(m,k),(r,l),(t,1)])
                if h < best - 1e-12:
                    best=h; info=('k+l+t',k,l,r,t)
    return best, info

def evaluate(name,p,s,n,m=None):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n)
    if m is None: m=float(p@W@p)
    H=float(-(p[p>0]*np.log(p[p>0])).sum()); C=float((p*p).sum()); qx=C/m
    f=features(p,s,n); Iq=f['Iq']; Hreq=0.125*Iq-math.log(m)
    minH,info=min_entropy_cap_collision(m,C)
    return dict(name=name,n=n,s=s,m=m,H=H,qx=qx,C=C,Iq=Iq,H_req=Hreq,
                minH_cap_collision=minH,info=info, margin_minH_minus_Hreq=minH-Hreq,
                minH_le_H=bool(minH <= H+1e-8), sufficient=bool(minH >= Hreq-1e-9))

if __name__=='__main__':
    out=[]
    s=.6; den=5-s-s*s; p1=np.zeros(7); p1[0]=1/den; p1[1]=(1-s)/den; p1[2]=(1-s)/den; p1[3]=1/den; p1[5]=(1+s-s*s)/den
    out.append(evaluate('n1_global',p1,.6,1))
    J2=json.loads((OUT/'n2_minimizers.json').read_text()); o2=[o for o in J2 if abs(o['s']-.6)<1e-9][0]
    out.append(evaluate('n2_candidate',o2['p'],.6,2))
    J3=json.loads((OUT/'n3_minimizers.json').read_text()); pstar=np.array([o for o in J3['grid'] if abs(o['s']-.6)<1e-9][0]['p'])
    out.append(evaluate('n3_pstar',pstar,.6,3))
    # S62,S65
    S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
    S65 = [10, 20, 22, 23, 29, 30, 34, 39, 43, 45, 48, 54, 57, 59, 61, 64, 73, 74, 79, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 152, 162, 171, 172, 176, 178, 193, 194, 196, 205, 207, 214, 216, 227, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 281, 283, 290, 292, 300, 301, 302, 304, 306, 319, 337]
    W=tensor_W(.6,3)
    for nm,S in [('S62_local_KKT',S62),('S65_local_KKT',S65)]:
        k=len(S); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W[np.ix_(S,S)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
        sol=np.linalg.solve(M,b); p=np.zeros(343); p[S]=sol[:k]
        out.append(evaluate(nm,p,.6,3))
    # n=2 crystal s=.7
    cy=json.loads((OUT/'crystal_global_trmi.json').read_text()); rec=cy['points'][0]
    from entropy_lib import kkt_solve_support
    from fractions import Fraction as F
    pex,mex=kkt_solve_support(2,F(rec['s']),cy['support']); p=np.zeros(49)
    for i,v in pex.items(): p[i]=float(v)
    out.append(evaluate('n2_crystal_s=7/10',p,.7,2,m=float(mex)))
    (OUT/'cap_collision_bound.json').write_text(json.dumps(out,indent=1)+'\n')
    for r in out:
        print('%-20s m=%.6f qx=%.5f H=%.6f Hreq=%.6f minH(cap,qx)=%.6f margin=%.6f suff=%s info=%s' % (
            r['name'],r['m'],r['qx'],r['H'],r['H_req'],r['minH_cap_collision'],r['margin_minH_minus_Hreq'],r['sufficient'],r['info']))
    print('wrote',OUT/'cap_collision_bound.json')
