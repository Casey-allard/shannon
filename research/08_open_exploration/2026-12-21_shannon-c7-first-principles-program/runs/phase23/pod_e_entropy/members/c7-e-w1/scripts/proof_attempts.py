#!/usr/bin/env python3
"""Phase-1 proof-attempt diagnostics (positive and negative steps)."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from entropy_lib import tensor_W, features, OUT, W1_float, pstar_numpy, adj_count_matrix, states

def h2(x):
    x=np.asarray(x,float); x=np.clip(x,1e-300,1-1e-15)
    return -x*np.log(x)-(1-x)*np.log(1-x)

out={}
J2=json.loads((OUT/'n2_minimizers.json').read_text()); o2=[o for o in J2 if abs(o['s']-.6)<1e-9][0]
p2=np.array(o2['p']); W2=tensor_W(.6,2); m2=float(o2['m'])
# n=2 product of n=1 minimizers
s=.6; den=5-s-s*s; p1=np.zeros(7); p1[0]=1/den; p1[1]=(1-s)/den; p1[2]=(1-s)/den; p1[3]=1/den; p1[5]=(1+s-s*s)/den
prod11=np.kron(p1,p1); m11=float(prod11@W2@prod11)
out['product_n2']=dict(m2=m2, m_p1xp1=m11, equal=abs(m2-m11)<1e-12, gap=m11-m2)
# n=3 product comparisons
J3=json.loads((OUT/'n3_minimizers.json').read_text()); pstar=np.array([o for o in J3['grid'] if abs(o['s']-.6)<1e-9][0]['p'])
pstar_best=J3['grid'][2]['m']
out['product_n3']=dict(m3_pstar=pstar_best, m1_times_m2=float((31/101)*(143104/1534511)))
# symmetry averaging at n=2, s=3/5
def perms_n2():
    out=[]
    for swap in (0,1):
        for s0 in (1,-1):
            for s1 in (1,-1):
                for t0 in range(7):
                    for t1 in range(7):
                        perm=[]
                        for i in range(7):
                            for j in range(7):
                                x=(i,j)
                                if swap: x=(x[1],x[0])
                                perm.append(7*((s0*x[0]+t0)%7)+((s1*x[1]+t1)%7))
                        out.append(tuple(perm))
    assert len(set(out))==392
    return out
perms=perms_n2()
ps=np.zeros(49)
for perm in perms:
    ps[np.array(perm)] += p2/len(perms)
m_sym=float(ps@W2@ps)
out['symmetry_averaging_n2']=dict(m_min=p2@W2@p2, m_symmetrized=m_sym, ratio=m_sym/(p2@W2@p2),
                                   averaging_decreases_energy=bool(m_sym < p2@W2@p2-1e-12),
                                   note='W_2 indefinite for s>u1, so group averaging is not a valid reduction')
# stronger entropy-vs-energy bound H >= (9/8)(-ln m): values and S62 counterexample
s62=json.loads((OUT/'s62_s65_trmi_check.json').read_text())
# recover p for S62 to compute strong bound? use fields
out['stronger_bound']=dict(statement='H(p) >= (9/8)(-ln m_n(s)) implies TRMI(1/8) since I_q <= -ln m',
                           window_global_min_ratio=json.loads((OUT/'sharp_constants.json').read_text())['window_min_Delta_over_ell'],
                           S62_H_over_minus_lnm=s62['S62']['H_over_minus_lnm'],
                           S62_fails=not s62['S62']['stronger_H_ge_9_8_neg_lnm'])
# conditional entropy lower bounds
def bound_stats(p,s,n):
    p=np.asarray(p,float); p=p/p.sum(); W=tensor_W(s,n); m=float(p@W@p); H=float(-(p[p>0]*np.log(p[p>0])).sum())
    a=p/m
    B1=float((p*h2(a)).sum())
    # water filling with off-diagonal caps K_xy <= s * p_y / m on admissible neighbors
    # compute neighbor lists via nonzero W row
    total=0.0
    for i in np.where(p>0)[0]:
        ai=p[i]/m; ent=-ai*math.log(ai) if ai>0 else 0.0
        rem=1.0-ai
        yy=np.where((p>0)&(np.arange(len(p))!=i)&(W[i]>0))[0]
        ub=np.sort(s*p[yy]/m)[::-1]
        left=rem
        for u in ub:
            if left<=0: break
            take=min(float(u),left); ent-=take*math.log(take); left-=take
        total += p[i]*ent
    return dict(m=m,H=H,B_h2=B1,B_waterfill=float(total),B_required=-7*H-8*math.log(m),
                h2_route_sufficient=bool(B1>=(-7*H-8*math.log(m))),
                waterfill_route_sufficient=bool(total>=(-7*H-8*math.log(m))))
out['conditional_entropy_lower_bounds']={}
for name,p,n in [('n1_3over5',p1,1),('n2_3over5',p2,2),('pstar_3over5',pstar,3)]:
    out['conditional_entropy_lower_bounds'][name]=bound_stats(p,.6,n)
# S62: reconstruct p via solve
S62 = [3, 18, 20, 29, 30, 34, 38, 39, 43, 48, 54, 57, 59, 64, 67, 73, 74, 98, 108, 117, 118, 127, 131, 132, 137, 139, 140, 142, 143, 152, 162, 171, 176, 178, 193, 194, 196, 205, 207, 214, 216, 218, 229, 231, 240, 258, 266, 268, 275, 276, 278, 280, 290, 292, 295, 300, 302, 305, 307, 310, 319, 337]
W3=tensor_W(.6,3); k=len(S62); M=np.zeros((k+1,k+1)); b=np.zeros(k+1); M[:k,:k]=W3[np.ix_(S62,S62)]; M[:k,k]=-1; M[k,:k]=1; b[k]=1
sol=np.linalg.solve(M,b); p62=np.zeros(343); p62[S62]=sol[:k]
out['conditional_entropy_lower_bounds']['S62_local_KKT']=bound_stats(p62,.6,3)
# entropy-slope slack at pstar
f=features(pstar,.6,3); Lam=f['Lambda']; Fs=h2(np.array(Lam))+Lam*math.log(1.2)
out['entropy_slope']=dict(Delta=f['Delta'], Lambda=Lam, F_s=float(Fs), slack=float(Fs-f['Delta']),
                          note='gives an UPPER bound Delta<=F_s(Lambda), opposite direction to TRMI')
(OUT/'proof_attempts.json').write_text(json.dumps(out,indent=1)+'\n')
print(json.dumps(out,indent=1))
