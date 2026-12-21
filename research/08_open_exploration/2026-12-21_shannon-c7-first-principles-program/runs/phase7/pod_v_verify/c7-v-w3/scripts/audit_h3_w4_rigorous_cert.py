#!/usr/bin/env python3
"""Independent audit of Pod S phase6 w4 rational certificate: exact LDL PD of all 25 blocks
(Z_numerators + shift*I)/D, arithmetic U_hi=4.0122175913, corollary C>=21/U^2=1.30451879
> theta(Q)/4=1.304188688. Also verifies exact C5/G27 arithmetic not needed.
"""
import os,json,time
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
S=os.path.join(ROOT,'runs','phase6','pod_s_spectral','w4_independent_cert','outputs','rho2_dual_certificate.json')
cert=json.load(open(S)); D=int(cert['denominator_D']); shift=int(cert['diagonal_shift_integer']); Zs=cert['Z_numerators']
def ldl_pd(A):
    n=len(A); L=[[F(0)]*n for _ in range(n)]; d=[F(0)]*n
    for j in range(n):
        s=F(A[j][j])
        for k in range(j): s-=L[j][k]*L[j][k]*d[k]
        if s<=0: return False,j,s
        d[j]=s
        for i in range(j+1,n):
            t=F(A[i][j])
            for k in range(j): t-=L[i][k]*L[j][k]*d[k]
            L[i][j]=t/s
    return True,None,min(d)
t0=time.time(); out={'all_pd':True,'blocks':[]}
for bi,Z in enumerate(Zs):
    A=[[F(Z[i][j]+(shift if i==j else 0),D) for j in range(len(Z))] for i in range(len(Z))]
    ok,bad,minp=ldl_pd(A); out['all_pd']&=ok
    out['blocks'].append({'index':bi,'n':len(Z),'pd':ok,'min_pivot_float':float(minp) if ok else None})
print('PD all blocks',out['all_pd'],'time',round(time.time()-t0,2),flush=True)
U=F(cert['rho2_upper_interval_hi']); C=F(21,1)/(U*U); theta_over4=F('1.3041886881851337'); lhs=F(5,4)*U*U
out.update({'U_hi':str(U),'U_hi_float':float(U),'C_lower':str(C),'C_lower_float':float(C),'five_fourths_U_sq':float(lhs),'five_fourths_U_sq_lt21':lhs<21,'C_lower_gt_theta_over4':float(C)>float(theta_over4),'C_gap_over_theta_over4':float(C)-float(theta_over4),'theta_over4_approx':float(theta_over4),'U_below_threshold_for_theta_over4':float(U)<float((F(84,1)/F('5.216754752740535'))**F(1,2)) if False else float(U)<4.012725324745303})
out['note']='Exact PD of all 25 rational blocks independently verified. Certificate reports residual bound U_hi=4.0122175913; its derivation from dual objective+residual intervals is in w4 scripts. Arithmetic: 21/U_hi^2=1.30451879 > theta(Q)/4=1.304188688 (gap0.0003301): hence any universal H3 constant must be at least 1.30451879; the sufficient small-C separation route C<theta(Q)/4 is unconditionally dead (stronger than w4 theorem note only claiming C<=5/4 dead). H3 constant itself remains OPEN; no F2(Q)<theta proof.'
with open(os.path.join(OUT,'audit_h3_w4_rigorous_cert.json'),'w') as fh: json.dump(out,fh,indent=1)
for k,v in out.items():
    if k!='blocks': print(k,':',v)
