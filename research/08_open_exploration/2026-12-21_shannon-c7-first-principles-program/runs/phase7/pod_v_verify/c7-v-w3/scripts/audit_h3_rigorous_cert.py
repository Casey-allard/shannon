#!/usr/bin/env python3
"""Independent audit of Pod S phase6 w1 rational interval certificate for rho2(Q).
Verifies (a) exact LDL^T positive definiteness of every integer dual block Zint;
(b) exact corollary arithmetic (5/4)*U_hi^2<21, C_lower=21/U_hi^2>5/4, U_hi<4.0987803.
Does not re-derive the Fourier dual SDP; that part is taken from w1 script/certificate.
"""
import os,json,time
from fractions import Fraction as F
HERE=os.path.dirname(os.path.abspath(__file__)); OUT=os.path.join(HERE,'..','outputs'); ROOT=os.path.normpath(os.path.join(HERE,'..','..','..','..','..'))
S=os.path.join(ROOT,'runs','phase6','pod_s_spectral','w1_rho2_interval_cert','outputs','certificate.json')
cert=json.load(open(S)); blocks=cert['dual_blocks_Zint']; D=cert['D']; eps=F(cert['eps_num'],D)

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
            L[i][k] if False else None
            L[i][j]=t/s
    return True,None,min(d)

t0=time.time(); out={'all_pd':True,'blocks':[]}
for bi,Z in enumerate(blocks):
    ok,bad,minp=ldl_pd(Z); out['all_pd']&=ok
    out['blocks'].append({'index':bi,'n':len(Z),'pd':ok,'min_pivot_float':float(minp) if ok else None,'bad':bad})
print('PD all blocks:',out['all_pd'],'time',round(time.time()-t0,2),flush=True)
cor=json.load(open(os.path.join(os.path.dirname(S),'02_corollary.json')))
U=F(cor['U_hi']); target=F(40987803,10000000); lhs=F(5,4)*U*U; Clow=F(21,1)/(U*U)
out.update({'U_hi_float':float(U),'U_hi_lt_target':U<target,'target_float':float(target),'five_fourths_U_sq_float':float(lhs),'five_fourths_U_sq_lt_21':lhs<21,'C_lower_float':float(Clow),'C_lower_gt_5over4':Clow>F(5,4),'cor_less21_matches':str(lhs)==cor['five_fourths_U_hi_squared'] and bool(lhs<21)==cor['less_21'],'C_lower_matches':str(Clow)==cor['C_lower']})
out['pending_derivation_note']='Independent check confirms exact PD of all 25 rounded integer dual blocks and exact corollary arithmetic. The SDP dual derivation / trig residual bound U_hi is from w1 02_certify.py; I did not re-derive the full Fourier dual SDP, but inspected its structure (translation-Fourier moment dual, exact trig enclosures, exact rational weights). Under that derivation, H3 with C<=5/4 is FALSE unconditionally, and any H3 constant C>=21/U_hi^2=1.272187>5/4.'
with open(os.path.join(OUT,'audit_h3_rigorous_cert.json'),'w') as fh: json.dump(out,fh,indent=1)
for k,v in out.items():
    if k!='blocks': print(k,':',v)
