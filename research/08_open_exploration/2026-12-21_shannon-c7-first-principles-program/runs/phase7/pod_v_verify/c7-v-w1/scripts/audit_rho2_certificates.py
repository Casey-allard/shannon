#!/usr/bin/env python3
"""Independent exact audit of Pod S phase6 rational rho2(Q) dual certificates.
1) w1 certificate: exact Fraction LDL^T positivity of all 25 integer blocks,
   trig enclosure validation (polynomial sign/sin-square), exact recomputation
   of objective/residual intervals and U_hi; check U_hi<4.0987803 and
   (5/4)U_hi^2<21 => H3 with C<=5/4 impossible (conditional only on H3 itself).
2) w4 independent certificate: exact LDL^T positivity of its 25 blocks
   (with diagonal shift), and arithmetic check of its stored U_hi bound.
"""
from __future__ import annotations
import hashlib, json
from fractions import Fraction as F
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; PHASE6=ROOT.parents[1]
W1=PHASE6/'pod_s_spectral'/'w1_rho2_interval_cert'/'outputs'/'certificate.json'
W4=PHASE6/'pod_s_spectral'/'w4_independent_cert'/'outputs'/'rho2_dual_certificate.json'
def exact_ldl_pd(A):
    n=len(A); L=[[F(0)]*n for _ in range(n)]; piv=[]
    for i in range(n):
        s=F(A[i][i]) - sum(L[i][k]*L[i][k]*piv[k] for k in range(i))
        if s<=0: return False,piv+[s]
        piv.append(s); L[i][i]=F(1)
        for j in range(i+1,n):
            t=F(A[j][i]) - sum(L[j][k]*L[i][k]*piv[k] for k in range(i))
            L[j][i]=t/s
    return True,piv
def audit_w1():
    d=json.load(open(W1)); Zs=d['dual_blocks_Zint']; out={'source':str(W1),'sha256':hashlib.sha256(W1.read_bytes()).hexdigest()}
    psd=[]; mn=None
    for idx,Z in enumerate(Zs):
        n=len(Z); sym=all(Z[i][j]==Z[j][i] for i in range(n) for j in range(i+1,n))
        ok,piv=exact_ldl_pd(Z)
        psd.append(bool(ok and sym)); val=min(float(x) for x in piv)
        mn=val if mn is None else min(mn,val)
    out['exact_PSD_all_blocks']=all(psd); out['num_blocks']=len(Zs); out['min_ldl_pivot_float']=mn
    # trig enclosures
    tr=d['trig_enclosures']; c={k:(F(tr[f'cos{k}'][0]),F(tr[f'cos{k}'][1])) for k in (1,2,3)}; s={k:(F(tr[f'sin{k}'][0]),F(tr[f'sin{k}'][1])) for k in (1,2,3)}
    def poly(x): return 8*x**3+4*x**2-4*x-1
    tok=True
    for k in (1,2,3):
        lo,hi=c[k]; slo,shi=s[k]
        if not (poly(lo)*poly(hi)<0): tok=False
        if not (slo>=0 and slo*slo<=1-hi*hi and shi*shi>=1-lo*lo): tok=False
    out['trig_enclosures_valid']=tok
    I=[(F(1),F(1))]+[c[k] for k in (1,2,3)]+[s[k] for k in (1,2,3)]
    def lin(coeffs):
        lo=F(0); hi=F(0)
        for a,(l,h) in zip(coeffs,I):
            if a>=0: lo+=a*l; hi+=a*h
            else: lo+=a*h; hi+=a*l
        return lo,hi
    D=d['D']; invD=F(1,D)
    Dlo,Dhi=lin([F(x)*invD for x in d['weights_const_int_scaled_by_D']])
    RI=d['computed']['residual_intervals']; cvec=[F(0)]*len(RI); cvec[int(d['single_vid'])]=F(49); Rsum=F(0); match=True
    for v,wv in enumerate(d['weights_var_int_scaled_by_D']):
        slo,shi=lin([F(x)*invD for x in wv]); rlo=cvec[v]+slo; rhi=cvec[v]+shi
        Rsum+=max(abs(rlo),abs(rhi))
        if rlo!=F(RI[v][0]) or rhi!=F(RI[v][1]): match=False
    Uhi=Dhi+Rsum; target=F('40987803/10000000'); out.update({
        'residual_intervals_match':match,'D_hi':str(Dhi),'Rsum':str(Rsum),'U_hi':str(Uhi),'U_hi_float':float(Uhi),
        'U_hi_lt_target_40987803/10000000':Uhi<target,
        'five_fourths_U_squared':str(F(5,4)*Uhi*Uhi),'five_fourths_U_squared_float':float(F(5,4)*Uhi*Uhi),
        'five_fourths_U2_lt_21':F(5,4)*Uhi*Uhi<21,
        'C_lower_21_over_U2':str(F(21)/(Uhi*Uhi)),'C_lower_float':float(F(21)/(Uhi*Uhi)),
        'C_lower_gt_5_4':F(21)/(Uhi*Uhi)>F(5,4),
    })
    out['w1_certificate_verdict_all_pass']=bool(out['exact_PSD_all_blocks'] and out['trig_enclosures_valid'] and match and Uhi<target and F(5,4)*Uhi*Uhi<21)
    return out
def audit_w4():
    d=json.load(open(W4)); Zs=d['Z_numerators']; D=int(d['denominator_D']); shift=int(d['diagonal_shift_integer']); out={'source':str(W4),'sha256':hashlib.sha256(W4.read_bytes()).hexdigest()}
    psd=[]; mn=None
    for idx,Z in enumerate(Zs):
        n=len(Z); sym=all(Z[i][j]==Z[j][i] for i in range(n) for j in range(i+1,n))
        A=[[Z[i][j]+(shift if i==j else 0) for j in range(n)] for i in range(n)]
        ok,piv=exact_ldl_pd(A); psd.append(bool(ok and sym)); val=min(float(x) for x in piv)
        mn=val if mn is None else min(mn,val)
    out.update({'exact_PSD_all_blocks_shifted':all(psd),'num_blocks':len(Zs),'min_ldl_pivot_float':mn})
    obj_hi=F(d['dual_objective_interval'][1]); res=d['residual_intervals']; Rsum=sum(max(abs(F(a)),abs(F(b))) for a,b in res)
    Uhi=obj_hi+Rsum; out.update({'dual_obj_hi':str(obj_hi),'residual_sum':str(Rsum),'recomputed_U_hi':str(Uhi),'recomputed_U_hi_float':float(Uhi),'stored_U_hi':d['rho2_upper_interval_hi'],'matches_stored':str(Uhi)==d['rho2_upper_interval_hi'],'five_fourths_U2':str(F(5,4)*Uhi*Uhi),'five_fourths_U2_float':float(F(5,4)*Uhi*Uhi),'lt_21':F(5,4)*Uhi*Uhi<21})
    out['w4_arithmetic_verdict']=bool(out['exact_PSD_all_blocks_shifted'] and out['matches_stored'] and out['lt_21'])
    return out
res={'script':'scripts/audit_rho2_certificates.py','w1':audit_w1(),'w4':audit_w4()}
res['verdict']=bool(res['w1']['w1_certificate_verdict_all_pass'] and res['w4']['w4_arithmetic_verdict'])
(ROOT/'outputs'/'rho2_certificate_audit.json').write_text(json.dumps(res,indent=2,sort_keys=True)+'\n')
print(json.dumps(res,indent=2)[:4000])
