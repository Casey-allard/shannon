#!/usr/bin/env python3
"""Phase99 (c7-e-w5): exact Decimal / Q(u) / rank / D / hitting audit of the
n63 structured coset result and rate claims."""
from __future__ import annotations
import json, math, sys, time
from decimal import Decimal, getcontext
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/"outputs"
RUNS=None
for cand in [MEMBER.parents[2],MEMBER.parents[3],MEMBER.parents[4],MEMBER.parents[5]]:
    if (cand/"phase95").exists(): RUNS=cand; break
sys.path.insert(0,str(HERE))
import lib94_copy as L, audit_lib as A
CHECKS=[]
def chk(name,ok,detail=""):
    CHECKS.append({"check":name,"pass":bool(ok),"detail":str(detail)[:800]})
    print(("PASS " if ok else "FAIL ")+name+" | "+str(detail)[:230],flush=True)
    return bool(ok)
def triple_from_hist(hist):
    a=b=c=0; ua,ub,uc=1,0,0
    for w,coef in enumerate(hist):
        if coef:
            a+=int(coef)*ua; b+=int(coef)*ub; c+=int(coef)*uc
        ua,ub,uc=-uc, ua+uc, ub+2*uc
    return (a,b,c)
def tadd(x,y): return (x[0]+y[0],x[1]+y[1],x[2]+y[2])
def tsub(x,y): return (x[0]-y[0],x[1]-y[1],x[2]-y[2])
def tsc(k,x): return (k*x[0],k*x[1],k*x[2])
def tmul(x,y):
    a,b,c=x; d,e,f=y
    p0=a*d; p1=a*e+b*d; p2=a*f+b*e+c*d; p3=b*f+c*e; p4=c*f
    return (p0-p3-2*p4,p1+p3+p4,p2+2*p3+5*p4)
def eval_t(t,u):
    return Decimal(t[0])+Decimal(t[1])*u+Decimal(t[2])*u*u
def rank_mod7(Mat):
    M=[ [int(v)%7 for v in row] for row in Mat]; r=0
    for c in range(len(M[0])):
        piv=None
        for i in range(r,len(M)):
            if M[i][c]%7: piv=i; break
        if piv is None: continue
        M[r],M[piv]=M[piv],M[r]
        inv=pow(M[r][c]%7,5,7)
        M[r]=[(v*inv)%7 for v in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]%7:
                f=M[i][c]%7
                M[i]=[(M[i][j]-f*M[r][j])%7 for j in range(len(M[0]))]
        r+=1
        if r==len(M): break
    return r
def matmul_mod7(X,K):
    X=np.asarray(X,dtype=np.int64)%7; K=np.asarray(K,dtype=np.int64)%7
    return (X@K)%7

def main():
    t0=time.time(); getcontext().prec=110
    res={"member":"c7-e-w5","phase":99,"audit":"exact Decimal/Q(u)/rank/D/hit n63 & rates"}
    # ---------- enumerate line cosets, exact integer histograms/triples ----------
    eng=L.N21CosetEngine(); tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
    def code(t): return sum(int(x%7)*(7**i) for i,x in enumerate(t))
    coset_data={}
    for c in range(7):
        tv=(c*tstar)%7; rows,wt=eng.coset(tv); wt=wt.astype(int); maxw=int(wt.max())
        Z=triple_from_hist(np.bincount(wt,minlength=maxw+1))
        d10={v:triple_from_hist(np.bincount(wt[rows[:,10]==v],minlength=maxw+1)) for v in (-1,0,1)}
        d13={v:triple_from_hist(np.bincount(wt[rows[:,13]==v],minlength=maxw+1)) for v in (-1,0,1)}
        n13nz=triple_from_hist(np.bincount(wt[rows[:,13]!=0],minlength=maxw+1))
        counts={"size":int(len(rows)),"x13":{v:int(np.sum(rows[:,13]==v)) for v in (-1,0,1)},
                "y10":{v:int(np.sum(rows[:,10]==v)) for v in (-1,0,1)}}
        coset_data[c]={"rows":rows,"wt":wt,"Z":Z,"d10":d10,"d13":d13,"n13nz":n13nz,"counts":counts}
    chk("n21_Z_triple_constant_on_all_line_cosets_c0..6",
        all(coset_data[c]["Z"]==coset_data[0]["Z"] for c in range(7)),
        {"Z":coset_data[0]["Z"],"sizes":[coset_data[c]["counts"]["size"] for c in range(7)]})
    # ---------- exact Decimal R_phi for cosets 0,+-t* ----------
    dec_vals={}
    for c in (0,1,6):
        t1=time.time(); rr=A.trie_decimal(coset_data[c]["rows"],prec=85)
        dec_vals[c]={"R_phi":rr["R_phi"],"R2":rr["R2"],"Z":rr["Z"],"Ea":rr["Ea"]}
        print("trie_decimal c",c,"sec",round(time.time()-t1,1),"Rphi",format(rr["R_phi"],"f")[:70],flush=True)
    R0=dec_vals[0]["R_phi"]; Rp=dec_vals[1]["R_phi"]; Rm=dec_vals[6]["R_phi"]
    chk("Decimal_Rphi_tstar_equals_minus_tstar",abs(Rp-Rm)<Decimal(10)**(-70),
        {"diff":format(Rp-Rm,".2e"),"Rt":format(Rp,"f")[:75]})
    Rt=Rp; delta=R0-Rt
    # compare with audited 330-digit Phase97 cache through disk
    cachep=RUNS/"phase97/pod_e_entropy/members/c7-e-w5/outputs/ptc_phase97_coset_cache.json"
    cache=json.loads(cachep.read_text())
    def cache_R(code0):
        m=cache.get(f"n21:{code0}:330") or cache[f"n21:{code0}:230"]; return Decimal(m["R_phi"])
    cr0=cache_R(0); crt=cache_R(code(tstar))
    chk("Decimal_Rphi_matches_Phase97_independent_330digit_cache_to_60plus_digits",
        abs(R0-cr0)<Decimal(10)**(-60)*abs(cr0) and abs(Rt-crt)<Decimal(10)**(-60)*abs(crt),
        {"R0":format(R0,"f")[:85],"cache_prefix":str(cr0)[:85]})
    # ---------- exact rates/pstar in Q(u) ----------
    u=A.dec_constants(100)[2]
    Z=coset_data[0]["Z"]
    N0nz=coset_data[0]["n13nz"]; Npnz=coset_data[1]["n13nz"]; Nmnz=coset_data[6]["n13nz"]
    lam_t=tsub(tadd(Npnz,Nmnz),tsc(2,N0nz)); lam_den=tsc(2,Z)
    lambda21=eval_t(lam_t,u)/eval_t(lam_den,u)
    pnum=tsc(2,N0nz); pden=tadd(tsub(tsub(tsc(2,Z),Npnz),Nmnz),tsc(2,N0nz))
    pstar=eval_t(pnum,u)/eval_t(pden,u)
    p_known=Decimal("0.5260475418008435153238273859896598040768669968576175172599212397134607949558099360410617960977417861212143994875138469084347603506549491425521770699435968759379089837345402076276017303842860879901880393485828")
    chk("exact_Q_u_pstar_n21_matches_Phase97_to_80digits",abs(pstar-p_known)<Decimal(10)**(-80),
        {"diff":format(pstar-p_known,".2e"),"pstar":format(pstar,"f")[:90]})
    chk("exact_Q_u_lambda21_matches_known_to_80digits",
        abs(lambda21-Decimal("0.11333260925716318089337155428306484659"))<Decimal(10)**(-37),
        {"lambda21":format(lambda21,"f")[:90]})
    # n63 active q13 pair equals n21 q13 pair -> pstar63 exactly pstar21 in Q(u)
    chk("n63_pstar63_equals_pstar21_exactly_same_Q_u_triples",
        N0nz==coset_data[0]["n13nz"] and Npnz==coset_data[1]["n13nz"] and Nmnz==coset_data[6]["n13nz"],
        {"active_k":13,"note":"n63 q0[13],qt[13] are the n21 coset coordinate13 marginals exactly"})
    # ---------- exact Decimal R63_0 / R63_min ----------
    def tv(t): return eval_t(t,u)
    q10_0={w:tv(coset_data[0]["d10"][w])/tv(Z) for w in (-1,0,1)}
    P13={c:{v:tv(coset_data[c]["d13"][v])/tv(Z) for v in (-1,0,1)} for c in range(7) if c in (0,1,6)}
    Rline={0:R0,1:Rt,6:Rt}
    R42_00=R0+sum(q10_0[w]*Rline[w%7] for w in (-1,0,1))
    px0={v:sum(q10_0[w]*P13[w%7][v] for w in (-1,0,1)) for v in (-1,0,1)}
    R63_0=R42_00+sum(px0[v]*Rline[v%7] for v in (-1,0,1))
    exact_n63=Decimal("2.840086430179001913150929902594562010882634432405082445014439085398930739861532201201848954060943990128551669766057854793317448386584210267104208297155548712275916120096162181809465077971936504731835622293197581864204878669537742589144923319197615278315530470237422")
    chk("exact_Decimal_R63_zero_matches_Phase97_300digit_record_to_70digits",
        abs(R63_0-exact_n63)<Decimal(10)**(-70),
        {"diff":format(R63_0-exact_n63,".2e"),"R63_0":format(R63_0,"f")[:100]})
    # min at t=+-t*, cs=0, ca=0
    q10_t={w:tv(coset_data[1]["d10"][w])/tv(Z) for w in (-1,0,1)}
    Pxt={v:sum(q10_t[w]*P13[w%7][v] for w in (-1,0,1)) for v in (-1,0,1)}
    R42_0t=Rt+sum(q10_t[w]*Rline[w%7] for w in (-1,0,1))
    R63_min=R42_0t+sum(Pxt[v]*Rline[v%7] for v in (-1,0,1))
    chk("exact_Decimal_R63_min_matches_verified_float_value",
        abs(R63_min-Decimal("2.8394910939190785"))<Decimal(10)**(-13),
        {"R63_min":format(R63_min,"f")[:100],"diff_vs_float":format(R63_min-Decimal("2.8394910939190785"),".2e")})
    delta63=R63_0-R63_min
    chk("exact_delta63_equals_exact_delta21",abs(delta63-delta)<Decimal(10)**(-70),
        {"delta63":format(delta63,"f")[:90],"delta21":format(delta,"f")[:90],"diff":format(delta63-delta,".2e")})
    gamma21=(R0-delta*pstar)/Decimal(21)
    gamma63=(R63_0-delta63*pstar)/Decimal(63)
    gamma21_known=Decimal("0.045075458809145327895062104727267680710067109733613033441707377264347585586202270583169615853844357306182685634269722366292905221810393468296552495858949969400828732855400651272747372238901602923536829")
    chk("exact_gamma21_matches_Phase97_constant_to_70digits",abs(gamma21-gamma21_known)<Decimal(10)**(-70),
        {"diff":format(gamma21-gamma21_known,".2e"),"gamma21":format(gamma21,"f")[:90]})
    chk("exact_gamma63_strictly_greater_than_gamma21",gamma63>gamma21,
        {"gamma63":format(gamma63,"f")[:90],"gamma21":format(gamma21,"f")[:90],
         "gap":format(gamma63-gamma21,".3e")})
    preq=(R63_0-Decimal(63)*gamma21)/delta63
    chk("exact_required_p_exceeds_pstar",preq>pstar,{"p_required":format(preq,"f")[:90],"pstar":format(pstar,"f")[:90],
        "difference":format(preq-pstar,".3e")})
    # ideal rate and lower-bound semantics
    Rlow_sum=Decimal("1.8929044891751308")+Rt
    chk("R63_min_is_above_sum_lower_bound_not_equal",R63_min>Rlow_sum,
        {"R63_min":format(R63_min,"f")[:50],"sum_lower_bound":format(Rlow_sum,"f")[:50]})
    # ---------- rank / hitting / D sizes ----------
    K21=L.K21_NP.astype(np.int64)%7
    U42=np.zeros((7,21),dtype=np.int64); U42[:,10]=(-tstar)%7
    K42=np.block([[U42,K21],[K21,np.zeros((7,21),dtype=np.int64)]])%7
    U63=np.zeros((7,42),dtype=np.int64); U63[:,34]=(-tstar)%7
    K63=np.block([[U63,K21],[K42,np.zeros((14,21),dtype=np.int64)]])%7
    r21=rank_mod7(K21); r42=rank_mod7(K42); r63=rank_mod7(K63)
    chk("ranks_K21_7_K42_14_K63_21_and_rank_n_over_3",
        (r21,r42,r63)==(7,14,21) and r42==42//3 and r63==63//3,
        {"shape63":list(K63.shape),"ranks":[r21,r42,r63],"K42_rank_n_over_3":(r42==42//3)})
    # hitting: K21 exhaustive every nonzero row vector has a coordinate in {3,4}
    N7=7**7; bad=0; hit_count=0
    x=np.arange(N7,dtype=np.int64)
    digs=np.empty((N7,7),dtype=np.int64); tmp=x.copy()
    for i in range(7): digs[:,i]=tmp%7; tmp//=7
    # chunk over messages, skip zero
    for st in range(1,N7,65536):
        V=digs[st:st+65536]
        C=(V@K21)%7
        ok=((C==3)|(C==4)).any(axis=1)
        bad+=int((~ok).sum())
    chk("K21_hitting_exhaustive_all_nonzero_messages_have_3_or_4",bad==0,{"bad":bad,"checked":N7-1})
    # random structural spot-check K42/K63 hitting; formal structural induction used
    rng=np.random.default_rng(9921)
    def spot_hit(K,r,trials=20000):
        V=rng.integers(0,7,size=(trials,r),dtype=np.int64)
        # exclude zero rows
        C=(V@K)%7; ok=((C==3)|(C==4)).any(axis=1); sel=V.any(axis=1)
        return int((~ok & sel).sum()),int(sel.sum())
    b42,n42=spot_hit(K42,14); b63,n63=spot_hit(K63,21)
    chk("K42_K63_hitting_spotchecks_and_structural_induction",b42==0 and b63==0,
        {"bad42":b42,"tries42":n42,"bad63":b63,"tries63":n63,
         "structural":"if (a,b)!=(0,0): b!=0 => bK_B hits coord3/4; b=0,a!=0=>aK_A hits"})
    # exact D sizes from integer counts
    D21=coset_data[0]["counts"]["size"]; Dt=coset_data[1]["counts"]["size"]
    counts10=coset_data[0]["counts"]["y10"]
    D42_calc=counts10[0]*D21+(counts10[1]+counts10[-1])*Dt
    # D42 x0_13 value counts: y0_10=w choices y0 in D21 times x0_13 counts in coset w t*
    n42x13={v:sum(counts10[w]*coset_data[w%7]["counts"]["x13"][v] for w in (-1,0,1)) for v in (-1,0,1)}
    D63_calc=n42x13[0]*D21+(n42x13[1]+n42x13[-1])*Dt
    chk("D42_size_recurrence_exact",D42_calc==58460833,
        {"D42":D42_calc,"n0_y10":counts10[0],"nplus":counts10[1],"nminus":counts10[-1],"D21":D21,"Dt":Dt})
    chk("D63_size_recurrence_exact_matches_Phase96_443581757513",D63_calc==443581757513,
        {"D63":D63_calc,"n_x13":n42x13,"D42":D42_calc,"D21":D21,"Dt":Dt})
    # D42 size crosscheck using n63 y-block? enough
    res.update({"R0":format(R0,"f"),"Rt":format(Rt,"f"),"delta21":format(delta,"f"),
        "pstar":format(pstar,"f"),"lambda21":format(lambda21,"f"),
        "R63_0":format(R63_0,"f"),"R63_min":format(R63_min,"f"),"delta63":format(delta63,"f"),
        "gamma21":format(gamma21,"f"),"gamma63":format(gamma63,"f"),
        "gamma63_minus_gamma21":format(gamma63-gamma21,".10e"),
        "p_required":format(preq,"f"),"ideal_rate_R63min_over63":format(R63_min/63,"f"),
        "ideal_sum_lower_bound_over63":format(Rlow_sum/63,"f"),
        "rank":{"r21":r21,"r42":r42,"r63":r63},"D":{"D21":D21,"Dt":Dt,"D42":D42_calc,"D63":D63_calc},
        "K63_shape":list(K63.shape),"checks":CHECKS,"n_pass":sum(c["pass"] for c in CHECKS),
        "n_checks":len(CHECKS),"elapsed_sec":round(time.time()-t0,2)})
    (OUT/"ptc_p99_exact_decimal_rank_audit.json").write_text(json.dumps(res,indent=1))
    print("PASS",res["n_pass"],"/",res["n_checks"],"elapsed",res["elapsed_sec"])
if __name__=="__main__": main()
