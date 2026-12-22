#!/usr/bin/env python3
"""Phase 33 (c7-e-w3): can barG/G3 be distribution-free? Worst-case support-class obstruction and moment checks."""
import json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent; OUT=HERE.parent/"outputs"; CAMPAIGN=HERE.parents[5]
with open(CAMPAIGN/"runs/phase32/pod_e_entropy/members/c7-e-w3/outputs/01_envelope_support.json") as f:
    p32=json.load(f)
L=math.log(3)
def G(mu,v,L= L):
    if v<=0: return 0.0
    d=L-mu
    if d<=1e-15:return 0.0
    return math.log((d*d*math.exp(v/d)+v*math.exp(-d))/(d*d+v))
# use phase32 support details for actual barG
levels=[]
sumG2=0; sumbar=0; sumG3adj_parts=[]
for r,sd in zip(p32["levels"],p32["support_details"]):
    mu=r["Eneg"]; v=r["VarY"]
    g2=G(mu,v,L)
    # raw moments from records
    recs=r["records"]; tot=sum(w for w,s,C,Y in recs)
    m2=sum(w*Y**2 for w,s,C,Y in recs)/tot
    m3=sum(w*Y**3 for w,s,C,Y in recs)/tot
    skew=sum(w*(Y-mu)**3 for w,s,C,Y in recs)/tot
    range_ok=bool(-1e-12<=mu<=L+1e-12 and v>=-1e-12 and v<=mu*(L-mu)+1e-12)
    # Hankel 2x2 PSD
    hankel2=bool(1*(mu*mu+v)-mu*mu >=-1e-12)
    # basic 3-moment range inequalities Y in[0,L]
    m3_bounds=dict(m3_le_L2mu=bool(m3<=L*L*mu+1e-10),m3_le_Lm2=bool(m3<=L*m2+1e-10),m3_ge=bool(m3>=0))
    # adversarial all-s3 barG = G2
    bar_g2=g2
    levels.append(dict(i=r["i"],mu=mu,var=v,m2=m2,m3=m3,skew=skew,g=r["g"],G2=g2,barG_actual=sd["Gcond"],barG_adversarial_all_s3=g2,range_ok=range_ok,hankel2_psd=hankel2,m3_bounds=m3_bounds))
    sumG2+=g2; sumbar+=sd["Gcond"]
RJ=p32["R_J"]; gap=p32["gap"]; R2=p32["R2"]
G3adj_total=.006262482274  # from phase32 synthesis
c3=.000695831364
out=dict(n=9,RJ=RJ,R2=R2,gap=gap,sumG2=sumG2,sum_barG_actual=sumbar,
         worst_case_barG_all_s3_sum=sumG2,
         RJ_plus_sumG2=RJ+sumG2,RJ_plus_sumbar=RJ+sumbar,
         G3adj_R2_lower=G3adj_total,c3=c3,G3adj_gap_to_actual_R2=R2-G3adj_total,capture_fraction=G3adj_total/R2,
         levels=levels,
         theory=dict(distribution_free_barG="barG_i=mu_i+ln sum_s a_s exp(G(mu_s,v_s;ln s)-mu_s). If all prefixes have support size3 (a3=1), barG_i=G(mu_i,v_i;ln3)=G2_i exactly. Any Y in[0,ln3] is realizable by a 3-symbol q: q=(1-2t,t,t), t in(0,1/3), has C=1-4t+6t^2 spanning (1/3,1); Y=0 endpoint approximated/support1. Hence for the n9 per-level moments an adversarial admissible distribution with all s=3 hides all variation inside the s=3 class and makes barG=G2. Worst-case distribution-free barG cannot exceed G2=.019878462866 sum; RJ+G2=-.000944107<0. Actual crystal has mixed support classes (s1 masses) giving barG=.027110716>G2; that is crystal-specific, not distribution-free. (Random tests found barG>=G2 for fixed global moments; plausible but not needed for obstruction.)",
                     distribution_free_G3="G3 uses only global moments mu,v,m3; for any fixed admissible moments the sharp moment LP gives a finite lower bound (3-moment problem extremal <=4 atoms); G3_adj is conservative and at n9 gives RJ+G3adj=.006262482274>0 local. It is not distribution-free positive: degenerate Y=const gives all moments consistent with g=G3=0; no universal positive constant from G3 alone. All-n requires moment bounds from KKT/crystals; absent. Hankel/range checks passed at n9: mu in[0,L], v<=mu(L-mu), 2x2 Hankel PSD; m3 within range inequalities.",
                     moment_realizability="Y=-lnC with support<=3 can realize any distribution on [0,ln3] via q=(1-2t,t,t) (support3) except Y=0 exact support1/limit; hence Y moment cone on[0,L] is the only realizability restriction for the marginal moment envelope. Support-class subdivision is not intrinsic to Y values: any Y in[0,ln2] may be placed in support2 or3; adversary can put all mass in s3."))
with open(OUT/"01_distribution_free.json","w") as f:json.dump(out,f,indent=1)
for r in levels:
    print("lev",r["i"],"mu %.6f v %.6f m3 %.6f G2 %.8f barG %.8f adv %.8f range %s hankel %s"%(r["mu"],r["var"],r["m3"],r["G2"],r["barG_actual"],r["barG_adversarial_all_s3"],r["range_ok"],r["hankel2_psd"]))
print("sumG2",sumG2,"sumbar",sumbar,"RJ+G2",RJ+sumG2,"RJ+sumbar",RJ+sumbar,"G3adj R2 lower",G3adj_total,"capture",G3adj_total/R2)
