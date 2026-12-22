#!/usr/bin/env python3
"""Phase99 (c7-e-w5) independent structured n63 coset audit.

Derivation (own, from the F2 kernel K=[[U,K_A],[K_B,0]], y=B coords first):
for n63new = F2(outer A=n21, B=n42new, coordinate j=34 in the 42-vector y_B,
i.e. original x-block coordinate 13; U[:,34]=-t*):
  a n42 coset (s,t) is (s = top/A0 n21 target, t = bottom/B0 n21 target);
  its codeword y=(y0(21),x0(21)) obeys y0 in C21(t), x0 in C21(s+y0_10 t*).
  R42(s,t) = R21(t) + sum_w q10_w(t) R21(s+w t*).
  n63 coset (tA,s,t): R63 = R42(s,t) + sum_v P_{s,t}(x0_13=v) R21(tA+v t*)
  P_{s,t}(x0_13=v) = sum_w q10_w(t) P13_{s+w t*}(v)  (hitting Z constancy
  means no further tilt of the y-block).
For fixed t the minimization over s and tA separates over the line
{c t*: c in F7}; all off-line offsets add >= loss_min=.055886 >0.
Full n21 spectrum has exactly two cosets below R0 (+-t*); R63 >= R(t)+2 Rt,
so only t=0,+-t* can attain values <= candidate; t=0 gives R63_0>candidate and
t=+-t* is exhaustively minimized over the 7x7 line pairs.
"""
from __future__ import annotations
import json, math, sys, time
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent; MEMBER=HERE.parent; OUT=MEMBER/"outputs"
RUNS=None
for cand in [MEMBER.parents[2], MEMBER.parents[3], MEMBER.parents[4], MEMBER.parents[5]]:
    if (cand/"phase95").exists(): RUNS=cand; break
assert RUNS is not None
sys.path.insert(0,str(HERE))
import lib94_copy as L
CHECKS=[]
def chk(name,ok,detail=""):
    CHECKS.append({"check":name,"pass":bool(ok),"detail":str(detail)[:800]})
    print(("PASS " if ok else "FAIL ")+name+" | "+str(detail)[:260],flush=True)
    return bool(ok)

def main():
    t0=time.time(); res={"member":"c7-e-w5","phase":99,"audit":"n63 structured coset min / rate claims"}
    R=np.load(RUNS/"phase95/pod_e_entropy/members/c7-e-w1/outputs/spectrum_n21_Rphi.npy").astype(np.float64)
    N=len(R); assert N==7**7
    tstar=np.array([0,0,3,0,0,6,0],dtype=np.int64)
    def code(t): return sum(int(x%7)*(7**i) for i,x in enumerate(t))
    Rline=[float(R[code((c*tstar)%7)]) for c in range(7)]
    R0=Rline[0]; Rt=Rline[1]; delta=R0-Rt
    loss_min=float(R[R>R0+1e-15].min()-R0)
    below=[int(x) for x in np.flatnonzero(R<R0-1e-15)]
    chk("n21_full_spectrum_only_pm_tstar_below_R0",set(below)=={code(tstar),code((-tstar)%7)},
        {"below":below,"delta":delta,"loss_min":loss_min})
    d=np.load(OUT/"n21_joint_marginals_10_13.npz")
    def q10_at(tc):
        c=code(tc); return {a:sum(float(d[f"J_{a}_{b}"][c]) for b in (-1,0,1)) for a in (-1,0,1)}
    def P13_at(c):
        c0=code((c*tstar)%7); return {v:sum(float(d[f"J_{a}_{v}"][c0]) for a in (-1,0,1)) for v in (-1,0,1)}
    def q13_at(c):
        c0=code((c*tstar)%7); return {v:sum(float(d[f"J_{a}_{v}"][c0]) for a in (-1,0,1)) for v in (-1,0,1)}
    P13={c:P13_at(c) for c in range(7)}
    def R42(cs,tc):
        q10=q10_at(tc); return float(R[code(tc)])+sum(q10[w]*Rline[(cs+w)%7] for w in (-1,0,1))
    def px13(cs,tc):
        q10=q10_at(tc)
        return {v:sum(q10[w]*P13[(cs+w)%7][v] for w in (-1,0,1)) for v in (-1,0,1)}
    def R63(ca,cs,tc):
        p=px13(cs,tc)
        return R42(cs,tc)+sum(p[v]*Rline[(ca+v)%7] for v in (-1,0,1))
    # baseline exact record
    R63_0=R63(0,0,np.zeros(7,int))
    rec=2.8400864301790019131509299025945620108826344324050824450144
    chk("R63_zero_xblock_reproduces_Phase97_exact_record_to_1e-12",abs(R63_0-rec)<1e-12,
        {"R63_0":repr(R63_0),"exact_record":rec,"diff":R63_0-rec})
    # naive/wrong z-block coordinate j=13 value
    # P(y13) in n42 zero coset = n21 q13 coset0; R42 + q13*Rline
    q13_0=q13_at(0); R63_z=R42(0,np.zeros(7,int))+sum(q13_0[v]*Rline[v%7] for v in (-1,0,1))
    chk("wrong_zblock_coordinate_j13_gives_preliminary_2.84011995339",
        abs(R63_z-2.840119953386941)<1e-12,
        {"R63_z_naive":repr(R63_z),"delta_vs_record":R63_z-rec})
    # global minimization
    vals=[]; rows=[]
    for tname,tv in [("0",np.zeros(7,int)),("tstar",tstar),("mtstar",(-tstar)%7)]:
        Rt_=float(R[code(tv)])
        for cs in range(7):
            base=R42(cs,tv); p=px13(cs,tv)
            for ca in range(7):
                val=base+sum(p[v]*Rline[(ca+v)%7] for v in (-1,0,1))
                rows.append({"val":val,"t":tname,"cs":cs,"ca":ca}); vals.append(val)
    rows.sort(key=lambda x:x["val"]); best=rows[0]; second=[r for r in rows if abs(r["val"]-best["val"])>1e-12][0]
    chk("global_min_at_t_pm_tstar_cs0_ca0_matches_peers",
        abs(best["val"]-2.8394910939190785)<5e-14 and best["cs"]==0 and best["ca"]==0 and best["t"] in ("tstar","mtstar"),
        {"min":best,"second":second})
    # rigorous exclusion bounds
    Rmin_t=float(R.min()); # = Rt
    bound_other_t=float(R0)+2*Rt
    bound_offline_s=Rt+R0+loss_min+Rt
    bound_offline_ca=Rt+Rt+R0+loss_min
    chk("all_t_not_pm_tstar_excluded_R(t)+2Rt>candidate",bound_other_t>best["val"],
        {"bound_t_other":bound_other_t,"bound_t0":R0+2*Rt,"candidate":best["val"]})
    chk("off_line_s_and_tA_excluded_by_loss_min_bounds",
        bound_offline_s>best["val"] and bound_offline_ca>best["val"],
        {"bound_offline_s":bound_offline_s,"bound_offline_tA":bound_offline_ca})
    delta63=R63_0-best["val"]
    chk("delta63_equals_delta21",abs(delta63-delta)<2e-13,{"delta63":delta63,"delta21":delta,"diff":delta63-delta})
    # rates
    pstar=float("0.5260475418008435153238273859896598040768669968576175172599")
    gamma21=float("0.045075458809145327895062104727267680710067109733613033441707")
    gamma63=(R63_0-delta63*pstar)/63.0
    ideal=Rmin_t/63.0 # Rmin_t=Rt? Global ideal for n63 is best.val not Rt
    ideal_best=best["val"]/63.0
    preq=(R63_0-63*gamma21)/delta63
    chk("gamma63_effective_worse_than_gamma21",gamma63>gamma21,
        {"gamma63":repr(gamma63),"gamma21":repr(gamma21),"gap":gamma63-gamma21})
    chk("n63_ideal_best_rate_below_gamma21_effective_not",
        ideal_best<gamma21 and gamma63>gamma21,
        {"ideal_best":repr(ideal_best),"gamma63":repr(gamma63)})
    chk("required_p_to_beat_gamma21_above_pstar",preq>pstar,{"p_required":repr(preq),"pstar":pstar})
    # independent q63 q-vectors (no tilt: hitting Z constant) and compare w1
    Q={}
    eng=L.N21CosetEngine()
    for c in range(7):
        rows_,wt_=eng.coset((c*tstar)%7); w=1.0/(2.0*math.cos(math.pi/7))**0
        u=1.0/(2.0*math.cos(math.pi/7)); ww=u**wt_.astype(float); pp=ww/ww.sum()
        Q[c]=np.array([float(pp[rows_[:,j]!=0].sum()) for j in range(21)])
    def q63(tv):
        c_t=0 if np.all(tv==0) else (1 if np.array_equal(tv,tstar) else 6)
        q10=q10_at(tv)
        out=np.zeros(63)
        out[:21]=Q[c_t]
        out[21:42]=sum(q10[w]*Q[w%7] for w in (-1,0,1))
        # xblock distribution: P(x0_13=v in n42 coset (0,t))
        pv={v:sum(q10[w]*P13[w%7][v] for w in (-1,0,1)) for v in (-1,0,1)}
        for m in range(21):
            out[42+m]=sum(pv[v]*Q[v%7][m] for v in (-1,0,1))
        return out
    qz=q63(np.zeros(7,int)); ql=q63(tstar)
    w1p=MEMBER.parent/"c7-e-w1"/"outputs"/"03_q_and_rate.json"
    w1=json.loads(w1p.read_text())
    w1qz=np.array(w1["q63_zero"]); w1ql=np.array(w1["q63_low"])
    chk("n63_q63_zero_independently_reproduced_matches_w1",float(np.max(np.abs(qz-w1qz)))<1e-12,
        {"maxdiff":float(np.max(np.abs(qz-w1qz)))})
    chk("n63_q63_low_independently_reproduced_matches_w1",float(np.max(np.abs(ql-w1ql)))<1e-12,
        {"maxdiff":float(np.max(np.abs(ql-w1ql)))})
    # fixed point from our q vectors
    def fixed(q0,qt):
        p=0.5
        for _ in range(200):
            F=(1-p)*q0+p*qt; k=int(np.argmax(F)); pn=max(p,float(F[k]))
            if abs(pn-p)<1e-16: p=pn; break
            p=pn
        return p,k,float(F[k]-p)
    pz,kz,resz=fixed(qz,ql)
    chk("pstar63_from_independent_q_equals_pstar21_active13",kz==13 and abs(pz-pstar)<5e-16,
        {"pstar63":repr(pz),"k":kz,"res":resz,"pstar21":pstar})
    chk("w1_pstar63_and_gamma63_agree",
        abs(w1["pstar63"]-pstar)<5e-16 and abs(w1["gamma63"]-gamma63)<5e-15,
        {"w1_gamma63":w1["gamma63"],"independent_gamma63":repr(gamma63),"diff":w1["gamma63"]-gamma63})
    # w2 corrected
    w2=json.loads((MEMBER.parent/"c7-e-w2"/"outputs"/"03_n63_xblock.json").read_text())
    chk("w2_corrected_xblock_R63_values_match",
        abs(w2["R63_0_xblock"]-R63_0)<1e-12 and abs(w2["R63_min_xblock"]-best["val"])<1e-12,
        {"w2_R0":w2["R63_0_xblock"],"w2_min":w2["R63_min_xblock"]})
    w2old=json.loads((MEMBER.parent/"c7-e-w2"/"outputs"/"02_n63_min.json").read_text())
    chk("w2_stale_02_n63_min_is_wrong_zblock_R0_not_record",
        abs(w2old["R63_0"]-2.840119953386941)<1e-12 and abs(w2old["R63_0"]-R63_0)>1e-5,
        {"w2old_R0":w2old["R63_0"],"note":"stale z-block coordinate13 run; record R0=2.84008643; keep corrected 03"})
    # w2 scan all j: verify best R0 record only at j=34; effective rate of j13 alternate
    scan=json.loads((MEMBER.parent/"c7-e-w2"/"outputs"/"04_scan_j.json").read_text())["results"]
    bestR0=min(scan.values(), key=lambda x:x["R0"])
    chk("w2_scan_j_best_R0_is_xblock_j34_record",bestR0["j"]==34 and bestR0["block"]=="x",
        {"best_j":bestR0["j"],"R0":bestR0["R0"]})
    alt=scan["13"]
    gamma_alt=(alt["R0"]-alt["delta"]*pstar)/63.0
    chk("w2_alt_zblock_j13_effective_rate_still_above_gamma21",gamma_alt>gamma21,
        {"gamma_alt_j13":repr(gamma_alt),"gap":gamma_alt-gamma21})
    # w2 q13 scalar check against P13 line (order [0,+1,-1])
    q13w2=w2["q13_scalar"]
    maxdiff=0.0
    for c in range(7):
        for idx,v in enumerate((0,1,-1)):
            maxdiff=max(maxdiff,abs(q13w2[c][idx]-P13[c][v]))
    chk("w2_q13_scalar_line_table_matches_independent_marginals",maxdiff<1e-13,{"maxdiff":maxdiff})
    res.update({
      "R21_0":repr(R0),"R21_t":repr(Rt),"delta21":repr(delta),"loss_min":loss_min,
      "Rline":[repr(x) for x in Rline],"R63_0":repr(R63_0),"R63_min":repr(best["val"]),
      "argmin":best,"second_distinct":second,"delta63":repr(delta63),
      "ideal_min_over_63":repr(ideal_best),"gamma63_effective":repr(gamma63),"gamma21":repr(gamma21),
      "gap_above_gamma21":gamma63-gamma21,"pstar":pstar,"p_required":repr(preq),
      "R63_zblock_wrong_preliminary":repr(R63_z),
      "q63_zero_maxdiff_w1":float(np.max(np.abs(qz-w1qz))),
      "q63_low_maxdiff_w1":float(np.max(np.abs(ql-w1ql))),
      "fixed_point_from_independent_q":{"pstar":repr(pz),"k":kz,"residual":resz},
      "w2_stale_02_warning":"02_n63_min.json R0=2.840119953386941 is z-block coord13 (not record); corrected 03_n63_xblock.json has record x-block j=34 values; 04_scan_j confirms j=34 is unique minimum R0.",
      "bounds":{"t_other":bound_other_t,"offline_s":bound_offline_s,"offline_tA":bound_offline_ca},
      "checks":CHECKS,"n_pass":sum(c["pass"] for c in CHECKS),"n_checks":len(CHECKS),
      "elapsed_sec":round(time.time()-t0,2)})
    (OUT/"ptc_p99_n63_structured_audit.json").write_text(json.dumps(res,indent=1))
    print("PASS",res["n_pass"],"/",res["n_checks"],"elapsed",res["elapsed_sec"])
if __name__=="__main__": main()
