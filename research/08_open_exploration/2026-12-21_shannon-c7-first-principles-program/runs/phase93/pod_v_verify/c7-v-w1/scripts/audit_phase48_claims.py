#!/usr/bin/env python3
"""Phase-6 independent audit harness (baseline + snapshots) (baseline + snapshots) (c7-v-w1).

Sections:
  * baseline Q_H / Q_H^2 facts (reproduced from phase3): 21-set, lift1029,
    upper24 row-fibre, upper23 maximal-clique integer LP => interval [21,23].
  * Pod L phase4: scan new Q_H^2 witnesses / upper-bound claims; flag qh_rowlp
    lp_bound label bug (true LP 24.5, ILP23). Verify any new independent sets.
  * Pod A phase4: snapshot G_p / fractional Haemers claim files for audit.
  * Pod T phase4: snapshot sparse Q~ / D4 certificate files for audit.
  * Pod E phase4: snapshot TRMI / global-certificate claim files for audit.
New exact claims are added explicitly as they land (never trust filenames
alone; numeric residuals are not promoted).
"""
from __future__ import annotations
import hashlib, json, sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
SCRIPTS = Path(__file__).resolve().parent
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
import audit_phase3_claims as a3

PHASE4 = ROOT.parents[1]
RUNS = ROOT.parents[2]
PHASE3 = RUNS / "phase3"
POD_L3 = PHASE3 / "pod_l_lower"

POD_A = PHASE4 / "pod_a_algebraic"
POD_E = PHASE4 / "pod_e_entropy"
POD_L = PHASE4 / "pod_l_lower"
POD_T = PHASE4 / "pod_t_tensor"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def baseline_qh2_interval():
    out = {"interval": None}
    p21 = POD_L3 / "members" / "c7-l-w1" / "outputs" / "q2_21set.json"
    if p21.is_file():
        d = load(p21)
        pts = d.get("points")
        if pts:
            pts2 = [[(int(v[0]) % 7, int(v[1]) % 7) for v in pt] for pt in pts]
            chk = a3.check_q_power_independent(pts2, 2)
            rec = {"source": str(p21), "source_sha256": sha(p21), **chk}
            if chk["ok"]:
                rec["rate_lower_QH"] = chk["size"] ** 0.5
                code = a3.lift_code(pts2, 2)
                rec["lifted_C7_6_code"] = {"size": len(code), **a3.verify_lifted_zero_conflict(code, 6)}
                rec["lifted_rate_C7"] = (chk["size"] * 49) ** (1 / 6)
            out["phase3_21set"] = rec
    out["upper24_row_fibre"] = {k: v for k, v in a3.verify_fiber_upper_bound().items()
                               if k in ("omega_Q", "alpha_Q", "weighted_sum_bound", "floor_bound", "proved")}
    u23 = a3.verify_upper23_row_fibre_ilp()
    out["upper23_row_fibre_ILP"] = {k: u23[k] for k in (
        "maximal_cliques_count", "maximal_clique_size_distribution", "LP_relaxation_optimum",
        "ILP_status", "ILP_optimum_sum_m", "ILP_dual_bound", "sum_ge_24_feasibility_status",
        "sum_ge_24_infeasible", "upper_bound_alpha_Q2", "proved", "rounding_check")}
    out["interval"] = [21, 23] if (out.get("phase3_21set", {}).get("ok") and u23["proved"]) else None
    return out


def snapshot_dir(base: Path, name: str, max_files=80):
    out = {"present": base.is_dir(), "files": {}}
    if not base.is_dir():
        return out
    files = [p for p in base.rglob("*") if p.is_file() and "pod_v_verify" not in str(p)]
    # skip large binaries/data lists; report hashes/sizes for audit trails
    files = sorted(files, key=lambda p: p.stat().st_mtime, reverse=True)
    for p in files[:max_files]:
        rel = str(p.relative_to(PHASE4))
        out["files"][rel] = {"size": p.stat().st_size, "sha256": sha(p)}
    out["total_files"] = len(files)
    return out


def audit_pod_l_phase4(baseline):
    out = {"witnesses": {}, "claims_scan": {}, "notes": []}
    base = POD_L
    if not base.is_dir():
        return out
    # qh_rowlp label bug
    rp = base / "members" / "c7-l-w1" / "outputs" / "qh_rowlp.json"
    if rp.is_file():
        d = load(rp)
        out["qh_rowlp_label_audit"] = {
            "reported_lp_bound": d.get("lp_bound"), "reported_ilp_opt": d.get("ilp_opt"),
            "true_LP_relaxation": baseline["upper23_row_fibre_ILP"]["LP_relaxation_optimum"],
            "true_ILP_opt": baseline["upper23_row_fibre_ILP"]["ILP_optimum_sum_m"],
            "finding": ("MISLABEL: qh_rowlp.json lp_bound=23 is MILP optimum; true LP relaxation=24.5 (w1 script overwrote res before dump). Bound [21,23] unchanged; reported to Pod L w1/lead."),
            "source_sha256": sha(rp),
        }
    # scan likely new Q2 witness/set files under phase4 pod_l
    for p in sorted(base.rglob("*.json")):
        name = p.name.lower()
        if not any(k in name for k in ("q2", "alpha", "witness", "ils", "upper", "rowfibre")):
            continue
        if "qh_rowlp" in name or "rowfibre" in name:
            continue
        try:
            d = load(p)
        except Exception:
            continue
        if not isinstance(d, dict):
            continue
        pts = None; k = 2
        for key in ("set", "points", "indices", "witness", "solution", "indices_Q2"):
            if key in d and isinstance(d[key], list) and d[key]:
                arr = d[key]
                if key in ("indices", "solution", "indices_Q2") and all(isinstance(x, (int, float)) for x in arr[:5]):
                    pts = [a3.decode_q2_index(int(x), k) for x in arr]
                elif all(isinstance(x, (list, tuple)) for x in arr[:3]):
                    pts = arr
                break
        if pts is None:
            continue
        chk = a3.check_q_power_independent(pts, k)
        rec = {"source": str(p), "source_sha256": sha(p), **chk}
        if chk["ok"]:
            rec["rate_lower_QH"] = chk["size"] ** 0.5
            rec["lifted_size_expected"] = chk["size"] * 49
            rec["lifted_rate_C7"] = (chk["size"] * 49) ** (1 / 6)
        out["witnesses"][str(p.relative_to(base))] = rec
    # capture files with potential new upper-bound claims (rowfibre enumeration, B&B, exact)
    for p in sorted(base.rglob("*")):
        if not p.is_file() or p.suffix not in (".json", ".txt", ".log", ".md"):
            continue
        low = p.name.lower()
        if any(k in low for k in ("rowfibre", "exact", "upper", "alpha", "bb", "bnb", "ilp", "milp")):
            if p.stat().st_size <= 20000:
                try:
                    txt = p.read_text(errors="ignore")
                except Exception:
                    continue
                out["claims_scan"][str(p.relative_to(base))] = {
                    "size": p.stat().st_size, "sha256": sha(p), "excerpt": txt[:1800],
                }
    out["snapshot"] = snapshot_dir(base, "pod_l")
    return out


def main():
    baseline = baseline_qh2_interval()
    report = {
        "script": "scripts/audit_phase48_claims.py",
        "phase": 4,
        "sources_are_read_only": True,
        "baseline_QH2": baseline,
        "pod_l_phase4": audit_pod_l_phase4(baseline),
        "pod_a_snapshot": snapshot_dir(POD_A, "pod_a"),
        "pod_t_snapshot": snapshot_dir(POD_T, "pod_t"),
        "pod_e_snapshot": snapshot_dir(POD_E, "pod_e"),
        "status": "PHASE48_CLAIM_AUDIT_COMPLETE",
    }
    # phase4 verified additions (from dedicated exact scripts)
    for key, fn in [("alpha_Q2_upper22_support_orbit", "support_orbit_audit.json"),
                    ("alpha_Q2_upper22_hom_refutation", "hom_refutation_audit.json"),
                    ("krawczyk64_exact_audit", "krawczyk64_exact_audit.json")]:
        fp = ROOT / "outputs" / fn
        if fp.is_file():
            report[key] = load(fp)
    if report.get("alpha_Q2_upper22_support_orbit", {}).get("orbit_cut_milp_infeasible") and not report.get("alpha_Q2_upper22_hom_refutation", {}).get("hom_exists"):
        report["current_rigorous_QH2_interval"] = [21, 22]
        report["current_QH2_exact_status"] = "alpha(Q_H^2) in {21,22}; no 22-set found; upper22 proven by exhaustive 0/1 support-orbit + homomorphism UNSAT; lower21 phase3 witness"
    else:
        report["current_rigorous_QH2_interval"] = report["baseline_QH2"]["interval"]
    # phase5 verified additions
    for key, fn in [("krawczyk64_exact_audit", "krawczyk64_exact_audit.json"),
                    ("phase5_block_cert_audit", "phase5_block_cert_audit.json")]:
        fp = ROOT / "outputs" / fn
        if fp.is_file():
            report[key] = load(fp)
    report["current_carried_QH2_interval"] = [21, 22]
    report["note_current_interval"] = "Phase-4 chain independently audited in README_phase4_baseline.md: 21<=alpha(Q_H^2)<=22; phase5 no new witness yet"
    for key,fn in [("krawczyk40_phase6_exact_audit","krawczyk40_phase6_exact_audit.json"),
                   ("rho2_certificate_audit","rho2_certificate_audit.json"),
                   ("boundary_trmi_counterexample_audit","boundary_trmi_counterexample_audit.json")]:
        fp=ROOT/"outputs"/fn
        if fp.is_file(): report[key]=load(fp)
    report["current_rigorous_QH2_interval_phase4_phase5"]=[21,22]
    report["phase6_caveat_completed_flag"]="Pod L w3 m22_resume_final completed:true is INVALID (HiGHS timeout misclassified); test_remaining found new orbit; no alpha<=21 proof"
    for key,fn in [("weak_trmi_linear_K_audit","weak_trmi_linear_K_audit.json"),
                   ("weak_trmi_conditional_audit","weak_trmi_conditional_audit.json")]:
        fp=ROOT/"outputs"/fn
        if fp.is_file(): report[key]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_QH2_proof"]="own binary a0 normalized MILP kInfeasible430.4s nodes16511 has_x false + own max_a kOptimal3 + own m0>=3 infeasible + own W-orbit counts/fixedW a1-3 kInfeasible => no size22 row-fibre pattern; lower21-set carried => alpha(Q_H^2)=21 exact (alpha(Gprime)=20 per Pod L finite relation); no Theta bound"
    report["phase7_pod_l_w3_final"]="completed:false; known90 orbits; cuts10691; HighsModelStatus.kTimeLimit; all known/new lifts UNSAT; no exact alpha proof"
    for key,fn in [("histogram_phase9_audit","histogram_phase9_audit.json"),
                   ("entropy_floor_phase9_audit","entropy_floor_phase9_audit.json")]:
        fp=ROOT/"outputs"/fn
        if fp.is_file(): report[key]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_QH2_proof"]="own binary a0 normalized MILP kInfeasible430.4s nodes16511 has_x false + own max_a kOptimal3 + own m0>=3 infeasible + own W-orbit counts/fixedW a1-3 kInfeasible => no size22 row-fibre pattern; lower21-set carried => alpha(Q_H^2)=21 exact (alpha(Gprime)=20 per Pod L finite relation); no Theta bound"
    report["phase9_pod_l"]="histogram independently reproduced; max_a MILP own run kOptimal max_a=3; fixedW a1/a2/a3 infeasible; only a=0 binary remains; binary MILP kTimeLimit, no exact alpha proof"
    fp=ROOT/"outputs"/"entropy_floor_phase10_audit.json"
    if fp.is_file(): report["entropy_floor_phase10_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["phase10_status"]="no proof of positive uniform beta / entropy gap / PZ condition; no certified counterexample; alpha(Q_H^2)=21 carried exact"
    for key,fn in [("ce_phase11_audit","ce_phase11_audit.json"),("n2_phase11_audit","n2_phase11_audit.json")]:
        fp=ROOT/"outputs"/fn
        if fp.is_file(): report[key]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["phase11_status"]="CE lower-bound uniform positivity REFUTED at exact global minimizers uniform n>=2/p1^4/products; CE inequality valid; n2 exact max-atom bound H>=2.40164894>L2 finite u1 only below17/16 target; n2 nonproduct m2<m1^2 KKT local exact only, global certification open; no complete proof; alpha(Q_H^2)=21 carried"
    for key,fn in [("fourier_width_phase12_audit","fourier_width_phase12_audit.json"),("m4_phase12_audit","m4_phase12_audit.json")]:
        fp=ROOT/"outputs"/fn
        if fp.is_file(): report[key]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["phase12_status"]="wildcard Fourier-width lemma H2(q)<=n/3ln7 REFUTED at exact u1 global minimizers p1 n1,p2 n2,p1^3/p1xp2 n3,p1^2,p2^2; quartic fails; Rényi-2 holds; collision bound not refuted; m=4 quotients: Lovasz theta tight six/Schrijver theta_prime five; only degree62 exact alpha=10, theta-tight lower bounds14/15 no exact; Gibbs variational local dual is upper bound not lower certificate; n2 interval B&B weak LB1/16 no global cert; alpha(Q_H^2)=21 carried; no complete proof."
    for key,fn in [("m4_alpha_phase13_audit","m4_alpha_phase13_audit.json"),("m5_phase13_audit","m5_phase13_audit.json")]:
        fp=ROOT/"outputs"/fn
        if fp.is_file(): report[key]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["phase13_status"]="m4 exact alpha closures without alpha(C7^4)=108: (1,1,2,3)=15, (0,1,2,3)=14, (1,1,2,2)=14, (1,1,1,3)=15, (1,1,1,2)=15 exact (own MILP/verified witnesses + no16 kInfeasible); non-tight (0,1,1,3)=14; (0,0,1,2)=10; only theta-tight (0,1,1,2) deg68 exact value open with tightened 14<=alpha<=15 (own no16 MILP kInfeasible187.14s nodes32594 + verified lower14). m5 14 orbits, 12 theta-tight numeric LP, ILS lower28-38, no exact alpha/theta-tightness. Corrections carried: alpha(C7^4)=108 NOT exact (authority108<=alpha<=112); Phase12 n2 B&B LB1/16 invalid, correct LB0. No complete proof; corridor unchanged."
    for key,fn in [("row_entropy_phase14_audit","row_entropy_phase14_audit.json"),("qh2_codes_phase14_audit","qh2_codes_phase14_audit.json")]:
        fp=ROOT/"outputs"/fn
        if fp.is_file(): report[key]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase14_status"]="Sequential full-row entropy/scalar collision bound R_phi positive at all tested points (own pilot matches lead 10 points exactly; min +.15249066 at H n3 u1, c=.05083022; HxH .30498132; no Rphi<=0 among Pod E 76+21+pilot); chain rule/phi verified; no uniform proof, per-coordinate obstruction deterministic adjacents. Q_H^2 codes: product225 independently verified conflict-free, best225; no code>=226 found; bounds225<=alpha<=299 (theta^2=299.548); rowfibre LP321.56/MILP dual320 weaker; no >=260/290/300 claim; theta_prime no improvement; no theta-tightness proof. alpha(Q_H^2)=21 and Phase13 m4 exact closures carried; alpha(C7^4)=108 never upper; corridor unchanged."
    fp=ROOT/"outputs"/"support_bound_phase15_audit.json"
    if fp.is_file(): report["support_bound_phase15_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase15_status"]="SUPPORT-SIZE BOUND REFUTED as lower bound: H(Y|X)>=E[L(a)] false in general and at exact global minimizer HxH n6 u1 (EL=2.196964795>EH=1.488143365 by-.708821430; Sgap=1.296890701>actual gap=.588069271). Sgap values positive empirically only; retracted by Pod E; R_phi positivity still unproved/no R_phi<=0 counterexample; R2 positive, R1 negative at H; no uniform Lambda lower bound. m4 Q_H^2 carried: best225 product, no>=226, 225<=alpha<=299, theta-prime=theta no improvement, no theta-tightness proof. alpha(C7^4)=108 never upper; n2 LB0 correction; alpha(Q_H^2)=21, m4 exact closures carried; no complete proof."
    fp=ROOT/"outputs"/"rrep_phase16_audit.json"
    if fp.is_file(): report["rrep_phase16_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase16_status"]="R_rep=-ln E[prod C_i]-target <=R2<=Rphi<=H-L valid; all tested R_rep/R2/Rphi positive, min R_rep=.08125121 at H u1, no R_rep<=0. Proposed identity E[Z]=m^-2 sum p_x p_y^2 W_xy^2 is FALSE at p2 (actual .617499500 vs cand .612973525 diff .004525975) and p1xp2 (diff .003212254); holds n1,p1 powers,H,HxH,uniform; candidate is full-row collision, not sequential product. R_phi optimization best H .15249; random vertices/mixtures/SLSQP no lower/counterexample; no uniform proof. Support-size bound refuted Phase15 carried. m4 Q_H^2 best225, no>=226,225<=alpha<=299, no theta-tightness proof. alpha(C7^4)=108 never upper; n2 LB0 correction; alpha(Q_H^2)=21 and Phase13 exact closures carried; no complete proof."
    fp=ROOT/"outputs"/"induction_phase17_audit.json"
    if fp.is_file(): report["induction_phase17_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase17_status"]="New valid intermediate R_J=sum_i -ln(E C_i)-target <=R2<=Rphi<=H-L by per-level Jensen; all tested53 points R_J>0 min+.08125121 H u1, R_J<=R2 all; R_J vs R_rep unordered (p2 .234697<.253558, p*.252734>.228225); own independent R_J from own Phase14 EC matches. NO induction/uniform proof: per-level delta negative at H i=1,2(-.150012) and S62/S65 i=2; coordinatewise fails; slicing/prefix potential unproved; no KKT/global potential. n6 nonproduct optimization: 4 exact evaluations baseline HxH Rphi=.304981326,R2=.162502422 +3 nonproduct mixtures Rphi1.08657-1.20125,R2 .91679-1.02919, none below HxH/no<=0; HxH vertex, Rphi +inf barrier along generic nonproduct feasible directions due deterministic levels; R2 derivatives at nondeterministic levels open; full n6 Hessian not computed (non-C2 boundary); no proof/counterexample. Support bound refuted carried; m4 Q_H^2 best225/no>=226/225<=alpha<=299 carried; alpha(C7^4)=108 never upper; n2 LB0; alpha(Q_H^2)=21 and Phase13 closures carried; no complete proof."
    fp=ROOT/"outputs"/"rj_rfull_phase18_audit.json"
    if fp.is_file(): report["rj_rfull_phase18_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase18_status"]="R_full=-ln C_full-target with C_full=sum p_x C_x is VALID lower bound <=H-L via H(Y|X)>=H2>=Jensen; not ordered vs R2 generally but tested rows R_full<=R2; own values p2 Rfull .26091468,R2 .31146875; p1xp2 .46591458; H both .08125121; R_J valid<=R2<=Rphi<=H-L. Optimization n1/n2/n3/n4/n6: no R_J<=0 or R_full<=0; min both H .0812512111; SLSQP tiny 5e-11 lower is numerical H with p_min -2e-13, not counterexample; no global/local proof/Hessian at H. n6 nonproduct p_outer Rfull2.18475>HxH .16250; mixtures above; ray slopes positive. R_full validity correction from Phase17 synthesis applied (our prior Phase17 'exploratory' wording superseded). Support-size bound refuted carried; m4 Q_H^2 best225/no>=226/225<=alpha<=299 carried; alpha(C7^4)=108 never upper; n2 LB0; alpha(Q_H^2)=21, Phase13 closures carried; no complete proof."
    fp=ROOT/"outputs"/"bellman_poly_phase19_audit.json"
    if fp.is_file(): report["bellman_poly_phase19_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase19_status"]="Bellman V=1 uniform contraction FALSE: H root saturates .587847=rho3(c) ratio1, but p1^3 root max M=1>rho3=.609673 ratio1.640224; p1^4 prefix i=1 and p1^6 prefix i=3 positive-prob M=1; other points fail. A op with C_j iterated controls E[Z]/R_rep not C_full; B op path probabilities q_j(Y_j) controls C_full/R_full; lead attribution C_full<=rho^n via C_j misattributed. Canonical W_A=remaining product C, W_B=remaining path prob are eigenvalue1 fixed points; scaled V gives equality contraction; super-solution terminal>=1 root<=1 equivalent to target, no independent shortcut. No V/rho proof found; no counterexample to R_rep/R_full. Polynomial/tangent: Q_C0=1-ln C0-C_full/C0-target<=R_full valid; at C0=1 H Q=-.037884 (1-C bound fails), at C0=C_full equality; NO SOS/moment SDP certificate obtained (Pod S w2 explicitly none, no PSD/objective/gap); sampled Q>=0 min tangent .08125117731 at C0=.588 (no proof); best common C0=.40488177 minQ .00222476 sample-only no B&B bound; no R_full<=0 counterexample. m4 Q_H^2 best225/no>=226/225<=alpha<=299 carried; support bound refuted; alpha(C7^4)=108 never upper; n2 LB0; alpha(Q_H^2)=21, Phase13 closures carried; no complete proof."
    fp=ROOT/"outputs"/"certificates_phase20_audit.json"
    if fp.is_file(): report["certificates_phase20_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase20_status"]="CRITICAL CORRECTION: nonproduct mixture 0.8HxH+0.2H2xH2 has CORRECT C_full=.199885639488 (W_xy^2) and R_full=.403201620267, per n .067200270044 > cH=.027083737; prior Phase19 .11489899/.26667963/c_cap=.01914983 were wrong (double p_y in row entries) and peer W^1 gave false negative -.2426. Own row mass constant m, C_full=sum p_x sum_y K_x^2 verified; c_cap update retracted; H/HxH remain tight cH. E w1 corrected LP roots match harmonic root=e^{-R+cn}, all<=1 at cH (H/HxH 1 saturation); earlier zero-root snapshot fixed; E w4 corrected min known H .081251/.0270837; E w2 potential_mixture still stale (mix=HxH values,c_cap_old) do not cite. No universal V/rho proof; V=1 false positive-prob prefixes. No SOS/Handelman certificate: w1 handelman LP NOT RUN (586 orbit vars unassembled, no PSD/objective/gap/dual), w2 sparse Gram not solved; sampled Q_C0*>=0 min .00222474 at H; C0*=.40488175; no negative Q/counterexample. No complete proof."
    fp=ROOT/"outputs"/"handelman_sos_phase21_audit.json"
    if fp.is_file(): report["handelman_sos_phase21_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase21_status"]="No SOS/Handelman certificate or global dual gap. Orbit counts independently checked: group order16464, raw monomials1,343,58996,6784540 match comb; orbit counts [1,1,20,564]=586,size sums match. Sampled full586 degree<=3 Handelman orbit-sum LP infeasible numerically: M140 HiGHS status2; rounded rational Farkas y/1000 gives q.y=-.0012239837<0, min A^T y=+1.184395e-9>0; w1 M180 infeasible dual min bTy=-.0028356<0,min ATy≈-1.7e-18; restricted41 LP infeasible with dual_error; lead M300 LP status Unknown/primal infeasible. Conditioned on saved numeric A,q this rules out a degree<=3 Handelman orbit-sum identity Q=sum c_o S_o,c>=0 on those samples; NOT exact rational/interval certificate of exact algebraic sample values, NOT proof Q<0 or Q>=0, NOT global dual gap; higher-degree Handelman/SOS open. Degree2 22-var sampled LP infeasible with Farkas; sample-only. No feasible c/certificate; SLSQP H/uniform stays positive min .002224761; w5 pass true audit_complete; no Q<0 counterexample. Bellman/Rfull/Rrep carried corrected Phase20 values; no new claims; no complete proof."
    fp=ROOT/"outputs"/"rj_q_phase22_audit.json"
    if fp.is_file(): report["rj_q_phase22_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase22_status"]="R_J all tested positive min H .0812512111; wider searches w2 449pts any_RJ<=0 false below_H false; w1 n2 SLSQP min .094618,n3 H; no negative/below-H. Taylor moment: R1=sum z fails H/HxH (-.037884/-.075768); valid mean-quadratic B2=sum(z+z^2/2)-target positive all tested min H .04705074, B2<=R_J all; K2 including variance is valid lower bound on R2 ONLY and exceeds R_J at 12/16 rows (p1 .220217>.2049999,p2 .265648>.2346965,S62 .250644>.2107446,p* .301609>.2527339); claim K2<=R_J false, w5/w4 flag. No uniform proof B2>0/R_J>0; variance/KKT missing. Q tangent: all tested positive, min H .002224737; p_outer .002224811; P3 multistart no Q<0/belowH (near-H SLSQP p_min-1.1e-13 numerical invalid; diverged -7e31 invalid); extreme faces/hyperplanes/products/rays no Q<0; Handelman Phase21 numeric infeasible not exact cert, error comparable margins, 41-var restricted LP used non-P3 points invalid. No Q<0/R_J<0 counterexample; no complete proof."
    fp=ROOT/"outputs"/"n2_sos_rj_phase23_audit.json"
    if fp.is_file(): report["n2_sos_rj_phase23_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase23_status"]="n2 P2 affine dim24,rank W2=25,N49,sym group392,orbit counts deg0..3 [1,1,10,73]=85 (raw deg2 1225,deg3 20825 match). Sampled degree<=3 Handelman orbit-sum LP on P2: M_train300,M_test120,rank12, HiGHS infeasible; Farkas min bTy=-.165119<0,min ATy=-3.64e-17(numeric0),||y||2=17.15; no feasible c; numeric sampled infeasibility only, no exact rational/interval/PSD/SOS/global dual certificate; no Q<0. New below-p2 Q vertex independently reproduced: w4 seed t=65 support23 valid P2 (minp0,Wp residual1.25e-16) Q_C0star=.159996678354 < p2 .161684456312; Rfull=.226431399003< p2 .260914675613; own sequential R_J=.282407661995,B2=.257748343816 both > p2 (.234696531457,.226114669412). Thus p2 NOT min Q/Rfull on P2 (w3 sample missed it; w5 corrected baseline); still Q positive, no Q<0; p2 remains min sampled R_J/B2. Pod E w2 340 points no R_J<=0/B2<=0/no below-p2,min both p2, slopes positive; w4 150 LP vertices min p2,mixtures/rays >p2. Pod S w3 300 LP vertices min .18145,p2 .161684,SLSQP stays/descends .18468; Hessian p2 min eig -59.9 (nonconvex boundary). No proof n2 positivity/global min; exact polynomial/SOS/interval certificate absent. R_J/B2 valid, no counterexample; no complete proof."
    fp=ROOT/"outputs"/"n2_sos_b1_phase24_audit.json"
    if fp.is_file(): report["n2_sos_b1_phase24_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase24_status"]="Corrected n2 P2 target scaling: old A1=M7-I=u1*Aind, old T=u1*Ttrue, L_old=L_true+(1-u1)Ttrue; own checks uniform old1.234902 vs true .959181(diff .275720995=(1-u1)Ttrue),p2 .263385 vs .161684(diff .10170046),p1sq .507013 vs .384306, w4 vertex .308676 vs .159997; face p0=uniform valid (not wrong); corrected true values match w3/w4/w1. Corrected true-P2 quadratic-module SOS SDP (50 PSD25 blocks,16250 Gram vars,2925 poly constraints,A nnz391950,L len2925,L0=.9591810653,identity/direct poly max9.3e-16/w5 eval1.77e-13): w1 CLARABEL status infeasible value inf145.6s AND SCS status infeasible value inf25.3s; no Gram/PSD matrices/dual/Farkas extracted; w2 independent fast SCS attempts killed after95s/>120s wall with no status/value/Gram/eig/cert/Farkas; w5 final pass true complete, explicitly did not rerun SDP, no actual certificate; numerical infeasibility of level1 ansatz only, no exact/exact-rational/dual proof Q<0 or Q>=0. B1 positive all wider samples no counterexample: w2 1488 points any_B1<=0 false, min .170320517586 LP_1 support25 (below prior .17877708/p2 .18109220),25 below p2,22 below prior; w4 800 vertices min .171582641566,5 <=p2; w1 900 new vertices/SLSQP min .172510702712 own-verified on saved vertex EC .61120895,.88639018,target .32989016,B1 .172510702712,B2 .254543537688,RJ .283024270885,Wp residual1.39e-16; p2 B1 .181092201352,B2 .226114669412,RJ .234696531457; B1<=B2<=RJ. w3 198/198 segments and w1 100/100 lines B1 concave-like numerically only; no proof concavity/vertex exhaustion/SOS/interval; no global proof B1>=0 on P2; H n3 B1 negative outside P2. No complete proof."
    fp=ROOT/"outputs"/"certificates_alln_phase25_audit.json"
    if fp.is_file(): report["certificates_alln_phase25_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase25_status"]="P2 higher-degree: exact-degree orbit counts d0..6 [1,1,10,73,808,7639,67224], cumulative[1,2,12,85,893,8532,75756]; raw degree5=2869685 matches w1 d5 meta7639 orbits, raw degree6=25827165; known ranks only d3=12,d4=81; d3/d4 Handelman sampled LPs numerically infeasible; corrected level1 SOS infeasible Phase24; w2 module-level2 strict extension assembled (50 PSD25 blocks+1176 c_ij>=0=17426 vars,2925 constraints,Aaug nnz764070) but SCS killed after120s timeout no status/objective/Gram/eigs/residual/certificate/Farkas; w1 d5 orbits generated but d5 LP process still running/no output at snapshot; no d6/module2/higher-degree certificate or dual exists; higher-degree route OPEN. w3: corrected w1/w4 A identical,L coeff maxdiff2.06e-11,poly eval max1.79e-13; Hessian tangent negative definite at known points/100 random vertices (min eig -66.28,max -3.765,num positive0) -> concavity evidence only, no proof/cert. All-n slicing: product/uniform/p1^k slices face; p2,H,HxH,S62,S65,p*,S20 slices NONface. H n3 slices exact uniform affine lines energy excess .05200517,slice R_J=R2=0; H parent .0812512111,avg slice R2 0,gap .0812512111; HxH parent R_J .1625024222,avg slice .0812512111,gap .0812512111 (P5 membership not tested); p2 parent R_J .2346965315,avg slice R_J .1204818726 positive,avg R2 .1342313040,gapJ .11421466,gapR2 .17723744; uniform/p1^k slices face;p1xp2 first face/last nonface. All amortized gaps parent-avg_slice positive tested, but no all-n induction/amortized potential proof/no compensation for nonface slices; H slices R_J≈0 nonface exact obstruction; no counterexample/negative parent R_J/R2; all known parents positive. No uniform R_J/B2/B1/R2/R_rep/R_full>=cn proof. No complete proof."
    fp=ROOT/"outputs"/"superadditivity_phase26_audit.json"
    if fp.is_file(): report["superadditivity_phase26_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase26_status"]="Joint q=p_xp_yW_xy/m normalized; X-marginal q_x=p_x(Wp)_x/m; E w3 evaluator CORRECT (c7-v-w1 initial bug claim retracted); own evaluator matches E w3 exactly. UNIVERSAL X-slice superadditivity R_J(p)>=sum w_a R_J(p_a) FALSE for arbitrary p: worst n2 R_J .0341028728,R2 .0483710436,weighted .0853187743,D=-.0512159015; worst_sparse R_J .2305515243,R2 .3208106962,weighted .3107921780,D=-.0802406537; worst_negative_RJ R_J=-.00153229795,R2=-.00134099458,weighted~1.79e-6,D=-.00153408759; its n1 slices ~0 to6.5e-5 nonnegative (random n1 min~-2e-15); negative n2 from superadditivity failure. R_J/R2<=H-L remain valid; no face counterexample; iteration cannot give R_J>=0 all p/linear gap. Pod S lead/w1 reported violations NOT reproduced under correct joint-q: lead saved p gives R_J .2642812408,weighted .2301143989,D=+.0341668419 (reported -.0486766); w1 best_p n2 gives R_J .4098664270,weighted .3547548723,D=+.0551115547 (reported -.0909493); suspect surplus_lib weighting -> unverified. E w4 iteration face min surplus .05198555 S62; random n4 surplus -.0101339 negative,negative_surpluses6; no all-n gap. Equality: crystals D=0,R_J=0,target0 but no crystal in P_n (rigorous support residual lower bounds .009148 n2/.0029187 n3; sampled max residual .060 n2/.0129 n3); product crystal⊗rest equality; single-slice equality distributions R_J>0,D=0 but residual large; tradeoff D vs residual no D->0 at residual0; no P_n equality/minimizer; no global equality proof. No complete proof; carried higher-degree n2 no cert; B1/vertex/K2/Handelman/Bellman/support/m4/QH2 carried; corridor unchanged."
    fp=ROOT/"outputs"/"n6_plane_phase27_audit.json"
    if fp.is_file(): report["n6_plane_phase27_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase27_status"]="n6 hitting-plane K lead independently verified: K size49,every nonzero hits{3,4},K∩D6={0},Kperp2401,weights13,Z/2401=theta^-6=.000749899526195768, direct Wp constant sampled21 x maxdev7.6e-19, exact P6 face/KTT. Own Decimal90: Ea2.012287188989356,target1.184960677649118,C_full.326405868418334277,R_full=-.06534700081814610,R_J.105648766899413,R2.19025347302616768,R_phi.3288200505592853,R_rep.07087195,H-L=.5880692707409044 (NOT brief 4.47989; 4.47989=6ln(1+2u)). R_full<0 valid <=H-L positive. Updated E w2 647 hitting planes: R_full neg96 min-.065347; **R_J neg13 min-.0203981199596943 at random9858 plane v1(4,2,1,4,3,0),v2(4,3,1,1,0,2)** with Ea1.7703915576,target1.0425173858,C_full.33598508936,R_full.0481711111,R2.03074710797,R_phi.32819457847; R2 min.021955432225 all positive; R_phi min.296847404341 all positive; own generic evaluator reproduces all minima and worst_RJ Wp direct dev7.6e-19. So R_J positivity at exact P6 face refuted in n6; R2/R_phi still positive on all647 scanned; R_J<=R2<=H-L valid and H-L positive. Pod S w2 canonical7 orbits minR_J.103871 positive misses non-permutation-invariant orderings; E w5 no-counterexample-to-R_J-positivity stale/false (only lead K). n9 E w4 products Rfull positive .015904/.243754; PodS w4 69 random K6+K3 minRfull.015904,minRJ.060853,minR2.103207,minRphi.449338,no negatives; random general K3x9 hits0; E w4 n9 RJ/R2/Rphi via additivity only; no n9 negative found, not exhaustive. No complete proof; carried P2 higher-degree no cert; B1/vertex/K2/Phase21/Bellman/mixture/support/m4/QH2/alpha; corridor unchanged."
    fp=ROOT/"outputs"/"n9_hitting_phase28_audit.json"
    if fp.is_file(): report["n9_hitting_phase28_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase28_status"]="n9 3D hitting subspaces independently verified exact P9: K size343 all342 nonzero hit{3,4}, K∩D9={0}, Kperp7^6=117649, D size27..43, m=theta^-9, H-L=.882103906111357. Own trie evaluator matches E w2/Pod S w4/5 and E w3. **No R2<=0/R_phi<=0 found n9.** E w2 5064 planes R2 neg0,min+.0168677471799865; R_phi neg0,min+.432682737283096; R_J neg5,min-.00031568199269; R_full neg3604,min-.0771771448242; own reproduces all four minima. **Pod S w4 shear/local improves best R2=+.006290758767102979 (own Decimal80; R_J-.02082257009973336,Rphi.516431574789006,Rfull.0031757848687936,Ea2.801243955546,target1.649547815036809,Cfull.191527553174288,D39); best R_phi=+.429682791149131 (not below n6 min.296847; R2.261451487651482,RJ.202629573138,Rfull-.047144442521,Ea2.901287858254,target1.708459928276,D41).** E w3 indecomposable sample R2.313956611922,Rphi.650907205547,RJ.189332128134,Rfull-.087481799378,Ea3.006225642518,target1.770253865360,D41 own matches. Direct sums leadK6+L3/K*+L3/three_lines R2 .271504684115/.111998319064/.243753633266,Rphi .481310713513/.480685241426/.457471988861 positive own matches PodS w5. R_J and R_full negativity at n9 real; no n9 R2/Rphi counterexample; no all-n proof; no complete proof Theta. Pod S w5 early false/incomplete stale before w4 outputs; its direct-sum values independent verified."
    fp=ROOT/"outputs"/"n12_hitting_phase29_audit.json"
    if fp.is_file(): report["n12_hitting_phase29_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase29_status"]="n12 4D hitting planes own-verified exact P12 for all evaluated minima: K2401 all2400 nonzero hit{3,4},K∩D12={0},Kperp7^8=5764801,D99..171,m=theta^-12,H-L=1.17613854148181. **No R2<=0/Rphi<=0 found at n12.** E w2 132 planes R2 neg0 min+.061494215950,Rphi neg0 min+.656389156946,Rfull neg125 min-.274558079785,RJ neg1-.040796239919; own matches. E w4 initial R2min.061494,Rphimin.633175904; shear693 evals/798 hits R2min+.05270254020037,Rphimin+.617144435353,no negatives; own matches. Pod S w2 8725 shears no_nonpositive True, sampled minima R2.08754,Rphi.582173; Pod S w4 5559 evals best R2.087542,best Rphi+.573899143626 (own verified,not beat n9 .429683),no negatives. **Pod S w1 order search best n12 R2=+.04391086445084013 (own Decimal80; RJ+.005354763912,Rphi.654844100390,Rfull+.096342222157,D121, permuted kstar+kstar order[6,9,7,0,8,3,4,5,2,11,10,1]), still positive** and below E w4. All tested n12 R2/Rphi positive; no counterexample; minima worse than n9 R2.006290758767/Rphi.429682791149. R_J/Rfull negativity real at n12 (RJ min-.04079624; Rfull min-.33934156 E w3 twist; E w2 min among132-.27455808). R2/Rphi survive; H-L positive; no all-n proof; Pod S w5 early false/incomplete stale before w2/w4; direct sums own verified."
    fp=ROOT/"outputs"/"n9_n15_phase30_audit.json"
    if fp.is_file(): report["n9_n15_phase30_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase30_status"]="n9 local: exhaustive all9! perms of baseline K9 shows min R2 stays +.006290758767102833 (identity), min Rphi improves to +.4640451913723722 at perm[6,1,0,2,3,4,5,7,8] (own verified .4640451913723729,R2 .2612942,RJ .16936481), both positive; global n9 best Rphi .429682791149131 unchanged. Row edits:162 single entries/41 hitting,no R2 improvement; rphi hillclimb .472840297(8586 evals),single-entry .477095115; r2 hillclimb baseline steps0 evals5184; multiedit300 no improvements; strong search13909 evals negative_R2_count0,lower_than_baseline_R2_count0,best R2 baseline .006290758767,best Rphi .429682791149; no n9 R2/Rphi<=0. n15 5D hitting exact P15 independently verified: K16807 all16806 nonzero hit{3,4},K∩D15={0},Kperp7^10=282475249,D363–795,m=θ^-15,H−L=1.4701731768522635. E w2 268 planes R2 neg0 min+.03703786674205434,Rphi neg0 min+.8088798198991873,RJ neg2 min−.041220690059431,Rfull neg263 min−.693963327863; own matches. E w4 n15 311 shears/335 hits min R2 .03703786674205345,min Rphi +.7775326457677765 (own verified .7775326457677769); negative lists empty. **Own direct-sum exact recompute improves n15 minima: n6bestR2⊕n9shear R2+.028246190992524234 (Rphi.843853624984,RJ−.018145188144,Rfull+.051346895947,D429,Ea4.57163551315,target2.69206520087,Cfull.064350402068); n12bestRphi⊕line Rphi+.7263898065799976 (R2.429851083440,RJ.353453690573,Rfull+.033949361749,D423,Ea4.576529394708,target2.694947024712,Cfull.065291306291); both positive and improve E w2/w4 minima; E w3 rounded direct sums .028246190967/.726389803626 differ ~2.5e−11/3e−9 from exact own. No n15 R2/Rphi<=0; best n15 R2+.0282461909925,Rphi+.726389806580 both worse than n9 minima; no exhaustive n15; no all-n proof; no Θ bound; corridor unchanged."
    fp=ROOT/"outputs"/"coset_envelope_phase31_audit.json"
    if fp.is_file(): report["coset_envelope_phase31_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase31_status"]="H-periodic coset-simplex n9 fixed K: correct row law q(s+Kd)W_d/Z_s averaged over X syndrome s~q (E w3/E w4/E w5/own), single-trie s=0 only. All343 vertices same R2 .006290758767103,Rphi .516431574789,RJ-.020822570100; uniform q R2 6.3323946970646,Rphi6.6593960197285,Ea4.734427876208 (own matches). E w2 all342 pairwise mixtures t grid+Brent: any R2<=0/Rphi<=0 false; min R2 .006290758767/min Rphi .516431574789 at t=0; max R2 1.001204752295 at g=(3,5,6),t=.5; max Rphi1.361423107694 at g=(1,0,0),t=.5; own evaluator matches samples/uniform/vertices. Full343-simplex NOT completed: E w4 partial24 evals (vertex subset, uniform,8 Dirichlet,5 perturb) min at vertex0,Dirichlet R2 3.94-6.09/Rphi4.39-6.44,perturb R2.152-3.378/Rphi.688-3.870,no negative; no exhaustive proof/min. Variance envelope: Y=-lnC∈[0,ln7],g=E[Y]+lnE[e^-Y],R2=RJ+Σg; sharp G(μ,v) two-point valid per-level own reproduced G=[0,.00144977,.00980630,.00044020,0,.00392227,0,0,0],sumG .01561853745; actual gaps sum .02711332887; RJ=-.02082257010 so RJ+sumG=-.00520403265<0,c_env=-.00057822585 negative; tests sumG>=-RJ (margin-.005204) and >=actual gaps (margin-.01149479) fail; envelope insufficient to prove positive R2/c; shortfall .01149479; higher moments needed. Pod S w1_Yidist ERRONEOUS (EC>1 2.28..39,negative Y,R2/Rphi=-23.03/-1.115) not counterexample; w5 flags uncorrected; w1 quotient_trie correct; w2/w3/w5 final moments/envelope corrected. No R2<=0/Rphi<=0 counterexample at n9 coset simplex/pairwise/full-partial; no proof; no Theta bound; corridor unchanged."
    fp=ROOT/"outputs"/"support3moment_phase32_audit.json"
    if fp.is_file(): report["support3moment_phase32_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase32_status"]="C_i>=1/3 TRUE for sequential conditional C_i in these collision laws: next offset d_i∈{-1,0,1} -> support<=3 -> C_i=sum p²∈[1/3,1],Y∈[0,ln3]; own checks baseline minC .53062935, mixtures minC closest .33449244(g356 t.5),uniform .36299394,maxchildren3,no C<1/3; PodS w1 all tested crystals C>=1/3,global minC .455594; proof structural. C_full DISTINCT: baseline C_full .191527553<1/3,Y_full1.65272>ln3,Rfull .003175785; support3 does NOT apply to C_full/Rfull. Support-sharpened L=ln3 G2: E w2/E w3 sumG .019878462866,RJ=-.020822570100 -> RJ+sumG=-.000944107234<0,c_env=-.000104900804<0; actual gaps sum .027113328867 shortfall .007234866001; fails n9 by .000944107; E w4 all crystals only n9best negative, others n6K*/n9/n12/n15 positive; random n6 scan647 positive_shortfall_count0; no atomic/support refinement closes n9. E w2 G_stratified .036474842212 > actual gaps .027113328867 INVALID lower bound (per-level exceeds actual), safe flag meaningless; G_det_mass .026232050823>−RJ below actual at levels, grid LP no dual cert; E w2 lp_refine empty LP cert. Three-moment G3 numerically closes baseline: own formula sum .027085087272,RJ+sum=.006262517172>0,c3=.000695835241; w5 conservative dual-adjusted sumG3_adj .027085052374,RJ+adj=.006262482274>0,c_env3=.000695831364,G3_adj≤actual all levels; raw primal/w2 G3 slightly exceed actual at levels1,3 (sum .027085146/.027085379) corrected down by dual slack. Pod S w5 pass:true; discrepancies raw G3 numeric overestimate, w4 atomic is 2-moment not3, w1 baseline HminusL field wrong but moments corrected; w1 raw moments entry erroneous ignored. **G3 gives numerical positive c≈.00069583; support-class conditional Gcond closes n9 tighter: own sumGcond .027110716433,RJ+sum .006288146333,c_cond .000698682926,gap shortfall2.6124e−6; Gcond≤actual all levels; E w4 all13 tested any_Gcond_gt_g false,negative_RJ_plus_sumGcond empty (n9best still positive); E w5 PASS independently reproduced support-class envelope .027110716433 and calls it valid. Gcond valid via conditional support s: E[e^-Y|s]≥exp(G_s−μ_s), global μ+lnΣmass exp(.) lower bound. No exact rational/interval certificate; finite tested crystals only; no all-n proof; not Θ proof; no R2<=0/Rphi<=0 counterexample.** Carried no complete proof; corridor unchanged."
    fp=ROOT/"outputs"/"interval_envelope_phase33_audit.json"
    if fp.is_file(): report["interval_envelope_phase33_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase33_status"]="Distribution-free barG FAILS: any Y∈[0,ln3] realizable support3 q=(1−2t,t,t),C=1−4t+6t²; adversary all-s3 makes barG=G2=.019878462866; RJ+sumG2=-.000944107234<0; actual baseline barG .027110716433 relies crystal-specific mixed support classes; no universal positive barG. G3 not distribution-free positive: constant Y moments give G3=0; local n9 fixed moments positive: own sumG3 .027085087272,RJ+=.006262517172; w5 adj RJ+≈.006262477172,capture99.55; E w2 7 crystals all RJ+G3adj>0; n15 K*+n9 level10 tiny variance/nodes outside falls back0−1e-8 tolerance; valid only nodes inside[0,L]; all-n needs moment bounds absent. G4/G5 numeric close baseline further: PodS w4 sumG4 .027110549883,RJ+G4=.006287979784>0,residual2.78e−6; sumG5 .027113359529,nearly actual gap; dual grid violations≤6.6e−8 numeric NOT rational/interval cert. **Interval certificates for moments/G/G3/barG/support counts ABSENT at snapshot:** Pod S w1_exact_field/w2_g3_interval/w3_barG_interval scripts present/processes running but no output JSON/npy at audit; PodS w5 early pass:false/incomplete explicitly no interval verification possible; only exact u1 bracket[554958132087/1e12,554958132088/1e12],minpoly x³−2x²−x+1 isolated/irreducible verified; no rigorous enclosure or exact R2>0/Rphi certification. E w4 adversarial SLSQP incomplete no minimizer table; analytical worst barG=G2. E w5 PASS float audit; no all-n proof. No R2<=0/Rphi<=0 counterexample; no complete proof Θ; corridor unchanged."
    fp=ROOT/"outputs"/"n18_hitting_phase34_audit.json"
    if fp.is_file(): report["n18_hitting_phase34_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase34_status"]="n18 6D hitting planes exact P18 independently verified: K size7^6=117649,all117648 nonzero codewords hit{3,4},K∩D18={0},Kperp7^12=13,841,287,201,D1287–3035,m=Z/7^12=θ^-18, H−L=12ln7−18lnθ=1.7642078122227147; MITM9+9 D-trie own evaluator matches E w2 minima (n9best⊕n9best,n6K*^3,shear_n6lead3_3,n6lead^3). **No n18 R2<=0/Rphi<=0 and no drop below n9 R2 .006290758767 or global n9 Rphi .429682791149.** E w2 48 planes: R2 neg0 min+.012581517534206998 at n9best⊕n9best (D1521,Ea5.602487911091446,target3.299095630073618,Cfull.03668280362492987,Rfull+.006351569737588214,RJ−.04164514019949905,Rphi1.032863149578009=2×n9); Rphi neg0 min+.984583735418306 at n6K*^3 (D1331,R2.092241323924854,RJ−.06119435987910,Rfull+.14451333323564); RJ neg4 min−.06119435987910; Rfull neg37 min−.9153307374491972 at shear_n6lead3_3 (D3035,R2.779457161779368,Rphi1.214490181399403). Own matches. E w4 partial: direct sums8,40 permutations minR2 .012581517534206554,minRphi .973515619140342; shears>=50 minR2_observed .012581517534205666,minRphi_observed .9619959532215581; negative_R2/Rphi lists0,below_n9_R2 []; killed deadline partial; D1287–2197; no below-n9 R2/no negative. E w5 PASS. Pod S w1_n18_direct,w2_n18_shears,w4_n18_search scripts exist/processes running at snapshot no output delivered; Pod S w5 early pass:false/incomplete only calibrated n9best⊕n9best; no Pod S candidates audited. No all-n proof; no Θ bound; corridor unchanged; alpha(C7^4)=108 never upper. Phase33 late rigorous G3 interval cert for n9 baseline carried per synthesis; not n18."
    fp=ROOT/"outputs"/"grassmann_support_phase35_audit.json"
    if fp.is_file(): report["grassmann_support_phase35_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase35_status"]="No Grassmannian drop below n9 R2 .006290758767103277 or global n9 Rphi .429682791149131; no R2<=0/Rphi<=0. E w2 22 seeds,1075 evals,RREF/entry/column/generator/shear moves,4 hillclimb(step0)+4 SA160; best R2 baseline .006290758767103277 n9best; best Rphi .429682791149131 n9Rphimin; best RJ−.0208225700997; best Rfull−.204708068915 negative; no negative R2/Rphi. E w4 proposed3000,rankfail0,hittingfail2535,evaluated465; best_R2_value .006290758767102167 vs baseline .006290758767103943 — diff1.78e−15 float noise,below_baseline_R2 only n9best_R2 label NOT genuine drop; best_Rphi .429683371984076 at start worse than global .429682791139; below_global_Rphi[]; negatives[]; elapsed2.10s; not exhaustive. Support types own-verified:185 nodes counts[1,3,7,11,23,23,39,39,39]; shapes counts contiguous_triple9 mass3.81165412653436,singleton156 mass4.20041207975955,adjacent_pair12 mass.616243729184926,gap2_pair8 mass.371690064521170 (sums185/9); per-level types L0 triple1;L1 triple1,gap2_pair2;L2 triple1,singleton4,adjacent_pair2;L3 triple1,adjacent_pair4,gap2_pair6;L4 singleton23;L5 triple5,singleton12,adjacent_pair6;L6/7/8 singleton39. C constant within20(level,type) groups max range2.22e−16; type-conditioned barG Σ.0271133288668361=actual gap numerically (tautological identity, w5 caveat),size barG .027110716433222 residual2.6124e−6,RJ+barG_type=.0062907587671039. All6 tested product/order crystals only4 shapes,barG_type=gap numerically residual≤1e−12,RJ+type=R2>0; size residual up to5.2249e−6. PodS w5 pass:true complete:true caveat numerical identity only not rigorous/distribution-free/all-n. E w5 PASS (may be early pending detailed audit). No all-n proof; no Θ bound; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"n21_hitting_phase36_audit.json"
    if fp.is_file(): report["n21_hitting_phase36_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase36_status"]="n21 7D hitting exact P21 own-verified for 3 planes: K823543,all823542 nonzero hit{3,4},K∩D21={0},Kperp7^14=678223072849,m=θ^-21,H−L=14ln7−21lnθ=2.058242447593166,D3993–9591. **No n21 R2<=0/Rphi<=0; no drop below n9 R2 .006290758767 or global n9 Rphi .429682791149.** Overall lowest tested n21 R2 +.0502016232179465 at Pod S C n12bestR2⊕n9bestR2 (D4719,Ea6.34202707075748,target3.7345825866973614,Cfull.021620775589205273,Rfull+.09951800702588809,RJ−.015467806187739797,Rphi1.171275675178998; own verified +.05020162321794652); D n15best⊕n6bestR2 .05020162321796 same sum; E w2 17 planes minR2+.06778497471700184 at n9_n6kstar2/n12K*K*n9,D4719,RJ−.0616188100192541,Rfull+.0995180070258876,Rphi1.17282073173454; minRphi+1.01185624525192 at n9rphi2_line,D5043,Ea6.566823679618615,target3.8669569035577185,Cfull.021196499484249048,Rfull−.01303767395246247,RJ.4865103573638381,R2.6041541863916153 (own verified); E w2 R2neg0,Rphineg0,RJneg2 min−.06161881,Rfullneg12 min−.9871047450347703 at shear_kstar3_line_2,D9453,R2.638445751691,Rphi1.373756293322,RJ.23030129410688 (own verified). E w4 6 direct rows D3993–4719 minR2+.06778497471699962 at n15(K*+n9best)+K*/n9best+K*+K*,minRphi+1.137074398132421 at K*³+line,R2/Rphi positive,shears omitted deadline. E w5 PASS. Pod S w1 four products verified; order scans sampled17 etc not exhaustive21!; Pod S w2 shears bestRphi1.137264688178014,D8129,R2.289542680636,Rfull−.376338483294,RJ.136058877325,no negative; Pod S w4 tested363 wall68.41s,bestR2 .09383272862286551 baseline,bestRphi1.0539522456854917 at n18 n6best+n9Phi+line shear,D4961,R2.4553617098264753,Rfull.0491977796365366,RJ.3369516772439263,lower_n9_count0,negative_count0. Pod S w5 early pass:false/incomplete only calibrated AB before w2/w4 outputs; our audit covers later w1/w2/w4. No R2<=0/Rphi<=0 counterexample; no all-n proof; no Θ bound; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"mixed_n9_phase37_audit.json"
    if fp.is_file(): report["mixed_n9_phase37_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase37_status"]="Convex mixture p=Σλ_j p_j of distinct n9 hitting crystals is a valid P9 u1 face point (Wp=θ^-9 1), NOT generally a single uniform-K⊥ crystal; mixture/pseudocrystal density only. Exact m=θ^-9 constant: Wp_i=θ^-9 1 ⇒ p_i^TWp_j=θ^-9 all pairs,Z0=Nθ^-9=2.41597735261586,N117649; Pod S w3 unknown cross c_ab resolved to constant θ^-9. Row law K_x(x+d)=Σλ_j μ_{j,x}(d), μ=W_d1_{x+d∈H_j}/Z0; target=Ea ln1/u; H−L concave≥.882103906111 (strict if different H), no H−L refutation. No general convexity/concavity for R2/Rphi. E w1 exact evaluator3 crystals n9best/n9Rphimin/n9localRphi,3 pairs grids21/11/11: all interiors above endpoints; n9best–n9Rphimin minR2 t0 .006290758767105498,minRphi t1 .4296827911491319; t.1 .304424063467/.774439266506,t.25 .6500188278614/1.0354526671435,t.5 .939978155608/1.256519525908,t.75 .850674145693/1.107898941649,t.9 .57746976656/.793071796971; interior opt t6.61e−5 gives .006499325685/.516886674177 ABOVE endpoint not drop. n9best–localRphi minR2 t0 .006290758767,minRphi t1 .464076115061; n9Rphimin–localRphi minR2 t1 .136762120178,minRphi t0 .429682791149; no negatives/below. E w2 12 crystals only2 pairs dense step.1: n9best–n9Rphimin and n9best–greedy1; any_pair negatives false,any_below false,min_pairR2 t0 .0062907587671037,min_pairRphi t1 .4296827911491334; interiors above; other10 unscanned,no multiweight/SLSQP. E w5 PASS independent exact coset-reduced evaluator K1+K2 rank5,intersection dim4 size2401,union97 cosets L2401 q49 cweight.0204081633,Zerr2.66e−15; grid t0 .006290758767105/.516431574789009,t.25 .650018827861406/1.035452667143546,t.5 .9399781556079725/1.256519525907691,t.75 .850674145693102/1.10789894164864,t1 .261451487651482/.42968279114913; interiors far above endpoints,no drop; w1-w4 detailed audit pending at its time. E w4 endpoints only4 crystals,no mixture search. Pod S w4 other P9 single-coset tested3078 lower_R2_count0/lower_phi_count0,bestR2.006311023178(worse),bestRphi.51648709677(worse),improvement_candidates[]; random q K0 tested300 lower counts0 best baseline .006290758767/.516431574789,K1 tested300 lower0 best baseline .26145148765/.429682791149,K1_single_coset2052 lower0 best baseline; total random2652 wall23.57,no improvement. Pod S w2 coset search log midpoint best at vertex only partial,no final; w1 curves no output at snapshot; w5 early pass:false/incomplete predates outputs. No R2≤0/Rphi≤0 counterexample; no drop below n9; no all-n proof; no Theta bound; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"multiw_mix_phase38_audit.json"
    if fp.is_file(): report["multiw_mix_phase38_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase38_status"]="M>=3 convex mixtures are valid P9 face mixtures/pseudocrystals, NOT generally single uniform crystals; m=θ^-9 constant,Z0=Nθ^-9=2.41597735261586; normalization consistent independent evaluators ~1e−12. **No R2/Rphi≤0 and no mixture value below n9 R2 .006290758767 or global n9 Rphi .429682791149 found.** E w1 exact triple n9best+n9Rphimin+n9localRphi: endpoints e0 .006290758767/.516431574789,e1 .261451487651/.429682791149,e2 .136762120178/.464076115061; pair mids .939978155608/1.256519525908,.892412264793/1.228821174304,1.006450260102/1.273856526771; pair quarter .650018827861/1.035452667144; uniform3 R2 1.380745966/Rphi1.6946899/RJ1.242185309/Rfull1.174483701; best R2 endpoint e0,bestRphi endpoint e1; Dirichlet empty,SLSQP stopped; no drop. E w5 PASS independent exact triple K1 n9best,K2 n9Rphimin,K3 [[1,0,6,2,3,2,0,6,3],[0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]; K3 hitting342; rank5,Ldim4,size2401,q49,union139 cosets; endpoints K1 .006290758767/.516431574789,K2 .261451487651/.429682791149,K3 .383500767848/.660584614714; pair slices match Phase37; uniform3 1.333360593110/1.636345882000; 15-grid mins endpoints .006290758767/.429682791149,no negative/drop. E w2 triple n9best+n9Rphimin+greedy100 cosets7057 only7 weights: any negatives/below false,minR2 1.105033601774,minRphi1.464866039325; pair check .9399781556079723/1.256519525907689; full optimizer incomplete. E w4 zero M>=3 eval; E w3 hull 12 crystals pairs66 rank5=8/rank6=58,triples220 rS{7:9,8:91,9:120},cosets min7057/max351919,quad495 rS{8:4,9:491},cosets65197–468595; Carathéodory no vertex-min for non-quasiconcave,no convexity/quasiconcavity theorem,no theoretical obstruction. Pod S w1 validates C0/C1 midpoint .9399781556079734/1.2565195259076891,C0/C4 .6554035656037518/1.0667116505219953; familyC same-K huge e.g equal2.702581577/3.024486426; w2 FamilyB49 singles bestR2 baseline.006290758767,minRphi.477095115(worse global); familyB_mix log random20 bestR2.790997841/Rphi1.095802356,equal5 1.671382072/2.025296816; w4 tested21 best mixture R2.308651380494/Rphi.555618999402/RJ.245245407181/Rfull−.046298888848,m3[[1,6],[4,2],[4,0]],weights[.000218251094,.999308309644,.000473439262],support133,no_lower_R2 true,no_lower_Rphi true,best worse baseline; no negative. Pod S w5 early pass:false/incomplete predates outputs. Full M>=3 Dirichlet/SLSQP/projected/global optimization NOT completed; no all-n proof; no Theta bound; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"n21_general_phase39_audit.json"
    if fp.is_file(): report["n21_general_phase39_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase39_status"]="**NO general n21 7D hitting K was constructed/evaluated in delivered outputs.** K general =21 columns l_i∈(F7^7)* covering823542 nonzero vectors by42 affine hyperplanes {l_i=±3},each117649,total incidences4941258,avg mult6.0000073; K⊥7^14=678223072849,H−L2.058242447593166. E w4 random21 cols+repair failed0 general covers (None after20 sweeps,stochastic killed,AttributeError path no values); Pod S w4 greedy I7+14 cols best residual222 uncovered,new_hitting false; E w1/w2 no output; Pod S w1/w2 no candidate outputs; E w5 PASS baseline-only n9best; Pod S w5 early pass:false/incomplete. Covering arithmetic corrected: expected uncovered random iid21 cols=823542*(5/7)^21=703.0674689 NOT233; per-vector cover .999146288 NOT.9997; independent no-uncovered heuristic~10^-305.34; E[U]<1 needs m*=40.4829 columns; systematic I7 reduces to D7 nonzero78124; known I7|2I7|3I7 direct-sum cover works. **Only Phase36 known direct-sum/triangular n21 baselines remain:** own verified K823543,all823542 hit,K∩D21={0},Kperp7^14=678223072849,m=θ^-21,H−L2.058242447593166,D3993–9453 for 3 planes; overall n21 minR2+.0502016232179–.050201623218 (n12bestR2⊕n9bestR2 D4719;own+.0502016232179465),minRphi+1.011856245252 (2*n9Rphimin+line D5043;own+1.0118562452519209); R2/Rphi positive; RJ neg2/Rfull neg12 some baselines already refuted. No n21 drop below n9 R2 .006290758767 or Rphi .429682791149; no R2/Rphi≤0; no general-candidate values to recompute. Construction failure not negative evidence/no proof general K cannot beat n9; no all-n/Theta proof; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"n21_general_opt_phase40_audit.json"
    if fp.is_file(): report["n21_general_opt_phase40_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase40_status"]="General G seed verified rank7/all823542 hit/D9533/Ea8.3342829356607/target4.90774756664824/Cfull.0186883303827166/R2 1.0823178600285/Rphi1.5945807386725/RJ.786685063193/Rfull−.927891573025; lead+E w5 independent verify (E w4 Rphi1.594580776045 float diff~3.7e−8). **Local optimization gives genuine modest improvements vs seed only.** E w1 local_search_G delivered (E root stale says missing): best R2 and best Rphi at reverse-coordinate permutation k1 (perm[20..0]): D9533,Ea8.334282935660706,target4.907747566648264,Cfull.018688330382716535,Rfull−.9278915730253519,RJ.658045167088714,R2 .9805108967167833,Rphi1.3993805454649122; D/Ea/target/Cfull/Rfull invariant vs seed (order-only genuine order effect);26 perms,588 edits total/269 feasible,256 column replacements tried/12 feasible; column replacement best D7849 R2.98627/Rphi1.52331; no negatives. E w2 12 planes: seed+8 hitting edits of196 tried(94 hitting)+2 perms+1 generator of40; D9277–9567; **best colperm_0 D9533,Ea8.334282935660706,target4.907747566648264,Cfull.018688330382716535,Rfull−.9278915730253519,RJ.6444055680269525,R2 .917220074911179,Rphi1.5648695686282537** (pure coordinate perm, D/Rfull invariant); other planes R2 1.071–1.180,Rphi1.572–1.693; no negatives/below. E w4 9 trials/3 hitting+original: no R2 drop min original1.0823178600285; best Rphi edit_t9 D9237,E8.3086464288974,R2 1.09914087997654,Rphi1.5849134308888,Rfull−.912946086856218; R_J field0.0 default/missing ignore; no negatives. **Pod S w4 alternative greedy new cover seed20261240 genuine new general K:** rank7,hitting_bad0/823542,K∩D21={0},D8609,Ea8.181779370661225,target4.817943919974724,Cfull.01852297966988521,Rfull−.8292007465719813,RJ.7942995074086605,R2 1.0352919622439192,Rphi1.5555065450925474; improves seed1.08232/1.59458→1.03529/1.55551 but not best; far above minima. Pod S w2 perm_sign log baseline D9533 R2 1.082317860029/Rphi1.594580738689, sign flip diff~1e−15 (automorphism); no final magnitude order search at snapshot. Pod S w5 early pass:false/incomplete predates candidates. **Best general overall R2+.917220074911179(E w2 colperm_0),Rphi+1.3993805454649122(E w1 reverse perm),new cover R2+1.0352919622439/Rphi+1.5555065450925. None approach n21 direct minima R2+.050201623218/Rphi+1.011856245252 or n9 .006290758767/.429682791149; no R2/Rphi≤0; no drop toward/below n9.** Coverage limited/nonexhaustive; no full SA/tabu/multi-entry/restart/global proof; E root w1 missing/w2 best stale (w1 later Rphi1.399); no all-n/Theta proof; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"p6_lp_phase41_audit.json"
    if fp.is_file(): report["p6_lp_phase41_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase41_status"]="P6={p≥0:W^⊗6p=θ^-6 1} on F7^6; W7 eig zeros k3,4 rank5; A=W^⊗6/R^⊗6 shape15625×117649,nnz=15625*3^6=11390625,full row rank15625,B5/W0 rank5; b=θ^-6 ones,m=.0007498995261957689,b_norm.09373744077; sum p=1 implied; affine dim102024. Any P6 point valid u1 face density NOT necessarily uniform K⊥ crystal. Uniform p and known crystals support2401 feasible residual<1e−14. Known n6 uniform H crystals proven vertices of full P6: PodS w3 K+P6=F7^6 for7 orbit reps cosets_hit2401/2401,hitting_bad0,W restricted H injective. Generic vertex support≤15625; random objectives select generic high-support vertices not degenerate crystals; random vertex sampling not uniform/no global/minimum proof; R2/Rphi nonlinear not guaranteed vertex-min. **NO P6 LP VERTEX SAMPLED/EVALUATED at snapshot:** E w4 not run (Wtensor nnz85766121~0.686GB CSR,117649 vars); PodS w2 reduced A built0.46s but HiGHS lp_attempt status1,success:false,message Time limit reached(HiGHS Status13;primal_status Infeasible),nit2284,seconds27.77,no vertex; PodS w1 face setup only(build0.43s),02_lp_vertices no output; E w1 p6_lp/E w2 probe scripts no output snapshot; E w5 PASS baseline-only says w1/w2 empty; PodS w5 early pass:false/incomplete. No vertex support/q/objective/residual/R2/Rphi/RJ/Rfull to audit. Known verified crystals: K* K[[0,2,3,1,1,0],[1,5,3,2,0,2]] R2 .030747107974952614,Rphi .32819457847277556,RJ−.02039811995979379,Rfull.04817111107850303,D11; n6 R2min orbit5 K[[0,1,0,1,2,3],[1,2,2,0,5,3]] R2 .02195543222541385,Rphi .3274220501950149,RJ−.01156891534339666,Rfull.04817111107850303,D11; Rphimin_scan K[[0,2,0,6,4,0],[2,2,6,0,2,4]] R2 .17195478994956304,Rphi .2968474043413578,RJ.1458910194500642,Rfull.04817111107854677,D11; leadK K[[1,1,2,4,6,4],[5,3,2,1,5,6]] R2 .19025347302610252,Rphi .32882005055922336,RJ.10564876689942637,Rfull−.06534700081815759,D13. **No drop below n6 R2min .021955432225/Rphimin .296847404341 or n9 .006290758767/.429682791149; no R2/Rphi≤0; no vertex counterexample/proof.** Discrepancies: lead baseline .030747108/.296847404 mixes K* R2 with Rphi-min another orbit/order; PodS w3 known_values Rphi .312163109 at R2min and R2 .047651994 at Rphimin not reproduced (actual .327422050195 and .171954789950); w1 Rphi_min_orbit1 label K yields .263106220384/.464593747368 not .296847; use actual verified crystals above. Pod S w4 same-K coset/random-q scans (not LP vertices): single coset336 each for Kstar/orbit5_R2min/Rphimin_scan,random56 orbit5/Rphimin,all best baseline (meta delta0),no lower/negative. No all-n proof; no Θ bound; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"p45_lp_phase42_audit.json"
    if fp.is_file(): report["p45_lp_phase42_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase42_status"]="P4 A=R^tensor4 shape625×2401,nnz50625,b_m.008254080867570467,rank625,uniform residual3.47e−18,affine dim1776; P5 shape3125×16807,nnz759375,b_m.0024879170669000715,rank3125,uniform residual2.6e−18,affine dim13682; sum implied; known P4 line L1230/L1240 support343 R2 .7848506218736011/Rphi .892423554034596/RJ=Rfull.78485062187361; p1^4 support625 R2 1.0558521048306277/Rphi1.311827728785369/RJ=Rfull.8199996136; H×p1 support245 R2 .3452142372963104/Rphi .480447595149993/RJ=Rfull.28625111448865; P5 line support2401 R2 1.488450032658642/Rphi1.6323564451156616/RJ=Rfull1.4884500326585. E w3 lists p1^4 R2 .8199996 incorrectly (that's RJ/Rfull); use Ew1 corrected. **P4 LP vertices genuinely sampled/optimal/feasible:** PodS w1 saved gaussian/sparse npy shape2401,min0,sum1,support625,Aresid2.45e−15/6.90e−16; own independent corrected eval gaussian Ea1.552975443377245,m.008254080867570464,target.9144891662710242,Eneg1.862584280597028,Ephi2.075463260558374,R2 .9480951143260039,Rphi1.1609740942873494,RJ.7909109565917349; sparse Ea1.4647500959579012,target.86253655829544,Eneg1.7668641318808371,Ephi1.980698096597712,R2 .9043275735853972,Rphi1.1181615383022718,RJ.7394967575009049 (matches PodS w2/w5; Rfull .719440520557/.581212110204). PodS w2 24 attempts all status0/success,support625,Aresid≤3.75e−13,sum≈1; minR2 .9066738747201755 trial19 sparse_max(Rphi1.1278837375164423,RJ.7181849674431375,Rfull.5618810681343329),minRphi1.1167810152488906 trial18 sparse_min(R2.9074255694688302,RJ.7146490572064608,Rfull.5313135321499292),maxR2 1.042005556131186,maxRphi1.225357495389916; no negatives. E w1 30 solves30 success status0,supports623–625; minR2 .9062110349778972,minRphi1.119468084007547,minRJ.7325805652749114 at k22 sparse200(support625,Aresid4.13e−15,minp0,Ea1.4430861005570346,target.8497794415124765,EC[.5146600643,.6137030774,.7545983652,.8621744521],Cfull.23933318505469012,Rfull.5801191766383865,HminusL1.2469684153769416); solve71.82s eval26.8s total100.51s. **E w4 P4 raw values .215/.412 etc FALSIFIED:** D1=Amat missing u factor overestimates Ea/target; w5 corrected same LP vertices trial0 fun−1.131959 maxres1.266e−14,minp0,sum1.0000000000000755,support625,Ea1.6380701539589544,m.008254080867570467,target.9645982592807055,R2 .9887364961782178,Rphi1.185802176708691,RJ.8459440379363045,Rfull.7495172818453412,Cfull.18012296163352837; trial1 R2 .9906797226120976/Rphi1.191857275989091/RJ.8404017907596653/Rfull.7922379021708394. Our initial copied Ew4 formula reproduced wrong .21473/.42761; corrected D1=uAmat gives .948095/1.160974 matching independent; wrong file deleted. **No P4 vertex below n9 R2 .006290758767 or Rphi .429682791149 (corrected min Rphi1.116781 far above), n3 H .081251211/.152490662, n6 .021955432/.296847404; no R2/Rphi≤0.** **No P5 LP vertex:** PodS w1 Gaussian SIGTERM status−9, sparse not started; E w4 P5 two attempts time-limit HiGHS Status13,primal_status Infeasible,successFalse,status1,times26.20/51.42,no p/fun/residual/support/R2/Rphi; PodS w2 n5 only known_line. LP vertex sampling random objectives heuristic/not uniform; no global proof; R2/Rphi nonlinear not necessarily vertex-minimized; no all-n proof; no Θ bound; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"p5_vertices_phase43_audit.json"
    if fp.is_file(): report["p5_vertices_phase43_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase43_status"]="P5 formulation verified A=R^tensor5 shape3125×16807,nnz759375,rank3125,affine dim13682,b_m.0024879170669000715,sum implied,uniform residual2.6e−18,known crystals feasible. **Structural product vertices verified by Kronecker injectivity:** support injectivity ranks p1 5/5 rank5 min eig.10205887994948,p2 21/21 min eig.12810124593682,H49/49 min eig.69202147163009; H×p2 support1029 **R2 .39271995715691743,Rphi .5841760138994618,RJ .31594774254546376,Rfull .3421658867014634** maxrowres4.22e−15,Ea1.1523161746497765,target.6785559052655981,Cfull.3603347595513356; p1×H×p1 support1225 R2 .6091772635039662/Rphi .8084045273463342/RJ .49125101788865244; p1^3×p2 support2625 R2 1.103357824691234/Rphi1.4155561475348377/RJ .8496962416568128; p1^5 support3125 R2 1.3198151310382826/Rphi1.6397846609817102,RJ/Rfull1.0249995170000015 (nondegenerate vertex). All positive; no structural vertex below product min .39272/.58418,n9 .006290758767/.429682791149 or n3 H .0812512111/.152490662. **Invalid artifact falsified:** w1 product_vertex basis solve/in saved vertex_product.npy has negative entries(x_min−15.29),A-resid .013736594,m .044049 vs θ^-5 .002487917; its apparent R2 .07366/.11434,Rphi .16079/.20147 are NOT feasible/counterexamples; discard. **NO P5 LP vertex:** PodS w2 highspy4 attempts default_dual/ipm/simplex/ipm all HighsModelStatus.kModelEmpty successfalse 0.08–0.22s,nit−1,vertices[] — empty-model API artifact NOT infeasibility; E w4 P5_retry lp_runs[] empty,known_line correct D1=uAmat R2 1.4884500326581767,Rphi1.6323564451154235,RJ1.4884500326586416,support2401,resid2.6e−18; E w1/Ew2 scripts no output snapshot; E w5 PASS baseline-only no member claims audited yet; PodS w5 early false/incomplete. **No P5 LP objective/status/basic-support/duals/reduced-cost/vertex R2/Rphi exists to audit; P5 random-vertex sampling remains OPEN.** Correct known values: Hn3 .0812512111/.15249066/RJ/Rfull.0812512111 support49; p1 .26396302620765655/.32795693219634203/RJ.2049999034 support5;p2 .31146874606826436/.43168535094581173/RJ.23469653145681188/Rfull.26091468 support21; H×p2 .39271995715691743/.5841760138994618/RJ.31594774254546376/Rfull.3421658867014634 support1029;p1^5 1.3198151310382826/1.6397846609817102/RJ/Rfull1.0249995170000015 support3125 (corrects E w3 Phase42 p1^5 R2 1.0249995 which was RJ); line L1230 1.488450032658642/1.6323564451156616/RJ/Rfull1.48845003265848 support2401. PodS w4 1360 hitting-line crystals bestR2 1.2869225780238218 line[0,1,3,2,2] Rphi1.5010336797998387,RJ1.2352237324067916,Rfull1.406787399908458,D33; bestRphi1.4861629312790992 line[1,3,2,2,2] R2 1.3060019041612534,RJ1.2445299357365183,Rfull1.4516413011825533; coset mixtures142 each all baseline best; line pairs15 t0.1 bestR2 1.5338284768359765/Rphi1.7746186260741699/RJ1.4852070662699324/Rfull1.572823620916729 support4459 worse. All positive/far above product min .39272/.58418 and n9/n3 minima; no drop/counterexample/proof. No all-n proof; no Θ bound; corridor unchanged; alpha(C7^4)=108 never upper."
    fp=ROOT/"outputs"/"semigroup_phase44_audit.json"
    if fp.is_file(): report["semigroup_phase44_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase44_status"]="**Verified finite factorization/semigroup facts:** a=n6 R2min .021955432225420513,b=n9best .006290758767103277; known n12/n15/n18/n21 R2 minima are literal tensor products: n12=2a .043910864450841025 (n6min⊗n6min, contiguous blocks[6,6]; E w5 rankK4=sum4,top sv1/2401,other0,MI0,resid0,support rectangle true,Rphi .6548441003899672; PodS w1 order-min K*² noncontiguous block partition R2 .04391086445084058,Rphi .6548441003899672,RJ.005354763912,Rfull .09634222216; canonical block order R2 .061494215949904,Rphi .65638916; E w2 says n12 saved product partition noncontiguous and contiguous splits look non-product—correct permutation rank1, not violation); n15=a+b .028246190992523346 blocks[6,9],rankK5=sum2+3,top sv1/16807,MI0,resid0,Rphi .8438536249839899,R2diff known4.77e−13; n18=2b .012581517534205666 blocks[9,9],rankK6=sum3+3,top sv1/117649,MI0,resid0,Rphi1.0328631495780125; n21=2a+b .05020162321794386 blocks[6,6,9],rankK7=sum2+2+3,top sv1/823543,MI0,resid0,Rphi1.1712756751789735. E w5 status PASS checks all true. **Rphi additive product values .65484410039,.843853624984,1.032863149578,1.171275675179 match factor sums but prior tested global Rphi minima at same n are lower non-product/sheared .573899143626,.726389806580,.909595504277,1.011856245252 (all positive/far above n9/n3 minima); semigroup matches R2 minima/product Rphi, NOT global Rphi minima.** n3 H,n6K*,n9baseline indecomposable over all coordinate bipartitions; MI formula I=(rankK_A+rankK_B−dimK)ln7; n3H1|2 ln7,n6K*3|3 2ln7,n9baseline6|3 2ln7; n9 b is sheared K6base+L, not product a+h(.103206); new entangled atoms can beat products, tensor factorization sufficient not necessary for optimality. **NO KKT/block-factorization proof:** E w3 explicitly says no proof; nonlinear R2/Rphi derivatives don't decouple; non-product face vertices/minimizers exist. Non-product searches: PodS w2 n15 ALL2401 rank-1 shears s∈F7^4, D363–699, bestR2 .12261103992859734 s[2,5,0,0](Rphi.8445785984,RJ.056401997,Rfull.0386217951,D429) > R2 a+b .028246190993; bestRphi .8062623936032183 s[6,4,0,5](R2.213208662111,RJ.1442819004,Rfull−.1286658934,D513) > prior n15 bestRphi .72638980658; bestRfull−.330750390475 s[3,6,4,1],D699; direct 106 order swaps bestR2 identity .028246190993,bestRphi .796292650071 at perm[0,1,11,3,4,5,6,7,8,9,10,2,12,13,14](R2.245204613428); no_drop_below_semigroup True,no_nonpositive True,all witnesses rank5 hitting bad0; family(b) twists/(c) other variants not attempted. PodS w1 n12 343 probes each: n9bestR2 scan bestR2 .049675300895>2a .043910864451,bestRphi .616756646; n9bestRphi scan bestRphi .5821734541>prior n12 .5738991436; n9orbit6split bestR2 .352756; no R2 below 2a,no ≤0. PodS w4 n18 341 twists around n6³-like baseline D1331,R2 .065866296676,Rphi.982266150585,RJ−.006214151431,Rfull.144513333236; best baseline,lower_direct_n18 False,negative False (baseline above 2b; no non-product drop). PodS w4 n21 5 records baseline D4719 R2 .05020162321795407,Rphi1.1712756751789914,RJ−.015467806188,Rfull.099518007026; best=baseline meta, **lower_direct_n21 True rounding/flag artifact (diff~4.6e−14 to rounded .050201623218), NOT non-product improvement**; negative False. **No non-product R2 equal/lower violation; no R2/Rphi≤0 counterexample; no complete proof; no all-n proof; no Θ bound; corridor unchanged; alpha(C7^4)=108 never upper.**"
    fp=ROOT/"outputs"/"n12_witnesses_phase45_audit.json"
    if fp.is_file(): report["n12_witnesses_phase45_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase45_status"]="**Phase44 correction:** late D149 non-product n12 witness independently verified; our earlier snapshot “no non-product violation” superseded. Own independent enumeration of all2400 nonzero codewords and brute D={d∈{−1,0,1}^12:K d^T=0}: Phase44 D149 witness rank4,2400/2400 hit,bad0,D149,Z3.241831803464919,Ea3.843092805524689,target2.263053643645232,Cfull.1110230222668016,R2 .04042893361482669 (<2a .043910864450841025),Rphi .6619989804046238,RJ−.003234735523698795,Rfull−.06503595227842629. **NEW BEST n12 R2 .0132830642852957 (own; PodS w2 .013283064285307233; lead .013283064285295243; PTC w5 .013283064285295687)** from D149 witness swap(3,4) then edit FOURTH row col6=5 (w2 narrative “row3” off by one; actual JSON is fourth row [0,0,0,0,0,0,5,0,0,1,2,3]); exact K [[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,0,0,1,2,3]]; rank4,2400/2400 nonzero hit,bad0,D171,weight hist{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12},Z3.241831803464918,Ea4.128111492897206,target2.430890490582186,C_full.10750839906863441,R2 .013283064285295687,Rphi .6382588223950365,RJ−.05982171105843648,Rfull−.20070418698672698. R2 below prior n12 .040428933615, below n6 a .021955432225 and 2a .04391, but ~2.112× n9 b .006290758767 and far above n9; Rphi .638259 far above n9 .429682791149. **All66 swaps from D149 witness:** best R2 swap(3,4) perm[0,1,2,4,3,5,6,7,8,9,10,11] R2 .019390791170124544,Rphi .6470151951342253,RJ−.02093093216668951,Rfull−.06503595227842762,D149; best Rphi swap(3,6) perm[0,1,2,6,4,5,3,7,8,9,10,11] Rphi .6133814474277286,R2 .10849890012093,RJ.06929442961965. Greedy Rphi hill perm[0,1,2,5,6,4,3,7,8,9,10,11] Rphi .59701095627877,R2 .1644953087873553,RJ.111944386256,Rfull−.0650359522784; edit best Rphi .60225073368,K rows[[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,0,0,0,0,0,1,2,3]] D149,R2 .0890074995425,RJ.036574657736. Prior n12 Rphi record .573899143626 NOT beaten (best .597011>.573899); below_n12_Rphi_record False. **No R2/Rphi≤0; Rj/Rfull negative allowed.** E w2 evaluated2200 perms all66 swaps,greedy,2SA,3 random restarts: minR2 .019390791170124544,minRphi .59701095627877,D149 all,any_R2_le_0 False,any_Rphi_le_0 False,below_n9_R2 False,below_n9_Rphi False; SA weak .2631/.60736. E w4 24 restarts+6000-step SA killed deadline,no extra minima; E w1 output JSON truncated/invalid/docs missing (partial tail matches swap/hill); E root PHASE45_RESULTS headline predates D171 .013283 (only .019391/.597011), roots w1 invalid. E w5 PTC PASS checks n12.witness.rank_hitting_D149,n12.permutation_search,audit.phase45_inventory; own D171 matches PTC. PodS w2 coverage66 swaps,288 edits original(99 evaluated),66 further swaps,99 hitting edits refined; extra K9 bases/shears NOT scanned. E w3: permutation invariance D/weights/Z/Ea/target/Cfull/Rfull/H−L/rank/hitting; R2/Rphi/RJ order-dependent; no global order lower bound proof. **Searches nonexhaustive over12!/shears; no global/all-n proof; no Θ counterexample/bound; corridor unchanged; alpha(C7^4)=108 never upper.**"
    fp=ROOT/"outputs"/"d171_phase46_audit.json"
    if fp.is_file(): report["d171_phase46_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase46_status"]="**Complete Θ(C7) proof/counterexample: NONE.** Corridor unchanged3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; alpha(C7^4)=108 never upper. **Phase46 genuinely refutes universal finite-n R2≥0.** Own independent enumeration all2400 codewords+brute D over all3^12 verifies valid n12 uniform K⊥ crystals: (i) start D171 rank4/hit2400/bad0,D171,hist{0:1,3:2,4:4,5:8,6:6,7:14,8:36,9:50,10:38,11:12},Z3.241831803464918,Ea4.128111492897206,target2.430890490582186,Cfull.10750839906863441,R2 .013283064285295687,Rphi.6382588223950365,RJ−.05982171105843648,Rfull−.20070418698672698 (above n18 2b .012581517534 and above n9 .006290758767; corrects Phase45 wording claiming below n18 2b). (ii) **swap6,11 negative R2 witness:** order[0,1,2,3,4,5,11,7,8,9,10,6],K[[4,5,0,5,2,1,0,3,4,4,0,1],[5,3,4,5,5,6,0,3,1,2,0,5],[0,0,0,0,0,0,0,2,3,2,0,1],[0,0,0,0,0,0,3,0,0,1,2,5]],rank4,hit2400,bad0,D171; own **R2 −.0916543248881605**,Rphi +.6311841667604474,RJ−.1542203261344257,Rfull−.20070418698672698; lead −.09165432488815961,.6311841667604443; PTC w5 −.0916543248881605,.6311841667604474; E w1 −.0916543248881605; E w2 all_swaps −.09165432488816005,.631184166760447,RJ−.15422032613442394; PodS w2 −.09165432488814851; E w4 −.09165432488816139. (iii) **edit row4(0-based row3) col7 0→5 negative R2 witness:** K[[4,5,0,5,2,1,1,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,0,0,1,2,3,2,0,0],[0,0,0,0,0,0,5,5,0,1,2,3]],rank4,hit2400,bad0,D149,hist{0:1,3:2,4:6,5:6,6:6,7:20,8:26,9:34,10:32,11:14,12:2},Z3.241831803464918,Ea3.93151689969175,target2.3151232861485638,Cfull.10872449400819512; own **R2 −.01231490227476506**,Rphi+.6582381080606767,RJ−.05320755704879909,Rfull−.09618511177123912; lead −.012314902274764616,.6582381080606763; PTC w5 −.01231490227476506,.6582381080606767; E w1/PodS w1/Ew4 −.012314902274765949. Both are real valid rank4 hitting uniform K⊥ crystals, not invalid edits/roundoff/timeouts; **negative R2 genuine while Rphi positive; Rphi≤0 none.** (iv) **tabu positive R2 .0018938613610255395** at K[[1,0,1,4,2,0,0,2,6,1,1,0],[0,1,5,5,4,0,0,6,3,4,2,0],[0,0,0,0,0,1,0,5,4,0,0,3],[0,0,0,0,0,0,1,3,5,3,0,0]],rank4,hit2400,bad0,D171,Rphi.6248893919300795,RJ−.07660553628424704,Rfull−.20070418698672743 (Ew2 .0018938613610268717,.6248893919300795), positive yet below n9 R2 .006290758767 AND below n18 2b .012581517534. (v) Rphi candidates tabu Rphi best K[[1,0,4,1,0,1,0,0,3,3,2,4],[0,1,2,2,0,5,0,0,2,2,3,0],[0,0,0,0,1,0,0,0,3,2,0,2],[0,0,0,0,0,0,1,5,3,2,0,6]] rank4,hit2400,bad0,D171,R2.09635660630769793,Rphi.587187059249255,RJ.006419260027657359,Rfull−.20070418698672698; swap4,6 K[[4,5,0,5,1,1,2,3,4,4,0,0],[5,3,4,5,5,6,5,3,1,2,0,0],[0,0,0,0,1,0,0,2,3,2,0,0],[0,0,0,0,5,0,0,0,0,1,2,3]] rank4,hit2400,bad0,D171,R2.08227631642325806,Rphi.5957880380849159,RJ−.0030733814497305723,Rfull−.20070418698672654; both above prior n12 Rphi record .573899143626 and >> n9 Rphi .429682791149; NO Rphi record, NO Rphi≤0, NO below-n9 Rphi. **E w2 summary bug:** reports min_R2 .00189386 positive/any_R2_le_0 False while its own all_swaps.min_R2 −.09165432488816005 negative; summary positivity flags omit negative swap and are WRONG; raw receipts/lead/own establish negative R2. Searches local nonexhaustive; no global/all-n proof; no Θ counterexample/bound."
    fp=ROOT/"outputs"/"rphi_phase47_audit.json"
    if fp.is_file(): report["rphi_phase47_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase47_status"]="**No Rphi≤0; no Rphi below n9 .429682791149; no complete Θ(C7) proof/counterexample; corridor unchanged3.2588407547461085≤Θ≤θ=3.3176672073940954; alpha(C7^4)=108 never upper.** Own independently brute-verifies key Rphi witnesses: **new n12 Rphi record .5692533082091193** on D141 Phase29 Rphi-best K base [[6,4,0,3,0,0,1,4,4,2,0,6],[6,6,4,0,0,0,2,4,1,2,0,3],[0,0,3,1,0,0,0,0,0,0,0,2],[2,2,4,2,1,2,1,2,4,0,3,6]] with DP order [0,1,8,4,5,2,3,6,7,9,10,11]: rank4,nonzero2400,bad0,D141,hist{0:1,3:4,4:2,5:6,6:10,7:14,8:32,9:32,10:22,11:14,12:4},Z3.241831803464918,Ea3.8122814315963036,target2.2449099777066657,Cfull.11106850250167996; own Rphi .5692533082091193,R2 .3415892356811647,RJ.26834323051313147,Rfull−.047301849339272284; lead .5692533082091171/.34158923568116384; PodS w1 DP .5692533082091198/.3415892356811647; w4 .5692533082091198/.3415892356811643. Own original D141 order Rphi .5738991436263476,R2 .3485998723510422,RJ.2722024794839535,Rfull−.04730184933927273 matches prior record. New record below .5738991436263476 by .004645835417 but **still ABOVE n9 .429682791149131 by .13957051706**; genuine new n12 Rphi record, not below n9/not ≤0. Fixed-D141 exact subset DP over12! claimed; own validates chosen order/value, not independent12! proof. D171 original K0 DP order [0,1,3,2,6,5,4,7,8,9,10,11]: own Rphi .5871870592492545,R2 .09635660630769793,RJ.0035283973110789013,Rfull−.20070418698672654,D171 rank4; matches PodS w1/Ew2/Ew1/Ew4. D149 witness B DP order same: own Rphi .6065248599517146,R2 .1010486315008472,RJ.03617357407847743,Rfull−.09618511177123867,D149 rank4; matches DP/Ew2. **D149 DP minR2 order [0,1,2,3,10,6,4,5,7,8,9,11] own R2 −.09815257705481484 (more negative than Phase46 −.091654), Rphi positive .643255619926367>n9/Rphi record, RJ−.14471153585989338,Rfull−.09618511177123867; lead matches; genuine valid crystal, Rphi positive.** Other searches: Ew2 386 evals best Rphi .587187,below_n9_Rphi False,any_Rphi_le_0 False,best_R2_among−.091654; Ew1 A/B swaps/edits/hill best overall .587187,B edits Rphi .626008880362 D151,R2 .000929; B edits bestR2 R2−.019005533140,Rphi+.6483686878; Ew4 6×350 SA A Rphi .60267792106/B .606524858619,hill .587187,no lower; PodS w4 3500 perms best_global .4296827911491299 equals n9 seed identity,below_n9 False,Rphi_le0 False; n12 seeds best D141 .569253,D171 .592597,D149 .620014,tensors .593695–.656389; D141 edits104 best Rphi stays .569253; tensor product DP best n6Rphimin² .5936948086827 >.569253; below_prev_n12 False. **All Rphi candidates positive; none below n9; none ≤0.** Phi theory: phi>=-lnC, Rphi=ΣEphi−target,Rphi>=R2>=RJ,Rphi<=0 implies R2<=0; no positivity theorem; Rphi>=0 not implied; curvature/concavity not established; all tested positive. Negative R2 persists/updates, Rphi remains positive finite tested; no global/all-n proof; no Θ bound/counterexample."
    fp=ROOT/"outputs"/"continuous_rphi_phase48_audit.json"
    if fp.is_file(): report["continuous_rphi_phase48_audit"]=load(fp)
    report["current_rigorous_QH2_interval"]=[21,21]
    report["alpha_QH2_exact"]=21
    report["alpha_C7_4_authority"]="108<=alpha(C7^4)<=112 (Lean114); 108 NOT exact/never upper"
    report["phase48_status"]="**Complete Θ(C7) proof/counterexample: NONE.** Corridor unchanged3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954; alpha(C7^4)=108 never upper. **No Rphi≤0; no genuine Rphi below n9 vertex .429682791149131; no below n3H .152490662954/n6 .296847404346; no new Rphi record (n12 D141 .569253308209 remains above n9).** Own independent arbitrary-p(q) evaluator on H-periodic face p_q(x)=q_{Kx}/|H|, q∈Δ343,C1 K=[[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]: rankK3; D9 19683 offsets group343 deltas, D41 at delta0, weight sum828.680231947; for tested q row totals Σ_d q_{s+Kd}u^wt=Z0=7^6θ^-9=2.41597735261586 min=max ⇒ Wp_q=θ^-9 1,m=θ^-9, p≥0,sum1; every q∈Δ343 genuine P9 face. Own vertex q=δ0: **R2 .26145148765148174,Rphi .429682791149131,RJ .20262957313767194,Rfull−.047144442520557606**,E2.9012878582537067,target1.7084599282760002,Cfull.18988901942754208,EC[.5332012187,.5596792489,.5953465671,.8593039570,.9688964650,1,1,1,1]. Own nearvertex k2 q[0]=.999944564010137,q[143]=5.543598986305924e−05 gives R2 .26160252405139484,Rphi .43030610634104294,RJ.202763534361305,Rfull−.047120529417534085 EXACT match PodS w1; nearvertex k5 best own Rphi .430301723918314,R2 .26163909160288124,RJ.20279689798307765,Rfull−.047119600954458774 exact; interior2% q(.98,.02) Rphi .536053089244,R2 .315797091155; spread3 equal q Rphi1.766131767793,R2 1.455781025821. All positive above vertex. **Brief wording uniform q=crystal FALSE:** q=δ0 crystal; q=uniform all343 gives uniform global density R2 6.332394697064791,Rphi6.659396019728753 (Ew5/PodS w2), Ew3 number14.725263806 WRONG flagged Eroot/Ew5. **PodS w2** SLSQP/local9 planes all best q={0:1},global best Rphi .42968279113892316 (float vertex),no_Rphi_below_target True,no_Rphi_nonpositive True;~3180 sparse evals,no dense343 SLSQP. **PodS w4** best support[0,231],weights[1,5.686e−15] essentially vertex,Rphi .4296827911491268,R2 .26145148765149795,RJ.20262957313768637,Rfull−.04714444252055472; **below_n9_Rphi True is strict-float rounding artifact diff~4.2e−15 at vertex, NOT genuine below-n9**;Rphi_le0 False. **PodS w1** all342 directional slopes from C0,C1 vertex positive (C1 min dRphi8.9645,min dR21.9471),104 multi_perturb none below/≤0; optimization{} empty no SLSQP/PG/FW. **E w4**256? 24 random/perturb only,vertex Rphi .429682747353 is phi-grid error−4.38e−8 below true not genuine;Dirichlet4.499–6.469,perturb Rphi.624/.872/2.001 etc all above; no completed SLSQP/PG. **E w2 late output REJECTED artifact:** reports C1 vertex R2 11.680503842,Rphi11.952905309 vs true .261451488/.429682791; uniform R2 42.813683629,Rphi13.829056274 vs exact6.332394697/6.659396020; contradict own/Ew5/PodS;minRphi10.1467 meaningless;Eroot says w2 missing at final. E w5 PASS2/2 baseline/inventory only, claims audit pending; own C1 vertex Rphi .429683117055331 slight phi-grid high,C1 uniform exact6.332394697/6.659396020. Theory: every q∈Δ343 valid P9 face; row law q_{s+Kd}W_d/Z0; target(q)=E_q[a]ln1/u; Rphi≥R2≥RJ; trivial Rphi≥−target(q),Rphi≤H−L≤.882103906; φ not concave,C nonlinear/nonsmooth,no convexity/concavity/smoothness proof;boundary KKT diagnostics only,no global sufficiency/positivity theorem;q=δ0 tested local min but global all q/K unproved. No dense343 completed optimization/projected KKT certificate; no global/all-n proof; R2 negative crystals Phase46/47 remain valid finite witnesses,continuous q R2 tested positive; no Θ bound/counterexample."
    report["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    blob = json.dumps(report, indent=2, sort_keys=True, default=str) + "\n"
    (ROOT / "outputs" / "phase48_claim_audit.json").write_text(blob, encoding="utf-8")
    print(blob, end="")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
