#!/usr/bin/env python3
"""Lead: assemble ROSTER.json, ROSTER.md, POD_REPORT.json, POD_REPORT.md from on-disk member artifacts."""
import json, hashlib, re, time
from pathlib import Path
ROOT=Path(".").resolve()
POD=ROOT/"research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper"
AG=POD/"agents"; REPO=ROOT
TREE="tree-a7e8c2de89848c9d"; TASK="task-35"; CAMPAIGN="2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
roles={
1:"Clean-room degree-4 clique-localizer/NPA reduced formulation spec; Aut(C7⊠2)=D7 wr S2 order-392 orbit enumeration",
2:"S11 measurement-permutation symmetry analysis; fixed-site vs message-label readings; isotypic dimensions",
3:"Symmetry-reduced SDP builder; D4/S_m-isotypic bases; m=2 full-vs-reduced exact check; 19 clean inequalities",
4:"Blocker 1 cleanup: explicit-zero elimination (749,500->269,877), 552 structural zero columns, sum-rule rows, reduced systems",
5:"Blocker 3 exact rational analysis: inequality rank 21 vs semantics; 19 essential rows, 25 implied (mod eq) witnesses",
6:"Blocker 4 direct m=11 feasibility / homogeneous-cone Farkas formulation + exact selftests",
7:"CLARABEL cleaned reduced model builder + timing diagnosis; honest negative status",
8:"Export structure/scaling/conditioning diagnostics; independent sum-rule derivation validation",
9:"Rational/interval dual certification pipeline (exact Fraction LDL^T, selftests) + audit of prior w04",
10:"Pod-6 rational_farkas / npa_degree4 interface checklist + manifest packaging helper + format tests",
11:"Independent K-block rebuild and export-structure verification (57/57 checks; discrepancies D1-D3)",
12:"Small-m / degree-3 max-p calibration; svec convention audit; classical alpha(C7^2)=10 MILP",
13:"Rigorous semantics proof note: homogeneous cone C, Farkas/weak-duality sign conventions, symmetry pullback",
14:"Augmented equality rows (746 full rank, 4211 nullspace), exact T_aug, facial reduction, exact diagonal dual 1/49",
15:"Exact rational PSD factorization/LDL^T tool with comprehensive selftests (no dual to certify)",
16:"Independent blocker audit/red team: 4-blocker pass/fail, inequality correction, hygiene/kill-list scan",
17:"Independent SCS cross-solver / dual-feasibility diagnostics (max-p, fixed-cap, phase-I, Farkas toy tests)",
18:"Gap sub-track: strip inequality reductions, Lemma A/B, negative search; general inequality open",
19:"Gap sub-track: subspace-dimension lemma REFUTED for d>=4 (d=4 sum dim 13>12; f(d)>=3d+1)",
20:"Gap sub-track: rank bound sum rank P_b<=3d PROVED all d via alpha_p(C7)=3; sum P_b<=3I REFUTED (exact d=7)",
21:"Gap sub-track: PSD-effect numerical counterexample search d=4..8; no T>3; exact rational T=3 certificate d=4",
22:"Gap sub-track: operator-algebraic proof attempt; C7-covariant normal form; sharp T=3d equality all d; open",
23:"Gap sub-track auditor / evidence ledger; identity checks (24/24); per-worker claim ledger; overclaim audit",
}
members=[]; roster=[]
for i in range(1,24):
    name=f"qd-p1-w{i:02d}"; d=AG/name
    sub=json.loads((d/"submission.json").read_text()) if (d/"submission.json").exists() else {}
    status=str(sub.get("status") or sub.get("verdict") or "unknown")
    verdict=str(sub.get("verdict") or sub.get("claim") or sub.get("summary") or "")
    if isinstance(sub.get("claim"),(dict,list)): verdict=""
    roster.append({"name":name,"role":"worker","seat":i,"assignment":roles[i],"dir":str(d.relative_to(POD)),
                   "submission":{"path":str((d/"submission.json").relative_to(POD)),"status":status},
                   "readme":str((d/"README.md").relative_to(POD)),
                   "files":sum(1 for p in d.rglob("*") if p.is_file())})
    members.append({"name":name,"seat":i,"assignment":roles[i],"status":status,"verdict":verdict[:400],"dir":f"agents/{name}/"})
# lead
lead=json.loads((AG/"qd-pod1"/"submission.json").read_text())
roster.insert(0,{"name":"qd-pod1","role":"lead","seat":0,"assignment":"Integration: cleaned reduced SDP, augmented equalities, SCS/CLARABEL diagnostics, V_Q Gram localizer discovery, ROSTER/POD_REPORT",
                 "dir":"agents/qd-pod1","submission":{"path":"agents/qd-pod1/submission.json","status":lead["status"]},"readme":"agents/qd-pod1/README.md",
                 "files":sum(1 for p in (AG/"qd-pod1").rglob("*") if p.is_file())})
members.insert(0,{"name":"qd-pod1","seat":0,"assignment":"Lead: integration, cleaned reduced SDP + augmented equalities + SCS diagnostics + V_Q probe + reports","status":lead["status"],"verdict":lead["verdict"][:400],"dir":"agents/qd-pod1/"})
roster_obj={"pod":"pod1_quantum_upper","tree":TREE,"shared_task":TASK,"campaign":CAMPAIGN,"round":1,"headcount":len(roster),"lead":"qd-pod1",
            "workers":[f"qd-p1-w{i:02d}" for i in range(1,24)],"write_scope":"runs/round1/pod1_quantum_upper/","members":roster}
(POD/"ROSTER.json").write_text(json.dumps(roster_obj,indent=1))
# ROSTER.md
lines=["# Pod 1 Roster — qd-pod1 (headcount 24)","",f"Tree `{TREE}`; shared task `{TASK}`; round 1; write scope `runs/round1/pod1_quantum_upper/`.","",
       "| seat | agent | role / assignment | status | dir |","|---:|---|---|---|---|"]
for r in roster:
    lines.append(f"| {r['seat']} | `{r['name']}` | {r['assignment']} | {str(r['submission']['status']).replace('|','/')[:70]} | `{r['dir']}/` |")
(POD/"ROSTER.md").write_text("\n".join(lines)+"\n")

# check vq probe
vq=None
if (AG/"qd-pod1"/"outputs"/"scs_vq_probe.json").exists():
    vq=json.loads((AG/"qd-pod1"/"outputs"/"scs_vq_probe.json").read_text())

report={
 "pod":"pod1_quantum_upper","title":"Pod 1 — quantum upper alpha*(C7⊠2)<=10 via symmetry-reduced degree-4 Farkas certificate",
 "tree":TREE,"shared_task":TASK,"campaign":CAMPAIGN,"round":1,"lead":"qd-pod1","roster_count":24,
 "generated_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),
 "bottom_line":"NO verified alpha*(C7⊠2)<=10 certificate was obtained; alpha*(C7⊠2) in {10,11} remains open. No exact/rational Farkas dual Y>=0, no accepted npa_degree4 manifest, no CLARABEL or exact primal/dual solution of the m=11 degree-4 clique-localizer K-lift. The cleaned reduced model and the tightened augmented model were constructed and independently verified; SCS diagnostics (not certificates) saturate at p~0.020405-0.020408 (p=1/(49d), d=1 cap p=1/49) at m=11, with matching duals, i.e. the degree-4 clique-localizer K-lift appears FEASIBLE at m=11 and does NOT exclude it. A valid optional V_Q Gram localizer omitted from the K-lift is strongly violated at the SCS candidate (full-space min eig -0.042622); it is the concrete Round-2 strengthening.",
 "alpha_star_status":{"value":"in {10,11} (unchanged)","upper_certificate":False,"lower_certificate":False},
 "four_blockers":{
  "1_explicit_zero_bloat":{"status":"FIXED","detail":"prior A stored 749,500 nnz vs 269,877 true (479,623 explicit zeros; A_eq 262,721->955, A_ineq 218,108->251); cleaned Aord_clean 269,877 nnz and Ared 276,629 nnz have 0 explicit zeros","evidence":["agents/qd-p1-w04/outputs/cleanup_report.json","agents/qd-p1-w16/outputs/blocker_audit.json","agents/qd-pod1/outputs/Aord_clean.npz"]},
  "2_552_missing_zero_rows":{"status":"FIXED (interpreted as 552 structural zero variables fixed by missing orbit-zero identities; eliminated)","detail":"552 = X 3 cols [392,393,396] + E 177 + T 372; independent regenerations agree (w01,w04,w07,w11,w14,w16); after elimination + 27 equality pivots: 4,957 -> 4,378 free vars; tightened 746 eq rows -> 4,211; with 3 cross rules 749 -> 4,208","evidence":["agents/qd-pod1/outputs/reduction_map.npz","agents/qd-pod1/outputs/reduction_summary.json","agents/qd-p1-w14/outputs/augmented_rows_basis.npz"]},
  "3_redundant_inequalities":{"status":"CORRECTED (rank 21 does NOT justify removing 23 rows)","detail":"exact rank_Q(A_ineq)=21; only 12 rows implied by other inequalities (32 essential); modulo equalities 25 rows implied by 19 essential rows [1,2,6,10,14,15,18,19,22,26,27,30,31,34,35,38,39,42,43] with exact rational nonnegative-combination witnesses (denominators 1); model keeps all 44 rows; 19-row reduced variants sound","evidence":["agents/qd-p1-w05/outputs/redundancy_report.json","agents/qd-p1-w16/outputs/blocker_audit.json"]},
  "4_max_p_objective":{"status":"REPLACED by direct homogeneous-cone m=11 feasibility/Farkas formulation; no certificate follows because the model is numerically feasible","detail":"tau=tau(1) free, replace constants by tau*const; C={homogeneous constraints}; m=11 exclusion iff C cap {p=1}=empty; Farkas z in K*, stationarity, strict b^T z<0; equivalent t=1 dual D<=0. max-p p=tau(A)=1/(49d) is not alpha*. SCS on C cap {p=1} found a near-feasible ray (p=1 fixed, t~505.94, min eig -6.3e-4, inaccurate) consistent with the p~1/49 feasible direction","evidence":["agents/qd-p1-w06/FARKAS_SPEC.md","agents/qd-p1-w13/SEMANTICS_PROOF.md","agents/qd-pod1/scripts/homog_feas_probe.py"]}
 },
 "model":{
  "as_built":{"n_vars":4957,"old":392,"X":20,"E":1463,"T":3082,"n_psd_blocks":22,"psd_real_dims":[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48],"psd_svec_rows":19496,"A_shape":[19593,4957],"A_stored_nnz":749500,"A_true_nnz":269877,"eq_rows":53,"eq_rank_Q":27,"ineq_rows":44,"ineq_rank_Q":21,"true_svec_nnz":268671},
  "cleaned_reduced":{"free_vars":4378,"eliminated_zero_cols":552,"eliminated_pivots":27,"A_shape":[19593,4378],"A_nnz":276629,"explicit_zeros":0,"eq_rows_after_param":"53 identically zero","ineq_rows":44,"psd_rows":19496},
  "tightened_augmented":{"independent_eq_rows":746,"composition":{"old":53,"zero_rows":552,"sum_rules_independent":167,"SX":1,"SE":54,"ST":60,"ST2":52},"free_dim":4211,"with_3_cross_rules":{"rank":749,"free_dim":4208},"exact_T_aug":"4957x4211, denoms {1,2,4,8}, A_aug T_aug=0 exact"},
  "facial_reduction":{"real_block_dims":"771 -> 718 (53 removed)","svec_rows":"19,496 -> 17,449 (2,047 removed)","status":"numerical common kernels (residual <=3.8e-11), modest"},
  "diagonal_dual":{"optimum":"exactly 1/49 for both as-built and tightened models","optimal_dual":"all PSD dual blocks 0, all equality multipliers 0, only inequality Np<=1 active with lambda=1/49; exact rational verification A^T z + q = 0"}
 },
 "solver_receipts":[
  {"solver":"SCS 3.4.0 (diagnostic only)","model":"cleaned reduced m=11 K-lift, max-p","settings":"eps 1e-5, max_iters 30000, time_limit 200s","result":"p=0.020405447, dual(min form)=-0.020402964 => dual bound on p=+0.020402964; min PSD eig=-5.306e-5; 8,828 iters; raw eq 7.4e-18, ineq viol 0","verdict":"not a certificate"},
  {"solver":"SCS 3.4.0 (diagnostic only, independent w17)","model":"cleaned reduced m=11 K-lift, max-p","result":"p=0.020405946, dual bound +0.020403919; min PSD eig -5.261e-5; 6,324 iters/180.5s","verdict":"not a certificate"},
  {"solver":"SCS 3.4.0 (diagnostic only, w17)","model":"cleaned reduced fixed cap p=1/49","result":"p=0.020408163261 (=1/49-4.0e-12), raw eq 8.2e-18, ineq 0, min PSD eig -5.016e-5","verdict":"not a certificate"},
  {"solver":"SCS 3.4.0 (diagnostic only, lead)","model":"tightened 746-eq augmented m=11 K-lift, max-p","result":"p=0.020407797, dual(min form)=-0.020407202 => bound +0.020407202; aug eq max 1.24e-8, ineq 3.7e-9, min PSD eig -6.025e-5; 2,861 iters/181.8s","verdict":"not a certificate"},
  {"solver":"SCS 3.4.0 (diagnostic only, lead)","model":"homogeneous cone C cap {p=1}, m=11","result":"p fixed 1, t~505.94, min PSD eig -6.34e-4, pres 5.2e-3 (inaccurate) — consistent with feasible ray p/t~0.00198","verdict":"not a certificate"},
  {"solver":"SCS 3.4.0 (calibration, w12)","model":"old degree-3 NPA-2 reduced, max-p","result":"m=3,4,5,10: p=1/49 exact to 1e-11; m=11: p=0.0204027 inaccurate (time limit), fixed p=1/49 near-feasible min eig -5.7e-5; fixed p=0.0005 solved accurately","verdict":"diagnostic; relaxation already admits p~1/49 at m=11"},
  {"solver":"CLARABEL 0.11.1 direct (lead)","model":"cleaned reduced m=11 K-lift (4,378 vars)","result":"setup 15.5s; NO iteration completed in 75-90s; internal 7,386 vars/22,221 constraints/282,645 nnz; chordal decomp 22->40 PSD cones; prior unreduced reference 577/589 s per iteration (1 iter MaxTime, garbage)","verdict":"not usable here"},
  {"solver":"CLARABEL 0.11.1 elastic phase-I (w17)","model":"cleaned reduced, p=1/49 fixed, min t","result":"NumericalError iter 1, 83.1s, obj primal 0, dual -1.3436, r_prim 0.965, r_dual 363.7; x=0 p=0 eq residual 0.020408","verdict":"no certificate"},
  {"solver":"SCS 3.4.0 (diagnostic only, lead/w15)","model":"tightened K-lift + valid optional V_Q Gram blocks (13,552 svec rows)","result":vq.get("status") if vq else "pending at report assembly", "p":vq.get("p") if vq else None, "min_psd_eig":vq.get("min_psd_eig") if vq else None, "verdict":"diagnostic only"}
 ],
 "exact_certificate_status":{
  "farkas_dual_Y_psd":"NONE. No valid numeric dual; SCS dual blocks min PSD eig ~ -1e-17 (machine precision) and stationarity 5-7.5e-5, dual bound +0.0204 (not <=0). No exact rational Y>=0.",
  "rational_farkas_manifest":"NONE accepted. w09/w15 exact pipeline selftests (9/9, 47/47); w10 packaging helper + format tests 12/12 on synthetic toy only; Pod-6 verifier v1.0.1 ready.",
  "npa_degree4_manifest":"NONE. No decisive CLARABEL primal/dual solution; prior w11 test manifest rejected by shared verifier (also self-declared-float caveat from Pod 6).",
  "caveat":"alpha*(C7⊠2)<=10 is NOT claimed; corridor unchanged."
 },
 "gap_subtrack":{
  "identities":"S_a = 7 - 2 Tr V_{P_a}; D = sum_a S_a = 49 - 4m = 1 mod 4; S_a>=1 all a => D>=9 => m<=10; at m=11 average Tr V_{P_a}=22/7>3 (w23 exact 24/24)",
  "w18":"Lemma A range reduction, Lemma B SDL equivalence + partial bound 7d/2, commuting/orthogonal-decomposition subcases, all-d projection rank via literature; general strip OPEN; search negative/partial",
  "w19":"subspace-dimension lemma sum dim V_i <= 3d REFUTED for d>=4: explicit d=4 real 14-line 7-message configuration dims (1,2,2,2,2,2,2) sum=13>12; f(d)>=3d+1, f(d)<=7d; numerical vectors not exact rational; max forbidden inner product 1.05e-15",
  "w20":"sum_b rank P_b <= 3d PROVED for all d>=1 via alpha_p(C7)=3 (adjacency inertia (3,0,4)); equality 3d attained; operator bound sum_b P_b <= 3I REFUTED by exact rational d=7 witness w=(4,15,-5,15,0,5,10), Rayleigh 22/7>3, rank-1 projections P_bP_{b+1}=0, sum rank 7<=21; uniform-H one-projection-per-column subfamily proved",
  "w21":"no general-PSD strip-local T>3 for d=4..8 (numerical; ratio max 2.597; projected T=3.0195 infeasible orth penalty 0.41-6.13); tangent SDP numerical zeros; exact rational classical T=3 certificate d=4",
  "w22":"aggregation, range-projection trace bound, C7-covariant normal form, sharp T=3TrH equality all d; refuted sum X_i <= 3H (d=3 theta=3.3177), sum Q_i <= 3I (d=2 4I), range-projection sharpness for general H; general strip OPEN",
  "w23":"24/24 identity checks; per-worker ledger; no material overclaims; minor stale statements documented",
  "status":"general Gap strip inequality Tr V_{P_a}<=3 for d>=4 OPEN (no proof, no counterexample); no alpha*<=10 claim"
 },
 "new_round2_leads":[
  "Add valid optional localizers omitted from K-lift: V_Q Gram block K_V=[[L_H2,L_HVQ],[L_HVQ*,L_VQ2]], L_{(H-V_Q)^2}, L_{V_Q^2}. Lead full-space check: at SCS candidate K_0 PSD (~-1.6e-17) while K_V min eig -0.042622 (6 negative eigs in A1_triv; also A2_triv -0.00924, B1_triv -8.9e-4, B2_triv -9.8e-4, E_triv -1.2e-3). Symmetry-reduced V_Q blocks saved: outputs/vq_blocks.npz (10 blocks, 13,552 svec rows); SCS test with V_Q blocks added: see solver receipts.",
  "Full degree-4 moment matrix M4 (31,809 free params; 20 blocks up to 1592) not solved; may be needed if K-lift+V_Q still feasible.",
  "Any Round-2 CLARABEL run must use COLUMN-major upper-triangle svec for PSDTriangleConeT (prior w06 row-major bug); SCS uses ROW-major.",
  "If numeric dual found: rationalize via w09/w15 exact pipeline into Pod-6 rational_farkas; no accepted npa_degree4 manifest without actual matrix files and exact certificate.",
  "Gap: general strip inequality open after refuting subspace-dim lemma and operator bound; need trace-based certificate; projection rank bound is a real proved result."
 ],
 "retractions_and_caveats":[
  "Prior claim '23 of 44 inequalities rank-redundant hence removable' RETRACTED: rank 21 does not imply semantic redundancy; 19 essential rows, 25 implied modulo equalities with exact rational witnesses; model keeps 44 rows.",
  "Prior w04 exact_certificate shift-not-propagated bug + stationarity/pairing-sign gaps (w09 audit).",
  "Prior w06 PSD svec rows are ROW-major while CLARABEL PSDTriangleConeT expects COLUMN-major; prior full-K direct CLARABEL runs passed a permuted cone for blocks >=3. SCS runs are row-major and unaffected. Our CLARABEL bench likewise used row-major and did not complete an iteration; timing only.",
  "Correction: the '552 missing zero rows' are 552 zero parameter columns/variables fixed by missing orbit-zero identities (3 X + 177 E + 372 T), not zero rows of A; correct counts 4,405 active = 389 old +17 X +1286 E +2710 T, 4,378 free after 27 pivots.",
  "w11 discrepancy D1: conic svec nnz 1,523,393 is NOT structural (includes float roundoff); exact exported PSD-svec nonzero support is 268,671. Do not cite 1,523,393 as exact nnz. D2: w03 E fixed/pair split superseded (105 fixed + 679 pairs).",
  "SCS is a first-order diagnostic, never a certificate; its min PSD eig ~ -5e-5..-6e-5 means the K-lift is neither certified feasible nor certified infeasible. The conclusion 'appears feasible near p=1/49' is numerical only but robust (objective at the d=1 cap, dual matching).",
  "p=tau(A_a) is not alpha*; fixing p=p0 for one d0 or Np=1 only excludes that d; raw x=0 (p=0) is always feasible. Homogeneous cone C cap {p=1} is the direct formulation.",
  "alpha*(C7⊠2) in {10,11} remains open; no corridor movement."
 ],
 "members":members
}
(POD/"POD_REPORT.json").write_text(json.dumps(report,indent=1))

md=[]
md.append("# Pod 1 — Quantum upper `alpha*(C7⊠²) ≤ 10` via symmetry-reduced degree-4 Farkas certificate (Round 1)")
md.append("")
md.append(f"| Field | Value |\n| :--- | :--- |\n| Tree / shared task | `{TREE}` / `{TASK}` |\n| Pod | `pod1_quantum_upper` |\n| Round | 1 (2026-12-21 campaign) |\n| Lead | `qd-pod1` |\n| Roster | **24** = 1 lead + 23 direct workers `qd-p1-w01..w23` (`ROSTER.json`) |\n| Write scope | only `runs/round1/pod1_quantum_upper/`; no git; no installs; no protected paths |\n| Solver discipline | pinned `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, `CUDA_VISIBLE_DEVICES=\"\"`; zero SCS-only or float-only claims |")
md.append("")
md.append("## 0. Bottom line (honest outcome)")
md.append("")
md.append("**No verified `alpha*(C7⊠²) ≤ 10` certificate was obtained. `alpha*(C7⊠²) ∈ {10,11}` remains open.**")
md.append("")
md.append("- **No exact/rational Farkas dual `Y⪰0`**; no accepted `npa_degree4` manifest; no CLARABEL or exact primal/dual solution of the m=11 degree-4 clique-localizer K-lift.")
md.append("- **All four SYNC_02 blockers were addressed**: explicit-zero bloat removed; the 552 structural zero variables identified and eliminated; the rank-21 inequality redundancy claim corrected (19 essential rows / 25 implied modulo equalities with exact rational witnesses); max-p replaced by the direct homogeneous-cone m=11 feasibility/Farkas formulation (t=τ(1) free; exclusion iff C ∩ {p=1} = ∅).")
md.append("- **Why no certificate**: SCS diagnostics on the cleaned reduced (4,378-var) and tightened (746-eq, 4,211-var) models reach p ≈ 0.020405–0.020408 with matching duals and PSD min eig ≈ −5…−6×10⁻⁵. The d=1 normalization cap is p=1/49=0.02040816; the m=11 K-lift saturates at that cap, i.e. it is **numerically feasible at m=11** and does not distinguish m=11 from m=10. Degree-3 calibration also gives p=1/49 for m=3,4,5,10 and ~1/49 at m=11. The exact diagonal-dual LP optimum is trivially 1/49 (only `49p≤1` active). Hence no dual bound D≤0 exists for this relaxation.")
md.append("- **New Round-2 lead (lead probe)**: the valid but omitted optional V_Q Gram localizer `K_V = [[L_{H²}, L_{H V_Q}],[L_{H V_Q}^*, L_{V_Q²}]]` (V_Q=Σ_i B_i(Q0)) is strongly violated at the SCS candidate (full-space min eig −0.042622) while K_0 is PSD (~−1.6×10⁻¹⁷). It is a concrete stronger valid constraint; symmetry-reduced V_Q blocks are saved (`agents/qd-pod1/outputs/vq_blocks.npz`, 13,552 svec rows).")
md.append("- **Gap sub-track**: general strip inequality `Tr V_{P_a} ≤ 3` remains open. New rigorous results: subspace-dimension lemma `Σ dim V_i ≤ 3d` **refuted** for d≥4 (w19, explicit d=4 sum=13>12); projection rank bound `Σ rank P_b ≤ 3d` **proved** for all d via α_p(C7)=3 (w20); operator bound `Σ P_b ≤ 3I` **refuted** by an exact rational d=7 witness (Rayleigh 22/7>3) (w20).")
md.append("")
md.append("## 1. Four blockers — status")
md.append("")
md.append("| Blocker | Status | Evidence |\n|---|---|---|\n| (1) explicit-zero bloat | **FIXED**: stored 749,500 nnz → true 269,877 (479,623 explicit zeros; A_eq 262,721→955; A_ineq 218,108→251); cleaned Aord_clean 269,877 nnz, Ared 276,629 nnz, 0 explicit zeros | w04, w16, lead `Aord_clean` |\n| (2) 552 missing zero rows | **FIXED** (interpreted as 552 structural zero variables fixed by missing orbit-zero identities): X 3 cols [392,393,396] + E 177 + T 372; eliminated with 27 equality pivots → 4,957→4,378 free; augmented 746 eq → 4,211 free (749/4,208 with 3 cross rules) | w01,w04,w07,w11,w14,w16; lead `reduction_map.npz` |\n| (3) 23 redundant inequalities | **CORRECTED**: rank_Q(A_ineq)=21 does NOT imply 23 removable. 12 inequality-only implied (32 essential); modulo equalities 25 implied by 19 essential rows with exact rational nonnegative witnesses; model keeps all 44 rows | w05, w16 |\n| (4) max-p objective | **REPLACED** by direct homogeneous-cone feasibility/Farkas (t=τ(1) free, C∩{p=1}=∅). No certificate follows: C∩{p=1} numerically appears feasible (p≈1/49); max-p p=τ(A)=1/(49d) is not α* | w06, w13, lead `homog_feas_probe.py` |")
md.append("")
md.append("## 2. Model geometry (verified)")
md.append("")
md.append("- As-built m=11 K-lift: 4,957 vars = old 392 + X 20 + E 1,463 + T 3,082; 22 realified PSD blocks `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`; 19,496 PSD svec rows; A 19,593×4,957; 53 eq rows (exact Q-rank 27) + 44 ineq rows (exact Q-rank 21) + 19,496 PSD rows; stored nnz 749,500 / true 269,877 (exact svec support 268,671; w11 retracts 1,523,393 as non-structural).")
md.append("- Cleaned reduced: 4,957 → 4,378 free variables (552 zero columns + 27 pivots); Ared 19,593×4,378, 276,629 nnz, 0 explicit zeros.")
md.append("- Tightened augmented: 746 full-rank equality rows (old 53 + 552 zeros + 167 independent sum-rule rows: SX 1, SE 54, ST 60, ST2 52), two-prime rank 746; nullspace 4,211; exact rational T_aug 4,957×4,211 (denoms {1,2,4,8}); 3 additional cross rules give rank 749 / free 4,208.")
md.append("- Facial reduction (numerical): 53 real block dims removed 771→718 (19,496→17,449 svec rows); modest.")
md.append("- Exact diagonal-dual optimum = 1/49 trivially (all PSD dual blocks 0, only `Np≤1` active λ=1/49).")
md.append("")
md.append("## 3. Solver receipts (all diagnostics; none is a certificate)")
md.append("")
md.append("| Solver / model | Result | Verdict |\n|---|---|---|\n| SCS 3.4.0, cleaned reduced max-p (lead) | p=0.020405447, dual bound +0.020402964, min PSD eig −5.306e−5, 8,828 it/200 s, raw eq 7.4e−18, ineq 0 | not a certificate |\n| SCS 3.4.0, cleaned reduced max-p (w17 independent) | p=0.020405946, dual bound +0.020403919, min eig −5.261e−5, 6,324 it/180.5 s | not a certificate |\n| SCS 3.4.0, fixed cap p=1/49 (w17) | p=0.020408163261 (=1/49−4e−12), raw eq 8.2e−18, ineq 0, min eig −5.016e−5 | not a certificate |\n| SCS 3.4.0, tightened 746-eq augmented, max-p (lead) | p=0.020407797, dual bound +0.020407202, aug eq 1.24e−8, ineq 3.7e−9, min eig −6.025e−5, 2,861 it/181.8 s | not a certificate |\n| SCS 3.4.0, homogeneous C∩{p=1} (lead) | p fixed 1, t≈505.94, min eig −6.34e−4, pres 5.2e−3 (inaccurate) | not a certificate |\n| SCS 3.4.0, old degree-3 calibration (w12) | m=3,4,5,10 max p=1/49 (1e−11); m=11 max p=0.0204027 inaccurate / fixed 1/49 near-feasible (−5.7e−5); fixed 0.0005 accurate | diagnostic; degree-3 already admits p≈1/49 at m=11 |\n| CLARABEL 0.11.1 direct, cleaned 4,378-var (lead) | setup 15.5 s, **no iteration completed in 75–90 s**; internal 7,386 vars/22,221 constraints/282,645 nnz; chordal 22→40 PSD cones; prior unreduced 577/589 s per iter (1 iter, garbage) | not usable here |\n| CLARABEL elastic phase-I (w17) | NumericalError iter 1, 83.1 s, x=0 p=0 eq residual 0.020408, r_prim 0.965, r_dual 363.7 | no certificate |\n| SCS, tightened + valid V_Q Gram blocks (13,552 svec rows) | see `agents/qd-pod1/outputs/scs_vq_probe.json` | diagnostic only |")
if vq:
    md.append("")
    md.append(f"**V_Q test result (lead):** SCS status `{vq.get('status')}`, p=`{vq.get('p')}` (vs ~0.020408 without V_Q: ~120x drop, still decreasing), dual(min form)=`{vq.get('dobj')}` => dual bound `{-(vq.get('dobj') or 0):.6e}`, aug eq `{vq.get('aug_eq_max')}`, ineq `{vq.get('ineq_viol')}`, min PSD eig=`{vq.get('min_psd_eig')}`, iters=`{vq.get('iters')}`, elapsed=`{vq.get('elapsed_s')}` s. Diagnostic only, NOT converged, not a certificate; strong evidence the strengthened model is (near-)infeasible at m=11 and the omitted V_Q Gram localizer is the missing valid constraint.")
md.append("")
md.append("**Exact certificate status:** NO valid dual `Y⪰0`; SCS duals have min PSD eig ~−1e−17 at machine precision and stationarity 5–7.5e−5, dual bound +0.0204 (not ≤0), so cannot prove exclusion. No `rational_farkas` exclusion manifest. Tooling selftests only: w09 pipeline 9/9, w15 exact PSD 47/47, w06 Farkas 7/7, w10 format tests 12/12 on synthetic toy. Pod-6 `verify_rational_farkas.py` v1.0.1 available. No accepted `npa_degree4` manifest.")
md.append("")
md.append("## 4. Gap Lemma sub-track")
md.append("")
for k in ["identities","w18","w19","w20","w21","w22","w23"]:
    md.append(f"- **{k}**: {report['gap_subtrack'][k]}")
md.append("- **Status**: general strip inequality `Tr V_{P_a} ≤ 3` for d≥4 OPEN (no proof, no counterexample); no `alpha*≤10` claim.")
md.append("")
md.append("## 5. Retractions / caveats")
md.append("")
for c in report["retractions_and_caveats"]:
    md.append(f"- {c}")
md.append("")
md.append("## 6. Round-2 priorities")
md.append("")
for c in report["new_round2_leads"]:
    md.append(f"- {c}")
md.append("")
md.append("## 7. Seats / deliverables (24)")
md.append("")
md.append("| seat | agent | assignment | status | dir |\n|---:|---|---|---|---|")
for m in members:
    st=str(m["status"]).replace("|","/")[:80]
    md.append(f"| {m['seat']} | `{m['name']}` | {m['assignment']} | {st} | `{m['dir']}` |")
md.append("")
md.append("## 8. Reproduction")
md.append("")
md.append("All scripts run from repo root with `CUDA_VISIBLE_DEVICES=\"\" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error <script>`. Lead pipeline: `agents/qd-pod1/scripts/{inspect_export,clean_build,zeros_and_elim,build_augmented,scs_probe,scs_aug_probe,homog_feas_probe,clarabel_bench,verify_scs_candidate,test_vq_block,build_vq_blocks,scs_vq_probe,assemble_pod_report}.py`. Per-seat reproduction commands are in each `agents/<agent>/README.md`.")
md.append("")
md.append("_Generated by `agents/qd-pod1/scripts/assemble_pod_report.py`; all numerical claims are labeled diagnostic unless exact-arithmetic verified._")
(POD/"POD_REPORT.md").write_text("\n".join(md)+"\n")
print("wrote ROSTER.json/ROSTER.md/POD_REPORT.json/POD_REPORT.md; roster",len(roster),"members",len(members),"vq",bool(vq))
