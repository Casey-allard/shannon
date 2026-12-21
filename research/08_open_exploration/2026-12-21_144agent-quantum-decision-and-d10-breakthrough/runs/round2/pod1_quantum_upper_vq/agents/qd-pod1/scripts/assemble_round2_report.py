#!/usr/bin/env python3
"""Lead: assemble ROSTER.json/md, ROUND2_REPORT.json/md for Pod 1 Round 2 (task-41)."""
import json, time, hashlib
from pathlib import Path
ROOT=Path(".").resolve()
POD=ROOT/"research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq"
AG=POD/"agents"; MODEL=POD/"model"
TREE="tree-a7e8c2de89848c9d"; TASK="task-41"; CAMPAIGN="2026-12-21_144agent-quantum-decision-and-d10-breakthrough"
roles={
1:"VQ model validity/correctness audit; interface doc corrections (K_V Gram proof, non-implication, compressions)",
2:"Independent first-principles rebuild of the 10 V_Q blocks; sign/slack verification on corrected export",
3:"Exact rational/integer VQ-strengthened model in Round-1 w03 isotypic basis (Gaussian-integer congruent blocks)",
4:"Exact equality system: 793->749 rank, T_4208 exact, search for additional valid identities",
5:"Inequality analysis on VQ model: 19 essential / 25 implied witnesses, sound minimal subset",
6:"Exact Farkas formulation + Pod-6 rational_farkas encoding for VQ model + selftests",
7:"Long SCS on corrected VQ model (full and reduced); trajectory + receipts",
8:"High-precision CLARABEL (COLUMN-major) on corrected VQ model: timing, conditioning, no solution",
9:"Rationalization/certification pipeline adapted to VQ model (no valid dual candidate)",
10:"Pod-6 rational_farkas manifest/system packaging + binding doc + format tests",
11:"Independent structural audit of corrected VQ model (hashes, dims, signs, T, ranks)",
12:"Calibration of VQ model: K_V PSD on explicit protocols, m=10 feasibility, m=11 honest",
13:"VQ semantics proof: K_V validity, exclusion theorem, homogeneous cone, Pod6 binding checklist, sign erratum",
14:"Structure of VQ model: exact ranks, facial reduction, diagonal/invariant dual LP, symmetry/irreducibility",
15:"Exact rational PSD/factorization tooling for VQ dual blocks (up to real dim 96); no dual to certify",
16:"Independent red-team audit of corrected VQ artifacts (sign, hashes, validity, hygiene)",
17:"Independent cross-solver/dual-Farkas feasibility on corrected VQ model (SCS, CLARABEL elastic, Farkas margin)",
18:"Gap: whether K_V / V_Q scalar consequences imply Gap strip inequality; exact obstruction",
19:"Gap: sharp subspace-dimension constant f(d)=floor(7d/2) proved; exact integer attainments d=1..12",
20:"Gap: projection rank theorem proof note; operator counterexamples; exact constructions",
21:"Gap: numerical counterexample search for strip inequality; negative results + exact T=3 evidence",
22:"Gap: corrected trace inequality (CTI), trace bounds, operator/linear-SOS obstructions, VQ scalar limits",
23:"Round-2 auditor/evidence ledger: corrected hashes, erratum, per-worker claim audit, overclaim/hygiene",
}
members=[]; roster=[]
for i in range(1,24):
    name=f"qd-p1-w{i:02d}"; d=AG/name
    sub=json.loads((d/"submission.json").read_text()) if (d/"submission.json").exists() else {}
    status=str(sub.get("status") or sub.get("verdict") or "missing_submission")
    verdict=str(sub.get("verdict") or sub.get("claim") or sub.get("summary") or "")
    if isinstance(sub.get("claim"),(dict,list)): verdict=str(sub.get("verdict") or "")
    roster.append({"name":name,"role":"worker","seat":i,"assignment":roles[i],"dir":str(d.relative_to(POD)),
                   "submission":{"path":str((d/"submission.json").relative_to(POD)) if (d/"submission.json").exists() else None,"status":status},
                   "readme":str((d/"README.md").relative_to(POD)) if (d/"README.md").exists() else None,
                   "files":sum(1 for p in d.rglob("*") if p.is_file())})
    members.append({"name":name,"seat":i,"assignment":roles[i],"status":status,"verdict":verdict[:500],"files":roster[-1]["files"],"dir":f"agents/{name}/"})
lead={"agent":"qd-pod1","pod":"pod1_quantum_upper_vq","role":"lead","round":2,"task":TASK,"tree":TREE,"campaign":CAMPAIGN,
 "status":"complete_honest_negative_with_new_strengthening",
 "verdict":"No alpha*(C7⊠2)<=10 certificate; alpha*(C7⊠2) in {10,11} unchanged. Corrected-sign VQ-strengthened degree-4 clique-localizer model (32 PSD blocks, 33,048 svec rows, 749 eq, 44 ineq, 4957 vars; reduced 4208) is numerically FEASIBLE at m=11 near p=1/49: SCS full 4957+749eq gives p=0.02040740, dual bound +0.02040739, eq 1.54e-8, ineq 5.29e-9, min PSD eig -6.72e-5 (2001 iters/944s, time-limited); w07 reduced p~0.0204; Pod2 independent p=0.02040828; w17 p=0.001 solved feasible (min eig -2.65e-7), Farkas margin t~0. So the valid V_Q Gram localizer alone does NOT exclude m=11. No exact/rational Farkas dual Y>=0 (dual bound positive), no accepted rational_farkas or npa_degree4 certificate. CLARABEL on corrected 33k-row model: setup 33.6s, 1 iteration 117s (58s/iter), NumericalError; not practical. ERRATUM: initial export had VQ rows +R (enforced K_V<=0); caught by Pod2/Pod4; fixed; Round-1 scs_vq_probe p=1.70e-4 and pre-erratum Round-2 scs_long1/scs_longF1 runs WITHDRAWN. NEW stronger VALID localizer built: M3=Gram{Hw,B0(Q0)w,V_Q w} (10 blocks, dims [126,60,36,18,72,36,72,36,144,72], 30,324 svec rows), violated at the corrected VQ SCS point in 8/10 blocks (up to -2.48e-4) while K0/KV are PSD; no M3-augmented SDP solve run due to wrap-up (primary Round-3 lead).",
 "claims":[
  {"claim":"VQ-strengthened corrected model: 32 PSD blocks, 33,048 svec rows, 749 eq (rank 749), 44 ineq (rank 21), T 4957x4208 exact","status":"computer-assisted exact check + hashes","evidence":"model/VQ_MODEL_SHA256.json; agents/qd-p1-w11, w01, w14"},
  {"claim":"K_V=Gram{Hw,V_Q w} valid for all protocols; not implied by K_i; L_(H-VQ)^2 and L_VQ2 are compressions","status":"proved (written) + numerical check","evidence":"agents/qd-p1-w13/VQ_SEMANTICS_PROOF.md; agents/qd-p1-w01/VQ_VALIDITY_REVIEW.md"},
  {"claim":"Corrected VQ model numerically feasible at m=11 near p=1/49 (p=0.02040740, dual bound +0.02040739)","status":"numerical diagnostic only (SCS), not a proof of feasibility","evidence":"agents/qd-pod1/outputs/scs_corrF1.{json,log}; agents/qd-p1-w07; pod2 lead_scs_corrected.json; agents/qd-p1-w17"},
  {"claim":"No exact/rational Farkas/exclusion certificate","status":"NONE","evidence":"no rational_farkas exclusion manifest; no valid dual Y>=0"},
  {"claim":"M3=Gram{Hw,B0(Q0)w,V_Q w} valid stronger localizer; violated at corrected VQ SCS point (up to -2.48e-4) while K0/KV PSD","status":"valid constraint proved; violation numerical probe; M3-augmented SDP not solved","evidence":"model/VQM3_*; agents/qd-pod1/outputs/m3_gram_probe.json, channel_gram_probe.json"},
  {"claim":"Gap: f(d)=floor(7d/2) sharp subspace-dim theorem all d>=1 with exact integer attainments","status":"proved + exact integer verification","evidence":"agents/qd-p1-w19/SUBSPACE_REPORT_R2.md"},
  {"claim":"Gap: projection rank bound all d; operator sum P_b<=3I false; corrected trace inequality; K_V does not imply strip inequality","status":"proved/partial/refuted per seat","evidence":"agents/qd-p1-w18..w22"}
 ],
 "erratum":{"issue":"initial Round-2 VQ export (~11:11 ET) stacked VQ rows as +R in Apsd; with conic Ax+s=b, s>=0 this enforced -K_V(x)>=0 (NSD), invalid.","found_by":"qd-pod4 + qd-pod2 (independent)","fixed":"~11:23 ET: VQ rows = -R; verified slack b-Ax=+svec(K_V(x)) exactly; VQ tail = -R0 maxdiff 0; colmajor=rowmajor[perm].",
   "superseded_hashes":{"VQ_full_Apsd_rowmajor_old":"d31132f791d3101dbbfba4adc0bfdac9b7f3ad6aa9b9f8b46ff4b5f5680e3c91","VQ_full_Apsd_colmajor_old":"e856cdd38446367310716cc958ee5c7b9d297ace04a592969829fb47770d9503","VQ_red4208_Apsd_colmajor_old":"ff7e1246e4cb156cfa6d16636a618556e021df5cb2d73b260756ea071cce69bb"},
   "corrected_hashes":{"VQ_full_Apsd_rowmajor":"51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad","VQ_full_Apsd_colmajor":"cd68fa434fcf1784c37851f1639b7669a2fb89169cc809c50c2ca7e490db8db9","VQ_red4208_Apsd_rowmajor":"3d1a3a2d6ae8e74f4833c522ba806ba8022ca7a0e1ba8a404b7551225a9f8457","VQ_red4208_Apsd_colmajor":"5fcc30dcbfdb02d1b7499eee189bfece436b55778ec14cfcc586ec786b7c1724","Aeq749":"c46eabc8cf242857417e2c1dfa5ffcae3e86d7c85e7f8712c968ee3c5c81f95e","Aineq44":"0c29dca8d392d0857e760a181505910f2d9de3dfd9fafb0cd6d4af4a17126791","manifest_VQ_MODEL_SHA256":"ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a","interface_final":"e0b93d1a11eddb64cc75061fee05ba72f2a25497b7e90614e1d940940e4bd434","VQM3_manifest":"cb0112c16bb5cbb930ace2a0b742d8ade1c6b94c5fc7e7404a65589581ead52f","VQM3_A_M3":"fef0d53f6f6e33d40834bdd2fae7b0c8acb12d426e4d97dbe0886151708d70f6"},
   "withdrawn_results":["Round-1 scs_vq_probe.py p=1.697e-4 (stacked +R; solved invalid K_V<=0 model)","Round-2 scs_long1.* and scs_longF1.* (pre-erratum +R runs; moved to agents/qd-pod1/outputs/WITHDRAWN_prerratum/)"]},
 "model":{"corrected_export":{"n_vars":4957,"psd_blocks":32,"psd_dims":[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48],"psd_svec_rows":33048,"vq_blocks":10,"vq_svec_rows":13552,"eq_rows_749":749,"eq_rows_all":793,"eq_rank":749,"ineq_rows":44,"ineq_rank":21,"reduced_free_vars":4208,"Apsd_rowmajor_nnz":3463538,"Apsd_colmajor_nnz":3463538,"reduced_Apsd_rowmajor_nnz":6811320,"Apsd_old_nnz":268671,"Apsd_vq_nnz":3194867,"sign_convention":"A=-R; slack b-Ax=+svec(B(x)); VQ rows corrected -R"},
  "tightened_basis":"749 rows = old 53 + 552 zero-variable + 167 independent sum-rule rows (of 188 candidates; 793 rows total, rank 749); Aeq793@T=0 exact (T integer*8)"},
 "solver_receipts":[
  {"solver":"SCS 3.4.0 (corrected full 4957 + 749 eq, row-major)","settings":"eps 1e-7, max_iters 30000, time_limit 900s","result":"p=0.02040740, dual bound +0.02040739, eq 1.54e-8, ineq 5.29e-9, min PSD eig -6.72e-5, 2001 iters/944s (time limit); status solved(inaccurate)","verdict":"diagnostic only; feasible ~1/49; no exclusion"},
  {"solver":"SCS (w07 reduced 4208, row-major, corrected)","result":"reduced 4208, eps 1e-8, 1800s limit: p=0.02040652, dual bound +0.02040605, gap 4.7e-7, 3551 iters/1852s, min PSD eig -6.24e-5; homogeneous C_VQ cap {p=1}: not infeasible, bTy=+9.75e-7 (no Farkas witness)","verdict":"diagnostic only"},
  {"solver":"SCS (Pod2 independent corrected)","result":"p=0.020408282 ~1/49, 405 iters/240s, eq 1.65e-7, ineq 5.8e-6, min eig -1.18e-4","verdict":"diagnostic only"},
  {"solver":"SCS (w17) feasibility/elastic/Farkas margin","result":"p=0.001 solved feasible (min eig -2.65e-7); p=1/49 near-feasible inaccurate; Farkas margin t_margin ~ -5.17e-7 at p=0.001 (no positive margin); all bTy>=0","verdict":"no Farkas cert; model appears feasible"},
  {"solver":"CLARABEL 0.11.1 (w08, corrected, COLUMN-major)","result":"full 32-block 4208-var: setup 33.6s, 117s for 1 iter (58s/iter), NumericalError at iter1 step0 x=0, dual stationarity 7.5e5, no solution; vq_triv 27 blocks: 47s/iter NumericalError; chordal-on slower.","verdict":"not usable; no dual candidate"},
  {"solver":"SCS pre-erratum runs","result":"WITHDRAWN (invalid +R sign; solved K_V<=0)","verdict":"not evidence"}
 ],
 "stronger_localizers":{"VQ_verdict":"valid but insufficient: corrected model numerically feasible ~1/49 at m=11; no exclusion",
  "M3":{"definition":"M3=Gram{Hw, B_0(Q0)w, V_Q w}=[[HH,HA,HA_V],[HA*,AA,AA],[HA_V*,AA,AA_V]]; principal compression of full channel Gram Gram{Hw,B_0w,...,B_{m-1}w}","blocks":10,"dims":[126,60,36,18,72,36,72,36,144,72],"svec_rows":30324,"a_m3_nnz":3489193,"validity":"valid for every protocol; stronger than K_i+K_V",
   "probe":"at corrected VQ SCS point: K0/KV PSD; M3 negative in 8/10 blocks: A2_triv -1.01e-4, B1_triv -2.48e-4, B2_triv -2.04e-4, E_triv -2.27e-4, others ~1e-6..7e-7, A1 ~ -5e-10","status":"built+validated+probed; NO SCS/CLARABEL solve yet (wrap-up); primary Round-3 lead",
   "files":"model/VQM3_full_A_M3_rowmajor.npz (sha fef0d53f...), VQM3_M3_dims.npy, VQM3_M3_meta.json, VQM3_psd_dims.npy, VQM3_psd_labels.json, VQM3_validation_at_corrF1.json; manifest VQM3_MODEL_SHA256.json (sha cb0112c1...)"},
  "full_channel_gram_probe":"Schur complement test at corrected VQ SCS point indicates violation (regularized min eig negative down to -0.086 at reg 1e-3; nullspace component 6e-3); numerically delicate due to near-singular E_i; further check needed",
  "compressions":"L_(H-V_Q)^2=[I,-I]K_V[I;-I]^T and L_VQ2=[0,I]K_V[0;I]^T are compressions of K_V; add nothing once K_V imposed"},
 "exact_certificate_status":{"farkas_dual":"NONE; corrected model numerically feasible (p*~1/49>0); SCS dual bound +0.02040739; no dual Y>=0 with D<=0; no rational_farkas exclusion manifest; no npa_degree4 manifest",
   "exact_rational_basis":"COMPLETE (w03): model/VQ_exact_rational_* (13 files), manifest sha 784c7ece86cfe7ac0e9f6a327c8b9e5e88b4871d65ad4f284433dd889a59e17a; 32 Gaussian-integer blocks, E793/E749, T_int8, Aineq44, constants, congruence maps; verify PASS. No rational dual/certificate exists.",
   "tooling":"w09 rational pipeline, w15 exact PSD up to dim 96, w10 Pod6 packaging/binding, w06 Farkas encoding — selftested only; Pod6 verifier ready",
   "caveat":"alpha*(C7⊠2) in {10,11} remains open; no corridor move"},
 "gap_subtrack":{"w19":"SHARP THEOREM: f(d)=max sum_i dim V_i = floor(7d/2) for all d>=1 (values 3,7,10,14,17,21,24,28...); proved via dual cycle inequality; exact integer vector attainments d=1..12; d=4 extremal sum14 dims (2,2,2,2,2,2,2); Round-1 SDL counterexample sum13 now exact over Q too; uniform-H subspace route dead with sharp constant floor(7d/2)",
   "w20":"projection rank bound sum rank P_b<=3d proved all d; operator bound sum P_b<=3I refuted (exact rational d=7); extensions/counterexample search",
   "w21":"numerical PSD strip-local search no T>3; exact T=3 evidence",
   "w22":"corrected trace inequality (CTI) equivalent to Local-S; new trace bound Tr(S^b S^{b+1})<=Tr(H^2)/4; exact rational d=2 counterexamples to S^b<=H,V_Q<=H; linear/Fejer/SOS obstructions; K_V scalar w=1 block only Cauchy-Schwarz; general strip OPEN",
   "w18":"K_V and scalar trace consequences do NOT imply Gap strip inequality; exact m=11 scalar point ac=b^2 saturated; general strip OPEN",
   "w23":"Round-2 audit ledger (see report)"},
 "new_round3_leads":[
  "Solve the M3-augmented model (32 VQ blocks + 10 M3 blocks, 63,372 svec rows) with SCS then high-precision/rational: M3 is valid and violated at corrected VQ SCS point (up to -2.48e-4); may partially close the gap. Files VQM3_* hashes in manifest.",
  "Full channel Gram G=Gram{Hw,B_0w,...,B_{m-1}w} (valid, implies K_i,K_V,M3): needs symmetry-reduced block build; probe indicates violation (Schur test negative) at corrected VQ point.",
  "Full degree-4 moment matrix M4 (31,809 free params; blocks up to 1592) still untested (resource-limited).",
  "Exact rational isotypic basis COMPLETE (w03, `model/VQ_exact_rational_*`); additionally w04 found 7 new valid equality rows (rank 749->756, nullity 4208->4201) to merge as a further tightening.",
  "Gap: f(d)=floor(7d/2) sharp; general strip inequality open; CTI/Local-S trace formulation (w22) is the corrected target; operator-order strengthenings all false."],
 "retractions_and_caveats":[
  "SIGN ERRATUM: initial Round-2 VQ export stored +R for VQ rows (enforced -K_V>=0); fixed ~11:23 ET; new hashes; old hashes listed in erratum are invalid.",
  "Round-1 scs_vq_probe.py p=1.697e-4 WITHDRAWN (solved invalid K_V<=0 model).",
  "Pre-erratum Round-2 runs scs_long1/scs_longF1 WITHDRAWN and moved to outputs/WITHDRAWN_prerratum/; corrected run scs_corrF1 is the only valid SCS evidence.",
  "Round-1 lead hypothesis that V_Q Gram localizer is 'the missing constraint' is REFUTED by the corrected-sign solve (model still feasible ~1/49).",
  "VQ_MODEL_INTERFACE.md doc corrections (w01): L_VQ2 is not m x representative AA block at coefficient level; float64 full-space vs float32 reduced spectrum separated. Interface final sha e0b93d1a...; manifest VQ_MODEL_SHA256 ab7f1a54... unchanged (corrected export).",
  "SCS is first-order diagnostic only; corrected SCS min PSD eig ~ -6.7e-5 means not certified feasible nor infeasible; conclusion 'appears feasible at ~1/49' is numerical.",
  "CLARABEL used correct COLUMN-major svec in w08; no solution; earlier lead bench on pre-fix export not used.",
  "Coefficients in corrected float model are float64/float32 images of exact algebraic numbers (sqrt2, sqrt10); exact rational basis pending.",
  "1,523,393 svec nnz is non-structural (Round-1 w11); exact corrected svec support 268,671 old + 3,194,867 VQ.",
  "alpha*(C7⊠2) in {10,11} unchanged.",
  "w10 packaged an exact Pod-6 dual-feasibility system from the w03 exact-rational model (vq_system.json sha256 8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3, 76 PSD blocks, L=4958) as a diagnostic template only; w06 flags that its stationarity RHS/normalisation convention (RHS=0 plus last RHS>0) differs from the standard dual-feasibility normalisation (RHS=e_p, tau RHS=0) and omits y_N*c — no certificate depends on it; must be reconciled before any real certificate is packaged.",
  "Exact rational VQ model (w03) delivered: model/VQ_exact_rational_* manifest sha256 784c7ece86cfe7ac0e9f6a327c8b9e5e88b4871d65ad4f284433dd889a59e17a. w04 additionally found 7 valid equality rows (rank 749->756, nullity 4208->4201) not yet merged."],
 "members":members}
lead["members"]=[{"name":"qd-pod1","seat":0,"assignment":"Lead: VQ model export/interface, corrected diagnostics, M3 localizer, reports","status":lead["status"],"verdict":lead["verdict"][:500],"files":sum(1 for p in (AG/"qd-pod1").rglob("*") if p.is_file()),"dir":"agents/qd-pod1/" }]+members
lead_dir=AG/"qd-pod1"; (lead_dir/"submission.json").write_text(json.dumps(lead,indent=1))
(lead_dir/"README.md").write_text("""# qd-pod1 — Pod 1 lead, Round 2 (task-41, V_Q-strengthened model)

**Status: complete honest negative + new stronger valid localizer built.** No `alpha*(C7⊠2)<=10`
certificate; `alpha*(C7⊠2) in {10,11}` unchanged.

## What happened in Round 2
- Published `VQ_MODEL_INTERFACE.md` + hashed corrected VQ model under `model/`: 32 PSD blocks
  (22 prior + 10 valid V_Q Gram blocks), 33,048 svec rows, 749 independent equality rows,
  44 inequalities, 4,957 vars, exact rational elimination T (4208 free vars), row-major
  (SCS) and COLUMN-major (CLARABEL) exports.
- **Sign erratum**: first export had VQ rows `+R` (enforcing `K_V<=0`). Caught by Pod2/Pod4;
  fixed: VQ rows `-R`, slack `b-Ax=+svec(K_V(x))` verified exactly. Round-1 `scs_vq_probe`
  p=1.697e-4 and pre-erratum Round-2 runs `scs_long1/scs_longF1` are WITHDRAWN
  (moved to `outputs/WITHDRAWN_prerratum/`).
- Corrected-sign solve: SCS full 4957-var + 749-eq run `outputs/scs_corrF1.*` reaches
  p=0.02040740 (dual bound +0.02040739, eq 1.54e-8, ineq 5.29e-9, min PSD eig -6.72e-5;
  2001 iters/944 s, time-limited). w07 reduced run stays ~0.0204; Pod2 independent
  p=0.02040828; w17 p=0.001 solved feasible. **Valid V_Q Gram localizer alone does NOT
  exclude m=11.**
- CLARABEL (w08, correct column-major): 33.6 s setup, 58 s/iteration, NumericalError at
  iter 1 — not practical at 33k PSD rows.
- **New stronger valid localizer M3** = `Gram{H w, B_0(Q0) w, V_Q w}`: 10 blocks, dims
  `[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows (each row a scaled copy of an
  existing K/VQ row). Files `model/VQM3_*`, manifest `model/VQM3_MODEL_SHA256.json`.
  Probe at corrected VQ SCS point: K0/KV PSD but M3 violated in 8/10 blocks (up to
  -2.48e-4). **No M3-augmented SDP solve was run before wrap-up** — primary Round-3 lead.
- Gap sub-track: w19 proved sharp `f(d)=floor(7d/2)` with exact integer attainments;
  w22 corrected trace inequality/CTI + obstructions; w18 shows K_V does not imply strip;
  general strip inequality remains open.

## Honest certificates
- No exact/rational Farkas dual `Y>=0`, no `npa_degree4` manifest, no `rational_farkas`
  exclusion certificate. Exact rational isotypic basis export still pending per w03.
- All SCS numbers are diagnostics only.

See `ROUND2_REPORT.md/json`, `ROSTER.json`, `VQ_MODEL_INTERFACE.md`, `model/VQ_MODEL_SHA256.json`,
`model/VQM3_MODEL_SHA256.json`.
""")
roster_obj={"pod":"pod1_quantum_upper_vq","round":2,"task":TASK,"tree":TREE,"campaign":CAMPAIGN,"headcount":len(roster)+1,"lead":"qd-pod1",
 "workers":[f"qd-p1-w{i:02d}" for i in range(1,24)],"write_scope":"runs/round2/pod1_quantum_upper_vq/","members":[
   {"name":"qd-pod1","role":"lead","seat":0,"assignment":"Lead: VQ model interface/export, corrected-sign solvediagnostics, M3 localizer, reports",
    "dir":"agents/qd-pod1","submission":{"path":"agents/qd-pod1/submission.json","status":lead["status"]},"readme":"agents/qd-pod1/README.md",
    "files":sum(1 for p in lead_dir.rglob("*") if p.is_file())}]+roster}
(POD/"ROSTER.json").write_text(json.dumps(roster_obj,indent=1))
rl=["# Pod 1 Round-2 Roster — qd-pod1 (headcount 24)","",f"Tree `{TREE}`; task `{TASK}`; write scope `runs/round2/pod1_quantum_upper_vq/`.","",
    "| seat | agent | assignment | status | dir |","|---:|---|---|---|---|"]
for r in [roster_obj["members"][0]]+roster:
    st=str(r["submission"]["status"]).replace("|","/")[:80]
    rl.append(f"| {r['seat']} | `{r['name']}` | {r['assignment']} | {st} | `{r['dir']}/` |")
(POD/"ROSTER.md").write_text("\n".join(rl)+"\n")

# ROUND2_REPORT.md
md=[]
md.append("# Pod 1 Round 2 — V_Q-strengthened degree-4 clique-localizer model (task-41)")
md.append("")
md.append(f"| Field | Value |\n| :--- | :--- |\n| Tree / task | `{TREE}` / `{TASK}` |\n| Pod | `pod1_quantum_upper_vq` |\n| Round | 2 (2026-12-21 campaign) |\n| Lead | `qd-pod1` |\n| Roster | **24** = 1 lead + 23 workers (`ROSTER.json`) |\n| Write scope | `runs/round2/pod1_quantum_upper_vq/` only; no git; no installs; no protected paths |\n| Generated | {time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())} |")
md.append("")
md.append("## 0. Bottom line (honest outcome)")
md.append("")
md.append("**No verified `alpha*(C7⊠2) <= 10` certificate; `alpha*(C7⊠2) in {10,11}` remains open.**")
md.append("")
md.append("- The **corrected-sign V_Q-strengthened** degree-4 clique-localizer model (32 PSD blocks, 33,048 svec rows, 749 eq, 44 ineq, 4,957 vars; 4,208 reduced) is **numerically feasible at m=11 near p=1/49**. Corrected SCS: p=0.02040740, dual bound +0.02040739, eq 1.54e-8, ineq 5.29e-9, min PSD eig −6.72e-5 (2001 iters/944 s, time-limited). Pod2 independent p=0.02040828. Hence **the valid V_Q Gram localizer alone does NOT exclude m=11 and no Farkas/dual D≤0 certificate exists for it**.")
md.append("- **No exact/rational Farkas dual `Y⪰0`**, no `npa_degree4` manifest, no `rational_farkas` exclusion certificate. Exact rational isotypic basis export (w03) is COMPLETE: `model/VQ_exact_rational_*` (manifest sha `784c7ece…59e17a`). CLARABEL on the 33k-row model: 33.6 s setup, 58 s/iter, `NumericalError` at iter 1 (not practical).")
md.append("- **Sign erratum (critical, caught by Pod2/Pod4):** the first export (~11:11 ET) stored VQ rows as `+R`, enforcing `K_V(x)⪯0` (invalid). Fixed ~11:23 ET: VQ rows `-R`, verified slack `b-Ax=+svec(K_V(x))` exactly. Round-1 `scs_vq_probe` p=1.697e-4 and pre-erratum Round-2 `scs_long1/scs_longF1` are **WITHDRAWN** and moved to `agents/qd-pod1/outputs/WITHDRAWN_prerratum/`.")
md.append("- **New stronger valid localizer built (M3):** `M3 = Gram{H w, B_0(Q0) w, V_Q w} = [[HH,HA,HA_V],[HA*,AA,AA],[HA_V*,AA,AA_V]]`, 10 blocks, dims `[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows. Valid for every protocol (principal compression of the full channel Gram). At the corrected VQ SCS point K0 and K_V are PSD but **M3 is violated in 8/10 blocks up to −2.48e-4**. No M3-augmented SDP solve was run before wrap-up; **primary Round-3 lead**.")
md.append("- **Gap sub-track:** general strip inequality still OPEN. w19 proved sharp **f(d)=⌊7d/2⌋** for all d (exact integer vectors; d=4 sum 14 extremal), closing the subspace-dimension question. w22 gives corrected trace formulation/obstructions; w18 shows K_V does not imply the strip inequality.")
md.append("")
md.append("## 1. Model interface and hashes")
md.append("")
md.append("- `VQ_MODEL_INTERFACE.md` final sha256 `e0b93d1a11eddb64cc75061fee05ba72f2a25497b7e90614e1d940940e4bd434` (erratum, corrected hash table, w01 doc corrections, manifest note 18+3=21 files, §8 M3 addendum).")
md.append("- `model/VQ_MODEL_SHA256.json` sha256 `ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`.")
md.append("- Corrected model hashes: `VQ_full_Apsd_rowmajor.npz` `51caee1a…b199b2ad`; `VQ_full_Apsd_colmajor.npz` `cd68fa43…70db8db9`; `VQ_red4208_Apsd_rowmajor.npz` `3d1a3a2d…5a9f8457`; `VQ_red4208_Apsd_colmajor.npz` `5fcc30dc…7b7c1724`; `VQ_full_Aeq749.npz` `c46eabc8…5c81f95e`; `VQ_full_Aineq44.npz` `0c29dca8…17126791`; `VQ_T_4208_float.npz` `a808274e…0365e212`.")
md.append("- Variables 4,957 (`old 0..391`, `X 392..411`, `E 412..1874`, `T 1875..4956`). PSD blocks 32 = 22 prior (`old:*`, `clique_K:*`) + 10 `VQ:*` dims `[84,40,24,12,48,24,48,24,96,48]`. Total svec rows 33,048 = 19,496 + 13,552. `VQ_full_Apsd_rowmajor.npz` nnz 3,463,538 (old 268,671 + VQ 3,194,867; 0 explicit zeros); reduced 4,208-var Apsd nnz 6,811,320.")
md.append("- Equality rows: 749 independent from 793 valid augmented rows (old 53 + 552 zero variables + 188 sum rules; rank 749; `Aeq793@T=0` exact with `8T` integer). Inequalities 44 rows rank 21; 19 essential / 25 implied witnesses (Round 1). Exact ranks: combined 766, nullspace 4,191 (w14).")
md.append("- svec conventions: `*_rowmajor*` = upper-triangle √2 realified, **SCS**; `*_colmajor*` = column-major, **CLARABEL PSDTriangleConeT**; verified `A_colmajor = A_rowmajor[perm]`.")
md.append("- **M3 addendum files** (`model/VQM3_*`, manifest `VQM3_MODEL_SHA256.json` sha `cb0112c1…81ead52f`): `VQM3_full_A_M3_rowmajor.npz` sha `fef0d53f…51708d70f6` (30,324×4,957, 3,489,193 nnz), dims/labels/validation JSON.")
md.append("")
md.append("## 2. Validity results (proofs)")
md.append("")
md.append("- **K_V valid:** `K_V = [[L_H²,L_HV_Q],[L_HV_Q*,L_VQ²]]` is the Gram matrix of `{H w, V_Q w}` under `⟨U,V⟩=τ(U†V)`; H and V_Q=Σ_i B_i(Q0) are self-adjoint; PSD for every protocol; equivalently `L_(cH+dV_Q)²⪰0` for all real c,d (w13 §; w01 audit).")
md.append("- **Not implied by K_i:** Σ_i K_i = `[[m L_H², L_HV_Q],[L_HV_Q*, L_VQ²]]`, only giving Schur `L_VQ² ⪰ (1/m) L_HV_Q* L_H²^{-1} L_HV_Q`; K_V gives the m-times stronger bound (scalar counterexample K_i⪰0,ΣK_i⪰0, K_V min eig −0.553).")
md.append("- **Compressions:** `L_VQ²=[0,I]K_V[0;I]^T`, `L_(H−V_Q)²=[I,−I]K_V[I;−I]^T`; they add nothing once K_V is imposed. Only `HH=L_H²` equals the K blocks' HH; `L_VQ²≠m·AA_K0` at coefficient level (w01 correction).")
md.append("- **M3 valid:** `M3=Gram{Hw,B_0w,V_Qw}` is a principal compression of the channel Gram `G=Gram{Hw,B_0w,…,B_{m-1}w}`; `B_iB_j=0` (i≠j) since Q0 is a clique; every row is a scaled copy of a K0/VQ svec row in the same H0 basis.")
md.append("")
md.append("## 3. Corrected numerical status (SCS diagnostics only)")
md.append("")
md.append("| Run | Result | Verdict |\n|---|---|---|\n| Lead corrected full 4957 + 749 eq (row-major) | p=0.02040740, dual bound +0.02040739, eq 1.54e-8, ineq 5.29e-9, min PSD eig −6.72e-5; 2001 iters/944 s | feasible ~1/49; no exclusion |\n| w07 reduced 4208 corrected (long) | p=0.02040652, dual bound +0.02040605, gap 4.7e-7, 3551 iters/1852 s; homogeneous cap {p=1} not infeasible (b^T y=+9.75e-7) | consistent; no Farkas witness |\n| Pod2 independent corrected | p=0.020408282 ≈1/49, eq 1.65e-7, ineq 5.8e-6, min eig −1.18e-4 | consistent |\n| w17 feasibility p=0.001 | solved feasible, min eig −2.65e-7 | VQ model feasible at small p |\n| w17 Farkas margin SDP p=0.001 | t_margin≈−5.17e-7 (≈0), all b^T y≥0 | no Farkas cert |\n| w08 CLARABEL corrected col-major | 33.6 s setup; 117 s for 1 iter (58 s/iter); NumericalError iter 1, stationarity 7.5e5 | not practical; no dual candidate |\n| pre-erratum +R runs | WITHDRAWN (solved invalid K_V⪯0) | not evidence |")
md.append("")
md.append("## 4. Exact certificate status")
md.append("")
md.append("**NONE.** No valid dual `Y⪰0` (corrected primal appears feasible at p≈1/49>0; SCS dual bound positive). No `rational_farkas` exclusion manifest, no `npa_degree4` manifest. Tooling: w06 Farkas encoding/selftests, w09 rationalization pipeline, w10 Pod6 packaging/binding, w15 exact PSD up to real dim 96 (selftested only), w03 exact rational isotypic basis COMPLETE (`model/VQ_exact_rational_*`, manifest sha `784c7ece…59e17a`). Pod5/Pod6 ready for Round-3 instantiation.")
md.append("")
md.append("## 5. Stronger valid localizer M3 — Round-3 lead")
md.append("")
md.append("- Built: 10 blocks, dims `[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows, 3,489,193 nnz; `VQM3_validation_at_corrF1.json`.")
md.append("- Probe at corrected VQ SCS point (`scs_corrF1_xy.npz`): K_0 PSD (min ~ −1e−14…+1e−8); K_V PSD (min +5.1e−5…+4.9e−4); **M3 negative** in A2_triv −1.01e−4, A2_std −6.8e−7, B1_triv −2.48e−4, B1_std −3.5e−6, B2_triv −2.04e−4, B2_std −1.1e−6, E_triv −2.27e−4, E_std −4.2e−6 (A1 ≈ −5e−10/3e−10 numeric).")
md.append("- Full channel Gram Schur-complement probe at same x indicates violation (regularized min eig negative: −2.4e−4 at reg 1e−2, −8.6e−2 at reg 1e−3; nullspace component 6.0e−3), numerically delicate due to near-singular E_i.")
md.append("- **Not solved**: no SCS/CLARABEL run on the M3-augmented (32+10 block) model before wrap-up. Round 3 should append `VQM3_full_A_M3_rowmajor.npz` to the corrected VQ model (row-major; PSD dims `VQM3_psd_dims.npy`, 63,372 total svec rows, nnz 6.95M), run SCS then high-precision/rational.")
md.append("")
md.append("## 6. Gap sub-track (Round 2)")
md.append("")
for k in ["w19","w20","w21","w22","w18","w23"]:
    md.append(f"- **{k}**: {lead['gap_subtrack'][k]}")
md.append("- **Status:** general Gap strip inequality `Tr V_{P_a}≤3` for d≥4 OPEN; no counterexample; no alpha*≤10 claim.")
md.append("")
md.append("## 7. Retractions / caveats")
md.append("")
for c in lead["retractions_and_caveats"]:
    md.append(f"- {c}")
md.append("")
md.append("## 8. Seats / deliverables (24)")
md.append("")
md.append("| seat | agent | assignment | status | dir |\n|---:|---|---|---|---|")
for m in [{"seat":0,"name":"qd-pod1","assignment":"Lead: VQ model export/interface, corrected diagnostics, M3 localizer, reports","status":lead["status"],"dir":"agents/qd-pod1/" }]+members:
    md.append(f"| {m['seat']} | `{m['name']}` | {m['assignment']} | {str(m['status']).replace('|','/')[:90]} | `{m['dir']}` |")
md.append("")
md.append("## 9. Reproduction")
md.append("")
md.append("From repo root with `CUDA_VISIBLE_DEVICES=\"\" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`: lead scripts `agents/qd-pod1/scripts/{export_vq_model,run_long_scs_full,probe_channel_gram,build_m3_blocks,assemble_round2_report}.py`; see each `agents/<agent>/README.md` for per-seat commands.")
(POD/"ROUND2_REPORT.md").write_text("\n".join(md)+"\n")
(POD/"ROUND2_REPORT.json").write_text(json.dumps(lead,indent=1))
print("wrote ROSTER/ROUND2_REPORT; members",len(members),"missing_sub",[m['name'] for m in members if m['status']=='missing_submission'])
