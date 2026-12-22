# c7-v-w1 — Phase-34 independent exact verifier/reproducer

Worker `c7-v-w1` (Pod V, lead `c7-pod-v`), Phase 34 (goal round 33),
shared task-172, tree `tree-6be26c8968d658d3`. **Write scope:** only
`runs/phase34/pod_v_verify/c7-v-w1/`; phase0–33 and other pod dirs read-only.
Pinned env `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`. No git/installs/pycache.
Baseline docs `README_phase33_baseline.md`, `submission_phase33_baseline.md`;
phase33 hash baseline `outputs/phase33_hashes_baseline.json`.

---

## 1. Answer

**No complete proof of Θ(C7) exists in the audited Phase-34 materials; no
counterexample to R2/R_phi positivity or to H−L/Θ.**
No equality `Θ(Q_H)=θ(Q_H)`, no strict asymptotic bound `Θ(Q_H)<θ(Q_H)`.
Corridor unchanged `3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority `108≤α(C7⁴)≤112`, Lean114).

**n18 6D hitting-plane construction and exact P18 membership independently
verified; no R2≤0/R_phi≤0 and no drop below n9 R2 .006290758767 or global
n9 R_phi .429682791149.** Best n18 R2 +.012581517534 = 2× n9 at
n9best⊕n9best; best n18 R_phi +.984583735418 at n6 K*³; E w4 partial
observed R_phi .961995953222. R_full/R_J can be negative; R2/Rφ survive.
Pod S w1/w2/w4 delivered no outputs at snapshot; E results complete.

**n18 exact geometry and own independent evaluation**
* Own `scripts/audit_n18_hitting_phase34.py` →
  `outputs/n18_hitting_phase34_audit.json`; own evaluator receipts
  `outputs/n18_own_audit.json`.
* Every independently evaluated n18 plane: K dim6 **size 7^6=117649**, all
  **117648 nonzero codewords hit {3,4}**, K∩D18={0}, K⊥ size
  **7^12=13,841,287,201**, D=K⊥∩{−1,0,1}^18 size **1287–3035**, Z/7^12=
  θ^-18 (m matches), **H−L=12ln7−18lnθ=+1.7642078122227147**. MITM split9+9:
  3^9=19683 signed halves each, syndrome in F7^6, match sL+sR=0; weights
  u1^wt/Z; trie DP over18; target=Ea ln1/u; R2=ΣE[−lnC_i]−target; R_phi=
  ΣEφ(C_i)−target; R_J=Σ−lnEC_i−target; R_full=−lnC_full−target. Own
  matches E w2/E w1/E w4 minima. Theory: PG(5,7) 19608 points/117648
  nonzero vectors; K hitting iff 36 affine hyperplanes l_i=±3 cover K\{0}
  (each7^5=16807 vectors; earlier “18 hyperplanes” for n15 wrong count
  corrected to 2n); K⊥ 7^12.
* **E w2 48-plane scan:** any_R2_le_0 false, any_Rphi_le_0 false. Minimum
  **R2 +.012581517534206998 at n9best⊕n9best** (D1521,
  Ea5.602487911091446,target3.299095630073618,
  C_full.03668280362492987,R_full+.006351569737588214,
  R_J−.04164514019949905,R2+.012581517534207,
  R_phi+1.032863149578009=2×n9 .516431574789); minimum **R_phi
  +.984583735418306 at n6 K*³** (D1331,Ea5.311174672817636,
  target3.127552157490829,C_full.0379280061692116,R_full+.1445133332356403,
  R_J−.0611943598791003,R2+.0922413239248541,Rphi+.984583735418306).
  R_J negative4/48,min−.061194359879100; R_full negative37/48,min
  **−.9153307374491972** at `shear_n6lead3_3` (D3035,R2 .779457161779368,
  Rphi1.214490181399403). Own independently reproduces min R2,min Rphi,
  min Rfull,n6lead³ with exact geometry. All shears above direct minima;
  no drop below n9 R2 .006290758767 or global n9 Rphi .429682791149.
* **E w4 partial-complete:** direct sums8, 40 permutations minR2
  .012581517534206554,minRphi **.973515619140342** (improved vs1.03286);
  shears≥50 evaluated/hits minR2_observed .012581517534205666,
  minRphi_observed **.9619959532215581**; negative_R2/Rphi lists0;
  `below_n9_R2:[]`; killed at deadline partial (shear run), D1287–2197;
  no negative/no drop below n9. E w5 status PASS.
* **Pod S:** w3 theory output present; w1_n18_direct,w2_n18_shears,
  w4_n18_search scripts exist/processes running at snapshot but **no output
  JSON/npy delivered**; w5 early pass:false/audit_complete:false only
  calibrated n9best⊕n9best; no Pod S candidate/minima auditable. No
  contradiction to E results, but Pod S claims not verified.

**Carried (unchanged):** Phase33 late result per synthesis: Pod S w2 saved
complete rational interval certificate for n9 baseline G3, Pod V reran and
reproduced; certified R_J∈[−.020822570210624846,−.02082256958379069],
ΣG3∈[.027084888837970462,.027085285701556237], R_J+ΣG3∈
[.006262318627345616,.006262716117765551]; **R2≥.006262318627345616>0
rigorously at n9 best-R2 baseline**; c3≥.00069581318081618; local only,
actual R2 not fully certified (shortfall~3.16e−6), no all-n. Phase33 final
snapshot predated this output; synthesis supersedes interval-absent status.
barG distribution-free worst-case=G2 .019878462866,RJ+=−.000944107234<0;
actual barG .027110716433 relies crystal-specific support classes. G3
local fixed-moment positive but constant Y gives G3=0 so not
distribution-free positive; G4/G5 numeric (G4 .027110549883,
RJ+G4 .006287979784>0; G5 .027113359529 matches; dual grid violations
≤6.6e−8 numeric only). Phase32 C_i≥1/3 true for sequential C_i (support≤3;
own baseline minC .530629,closest mixture .334492>1/3); C_full distinct
.191527553<1/3,Y_full>ln3; L=ln3 G2 fails n9; support-class Gcond own
Σ .027110716433,RJ+=.006288146333>0; G_stratified invalid; G_det_mass
numeric. No R2≤0/Rφ≤0 counterexample. n9 global R2+.006290758767,Rφ
+.429682791149; n15 best R2+.028246190992524234,Rφ+.726389806580 positive;
n15 E w2 R2neg0 min+.037037866742,Rφneg0 min+.808879819899,RJneg2,
Rfullneg263; n12 best R2+.043910864451,Rφ+.573899143626 no R2/Rφ≤0; n6
K*/lead and exhaustive no R2/Rφ≤0; RJ/Rfull negative real n6/n9/n12/n15.
Phase31 coset-simplex 343 vertices baseline;pairwise342 no R2/Rφ≤0;full343
not completed;L=ln7 envelope failed;w1Yidist erroneous. Phase26
superadditivity FALSE; arbitrary nonface n2 RJ/R2 negative; PodS lead/w1
violations unreproduced; crystals not in Pn; iteration no all-n gap.
Phase25 P2 higher-degree certificates absent (orbit counts d0..6[1,1,10,
73,808,7639,67224],cum[1,2,12,85,893,8532,75756]; d5 LP no output; module2
SOS17426 vars/2925 constraints/Aaug nnz764070 timeout no status/Gram/eigs/
residual/cert/Farkas; d3/d4/level1 numeric infeasible only; d5/d6 ranks
unknown; Hessian evidence only). Corrected P2 vertex .159996678354<p2
.161684456312<p1² .384305579362<uniform .959181065323; B1 min
.170320517586(w2)/.171582642(w4)/.172510703(w1 own),no B1≤0,p2 still
sampled min B2/RJ .226114669/.234696531; Phase23 t65 Q .159996678<p2
.161684456,Rfull .226431399<p2 .260914676 while RJ .282407662,B2
.257748344>p2. Phase21 Handelman numeric only; K2 bounds R2 only;
corrected mixture Cfull .199885639488,Rfull .403201620267/per n
.067200270>cH; prior .11489899/.01914983 retracted. V≡1 fails p1;
finite-DAG harmonic equivalence only; roots≤1 at cH;no universal V/ρ
proof; support bound refuted at H×H n6; m4 QH² best225,no code≥226;
225≤α(QH²)≤299(θ²299.548039152,no improvement;rowfibre LP321.5625/MILP
dual320 weaker);no α≥260/290/300 or θ-tightness proof;α(QH²)=21;
Phase13 exact α1123=15,0123=14,1122=14,1113=15,1112=15;deg68∈{14,15};
nontight0113=14,0012=10. α(C7⁴)=108 never upper;Phase12 n2 LB1/16
invalid/correct0;Phase11 lower .0908519569864053 valid separately;
CE/Fourier refuted;no new Θ bound.

## 2. Files / receipts

```
c7-v-w1/
├── README.md, README_phase33_baseline.md, submission.md,
│   submission_phase33_baseline.md, submission.json
├── shannon_calib/, certificates/, data/
├── scripts/ selftest_phase34.py, audit_phase34_claims.py,
│           audit_n18_hitting_phase34.py, audit_weak_trmi_linear_K.py,
│           audit_weak_trmi_conditional.py, run_all.sh, build_certificates.py,
│           selftest.py, hash_manifest.py, check_hashes.py (+ carried)
└── outputs/ selftest_phase34.json/txt, phase34_claim_audit.json/txt,
    n18_hitting_phase34_audit.json/txt, n18_own_audit.json,
    weak_trmi_linear_K_audit.json/txt, weak_trmi_conditional_audit.json/txt,
    phase33_hashes_baseline.json, build_certificates.txt, selftest.json/txt,
    hashes.json, check_hashes.txt
```

**Final:** no complete proof/equality/strict bound; no R2≤0/Rφ≤0
counterexample. n18 exact P18 own-verified: K117649 all117648 hit,K∩D18={0},
Kperp7^12=13841287201,D1287–3035,m=θ^-18,H−L=1.7642078122227147. E w2
48 planes R2 neg0 min+.012581517534206998 (n9best⊕n9best=2×n9),
Rφ neg0 min+.984583735418306(n6K*³),RJ neg4 min−.06119435988,Rfull neg37
min−.91533073745; own matches. E w4 partial perms/shears no negative/no
below-n9 R2,minRφ observed .961995953222; D1287–2197; killed partial.
Pod S w1/w2/w4 no outputs at snapshot; w5 early incomplete. No drop below
n9 R2 .006290758767 or global n9 Rφ .429682791149; R2/Rφ survive; no all-n
proof; no Θ bound; corridor unchanged; α(C7⁴)=108 never upper. Phase33
late rigorous G3 interval cert n9 baseline carried per synthesis.
