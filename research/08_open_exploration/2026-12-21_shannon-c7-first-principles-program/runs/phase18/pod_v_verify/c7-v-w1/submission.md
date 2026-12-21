# c7-v-w1 — Phase-18 submission

**Worker:** c7-v-w1 (Pod V; lead c7-pod-v). **Phase:** 18. **Tree:**
`tree-6be26c8968d658d3`. **Shared task:** task-125. **Write scope:** only
`runs/phase18/pod_v_verify/c7-v-w1/`. Pinned env as assigned. Baseline docs
`README_phase17_baseline.md`, `submission_phase17_baseline.md`.

## Verdict

**No complete proof of Θ(C7); no equality Θ(Q_H)=θ(Q_H); no strict upper
bound Θ(Q_H)<θ(Q_H); corridor unchanged**
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`.
**α(C7⁴)=108 NEVER upper** (authority108≤α≤112, Lean114).

## 1. R_full validity and R_J/R_full values

Own `scripts/audit_rj_rfull_phase18.py` → `outputs/rj_rfull_phase18_audit.json`.
`C_full=Σ_x p_x C_x=Σ_x p_xΣ_yK_x(y)²=m^{-2}Σp_xp_y²W²`; R_full=−ln C_full−
target. Rényi-2 per row H(K_x)≥−ln C_x; average+Jensen ⇒ H(Y|X)≥−ln C_full
⇒ **R_full≤H−L valid**. R_full not ordered vs R2 in general (abstract-joint
witness R_full4.4394>R2.0173); window tested rows R_full≤R2; earlier w3
counterexample sign reversed. Our Phase17 "exploratory" wording superseded.
Own values:
| point | C_full | R_J | R_full | R2 | R_rep | Rφ | H−L |
|---|---:|---:|---:|---:|---:|---:|---:|
| p1 n1 | .709737283 | .20499990 | .20499990 | .26396303 | .20499990 | .32795693 | .32837590 |
| p2 n2 | .612973525 | .23469653 | .26091468 | .31146875 | .25355816 | .43168535 | .44801049 |
| p1² n2 | .503727011 | .40999981 | .40999981 | .52792605 | .40999981 | .65591386 | .65675179 |
| p1³ n3 | .357513840 | .61499971 | .61499971 | .79188908 | .61499971 | .98387080 | .98512769 |
| p1⊗p2 n3 | .435050164 | .43969643 | .46591458 | .57543177 | .45855807 | .75964228 | .77638639 |
| H n3 u1 | .587847183 | **.08125121** | **.08125121** | .08125121 | .08125121 | .15249066 | .29403464 |
| H s=.6 | .533160638 | .16662106 | .16662106 | .16662106 | .16662106 | .19729846 | .35907207 |
| uniform n1/n2/n3 | .362993941/.131764601/.047829752 | .70359941/1.40719882/2.11079823 | same | same | same | .73993289/1.47986578/2.21979867 | .74664826/1.49329652/2.23994478 |
| H×H n6 | .345564310 | .16250242 | .16250242 | .16250242 | .16250242 | .30498133 | .58806927 |
Own rows: R_J≤R2, R_full≤R2, R_full≤H−L, all positive. R_full>R_J at
p2/p1⊗p2 (+.026218145 each), equal at H/powers/uniform/H×H. Pod E w5 PASS
matches pilot within3e-6; S62 .21074461/.24157123; S65 .23244166/.25948500;
p* .25273391/.23834819; S20 .19338871/.21028498; H×H .16250242.

## 2. Optimization / proof claims

* Pod S w1 n1/n2/n3 SLSQP/random/LP vertices/rays: best H R_J=R_full=
  .0812512111; random vertices RJ≥.47,Rfull≥.41; slopes H→uniform
  R_J+2.19117,R_full+1.18632; H→vertices positive; tiny SLSQP .081251211036
  (~5e−11 lower) has p_min−2e−13, numerically H — not genuine; no
  Hessian/global certificate.
* Pod E w4 192 rows incl 60 n2 LP vertices,25 n3 LP vertices,random mixtures,
  n4/n6 products: min_RJ_all=min_Rfull_all=H t=0; any_RJ_le_zero[],
  any_Rfull_le_zero[]; no negative/below-H.
* Pod S w3: 12 n3 vertices min RJ.50921/Rfull.47428;60 mixtures
  .57580/.49898; coset lines return H; n2 random >H; n6 nonproduct saved R_J
  .94445+ >H×H .16250242. Pod S w4 rays finite positive (deterministic
  C_i=1−a_i t gives −ln(E C_i)≈a_i t; no φ +∞ barrier for R_J/R_full);
  p_outer R_full=2.184750498,target1.858618357>H×H; no negative first-order
  direction. No uniform/analytical/induction proof; H boundary deterministic
  rows/ordinary Hessian unusable; no local/global certificate; no R_J≤0/
  R_full≤0 counterexample.
* Valid hierarchy R_J≤R2≤Rφ≤H−L, R_rep≤R2≤H−L, R_full≤H−L. R_full and R2
  unordered generally.

## 3. Carried

Support bound H(Y|X)≥EL refuted at global H×H n6 (EL2.196965>EH1.488143;
Sgap1.296891>gap.588069), empirical only. m4 Q_H² best225, no code≥226;
**225≤α(Q_H²)≤299** (θ²299.548039152,θ′=θ no improvement;rowfibre
LP321.5625/MILP dual320 weaker); no α≥260/290/300 or θ-tightness proof.
α(Q_H²)=21; Phase13 exact α:1123=15,0123=14,1122=14,1113=15,1112=15;
deg68∈{14,15}; nontight0113=14,0012=10. α(C7⁴)=108 never upper; Phase12 n2
LB1/16 invalid/correct0; Phase11 lower .0908519569864053 valid separately;
CE/Fourier refutations carried; no new Θ bound.

## 4. Receipts

`outputs/selftest_phase18.json`, `outputs/phase18_claim_audit.json`,
`outputs/rj_rfull_phase18_audit.json`,
`outputs/weak_trmi_conditional_audit.json`, `outputs/weak_trmi_linear_K_audit.json`,
`outputs/hashes.json`, `outputs/check_hashes.txt`. Hash manifest mirrored in
`submission.json`.
