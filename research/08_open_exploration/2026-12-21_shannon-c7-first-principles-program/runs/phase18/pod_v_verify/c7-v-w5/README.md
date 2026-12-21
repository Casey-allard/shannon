# c7-v-w5 (Phase 18) — R_J/R_full valid; no negative/below-H optimizer found; R_full ordering correction; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (4 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/{rj_rfull_independent_check.txt,prior_art_phase18.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **R_J and R_full are both valid lower bounds; direct searches found no
  R_J≤0, no R_full≤0, and no value below H.** Minimum both remains **H n3 u1
  +.081251211088653** (E C=[.58784718,1,1], Cfull .58784718, target .45003705,
  c=.027083737); H×H .162502422177=2H. Other values: p1 n1 both .2049999034
  (R2 .2639630262); p2 n2 RJ .2346965315,Rfull .2609146756,R2 .3114687461;
  p1⊗p2 .4396964349/.4659145790; S62 .21074461/.24157123; S65orig
  .23244166/.25948500; p* .25273391/.23834819; S20 .19338871/.21028498;
  uniform n1/2/3 both .70359941/1.40719882/2.11079823. My independent
  evaluator (`outputs/rj_rfull_independent_check.txt`) matches w5/Pod V:
  p1 both .2049999034,Cfull .7097372833; p2 RJ .234696531457,Rfull
  .260914675613,Cfull .612973524595; uniform n2 both1.40719882157.
- **Optimization/numeric evidence (local only):**
  - Pod S w1 P3 SLSQP from H_eps1e-2/1e-3 returns H RJ .08125121104/
    .08125121111,Rfull .08125121109; one Rfull start failed nit1 at
    .08243865>H; 12 random LP vertices min both .48490059; slopes H→vertices
    min RJ1.64067,Rfull1.04471; H→uniform slopes2.19117/1.18632; gradient
    finite/analytic matches.
  - Pod E w2 98 P3 points any≤0 false, min both H; 7 slopes positive;
    projected gradient from interior Rfull .093238→best .081731238
    (improvement .0115068, still >H).
  - Pod E w1 n1 best p1 both .2049999034; n2 best p2 RJ .23469653,Rfull
    .26091468; n3 500 mixtures/100 dirs min H. Pod E w4 192 rows n2/n3
    any RJ≤0 []/Rfull≤0 [], min H; n6 HxH+Hc/uniform rays positive Rfull
    t=.001 .163222/.163888,t=.01 .16989/.17651,t=.05 .20383.
  - Pod S w3 12 n3 vertices min RJ .50921057,Rfull .47428273; 60 mixtures
    .57579958/.49898016; 7 coset lines min H. Pod S w2 n6 p_outer
    RJ2.23911226,Rfull2.18475050,R2 2.30191149; ray t=.001 RJ .16465423,
    Rfull .16294622,R2 .16528311 > H×H .16250242; t=.01 higher.
- **No global/uniform proof, no counterexample.** Searches are local/numeric
  finite samples (SLSQP/multistart/random/rays/mixtures). **H is boundary and
  non-C²** (deterministic rows C=1); no Hessian/convexity certificate.
  Interior gradients can be negative; that is not a contradiction to H being
  best known constrained point. Failed SLSQP start disclosed `.08243865>H`.
  No `R_J≥c n`/`R_full≥c n` proof; no TRMI proof.
- **R_full validity/ordering correction:** valid by full-row Rényi-2
  `H(K_x)≥−ln C_x` plus Jensen over x → `H(Y|X)≥−ln C_full`. **R_full≤R2 is
  not a theorem / not ordered:** arbitrary joint q1=(.9,.05,.05),
  c2=(.9,.5,.5),C1=.815 gives `E lnZ−ln Cfull=−.056048` ⇒
  `R_full−R2=+.056048>0`. That only breaks the ordering claim, not validity;
  both remain valid below H−L. All tested structured q happen R_full≤R2.
  Phase17 synthesis and Phase18 brief now accept R_full valid; earlier root
  "empirical only/unproved" misclassification corrected; my Phase17 interim
  messages recorded. w5 audit PASS.
- **Carried:** α(C7⁴) authority ONLY `108≤α≤112` (Lean114); never108 upper;
  α(Q_H²)=21 exact finite; m4 exact state; θ(Q),θ-tightness,Θ(C7) open; no
  Pod T phase18; corridor unchanged.
- **Hygiene:** Phase18 root docs absent at final poll (Pod E/S/V worker
  outputs present); no `.npy` from me; Pod S w1/w2/w3/w4/w5 outputs present;
  ordinary Hessian at H nonexistent; no induction/potential proof. **No
  complete proof; no corridor movement.**

## ERRATUM 18:00 ET — R_full vs R2 ordering sign corrected

The Phase17 w3 "arbitrary-joint counterexample" was a sign error; I had
mis-signed it in Phase17 as R_full>R2. Receipt: E_lnZ=−.368706347889,
ln C_full=−.312658058522, difference E lnZ−ln C_full=−.056048289367.
`R2−R_full = −(ElnZ−lnCfull) = +.056048289367 > 0`, so
**R_full=.3126580585 < R2=.3687063479**; the inequality HOLDS at this
arbitrary joint. Phase18 root E's retraction is correct. No counterexample to
R_full≤R2 is known; universal theorem unproved; all tested structured q
satisfy it. R_full remains a valid lower bound on H−L. R_full is not ordered
vs R_J/R_rep (p2 etc). My Phase17 deliverable files are read-only and retain
the sign error; this Phase18 deliverable supersedes it. No impact on any
Phase18 optimizer/numeric result or on "no complete proof".
