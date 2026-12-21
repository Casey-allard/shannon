# LEDGER (Phase 18) — Pod E, task-123

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** unchanged 6.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved`, `valid`, `corrected`, `unproved`, `lab`, `open`. No
unconditional Theta bound; EOH out of scope.

| ID | Item | Phase-18 results | Status |
| :--- | :--- | :--- | :--- |
| C1 | **R_full correction** | R_full=−ln C_full−target, C_full=E_q[ΣK_x²]=m^{-2}Σp_xp_y²W²; valid lower bound on H−L via H(Y|X)≥E_x(−lnC_x)≥−ln E_xC_x; not ordered vs R2 in general; w3 Phase17 arbitrary-joint counterexample sign reversed and retracted (q1 etc E[−lnZ]=.368706>.312658=−lnC_full ⇒ R_full=.312658≤R2=.368706); tested structured rows R_full≤R2 empirical only; R_full valid search target | **valid/corrected** |
| S1 | **w2 n3 face optimization** | W3 rank125 nullity/face dim218; p=H+Nz; 98 points all positive min H .0812512111 both; any≤0 False; R_J right slopes 1.81757–2.19117, R_full 1.08918–1.22579 all positive; segment minima >H (R_J .08143–.08147,R_full .08136–.08137); SLSQP R_full .0812512120, R_J .0812612356; Powell R_full .0812512111=H; interior projected-gradient R_full .09323800→.08173124 toward H never below; gradient norm9.1577; nonexhaustive | **lab negative-coverage** |
| S2 | **w1 n1/n2 optimization** | fast evaluator≤1e−13; n1 SLSQP p1 min R_J=R_full .2049999034; n2 SLSQP p2 min R_J .2346965315,R_full .2609146756; n3 500 mixtures/lines/100 kernel directions H min .0812512111; no below-H/negative | **lab** |
| S3 | **w4 LP/mixtures/n4–6** | n2 60 LP min R_J .29334439/R_full .26174244; 80 mixtures min .60897384; n3 25 LP min .48759280/.45416616; H mixtures all above H; n4 products p2² .46939306/.52182935,p1⁴ .81999961,p1²⊗p2 .64469634/.67091448,p1⁵ 1.02499952,S20² .38677742/.42056996; n6 R_full mixtures around H×H .162502423 all ≥base (coset .163888.. .865219; uniform .163222..4.221596); s=.6 S62 .21074461/.24157123,S65 .23244166/.25948500,p* .25273391/.23834819,S20 .19338871/.21028498,Hdef .16662106; tensor additive | **lab negative-coverage** |
| S4 | **w3 rays/tensorization** | H→uniform/p1³/p1⊗p2 rays all increase (t=.001 R_J .083443/.083299/.083182, R_full .082439 all); H local min along tested rays; C=[.5878,1,1] no ordinary Hessian; tensor R_J/R_full additive products,C_full multiplicative; if H min P3 then H×H min product subset P6; non-product P6 not covered; no uniform proof; caps .02708374 H/H×H | **lab/obstruction** |
| O1 | **Uniform proof/open** | No proof R_J≥c n or R_full≥c n; per-level delta H (+.381276,−.150012,−.150012); S62/S65 level3 negative; R_full no per-level split; C_i∈[1/3,1], C_i=1 deterministic; no KKT/PZ/potential link; H global minimizer over full 218-dim face/P6 open. Missing lemma: global cross-coordinate/potential/KKT/optimization certificate or certified counterexample R≤0 | **open** |
| K1 | **Conditional chain** | R_J≥c n or R_full≥c n ⇒ H−L≥c n ⇒ TRMI(c/lnθ)>0 ⇒ conditional Θ<θ via Phase-7; H c=.02708374→β≈.02258. All conditional/unproved | **conditional** |
| A1 | **Audit (w5)** | PTC PASS 6/6: core.constants; evaluator.known_values_and_validity; R_full.non_ordering_witness; tensor.additivity; audit.phase18_member_claims; audit.phase18_inventory. Independent evaluator matches known values within3e−6; all five bounds positive all19 rows; no negative; R_full validity corrected; w2 late but present | **audit PASS** |

## Verdict

- **Direct search found no R_J≤0, no R_full≤0, no point below H u1
  `.0812512111`; no certified counterexample.** n3 face optimization 98 points,
  n1/n2 SLSQP, w4 LP/mixtures/n4–6 R_full all ≥ H/H×H; H boundary local min
  along all tested rays/slopes positive.
- **R_full valid on H−L (not ordered vs R2; w3 prior sign-error retracted);
  R_J valid≤R2.** Both min H `.08125121`, H×H `.16250242`, positive all
  tested.
- **No uniform proof of R_J≥c n or R_full≥c n; missing global proof/certified
  counterexample.** If proved ⇒ positive weak TRMI and conditional Θ<θ; no
  unconditional Theta bound; corridor unchanged; EOH out of scope.
