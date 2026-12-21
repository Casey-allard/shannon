# LEDGER (Phase 1) — Pod E, task-53

**Timeline:** `tree-6be26c8968d658d3` · **Lead:** `c7-pod-e` · **Roster:** 6 unchanged
(`c7-pod-e`, `c7-e-w1..w5`). **Corridor unchanged**
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
Labels: `proved` (all-n written), `exact` (exact finite computation), `candidate`
(definition + calibration, all-n open), `obstruction`, `refuted-subclass`,
`closed-direction`, `lab` (numeric only), `open`. No finite/lab is a Theta bound.

## 1. Primary objects

| ID | Object / statement | Phase-1 positive steps | Phase-1 negative steps / obstructions | Status |
| :--- | :--- | :--- | :--- | :--- |
| E1 | **TRMI(1/8)**: `Delta_n(s;p) >= (1/8) I_q(X;Y)/n`, all n, `s in [u1,3/5]`, global minimizers; plus non-crystallinity | exact n=1 interval certificate `[277479/500000,3/5]` (150 Fraction cells): `G>=0.1943037845` (β=1/8), `>=0.1752811101` (β=1/7), certified ratio lower bound `.3073986662`; holds n=2 KKT (.163601 at 3/5), n=3 p* (.145288), n=4 products (.163601); S62/S65 hold narrowly (.127298/.137190); no local-KKT violation found (n=1 15, n=2 99, n=3 60/50); product-additive stability | no all-n proof; no global counterexample in window at n=3/4; **certified-GLOBAL counterexample outside window** at n=2 crystal s=.70-.95 (ratios .06071-.06163 <<1/8), s=1 crystals fail; local p*-branch crosses 1/8 near s≈.615-.6175 (n=3), S16 branch near .659499 (n=2), exact bracket [.659,.660]; n=3 p* global open; H>=(9/8)(-ln m) fails S62; water-filling entropy bound short at S62 by .00419; symmetry averaging invalid; non-crystallinity naive route closed | **candidate** (unproved all-n); empirical sharp β up to `.1452883` at p* (global open); stated β=1/8 margin +.02029; conditional Θ<=`3.3093664483` (improved) |
| E2 | **EOH(9/20,1/2)**: `Delta_n(s;p) >= (9/20) Lambda_n(s;p)^{1/2}`, all n, `s in [14/25,3/5]`, global minimizers; plus `Lambda>0` | holds n=1 exact global (window min .6800359 at .56; extended [u1,1) min .4812118 at s_A=.618034), n=2 KKT (.4688713 at 3/5; .503633 at .56), n=3 p* (.4521595), n=4 p2xp2 (.4688713); dense grids n=1/n=2 pass; product stability via sqrt concavity | **refuted as KKT/local inequality** at S62/S65 (.340542/.358362); no all-n proof; **certified-GLOBAL counterexample outside window** at n=2 crystal s=.70-.95 (.30190-.30952 <<.45); EOH local S20 branch crosses .45 at s≈.612057 exact bracket [.612,.613]; phase boundary s1*=.618034 ratio .432884; at s=5/8 KKT ratio .432829 fails; n=1 Rényi-only too weak (.1162 vs .1621 at p*); cap-defect weak (.002812); non-crystallinity open | **candidate on stated window** (unproved all-n); empirical sharp c up to `.4521595` at p* (global open); margin +.002159 (0.48%); conditional Θ<=`3.3165633946` with non-crystallinity |
| E3 | Exact cap-defect KL identity | `n Delta = H(p)+log m_n = sum p_x log(m_n/p_x)`; at KKT `K_xx=p_x/m_n` ⇒ `nDelta=E_p[-log K_xx]` | proved all n (w3) | none | **proved** |
| E4 | Universal all-n/all-p bounds | `eta=1-q_x>=Lambda_n`; `q_x<=1-Lambda`; `||p||^2<=m(1-Lambda)`; `Delta >= log(1/q_x)/n >= -log(1-Lambda)/n >= Lambda/n`; `(nLambda)^2(1/eta-1)<=Var_q(a)<=n^2Lambda(1-Lambda)` | verified 28 phase-0 rows + S62/S65 margins >=-2.2e-16 | too weak for targets (at p*: .16279 vs Λ/n=.04321) | **proved** |
| E5 | New I_q–Lambda–m envelope | `L1=-log m1`; `L1(s) <= (1/n)log(1/m_n) <= log vartheta`; `L1(s)-Lambda log(1/s) <= I_q/n <= log vartheta - Lambda log(1/s)`; `I_q/n >= c_I(s)=L1(s)-log(1/s) >= log(vartheta u1)=.6103992818` (`.670308` at s=3/5) | proved all n; improves phase-0 L0; verified all rows | none (sharpened lower bound) | **proved** |
| E6 | Tensorization / product stability | Delta,Lambda size-weighted averages under products, I_q additive; TRMI product-stable, EOH product-stable; product ratios at s=.6: p1² .68927, p1p2 .55018, p2² .46887, p2p* .45884, p*² .452159 | proved; products n=2,3,4 exact KKT | product induction cannot start: non-product wins at n=2 (`m1^2=.09420645>m2=.09325707`) and n=3 (`m3=.02843799<m1m2=.02862346`) | **proved tool** |
| E7 | Symmetry / within-support global structure | global min ⇔ KKT + copositivity of `W_s^{⊗n}-m_n J` on `R_+`; within-support global ⇔ `K_T>=0` = local SOSC; all positive reweightings/same-support exchange/symmetry averaging reduce to it; 2-point principal cuts automatic m<=1/2 | proved (w1,w3); symmetry averaging invalid: D7 wr S2 average of p2(.6) raises energy .09325707→.09877551 (1.0592x; `W_s` indefinite for s>u1) | genuine global content is outside-support copositivity only; no quantitative entropy inequality extracted | **proved structure / open proof** |
| E8 | Non-crystallinity | needed in both lemmas (TRMI fails at exact crystals; EOH floor trivial at Λ=0) | at s=1 uniform max-code global minimizers exist (Delta=Lambda=0, I_q=ln alpha_n); n=1 exact Branch A/B have m_n<1/alpha_n for s<1 | naive product-vs-code route **closed direction**: `m_n<=m_k^{n/k}<1/alpha_n` needs `Theta<1/m_k^{1/k}` (upper bound on Θ), while all feasible bases >=1/vartheta; at s=3/5 `1/m1=3.2580645<Theta_lo`; earlier reversed-direction claim retracted | **open** (separate obligation) |
| E9 | Sharp constants / interval data | n=1 exact global: TRMI window [u1,.6] min .3093796 at u1; EOH [.56,.6] min .6800359 at .56, extended [u1,1) min .4812118 at s_A; n=2 KKT at 3/5: TRMI .1636008, EOH .4688713; n=3 p*: .1452883/.4521595; n=4 best product p2xp2: .1636008/.4688713; overall candidate mins at p* (global open) | all exact rational for n=1,n=2; p* exact KKT; n=3 other-s and n=4 FISTA/active-set are lab/numeric | if p* global, β>`.1452883` fails TRMI and c>`.4521595` fails EOH at p*; EOH margin only 0.48%; intervals: EOH local boundary ~.612057; TRMI local ~.615-.6175 (n=3) / .659499 (n=2); certified-global failure at s>=.70 for both; s=1 degeneracies | **exact/lab data** |
| E10 | Certified-global outside-window counterexamples | n=2 S13=9K1+K4 crystal phase: Stage-30 certified global at s=.70,.75,.80,.85,.90,.95; exact m=1/(9+4/(1+s)^2), p=m on 9 isolates, p=m/(1+s)^2 on K4, positive weights/slack/tangent PD; w4 exact + w1/w5 independently recomputed | TRMI ratios .0614716,.0616311,.0616055,.0614259,.0611186,.0607058; EOH .3018998,.3043145,.3062201,.3076857,.3087698,.3095220 | both inequalities FALSE for every interval enlargement containing s>=.70; **not** counterexamples to stated windows; no n>=3/4 global counterexample | **exact + cited certified global** |
| E11 | Conditional implications (corrected) | TRMI(1/8) on [u1,3/5] via `F_s(Λ)+βΛ log(1/s)>=βL1(s)`: root xβ(s)∈[.031492,.032724], integral .002505121854 ⇒ **conditional** Θ<=`3.3093664483`; β=1/7 ⇒ `3.3078383416`; EOH+noncrystallinity exact integral .000332762864 ⇒ **conditional** Θ<=`3.3165633946` | algebra proved all-n | conditional only; non-crystallinity separate open; NOT corridor movement | **conditional** |

## 2. Proof attempts recorded (negative / partial)

- `H(p) >= (9/8)(-ln m_n)` sufficient for TRMI holds all window candidates (min
  `Delta/(-ln m/n)=.1371816` at p*) but **fails S62** (`H/(-ln m)=1.118052<1.125`) ⇒
  cannot be KKT-only.
- Conditional entropy `H(Y|X) >= sum p h2(p/m)` from `K_xx=p/m`; water-filling
  sharpened with `K_xy<=s p_y/m`: sufficient n=1,2,p*, **short at S62 by .00419**
  (`0.612154<0.616343`) ⇒ route cannot close at KKT level.
- Reverse envelope `Delta<=F_s(Λ)` wrong direction (slack .2465 at p*).
- Rényi/collision `Delta>=-log q_x/n` too weak: at p* .1162325 vs EOH RHS .162109;
  min Rényi-only ratio .177740 (n=2 crystal s=.95); at best a weaker c<=.1777.
- Cap-defect bound .002812 at p* too weak.
- Symmetry averaging invalid; tensorization only amplifies products; product
  induction fails at n=2,n=3.
- Within-support methods cannot distinguish global/local; outside-support
  copositivity gave no quantitative entropy consequence yet.
- Local KKT: TRMI(1/8) survives S62/S65 and random scans (0 violations); TRMI(1/7)
  fails S62/S65; EOH fails S62/S65.
- Global bounds: DNN exactly `vartheta^{-n}` (proved); gaps 2.579% (n=2), 3.705%
  (n=3); recorded Lasserre-2 gap 3.239% at n=3; spectral PSD impossible at s=.6
  (`lambda_min(W_s)=-0.0811626<0`); symmetry-reduced DNN primal/dual numerics
  agree; no global certification of n=2 (s<1)/n=3 candidates.

## 3. Phase-0 secondary tracks (not revived; status unchanged)

| ID | Item | Status |
| :--- | :--- | :--- |
| B1 | Weighted-C5 strict gap | **open separate question; NOT a proved strict-branch route** (Step-19 letter inequality/Thm D2 put Θ_w(P*) on lower-bound side; phase-0 correction carried) |
| B2 | Collective-handle theta entropy `Lambda_coll` | **obstruction**: collapses exactly to Marton lambda; f_coll=vartheta |
| B3 | Asymmetric symmetrization lemma SL | open (tested n<=4) |
| B4/B5 | Convex-corner functors / natural families / VP sandwich | natural families refuted; missing admissible corner functor |
| C1–C8 | Mixed-LM proportional rank | definition + concavity/chord/C5 identity proved; conditional affineness obstruction (L); DNN tight; decoupled covers refuted; missing all-d lemma M2; d=6 prediction `alpha(C7^6)>=1121` |

## 4. Verdict / next tests

- **No complete proof; no global counterexample inside windows.** Both candidate
  inequalities remain conditional all-n hypotheses with exact/lab calibration.
- **Strongest new exact facts:** certified-global n=2 crystal counterexamples
  outside windows (both fail for s>=.70); S62/S65 EOH-only refutation; exact
  n=1/n=2 ratios and thresholds; universal all-n bounds and I_q envelope; DNN
  exact floor `vartheta^{-n}`; symmetry-averaging failure; closed non-crystallinity
  naive route.
- **Next tests:** prove/refute M-TRMI* or M-EOH* at n=3 for `s in [14/25,3/5)`,
  n=4 at s=.6, or find a global certificate for m_3(3/5) / n=2 (s<1) via
  copositive/outside-support or strengthened SDP; or construct a rigorous
  global counterexample inside the window. Any survivor must be independently
  certified by Pod V.
- **Corridor unchanged.** Finite/lab data are not Theta bounds; conditional
  numbers are conditional only.
