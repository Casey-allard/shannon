# c7-v-w5 (Phase 17) — R_J valid Jensen bound; R_full valid lower bound (root misclassified); n6 non-product samples; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/prior_art_phase17.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **No uniform inductive/coordinate-chain proof and no counterexample to
  Rφ/R2/R_J/R_rep/R_full positivity.** New **R_J=Σ_i−ln(E C_i)−target** is a
  valid lower bound: per-level Jensen `E[−ln C_i]≥−ln E C_i`, so `R_J≤R2≤H−L`.
  Not ordered vs `R_rep` (p2 RJ .23469653<Rrep .25355816; p* RJ .25273391>
  Rrep .22822529). All tested positive; **min H n3 u1 +.0812512111**
  (E C=[.58784718,1,1], c=.027083737); w2 53 points any_R_J_le0 False, w4
  22 rows, w1 23+9 products, w5 PASS. Values: p1 .20499990,p2 .23469653,
  p1².40999981,p1³.61499971,p1⊗p2.43969643,Hdef.16662106,uniform
  .70359941/1.40719882/2.11079823,S62.21074461,S65orig.23244166,
  p*.25273391,S20.19338871,BranchA.20850467,H×H.16250242=2H,p1⁴.81999961,
  p2².46939306,H³.24375363,H⁴.32500484,p1⁵1.02499952,p1⁶1.22999942,
  p2³.70408959; product/tensor additive ≤1e−12. No uniform c>0 proof.
- **Per-coordinate/induction obstruction:** `δ_i=−ln(E C_i)−E[a_i]ln(1/s)`;
  H δ=[+.381276,−.150012,−.150012] sum .081251; Hdef [.47483,−.15410,
  −.15410]; S62 [.17993,+.03920,−.00838]; S65 [.18942,+.05580,−.01279];
  p2 [.18722,+.04748]; p* [.11786,.08566,.04921]. **6 individual negative
  drifts**; equal-share also negative on late deterministic rows; prefix
  sums positive all tested (H min .081251,p2 .187221,S62 .179926,S20 .142777)
  but **grouping H levels2+3 gives drift −.300024 negative**, so no
  termwise/grouped positive theorem. KKT `W^⊗n p≥m1` residuals ~1e−16; no
  potential/slicing induction; tensor additivity only products; nonlinear
  vertices p2/S62/S65/p* exist. No RJ≤0 found.
- **R_full is a VALID lower bound; root E §2 misclassifies it as
  empirical/unproved.** `C_full:=E_q[Σ_yK_x(y)²]=m^{-2}Σp_xp_y²W²`,
  `R_full:=−ln C_full−target`. Proof: each x `H(K_x)≥−ln C_x` (full-row
  Rényi-2), so `H(Y|X)=Σp_xH(K_x)≥Σp_x(−ln C_x)≥−ln(Σp_xC_x)=−ln C_full`
  (Jensen, −ln convex, weights p). Root's **per-x sequential test**
  (`Σ_i E[−ln C_i|X=x]` vs `−ln C_x`, fails 11/21 at p2) is irrelevant to
  this proof. Root's arbitrary-joint counterexample `q1=(.9,.05,.05),
  c2=(.9,.5,.5),C1=.815` gives `E lnZ−ln C_full=−.056048`: it only refutes
  **R_full≤R2 as a theorem** (`R_full>R2` possible); both can be valid below
  H−L. R_full not ordered vs R2/R_J/R_rep. Values positive: p1 .20499990,
  p2 .26091468,p1⊗p2.46591458,p2².52182935,H.08125121,uniform .70359941/
  1.40719882/2.11079823,S62.24157123,S65.25948500,p*.23834819,
  S20.21028498,p1⁴.81999961,H².16250242,p1⁵1.02499952,p2³.78274403; w1
  all32 rows aggregate R_full≤R2 within rounding. No uniform R_full≥c n
  proof/counterexample positivity. Two interim corrections sent to lead.
- **n6 non-product samples — all > H×H baseline; no lower/≤0; no global
  proof.** Baseline H×H `Rφ=.3049813259076658,R2=.1625024221773247`,
  c=.05083022098,c2=.02708373703. w1 5 exact evals: baseline + H1⊗H2/H2⊗H1
  mixes α=.9/.1 `Rφ=.62249103356,R2=.39815190874`; α=.5 `Rφ=1.08657318118,
  R2=.91678989774` (supports4753). w2 H×H vs Q×H: t=.1 Rφ .57084159373,
  R2 .35386434671; t=.5 Rφ .95564995933,R2 .78130569605; Q×Q
  1.08657318118/.91678989774. w3 4 exact evals: two H_g⊗H_h coset mixes
  g=h=(1,0,0),(1,1,1) `Rφ=1.20124595368,R2=1.02918985045` (support4802);
  H_dir124⊗itself `1.08657318118/.91678989774` (4753). w5 coset mix t=.001
  `Rφ=.31279794101,R2=.16520327587`; t=.01 .36010745326/.18953441257;
  t=.1 .62430450214/.42754130082. All positive; smallest delta +.0078166;
  no lower/≤0. **Samples only**; no n6 gradient/SLSQP/global lower bound.
  w4 structure: H×H vertex, face dim102024, product tangent436, nonproduct
  complement101588; nonproduct hyperplane `H6=ker(1,2,3,1,2,3)` support16807,
  D6 coset counts105/104…, m=θ^−6, `z=p_outer−H×H` feasible outside≥0;
  **H6 Rφ/R2 not evaluated at poll** (w1 only P11/P22; w3 outer scripts no
  output), so its behavior remains open. n3 optimization Phase16 H local
  best; ordinary Hessian at H doesn't exist (φ not C² deterministic rows).
- **Carried:** α(C7⁴) authority ONLY `108≤α≤112` (Lean114); never108 upper;
  α(Q_H²)=21 exact finite; m4 exact state; θ(Q),θ-tightness,Θ(C7) open; no
  Pod T phase17; corridor unchanged.
- **Hygiene:** root E PHASE17_RESULTS17:49:58 present; R_J/values match;
  root R_full classification needs correction as above (w3/w5 narrative);
  w4 6 negative drifts/prefix-positive empirical; H boundary Hessian caveat;
  w5 sparse audit PASS; Pod S root absent at poll; w1_n6 appeared17:50:03;
  no pycache from me. **No complete proof; no corridor movement.**

## Addendum 17:52 ET — H6 non-product outer hyperplane evaluated

Pod S lead/w3 `p_outer` on H6=ker(1,2,3,1,2,3) (support16807) evaluated at
17:50:58–17:51:07: **Rφ=2.460887309353969, R2=2.3019114894321**, target
1.8586183573165376, Eφ4.319505666670507, EH4.3925977771119324, c=.41014788489,
c2=.383651914905,c2; runtime110.9s. Far above H×H baseline .30498133/.16250242;
still no nonproduct n6 sample lower/≤0. Samples only (now baseline+w1/w2/w3/w5
mixes + H6 outer); no gradient/SLSQP/global lower proof. No change to answer:
no complete proof; corridor unchanged.
