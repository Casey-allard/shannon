# c7-v-w5 (Phase 16) — R_rep/E Z identity REFUTED at p2; actual R_rep positive tested; R_phi optimization local only; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/{rrep_independent_check.txt,prior_art_phase16.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **Proposed identity `E_q[Z]=m^{-2}Σ_x p_x p_y² W_xy²` is FALSE.** With
  `Z=∏_i C_i`, `C_i=Σq_i²` sequential collisions, the right side equals
  `Σ_x p_xΣ_yK_x(y)² = E_q[K_x(Y)] = E_q[∏_i q_i(Y_i)]` = expected full-row
  collision, not `E_q[∏_i C_i]`. **p2 n2 actual `E[Z]=.617499500040` vs
  candidate `.612973524595`** (actual−cand +.004525975445, ~.74%); p1/uniform
  identity holds exactly. Independent n1/n2 enumeration (`outputs/
  rrep_independent_check.txt`) confirms p2 and all values; Pod V w1/w2 match.
  Other failures: p1⊗p2 actual .438262417582/cand .435050164065; p2² actual
  .381305633/cand .375736542; S62 .612103164/.606900915; S65-orig
  .594519690/.589799541; p* .652551313/.645978919; S20 .699844903/.695283936.
  w2 fails43/51; w4 fails11/22. **Kperp n4 u1 actual EZ .16281893 < cand
  .17253853 (actual−cand −.0097196, candidate>actual)** — root E's statement
  "At all observed failures actual>candidate (w1)" is **false/overgeneralized**;
  root table line62 label `actual−cand +.00971960` is also sign-inconsistent
  with w4's EZ/cand values (w4 diff is cand−EZ). Candidate-based `−ln cand−
  target` overestimates Rrep at p2 etc but underestimates at Kperp; unusable
  substitute both signs. Numeric EZ must use sequential enumeration/DP.
- **Actual Jensen `R_rep=−ln E_q[Z]−nΛln(1/s)` positive all tested; no ≤0.**
  w4 22 rows min **+.0812512111 at H n3 u1** (EZ .5878471828,R2 .08125121,
  Jgap0,c .02708374); w2 51 points any_Rrep_le0 False min same; w1 29;
  w5 PTC. Values: p1+.20499990 (Jgap.05896312), p2+.25355816 (Jgap.05791058),
  p1²+.40999981,p1³+.61499971,p1⊗p2+.45855807,p2²+.50711632,p1⁴+.81999961,
  p1⁵1.02499952,p1⁶1.22999942,uniform n1/2/3+.70359941/1.40719882/
  2.11079823,Hs.6+.16662106,HxH+.16250242=2H,S62+.23303594,S65orig+.25151389,
  p*+.22822529,S20+.20374654,S20²+.40749308,BranchA+.20850467,H⊗p1+.28625111.
  Jensen hierarchy `R_rep≤R2≤Rφ≤H−L` valid (Jensen; φ≥−lnC; H≥φ); Jgap zero
  H/uniform/H×H, max observed .23585249 p1⁴; tensor exact additive/EZ
  multiplicative to≤2.6e−14. No uniform `R_rep≥c n` proof; Rrep≤0 would kill
  only this stronger relaxation (R2/Rphi/true gap may survive); no such
  counterexample found.
- **Rφ optimization — numeric/local only, H best found; no global proof.**
  Pod S w1 on P3 u1 face dim218: SLSQP from interior near H returns H
  Rφ .15249066295,R2 .08125121109; 25 random LP vertices Rφ .77717–.88824;
  mixtures min .31612; positive rays from H min slope Rφ7.9768,R2 1.7854.
  w3 12 random vertices min Rφ .81163,R2 .62940; 60 mixtures min .88696;
  H–endpoint lines min at endpoint H; 7 coset lines min H. w2 n3 80
  vertices min .79845,134 mixtures min .43222; all8 hyperplane directions
  equal H; mixtures8 min1.17779; n2 120 vertices best Rφ .47951,R2 .36796;
  H×H n6 Rφ .30498133,R2 .16250242 product; sparse6 evaluator validated
  H×H; nonproduct n6 not evaluated. No Rφ≤0/R2≤0 or lower than H found.
  **No Hessian/global certificate:** w4 tangent Hessian raw Rφ eigs
  min−54638.9,218 negative; R2 217 negative, but at boundary pδ=H+δ(uniform−H)
  gradients nonzero (norms37.9/20.0) and φ kink/boundary parameterization;
  raw negative eigenvalues are not a valid local-min certificate nor genuine
  instability proof. H local evidence (SLSQP/rays) only; global minimum open.
- **Carried:** α(C7⁴) authority ONLY `108≤α≤112` (Lean114); never108 upper.
  α(Q_H²)=21 exact finite Phase9; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; no Pod T phase16; corridor unchanged.
- **Hygiene:** root E PHASE16_RESULTS17:42:51 present, correctly refutes
  identity/actual Rrep values, but has Kperp sign/overgeneralization errors
  above; Pod S root absent at poll (w1–w4 +w5 outputs present); S65-search vs
  S65-original values; use original S65 .25151389 for actual Rrep; w5 PTC
  PASS; no pycache from me.
