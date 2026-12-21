# c7-v-w5 (Phase 25) — slices NOT face (H line crystals); naive induction fails; no amortized potential; P2 d5/d6/SOS no certificate; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/prior_art_phase25.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line — all-n entropy slicing/induction

- **Slice-face claim is FALSE at tight/nonproduct points.** Products/uniform
  first slices are face: p1² 5/5→p1, p1³ 5/5→p1², p1⊗p2 first 5/5→p2 (last
  7/7 nonface), uniform n2/n3 7/7. **Nonface:** p2 n2 all 7 first/last
  nonface, supports2–4, energies `.448–.680` vs θ⁻¹ `.301417`, residual
  `.288–.423`; slice R_J by a `[.185725,0,.041478,.041478,0,.185725,.399924]`
  — two zero-gap slices mass `.122` each. **H n3 all 7 first and last slices
  are uniform on affine lines** size7, mass1/7, density1/49, energy
  `1/7=.142857` vs θ⁻² `.090852`, residual `.05200517`; q diagonal, all
  `C_i=1,E[a]=0`, **slice R_J=R2=R_phi=0** (crystals). S62/S65/p* all nonface
  at u1 (max residual `.206/.183/.237`); Hdef/S20 s=.6 nonface. **H×H n6**
  first slices `line⊗H` on n5 support343 mass1/7 energy `.003912` vs θ⁻⁵
  `.002488` residual `.0014`, **R_J=R2=.08125121**, Rφ=.15249066; `H^m` slice
  `(m−1)·.08125121` vs parent `m·.08125121`; per-n deficit vs c_H(3m−2) is
  constant `2c_H=.054167`. No negative slice R_J found; slices can be
  zero-gap crystals.
- **No X-slice entropy identity.** Chain rule `H(Y|X)=H(Y1|X)+
  E H(Y_suffix|X,Y1)` exact (residual≤6.66e−16), but suffix conditional given
  `X=x,Y1=y` is `∝p_{y,z}W(x_suf,z)` (**Y-row-weighted**) not X-slice.
  Weighted X-slice mean below parent: p2 `.120482/.234697` Δ.114215; S62
  `.134870/.210745` Δ.075874; S65 `.146831/.232442` Δ.085611; p* `.167577/
  .252734` Δ.085157; H `0/.081251` Δ.081251; uniform n3 `.703599`.
- **w2 p2 weighted discrepancy flagged:** w2 reports p2 weighted slice
  `.110084`/surplus `.124613`, whereas w3/w4 give authoritative `.120482`/
  Δ`.11421451`; root E flags difference. w2 S62/S65/p* bases at u1
  `.173802/.193706/.225176` differ from window values `.210745/.232442/
  .252734`; caveat. w2 qualitative no-counterexample stands.
- **Naive slicing induction is FALSE at nonproducts:** gaps
  `R_J−(first-level+Σw R_J(slice))`: **H −.30002470** (first .38127591,
  weighted slice0), **p2 −.07300636**, **S62 −.10405138**, S65 −.10381254,
  p* −.03270733, Hdef −.30820764, S20 −.05254044; products/uniform gaps
  ~1e−15. Target residuals nonzero: H .300025,p2 .035827,S62 .076366,
  S65 .073607,p* .020202,Hdef .308208,S20 .020645 because nonface slice
  energy shares differ.
- **Weighted-slice inequality alone holds tested10 with positive surplus**
  (H .081251, uniform .703599, p1 products .205, H×H .081251) but is NOT
  proved and gives no lower bound on slice sum since slices can have R_J=0.
  **H B1 mixing is negative:** full B1 −.037884 while slices B1=0; B2 mixing
  +.047051; induction must use nonlinear B2/R_J, never linear B1. H slice
  energy excess `.052` weighted is below `.300` deficit; global KKT doesn't
  control normalized slices.
- **No amortized potential/mixing theorem:** need `R_J(p)≥Σw R_J^mod(p_a)
  +M(p)+c n` or Y-prefix conditional potential drift≥c including q1/
  row-weighted suffix, controlling zero-gap line crystals and H×H/H^m block
  correction `.081251` per H block for arbitrary n not multiple3. No proof,
  no counterexample to true floors; no invalid support-E L; no Θ claim.

## 1. P2 higher-degree / SOS certificate status

- **Orbit counts (w4):** G2 order392; exact degree orbits `[1,1,10,73,808,
  7639,67224]` d0..6; cumulative cols **d3 85,d4 893,d5 8532,d6 75756**;
  raw d5 2,869,685,d6 25,827,165. Ranks known only d3=12,d4=81; **d5/d6
  ranks uncomputed; no Handelman d5/d6 LP result** — w1 generated d5 orbit
  members `deg5_orbits_members.npz` (9.76MB)/meta only, no solve JSON.
- **Level1 corrected SOS:** 50 blocks25×25,16,250 vars,2925 constraints,
  391,950 nnz. Reported **CLARABEL infeasible 145.6s (value Infinity), SCS
  infeasible 25.3s**; **no Gram matrices,min-eigenvalues,identity residual,
  dual/Farkas gap saved**; w2 independent SCS timed out/no solver output.
  Numerical infeasibility only; not rigorous certificate, not Q<0.
- **w3 independent array verification:** corrected w1/w4 A identical diff0,
  shape2925×16250 nnz391950; L coeff maxdiff2.06e−11, constants
  `.95918106532324/.95918106532345`, range[−59.69106562,65.94872601]; poly
  eval at10 random P2 points error vs direct L ≤1.79e−13; true const
  .9591810653234492. No candidate Gram/Farkas/dual exists to verify.
- **Alternative concavity evidence only:** corrected cubic Hessian
  `BᵀH_L(p)B` negative definite at uniform [−36.73,−22.11], p2 [−59.91,
  −5.94], p1² [−66.51,−4.17], w4 [−63.23,−4.22], and 100 random P2 vertices
  eig min−66.28004,max−3.76505, **0/100 positive**. Hessian of cubic affine in
  p; if negative semidefinite at all vertices then concavity → min at vertex;
  **no exhaustive vertex list/Hessian PSD certificate** → evidence only.
  Corrected P2 sampled min `.159996678354` at w4 support23 vertex (p2
  `.161684456312`), positive; no Q<0.
- **Algebraic field:** `u³−2u²−u+1=0` degree3 discriminant49, θ=7/(1+2u);
  ln(1/u),lnC0* transcendental need rational intervals; no exact/rational/
  interval reconstruction, no feasible Gram; d5/d6/level2 untested.
- w5 Phase25 audit early: `pass false` pending outputs; corrected P2 base
  reverified; no Phase25 certificate/Farkas/counterexample present.

## 2. Carried / hygiene

- **Carried:** four bounds Rφ/R2/RJ/Rfull positive tested; H u1 Rφ .15249066,
  R2=RJ=Rfull .08125121; B2 valid min H+.04705074; K2/TK only R2; B1 positive
  wider P2 new min `.1703205175864` LP_1, no B1≤0; p2 sampled min B2/RJ
  `.2261146694/.2346965315`. c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap .01915 retracted; Bellman
  roots≤1 at c_H; Rfull valid/not ordered R2. Q baseline sampled min w4
  support23 vertex `.159996678354<p2 .161684483225`; p2 not min Q but min
  sampled R_J/B2. α(C7⁴) ONLY `108≤α≤112` (Lean114); never108 upper;
  α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7) open; no Pod T phase25.
- **Hygiene:** w2 p2 weighted discrepancy `.110084` vs authoritative
  `.120482` flagged; u1 vs window caveat for S62/S65/p*; d5 orbit npz
  9.76MB binary; SOS `.npy/.npz` artifacts; w5 early audit pending; root E
  18:43:26 present, root S absent at poll; no pycache from me. **No complete
  proof; no corridor movement.**
