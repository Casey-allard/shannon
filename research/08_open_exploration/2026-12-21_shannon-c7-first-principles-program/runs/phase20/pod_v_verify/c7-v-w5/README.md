# c7-v-w5 (Phase 20) — mixture c_cap REFUTED/spurious; Bellman LP=harmonic; no SOS/Handelman certificate; alpha record

**No complete proof of Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (4 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/{nonproduct_mix_Rfull_check.txt,nonproduct_debug.txt,prior_art_phase20.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line — CRITICAL target correction

- **Phase20 brief's "new tightest" mixture `R_full=.11489899`, `c_cap=
  .0191498317` is SPURIOUS.** Correct evaluation of
  **p=.8 H×H + .2 H2×H2**, `H=ker((1,2,3)·x)`, `H2=ker((1,2,4)·x)` (support
  4753, big-endian block indices):
  - `C_full=.19988563948796`, `target=1.20680825826899`,
    `Λ=.34156475168148`, `m6=.00074989952619577`.
  - **`R_full=.40320162026673`**, per n **.06720027004445 > c_H=
    .02708373702955**; `R_full−6c_H=+.24069919809`.
  - `R_rep=.502365052926` (`E[Z]=.181015374163`).
  My independent sparse evaluation (`outputs/nonproduct_mix_Rfull_check.txt`,
  `nonproduct_debug.txt`) and Pod V w1 `mixture_rfull_audit.json`
  (`.19988563948795/.40320162026684`) agree; H×H reproduces
  `.34556431030135/.16250242217713` exactly.
- **Root cause:** Phase19 peer w2 `rowmix` entries already contained `p6[y]`;
  `analyze()` multiplied `p[y]` a second time → rows ∝`p_y²W`, not
  `K_x(y)=p_yW/m`. Their `C_full=.266679625,R_full=.114898988` invalid.
  A Phase20 peer variant using `W^1` instead of `W²` gives
  `C_full=.381298123,R_full=−.2426345`—a **false negative** (Pod V w1);
  neither may be cited. Pod E w1/w3/w4 now use corrected
  `.40320162/.50236505/rootB.78607804`, `c_cap_exact=.06720027`,
  `c_H_only=True`; stale `.0191498317` fields must be ignored. **H remains
  the tightest tested per-coordinate point; `c_H` is NOT refuted.**
- **Bellman finite-DAG LP — valid but no independent proof.** For a finite
  acyclic prefix tree and any ρ>0, terminal V=1, backward recursion
  `V(u)=ρ^{-3}T V(u)` gives nonconstant harmonic `TV=ρ³V`; root is
  `e^{-(R−cn)}` (B: R_full; A: R_rep). Pod E w1 LP min-root equals harmonic
  root to ~1e−16. At c_H, all tested roots ≤1: H 1; H×H 1.00000002 (solver
  tolerance; exact1); p1 .83701259; p2 B .81322521/A .81922977; p1³
  .58640272; p1⊗p2 B .68067974/A .68570563; uniform .13139503; Hdef
  .91817265; S62 B .85187114/A .85917322; S65orig B .83674678/A .84344324;
  p* B .85462118/A .86331636; S20 B .85545867/A .86107036; p2² B .66133524/
  A .67113742; p1²⊗p2 B .56973752/A .57394425; S20² B .73180953/A .74144216;
  p1⁴ .49082646; corrected nonproduct mix B .78607804/A .71186810.
  **H/H×H saturate1; for c>c_H, H root>1 fails; c_H is best tested
  per-coordinate cap.** Arbitrary-V LP min-root equals backward harmonic;
  normalized super-solution `TV≤ρ³V, terminal≥1, root≤1` is equivalent to
  `C_full≤ρ^n` or `E[Z]≤ρ^n`; Bellman LP is not an independent shortcut.
  No structural all-n V/ρ proof, no strict c>c_H, no negative cycle/R.
- **SOS/Handelman:** no certificate, no LP/SDP run, no PSD/rational
  matrices, no objective/dual gap or separating direction. Tangent
  `Q_C0*` at C0*=.4048817487: H .00222474, p_outer .00222481, H×H
  .15059173, uniform3 .85671841, **uniform6 .03989162**, p1 .01335018,
  p2 .16168446, p1³ .60757069, p1⊗p2 .46326921. H first-order tangent LP
  min `∇Q(H)·d=+2.514626657775>0` (HiGHS optimal, residual7.3e−13); along
  d_H, Q rises .00222476→.11700703 at t=.05; w4 H→uniform rises. 30 random
  P3 LP vertices min .44569; SLSQP near H returns H boundary; random starts
  positive; one infeasible diverged SLSQP run ignored. No full Hessian/
  global/B&B proof; first-order only; no Q<0 found.
  Handelman symmetry `G=F7³⋊signed perms`, |G|=16464; monomial orbit counts
  degree0..3 **=[1,1,20,564]**, cumulative **586 nonnegative variables** not
  assembled/solved; nonsym degree3 monomials6,843,880; homogenized quartic
  Gram M=59,340, dense sym entries1,760,647,470; translation-invariant
  blocks342×173+174 →5,162,667 invariant variables; hyperoct reduction not
  built; w4 ambient monomial orbit counts d0..d6=[1,1,20,564,38,276,
  2,501,992,143,834,916]. Positivity multipliers for343 inequalities not
  built; Q cubic not homogeneous; even P3 proof wouldn't cover nonproduct P6.
- **Carried:** four bounds Rφ/R2/RJ/Rfull valid positive tested; H u1
  Rφ .15249066,R2=RJ=Rfull .08125121; H×H .30498133/.16250242. Rfull valid;
  Rfull/R2 not ordered in general; normalized Phase18 example Rfull1.01614>
  R2.93996 valid; raw4.439 invalid; arbitrary-joint sign corrected. α(C7⁴)
  authority ONLY `108≤α≤112` (Lean114); never108 upper; α(Q_H²)=21; m4
  exact state; θ(Q),θ-tightness,Θ(C7) open; no Pod T phase20.
- **Hygiene:** Pod S root17:11:51 present; Pod E root absent at poll; w5 audit
  PASS; w4 initial syntax error fixed; Pod E w1 wrote `scripts/__pycache__/
  entropy_lib.cpython-315.pyc` (pycache violation); Pod S w3 wrote
  `outputs/d_H.npy` binary; flagged. No pycache from me. **No complete proof;
  no corridor movement.**
