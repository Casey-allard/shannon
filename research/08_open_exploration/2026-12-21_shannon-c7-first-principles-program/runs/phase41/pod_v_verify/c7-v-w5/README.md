# c7-v-w5 (Phase 41) — P6 matrix/rank/feasibility verified; NO HiGHS LP vertices sampled (w4 not run/w1,w2 no outputs); known n6 crystals are vertices conditional proof; no R₂/Rφ≤0/drop; value/ordering flags; alpha record

**No complete proof or R₂/Rφ counterexample for Θ(C7); corridor unchanged** `3.258840745≤Θ(C7)≤3.317667207`.

Deliverables: `README.md`, `submission.json`, `submission.md` (5 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase41.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. P6 matrix/rank/feasibility verified — no LP vertices at poll

- **P6:** vars7⁶=117649; W(u1) eigen `[2.1099162641747427,1.6920214716300959,
  .753020396282533,~1.11e−16,0,.7530203962825327,1.6920214716300959]`, rank5;
  W^{⊗6} rank5⁶=15625, affine dim117649−15625=102024, BFS support≤15625.
  Sum p=1 implied. RHS θ⁻⁶=.0007498995261957689.
- Full W tensor nnz85,766,121≈0.686GB CSR; reduced `A=R^{⊗6}` shape
  (15625,117649), nnz11,390,625, full row rank structural, equivalent via
  W=S R,S1=1. Uniform p feasible maxerr6.29e−18; K* support2401 maxerr
  7.59e−19; lead K6 support2401 maxerr7.59e−19 (residual6.51e−19).
  Pod E w5 independent verified; w3/w4/Pod S w3 agree.
- **NO HiGHS random-objective LP vertex solved/sampled at poll:** Pod E w4
  setup explicitly says full sampling NOT run (85.8M nnz~0.686GB, 117649
  constraints/vars, no wall/memory before deadline; no vertices/no R2/Rphi
  at vertices). Pod E w5 audit at run: w1/w2 output dirs empty; only w3
  theory,w4 setup. Pod E w1 `p6_lp.py`/w2 probe scripts only; Pod S w1
  LP_setup scripts only; Pod S w5 early `pass:false`. No vertex optimality/
  status/support/residual data; no new vertex R₂/Rφ; no drop/counterexample.

## 1. Valid conditional vertex theory — known n6 crystals are vertices of full P6

- Pod S w3: p uniform on H=K⊥ support2401. q supported H with W6 q=0 ⇒
  Fourier qhat invariant under K. W6 zero eigen frequencies have coordinates
  each∈{3,4}=±3; P6={0,±1,±2}⁶ size15625 excludes ±3, so λ(k)≠0 on P6.
  All7 n6 hitting orbit reps checked `K+P6=F7^6` (cosets_hit_P6=2401/2401);
  every nonzero K-coset intersects P6, so qhat=0 on all nonzero cosets and
  qhat(0)=0 ⇒ q=0 ⇒ W6 restricted to H columns injective ⇒ uniform crystal
  support2401 is an extreme point/vertex of full P6. Conditional on 7-orbit
  exhaustiveness (Phase27)/numeric check; plausible valid.
- Generic nondegenerate vertex has support15625 (vs crystal2401, degenerate
  with115248 active zeros); normal cone of crystal cut by115248 inequalities;
  random objective selects generic high-support vertices a.s., not crystals.
  No LP vertex R₂/Rφ samples; nonlinear R₂/Rφ not automatically minimized
  at vertices; no min proof.
- **Known n6 values/ordering flags:** K* R₂ .0307471079749511,
  Rφ .328194578473, R_J −.02039811996, D11; lead K6 R₂ .190253473026168,
  Rφ .328820050559286, D13 (Pod S w3 lists lead R_J −.0208225701,
  conflicting earlier Pod E lead R_J +.10564877—flag).
  - **Lead baseline `.030747107975/.296847404346` mixes K* R₂ with a
    different-orbit Rφ-min—not one crystal.**
  - n6 R₂ min `.021955432225` (orbit5); Rφ at it reported `.312163109`
    (Pod S w3 ordering) vs `.327422050` (Phase34/Pod E/Pod S w4 orbit5
    baseline)—order-dependent, flag.
  - n6 Rφ min `.296847404346` (orbit1); R₂ there reported `.047651994`
    (Pod S w3) vs Pod S w4 Rphimin_scan baseline R₂ `.17195478995`
    (Rφ .296847404341)—order-dependent, flag.
- Pod S w4 local coset/random scans: orbit5 tested336/56 best R₂ baseline
  `.021955432225`; Rphimin tested336/56 best R₂ `.17195478995`,
  Rφ `.29684740434`; Kstar tested336 best R₂ `.03074710797495`; no lower
  than n6 minima; no LP vertices.

## 2. Carried / hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open. R_J/Rfull positivity refuted P6–P21; R₂/Rφ positive tested n6/n9/n21
  incl general G. n6 R₂ min `.021955432225`, n6 Rφ min `.296847404346`
  different orbits/orderings; n21 best R₂ `.050201623218`, Rφ
  `1.011856245252`; n9 best R₂ `.006290758767`, global Rφ `.429682791149`
  unchanged; no LP vertices sampled. Phase33 G3 local rigorous n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318, not
  uniform. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid min H
  +.04705074; K2/TK only R2; B1 P2 new min .1703205175864; c_H=.027083737
  stands; corrected mixture Rfull=.403201620267,Rrep=.502365052926;
  c_cap retracted; Q baseline w4 vertex .159996678354<p2 .161684483225;
  p2 min sampled P2 R_J/B2.
- **Hygiene:** roots E/S absent at poll; no pycache phase41 at poll; no npy
  from me; no Pod T. w5 PASS only P6 matrix/feasibility + inventory, not LP
  vertices; w4 setup only; w1/w2 no outputs; Pod S w1 scripts only; Pod S w5
  early; Pod S w4 local baseline. Value pairing/order conflicts flagged;
  no new LP values. **No complete proof; no corridor movement.**
