# c7-v-w5 (Phase 48) — H-periodic coset search no Rφ≤0/no below n9 `.429682791149`; C1 vertex exact `.429682791138923`, uniform q Rφ6.659396020; all343 vertices tied; Pod E w4 below-baseline `.429682747353` is a small evaluator artifact (not a drop), w5 `.429683117055` inaccurate; KKT vertex local min sample/all342 prior; nonconvex; Rφ≥R₂; no global proof/Θ; alpha record

**No complete Θ(C7) proof; no Θ/H−L counterexample; R₂ positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md` (6 candidates),
`scripts/build_submission.py`, `outputs/prior_art_phase48.txt`.
Pinned env; only in-scope writes; no git/installs/pycache; no npy from me.

## 0. Coset evaluator/geometry — exact C1/C0 vertices, tied vertices

- `p_q(y)=q(Ky)/|H|`, q∈Δ343, H=K⊥ size7^6=117649; Fourier support K⊂A9
  ⇒ P9 feasible. Row weights at X-syndrome s:
  `q[s+Kd mod7]W_d/Z_s`; X syndrome~q; average over s. All343 vertices
  q=δ_c are affine coset crystals/translations with identical metrics.
- **C1 n9best-Rφ plane** K rows `[[1,0,4,3,5,1,0,6,0],
  [0,1,2,0,0,4,0,5,3],[0,0,0,0,0,0,1,2,3]]` (original
  `[(0,2,4,0,1,0,6,1,3),(6,3,2,4,4,2,2,2,4),(0,0,0,0,0,0,1,2,3)]`):
  Pod S w2 exact vertex δ0/uniform H: **R₂=.2614514876514804,
  Rφ=.42968279113892316**, R_J=.2026295731376686,
  Rfull=−.047144442520557606. Known Rφ `.429682791149` diff≤1e−11.
  - uniform q=1/343 (uniform F7⁹): **R₂=6.332394697064791,
    Rφ=6.659396019728753** high (E4.734427876207751,target2.787927535974431,
    Z2.415977352615773,active343,weightsum1).
- **C0 n9best plane:** vertex R₂=.006290758767102167,
  Rφ=.5164315747914952,R_J=−.02082257009973354,Rfull=.003175784868793885;
  uniform q R₂=6.332394697064791,Rφ=6.659396019626088.

## 1. Optimization — no Rφ≤0, no Rφ below n9

- **Pod S w2 multiplane_opt:** 9 hitting planes (C0–C4+4 lowest-Rφ
  common-base shears), each ~347–359 exact q evals: pair differences
  golden/grid, random sparse Dirichlet k=2,3,5,10,20,50, local swaps, SLSQP
  k5 support. **Every plane best_Rφ at vertex q={0:1}; global best
  `.42968279113892316` at C1 vertex; `no_Rphi_below_target=True`,
  `no_Rphi_nonpositive=True`**; total~3180 evals~15s. Vertex values C0
  .516431574791,C1 .429682791138923,C2 .481310713521,C3 .480685241416,C4
  .483797849572, common-base shears .477095115,.482648522,.498438 etc all
  ≥vertex; SLSQP success at vertex nit2–5 no interior drop.
  **Coverage sparse only; no dense343 SLSQP, no exhaustive all342 pairs, no
  global proof.** Pod S w4 independent simplex pending at poll; w1 dense
  simplex scripts only.
- **Pod E w4:** random/directional/perturb only; note correct
  X-syndrome-averaged evaluator, **no completed SLSQP/PG**. Its C1 minRφ
  `.42968274735329715` is 4.38e−8 **below** known—numerical evaluator
  artifact, NOT genuine drop; C2 .516431574319374; C3 .444148282112715.
  Pod E w5 C1 Rφ `.429683117055331` is 3.26e−7 **above** known while saying
  matches Phase31 values—inaccurate. Exact Pod S w2/known wins.
- **No genuine Rφ below n9 `.429682791149` or Rφ≤0.** Overall tested Rφ
  minima remain n3 H `.152490662954`, n6 `.296847404346`, n9
  `.429682791149`; n12 best `.569253308209`. Rφ remains sole live positive
  relaxation, all-n unproved.

## 2. KKT/nonconvex/φ inequality theory

- Tangent at δ0: 342 directions e_g−e0; first-order KKT needs directional
  R₂/Rφ derivatives ≥0. Pod S w3 sampled g at t=1e−4: C0 R₂ slopes
  +2.21…+3.41, Rφ +5.49…+9.38; C1 R₂ +1.98…+3.56, Rφ +9.23…+10.97; t=.01
  above vertex. Prior Phase37 all342 single-coset directions were vertex
  minima; pair midpoints minima at vertices; Phase31 w4 5730 scans vertex
  minima. Observed strict local min along all sparse rays; **no global
  proof over Δ343.**
- **Nonconvex:** pair midpoints far above; uniform q huge hump; best
  nonvertex approaches vertex only as weight→0; multi-direction interior
  minima invisible on coordinate/pair rays possible; full343 SLSQP not
  completed.
- **φ7(C)≥−lnC pointwise ⇒ Rφ≥R₂ always;** C0 gap .510140816, C1
  .168231303; equality requires uniform conditionals. Negative-R₂ n12
  witnesses still Rφ .631184/.658238/.643256 positive. Rφ≤0 would imply
  R₂≤0; no n9 q with R₂≤0 found (R₂ positivity refuted at n12). No uniform
  positive lower bound/global proof; no all-n; no Θ proof/counterexample.

## 3. Carried/hygiene

- **Carried:** α(C7⁴) authority only `108≤α≤112` (Lean114), never upper;
  α(C7²)=10, α(C7³)=33, α(Q_H²)=21; m4 exact state; θ(Q),θ-tightness,Θ(C7)
  open; corridor unchanged. R₂ positivity REFUTED Phase46/47; most-negative
  R₂ −.098152577054815 D149; R_J/Rfull earlier refuted. Rφ positive tested:
  negative-R₂ witnesses .631184/.658238/.643256; new best n12
  `.569253308209`; overall minima n3 H `.152490662954`, n6 `.296847404346`,
  n9 `.429682791149`. Phase33 G3 local rigorous n9 interval
  `R_J+G3∈[.006262318627346,.006262716117766]>0`, c3≥.00069581318 finite n9
  only; R2 target dead. H u1 Rφ .15249066,R₂=RJ=Rfull .08125121; B2 valid
  min H+.04705074; K2/TK only R2; B1 P2 new min .1703205175864;
  c_H=.027083737 stands; corrected mixture Rfull=.403201620267,
  Rrep=.502365052926; c_cap retracted; Q baseline w4 vertex .159996678354
  <p2 .161684483225; p2 min sampled P2 R_J/B2.
- **Hygiene:** roots absent at our poll; no pycache phase48 at poll; no npy
  from me; no Pod T. Pod E w4/w5 Rφ numeric discrepancies flagged; Pod S w2
  exact; Pod E w4 no completed SLSQP/PG; sparse-only coverage; w5 early
  baselines. **No complete proof; no corridor movement.**
