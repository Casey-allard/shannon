# Phase 38 / Pod S / c7-s-w2 — multi-weight mixtures (Family B partial; Family A diagnostic)

**Write scope:** this directory only (`runs/phase38/pod_s_spectral/w2_multiweight_opt/`).
No git/installs/pycache/other-pod writes.  P9 constant **m=p^TWp=θ^-9** used throughout
(w1 evaluator values; w3 correction noted).  Lead called wrap during Family B m5
descent; saved results are partial and marked as such.

## Family B: 49 common-base shear crystals (all singles done)

Rows `K_s = [(v1|(s0,0,0)), (v2|(s1,0,0)), (0|L)]`, v1=(4,5,0,2,5,1),
v2=(5,3,4,5,5,6), L=(1,2,3).  All49 are hitting (first6 part is K6 hitting; if
zero rows, L hits).  Values depend on s=(s0,s1)∈F7²; the literal φ=(s,0,0) family
realizes all values of general φ via s_i=φ_i·v, v=(1,1,6).

**Correspondence check:**
- **C0 matches exactly s=(1,6)**, not s=(1,0): R2=.006290758767103055,
  Rphi=.5164315747914949, R_J=−.020822570099732207, Rfull=.003175784868794107,
  Ea=2.801243955545723, D39=39.
- s=(1,0) is NOT C0: R2=.309521188916, Rphi=.503656873143, R_J=.225728139894,
  Rfull=−.077177144824, D43.
- **C4 matches exactly s=(0,0):** R2=.125286163880524, Rphi=.483797849572,
  R_J=.108207721679, Rfull=.129422322167, Ea=2.534639520717, D33.
- Best single R2 among49 = C0 s=(1,6) .006290758767; best single Rphi among49 =
  s=(1,2) **.477095115040** (this is the Phase30 single-entry Rphi neighbor value,
  orthogonal φ components irrelevant; still > C1 global .429682791); best R_J
  s=(6,1) −.02082257.  Full 49 table in `01_familyB_singles.json`.

### Family B mixtures (w1 exact evaluator; partial)

m=5 subset pairs `[(1,6),(1,2),(0,0),(4,4),(1,0)]`, common-intersection prepare
reps31, prepare+equal eval 15.5s; 20 random Dirichlet weights completed by25.4s.

- equal weights [.2×5]: **R2=1.671382072099, Rphi=2.025296815766,
  R_J=1.479184893267, Rfull=1.037234400193**.
- best of 20 random Dirichlet:
  weights `[.0158174364,.8161761252,.0168123736,.0714729205,.0797211442]`,
  **R2=.790997840843, Rphi=1.095802355530** (at those weights).
- Both far above every vertex; **no drop below .006290759, no R2/Rphi≤0**.
- Coordinate descent from random best was running when lead called wrap and was
  stopped; its result was not saved.  **m=10 and m=20 were not run** (cost/wrap).
  `02_familyB_mixtures_partial.json` records completed evaluations/timings only.

## Family A: same-K C0 coset-simplex many-coset k=10,20,50,100 (diagnostic only)

Not systematically optimized before wrap.  During setup one random Dirichlet q per
k was benchmarked with our exact sparse row-DP coset evaluator (validated C0 vertex
R2=.006290758767102167,Rphi=.5164315747914952,R_J=−.02082257009973354,
Rfull=.003175784868793885, raw Z matches Hm):

| k | one random q R2 | Rphi | sec |
|---:|---:|---:|---:|
|10|2.349806939|2.752177940|.02|
|20|2.914040724|3.311302878|.06|
|50|3.836580507|4.246339906|.34|
|100|4.403698198|4.820243612|1.03|

All random many-coset q are far worse than the vertex.  No systematic random
Dirichlet/full coordinate descent/local swap for many-coset k was completed here;
Phase37 w2/w4 already covered pair midpoints, sparse q support≤8 and 5,730 points
with no vertex improvement, and w4 flags dense q as coverage gap.  Uniform all343
and structured subgroups were not evaluated before wrap.

## Family C: C0..C4 cross-K mixtures
Not evaluated here (w1 Phase37 all-pair curves show minima at endpoints; Phase38 w1
general M≥3 evaluator pending at wrap).  No claim.

## Bottom line / caveats
- Completed: all49 Family B singles validated; Family B m=5 equal+20 random
  mixtures completed (all far above vertex); Family A k=10..100 one random q each
  diagnostic (far above vertex); P9 constant m verified.
- **No completed multi-weight mixture below n9 R2 .006290758767; no R2≤0/Rphi≤0.**
- Partial search only (m5; no m10/m20/descent; no Family A optimization); no
  global minimum claim.  All numeric double; no exact rational certificate; no
  finite-only Theta(C7) claim; no all-n proof.

## Files
- `scripts/01_familyB_shears.py`, `02_familyB_mixtures.py`
- `outputs/01_familyB_singles.json`, `02_familyB_mixtures_partial.json`,
  `03_manycoset_diagnostic.json`, `04_summary.json`, `familyB_singles.log`,
  `familyB_mix.log`
