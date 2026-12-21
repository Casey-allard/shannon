# c7-e-w3 — Phase 23: structural/analytic attempt for `R_J` / `B₂` on the n=2 u1 face `P₂`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-138`) |
| Phase-23 target | characterize P₂ (dim24) vertices/faces; convexity/concavity along simplex; reduce min R_J/B2 to vertices/boundary; exact proof R_J≥R_J(p2) or B2≥B2(p2); SOS/tangent certificate; obstruction |
| Status | `partial` — P₂ Fourier/support structure characterized; values verified; **100 random LP vertices** min `R_J=.278396`/`B2=.253438`, all above p2 `.234696531`/`.226114669`; p2 remains best sampled P2 point. Along 199 random LP-vertex segments and targeted segments p2↔uniform/p1², both R_J and B2 are **concave-like** (midpoint > endpoint average, 199/199); no proof of concavity. No below-p2 or negative point found; **no exact proof/certificate**. Obstruction: EC_i rational, target quadratic-over-m, R_J log-rational, B2 quadratic in z=1−EC_i; no low-degree polynomial/SOS certificate; concavity/min-at-vertices unproved; vertex enumeration incomplete. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. P₂ structure (`01_P2_search_structure.py` → `outputs/01_P2_structure.json`)

W=W_{u1}^{⊗2}; `W^{⊗2}p=θ^{-2}1` on P₂; `m=θ^{-2}` constant. Single `W_{u1}` eigenvalues are `1+2u1 cos(2πk/7)`, zero for k=3,4; nonzero modes `S={0,1,2,5,6}` (5 modes). `R=W^{⊗2}−J_49/θ²` has kernel dimension 25 (constant mode plus all Fourier modes with at least one of k,l∈{3,4}); P₂=ker R∩Δ is affine dimension 24, i.e. distributions whose Fourier support is `{(0,0)}∪({3,4}×Z₇)∪(Z₇×{3,4})`. Equivalently each coordinate marginal is an n=1 face point; p=uniform+ perturbations with frequencies 3/4 in at least one coordinate. Dimension 24 verified numerically (kernel basis 25, sum constraint).

Vertices/supports sampled: p2 nonlinear support **21**, p1² support **25**, uniform support49 (interior), random LP vertices supports18–25. No complete vertex enumeration is claimed.

---

## 2. Verified values and random LP-vertex table

Exact evaluator (sequential conditional rows) reproduces lead values:

| point | support | `R_J` | `B₂` | `E C_i` | target |
|---|---:|---:|---:|---|---:|
| p2 |21|**.234696531**|**.226114669**|`.7397222878,.8506666526`|.228518858|
| p1² |25|.409999807|.389056883|`.7097372833,.7097372833`|.275720995|
| uniform |49|1.407198822|1.060249386|`.3629939408,.3629939408`|.619539452|

p2 `Var=[.042144,.036924]` (from moment script); `R2=.311468746`, `R_phi=.65591386` known. B2(p1²)=2·.19452844=.38905688 verified; B2(uniform)=2·.53012469=1.06024939 verified.

**100 random LP vertices** over P₂ (random linear objectives, HiGHS; p=Bz, Bz≥0, sum=1): supports18–25; min R_J `.278395976` at support25; min B2 `.253438450` at support25; next vertices R_J `.298225`, `.303283`, `.303695`, `.304739`; all above p2. Random vertex-vertex segments sampled minima `.298225` (R_J), `.276238` (B2), also above p2. Thus p2 remains the lowest by far among sampled P2 points in this run (min R_J p2 `.234697` vs next sampled `.278396`; B2 `.226115` vs `.253438`). No below-p2 or negative point found. (Search is non-exhaustive; vertex enumeration/all-vertex proof open.)

---

## 3. Convexity/concavity along the simplex

For two P2 points `p_a,p_b`, their convex combination stays in P2. Along 199 random segments between sampled LP vertices (midpoint t=.5, endpoints t=0,1):
- B2: `mid − (end0+end1)/2 > 0` in **199/199** cases (concave-like); no convex-like case.
- R_J: `mid − avg > 0` in **199/199** cases (concave-like); no convex-like case.

Targeted segments (t=0,.01,.1,.25,.5,.75,.9,.99,1):
- p2→uniform: R_J `.2347→.2487→.3740→.5912→.9624→1.2749→1.3843→1.4070→1.4072`; B2 `.2261→.2391→.3518→.5320→.7989→.9884→1.0481→1.0601→1.0602`. Midpoint .9624 > endpoint avg .8210.
- p2→p1²: R_J `.2347→.2459→.3410→.4778→.6120→.5881→.4972→.4196→.4100`; B2 `.2261→.2365→.3226→.4401→.5502→.5349→.4628→.3973→.3891`. Nonmonotone (hump) but concave-like midpoint `.6120>(.2347+.41)/2=.3224`.
- p1²→uniform: R_J `.41→.4218→.5310→.7217→1.0401→1.2994→1.3886→1.4070→1.4072`; B2 `.3891→.3993→.4906→.6379→.8525→1.0030→1.0505→1.0602→1.0602`; concave-like.

**Interpretation/obstruction:** all observed segments are strictly concave-like for both R_J and B2, consistent with a possible theorem “R_J,B2 concave on P₂ ⇒ minimum at extreme points”, but this is **not proved**. If concavity held, one would still need a complete P₂ vertex enumeration and exact comparison with p2. No counterexample to concavity was found in 199 random + 3 targeted segments; interior points along tested segments are above endpoints. Non-concavity is not established either.

---

## 4. Analytic/SOS certificate attempt and obstruction

- **Non-polynomial target:** `R_J=Σ−ln E C_i−target`, with `E C_i` rational functions of p (row K=pW/m; m=θ^{-2} constant on P₂), `target=E[a]ln(1/s)` quadratic-over-m. `B2=Σ(z_i+z_i²/2)−target` is quadratic in `z_i=1−E C_i`, but `z_i` is rational; clearing denominators yields high-degree rational expressions, not a low-degree polynomial in the 24 free coordinates. No explicit SOS/tangent certificate was constructed.
- **KKT/at p2:** p2 is a support21 vertex (28 zero coordinates); its values are exact in Q(u1) in principle, but certifying global minimality of a log-rational over the 24-dim polytope requires either vertex enumeration+concavity, or a certified polynomial/SOS/interval bound; none exists. `R_J`/`B2` are not globally convex/convex-like (observed concave-like), so ordinary tangent/SOS at p2 is not a straightforward global lower bound. The phase-21 Handelman/SOS attempt was for a different cubic and numerically infeasible, not an exact dual.
- **Why n2 is not trivially easier than n3:** the H boundary deterministic-row obstruction is specific to n3, but n2 still has non-polynomial rational/log objectives, no proved concavity, and p2 is a boundary vertex with 28 active nonnegativity constraints; EC_i values at p2 are `.7397,.8507` not deterministic, but global positivity is not implied by local KKT.
- **Missing lemma/certificate:** one of:
  1. prove R_J (or B2) is concave on P₂ (or quasiconcave with minima at extreme points), enumerate all P₂ vertices exactly, and verify p2 attains the minimum `.234696531` (or B2 `.226114669`);
  2. construct a rigorous global lower bound/certificate (e.g. exact rational/SOS/interval B&B after clearing denominators) giving `B2≥B2(p2)` or at least a positive threshold;
  3. find a P2 point below p2 or negative. None achieved.

No negative R_J/B2, no below-p2 point, no non-concavity witness found. p2 remains best known P2 point; random LP vertices/segments all above p2. No Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase23/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_P2_search_structure.py` → `outputs/01_P2_structure.json`, `outputs/01_run.log` | P₂ kernel/support structure, exact R_J/B2 evaluator, 100 LP vertices, random-vertex and targeted convexity segments, p2/p1²/uniform values |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase-0 w1 `n2_minimizers.json`; prior phase outputs. Pinned interpreter used; no pycache/network/writes outside this member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| P₂ Fourier support `{(0,0)}∪({3,4}×Z₇)∪(Z₇×{3,4})`, affine dim24; marginals are n1 face; p2 support21, p1² support25 | exact/eigen-decomposition | §1; `01_P2_structure.json` |
| p2 R_J=.234696531,B2=.226114669; p1² .409999807/.389056883; uniform1.407198822/1.060249386; values reproduce lead/phase22 | numeric exact evaluator | §2 |
| 100 random LP vertices min R_J .278396, min B2 .253438, all >p2; random-segment minima .298225/.276238; no below-p2/negative found | numeric non-exhaustive | §2 |
| 199 random vertex segments + 3 targeted: R_J and B2 strictly concave-like (mid>avg) all; no convex-like case; concavity unproved | numeric/observation | §3 |
| No SOS/tangent certificate; EC_i rational, R_J log-rational, target quadratic-over-m, B2 quadratic in rational z; p2 boundary vertex; phase21 not applicable | obstruction | §4 |
| Exact proof min R_J/B2 at p2, or vertex enumeration/concavity theorem, or SOS/interval certificate | **OPEN** | §4; blocker |
| Any Θ(C7) corridor movement | none | — |
