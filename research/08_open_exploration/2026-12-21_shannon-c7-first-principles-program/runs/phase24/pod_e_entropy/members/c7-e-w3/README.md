# c7-e-w3 — Phase 24: rational `B₁` formula, vertex/concavity tests, and SOS obstruction on `P₂`

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-141`) |
| Phase-24 target | derive explicit rational formula for `B₁`; test concavity/linearity and vertex minimum; characterize P₂ vertices/supports; attempt B₁≥0 via concavity+vertex enumeration or SOS/Handelman; exact obstruction |
| Status | `partial` — explicit rational formula derived and verified at p2. `B₁` positive on all sampled points; p2 `.181092201`; 250 new random LP vertices min **`.180068997`** (support22), mean `.237160`; known sample min from lead `.17877708` at LPvertex83; **no negative**. Along 198 random vertex segments `B₁` is strictly **concave-like** (midpoint > endpoint average, 198/198; second differences negative), while target is convex-like; concavity is **not proved**. Complete vertex enumeration not done. SOS/Handelman: `B₁` is rational with mixed denominators (`r_b(y1)`), not low-degree polynomial; clearing denominators high degree; no certificate. No proof and no counterexample. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Explicit rational formula for `B₁` on P₂

Write `P=(p_{a,b})_{7×7}`, `u=u₁`, `w(a,y)=1_{a=y}+u·1_{y=a±1}` (i.e. `W1` entries), `m=p^T(W1⊗W1)p`. On P₂, `W1 P W1=m J`, `W1⊗W1 p=θ^{-2}1`, so **`m=θ^{-2}` constant**. Let `r_b(y1):=(P W1)_{y1,b}=Σ_{y2}P_{y1,y2}w(b,y2)`.

The first sequential conditional distribution is `q₁(y1|a,b)=w(a,y1) r_b(y1)/m`. Hence
```
E C₁ = m^{-2} Σ_{a,b,y1} P_{a,b} w(a,y1)² r_b(y1)².
```
For step 2, given prefix `y1`: `q₂(y2|a,b,y1)=w(b,y2)P_{y1,y2}/r_b(y1)`, so
```
E C₂ = m^{-1} Σ_{a,b,y1} P_{a,b} w(a,y1) [Σ_{y2} w(b,y2)² P_{y1,y2}²] / r_b(y1).
```
This is the **sequential conditional** collision (not the marginal y2 collision; the marginal formula is different). The target is
```
E[a] = m^{-1} Σ_{a,b,y1,y2} P_{a,b}P_{y1,y2} w(a,y1)w(b,y2)(adj(a,y1)+adj(b,y2)),
target=E[a] ln(1/u).
```
Thus
```
B₁ = 2 − E C₁ − E C₂ − E[a] ln(1/u).
```
`E C₁` is cubic/m²; `E C₂` is quartic/(m·linear `r_b`); `E[a]` quadratic/m. Formula verified numerically at p2: EC₁ `.739722287782`, EC₂ `.850666652606` (direct sequential evaluator), and symbolic formula gives same to ~1e−15. On P₂, `m=θ^{-2}=.090851972...`.

---

## 2. Values, vertex sampling, and concavity (`scripts/01_B1_structure.py` → `outputs/01_B1_structure.json`)

Fixed points:

| point | `B₁` | `B₂` | `R_J` | `E C_i` | target |
|---|---:|---:|---:|---|---:|
| p2 |**.181092201**|.226114669|.234696531|`.7397222878,.8506666526`|.228518858|
| p1² |.304804438|.389056883|.409999807|`.7097372833,.7097372833`|.275720995|
| uniform |.654472666|1.060249386|1.407198822|`.3629939408,.3629939408`|.619539452|

**250 new random LP vertices** (HiGHS, random objectives, p=Bz≥0,sum1, verified `Wp=θ^{-2}1`): B₁ mean `.237160`; min **`.180068997`** at support22 (it=110), i.e. slightly below p2 `.181092201`; next `.182290`, `.184573`, `.189650`, `.190821`, `.191644`; support counts mostly24–25 with support22 min. Lead's wider sample min `.17877708` at LPvertex83 remains the lowest known. **No negative B₁ found**; all sampled B₁>0.

**Concavity:** along 198 random vertex-vertex segments (t=0,.25,.5,.75,1):
- `B₁(mid)−(B₁(0)+B₁(1))/2 >0` in **198/198**; min difference `.051969`, median `.177211`; no convex-like case.
- Mean second differences at t=.25,.5,.75: `[-.092888, -.082313, -.093776]` (all negative, nonzero curvature; B₁ is not linear).

Targeted segments (t=0,.01,.1,.25,.5,.75,.9,.99,1) B₁:
- p2→uniform: `.18109→.19052→.26780→.37873→.52457→.61953→.64858→.65441→.65447`; midpoint .52457 > endpoint avg .41778.
- p2→p1²: `.18109→.18859→.24815→.32346→.39138→.38826→.34904→.30995→.30480`; hump but midpoint .39138 > avg .24295.
- p1²→uniform: `.30480→.31113→.36571→.44717→.55579→.62748→.64985→.65442→.65447`; midpoint .55579 > avg .47964.

Target `E[a]ln(1/u)` is **convex-like** along tested segments (midpoints `.521784 vs avg .424029`; `.403160 vs .252120`; `.533585 vs .447630`). So B₁ = constant − EC₁ − EC₂ − target being concave-like comes from EC/target curvature; no proof.

---

## 3. Analytic/vertex/SOS proof attempt and exact obstruction

- **Concavity + vertex reduction:** all observed B₁ segments are concave-like, suggesting `min_{P₂}B₁` at extreme points. If one proved B₁ concave (or quasiconcave with minima at vertices), one would still need a **complete P₂ vertex enumeration** and exact B₁ comparison: 250 random LP vertices min `.180069`; lead sample `.178777`; p2 `.181092`; none negative. No all-vertex enumeration; no concavity theorem. P₂ vertices have supports 21–25 (p2 21, p1² 25; random vertices 22–25; support histogram from lead includes 21:2,22:2,23:52,24:167,25:977).
- **P₂ structure:** Fourier support `{(0,0)}∪({3,4}×Z₇)∪(Z₇×{3,4})`, affine dim24; `W1 P W1=θ^{-2}J`. Vertices are sparse boundary points (up to25 nonzero entries); p2 exact algebraic support21. No simple product/block decomposition of all P₂ vertices.
- **SOS/Handelman:** B₁ is **rational**, not polynomial: `EC₁` cubic/m², `EC₂` quartic/(m·r), target quadratic/m, with `r_b(y1)=ΣP w` linear in P. Clearing denominators multiplies by `∏ r_b(y1)` and yields high-degree expressions; `m` constant on P₂ helps only partially. No low-degree SOS/Handelman certificate constructed; B₁ is observed concave-like (not convex), so a tangent/sum-of-squares lower bound at p2 is not a direct route. The phase-23 Handelman LP was for another objective and numerically infeasible, not an exact certificate.
- **Local KKT:** p2 support21; phase23 found p2 first-order optimal for R_J/B2; B₁ itself is minimized around other vertices (LPvertex83 `.178777`), so p2 is not the B₁ vertex minimum sample. No local KKT inequality yields global B₁≥0.
- **Missing theorem/certificate:** prove concavity of B₁ on P₂ (or another global vertex-reduction principle) plus enumerate all vertices and verify B₁≥0; or construct a rigorous rational/SOS/Handelin/interval lower bound; or find B₁<0. None achieved. B₁≥0 on P₂ would imply B₂>0 and R_J>0 on P₂ by the valid hierarchy, but would not cover n3 H/p1⊗p2/p1³ etc.; no Θ claim.

No negative B₁ found; no proof. Corridor unchanged; EOH out of scope.

---

## 4. Artifacts

Under `runs/phase24/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_B1_structure.py` → `outputs/01_B1_structure.json`, `outputs/01_run.log` | exact sequential B₁ evaluator; rational formula; p2/p1²/uniform; 250 LP vertices; 198 random segments concavity/second-difference; targeted segments |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase-0 w1 `n2_minimizers.json`; prior phases. Pinned interpreter used; no pycache/network/writes outside member dir. No Θ(C7) claim; EOH out of scope.

---

## 5. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Explicit rational B₁ formula: EC₁=m⁻²ΣP w² r², EC₂=m⁻¹ΣP w [Σw²P²]/r, E[a] quadratic/m, B₁=2−EC₁−EC₂−E[a]ln1/u; m=θ⁻² on P₂; verified p2 | exact formula + numeric | §1; `01_B1_structure.json` |
| Fixed values p2 .181092201, p1² .304804438, uniform .654472666; B₁ positive all sampled | numeric | §2 |
| 250 random LP vertices B₁ min .180068997 support22 (below p2 .181092), mean .237160; lead known min .17877708; no negative | numeric non-exhaustive | §2 |
| 198/198 vertex segments B₁ concave-like (mid>avg), negative second differences; target convex-like; concavity unproved; non-linear | numeric observation | §2 |
| No SOS/Handelman certificate: B₁ rational with r_b denominators, mixed degrees, observed concave not convex; complete vertex enumeration missing | obstruction | §3 |
| Proof B₁≥0 on P₂ via concavity+vertices or SOS/interval; counterexample B₁<0 | **OPEN**, no counterexample | §3; blocker |
| Any Θ(C7) corridor movement | none | — |
