# Pod S — PHASE 8 RESULTS (task-89, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase8/pod_s_spectral/`. **Status:** Phase-8 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..7 inputs read-only.

**Task:** independently attack the u1-face entropy floor
`H(p) ≥ (2/3)n ln7` for `p∈ker R_n∩Δ` (linear-code case proved Phase 7); use
uncertainty/Fourier/polynomial/compression or find a nonuniform counterexample;
if face solved, extend to s>u1 global minimizers. **Result:** no proof and no
counterexample; face remains OPEN; s>u1 extension not attempted beyond
conditional reduction. Computational evidence n≤3 supports the floor and a
stronger Rényi-2 collision bound.

---

## 1. Setup and exact reformulation

At `s=u1=1/(2cos(π/7))=0.5549581320873712`, `θ=7/(1+2u1)=3.3176672073940954`,
`W=W_u1=I+u1 A(C7)`, `W=θ^{-1}J+R` with `R⪰0`, `R1=0`; `W` eigenvalues
`7/θ, 1.69202×2, 0.75302×2, 0×2` (zero modes frequencies `±3` = `{3,4}`).
`R_n=W^{⊗n}−θ^{-n}J^{⊗n}`, face `P_n=ker R_n∩Δ` = all global minimizers at
u1; `W^{⊗n}p=θ^{-n}1` for p∈P_n.

**Fourier reformulation (w1,w2,w3,w4,w5 verified):**
`P_n = {p∈R^{7^n}: p≥0, Σp=1, \hat p(0)=1, \hat p(ξ)=0 ∀ξ∈B^n\{0}}`,
`B={0,±1,±2}` (5 symbols), since zero-mode frequencies are those with some
coordinate in `{3,4}`; equivalently `p̂` supported on `{0}∪Z`,
`Z=F7^n\B^n`. Constraint ranks (w5): n=1: `5−1=4`? kernel dim `7−5+1=3`,
affine dim2; n=2: rank `5²−1=24`, kernel dim `7²−5²+1=25`, affine face dim24;
n=3: rank `5³−1=124`, kernel dim219, affine face dim218. General:
rank `5^n−1`, linear kernel `7^n−5^n+1`, affine face dim `7^n−5^n`.

**Known:** `p_x≤θ^{-n}` ∀x (diagonal `W^{⊗n}_{xx}=1`, equation
`W^{⊗n}p=θ^{-n}1`, nonnegative entries) ⇒ `H(p)≥n lnθ=1.19926n`.
Linear-code class: p uniform on `H=K^⊥` with `K` hit `{3,4}`; Alon–Füredi
(Phase 7) gives `dim K≤n/3`, so `H=(n−k)ln7≥(2/3)nln7`; direct sums of
`span(1,2,3)` attain equality at n=3k (e.g. n=3 hyperplane `H={x0+2x1+3x2=0}`,
|H|=49, `H=2ln7`, ratio `R=.093411091947`).

## 2. Bottom line — no proof, no counterexample

- **Target floor `H(p)≥(2/3)n ln7` remains unproved for general nonuniform
  p∈P_n.** Nonlinear extreme points exist (n=2 samples support21-25,
  nonuniform weights; n=3 random vertices support up to125), so the linear-code
  Alon–Füredi proof does not exhaust `P_n`.
- **No counterexample found.** All tested n≤3 points satisfy the floor (and a
  stronger Rényi-2 collision bound):
  - n=1: all 7 vertices enumerated; min H=`1.52763778` > floor `1.29727343`;
    max `||p||₂²=.23085101` < `7^{-2/3}=.27327588`.
  - n=2: 4000+ random LP vertices + adaptive LP max: min H=`2.84653426`
    (support21, lead; w3/w4 reproduce), floor `2.59454687` (entropy gap
    +0.25199); max `||p||₂²=.06317316` < `7^{-4/3}=.07467971`.
  - n=3: random vertices H≥`4.43` (w2/w4; w3 min `4.48258`), floor
    `3.89182030=2ln7`; hyperplane `p_H` attains equality `H=2ln7`,
    `||p||₂²=1/49=7^{-2}`. No point below floor found.
  - n=3 structured mixtures: hyperplane coset mixtures H=ln49+H(w)≥ln49,
    `||p||²=(1/49)Σw_c²≤1/49`; product n2best×n1best H=4.374; n1 products
    H=4.583; uniform H=3ln7=5.838.
- **Stronger sufficient target:** prove **`||p||₂²≤7^{-2n/3}`** for all
  p∈P_n. Since `H≥H_2=−log||p||²`, this gives `H≥(2/3)nln7`, hence on u1 face
  `Δ≥(2/3)ln7−lnθ=.0980115451` and `R=nΔ/I_q≥[(2/3)ln7−lnθ]/lnθ
  =.0817265571>1/16`. Equality at n=3 `p_H`: `||p_H||²=1/49`,
  `H=H_2=2ln7`. All n≤3 samples satisfy this bound; no proof.

## 3. Theory/obstructions (w1,w2,w4, lead)

- **Exact vertex characterization (w3):** p∈P_n is a vertex iff its support S
  satisfies `|S|≤5^n`, the characters of `B^n` restricted to S are linearly
  independent (rank |S|), and `p_S>0` solves `A_S p_S=b` uniquely. Entropy
  concave ⇒ minimum over P_n attained at a vertex. n=1: all 7 vertices; n=2:
  >1500 vertices found; n=3: extreme supports up to125.
- **Linear relaxations too weak (w4):** max-atom LP over P_n equals `θ^{-n}`
  for n=1,2,3 (`.3014166,.0908520,.0273843`), strictly above the collision
  target `7^{-2n/3}` (`.273276,.074680,.020408`). The even positive-definite
  autocorrelation relaxation (`r≥0, Σr=1`, Fourier supported in `Z`, `r̂≥0`,
  r even) also maxes at `r_0=θ^{-n}`. So max-atom/L∞ entropy gives only
  `nlnθ=1.199n`; proof must use quadratic factorization `r=p*p̃` or entropy
  itself. (w3: majorization bound using top1/top2 constraints gives
  `||p||²≤.090795` at n=2, also above target .074680.)
- **Polynomial method:** Alon–Füredi covers only linear uniform codes
  (`dim K≤n/3`; equality direct sums). Nonlinear extreme points exist (n=2
  support21), so not exhaustive. No generalization to weighted p or arbitrary
  extreme points obtained.
- **Uncertainty/marginals (w4, lead):** every subset marginal of p∈P_n lies
  in P_|S|; products of P_1 points lie in P_n with additive entropy. But
  entropy is subadditive (gives upper, not lower, sum bounds). Support
  uncertainty gives `H≥nln7−ln|Z|≈0` since `|Z|=7^n−5^n+1`. Rényi-2
  uncertainty `H_2(p)+H_2(π)≥nln7` (π normalized spectral distribution)
  matches equality at p_H but `H_2(π)` can exceed `(1/3)nln7` on non-hyperplane
  points (n=1 vertex Fourier support `{0,±3}` size3, Hπ=ln3=1.099>.649), so
  insufficient alone.
- **Products/convexity:** product of face points stays in P_n with additive
  entropy; convex combinations cannot lower H below component minimum
  (concavity). n=1 product entropy 1.5275n > floor; n2/n3 minima are
  nonproduct.
- **Reduction to TRMI:** if floor proved, on u1 face `m=θ^{-n}`,
  `nΔ=H−nlnθ`, `I_q=n(Λlnu1+lnθ)≤nlnθ`; floor gives
  `Δ≥.0980115451` and `R≥.0817265571>1/16`, proving weak TRMI(1/16) at u1
  for all face points (Phase 7 proved it only for uniform linear-code
  minimizers). It does **not** directly handle s>u1 global minimizers (those
  are not in ker R_n∩Δ; target there is entropy gap `H≥(17/16)L`,
  `L=−log m≤nlnθ`). No finite-only Θ claim.

## 4. Verdict and open problems

- **PROVED/VERIFIED:** face Fourier reformulation and dimensions; `p_x≤θ^{-n}`
  ⇒ `H≥nlnθ`; vertex characterization; n=1 all vertices; n=3 hyperplane
  equality for entropy/collision; linear-code case (Phase 7); conditional
  equivalence floor ⇒ TRMI(1/16) on u1 face; Rényi-2 sufficient bound.
- **OPEN:** prove `||p||₂²≤7^{-2n/3}` (or entropy floor) for all p∈P_n;
  certify global min entropy / max collision for n=2 (only sampling; linear
  relaxations too weak); nonuniform n≥3 vertices; s>u1 global minimizers
  untouched beyond conditional reduction.
- **No counterexample found** to floor or collision bound at n≤3; no
  certified-global or face point below floor. Corridor unchanged.

## 5. Files

`PHASE8_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (n2 probes `outputs/n2_*.npy`,
notes), `w1_face_fourier/`, `w2_entropy_search/`, `w3_extreme_face/`,
`w4_poly_uncert/`, `w5_phase8_audit/`. Each worker dir has README,
submission, scripts, outputs.
