# Pod S — PHASE 9 RESULTS (task-93, tree-6be26c8968d658d3)

**Pod:** `c7-pod-s` (lead + same five workers `c7-s-w1..w5`). **Write scope:**
only `runs/phase9/pod_s_spectral/`. **Status:** Phase-9 complete. **No corridor
movement:** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only
C7 claim. Phase-0..8 inputs read-only.

**Task:** prove `||p||²≤7^{-2n/3}` for all p∈P_n=ker R_n∩Δ at u1, or find a
certified nonlinear counterexample; use exact vertex characterization/Fourier
positivity/entropy minimization; extend to s>u1 if possible.

**Result:** **no proof and no certified counterexample.** The collision bound
(and hence the entropy floor `H≥(2/3)nln7`) remains OPEN; stronger global
relaxations/attempts at n=2 still too weak; n=3 hyperplane attains equality
`||p||²=1/49=7^{-2}`, `H=2ln7`; no nonuniform point above target or below
floor found. s>u1 not attempted.

---

## 1. Setup (inherited, re-verified)

u1=1/(2cos(π/7))=.5549581320873712; θ=7/(1+2u1)=3.3176672073940954;
W_u1 PSD zero modes freqs {3,4}; R_n=W^{⊗n}−θ^{-n}J^{⊗n};
**P_n=ker R_n∩Δ={p≥0, Σp=1, \hat p(ξ)=0 ∀ξ∈B^n\{0}}**, B={0,±1,±2};
constraint rank5^n−1, kernel dim7^n−5^n+1, affine face dim7^n−5^n.
**Vertex criterion (Phase8 w3, re-used):** p vertex iff support S, |S|≤5^n,
characters of B^n restricted to S linearly independent (rank |S|), p_S>0
unique solution A_S p_S=b. p_x≤θ^{-n} ⇒ H≥nlnθ. Collision target
`||p||²≤7^{-2n/3}` ⇒ H≥H2≥(2/3)nln7. **n=4 target corrected:** 7^{-8/3}=
.00557705884 (not .00491). Known n=1 all7 vertices; n=3 hyperplane equality.

## 2. No counterexample found (n≤4)

- **n=1 (Phase8 exact):** min H1.52763778 > floor1.29727343; max ||p||²
  .23085101 <7^{-2/3}=.27327588.
- **n=2:** sampled vertices (w2 300 random min H2.9022/max collision .061334;
  w3/lead 1500-4000+ min H2.8465342631 support21 nonuniform, max
  ||p||²=.06317315631; w5 independent 250 random max collision .0613628168,
  min H2.9121). Target .07467970837; floor2.5945468654. All pass, no global
  certificate. w2 random sparse supports sizes15–24 infeasible (size25
  generic feasible); supports21–25 observed among LP vertices.
- **n=3:** random LP vertices H≥4.43–4.48 (w1/w2/w3/w4/lead); w2 collision
  ascent 13 starts best collision=.01432–.01562, H4.3485–4.4138; lead 60
  sparse-objective LP vertices support125, min H4.452426, max collision
  .014151 <1/49; w5 checked lead point in face (residuals 1e-14) H4.452426.
  **Hyperplane p_H: support49, H=ln49=2ln7=3.89182029811 exactly, collision
  ||p_H||²=1/49=7^{-2}=.02040816327 exactly** — attains both conjectured
  bounds (target equality); vertex rank49; W³p=θ^{-3}1/Fourier residual
  1e-17. Structured coset mixtures: collision Σλ_i²/49≤1/49, H≥ln49; w5 100
  mixtures max collision .011823≤1/49, min H4.805≥ln49. No point below floor
  or above 1/49 found. (Hyperplane support has full column rank49 so no
  nullspace perturbation on support.)
- **n=4 structured products:** p1^{⊗4}: collision .002840<target .005577,
  H6.1106>floor5.1891; p2_c⊗p2_c: .003762<target, H5.8401>floor;
  p2_e⊗p2_e: .003675<target, H5.8079>floor. No n=4 vertex LP (dim1776).
- **Support/vertex probes (w2):** n2 random sparse supports15–24 no feasible
  nonnegative solution (best residual at size24 0.003); n3 sizes21–100 no
  feasible nonnegative (size125 generic residual 5e-15). Supports<49 at n3
  not found; no proof none exist.

## 3. Stronger global relaxations / proof attempts (all insufficient)

- **n=2 level-1 moment SDP** (y=E[p], Y=E[ppᵀ], moment matrix ⪰0, AY Aᵀ=bbᵀ,
  maximize trY): SCS value **.0908520328**.
- **n=2 positive-definite autocorrelation LP:** r=p*p̃≥0 in P_2,
  \hat r=|\hat p|²≥0, maximize r(0): HiGHS **.09085197228**.
- **n=2 pair-mass majorization:** M1=.0908519723, M2=.1817039446; top1/top2
  bound **.0907952843**.
All above target .0746797084; none certifies n=2. **Need higher-order
SOS/Lasserre or exact branch-and-bound/support enumeration.** Exhaustive
enumeration not completed (w3 Qhull halfspace intersection in 24D/49 facets
constructed with interior uniform1/49 but did not finish; no vertex list).
- w1/w4 theory/SOS/polynomial/Fourier positivity attempts: no proof or
  counterexample obtained (see their dirs/reports); linear max-atom/
  autocorrelation relaxations (Phase8 w4) equal θ^{-n} and exceed target.
  Missing: a genuinely quadratic/entropy/polynomial argument exploiting
  r=p*p̃ or positivity beyond linear PSD constraints.
- **Entropy relation:** Rényi-2 bound is sufficient for floor but stronger
  than needed; at n=3 floor=3.89182 while (17/16)·3lnθ=3.8226; a point with
  H<ln49 but H>3.8226 would refute the stronger collision/entropy conjecture
  yet still pass the sufficient TRMI(1/16) entropy-gap bound; only
  H<3.8226 would threaten TRMI via that route. None found.
- **s>u1:** not attempted beyond conditional reduction. Face floor is
  u1-specific; s>u1 global minimizers need entropy gap H≥(17/16)L,
  L=−log m≤nlnθ.

## 4. Verdict and open problems

- **VERIFIED:** exact vertex criterion; n=1 all vertices; n=3 hyperplane
  exact equality for collision and entropy; coset mixture/product formulas;
  n=2/n=3/n=4 samples all pass; stronger n=2 relaxations still too weak.
- **OPEN:** prove `||p||²≤7^{-2n/3}` (or H≥(2/3)nln7) for all p∈P_n;
  certified global max ||p||²/min H for n=2; support classification at n=3
  (supports<49? nonuniform48?); higher-order SOS/branch-and-bound; s>u1.
- **No counterexample found** at n≤4 (n4 structured only). No finite-only
  Θ claim; corridor unchanged.

## 5. Files

`PHASE9_RESULTS.md`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json`,
`POD_REPORT.md/json`, `README.md`, `lead/` (n3 sparse LP probes),
`w1_collision_theory/`, `w2_counterexample_search/`, `w3_n2_global/`,
`w4_sos_polynomial/`, `w5_phase9_audit/`. Each worker dir: README,
submission, scripts, outputs (w1/w4 null-result reports; w2/w3/w5 full).


## 6. Additional exact results (w4, Phase 9)

- **n=1 collision bound PROVED analytically (w4).** Writing
  `p_x=(1/7)(1+2ρ cos(2π·3x/7−φ))`, among the 7 equally spaced angles one
  lies within `π/7` of `π`, giving `ρ≤1/(2cos(π/7))=u1`; hence
  `||p||²≤(1+2u1²)/7=.2308510081 < 7^{-2/3}=.2732758833`, attained by the
  n=1 vertex. (This recovers the exact n=1 maximum.)
- **Exact obstruction to naive PSD-multiplier/SOS degree-2 certificates.**
  Any decomposition `C0−||p||² = p^T(−I+A^THA)p + const` with
  `−I+A^THA⪰0` is impossible: `ker(A)` has dimension `7^n−5^n=2,24,218`
  (n=1,2,3), and for nonzero `v∈ker(A)` the quadratic form equals
  `−||v||²<0`. SCS reported infeasible for n=1,2. Thus a proof must use
  `p≥0` genuinely (copositive multipliers), higher-degree SOS, or
  entropy/nonlinear structure. Equivalent copositive geometry:
  `p=u+z`, `z∈V` zero-mode subspace, `z_x≥−7^{-n}`, maximize `||z||²`;
  target `||z||²≤7^{-2n/3}−7^{-n}`; no explicit certificate found n≥2.
- w4 other routes insufficient: max atom only `θ^{-n}`; max-atom and
  autocorrelation LP both `θ^{-n}>7^{-2n/3}`; `W^{⊗n}p=θ^{-n}1` gives
  `||p||²=θ^{-n}−offdiag_energy` with no simple bound; Rényi-2 uncertainty
  insufficient; Alon–Füredi covers only linear subclass.
- w1 null MILP min-support probe: n=2 time-limited 60s incumbent support22
  LP bound10 (support21 feasible known); n=3 120s incumbent124 LP bound13
  (hyperplane support49 feasible). No useful lower bound/counterexample.
