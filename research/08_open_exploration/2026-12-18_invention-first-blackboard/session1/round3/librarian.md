# Librarian — Round 3 exact prior-art lookup

*Scope and method.* Read the Round-3 brief and the Round-2 notes, then queried the local
`memory/ARCHIVE_INDEX.sqlite` with
`python3 -B tools/archive_local.py "<query>" --limit 8` from
`research/08_open_exploration/2026-12-18_pan-math-synthesis/`, plus direct file inspection
and a repository-wide text grep. No web. Only the archive/production records below count
as prior art; the `2026-12-18_invention-first-blackboard/session1/` files are excluded
(they are the current session). Paths are relative to the repository root. Verdicts use
the requested four labels; “not found” means no exact prior statement was located, not a
veto.

---

## (a) Umbrella weight body `W7`, `U(C)`, uniform-vector extremality, nonuniform premium, localization

1. **The body itself.** Nearest prior is the exact 5D Lovász umbrella for `C7`:
   `research/01_spectral_and_upper_atlas/discovery_v5_archive/stage1_spectral_report.md:16-22`
   gives `u_x ∈ R^5`, `θ(C7)=7cos(π/7)/(1+cos(π/7))`, and verifies
   `c·u_x=θ^{-1/2}`, `(c·u_x)^2=1/θ` for every `x`. Hence the uniform vector
   `a*=(1/θ,...,1/θ)` and its realizing umbrella are prior, **identical** to A-I4's
   content and B10's representation. Also
   `research/04_specialized_attacks/asymptotic_dual_attack/track1_ub/REPORT_TRACK1_UB.md:43-47`:
   “minimal-dimension exact Lovász umbrellas” have `|<h|φ_u>|²=1/ϑ(G)` for all vertices,
   `C7` has minimal rank 5, with an algebraic proof that rank 3 is impossible.
   **Verdict: identical object/value; Round-2's `W7` is this well-known umbrella body.**

2. **Which “theta body” is `W7`?** The archive's `TH(G)` is the diagonal θ-body
   (`max_{x∈TH(G)} Σx = ϑ(G)`); for `C7` its uniform maximizer is `(θ/7)1`, as used in
   `research/07_mechanism_campaigns/c7_discovery_lab/TEST_LOG.md:13-16,20` and
   `research/06_socratic_steps/socratic_step19_blackboard/blackboard/r6_branchA.md:151-155`.
   Round-2's `W7` imposes orthogonality on **non**-edges of `C7`, i.e. edges of `C7^c`;
   with the same convention `W7 = TH(C7^c)`, whose optimum is
   `ϑ(C7^c)=7/θ=2.109916264…`. That value is already the calibration endpoint at
   `REPORT_TRACK1_UB.md:37,70-71` (`C7^c` row). **Verdict: identical values, but a
   complement/normalization convention for the name “theta body” — the archive's
   `TH(C7)` (max `θ`) must not be confused with `W7=TH(C7^c)` (max `7/θ`).**

3. **Uniform vector maximizes total weight.** This is a special case of a prior general
   theorem: `TEST_LOG.md:13-16,20` (T-01) records `S(G)={x/θ: x∈TH(G), Σx=θ}` and
   “for every vertex-transitive `G`, uniform ∈ `S(G)`”, proved by averaging a maximizer
   over `Aut(G)`; see also `r6_branchA.md:153-155`. Take `G=C7^c`: the uniform point is
   `x=(θ(C7^c)/7)1=(1/θ)1=a*`, so it maximizes `Σx` on `W7`, with value `7/θ`.
   **Verdict: identical maximizer fact (special case of the vertex-transitive averaging
   argument).** The explicit circulant two-variable LP, active eigenvalues `{0,3,4}`, and
   the exposedness/uniqueness discussion were not found verbatim; they are new
   refinements of a prior fact, not a new fact.

4. **Nonuniform premium / Bessel defect.** The Bessel defect inputs
   `ρ_d=|C|/θ^d` for `d=1,2,3` (`|C|=3,10,33`) are tabulated at
   `stage1_spectral_report.md:30-46` (`0.904250, 0.908520, 0.903682`); the exact
   decomposition `δ(C)=(1-U(C))+(U(C)-|C|/θ^n)` and the name/quantity
   `v_U(C)=U(C)-|C|/θ^n` were **not found** as such. Nearest handle-variation prior is
   `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle4_upper/README.md:1-15,45`:
   it optimizes an arbitrary positive combination of squared, unequal, root-adaptive
   handles for a **pair-conditioned** Lovász bound, and proves “keeping one marked word
   saves exactly zero”. That is a different optimization (pair conditioning on a fixed
   product frame) from maximizing `L_C` over the global `W7`; **different normalization /
   different object**. `research/01_spectral_and_upper_atlas/c7_new_math/cycle10/banach/cycle10_banach.md:33-38`
   also deforms umbrella vectors by a parameter `β` (`u_a(β)=(1/√ϑ)c+√β u_a^⊥`) for
   Petz divergences; again different object. **Verdict: premium and its equality
   `v_U=δ` not found; the defect values are prior.**

5. **Localization obstruction.** `U(C)=1` when `C` contains a word in `K^n`, `K` a
   clique of `C7`, with `q_K=1_K`. Not found verbatim. Nearest prior ingredients:
   (i) tensor products of θ-body points are θ-body points for strong products —
   `r6_branchA.md:254-260` (“product TH point `x^{⊗n}` with `x∈S(G)` lies in `S(G^{⊠n})`”),
   and `TEST_LOG.md:13-14`; (ii) “keeping one marked word saves exactly zero”, i.e. a
   single saturated word carries the bound — `cycle4_upper/README.md:1-3`. Since a clique
   `K` of `C7` is a stable set of `C7^c`, `1_K∈TH(C7^c)=W7`; then `q_K^{⊗n}` gives product
   weight 1 on the word in `K^n` and `L_C(q_K^{⊗n})≥1`, so `U(C)=1` follows in one line
   from the prior tensor-product fact. **Verdict: not found as a named lemma; an
   immediate special case of prior θ-body tensor multiplicativity plus
   `1_K∈TH(C7^c)`.**

---

## (b) Proximity polynomial `P_C(t)`, Fourier transform, real-rootedness/Hankel, separation density `p_i ≤ 2/3`

1. **`P_C(t)`.** No prior occurrence of this exact normalized pair polynomial
   (`P_C(1)=1`, `[t^n]P_C=1/M` for a code) was found; `"proximity polynomial"` gives 0
   archive hits. The nearest prior object is Delsarte's **inner distribution** of the
   allowed-difference distribution: `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase0_blackboard/00_ADVERSARIAL_DIRECTION_AUDIT_S41.md:156-162`
   (“every non-tautological spectral statistic is a linear statistic of the
   allowed-difference distribution `{N_C(z): z∉T^d}`. That is Delsarte's inner
   distribution, and Law M3-D1 is a MacWilliams-transformed statement about it”), and
   `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/ROUND2_CROSS.md:28-36`.
   `P_C` is the two-class coarse-graining of that distribution by the number `r(x,y)` of
   close coordinates; thus it is a **special case (coarser normalization)** of Delsarte's
   distance profile, which retains more information. Another look-alike is the local
   distance enumerator `Q_y(t)=Σ_k b_k(y)t^k` inside a radius-1 cube
   (`research/05_exact_theta_stages/stage26_theta_c7/integration/CYCLE11_QUORUM_BLACKBOARD.md:46-49`;
   `research/05_exact_theta_stages/stage37_first_principles_reset/phase3_audit/AUDIT_B_NUMERICAL_AND_COMBINATORIAL_REPLAY.md:42-53`)
   — a per-observer cube count, not the global pair distribution; **different object and
   normalization**.

2. **Fourier identity (P1).** No verbatim prior display of
   `P_S(t)=(1/M)Σ_k p_S(k)∏_i(7·1_{k_i=0}+(t−1)λ_{k_i})` was found. It is the
   Parseval/Fourier-inversion identity for the product kernel `κ_t`; its spectral side is
   the MacWilliams transform of the inner distribution already identified at S41:158.
   The single-coordinate eigenvalues (`λ_j = 1+2cos(2πj/7)`, with the `C7` 5D representation
   using modes `0,±1,±2`) are prior at `stage1_spectral_report.md:18-22`.
   The local distance enumerator `Q_y(t)` (`CYCLE11_QUORUM_BLACKBOARD.md:46-49`) uses a
   different kernel (radius-1 cube). **Verdict: standard identity, not found in this
   exact normalization; ingredients prior.**

3. **Real-rootedness / Newton / Hankel for `P_C`.** Not found for this polynomial.
   Precision of nearest hits: univariate **independence** polynomial real-rooted and
   ultra-log-concave through `C7^2`
   (`research/01_spectral_and_upper_atlas/c7_new_math/cycle4/banach/cycle4_banach.md:44-50`);
   Newton/Maclaurin/real-rootedness of `I(C7^⊠3,z)`
   (`AUDIT_B_NUMERICAL_AND_COMBINATORIAL_REPLAY.md:45`); conditional pgf real-rootedness
   was previously **refuted** (`research/07_mechanism_campaigns/c7_discovery_lab/seats/field-probability.md:58,95-102`,
   `12/20` conditional pgfs non-real); Hankel–Stieltjes moment bounds on hole packing
   (`research/05_exact_theta_stages/stage26_theta_c7/dual/CYCLE1_REPORT.md:48-56`) and a
   Boolean–Hankel moment LP over the Lovász distribution
   (`research/01_spectral_and_upper_atlas/c7_new_math/cycle9/algebra/cycle9_algebra.md:64`).
   All are different objects (independence polynomials, Gibbs pgfs, Fourier/moment
   matrices) and different normalizations. **Verdict: not found for `P_C`; every nearby
   real-rootedness/Hankel result concerns a different polynomial.**

4. **Separation density `p_i≤2/3`, `W(C)≤2n/3`.** No prior statement of this
   single-coordinate bound or its equality rigidity was found. Its underlying step is
   Motzkin–Straus on the blow-up of the 3-clique `A_t` of the escape graph
   `C7^c`; Motzkin–Straus prior appears at
   `research/02_discovery_stages/stage18/round1/spectrum_r1.md:87-109` and
   `research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar2/algebra_complexity_pos1.md:35-39`.
   No archive hit pairs `p_i`/escape density with `2/3`. **Verdict: not found; a standard
   quadratic-extremal consequence (Motzkin–Straus/ω=3) in a new coordinate-witness
   normalization.**

---

## (c) Critical-edge census, 980 maximum `n=2` 10-codes, 33-code

1. **980 codes / orbits.** Exact prior, **identical**:
   `research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:46-49,63,66`
   gives `I₂=[1,49,980,10388,63553,229908,486668,576856,346381,81095,980]`
   (sum `1,796,859`, 29-state row transfer), all 980 optimal 10-codes with 20
   translation orbits of 49, and `i_α=7,980,16,672,544` for `n=1,2,3`
   (=1, 20, 48,608 translation orbits). Three Aut orbits `392,392,196`:
   `research/07_mechanism_campaigns/c7_discovery_lab/TEN_SQUARE_QUOTIENT_ATTEMPT_2026-12-17.md:47-49`;
   `stat_mech/ROUND2_CROSS.md:55-57`;
   `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/extremal_additive/README.md:120-123`;
   `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/HISTORICAL_BASELINE_V2.md:360`
   (I08). The “200 containing the origin” count was not found separately, but follows
   arithmetically from `980/49=20` and free translation (`980·10/49=200`); not a new
   prior-art question.

2. **Row/column profile `(1,1,2,1,2,1,2)` and `q=(16,16)`.** The profile is prior and
   identical: `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_gluing_census/README.md:9`
   — “Each of the 980 maximum square bags has exactly one point in four of its rows and
   two in the three rows `s,s+2,s+4` for one phase `s`. Columns have the same phase
   rule.” The explicit numbers `q=(16,16)`, `Q=32`, `N₁=32,N₂=13` were **not found** in
   the archive (a repository-wide grep finds them only in the current session's Round-1/
   Round-2 records). **Verdict: profile identical prior; the `q=(16,16)` census is a new
   corollary/computation (it follows in two lines from the prior phase rule).**

3. **33-code, `1,016` orbits, `q=(73,70,81)`.** Exhaustive 33-set census is prior and
   identical: `search/upper/UPPER_RESEARCH_REPORT.md:86-113` — `0` 34-sets,
   `raw33=6,743`, exactly `1,016` `Aut(C7^⊠3)`-orbits, exact total `16,672,544` sets,
   stabilizer distribution `1:1,011;2:1;3:3;6:1`, all maximal and 1-swap closure; the
   explicit Explorer-1 witness canonicalizes to orbit 44. Also
   `PROBLEM_ANATOMY_PHYSICS.md:66` (`48,608` translation orbits) and
   `cycle3_gluing_census/README.md:13` (every orbit/axis tested, 3,048 cases). The
   vector `q=(73,70,81)`, `Q=224`, `P=(216+392t+448t²+33t³)/1089` was **not found** in
   the archive. **Verdict: 33-code existence/size/orbit census prior; the specific
   proximity polynomial and singleton-escape vector are new computations. The archived
   1,016-orbit data (`search/upper/c7_cube_33_orbits.txt`) is the natural prior data
   source to cross-check them.**

---

## (d) A-I1 and B4/`X_n` slicing

1. **A-I1 (every maximum code, every coordinate has a pair escaping only there).**
   A **stronger** prior statement exists:
   `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_pointed_flow/ENTROPY_AND_PRIVATE_PAIRS.md:29-35`.
   For a `k`-subset `S` of axes, let `G_S(C)` join two words when their complements
   outside `S` are confusable (including equality); then `α(G_S(C))≤α_{n-k}`. Caro–Wei
   gives average degree `≥α_k−1` and isolated proportion `≤1/α_k`; for `k=1` there are
   at least `M=|C|` unordered “private pairs” per axis, disjoint across axes, hence
   **every exact optimizer has at least `nM` such pairs**. Those private pairs are
   exactly the pairs with `E(x,y)={i}`, so this is `q_i(C)≥|C|=α_n` for every exact
   maximum code (e.g. `16≥10`, `73≥33`). **Verdict: A-I1 (`q_i≥1`) is a weaker special
   case/corollary of prior `q_i≥α_n`.** Consequently the Round-2 statement that “only
   `Q≥n` follows” is weaker than the archive's `Q≥nα_n`; the archived bound still
   decays as a fraction (line 45 notes capacity-approaching families with vanishing
   private-partner counts, so exact-optimizer status is essential). This is a
   quantitative calibration, not a veto.

2. **B4 / `X_n` slicing.** The exact slicing/gluing content is prior in several forms:
   `research/05_exact_theta_stages/stage26_theta_c7/dual/cycle3_box_gluing/README.md:5-17`
   proves the exact box-gluing identity
   `α(C7^{⊠m}⊠H)=max_Y Σ_x ν_m(J_x)=2^{-m}max_Y(Σ_s|Y_s|−Σ_x d_m(J_x))`
   for every finite `H`, with `Y_s` independent sets over prefix corners; `:65` gives the
   `m=1` zero-loss closed-walk reformulation on independent `a/2`-subsets, and `:67`
   cites Alipour–Gohari–Taziki and Hales for the independent-set-valued map/fiber
   formulation. The growing-state gluing operator `T_7` is
   `research/05_exact_theta_stages/stage28_direct_c7_attack/attack3_exact_mechanism/ATTACK3_EXACT_MECHANISM.md:316-332`:
   at `n=1` it has `|V(H_1⁺)|=29` states and the maximum closed 7-walk is `10=α(C7²)`.
   The same 29-state adjacent-slice transfer LP is
   `research/02_discovery_stages/stage8/ub1_spatial_fiber/REPORT.md:46-51`; the formal
   `SliceCompat` condition (disjoint union independent) is
   `ShannonC7/SlicePotentialBarrier.lean:44-82`.
   **Verdict: `X_1` on the 29 independent subsets and the exact one-coordinate slicing
   identity are prior — identical/special case. B4's weighted-homomorphism formulation
   for general `m` is a re-packaging of the same exact gluing identity. The tight-fibre
   lemma (`w_j=0 ⇒ C^{(j)}∪C^{(j+1)}` maximum) was not found verbatim; it is the
   immediate equality case of the archived C9/box-gluing inequality.**

---

## Bottom line

No Round-2 item requires a “kill” verdict. The prior art is:

- **Identical/prior:** the 5D umbrella and `a*=(1/θ)1`; `θ(C7^c)=7/θ`; uniform
  total-weight maximality (vertex-transitive averaging); 980/20/3-orbit and
  33-code/1,016-orbit censuses; row/column phase profile `(1,1,2,1,2,1,2)`; the B4
  slicing identity and `X_1` on 29 states; and a **stronger** A-I1-type result
  (`q_i≥α_n`).
- **Special case / different normalization:** `W7=TH(C7^c)` (not `TH(C7)`); `P_C` is a
  coarse two-class Delsarte inner distribution; `P_C` Fourier identity is
  MacWilliams/Parseval in new notation.
- **Not found (genuinely new computations as far as the archive shows):** the explicit
  nonuniform premium `v_U` and equality `v_U=δ`; the localization lemma as stated; the
  `q=(16,16)` and `q=(73,70,81)` vectors and the explicit proximity polynomials; the
  `P_C` real-rootedness/Hankel tests and separation density `p_i≤2/3`; the tight-fibre
  lemma as stated.
