# OPERATION C₇ CRASH — Phase 3 · seat `t6-bias` (task-58)

**Seat:** t6-bias · 2026-12-16 · anchor origin/main 9bdadb2 · wick CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase3/t6-bias/README.md`
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954 (θ³ = 36.5172832797).
**Read:** PHASE3_BRIEF, PHASE2_SYNTHESIS, phase1/bias-sdp, phase1/rigidity-bound, phase2/fresh-eyes2, phase2/{entropy-mechanism,proof-architect3}, phase2/bias-mechanism witnesses.
**Tags:** [Proved] = exact argument; [Numerical] = SDP/computation; [Idea]/[Conjecture]/[Refuted] otherwise. No corridor move.

## 0. One screen

1. **T6 [Numerical]: does NOT cut θ³.** At δ=.5459597877 (the low-bias 33-code) and phase 0, the d=3 bias-conditioned θ SDP over all 19 character orbits has max = θ³; five orbits are blind: (1,2,3),(1,3,3),(2,2,3),(2,3,3),(3,3,3). The observed orbit (1,1,3) gives 36.510487 (max over phase c) — 6.8e−3 below θ³ (vs 36.2405 at δ=.7077); gap to 33 is 3.51. T6 adds no bias cut.
2. **Support-conditional θ verified.** d=2: 10.441033 (both support classes; 21-vertex = C₂₁ with θ(C₂₁)=10.441032529); d=3: 36.080747 (196 vertices, 1274 edges, CLARABEL optimal). 980-optima census, 14 masks, 140 (ℓ,profile) pairs, profile-conditional θ, support-5/6 witnesses reproduced.
3. **Support-conditional level-2 Lasserre at n=2 = 10 = α₂ [Numerical].** C₂₁: CLARABEL 9.9999498 (optimal_inaccurate), SCS 9.999999998; 28-vertex: CLARABEL 9.99999291 (optimal_inaccurate; SCS running at writing). Both support classes exact at n=2 ⇒ the Phase-2 F2 conditional-Las₂ n=2 support test passes.
4. **Bias-conditional Las₂ at n=2: built, validated, solve unresolved.** 5437 variables (G_ℓ-orbit invariants, |G_ℓ|=14), blocks 148 real + 3×147 complex; δ=.711521164. CLARABEL allocated 36 GB (killed); SCS eps=1e−7 still running at writing. [OPEN]
5. **Verdict:** no bias/support mechanism survives as a route to Θ<θ. Bias: T6 kills the last bias test; the d=3 Bias-Dichotomy is already dead; the only surviving bias cut is orbit-conditioned. Support: conditional θ gaps .441 (d2) / 3.08 (d3); support condensation refuted (support 5 at d3, 6 at d5). Conditional-Las₂ exactness at n=2 is a positive finite-n fact, but its all-n amplifier (support condensation) is refuted. No corridor move.

## 1. T6 — d=3 bias-conditioned θ SDP at δ=.54596, all 19 orbits [Numerical]

Setup: `phase1/bias-sdp/d3_bias_sdp.py:solve_biased(3,ℓ,δ,phase)` (49-block kerℓ symmetry reduction, SCS eps=1e−8, same settings as the Phase-1 δ=.7077 all-orbit table). δ=.5459597876918174 is the bias of the bias-mechanism SA witness `min_0`; re-verified here (33 vertices, 0 conflicting pairs, bias .5459598, top ℓ=(3,6,6)~type (1,1,3), profile [4,8,11,6,4,0,0], support 5). Phase 0, all 19 canonical orbits (canon = sorted |ℓ_i|):

```
(0,0,1) 30.981841  (0,1,1) 31.732761  (0,0,2) 32.118018  (1,1,1) 32.317869
(0,1,2) 33.073304  (0,2,2) 33.412656  (1,1,2) 33.948435  (1,2,2) 34.404968
(0,0,3) 34.425941  (2,2,2) 35.316583  (0,1,3) 35.861695  (0,2,3) 36.314607
(0,3,3) 36.508064  (1,1,3) 36.510487  (1,2,3) 36.517283  (1,3,3) 36.517283
(2,2,3) 36.517283  (2,3,3) 36.517283  (3,3,3) 36.517283
```

max = 36.5172832797 = θ³; 5 blind orbits (value θ³ within 1e−8): (1,2,3),(1,3,3),(2,2,3),(2,3,3),(3,3,3). All 19 SCS statuses `optimal`. At δ=.7077 the phase-1 table had only (2,2,3),(2,3,3) blind, with (1,1,3)=36.2405.
Because BC_diag(ℓ,δ) is a max over phase c and phase 0 already attains θ³ on these orbits, the all-orbit max over phases is θ³ too ⇒ **T6 does not cut θ³**.

Phase scan of the observed orbit (ℓ=(1,1,3), δ=.54596) [Numerical]: c=0 → 36.510487 (max); .1402 → 36.509774; .2244 → 36.508835; .26215 → 36.508383; .35 → 36.507471; .4488=π/7 → 36.506981. So the orbit-conditioned bias bound is 36.510487 (c=0), only 6.8e−3 below θ³ (0.019%), and 3.51 above the 33-code.
Reference points: at δ=.7077 the all-orbit table (phase 1) has min 26.995 at (0,0,1); at .54596 min is 30.9818 at (0,0,1). Orbit minima are irrelevant to near-extremal codes: all reported 33-codes (chiral, low-bias, max-bias) have top-character type (1,1,3).

## 2. Support-conditional θ — independent verification [Numerical]

Census, 980 d=2 optima (`980_optima.txt`): top-character type is always the single D₇≀S₂ orbit of (1,3); exactly 2 top characters per code (±ℓ); level-support masks are cyclic intervals: 7 length-3 masks ×84 = 588 codes, 7 length-4 masks ×56 = 392 codes (14 masks); 35 profile vectors, 140 distinct (ℓ,profile) pairs. All reproduced from scratch.

Support-conditional θ (SDP on C₇²[ℓ⁻¹(A)]):
- |A|=3 (21 vertices, 21 edges) — graph is the 21-cycle C₂₁; θ = 10.441032600 (CLARABEL optimal). Matches θ(C₂₁)=21cos(π/21)/(1+cos(π/21))=10.441032529 to 7e−8.
- |A|=4 (28 vertices, 49 edges; degrees 14×4+14×3; connected) — θ = 10.441032807 (CLARABEL optimal).
- 4 classes mod Aut(C₇²): two of each size; both sizes give the same value to 2e−7.
- Profile-conditional θ (X_ii ≤ n_a/10 for all 140 (ℓ,profile) pairs): min 10.441032553, max 10.441032564 → all 10.441033; profile adds nothing beyond support.

d=3 (chiral 33-code, `c7_d3_chiral_best.json`): top ℓ=(1,1,3), |S|=23.35310467, bias .70766984, profile [0,7,12,11,3,0,0], mask {1,2,3,4}; induced graph 196 vertices, 1274 edges; θ = **36.0807471968** (CLARABEL optimal, 292.7 s).
Support-failure witnesses re-checked: low-bias d3 33-code profile [4,8,11,6,4,0,0], support 5, bias .5459598; max-bias d3 profile [2,12,14,5,0,0,0], support 4; d5 367-code profile [0,4,53,126,122,59,3], support 6, bias .6649. ⇒ support condensation fails (4→5→6).

## 3. Support-conditional level-2 Lasserre at n=2 [Numerical]

Hierarchy (same level-2 object as phase1/rigidity-bound): states I₂ = {∅}∪V∪{non-edge pairs}; variables y_S for independent S with |S|≤4; M₂(y)_{S,T}=y_{S∪T}; M₂≽0; y_∅=1; max Σ_i y_i. For a code C, y_S=1_{S⊆C} is feasible (M₂=vvᵀ) with value |C|. (Unrestricted n=2 value from Phase 1: 10.0127610.)
Support conditioning is added on the diagonal law: y_i=0 for i∉A. M₁≽0 then kills every monomial involving i∉A, so the SDP is exactly level-2 Lasserre on the induced graph C₇²[ℓ⁻¹(A)].

Symmetry reduction. (i) 21-vertex class (C₂₁): variables = D₂₁-orbits of independent sets (122); M₂ block-diagonalised by C₂₁ characters: one 11×11 real block + ten 10×10 complex Hermitian blocks. (ii) 28-vertex class: variables = Aut(graph)-orbits (|Aut|=14; 783 variables); blocks by H=kerℓ≅C₇: one 52×52 real + six 51×51 complex Hermitian. Blocks validated: Hermiticity ≤1e−14; full 358×358 moment-matrix spectrum equals the union of block spectra to 1.2e−13 (empty state normalised); the G-averaged moment of a 10-code is feasible in both classes (objective 10, min block eig ≥ −3.3e−15).

| class | vars | CLARABEL | SCS |
|---|---|---|---|
| C₂₁ (|A|=3) | 122 | 9.99994977 (optimal_inaccurate) | 9.9999999982 (optimal) |
| 28-vertex (|A|=4) | 783 | 9.999992908 (optimal_inaccurate) | running at writing |

A 10-code exists in each graph (found in the 980-optima list and verified inside V) ⇒ α=10 by the SDP upper bound. **Value = 10 = α₂ in both support classes.** Since unrestricted Las₂ = 10.0127610, the support constraint is exactly what closes the residual .0128 gap at n=2.
Caveat: CLARABEL returned optimal_inaccurate at ~1e−5 slack (values slightly below 10, i.e. within solver tolerance); the SCS run (eps 1e−9) on C₂₁ gives 9.9999999982. The 28-vertex SCS confirmation was still running at writing and is not used in the claims above.

## 4. Bias-conditional level-2 Lasserre at n=2 — built, validated, unresolved [OPEN]

Add the linear diagonal-bias constraint Re(e^{−ic}⟨φℓ, diag X⟩)≥δ to Las₂ (δ=.711521164 = min top bias of the 980 optima; phase c=0). In moment language: Σ_x cos(2πℓ·x/7) y_x ≥ δ Σ_x y_x (linear in y).
The constraint's stabiliser in Aut(C₇²) is G_ℓ={x→x+t, x→−x+t : ℓ·t=0} (|G_ℓ|=14). Restrict y to G_ℓ-orbits: 5437 variables (1+4+80+750+4602). H-Fourier blocks: 148 real + three 147 complex Hermitian (148+6·147=1030). Construction validated: Hermitian; G_ℓ-averaged phase-0 10-code moment feasible with objective 10 and bias 7.7409 ≥ 7.1152 (δ·10).
Solve status: CLARABEL allocated ~36 GB (4 blocks → 2d×2d real images, cone dim ≈1.35e5) and was killed; SCS (eps 1e−7, max_iters 1e5) launched 22:52 and still running at writing. **No number:** whether bias-conditional Las₂ at n=2 is 10 (or >10) is [OPEN]. A cheap primal remark suggests it need not be trivially 10: the convex segment from a phase-0 10-code (bias .774) to the symmetric unrestricted optimum (bias 0) stays at bias ≥.7115 only for t≤.08, reaching value ≤10.0010 — a lower-bound heuristic, not an optimum.

## 5. Assessment: does any bias/support mechanism survive?

- **Bias, all-orbit:** dead at d3. δ=.7077: two blind orbits; δ=.54596: five blind orbits, max=θ³. So no bias threshold δ≤.54596 can give an all-orbit bias-conditioned θ bound below θ³. And the Bias-Dichotomy fails (33-codes at bias .54596 exist).
- **Bias, orbit-conditioned:** the only surviving finite cuts are the observed-orbit bounds: 36.2405 at δ=.7077; 36.5105 at δ=.54596 (both <θ³, both ≫33). No all-n bound; no separation.
- **Support-conditional θ:** gaps .441 (d2: 10.441 vs 10) and 3.08 (d3: 36.081 vs 33); support condensation refuted (5 at d3, 6 at d5) ⇒ no all-n support dichotomy.
- **Conditional Las₂:** the n=2 support test passes exactly (10=α₂ on both support classes). But the mechanism needs an all-n conditioning dichotomy (support condensation), which is refuted; the bias-conditional n=2 value is unresolved. So F2 is positive at n=2 for support but has no all-n amplifier.
- Bottom line: **no bias/support mechanism survives as a route to Θ<θ**; the remaining value of this lane is the finite conditional-Las₂ exactness fact. No corridor move.

## 6. Files / repro (wick, /tmp/t6; nothing else written; no commits)

- T6: `t6_d3_bc_054596.py` → `t6_d3_bc_054596.json/.log`; `t6_phase_scan.py` → `t6_phase_scan_113_054596.json`.
- support θ: `verify_support_d2.py` → `verify_support_d2.json`; `verify_support_d3.py` → `verify_support_d3.json`; witness check `verify_profiles.py`.
- support Las₂: `las2_cyl21_solve.py`, `las2_cyl21_tight.py`, `las2_cyl21_scs.json`, `las2_cyl28_solve2.py` → `las2_cyl28.json`, `las2_cyl28_scs.py` (running); block validation `debug_blocks28e.py`.
- bias Las₂: `las2_bias_build3.py` (construction + validation), `las2_bias_solve.py` (CLARABEL, killed), `las2_bias_scs.py` → `las2_bias_scs.log` (running).
- All runs: CUDA_VISIBLE_DEVICES="" (CPU only), repo .venv python -B; no commits. Reproduce: run the above scripts from /tmp/t6.

## 7. Cross-pollination

- Confirms fresh-eyes2 §3.1 numbers exactly (10.441033 / 36.080747; 980 census; 140 profile SDPs) with independent code; adds the exact identification 21-vertex class = C₂₁ and the spectrum/optimality validation.
- Agrees with Phase 2: d3 kills the uniform bias separator (PA3); θ-face bias (.7435–.7534) > 33-code .546; support 5 at d3.
- Adds: T6 closes the last bias-SDP test (negative); support-conditional Las₂ at n=2 is exact (positive finite-n, answers F2's n=2 support question).
- Relation to M1 (lead bet): untouched — this lane gives no all-n amplifier.
