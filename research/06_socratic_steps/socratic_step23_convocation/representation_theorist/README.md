# Step 23 Convocation — seat `representation_theorist` (task-29)

**Seat:** representation_theorist · 2026-12-16 · anchor origin/main `58723bb` · dir `research/06_socratic_steps/socratic_step23_convocation/representation_theorist/`
**Read:** STEP23_BRIEF; ROUND5/6/7 syntheses; BLACKBOARD; HYPOTHESIS/KILL/ASSUMPTION ledgers; WORKING_STATE tail; STEP21_SYNTHESIS; spectral_synth/README; rep_tracial_quantum/README + ROUND7_TRAcial; Li 2612.15316; char7_probe ROUND5_NOTE; `../conjecturer/README.md`, `../combinatorics_architect/README.md`, `../algebraic_geometer/README.md` (cross-pollination).
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted].
**Numbers used:** θ=ϑ(C₇)=3.3176672073940954; θ²=11.006915699; θ³=36.517283269; θ⁴=121.152193205; Θ_lo=3.2588407547461085.

## 0. One screen

- Representation theory has been used in this record almost entirely for **symmetry reduction** (D₇≀Sₙ, Bₙ=Z₂≀Sₙ, Gelfand pair, Terwilliger, Schur–Weyl) and for the **2-point Delsarte/Hoffman linear bound**. Every such conic/2-point object stops at θ (Delsarte = level 1; θ-ceiling d=2,3 numerically; CT-A "one cone, three ceilings").
- **What this seat adds (new this sitting):**
  1. **R1 [Numerical] Tracial_NC(C₇⁴) lower bound raised to 121.14885761 (a₄=3.317644371).** x0-homotopy continuation from the Round-7 feasible point 121.130202 (equality-nullspace predictor + L-BFGS φ-corrector) produced a new VALID feasible point: N·x₀=121.14885761, eq 0, min ρ₂=5.49e−6, block mineig 7.9e−17 (verify_final.py). This is **99.9972% of θ⁴=121.152193205** (deficit 2.75e−5 relative; θ−a₄=2.28e−5) ⇒ **TN4 < θ⁴ still, by at most 0.00334**; the tracial route is alive but only by that hair. Earlier probes: the old xf⁰=121.130202 → xp=121.234914 segment is feasible only t≥0.999141 (no convex combination reaches θ⁴; needed t<0.7905); a boundary LP at xf⁰ finds a tangent ray Δx₀=+6.29e−4 but every step is second-order infeasible; no ε-strict direction. The SCS heuristic optimum is 121.234920 (3.318233⁴, 0.0683% above θ⁴; dual heuristic 121.234297) — the remaining gap from our feasible point is real, so **TN4 vs θ⁴ is still OPEN**.
  2. **R2 [Idea] Stable partition-algebra / type-limit SDP.** The n-uniform level-3 object the Step-20 reduction asks for can be posed in the **type algebra** Tₙ=C[Orb_{Bₙ}((Z₇ⁿ)³)] (a wreath/partition-algebra-type centraliser: pair-type counts 25, 325, 2925, 20475 for n=1..4; triple types 172, 14878 for n=1,2), whose n→∞ limit is a fixed **type-limit SDP** on the simplex of local 3-point types. First test: the type-collapsed level-3 SDP at n=2 — must calibrate to θ² at k=2, then add the 3-point PSD "flag" block.
  3. **R3 [Idea] Modular representation theory in defining characteristic p=7**: F₇[D₇] and F₇[Z₇²] are local/non-semisimple; the char-7 door (M2) lives in the Hecke algebra of the wreath product and in the local algebra F₇[Z₇²]. First test: Loewy/Jordan structure of the 2×2 box operator; F₇-ranks against the M2 constant.
  4. **R5 [Idea × combinatorics_architect] Character-conditional (symmetry-broken) relaxation**: the type LP averages over the normal abelian subgroup Z₇ⁿ and so is blind to its dual group (linear characters ℓ); the exact optima have a Bragg spike |Ŝ(ℓ)|/|S| up to .674 (c_arch). Representation-theoretically this is the trivial-character sector only. First test: a slice-conditional type LP with fixed ℓ.
  5. **R4 [Proved/ledger] Negative:** the *linear* representation-theoretic route is θ-tight; a rep-theory win must be non-conic (new spectral point) or non-linear (n-uniform SDP). The named rep-theory escape is R2.

## 1. Field map — what representation theory has already supplied (do not redo)

- **Wreath symmetry + Gelfand pair.** Aut(C₇ⁿ)=D₇≀Sₙ; the stabiliser of 0 is Bₙ=Z₂≀Sₙ. The Delsarte LP is the zonal-spherical (multivariate-Krawtchouk) LP of the wreath scheme; optimum θ^d. (D₇≀Sₙ,Sₙ) is **not** a strong Gelfand pair: 196-coset non-commutative Hecke algebra at n=2 — but cycle16's 2-point matrix-valued collapse theorem says any feasible 2-point SDP matrix Haar-averages to the scalar problem ⇒ no gain from the non-commutativity.
- **Type-LP Q-ψ** (D₇≀S_d-symmetrised Delsarte + strength): strength-blind d=1..12 (all values θ^d, 54 cells, dual-verified); boundary T_max(d)=0,1,1,2,3,3,4,4,5,6,6,7; exact Farkas infeasibility at d=11,12; C5 gate passes. ⇒ level-1 type LP cannot beat θ.
- **Terwilliger algebra** (subconstituent): level-2 capped (A41-4: L∞⁺≥3.2721); 3-point Terwilliger sealed; level-3 sparse ladder at C₇³ 34.19→34.11 (> level-2 ≈34.0); G₂₇ control at level 3 impossible by brute force (37.77M states).
- **Schur–Weyl / invariant theory / slice rank / tensor functionals / GCT**: sealed at ≥H_f=3.5 (gen1 Thm 9, Stage 27).
- **Bₙ-Wedderburn for Tracial_NC(C₇⁴)**: 20 irreps; 75 anchored blocks (max m=58) + 75 bordered blocks (max m=60); svec 103,297 vs raw 5.58M (54×). This is the one place where "beyond D₇≀Sₙ" (tracial/noncommutative moments) has actually moved: n=1..4 values 3.000000, 10.30136962, 35.24365523, ≥121.148858.
- **Representation-graph / moving-subspace** (scalar profile; E=std frame-profile): scalar m=1 optimum 39.817 > θ²=11.0069; θ-ceiling d=2,3 certified numerically for these families. No gain.
- **Genuinely unused (zero archive hits):** Brauer algebra, Temperley–Lieb, Specht modules, partition algebra *as a tool* (name collisions only), symmetric-function/plethysm computations, orbit harmonics, modular representation theory in the defining characteristic, Bratteli diagrams. These are the openings below.

## 2. Cards

### R1 — Tracial_NC(C₇⁴): new feasible point 121.148858 and the boundary geometry [Numerical]

**Data.** xf⁰ = r7_penalty_x (Round-7 valid point, 121.130202). **xf = r4_homotopy_x = NEW valid point: N·x₀=121.14885761, a₄=3.317644371, eq max 0, min ρ₂=5.49e−6, block mineig 7.9e−17** (verify_final.py). xp = equality-projected r5_scs_tight_x (eq 0; N·x₀=121.234914; block mineig −7.05e−5 at block (19,'L',λ=1,m=36)). θ⁴=121.152193205.
**How xf was found (r4_homotopy.py / r4b_homotopy_continue.py).** x0-homotopy: predictor step moves x₀ up along the equality-nullspace direction (w ∝ Z^T e₀, Z=null(E)); corrector runs L-BFGS-B on φ(x)=Σ_blocks Σ_{λ<0} λ² inside the affine slice E x=0, x₀=fixed. Δ starts 2e−4 (in N·x₀ units), ×1.6 on accept, ×0.5 on fail. 34 accepted steps from 121.130202 → 121.14885761; at kill (lead wrap-up) it was still accepting ~1e−5 steps and had not converged (this is an **unfinished probe**: the true max may be higher).
**(a) Segment hull fails (old xf⁰; not re-run with xf).** f(t)=min eig of ((1−t)xp+t·xf⁰) is −7.05e−5 at t=0, linear to −2.52e−6 at 0.95; feasibility begins only at **t*=0.999141**, obj **121.1303**. Beating θ⁴ needs t<0.7905. (The 108-code moment hull was already known to fail for all t<1.)
**(b) Boundary SLP at xf⁰.** At xf⁰ all 38 reduced blocks are PSD; the active nullspace has 3 directions (eigs 1.55e−10, −3.3e−18, −2.6e−18). LP over the linearised tangent cone, box trust region ||w||∞≤0.000889 (E w=0): a ray exists with Δx₀=+6.29e−4 (xf⁰ is NOT a local optimum); but every step is second-order infeasible: φ(t)=Σλ₋² = 1.9e−5 (t=0.01, val 121.1453), 1.75e−7 (t=1e−3, val 121.1317), 6.6e−12 (t=1e−5, val 121.1302). Adding strict slack ε to the active constraints is LP-infeasible for ε≥1e−6. ⇒ the boundary is strictly curved; the LP ray is a second-order obstruction. (This is why the homotopy, not a straight ray, was needed.)
**(c) Unfinished probes (marked).** warm-started SCS from xf⁰ (r3_scs_warm.py) ran ~14 min and was killed at wrap-up with **no result** (log only: blocks 20.4). The homotopy continuation did not converge. The SCS heuristic optimum 121.234920 (=3.318233⁴; dual heuristic 121.234297) remains uncertified.
**Reading.** Tracial_NC(C₇⁴) ∈ [121.148858, ?]. New vs Round 7: the feasible point rose by 0.018656 and now sits **2.75e−5 relative below θ⁴** (θ−a₄=2.28e−5). If the true optimum is θ⁴ or above, only a ~0.0033 gap remains; if it is our 121.148858, then L_NC could still be <θ — so the tracial route is **alive but by a hair**; TN4 vs θ⁴ is OPEN. The uncertified SCS heuristic (121.2349 > θ⁴) is now the only evidence for TN4>θ⁴.
**Hidden assumptions broken.** (i) "n≤3 rising ⇒ limit below θ" (ROUND7); (ii) "a convex-combination or tangent repair of the SCS point reaches θ⁴" (killed); (iii) "the n=4 feasible point is stuck at 121.130" (killed).
**Calibration.** n=1,2,3: 3.000000, 10.30136962, 35.24365523; gates 108≤TN4≤θ⁴ are conditional (θ⁴ ceiling NOT a theorem); C5: TN(C5²)=5.
**Kill/first test.** a certified feasible x with N·x₀>121.152193 (retires the tracial route) or a valid dual <121.152193 (keeps it).

### R2 — Stable partition-algebra limit: the "type-limit SDP" as an n-uniform Face-II object [Idea]

**Claim.** Write the level-3 moment relaxation in the **type algebra** Tₙ=C[Orb_{Bₙ}((Z₇ⁿ)³)] instead of on the 7ⁿ vertices. A type is a multiset of local coordinate patterns: per coordinate there are 25 B-orbit classes in Z₇² (49 modulo (a,b)~(−a,−b)) and 172 in Z₇³, so pair types are compositions of n into 25 parts and triple types compositions into 172 parts (verified by brute force: pair types n=1..4: 25, 325, 2925, 20475; triple types n=1,2: 172, 14878). The n→∞ **type-limit SDP**: maximise the diagonal 3-point mass subject to PSD of the flag-moment matrix indexed by pair types plus marginal-consistency. Its description is n-uniform (fixed number of "type coordinates"; the limit is an infinite-dimensional SDP on the simplex) and its value would bound limsup α(C₇ⁿ)^{1/n}.
**Why it is new.** It is neither the Delsarte/type-LP (that is k=2, linear, =Q-ψ, θ-tight) nor a fixed-level Lasserre *on the 7ⁿ vertex set* (the record has no n-uniform ansatz for level ≥2: Face II). It is the "n-uniform level-≥2 SDP" of the Step-20 reduction phrased via the centraliser/type algebra (a partition-algebra-type object: structure constants = wreath intersection numbers, polynomial in n).
**Hidden assumptions broken.** A4 ("fixed-level Lasserre dead ⇒ all growing-level Lasserre dead") and the Σ-7 escape ("only an n-uniform formula escapes").
**Nearest prior.** Q-ψ (k=2, LP); Terwilliger level 2/3 (anchored, finite n, capped); tracial NC (anchored n-uniform family, driven to n=4 via Bₙ); honeycomb representation-graph Thm 6.4 = frame-profile family (θ-ceiling d≤3); c_arch CA-3 (4-point energy as Face-II).
**First test (cheap).** n=2: build the type-collapsed primal LP (pair types only) → must reproduce θ²=11.0069 (calibration); then add the 3-point PSD flag-moment block. A drop below θ² is a new relaxation (then n=3); no drop ⇒ kill this formulation.
**Calibration.** C5 n=2 must give 5; at k=2 the type-collapsed LP must equal the Delsarte LP (θ²).
**Kill.** k=3 type-SDP value = θ² at n=2 and no drop at n=3.

### R3 — Modular representation theory in defining characteristic p=7: a natural home for the char-7 door [Idea]

**Claim.** The char-7 door (M2: H_f^{F₇}(C₇²)≤35966/2937, or O_idem(C₇²)≤10276/979) is a statement about **rank over F₇** and therefore about a representation of the group algebra F₇[Z₇²] at the defining characteristic 7 of D₇: F₇[D₇] and F₇[Z₇²] are local, non-semisimple (F₇[Z₇]≅F₇[t]/(t−1)⁷, a single 7×7 Jordan block). The 2×2-box operator (T_{a,i,j}=P_{a,i,j}+P_{a,i−1,j}+P_{a,i,j−1}+P_{a,i−1,j−1}) is an element of that local algebra; "matrix-Fourier lives in the box identity" (char7_probe ROUND5_NOTE §5) is literally the representation theory of F₇[Z₇²].
**Why now.** All char-0 field/division-ring Haemers values of C₇ are 3.5; the only char-7 effect in the record is on non-optimal circulants (their F₇-rank rises; char7_d1: negative at n=3 for the optimum). The record has no modular-representation-theoretic computation.
**Nearest prior.** char-7 D1 at n=3 negative; char-free floor 28/3; M2 (ROUND5_NOTE); 7-integrality of the irrecoverable Step-1 certificate.
**First test (cheap).** Compute the Loewy series (socle/radical filtration) of the F₇[Z₇²]-module generated by the box operator, its Jordan block sizes, and the F₇-rank of the "box sums" T_{a,i,j} in the natural 49-dim (and 343-dim) permutation module; compare the defect (7-adic valuation of the rank drop) with the required M2 slack 1/2937 = 0.034%.
**Calibration.** At p=11 (11∤7) the algebra is semisimple → no defect; any defect must be 7-specific.
**Kill.** no 7-torsion in the box module ⇒ no char-7 rank defect via this algebra.
**Honest status.** [Idea] only: no computation run here; the record's own char-7 signal is weak.

### R5 — Character-conditional (symmetry-broken) relaxation: the blind spot of the type algebra [Idea × combinatorics_architect]

**Observation (c_arch).** Exact optima carry a Bragg spike: max_ℓ |Ŝ(ℓ)|/|S| up to .674 (d=5; weight-4 character (0,1,3,6,1)), 0.29–0.40 of S on one affine hyperplane (random null 0.16–0.22). The D₇≀Sₙ type LP averages over the normal abelian subgroup Z₇ⁿ (and over Bₙ) and therefore sees only the trivial-character sector.
**Representation-theoretic reading.** G=Z₇ⁿ⋊Bₙ; Tₙ is the G-invariant (trivial-isotypic) part. The dual group (Z₇ⁿ)^ = linear characters ℓ is exactly the omitted sector. A **character-conditional** relaxation fixes ℓ and uses the 7 affine slices {ℓ=c}: variables = slice counts n_c and the *conditional* type distributions; the bound is Σ_c α(slice) ≤ 7·(conditional value). c_arch CA-2 shows the plain shortening bound is useless (7·α(G_ℓ)≥924 ≫ 402 at d=5); so the conditional LP must also encode the measured slice densities (spike).
**Hidden assumption broken.** A12-type "averaging over the full automorphism group is lossless" (it holds for convex relaxations, but a tight bound may need a symmetry-broken ansatz).
**Nearest prior.** c_arch CA-1/CA-2/CA-3 (Bragg/AMR, hyperplane shortening, 4-point energy); no representation-theoretic character-conditional SDP exists in the record.
**First test.** d=4 or 5: for the top ℓ, build the LP over the 7 slice pair-type distributions (conditional on ℓ) with the measured n_c; does it cut the θ^d value? (obstacle: the slice graph G_ℓ is not a C₇-power; need its own type algebra).
**Kill.** if the conditional type LP still returns θ^d, or if the top ℓ varies with the witness (it does: weight-4 at d=5, weight-2 block at d=7) so no canonical ℓ exists.

### R4 — Why the linear representation-theoretic route stops at θ [Proved/ledger]

- **Linear = 2-point = conic.** Any bound depending only on the pair-type distribution (any PSD/conic bound in the Bose–Mesner algebra, any quadratic form in the Fourier symbols) is a Delsarte-type LP/SDP; Q-ψ strength-blindness (d≤12), the θ-ceiling (d=2,3) and CT-A show these stop at θ. So a representation-theoretic mechanism must use **higher-order consistency** (flag/type SDP) or a **non-conic** object (a new spectral point).
- **The non-commutative Hecke algebra did not help.** (D₇≀Sₙ,Sₙ) is non-strong, but the 2-point matrix-valued collapse kills the gain at level 2 (cycle16).
- **Terwilliger is level-2 with an anchor and is capped.** So the only rep-theory-flavoured Face-II exists via a non-anchored, n-uniform type limit (R2); the Face-I object with a rep-theory description is the entanglement-assisted O(C₇) (Li 2026), not a representation-theoretic point proper.

## 3. Cross-pollination (memos read: conjecturer, combinatorics_architect, algebraic_geometer)

- **conjecturer.** Their bet "TN4>θ⁴ by a valid point (.65)" is now in tension with the new lower bound: TN4≥121.148858 (99.9972% of θ⁴) leaves only a 0.00334 window below θ⁴; the only evidence above θ⁴ is the uncertified SCS heuristic 121.234920. Their S2 ("fixed-level SDP families θ-tight; first proof is not a fixed-level SDP limit") is supported by R1 (Tracial_NC at n=4 lands within 2.8e−5 of θ⁴). **Attack:** their W10 (arithmetic/integrality essential) has no representation-theoretic witness yet — R3 is its modular (F₇) home. R2 is a type-limit, not a fixed-level family: stress-test S2's wording.
- **combinatorics_architect.** Their AMR/Bragg data (max_ℓ |Ŝ(ℓ)|/|S|=.674; they say the type class averages ℓ away) is exactly the trivial-character blind spot of the wreath type algebra ⇒ R5. Their CA-3 (4-point additive energy) is the same n-uniform level-≥2 moment hierarchy as R2 in additive form: "type-LP does not determine E" is the statement that the k=2 type algebra misses R2's 3-point flag block.
- **algebraic_geometer.** AG-2's flat-extension defect is the real-algebraic face of the same truncated moment object as R1: the n=4 tracial optimum's moment matrix should be checked for rank-flatness (rank M vs rank M₁) — not attempted here. AG-1's θ-rank dichotomy is independent of R1: if L_T=θ ∀T (their F8), a θ-rank bound ⇒ Θ=θ — consistent with TN4→θ⁴.
- **Would pair with:** `number_theorist` (R3 is modular rep theory at 7), `proof_architect` (exact proof obligations for R2), `optimization_architect` (θ-ceiling d=4 / ILas₂ work).

## 4. Files (all in this dir, no repo inputs modified, no commits, CPU only)

- `r1_tn4_segment.py/.log` — segment hull xp→xf⁰, t*=0.999141 (calls rep_tracial_quantum/r3_sdp_min.py read-only).
- `r2_slp_tn4.py/.log`, `r2b_interior_lp.py` — boundary SLP at xf⁰: LP ray Δx₀=6.29e−4, second-order infeasible; ε-strict LP infeasible for ε≥1e−6.
- `r4_homotopy.py/.log`, `r4b_homotopy_continue.py/.log` — x0-homotopy continuation to **121.14885761** (new feasible point; r4b started with corrector maxiter 500; still accepting steps at kill).
- `r4_homotopy_x.npy` — the new feasible solution vector (= r4b last accepted); `verify_final.py` output: val 121.14885761, root 3.317644371, eq 0, minrho2 5.49e−6, block mineig 7.9e−17.
- `r3_scs_warm.py/.log` — warm-started SCS from xf⁰: ran ~14 min, killed at wrap-up, **no result**.
- Background jobs: all killed (no seat processes left). All were CPU-only on wick.
