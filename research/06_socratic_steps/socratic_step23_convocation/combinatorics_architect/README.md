# Step 23 Convocation — seat `combinatorics_architect` (task-32)
## Extremal / additive combinatorics after the no-gos: Bragg condensation, affine marginals, and the remaining doors

**Date:** 2026-12-16 · **Anchor:** origin/main `58723bb` · **Seat dir:** `research/06_socratic_steps/socratic_step23_convocation/combinatorics_architect/`
**Read:** STEP23_BRIEF; ROUND5/6 syntheses; ROUND7_TRAcial; BLACKBOARD; HYPOTHESIS/KILL/ASSUMPTION ledgers; WORKING_STATE tail; STEP21_SYNTHESIS + construct_synth/README + STATE_SYNTHESIS §3–4; Step-22 `wave1/extremal_additive/README.md`; Step-20 `seat_psiN.md` (MR); PROBLEM_ANATOMY_PHYSICS.
**Tags:** [Proved] / [Numerical] / [Idea] / [Conjecture] / [Refuted]. No commits; CPU only; all writes in this seat dir.

## 0. One-screen verdict

- **No new Θ(C₇) bound, no spectral point, no construction.** Every classical extremal-combinatorics hammer I audited is either already sealed, weaker than the ϑ-bound, or is a restatement of the two recognised open doors (a new spectral point; an n-uniform level-≥2 SDP). The gap is not a missing linear inequality — it is the non-convex integrality/realisability condition (MR, ASSUMPTION A9).
- **New structure data on the exact optima (this seat).** Exact optima are NOT quasirandom in the *linear-character* sense: they carry a **Bragg peak** — some affine hyperplane {ℓ(x)=c} holds 0.29–0.40 of S (random-null 0.16–0.22), i.e. a character ℓ with |Ŝ(ℓ)| up to **0.674 |S|** (d=5; weight-4 character, not the ±3 face). Nested hyperplane flags exist. All 980 d=2 optima have exactly 4 points on a best affine line; the **number of maximising lines is 1 for the 588 sumset-29 (additively decomposable) class and 2 for the 392 sumset-31 class** — a new invariant reproducing that class split.
- **New negative:** the clean '≥ |S|/3' form of hyperplane concentration is **[Refuted]** by the audited d=6 1109-witness (327/1109=0.295); d=7 is 0.391 but along a *weight-2* character (a block/gluing artefact). What survives is only 'far above the random null'.
- **Three cards, all [Idea], one with first data:** **CA-1** affine-marginal realism (AMR) / Bragg condensation; **CA-2** hyperplane shortening (first data: negative); **CA-3** 4-point additive-energy / quadratic-concentration flag inequality. No all-d proof is in hand; each has a concrete falsifier.
- **Cross-pollination:** `../../conjecturer/README.md` read — see §5 (their O1/O4 and my AMR; their W10 arithmetic bet vs. my mixed-support Bragg data).

## 1. Combinatorial hammer audit: dead, weaker-than-θ, or Face II in disguise

| hammer | what it yields on C₇^n / verdict | pointer |
| :--- | :--- | :--- |
| **Delsarte LP / Lovász ϑ** | sharp at ϑ^d for all d (also the type-LP limit); the LP is *the* baseline. Q-ψ strength-blind to d≤12. | STEP21_SYNTHESIS §1.1 |
| **Hoffman / inertia / ratio bound** | [Numerical] at d=2: Hoffman = 14.63 > ϑ²=11.007; Cvetković inertia = 17 (17 positive, 32 negative, 0 zero eigenvalues) > 11.007. Both weaker than ϑ, no lever. | `struct` note here; PROBLEM_ANATOMY §2.1 warns the same |
| **Polynomial method** (CLP, slice rank, Hasse multiplicity) | sealed: non-adaptive+adaptive CLP deg ≥4n; all-multiplicity CLP; Hasse deg ≥(p−3)md; slice/partition rank ≥3.5^n. | G37, S43, G33(a), Thm 34-T2.2 |
| **Hypergraph containers / Shearer / entropy** | single-marginal/clique-cover Shearer → ≥3.5; 1-copy BMS container D=3^n−1; Kahn–Lovász clique entropy; exact Shannon-channel identity — all ≥ϑ. | cycle15_sift G4 OPEN; stage34 HOC; stage15 |
| **Additive combinatorics** (sumset, sum–product, PFR/BSG, Bohr inverse) | NL-1 branch: |S+S| = .48–.63·7^d (z=−596 at d=5) while |S·S| random; finite-field sum–product vacuous (needs ε>2/3); 588 decomposables do not lift; Bohr/skew inverse theorems sealed. | H22-016/K22-14, K22-28, seal family 4 |
| **Quasirandomness / uncertainty** | phase-blind Fourier + universal Bohr inverse + support floor 5^n (Thm 17.2) + sign-uncertainty radius 1 — all sealed. | seal family 4; H22-007 |
| **Ramsey/Turán/supersaturation** | the G0 ghost (flat positive-conflict random set) passes every 'few conflicts' test ⇒ supersaturation cannot separate. | G0; stage38 D7-1/2 |
| **Extremal constructions** | product / gluing / keyed-coset OA / recursive-heterogeneous / peeling / block: keyed d4 max **105<108**, d5 **343<367**; best lower record 3.25884075 = d=700 C23; all are '5D-core gluing' families (A18). Stalled, not a theorem. | construct_synth M1/M2/M5; A18 |
| **Flag algebras** | = n-uniform k-point moment inequality. 3-point relaxation is ϑ-tight (S37; Las₁.₅→ϑ), so a flag-algebra SDP is **Face II**, not a new mechanism. No finite-level gain seen. | STATE_SYNTHESIS §4.1–4.3 |
| **4-point additive energy / quadratic concentration** | NOT sealed; it is non-type and non-LP. But it is exactly an n-uniform 4-point (Face II) object. | CA-3 below |
| **Shifting / compression** | no order-preserving compression on Z₇ is on record; I did not find one that provably preserves independence. Unbuilt. | archive search: 0 usable hits |

Conclusion: the only live combinatorial direction *is* the recognised Face II (4-point moments), now with a new quantitative face (affine marginals, not coordinate blocks).

## 2. New structure data: Bragg / hyperplane condensation of the exact optima

Witnesses: d=2 = all 980 optima; d=3..5 = `seed_d{3,4,5}`; d=6 = `stage22/cycle1/witness_wa_d6_func_1109.txt`; d=7 = `stage22/cycle2/witness_wa_c2_d7_from3686.txt`. `max_hyp` = max over all projective ℓ≠0 of max_c |S∩{ℓ=c}| (all hyperplanes for d≤7: 57, 400, 2801, 19608, 137257 functionals). Null = uniform random k-subset of Z_7^d, 4–8 draws, all functionals. Reproduce: `struct_stats.py`, `nested_flags.py`, `control_hyper*.py`, `hyper_d67.py`.

| d | |S| | max_hyp | frac | random-null max_hyp | ratio | best ℓ |
|---:|---:|---:|---:|---:|---:|:---|
| 2 | 10 | 4 | .400 | 3.99 (3000 draws) | 1.00 | (1,4) |
| 3 | 33 | 12 | .364 | 10.25 | 1.17 | (1,3,6) |
| 4 | 108 | 40 | .370 | 29.25 | 1.37 | (0,1,6,3) |
| 5 | 367 | 132 | .360 | 81.6 | 1.62 | (1,3,6,6,0) |
| 6 | 1109 | 327 | .295 | 214.5 | 1.52 | (1,6,1,6,0,6) |
| 7 | 3686 | 1440 | .391 | 635.5 | 2.27 | **(0,0,0,0,0,1,2)** |

- [Numerical] **d=2 is no signal**: 2216/3000 random 10-subsets also have max line 4 (distribution 3:416,4:2216,5:356,6:12). The signal starts d≥4. (Witness variation: another 108 witness gives 39, the record value.)
- [Numerical] **All 980 d=2 optima**: max_hyp = 4 for all; #maximising lines = **1** for the 588 sets with |S+S|=29 (additively decomposable) and **2** for the 392 with |S+S|=31. This matches the 588/392 class split (`05_optima_class_result.json`) without using additivity. Reproduce: `hyper980.py`.
- [Numerical] **Nested flags exist**: d=4: 108→40 (.37)→15 (.375)→4→1; d=5: 367→132 (.36)→53 (.40)→16→4→1 (greedy: take a best hyperplane, eliminate a pivot, repeat). The d=7 optimum is *block-like*: last-two-coordinate occupancy has only 21 distinct pairs, the biggest (4,2) having 367 points; its best ℓ is weight-2.
- [Numerical] **Quadratic concentration** Q(ℓ)=Σ_c n_c²/|S|² (≡ pair mass with difference in kerℓ): d=4 witness .286 vs random .164–.175; d=5 .280 vs .152–.153; average over ℓ is (|S|²−|S|)/7/|S|²+|S|/|S|² ≈ 1/7. Reproduce `quad_conc.py`.
- [Numerical] **Fourier (d=5, 367)**: top |Ŝ(ξ)|/|S| = **0.674** at (0,1,3,6,1), 0.666 at (1,3,6,6,0) — the same vector as the best hyperplane normal; 108 top is (0,6,1,4) at .685. Mass by Hamming weight: wt1 1.6e−4, wt2 2.3e−3, wt3 .051, wt4 **.513**, wt5 .412 (matches recorded low-weight collapse). The Bragg peak is a mixed-support, high-weight character — NOT the ±3 Lovász face. Reproduce `fourier367b.py`, `bragg_occ.py`.

So an exact optimum is 'OA-like' in low-order coordinate marginals yet has one large **global character** spike. It is not quasirandom in the linear-character sense.
- [Numerical] **Coordinate marginals are flat, the spike is non-coordinate**: d=5 coordinate-0 slices are [50,52,52,52,53,54,54] ⇒ Q(coordinate)=.1429=1/7. The LP-tight pure-±3 product law a₁^{⊗d} (a₁=(1,0,.802,.357,.357,.802,0)/θ) has the mirror property: a *coordinate* spike Q=e₁=1/θ=.3014. So the exact optima are flat in every coordinate direction and spiked in a non-coordinate linear direction — an 'OA-like but character-biased' object.

## 3. Mechanism cards

### CA-1 — Affine-marginal realism (AMR) / Bragg condensation  [Idea]
- **Claim:** every independent S (in particular every optimum) satisfies a *non-coordinate* marginal condition: ∃ ℓ∈Z_7^n∖0, c: |S∩{ℓ=c}| ≥ c₀|S| (observed c₀=0.295 over d≤7; equivalently ∃ℓ: Q(ℓ) ≥ 0.28|S|²). MR (seat_psiN N6) uses only *coordinate-block* marginals; AMR adds affine blocks ℓ(x).
- **Hidden assumption broken:** A9 ('MR is the only non-convex necessary condition') — AMR is a new non-convex, n-global condition invisible to every type-averaged LP (the Delsarte type-LP averages over difference *types*; ℓ is not a D₇≀Sₙ symmetry direction).
- **Nearest prior:** MR (seat_psiN N6); 'Fourier/Bragg order' note (PROBLEM_ANATOMY §2.2, only low-weight mass); additive-energy data (H22-016) — no archive hit for hyperplane occupancy except the Step-22 `04b_hyperplane.py` probe (which reported ≈1/3 without the null or the class invariant).
- **Path to Θ:** (i) prove AMR as a lemma ('a large independent set has a big character'); (ii) sharpen it to a quantitative conflict with the θ-tight type law (the LP-optimal difference law cannot carry the spike) ⇒ Branch B; or (iii) use it to guide a construction (a 'character-tilted OA'). Not in hand.
- **First test (done):** d=2..7 witnesses + random nulls (§2); 980-class invariant. **Next test:** at d=2 or 3, add a non-type-averaged variable Q(ℓ) to an LP/SDP and ask if '∃ℓ: Q(ℓ)≥0.28|S|²' cuts the θ^d value; the obstacle is that '∃ℓ' breaks the D₇≀Sₙ symmetry, so one needs an orbit-unsymmetric formulation.
- **Kill criterion:** a size-α code with max_hyp < 0.25|S| or max_ℓ Q(ℓ)<0.20|S|² at some d≥5; the '≥1/3' form is already [Refuted] (d=6: .295).
- **Status:** [Numerical] data + [Idea] mechanism. Do not claim a bound.

### CA-2 — Hyperplane shortening / density increment  [Idea → first data negative]
- **Fact [Proved, 2 lines]:** for any ℓ and any independent S: |S| = Σ_c |S∩{ℓ=c}| ≤ 7·α(G_ℓ), where G_ℓ = Cay(kerℓ, B∩kerℓ) on 7^{n−1} vertices (the induced graph on a hyperplane).
- **Data [Numerical]:** for the best ℓ the induced graphs are much sparser than C₇^{n−1}: d=4 ℓ=(0,1,6,3): 343 verts, deg 8, λ_min=−3.406, Hoffman 102.4, slice 40; d=5 ℓ=(1,3,6,6,0): 2401 verts, deg 26, λ_min=−11.482, Hoffman 735.5, slice 132. So 7·α(G_ℓ) ≥ 7·132 = 924 ≫ ϑ⁵ = 401.9 — the plain shortening bound is useless, and the slice is far from optimal in G_ℓ. Reproduce `slice_induced.py`.
- **Mechanism:** a *density-increment* lemma 'every large independent set has an affine hyperplane whose slice has raised relative density' would iterate (density·c^r until contradiction) — the classic additive-combinatorics architecture. The iteration is not closed: G_ℓ is not a C₇-power and its own optimum grows.
- **Hidden assumption broken:** the record's local/marginal programme; AMR is the 'increment' step, CA-2 the 'iterate' step.
- **First test (done):** the shortening-bound numbers above (negative). **Next test:** is the d=6/d=7 best slice (327 / 1440) an optimum of the induced Cayley graph? (If yes, a 'slice-optimum stability' could recurse; if no, a better slice construction exists.)
- **Kill criterion:** if G_ℓ's optimum is much larger than the slice for all ℓ (as at d=4,5), the recursion carries no information.

### CA-3 — 4-point additive-energy / quadratic concentration (a Face-II flag inequality)  [Idea]
- **Definition:** r(t)=|S∩(S+t)|; additive energy E(S)=Σ_t r(t)² = Σ_ξ|Ŝ(ξ)|⁴/7^n. The type-LP sees only type-aggregated a_t=Σ_{type t} r(t); E (and max_ℓ Q(ℓ)) uses the individual r(t) — a genuinely 4-point, non-type statistics. Measured E/(k⁴/N)=2.42, 2.48, 4.54, 6.25 for d=2..5 (record `01_sumproduct_result.json`); Q data §2.
- **Claim to test:** there is an inequality in the 4-point counts valid for every independent set and violated by the θ-tight type law; OR an 4-point inequality that sharply limits E for large independent sets. Merely 'E large ⇒ structure' (BSG/inverse) is not enough: the optima *are* the structured branch (NL-1).
- **Why it is new but not cheap:** it is not in the type-LP and cannot be obtained by symmetrising; it is a special case of the n-uniform level-≥2 SDP (Face II, STATE_SYNTHESIS §4.1).
- **First test:** compute the 4-point statistics (E, max Q, Σ r(t)³, additive-quadruple counts) for the LP/tight pseudo-distributions (solve the Q-ψ type-LP, read a_t, compare with the data's E); then look for a 4-point inequality separating them. Not executed — the type-LP's a_t do not determine E (only lower-bound it by Cauchy–Schwarz), so the first test needs an orbit-unsymmetric 4-point LP.
- **Kill criterion:** if all 4-point statistics of the exact optima coincide with those of a feasible LP-type law (to e^{−o(d)}), the route degenerates to Face II and adds nothing.

## 4. Honest negative ledger (this seat)

- [Refuted] 'every optimum has an affine hyperplane with ≥|S|/3 points' — d=6 witness 1109, max 327 = .295.
- [Numerical negative] plain hyperplane shortening: 7·α(G_ℓ) ≥ 924 vs ϑ⁵=402 — no lever (CA-2).
- [Numerical] Hoffman (14.63) and inertia (17) bounds at d=2 are weaker than ϑ²=11.007.
- [Numerical] d=2 hyperplane concentration is generic (random 10-set also gets 4) — no signal until d≥4.
- [Numerical] the d=6 witness max_hyp is at a weight-5 ℓ, the d=7 at weight-2 — concentration is witness/gluing dependent, not a single fixed canonical direction.
- Re-verified: additive decomposables (588) do not lift; sum–product vacuous; Shearer/container already ≥θ (quoted, not redone).
- Did not find: a new construction; a proof-ready inequality; any use of shifting/compression.

## 5. Cross-pollination (conjecturer memo, `../../conjecturer/README.md`)

- Read for cross-links; its bets W10 (first proof uses arithmetic/integrality essentially), O1 (integrality, not inequality), S2 (first window point not from a fixed-level SDP) all point at exactly the non-LP residual I found. My AMR is a concrete instance of a *non-convex, non-coordinate* condition that no type-LP sees — consistent with their O1/S2; it suggests adding to their §3: 'a first Branch-B proof must use a direction that is not a D₇≀Sₙ-symmetry direction'.
- The Bragg data modify their O4 ('θ-face arithmetic'): the actual optima's mass sits on weight-4/5 characters (wt4 .513, wt5 .412), not on the pure ±3 shell; the top peak (.674 of |S|) is the best hyperplane normal itself. Any 'cancellation design on the ±3 face' must reproduce such mixed-support peaks.
- Suggested addition to the conjecturer's wager table: *W11 — the first Branch-B proof uses a direction outside the D₇≀Sₙ type class (a linear functional ℓ or a non-coordinate marginal)*; the AMR/Cauchy–Schwarz data above support it but do not prove it. 
- **Would pair with:** `number_theorist` (phase/arithmetic of the Bragg character ℓ; Gauss-sum valuations of the top |Ŝ(ℓ)|); `probabilist` (large deviations of the character bias — is the character spike forced by an entropy/LD inequality?); `representation_theorist` (the D₇≀Sₙ type class averages ℓ away — non-coordinate characters are exactly its blind spot).

## 6. Files, repro, archive checks

| file | content |
| :--- | :--- |
| `struct_stats.py` | 367/108 independence check, coordinate-slice sizes, all-ℓ hyperplane occupancy |
| `nested_flags.py` | greedy nested hyperplane flags (d=4,5) |
| `hyper980.py` | all 980 d=2 optima: max line = 4; #max lines separates 588/392 classes |
| `control_hyper.py`, `control_hyper_d345.py`, `control_hyper_d67.py` | uniform-random-k-subset nulls (d=2..7) |
| `hyper_d67.py` | d=6/7 witnesses: 327/1109, 1440/3686; best ℓ |
| `bragg_occ.py`, `fourier367b.py` | top characters, mass by weight, occupancy profiles |
| `quad_conc.py` | Q(ℓ)=Σ n_c²/|S|²: .286 (d4), .280 (d5) vs null .171, .153 |
| `slice_induced.py` | induced Cayley graph G_ℓ: deg, λ_min, Hoffman; shortening numbers |
| `README.md` | this memo |

All ran on wick CPU (`.venv`, `-B`, `CUDA_VISIBLE_DEVICES=""`), seconds each (d=7 max_hyp 2.8 s). No commits. Archive queries run before claiming novelty: `C23 construction lower bound`, `additively decomposable 980 optimal codes orbits`, `flag algebra`, `hypergraph container`, `polynomial method slice rank`, `Alon-Tarsi list coloring`, `quasirandom`, `entropy method independent set`, `graph entropy Korner`, `entropy proof Lovasz theta`, `Shearer independence number`, `eigenvalue multiplicity Hoffman`, `uncertainty principle Fourier support`, `thin Bragg modes low weight Fourier optima`, `Tandon recursive construction heterogeneous`. **No prior hyperplane/AMR computation exists** (only the Step-22 `04b` occupancy numbers with no null, no d=6/7, no class invariant); the Fourier peaks and the 980 class-line invariant are new.
