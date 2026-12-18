# Gadget seat — auxiliary graphs and complement sacrifice

**Task:** task-3 · **Timeline tree:** tree-e66fae5b61591497 · **Seat:** gadget-scout · **Date:** 2026-12-17
**Corridor:** 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954.
**Question:** can an auxiliary graph H with known Θ or a complement-sacrifice calculation force Θ(C₇)<ϑ(C₇)?
**Writes:** this file and `checks/gadgets/` only.

## 0. Verdict (one screen)

**No tested auxiliary-graph or complement-sacrifice gadget yields a strict bound with current knowledge.**
The obstruction is exact and directional:

- [PROVED] Supermultiplicativity is only `Θ(G⊠H) ≥ Θ(G)Θ(H)`. It gives the valid division
  `Θ(C₇) ≤ Θ(C₇⊠H)/Θ(H) ≤ U/L` for any capacity upper bound `U ≥ Θ(C₇⊠H)` and `0<L ≤ Θ(H)`.
  To force the strict target one needs **U < ϑ(C₇) L** (a genuine new upper-bound inequality for the product).
- [PROVED] `U = ϑ(C₇⊠H) = ϑ(C₇)ϑ(H)` and `L ≤ Θ(H) ≤ ϑ(H)` always give `U/L ≥ ϑ(C₇)`: the Lovász quotient is tight at best, never strict. Every recorded spectral point f has f(C₇)≥ϑ(C₇) (REASSESSMENT §1), so f(C₇⊠H)/L=f(C₇)f(H)/L≥ϑ(C₇) too.
- **Quantifier warning.** An upper bound on `α(C₇⊠H)` (or on `α` of a finite power) is **NOT** an upper bound on `Θ(C₇⊠H)`; `α≤Θ≤ϑ`. Treating exact finite `α` values as capacities would contradict the certified lower bound: `7/√5=3.130495<3.258840` for H=C₅, `19/6=3.166667<3.258840` for H=G₂₇, `3/1<3.258840` for H=K_m. Those are not upper bounds on Θ(C₇).
- [EXACT/NUMERICAL] W32.3's complement-sacrifice window is nonempty and consistent with the certified corridor: at Φ(C₇)=3.25884075 (the certified lower bound) the allowed complement value is [2.148003, √5]; at Φ(C₇̄)=√5 the allowed Φ(C₇) interval is [7/√5, ϑ(C₇))=[3.130495,3.317667), which contains 3.25884075. The rational pair (33/10, 70/33) satisfies product 7 and lies in the window. W32.3 is a filter, not a construction.
- **Missing inequality:** a sound, monotone, ⊔-additive, ⊠-multiplicative functional Φ with Φ(C₇)<ϑ(C₇) (a new spectral point), equivalently a product-specific all-n bound `U<ϑ(C₇)L`. No known Φ is below ϑ(C₇); see §5 for the exact thresholds.

## 1. Direction lemmas (PROVED)

1. **Supermultiplicativity.** Products of independent sets give `α(G^n⊠H^n) ≥ α(G^n)α(H^n)`; Fekete then gives `Θ(G⊠H) ≥ Θ(G)Θ(H)`. Consequently, for `U≥Θ(C₇⊠H)` and `0<L≤Θ(H)`,
   `Θ(C₇) ≤ Θ(C₇⊠H)/Θ(H) ≤ U/L`.
   Equality `Θ(G⊠H)=Θ(G)Θ(H)` is **not** available in general: Shannon conjectured multiplicativity and Haemers (1979) disproved it. The division above uses only the inequality direction.
2. **Lovász product.** `ϑ(G⊠H)=ϑ(G)ϑ(H)` (Lovász). With `L≤Θ(H)≤ϑ(H)`, `ϑ(C₇⊠H)/L=ϑ(C₇)ϑ(H)/L≥ϑ(C₇)`. Using the Lovász product bound gives no strictness.
3. **Known spectral points.** Any sound multiplicative spectral point f has `f(H)≥Θ(H)≥L`. For each recorded spectral point (`ϑ`, Schrijver, fractional Haemers, projective rank, fractional clique cover, Rényi `ϑ_α`, Li's O, ...), `f(C₇)≥ϑ(C₇)` (REASSESSMENT §1). Hence `f(C₇⊠H)/L=f(C₇)f(H)/L≥ϑ(C₇)`: none supplies the missing strict U.
4. **Finite α is the wrong quantifier.** `α(G)≤Θ(G)≤ϑ(G)`; one finite-slab upper bound on α does not bound Θ above. Our exact checks give `α(C₇⊠C₅)=7`, `α(C₇⊠G₂₇)=19`, `α(C₇⊠K_m)=3`: dividing these by `L` gives 3.130495, 3.166667 and 3.000000, all **below** the certified lower 3.25884075. A valid strict upper bound would have to stay above that lower bound; these are not upper bounds at all.
5. **Fractional clique-cover product bound (all n).** For an independent set I in C₇⊠H with slices `S_i={h:(i,h)∈I}`, each `S_i∪S_{i+1}` is independent in H. Summing the seven inequalities `|S_i|+|S_{i+1}|≤α(H)` gives `|I|≤floor(7α(H)/2)`. The fractional clique-cover version of C₇^n (using `χ_f(overline{C₇^n})=7^n/ω(C₇^n)=7^n/2^n`) gives `α(C₇^n⊠H^n)≤(7/2)^n α(H^n)`, hence `Θ(C₇⊠H)≤(7/2)Θ(H)`. Dividing by Θ(H) only returns the classical bound 3.5>ϑ(C₇). Calibration: this slice bound is tight for H=C₅ (7), H=C₇̄ (7), H=K_m (3); for H=G₂₇ it gives ≤21 while the exact value is 19.

## 2. Small-H audit: can U/L beat ϑ(C₇)?

A universal capacity upper bound for a product is the Lovász product `U_ϑ=ϑ(C₇)ϑ(H)=3.317667207394096·ϑ(H)`; the clique-cover alternative is addressed below.

| H | known data (source/status) | L used | U_ϑ | U_ϑ/L | outcome |
|---|---|---:|---:|---:|---|
| K₁ | Θ=ϑ=1 | 1 | 3.317667 | 3.317667 | trivial |
| K_m (m≥1) | Θ=ϑ=1; [PROVED] α(C₇⊠K_m)=3 and Θ(C₇⊠K_m)=Θ(C₇) (fibres are cliques) | 1 | 3.317667 | 3.317667 | equality, no info |
| C₅ | Θ=ϑ=√5 [exact, α(C₅²)=5]; α(C₇⊠C₅)=7 | √5 | 7.418529 | 3.317667 | tight; no strict U |
| G₂₇ | α=6; [Haemers] Θ∈[6,7], ϑ=9; α(C₇⊠G₂₇)=19 | 6 | 29.859005 | 4.976501 | >ϑ(C₇) |
| C₇̄ | α=2, α(C₇̄²)=4, Θ∈[2,2.109916], ϑ=2.109916; α(C₇⊠C₇̄)=7 | 2 | 7 (=exact Θ product) | 3.5 | cannot be strict; see §3 |
| KG(5,2)=Petersen | Θ=ϑ=α=4 [Lovász Thm 13]; α(C₇⊠H)=12 | 4 | 13.270669 | 3.317667 | tight; no strict |
| KG(6,2) | Θ=ϑ=α=5; α(C₇⊠H)=15 | 5 | 16.588336 | 3.317667 | tight; no strict |
| KG(7,2) | Θ=ϑ=α=6; α(C₇⊠H)=18 | 6 | 19.906003 | 3.317667 | tight; no strict |
| KG(7,3) | Θ=ϑ=α=15 [Lovász Thm 13] | 15 | 49.765008 | 3.317667 | tight; no strict |

For G₂₇ even the optimistic `U_ϑ/7` would be 4.265572>ϑ(C₇), and the clique-cover product bound `(7/2)Θ(G₂₇)≤24.5` divided by L=6 gives 4.083333>ϑ(C₇). Using L=6, a strict quotient would need a new product bound `U<6ϑ(C₇)=19.906003`; the only 19 present is α(C₇⊠G₂₇)=19, which is a finite lower slab, not a capacity bound. For all Kneser graphs (n≥2k), `α=Θ=ϑ=binom(n−1,k−1)` by Lovász's theorem, so every Kneser H is θ-tight and U_ϑ/L=ϑ(C₇) exactly. Kneser co-homomorphism targets for C₇^n were already killed by the θ-monotonicity screen FHW-4 (field-history-wildcard.md:48–54).

## 3. Complement sacrifice (W32.3)

**Facts [PROVED/EXACT].**
- `ϑ(C₇)=3.317667207394096`, `ϑ(C₇̄)=7/ϑ(C₇)=2.109916264174742`, `ϑ(C₇)ϑ(C₇̄)=7`.
- `α(C₇⊠C₇̄)=7` exactly (the diagonal `{(i,i)}`; our solver returns it with witness [0,8,16,24,32,40,48]). Since `ϑ(C₇⊠C₇̄)=7`, `Θ(C₇⊠C₇̄)=7` exactly.
- The homomorphism C₇→C₅, `0,1,2,3,4,5,6↦0,1,2,3,4,3,4` (verified in division_table.py) gives, on complements, a co-homomorphism `C₇̄→C₅̄`; since C₅ is self-complementary and co-homomorphism-monotone Φ has Φ(C₅)=√5, `Φ(C₇̄)≤√5`.
- **W32.3 [cited, proved elsewhere]:** every sound ⊠-submultiplicative Φ with Φ(C₅)=√5 and Φ(C₇)<ϑ(C₇) satisfies
  `Φ(C₇)Φ(C₇̄)≥7` and hence `Φ(C₇̄)∈(2.109916264, √5]= (2.109916264, 2.236067977]`.
  (These product inequalities are for Φ, a submultiplicative spectral point; Θ itself is only known supermultiplicative, so do not transfer the ≥7 to Θ.) *Sources:* BREAKTHROUGHS.md:68–70; wave_harmonics_pos1.md:121–137; gen24 CROSS_POLLINATION.md:15–18.

**Why this does not force a strict bound.**
1. **Exact product does not divide to strictness.** For H=C₇̄, `Θ(C₇⊠H)=7` and every valid `L≤Θ(C₇̄)≤ϑ(C₇̄)=2.109916264` gives `7/L≥7/ϑ(C₇̄)=ϑ(C₇)`. Equality is the best possible and would require `L=ϑ(C₇̄)`; a strict bound would require `L>ϑ(C₇̄)`, impossible since Θ≤ϑ. This is the complement-sacrifice lock in division form.
2. **The window is feasible, not contradictory.** For a putative Φ with Φ(C₇)<ϑ(C₇):
   - at Φ(C₇)=3.2588407547461085, the condition gives `Φ(C₇̄)≥7/3.25884075=2.148003`, which lies inside (2.109916, √5];
   - at Φ(C₇̄)=√5, the allowed Φ(C₇) interval is `[7/√5, ϑ(C₇))=[3.1304951685, 3.3176672074)`, which contains the certified lower 3.25884075;
   - the exact rational pair `(Φ(C₇),Φ(C₇̄))=(33/10,70/33)` has product 7, with `70/33=2.121212… ∈(2.109916,√5]`.
   Thus a local complement-sacrifice calculation is consistent for all known lower bounds; it imposes no contradiction.
3. **It is only necessary.** W32.3 says where a new Φ must live. It does not construct a globally monotone/additive/multiplicative Φ, and it says nothing about a direct supermultiplicative/all-n obstruction. No recorded spectral point has Φ(C₇)<ϑ(C₇) (REASSESSMENT §1).

## 4. Reproducible computations (all in `checks/gadgets/`)

Scripts: `gadget_checks.py` (constructors, θ values, heuristic, emit); `exact_mis.cpp` (bitset branch-and-bound for exact α); `g27_slice_dp.py` + `cycle_dp.cpp` (exact slice DP); `division_table.py`; `run_all.sh`. Run `./run_all.sh`; outputs in `generated/`.

- **Calibration:** α(C₅)=2, α(C₅²)=5 (25 vertices), α(C₇)=3, α(C₇²)=10 (49 vertices), α(G₂₇)=6 (SRG(27,10,1,5) self-checked); α(C₇̄²)=4. These validate the exact solver.
- **Exact finite-slab values (EXACT; witness replayed by the solver):**
  `α(C₇⊠C₅)=7`, `α(C₇⊠C₇̄)=7`, `α(C₇⊠K₂)=3`, `α(C₇⊠K₃)=3`, `α(C₇⊠G₂₇)=19`,
  `α(KG(5,2))=4, α(KG(6,2))=5, α(KG(7,2))=6, α(KG(7,3))=15`,
  `α(C₇⊠KG(5,2))=12, α(C₇⊠KG(6,2))=15, α(C₇⊠KG(7,2))=18`.
- **G₂₇ slice DP (EXACT):** G₂₇ has 2764 independent sets by size `{0:1,1:27,2:216,3:720,4:1080,5:648,6:72}`; compatibility (union independent) has 24651 undirected edges. A 7-cycle closed-walk DP gives max weight **19**, with slice weights (1,4,2,3,3,3,3) and verified witness flat vertices `[0,33,51,52,53,61,62,96,97,107,109,110,111,135,139,140,163,164,165]`. The elementary slice sum first gives the weaker exact upper bound 21. The witness was verified directly in the 189-vertex product (3024 edges). This reproduces the prior CP-SAT value 19 at `track3_master_summary.json:245`, not a priority claim.
- **Prior matches:** `α(C₇⊠C₅)=7`, `α(C₇⊠Petersen)=12`, `α(C₇²⊠C₅)=23` were already computed in cycle18_packing.md:15–24,34–36 (catalytic Haemers closure, where thresholds `R≤7` for C₇⊠C₅ imply 3.130495<3.258839 and are impossible). Our exact solver independently confirms the first two.
- **Division/W32.3 numbers (NUMERICAL replay, `generated/division_results.json`):** `ϑ(C₇)√5=7.418529402455092`, `ϑ(C₇)·9=29.85900486654686`, `6ϑ(C₇)=19.906003244364577`, `7/√5=3.1304951684997055`, `7/3.25884075=2.1480030866`, window endpoints `(2.109916264174742, 2.23606797749979]`; all assertions pass.

## 5. Exactly which inequality is missing

**A sound multiplicative (or ⊠-submultiplicative) upper-bound functional Φ with Φ(C₇)<ϑ(C₇)**, equivalently a new asymptotic-spectrum point below ϑ, or an all-n direct obstruction. In quotient form, for some H with a valid `L≤Θ(H)` one needs an all-n capacity bound
`U ≥ Θ(C₇⊠H)` with `U < ϑ(C₇)L`.
Concretely:
- H=C₅ (L=Θ=√5): need `U<ϑ(C₇)√5=7.418529402455092`; the Lovász value is exactly this and no strict U exists.
- H=G₂₇ (L=6): need `U<6ϑ(C₇)=19.906003244364577` (if L=7 were known, `U<7ϑ(C₇)=23.22367045175867`); available bounds are 29.859005 and 24.5, and α=19 is not an upper bound.
- H=C₇̄: no quotient can be strict because `L≤Θ(C₇̄)≤ϑ(C₇̄)` forces `7/L≥ϑ(C₇)`.
- A complement-sacrifice functional must satisfy `Φ(C₇̄)∈(2.109916264,√5]`; the missing step is constructing such a globally valid **Φ** (or an equivalent direct all-n inequality), not another finite α bound or another pointwise window check.

## 6. Prior-art anchors

- W32.3/complement-sacrifice: docs/BREAKTHROUGHS.md:68–70; research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar3/wave_harmonics_pos1.md:121–137; research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/CROSS_POLLINATION.md:15–18.
- Auxiliary-graph finite-slab precedent: research/05_exact_theta_stages/stage26_theta_c7/synth/mixed54/README.md:41–65 (α(H⊠C₇²)≤54 whenever ϑ(H)≤5; a finite α upper bound, not a capacity quotient).
- G₂₇ co-homomorphism window and Kneser kill: research/07_mechanism_campaigns/c7_discovery_lab/seats/field-history-wildcard.md:48–54 (window 0.607105≤k/n<0.616299).
- Catalytic product α/rank closures: research/01_spectral_and_upper_atlas/c7_new_math/cycle18/packing/cycle18_packing.md:15–24,34–36.
- Prior α(C₇⊠G₂₇)=19: research/06_socratic_steps/socratic_step16_triad/track3_nonlinear_duals/track3_master_summary.json:245.
- All known spectral points ≥ϑ(C₇): docs/REASSESSMENT_2026-12-17.md:19–20.
- Nonmultiplicativity of Shannon capacity (Haemers 1979); explicitly recalled in Wigderson–Zuiddam, *Convexity, Duality and the Asymptotic Spectrum of Graphs* (2025), §4 Example 4.6.
