# Step 21 literature & novelty scout — Θ(C₇) and its mechanisms (2026-12-16)

**Seat:** `lit-scout` (task-12). **Written:** 2026-12-16 ~15:15–15:50 ET, on wick.
**Read first:** `00_BRIEF.md`; `00_REVIEW/{REVIEW_AND_INGESTION_PLAN,STATE_SYNTHESIS,ATTACK_PLAN}.md`; Step 19 `literature_round1.md` + `r3_literature_weighted_pentagon.md`; Stage 37 `external_literature/LIBRARY_INDEX.md`; `archive_search.py` hits.
**Method:** `web_search` + `web_fetch` + arXiv API; the main PDFs were downloaded on wick to `/tmp/lit_scout_wick/` and grepped for `C_7/C7/7-cycle/odd cycle/Shannon`; all URLs in §7 were fetched (HTTP 200) during this session. Query log in `SEARCH_LOG.md`; fetched-URL ledger in `SOURCES_FETCHED.md`.
**Tags:** [Proved] = theorem asserted in the cited source (not re-proved here); [Numerical] = source's number; [Idea] = my mechanism suggestion; [Refuted]/[retires] = route is closed by the source.

## 0. Bottom line

1. **No 2026 source claims `3.2588 < Θ(C₇) < 3.3177`.** The live Tao–Optimization-Constants entry 9a (fetched 16 Dec) lists exactly two upper bounds: `7/2` (Shannon 1956) and `ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) ≈ 3.3176672` (Lovász 1979). arXiv API sweeps over 2024–2026 (Shannon capacity, asymptotic spectrum, fractional Haemers, Haemers bound, Delsarte LP, Lasserre+codes) find no sub-ϑ claim for C₇. In my sweep, the only 2026 claims of a capacity below the Lovász theta are **entanglement-assisted** Θ*(G) results for *other* graphs (Li 2612.15316; SMC Zenodo 24562494 on Q⁻(5,3)); none evaluates C₇. The frontier is unchanged.
2. **Public lower-bound ledger moved only by 2.35×10⁻¹⁴ since the Step 19 scout (15 Dec), still 6.99×10⁻⁹ below our audited C23.** Tao's page now carries [NW2026-9a] `> 3.258840747759352572653472940016*` (D. Wright, 15 Dec; replayed by W. Kirschenman, 16 Dec), over [KawaneC72026] `> 3.258840747759329015143042308943*` (12 Dec). Our audited C23 is `3.258840754746108517...`; even the repo Lean `mixed700_appended_lower` `3.258840750512030...` exceeds every public entry. No public entry beats C23.
3. **Frontier after Step 20 is untouched** (two faces: new asymptotic-spectrum point / n-uniform level-≥2 SDP; Q-Ψ; weighted pentagon; char-7 D1; linear/Davenport; Las₂⁺ limit). The 2024–2026 coding-theory revolution (Delsarte LP below MRRW2; whole-cube; honeycomb; higher-order Delsarte duals; exact-size cuts) is about **binary** codes and does **not** transport a bound to C₇; it does supply plausible mechanisms and a changed climate of opinion about LP strength (§3 and §4).
4. **New sources not in the Stage 37 library / Step 19 scout** (I checked `archive_search` for their IDs: 0 hits): 2610.20775, 2501.04854, 2608.20287, 2609.03736, 2610.21263, 2612.18146, 2612.24294, 2612.00226, 2611.38525, 2507.09811, 2602.23520, 2610.09900, 2604.18065, 2607.25023, 2402.10025, 2603.07501, 2305.01459, 2505.07778 and the Zenodo additions. The only one already cited anywhere in the repo is 2610.20775 (Stage 37 report/new_processes·01, via 2612.15316); it was not in `LIBRARY_INDEX.md`.
5. **Mechanism flags (all [Idea], none a C₇ theorem):** Honeycomb representation hierarchy → Face II; higher-order Delsarte dual lifting → Face II dual formulation; exact-size integrality/capacity cuts → finite-d type-LP / Q-Ψ; Delsarte dual kernel engineering (Rodemich–Delsarte lifting) → Q-Ψ; Euclidean graph-tensor prices → low-confidence Face I lead. Details §4.
6. **Routes retired/weakened by 2024–2026 work:** adding a **ninth private pair** to the Polak–Schrijver 367-code is impossible [Proved, Oktiabrev 22972847]; the EA Rényi family θ_α all **dominate** ϑ, so it cannot give a sub-ϑ point [Proved, 2610.20775]; coordinate-view/matroid-rank capacity does **not apply** to C₅ or C₇ [Proved, 2602.23520]; higher-order Delsarte dual lifting keeps objective value (no free lunch) [Proved, 2501.04854]; graph *distance* powers ≠ strong powers [2510.16151]; lexicographic-product results do not cover non-uniform weighted C₅ [2608.06573].

---

## 1. What actually changed at the public frontier this week

### 1.1 Upper bounds: nothing (unchanged since 1979)

`https://teorth.github.io/optimizationproblems/constants/9a.html` (fetched 15:14 ET, 16 Dec 2026; page contains entries through 16 Dec) has a two-row **Known upper bounds** table only:

| Bound | Reference | Comment |
|---|---|---|
| 7/2 = 3.5 | [S1956] | fractional clique cover |
| ϑ(C₇) ≈ 3.3177 | [L1979] | Lovász theta |

The page's own note: determining Θ(C₇) is open; “it is possible that Θ(C_{2k+1}) = ϑ(C_{2k+1}) for all k, but this is currently open beyond k=2.” No entry, 2024–2026, is an upper bound below ϑ. arXiv API sweeps (`SEARCH_LOG.md`) corroborate: every 2026 C₇ paper I found is a lower-bound record or a structural coding-theory paper.

### 1.2 Lower bounds: one 2.35×10⁻¹⁴ move (NW2026-9a), still below C23

| Entry (date) | Value | Source seen on Tao page | Note |
|---|---|---|---|
| [NW2026-9a] (15 Dec; replayed 16 Dec) | `> 3.258840747759352572653472940016*` | `Devin Wright (NIGHTFALL)`, two extra width-7 side rectangles on Kawane; W. Kirschenman replay 16 Dec | **new public best** |
| [KawaneC72026] (12 Dec) | `> 3.258840747759329015143042308943*` | Zenodo 25129482; 324 physical factors, 1,234 side rows | superseded |
| [SparksC7X0022026] (7 Dec) | `> 3.25884074664497510766...*` | falsifai | — |
| **repo audited C23** (d=700) | **3.258840754746108517194270523056** | 500,650,591 pairs, 0 conflicts | **still top** |
| repo Lean `mixed700_appended_lower` | 3.258840750512030026... | README | also above all public |

- C23 − NW2026-9a = **6.986756×10⁻⁹**. NW − Kawane = **2.353673×10⁻¹⁴**. All `*` entries are pending second-party verification on Tao's page; the repo has not audited them.
- Other Sep–Nov public records, all **below** the above: LT2026 `>3.258838705444608*`; R2026c `>3.25883916095583330*`; Ina2026 `3.2588405876641976*`; C7Edit2026 `>3.258840600867091819*`; LVfa2026 `>3.258840740007218172*`; SparksC72026 `>3.258840743626256307*`; LaV2026 `>3.258840745092082977*`; Feng2026e `>3.258840745097657012*`. No change to the C23 bar (thresholds d=5→368, d=6→1198, d=7→3904, d=8→12721, d=10→135093 remain).
- Two Sep-2026 lower-bound items found by search, not on Tao's page and not frontier: Stavriianov Zenodo 22727882 (12 Sep) `Θ(C₇) ≥ 3.258834362237710794...` (d=560, recursion-tree choice; superseded); Stavriianov Zenodo 22727904 (12 Sep) `α(C₇^⊠6) ≥ 1129` (`1129^{1/6} = 3.22687635`, well below the d=6 bar 1198; improves a table entry only).

### 1.3 A new C̄₇ lower bound (Tomar), still below the repo's Stage-20 record

Tomar, *Euclidean prices for tensors and graphs*, Hexagon 2612.00226 v5 (2 Dec 2026): [Proved] `α(C̄₇^⊠5) ≥ 35`, so `Θ(C̄₇) ≥ 35^{1/5} = 2.036168...`, improving Bohman–Holzman `17^{1/4}=2.030543`; also `α(C̄₇^⊠4)=17`, `α(C̄₇^⊠5)≤39`, and a question whether `α(C̄₇^⊠5)>35`. **This does not change the frontier**: the repo's own Stage-20 record is `Θ(C̄₇) ≥ 2.056599295491104` (Lean, `Stage20C2.lean`, het-Gao+BPZ d=6144), far above 2.0362, and the complement route cannot beat ϑ on C₇ anyway (needs Θ(C̄₇)>2.109916). Tomar also determines the asymptotic rank of graph tensors for all but 27 of 853 connected 7-vertex graphs (C₇=G7.291 is included under hypotheses; a tensor-spectrum invariant, not Θ(C₇)).

---

## 2. The 2024–2026 literature, by relevance class

Rows marked **[no effect]** do not move Θ(C₇) or retire a live route. Full URLs in §7 / `SOURCES_FETCHED.md`.

### 2.1 Asymptotic spectrum of graphs; new spectral points

| Source | Claim | Effect on our frontier |
|---|---|---|
| **Mghirbi–Douglas**, arXiv:2610.20775 (14 Oct 2026) | Continuum `θ_α` (Petz–Rényi information radii, 0≤α≤2) in the **entanglement-assisted** asymptotic spectrum; `θ_α ≥ θ` for every α; on C₅ values fill [√5, 5/2]; proves Duan–Winter pentagon conjecture; settles two links of their chain. Leaves `Θ* = ϑ` open. | **[no effect]**. Every θ_α dominates θ, so cannot yield a sub-θ C₇ point. It was cited in 2612.15316 and read in Stage 37 (`new_processes/01` §3, Thm 37-E4) but was **not** in the 21-paper library. Reader must not mistake it for a classical-spectrum point below θ. |
| **Vrana–Zuiddam**, arXiv:2611.34664 (25 Nov 2026) | Path-connectedness of the asymptotic spectrum of complex tensors (every order); for graphs “matches the interpolation of Vrana (2019)”; interpolation between flattening ranks etc. | **[no effect]** on C₇. Archive already analysed (Stage 37 §6.1): the canonical graph path is a log-affine interpolation, so from known points (all ≥θ on C₇) it can only trace the ≥θ arc. No new graph spectral point. |
| **Yinan Li**, arXiv:2612.15316 (9 Dec 2026) | Hermitian fitting-matrix bound `O(G)` on Θ*; `Θ*(G) ≤ O(G) < ϑ(G)` for McLaughlin and Q⁻(5,q), q≥3; Θ* strictly supermultiplicative; O incomparable with ϑ. | **[no effect] on C₇**. Note Θ*(G) ≥ Θ(G), so this settles Θ<ϑ for those graphs (not C₇). Stage 37 Fork F-O: O_p(C₇)=3.5 lock. No C₇ evaluation. |
| **SMC**, Zenodo 24562494 (26 Nov 2026) | 112-vertex counterexample to Li–Zuiddam Conjecture 19: Q⁻(5,3), `Θ* ≤ 136/5 = 27.2 < 28 = ϑ`; Lean 4 + exact certificates claimed. | **[no effect] on C₇**; strengthens the EA-negative side. Same graph family as Li. |
| **Wigderson–Zuiddam survey**, Bull. AMS 63(2) 199–331 (2026) (text read from `spectral_synth/refs/wz_survey.txt`) | Comprehensive asymptotic-spectrum survey; records graph spectrum connected [Vra21]; lists Θ(C₇) as a favourite concrete open problem. | **[no effect]**; good citation anchor. Its §9 remark: graph-spectrum connectedness + **non-monotone polynomial inequalities** is a route to bounds; the record has Vrana but not a C₇ non-monotone inequality. |
| **de Boer–Buys–Zuiddam** 2404.16763; **Buys–Polak–Zuiddam** 2506.14654 | spectrum distance/graph limits; group-theoretic lattice lower bounds; fraction graphs → p/2. | already in library/Step 19; **[no effect]**. |
| **Luchnikov–Wittebol–Zuiddam** 2512.05357 | asymptotic cohomomorphism order is universal for countable preorders. | structural only. **[no effect]**. |
| **Alman–Li–Pratt** 2604.01386; **Alman–Li** 2509.14489 | edge support functionals are spectral points (tensors, all fields); Kronecker powers/asymptotic spectrum. | tensor side only, already in library. **[no effect] on C₇**. |
| **Sason** 2608.06573 (lexicographic products) | Θ(G∘H) comparisons; uniform blow-ups only; asks whether Θ(G∘H)<Θ(G⊠H) possible. | **[no effect]** on non-uniform weighted C₅: no weighted/mixed-type content. |
| **Abiad–Dalfó–Fiol** 2510.16151 (“Shannon capacity of graph powers”) | distance-k graph powers `G^k`, spectral ratio/rank bounds. | **[no effect]** — “graph powers” here are **not** strong powers; Stage 37 Thm 37-E5 shows their polynomials collapse to ϑ on fraction graphs. |
| **Csonka** 2507.09811 (Mycielski fractional Haemers) | determination of complementary fractional Haemers under generalized Mycielski. | **[no effect]** on C₇ (odd cycles are M_r(K₂)); new only as Mycielski calculus. |

### 2.2 Delsarte LP strength, orthogonal arrays, higher-order/SDP hierarchies, MRRW

This is where the genuinely new 2025–2026 theory is. **None of it states a C₇ result**; full text grep for `C_7/C7/odd cycle` = 0 hits in all five main papers.

| Source | Claim | Effect on our frontier |
|---|---|---|
| **Frisina**, Zenodo 21867329 (9 Aug 2026) | `R_LP(δ) ≤ κ_bin(δ) := min{κ_H, κ_CW} < M₂(δ)` for every 0<δ<1/2: the asymptotic binary Delsarte LP value is **strictly below the fully optimised second MRRW bound**; refutes Kalai Conj. 6 and the Navon–Samorodnitsky equality target. “First global strict separation.” Attribution: OpenAI Ch. 2 projection kernels + Rodemich–Delsarte lifting; the contribution is their combination at the LP optimum. | **[mechanism / climate]**; no C₇ number. Shows LP-level dual kernel engineering can beat the known analytic barrier (binary codes). Closest analogue for Q-Ψ: a Delsarte dual built from new kernels, not from a stronger positivity cone. |
| **Frisina**, Zenodo 21867679 (9 Aug 2026) | Certified ceiling `0.0864` on the asymptotic Delsarte LP gap `sup_δ [R_LP−B]`, both branches; 1428-eval rational + independent 1281-eval Decimal certificates. | [Numerical]; no C₇. |
| **Salmon** 2610.21263 (15 Oct 2026) | Asymptotic **rate** of the Delsarte LP for binary and spherical codes; obstacle problem; exact closed form via elliptic integrals; matches lower bound to N-qubit construction. | [no effect] on C₇. |
| **Salmon** 2609.03736 (3 Sep 2026) | `R_D(1/2−1/π)=1/2`; Krawtchouk sign-uncertainty asymptotics; **Gay–Jeronimo–Liu hierarchy bounds the Delsarte program and is attained at arbitrary levels**. | [no effect] on C₇; hierarchy-vs-LP relationship. |
| **Gay–Jeronimo–Liu**, 2608.20287 (Aug/Sep 2026), *The Honeycomb Framework for Code Bounds* | New representation-theoretic hierarchy: first level = two-row hyperoctahedral representation graph; `κ_HC`, `κ_best = min{κ_CW,κ_HC} < R_2MQC < M₂`; **matrix-valued transfers** (increase representation depth), anchored moment hierarchy (anchor depth); monotone, recovers A₂(n,d) in the limit. | **[mechanism: Face II]**, no C₇. See §4.1. |
| **Coregliano–Jeronimo–Jones–Linial–Loyfer** 2501.04854 (8 Jan 2025) | Higher-order Delsarte LPs (linear codes): dual analysis; **explicitly lift any feasible dual from level k to larger level ℓ retaining objective**; new completeness proof. Quantitative analysis matches best known bounds. | **[mechanism: Face II dual; partial retire]**: lifting alone gives no improvement. No C₇. |
| **Tseng–Yu** 2612.18146 (11 Dec 2026) | Exact-size linear inequalities for binary codes: *integrality* (coset counts of F₂^t) and *capacity* (shortening: words agreeing on s coordinates form length n−s code; in extreme case **forces an orthogonal array**). New: A(17,4)≤3272, A(18,4)≤6543 (beats SDP 6551) + 10 more via column generation / rational Farkas. | **[mechanism: Q-Ψ / exact-size type-LP]**, see §4.3. No C₇. |
| **Chen–Zhu–Long** Zenodo 23599648 (23 Oct 2026) | Cutting-plane method for exact-size code bounds; adds linear inequalities valid for codes of size exactly M (coset counts cannot all be equal when 2^r∤M); 15 new A(n,d) bounds (e.g. A(17,6)≤339, A(28,8)≤32148). | same mechanism family. [no effect] on C₇. |
| **Samorodnitsky** 2609.26050 (22 Sep 2026); OpenAI whole-cube/Chapter 2 (via Frisina) | Interpretation of the OpenAI whole-cube bound for binary codes: matrix-valued PSD eigenspaces refine the Delsarte LP. | in Stage 37 library; no C₇. Context for LP-strength climate. |
| **Okada** 2502.14165; **Misawa** 2610.09900 | Quantum Delsarte theory/LP for quantum codes. | **[no effect]** on our classical Θ(C₇). |

### 2.3 Exact finite/power structure; regularity; weighted pentagon; linear capacity

| Source | Claim | Effect |
|---|---|---|
| **Chen–Chen–Liang–Mao–Zuoning** 2612.24294 (15 Dec 2026) | For every fixed k, pairs of connected graphs agree on first k code sizes and ϑ but capacities differ by N^{1/2−ε}; **every additive submonoid S of ℕ occurs as `{n: α_n(G)=T^n}`**; first positive attaining length arbitrary (answers Lavi–Sason Q3); also `α_n(G) ≍ T^n/(n+1)^{d/2}` for any d. | **[no effect] on C₇; caution for regularity**. No universal finite-prefix or attaining-length regularity theorem is possible; doesn't refute anything for C₇. |
| **Lavi–Sason** 2509.24600 | q-Kneser/tadpole capacities; graph polynomials; non-attainment family. | [no effect]. |
| **Weighted pentagon / fixed-type capacity** | No new 2024–2026 result found; arXiv search `weighted pentagon` = 0. Step 19 r3 scout conclusion stands (Tuncel–Nayak–Koulgi–Rose 2009; Charpenay–Le Treust–Roumy 2305.01459 and 2407.02281): C(C₅,P) unknown for every non-uniform full-support P; the new results still only treat uniform C₅ / perfect-graph products. | **still open**; no literature sub-ϑ bound. |
| **Linear/Davenport** | No new result found in the 2024–2026 search; Guruswami–Riazanov and the older weighted-Davenport literature remain the only anchors. | **still open** (Conjecture L). |
| **Minrank / characteristic** | No 2024–2026 result found on a characteristic-dependent minrank **rise** for odd cycles; literature (Bukh–Cox 1802.00476; tracial Haemers 2107.02567; 2507.09811) is all characteristic-uniform or field-agnostic at ≥3.5 on C₇. | **still open** (char-7 D1 probe). |
| **Coordinate-view graphs and matroid rank certificates** (Simas 2602.23520, 26 Feb 2026) | Exact capacity for kernel-section/affine coordinate-view graphs; rank certificate. Explicitly: “the prime-order cycles C₅ and C₇ are not coordinate-view graphs at all”; C₅/C₇ fail the no-gap condition. | **[retires applying this framework to C₇]** (the paper itself says so). |
| **Tomar** 2612.00226 v5 (2 Dec 2026) | see §1.3; Euclidean price geometry for tensors/graph tensors; graph-tensor asymptotic rank for C₇ determined under hypotheses. | no frontier change; possible Face I lead (low confidence). |
| **Zhou** 2611.38525 (28 Nov 2026) | Asymptotic spectral geometry of tensors: geometric median/fractional matching prices, path-connectedness, spectrahedron; no C₇ number. | [no effect]. |
| **Morita equivalence for quantum graphs** 2604.18065 | invariants (α, Θ, Haemers, ϑ) under Morita equivalence. | [no effect]. |
| **Spectral hypergraph bounds** 2603.07501 | Hoffman-type bounds. | [no effect]. |
| **Schrijver-number quasi-tensorization** 2607.25023 (27 Jul 2026) | quasi-tensorization for ϑ′; multicolor Ramsey bounds. | [no effect] on Θ(C₇); θ′ is not a general Θ upper bound (Sason 2505.07778, 12 May 2025, 32-vertex Tanner graph counterexample). |

---

## 3. The five things a Step 21 reader must not misread

1. **The binary-code Delsarte-LP revolution does not give a C₇ bound.** Frisina/Salmon/whole-cube/honeycomb are about A₂(n,d); none mentions C₇ (full-text grep 0 hits). They licence a **mechanism** (dual kernels / representation hierarchies), not a number. In particular “Delsarte LP is below MRRW2” is **not** “the C₇ type-LP drops below ϑ^d”; the Q-Ψ pilot says the opposite (for its truncated setting).
2. **The EA spectral-point family is not a Face I point.** θ_α all dominate ϑ (paper says so explicitly); Θ<ϑ via Θ* would need a Θ* bound <ϑ on C₇ itself, and none exists (O_p(C₇)=3.5 per Stage 37). The 112-vertex/27.2<28 result is *entanglement-assisted*, graph Q⁻(5,3), not C₇.
3. **The 15–16 Dec public lower-bound entries are lower bounds only.** They are `*`-pending and below C23; do not quote them as beating C23. Conversely C23’s 6.99e-9 lead is now the entire public margin — worth one line in any write-up, not a strategy.
4. **“Graph power” (2510.16151) means distance power, not strong power.** Their bounds collapse to ϑ on fraction graphs (Stage 37 Thm 37-E5).
5. **The retiring results are narrow.** Only the ninth-private-pair route (Oktiabrev), coordinate-view framework (Simas), and θ_α-for-sub-ϑ (Mghirbi–Douglas) are actually closed. Everything about the two faces, Q-Ψ, weighted pentagon, char-7 D1 and Conjecture L remains open.

---

## 4. Mechanism candidates (all [Idea])

Ranked by closeness to a live Step-21 object. None is a known bound; each needs a cheap first test.

### 4.1 Honeycomb-style representation hierarchy → Face II (n-uniform level-3 SDP)

**Origin:** 2608.20287 (Gay–Jeronimo–Liu), already improves best binary rate bounds at level 1 by retaining every two-row irreducible of the hyperoctahedral representation graph, every coordinate box-transfer channel, and a moving-projection theorem; deeper representation → matrix-valued transfers; anchor depth → anchored moment hierarchy; complete in the limit.

**C₇ analogue to build:** a representation-theoretic hierarchy for the `D₇≀S_d`-commutant of the Hamming-type scheme on `Z₇^d` (replace the two-row `S_n` irreps by the appropriate wreath irreps; the ‘transfer’ is a coordinate-box convolution). This is an n-uniform, non-product level-≥2 object (the Face II shape) and is the only 2026 framework I found that provably improves best-known asymptotic binary coding-rate bounds from a representation-theoretic hierarchy.

**Cheapest first test:** reproduce the honeycomb level-1 inequality for binary codes on a small n (their 4-parameter exponent) as a sanity check; then write the `D₇≀S_2`-invariant 2-party transfer for `C₇²` and check whether any member beats the level-2 Las₂/LP rate on the G₂₇-like control. **Kill:** if the D₇ wreath representation graph has only the trivial/low-dimensional irreps available at low depth and the four-parameter optimization returns the LP value, drop.

### 4.2 Higher-order Delsarte dual LP / dual lifting → Face II formulation

**Origin:** 2501.04854. For linear codes, the higher-order Delsarte LP is the dual of a subspace-symmetric moment problem; level-k dual feasible solutions lift to level ℓ with the same objective; analysis matches best-known bounds. This is a **template for the dual (moment) side of an n-uniform level-3 type-LP** — exactly what `face2_level3` needs to build.

**First test:** instantiate their `ℓ=2` subspace-symmetric dual on the `Z₇` Hamming-type scheme; check whether the lift of the known ϑ^d dual solution is the only low-level object (i.e. whether any non-lifted dual can be found). **Caution:** their ‘lifting’ theorem says no free lunch from simply raising the level; any win must break the lifted family.

### 4.3 Exact-size integrality + capacity cuts → finite-d type-LP / Q-Ψ

**Origin:** 2612.18146 (Tseng–Yu) and Zenodo 23599648. For fixed code size M they add: (i) **integrality** — coset counts of dimension-t subspaces are integers so a pair-count is ≥ M²+r(2^t−r) over 2^t; (ii) **capacity** — words agreeing on s coordinates form a length-(n−s) code; extreme equality forces an orthogonal array. They beat the best SDP bound for A(18,4).

**Transfer to `C₇^d` type-LP:** the q-ary analogue of the integrality family (cosets of F₇-subspaces / or of subgroups of Z₇^d — the project already has a `D₇≀S_d`-orbit LP) and of the capacity family (fixing coordinates gives a C₇^{d−s} code) are linear in the difference-type counts. Adding them at d=4..8 might tighten finite-d bounds or drive the primal-OA LP. Note: for C₇^d, `q`-ary OA/lower bounds (Rao) are already the boundary of Q-Ψ; this is a systematic way to add *more* linear constraints at fixed d. **First test:** add the capacity inequality (fixing 1 coordinate) to the d≤8 type-LP and compare with the existing `Q-Ψ` grid. **Kill:** no change at d≤8. It is not an asymptotic mechanism by itself.

### 4.4 Delsarte dual-kernel engineering (Rodemich–Delsarte lifting / whole-cube kernels) → Q-Ψ

**Origin:** Frisina 21867329, Salmon 2610.21263, 2609.03736, honeycomb 2608.20287. All three show the asymptotic Delsarte LP can be improved by changing the **dual kernels** (projection kernels, Johnson→Hamming lifting, positive-coefficient trace Cauchy–Schwarz), not the positivity cone. Q-Ψ asks whether a type-LP with vanishing low-weight spectrum stays ϑ^d; the dual form is a type-symmetric kernel problem. **First test:** solve the dual of the Q-Ψ LP at d≤12 and inspect whether the optimum dual is again the product of the level-1 ϑ dual (strength-blindness means the dual can be made to vanish on the added constraints). If some τ>0 forces the dual value down, that is the missing mechanism. **Kill:** dual is exactly the old one for all feasible τ (the pilot suggests this).

### 4.5 Euclidean graph-tensor prices → Face I (low confidence)

**Origin:** Tomar 2612.00226 + OpenAI Euclidean-geometry-in-asymptotic-spectrum (Nov 24) + Zhou 2611.38525. New spectral points of the **tensor** spectrum come from Euclidean geometry; Tomar's graph-tensor auxiliary-leg elimination is metric optimization and determines graph-tensor asymptotic rank for many graphs, including C₇ under hypotheses. It is a different invariant from Θ(C₇) and does not yet yield a graph-spectrum point in the `(f(C₇), f(C̄₇))` window. **Cheapest check:** read Tomar §2/§8 for whether the graph-tensor price of C₇ is a graph asymptotic-spectrum point (it would have to satisfy multiplicativity for strong products; the paper uses homomorphism tensors, so likely not). **Kill:** if the price is a tensor-spectrum point only, no C₇ route.

---

## 5. Route retirements (what the literature closes)

| Route | Status | Source |
|---|---|---|
| Add a ninth private pair to the PS 367-code | **Closed** [Proved]: exactly eight single-neighbour vertices in all of Z₇^5, a matching of three edges, so t*=8; no ninth exists. 8.26e9 (code,colouring,automorphism) triples swept. | Oktiabrev, Zenodo 22972847, 26 Sep 2026 |
| EA Rényi spectrum θ_α gives a sub-θ point | **Closed** [Proved]: every θ_α ≥ θ. | 2610.20775 |
| Coordinate-view / matroid-rank capacity for C₇ | **Closed** [Proved]: C₅ and C₇ are not coordinate-view graphs; no-gap condition fails. | 2602.23520 §5 |
| Simple level-lifting of higher-order Delsarte duals improves the bound | **No free lunch** [Proved]: any feasible level-k dual lifts to level ℓ with the same objective. | 2501.04854 |
| θ′/Schrijver-number as a C₇ upper bound | **not** a general Θ upper bound: a 32-vertex Tanner graph has Θ>ϑ′. | Sason 2505.07778 |
| “Distance power” results for C₇ arbitrary powers | not strong powers; collapse to ϑ on fraction graphs. | 2510.16151 + Stage 37 |
| Uniform/lexicographic product results for weighted C₅ | only uniform blow-ups; non-uniform fixed-type still open. | 2608.06573, 2407.02281 |
| Finite prefix / attaining-length regularity | **no universal theorem** possible; arbitrary additive submonoid, arbitrary first attaining length, arbitrary loss exponent. | 2612.24294 |

---

## 6. Repo scan for overlooked additions

- **Stage 37 external library (21 full-text arXiv 2024–2026 papers, `external_literature/LIBRARY_INDEX.md`, retrieved 13 Dec)** — verified: it covers 2612.15316, 2609.26050, 2611.34664, 2506.14654, 2404.16763, 2510.16151, 2604.01386, 2509.14489, 2512.05357, 2607.21517, 2607.27869, 2608.30273, etc. It does **not** contain 2610.20775, 2501.04854, 2608.20287, 2609.03736, 2610.21263, 2612.18146, 2612.24294, 2612.00226, 2611.38525, 2507.09811, 2402.10025, 2602.23520, 2604.18065, 2610.09900, 2502.14165, 2607.25023, 2305.01459, 2505.07778.
- **Step 19 literature scout (`blackboard/literature_round1.md`, 15 Dec)** — covers the public bound table through Kawane, the Yinan Li O_p/EA facts, Vrana/HTS/weighted-pentagon references, and flags `2610.20775` only indirectly. It was written before 15–16 Dec: **NW2026-9a, 2612.24294, 2612.18146, 2612.00226 are new**.
- **Repo mentions of new IDs**: `2610.20775` appears in Stage37 report/new_processes (via 2612.15316, Thm 37-E4) and in `socratic_step21_breakthrough/spectral_synth/refs/` (seat download, 15:11). All other new IDs: `grep -r` over `research docs memory` = 0 hits (and `archive_search` 0 hits; the FTS5 index does not index the Stage 37 `.txt` library anyway).
- **Recent repo additions**: `00_REVIEW/` (8 files) and the Step 21 seat directories were created 15:08–15:15 today. No new literature ledger exists after the Stage 37 library + Step 19 scout. The Step 20 syntheses cite essentially only already-known sources (I found no new 2025–26 import in `01/02/04` or `seat_*`).
- **A useful archive-only fact found while scanning** (not new, but worth pointing at): `research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/01_YINAN_LI_OP_AND_SPECTRUM_INTERPOLATION.md` §3 already contains the exact θ_α(C₇) table (θ at α=0; crosses H_f at α=0.0431; α=2 etc.) and Theorem 37-E4 `O_p^{PSD} ≡ θ_{1+1/p}` — so the θ_α family is not an untested import.
- **Overlooked actionable item in the record**: the non-monotone polynomial/cohomomorphism route opened by Wigderson–Zuiddam §9 (graph spectrum connected; connectedness + a non-monotone polynomial inequality can bound Θ) is named in the survey and Stage 37 new_processes §6.1 (and `reverse_engineering/01` Process IV) but the archive has no C₇ inequality of that kind. No new literature solves it.

---

## 7. URLs actually fetched (all 16 Dec 2026; full ledger + HTTP status in `SOURCES_FETCHED.md`)

- Tao page: https://teorth.github.io/optimizationproblems/constants/9a.html
- arXiv: https://arxiv.org/abs/2612.15316 · 2610.20775 · 2611.34664 · 2609.26050 · 2608.20287 · 2610.09900 · 2501.04854 · 2610.21263 · 2609.03736 · 2612.18146 · 2612.24294 · 2507.09811 · 2510.16151 · 2608.06573 · 2509.24600 · 2512.05357 · 2604.01386 · 2509.14489 · 2404.16763 · 2506.14654 · 2604.18065 · 2602.23520 · 2603.07501 · 2611.38525 · 2502.14165 · 2402.10025 · 2407.02281 · 2609.31223 · 2607.25023 · 2305.01459 · 2505.07778
- Zenodo: https://zenodo.org/records/22972847 · 22727882 · 22727904 · 21867329 · 21867679 · 23599648 · 24562494
- Other: https://hexagonmath.org/2612.00226 (Tomar) · https://github.com/chang233333/entanglement-assisted-zero-error-capacity (README)
- Wigderson–Zuiddam survey: text read from `spectral_synth/refs/wz_survey.txt` (downloaded by another seat; Bull. AMS 63(2) 199–331, 2026).
- arXiv API queries: see `SEARCH_LOG.md`; texts of downloaded PDFs left in wick `/tmp/lit_scout_wick/` (`*.pdf`, `*.txt`).

## 8. What remains / next tests for the lead

- **Nothing in the 2026 literature changes the two-face frontier or the corridor.** Quote it directly.
- The only genuinely new *mechanism* candidates worth a seat are §4.1 (honeycomb → Face II), §4.2 (higher-order Delsarte dual → Face II formulation) and §4.3 (exact-size integer/capacity cuts → finite-d type-LP). §4.4/4.5 are cheap checks, low prior.
- **Literature gaps to keep open, not re-search**: weighted C₅ fixed-type C(C₅,P)=λ(C₅,P) (open); minrank characteristic rise (open); Θ*(C₇) vs ϑ (unevaluated in 2026); Conjecture L / D_±(Z₇^r) (open); n-uniform level-3 SDP for C₇ (no external claim).
- If a future source claims a C₇ sub-θ bound, check first: is it a bound on Θ* (EA) or on some other graph? Does it respect the `W32.3` window `xy ≥ 7`, `y ≤ 7/3`, `y ≤ f(C₅)`? (A classical spectral point below θ would have to sit in the strip.)