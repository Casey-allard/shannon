# Round 6 — External 2024–26 literature synthesis for the live leads

**Seat:** external_lit_synth (task-24) · 2026-12-16 ~19:55 ET · anchor `40f205e` · wick, read-only; no commits; CPU only; no jobs left running; n=4 solver PIDs 1034847/1343045 untouched.

**Scope.** 2024–26 literature for the live Round-5 board: tracial/noncommutative independence, operator-system theta, mixed Lovász–Motzkin/theta bodies, moving-subspace/honeycomb, weighted C5/fixed type, LP-sharpened SDP ceilings, exact-size code bounds, 2026 OpenAI/Anthropic. Every URL cited here was fetched this sitting (arXiv abs/API, PDFs text-extracted on wick, GitHub API); unfetched snippets are not used as evidence. Tags: [Proved] = theorem of the cited source; [Numerical] = computed here; [Idea]; [Negative].

## 0. Verdict (one screen)

1. **No 2024–26 paper yields a new Θ(C₇) bound, a counterexample to a live lead, or a theorem closing tracial n=4 / θ-ceiling / mixed-LM / char-7.** No fetched paper treats C₇'s Shannon capacity (2609.01010 mentions a 7-cycle only as a graph example).
2. Newest relevant object: **Li 2026, arXiv:2612.15316** — trace-norm parameter `O(G)` and `O_p(G)` bounding Θ_*(G) via Hermitian fitting matrices. I tested its Prop-9 Hermitian-fitting upper bound on C₇: **min 4.474874 > θ = 3.317667**; C₅ calibration 2.959097 > √5. **No drop** (H1; script+JSON in this dir).
3. **Mghirbi–Douglas 2026, arXiv:2610.20775**: continuum of Rényi spectral points ϑ_α (0≤α≤2) in the entanglement-assisted spectrum; **every ϑ_α dominates ϑ** [Proved in source]; on C5 the family fills [√5,5/2]. ⇒ this family cannot give a sub-θ point (H2); it leaves "is ϑ the least point?" open.
4. **Gay–Jeronimo–Liu 2026, arXiv:2608.20287** Thm 2.1 / Thm 6.4 are **exactly** the scalar-profile and frame-profile (E=std) families already computed in H22-CH-2 (d=2,3 θ-ceiling). No ceiling theorem in source; the only escape they name is deeper *anchor* (moment) depth.
5. **Akhiiarov–Boyvalenkov–Cherkashin–Raigorodskii 2026 (2611.10827, 2609.23869)**: constant-composition channel bounds + transport closure (Schur concavity), in the q-ary Hamming setting. Direct transfer to the weighted pentagon is blocked arithmetically: H(p*)+λ(p*) = .887771 > log√5 = .804719 (H5).
6. **Tseng–Yu 2026, arXiv:2612.18146**: integer-projection ± capacity cuts = our H22-003 exact-size cuts (already valid, no drop d≤8); new ingredient is column generation + rational Farkas certificates (tooling, no new cut).
7. **2026 OpenAI/Anthropic**: nothing new since the Step-22 external audit. GitHub API: `openai/math` last commit b114a05 (2026-12-15 07:37Z = Dec-14 batch); `anthropics/formal-math` last 6bb031d (2026-12-02). Audit conclusion stands: no Shannon/Delsarte theorem; only methodology imports (already tested/closed).

## 1. Fetched sources (all returned 200 this sitting)

Primary (used in hypotheses):
- https://arxiv.org/abs/2612.15316 — Li, *Entanglement-assisted Shannon capacity can be smaller than the Lovász theta function*. O, O_p, Hermitian fitting (Prop 9), complex fractional Haemers (Prop 8), Θ_*<ϑ separation (McLaughlin/Q⁻). Full text: https://arxiv.org/pdf/2612.15316 , https://arxiv.org/html/2612.15316v1
- https://arxiv.org/abs/2610.20775 — Mghirbi–Douglas, *The Lovász number is not alone: a continuum of Rényi points…*. ϑ_α spectral points, all ≥ϑ; C5 [√5,5/2]; open problems incl. "is ϑ the least point?"; https://arxiv.org/pdf/2610.20775
- https://arxiv.org/abs/2608.20287 — Gay–Jeronimo–Liu, *The Honeycomb Framework for Code Bounds*. Thm 2.1 profile-optimized moving-projection; Thm 6.4 frame-profile; §9 anchor-depth hierarchy. https://arxiv.org/pdf/2608.20287
- https://arxiv.org/abs/2611.10827 — Akhiiarov–Boyvalenkov–Cherkashin–Raigorodskii, *Quantum channel bounds for constant-composition codes*. Thm 3.2; Schur concavity; qMS/Horn; https://arxiv.org/pdf/2611.10827
- https://arxiv.org/abs/2609.23869 — same authors, *Envelopes of upper bounds for nonbinary constant-weight and constant-composition codes*. Transport/closure, majorization.
- https://arxiv.org/abs/2612.18146 — Tseng–Yu, *Integer projections and capacity: new upper bounds for binary codes*. A(17,4)≤3272, A(18,4)≤6543, …; rational Farkas certificates; https://arxiv.org/pdf/2612.18146
- https://arxiv.org/abs/2609.01010 — Baek–Vargas, *SOS Certificates for Copositive Matrices via Recursive Identities* (de Klerk–Pasechnik θ^(r) exact at r=α−1; Hoffman–Pereira). https://arxiv.org/pdf/2609.01010
- https://arxiv.org/abs/2603.19901 — Anglès Munné–Huber, *SDP bounds on quantum codes: rational certificates* (heuristic rounding to algebraic; rational infeasibility certificates).
- https://arxiv.org/abs/2610.09900 — Misawa, *Quantizing Delsarte Theory* (quantum association schemes; recovers classical LP for symmetric schemes).
- https://arxiv.org/abs/2604.18065 — Chatzinikolaou–Hoefer–Koutsonikos-Kouloumpis–Paraskevas, *Morita equivalence for quantum graphs* (invariants incl. α, Θ, Haemers, ϑ; full pullbacks).
- https://arxiv.org/abs/2601.18538 — Park–Kim, additivity conditions for zero-error classical capacity of quantum channels (noncommutative graph multiplicativity).
- https://arxiv.org/abs/2611.34040 — Shcherbakov, superactivation of one-shot zero-error quantum capacity (min input dim 3).
- https://arxiv.org/abs/2607.28024 — Spitzer, *Unification of Quantum Graph Properties*; https://arxiv.org/abs/2603.23651 — Spitzer–Nechita, *Quantum Graph Theory by Example*.
- https://arxiv.org/abs/2602.23520 — Simas, *Coordinate-View Confusability Graphs and Matroid Rank Certificates*.
- https://arxiv.org/abs/2507.09811 — Csonka, fractional Haemers of Mycielski; https://arxiv.org/abs/2608.06573 — Sason, lexicographic products.
- https://arxiv.org/abs/2612.24294 — Chen et al., *Shannon Capacity of Finite Graphs: From Finite Codes to Product Laws* (first-k code sizes + ϑ cannot determine Θ).
- https://arxiv.org/abs/2605.13832 — Stempin et al., moment matrices + symmetric extension + Lovász theta (rational SDP infeasibility witness).
- https://arxiv.org/abs/2609.06312 — Carli Silva–Coutinho–Oliveira–Tunçel, k-fold Lovász theta and theta bodies; https://arxiv.org/abs/2608.01716 — signed-graph theta body (abstract via API id_list).
- https://arxiv.org/abs/2601.09685 (quantum graphs of homomorphisms); https://arxiv.org/abs/2505.22519 (connectivity via quantum adjacency operators); https://arxiv.org/abs/2609.02799 (noncommutative majorization); https://arxiv.org/abs/2605.02314 (trace positivity of matrix words); https://arxiv.org/abs/2402.05818 (L-systems & Lovász; large ϑ/c gap); https://arxiv.org/abs/2411.09450 (unified bounds graph powers).
- APIs: https://export.arxiv.org/api/query (many `search_query`/id_list queries; terms in §3); https://api.github.com/repos/openai/math/commits?path=history.md&per_page=5 ; https://api.github.com/repos/anthropics/formal-math/commits?per_page=5 ; https://arxiv.org/html/2610.20775v1 .

Queries (arXiv API, 2024–26 filter): tracial AND independence; tracial packing; tracial AND Shannon capacity; noncommutative graph; quantum independence number; entanglement-assisted AND Shannon capacity; operator system AND (Lovász|independent number|theta); theta body/bodies; Lovasz-Motzkin; k-fold theta; Haemers / fractional Haemers; moving (subspace); honeycomb; weighted Shannon capacity; fixed type AND capacity; Motzkin-Straus; Delsarte AND semidefinite/Lasserre; independence number AND semidefinite; LP-sharpened/SDP ceiling; exact-size codes; asymptotic spectrum.

## 2. Thread-by-thread

### T1 — Tracial / noncommutative independence; operator-system theta
- [Negative] No 2024–26 tracial independence-number or tracial NPA computation. arXiv `all:"tracial" AND all:"independence"` = 48 total hits; the 16 from 2024+ are all operator-algebra; `all:"tracial packing"` 0; `all:"tracial" AND all:"Shannon capacity"` 0 since 2024. The tracial Haemers lineage (Gao–Gribling–Li 2021/22) has no successor.
- New neighbouring objects are all *different* relaxations: Li's O/O_p (entanglement-assisted), Rényi ϑ_α (entanglement-assisted spectrum), Morita equivalence/multiplicativity (2604.18065, 2601.18538, 2611.34040). None computes Tracial_NC(C7⁴) or gives a cheaper dual.
- 2610.09900 quantized Delsarte: conic bounds "recover classical LPs for symmetric association schemes" — C7^d's cyclic scheme is symmetric, so no expected gain there; the genuinely quantum noncommutative Schur-product case is a separate setting.
- Verdict: no shortcut; tracial n=4 solve remains the only direct lever.

### T2 — Mixed Lovász–Motzkin / theta bodies
- [Negative] No 2024–26 "mixed Lovász–Motzkin" paper (`all:"Lovasz-Motzkin"` 0). Nearest: 2609.06312 (k-fold ϑ / k-fold theta bodies; vertex-weighted gauge criteria), 2608.01716 (signed-graph theta body), Motzkin–Straus 2026 (2611.09357 k-uniform; 2609.38779; 2609.01010 copositive SOS).
- No theorem on affineness of θ↦log Θ_mix(θ). Existing falsifier stands: any Θ_lo>3.278704 (or L_NC<3.2787) kills affineness. 2609.01010's θ^(r) exactness is a hierarchy-convergence result, not a mixed-LM statement.
- [Idea] The weighted-theta quadratic-characterization line (Coutinho–Higino, LAWCG26 abstract; not fetched, do not cite as evidence) suggests a possible "quadratic form = weighted theta" identity; no C7 consequence derived.

### T3 — Moving-subspace / honeycomb
- [Proved in source] 2608.20287 Thm 2.1 = profile-optimized representation-graph bound with λ_Ω(w), D_eff(w), (1−s)/(d_E λ_Ω(w) − s)·D_eff(w); Thm 6.4 = frame-profile certificate (matrix-valued transfers) — exactly H22-CH-2's scalar/frame-profile families. Our d=2,3 → θ^d, d=3 2-vertex DNN cert, E=std m=1 39.817, m≥2 random fail are the C7² instances.
- 2611.10827 §7 qMS bound is the constant-composition Hamming analogue. No θ-ceiling theorem in either source. Only escape named: anchor depth = a stable-set moment hierarchy (recovers A₂(n,d)); i.e. nonlinear/moment constraints, consistent with repo.
- No C7 mention; binary Hamming codes throughout.

### T4 — Weighted C5 / fixed-type capacity (Marton)
- [Negative] `all:"weighted Shannon capacity"` = 2 pre-2020 hits only; weighted/fixed-type searches 0. 2024–26 has no weighted-pentagon-capacity literature.
- 2611.10827 + 2609.23869: arbitrary composition r, H_q(r)−B^UC_q(δ;r) jointly concave, Schur concave via permutation transport (Elias–Bassalygo–Levenshtein/ABCR). Machinery is Hamming-distance-specific.
- [Tested, negative] naive transfer to weighted C5: H(p*)=0.7460183049, λ(p*)=0.141752247105, sum 0.88777055 > log√5=0.80471896 → "H+rate Schur-concave" fails; no transfer without a graph-specific transport theorem. Weighted pentagon stays parked.

### T5 — LP-sharpened SDP ceilings / exact-size bounds / rational certificates
- No external "θ-ceiling"/"LP-sharpened" statement. Tools only: 2609.01010 (recursive SOS/copositive θ^(r)), 2603.19901 (rational SDP infeasibility, heuristic rounding), 2610.09900 (quantized Delsarte), 2605.13832 (moment matrix + symmetric extension + ϑ).
- 2612.18146: integer projections (coset pair-count ≥ (M²+r(2^t−r))/2^t, averaged → linear distance-distribution cut) + capacity cuts → A(17,4)≤3272, A(18,4)≤6543, A(19,4)≤13081, …; exact rational Farkas certificates. Same families as H22-003 (no drop d≤8); the new piece is certificate/column-generation tooling.
- 2612.24294: graphs can agree on α₁..α_k and ϑ yet have capacities differing by N^{1/2−ε} ⇒ finite-d exact-size records are consistency checks only, never a capacity proof.

### T6 — 2026 OpenAI/Anthropic
- No new commits since the audit; see §0.7. All thread-relevant items already sit in EXTERNAL_FRONTIER_AUDIT.md (valuation rank I1, Stepanov–Bombieri I2, adelic I3, two-error stability I4, sum–product I5, local smoothing I6, quadratic-form rank I7, Hadamard I8) and were tested in Wave 1.

## 3. Concrete import / falsifier hypotheses

**H1 [Numerical, negative] Li O(G) Hermitian-fitting bound does not beat θ on C7.**
- Source: 2612.15316 Thm 7 (Θ_*≤O), Prop 9. For Hermitian fitting F (F_gg=1, F_gg'=0 for non-adjacent g,g'): O(G) ≤ rank(F)·max_g|F|_gg and O(G) ≤ max_g(|F|^{1/2})_gg·Tr|F|^{1/2}.
- Test (run): minimise both over C7 Hermitian fitting matrices F = I+W (edge weights real after diagonal-unitary gauge). General eq17 min **4.474873734** (ratio 1.3488; r=[0,−.7071,−.7071,0,−1,0,−1]); circulant min 4.817427; eq16 min 7.0. C5 calibration: general min 2.959097 (ratio 1.3233). Files: `o_bound_c7.py`, `o_bound_c7_results.json`.
- Falsifier for the lead: any Hermitian (block) fitting matrix giving <θ would prove Θ<θ via Θ≤Θ_*≤O(G). None found in this family; full O(C7) (S, Q_g) optimisation not attempted.

**H2 [Proved in source → kill] Rényi ϑ_α cannot give a sub-θ spectral point.**
- 2610.20775: every ϑ_α (0≤α≤2) lies in the entanglement-assisted spectrum and dominates ϑ; C5 fills [√5,5/2]. So "ϑ_α(C7)<θ" is already answered NO; no W32.3 window candidate from this family. Their open problem "is ϑ the least point?" = whether any spectral point beats ϑ; for C7 this is Θ_*(C7)=θ(C7) (Θ≤Θ_*≤θ).

**H3 [Idea, cheap] Rationalise the θ-ceiling DNN certificate.**
- Sources: 2603.19901 (rational infeasibility certificates by heuristic rounding of clustered low-rank SDP solutions), 2609.01010 (explicit SOS recursive identities; θ^(r) exact at r=α−1), 2605.13832 (same toolkit in a moment-matrix setting).
- Apply to H22-CH-2: in Q(ζ7) with rational λ (d2: (1/4,1/5,7/20,1/5); d3: (3/5,2/5)), round P,N to Q(ζ7), prove P⪰0 by exact LDL and N≥0 by exact sign. Closes the "exact rational P,N" gap. Falsifier: rational rounding fails; then the d=2 DNN certificate stays numerical (P1/OA(1) ansatz is already SDP-infeasible).

**H4 [Idea] Honeycomb anchor depth = moment-hierarchy escape from the θ-ceiling.**
- Source: 2608.20287 §9: increasing anchor depth localizes the quadratic certificate in a stable-set moment hierarchy and recovers A₂(n,d) at high depth.
- First test for C7²: add a level-1 anchor (2-point moment matrix PSD on A) to the type-LP; check if the optimum drops below θ². Check archive first (Face-II level-3 SDP may already cover it). Falsifier: anchor depth 1 stays θ² → strengthens the ceiling.

**H5 [Tested, negative] Constant-composition Schur concavity does not transfer to weighted C5.**
- Numbers: H(p*)+λ(p*) = .887771 > log√5 = .804719 (see T4). A graph-specific transport theorem would be needed; the Hamming theorem cannot be quoted.

**H6 [Idea] Rank-ratio formulation of char-7 M2 via 2612.15316 Prop 8.**
- H_f^C(G) = inf_{S,Q} max_g rank(S)/rank(Q_g S Q_g) over Hermitian S, projections Q_g with Q_g S Q_g'=0 for nonadjacent g≠g'. M2 = find such (S,Q) on C7² with ratio ≤ 35966/2937 = 12.245829 (H22-026).
- First test: search S in the D7≀S2 commutant of C7² for a ratio <12.25 (equivalently a Hermitian block fitting representation); if found → H_f^C(C7²)≤12.2458 → M2, then check 7-integrality. No external construction (Mycielski 2507.09811, lex products 2608.06573) yields a C7² rep. This is the same target as M2 under a new formulation; not evidence of progress.

**H7 [Context] Finite-d data cannot decide capacity (2612.24294).**
- For every fixed k, connected graphs agree on α₁..α_k and ϑ while capacities differ by N^{1/2−ε}. Guard: do not promote any finite-d exact-size record to a capacity claim.

## 4. Files / disclosure
- `o_bound_c7.py`, `o_bound_c7_results.json` (new this sitting; seed-1 differential evolution, reproducibility only, not a rigorous global optimum).
- No background jobs started; no other seat dirs or shared files modified; no commits. All fetch scratch is in wick `/tmp/ext_lit_synth` (PDFs/text), not in the repo.

