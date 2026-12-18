# FIELD SCOUT — HISTORY OF MATHEMATICS + WILDCARD (field-history-wildcard)

**Seat:** field-history-wildcard · **Date:** 2026-12-17 · **Anchor:** dd2e436 (lab tree untracked)
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := ϑ(C₇) = 3.3176672073940954.

**Read:** SEAT_BRIEF; docs/REASSESSMENT_2026-12-17.md; PHASE5_SYNTHESIS; IDEAS.md; WALL_AUTOPSY_DRAFT.md; seat memos fresh-eyes-a/b, cartographer, field-number-theory, field-algebraic-geometry, field-analysis-dynamics, field-information, field-probability, field-tcs-optimization (headers also field-combinatorics, field-topology); phase0/math-historian; phase0/information-theory; socratic_step19 blackboard r4_corner §6.1 + literature_round1 §3; S29-B1; Sason arXiv:2310.19169 (PDF text §2.4, §5); Hu–Tamo–Shayevitz arXiv:1804.05529.
**Tags:** [Proved] [Numerical] [Idea] [Conjecture] [Refuted].

## 0. One screen

| card | shape | one-line claim | status |
|---|---|---|---|
| **FHW-1** Schrijver θ′ | no-go / record correction | θ′(C₇ⁿ)=θⁿ for every n (supermultiplicativity + edge-transitivity), while in general θ′ is NOT a capacity bound (Sason 2024: θ′(G)=4<θ(G)=5.317, α(G⊠G)=20). Remove θ′ from the spectral-point list. | [Proved] |
| **FHW-2** HTS f* LP variation | no-go at f=θ; ratio form | f*(G)=max{Σw: w≥0, Σ_{x∈S}w_x≤f(G[S]) ∀S}. f=θ gives f*≡θ (recorded Prop H). For vertex-transitive G, f*(G)=|V|·min_{S nonempty} f(G[S])/|S|. At n=1: θ*(C₇)=θ, H_f*(C₇)=3.5. The 2018 LP variation (archive: weighted C₅ only) has no C₇ gain at n=1. | [Proved] + [Idea n=2] |
| **FHW-3** WILDCARD: density Hales–Jewett | S | every C₇-code is combinatorial-line-free: αₙ≤c_{n,7}; limsup c_{n,7}^{1/n}<θ would prove Θ<θ. Known DHJ lower families expected to kill it at once. | [Idea] (expected [Refuted]) |
| **FHW-4** co-hom to a gap graph | S / A | a co-homomorphism (Shannon 1956 Thm 3 adjacency-reducing map) C₇ⁿ→G₂₇^k gives Θ≤7^{k/n}. Necessity 0.607105≤k/n<0.616299; first rational candidate (13,8). Kneser targets can never beat θ. | [Idea] |

**Archivist corrections.** (1) REASSESSMENT:20 lists θ′ among "all known spectral points": Schrijver's θ′ is not a spectral point (supermultiplicative but not submultiplicative; Sason 2024 Example 5.24). On C₇ it still equals θⁿ for all n (FHW-1), so the numerical "≥θ" claim stands. (2) "θ′=θ on vertex-transitive graphs" is false in general (Sason's vertex-transitive example has θ′=4<θ=5.317); vertex- AND edge-transitivity gives θ′=θ (Sason Thm 5.14) — this is exactly why the C₇-powers closure is pinned at θⁿ.

## 1. FHW-1 — Schrijver's θ′ is not in the asymptotic spectrum; its C₇ closure is θⁿ for all n [Proved]

**Claim.** θ′(C₇ⁿ)=θⁿ for every n, by edge-transitivity plus supermultiplicativity; but θ′ does not upper-bound Θ in general, so it is not a spectral point.
**Source.** Schrijver 1979 nonnegative theta (Sason arXiv:2310.19169 §2.4 eq (2.42), Thm 5.14, Example 5.24).
**Exact claim.** θ′(G)=max{⟨J,X⟩: X≽0, tr X=1, X_{uv}=0 for uv∈E(G), X≥0}; α(G)≤θ′(G)≤θ(G). If X,Y feasible for θ′(G), θ′(H), then X⊗Y is feasible for θ′(G⊠H): PSD, trace 1, entrywise ≥0, zero on every strong-product edge. Hence θ′(G⊠H)≥θ′(G)θ′(H). C₇ is vertex- and edge-transitive, so θ′(C₇)=θ(C₇) (Schrijver; Sason Thm 5.14); therefore θⁿ=θ′(C₇)ⁿ≤θ′(C₇ⁿ)≤θ(C₇ⁿ)=θⁿ (the last is Lovász multiplicativity). **Counterexample (Sason 2024 Ex. 5.24):** G on {0,1}⁵, adjacent if Hamming distance 1 or 2 (32 vertices): θ′(G)=4<θ(G)=5.317, α(G)=4, α(G⊠G)=20 ⇒ Θ(G)≥√20>4=θ′(G). So θ′ is not a capacity upper bound. 
**Hidden assumption broken.** "Every strengthening of θ is a spectral point." A one-shot bound becomes a capacity bound through submultiplicativity (Fekete), not strength: θ′ is only supermultiplicative. Edge- (not just vertex-) transitivity is what pins θ′=θ.
**Shape.** none (proved no-go, record correction).
**Nearest prior.** REASSESSMENT:20 (misclassification); r4_corner.md:257–284; literature_round1.md:91–125; no archive text contains Sason's counterexample (queries below).
**First test.** No computation: proof. Calibration: C₅ is vertex+edge transitive ⇒ θ′(C₅)=θ(C₅)=√5 (no over-kill). **Tags.** [Proved].

## 2. FHW-2 — The 2018 Hu–Tamo–Shayevitz f* LP variation: at f=θ it is identically θ; on a vertex-transitive graph it is a ratio bound [Proved no-go + new reduction]

**Claim.** f*(G)=max{Σw: w≥0, Σ_{x∈S}w_x≤f(G[S]) ∀S⊆V}. For f=θ, f*≡θ on every graph (archived Prop H). If G is vertex-transitive and f automorphism-invariant, f*(G)=|V|·min_{S nonempty} f(G[S])/|S|. At C₇ (n=1) this gives θ for f=θ and 3.5 for f=H_f — no improvement.
**Source.** Hu–Tamo–Shayevitz SIAM J. Discrete Math. 32 (2018) 2229–2241, arXiv:1804.05529 LP (5)–(6); dual = fractional cover of Körner–Pilotto–Simonyi; HTS's minrk*_F.
**Exact claim.** Always f*≤f. (i) Prop H (r4_corner.md:262–265): if f(H)≥θ(H) on every induced subgraph, then f*(G)≥θ(G); for f=θ the S=V constraint gives ≤, so θ*≡θ. (ii) Averaging (new here): for w feasible, average over Aut(G); the mean is c·1, and for every S, c|S| ≤ average_g f(G[gS]) = f(G[S]). Conversely a constant c is feasible iff c|S|≤f(G[S]) for all S. So f*(G)=|V|·min_S f(G[S])/|S|. (iii) n=1: f=θ gives f*=θ (so min_S θ(C₇[S])/|S|=θ/7, attained S=V; proper induced subgraphs are forests, perfect, θ=α). f=H_f (Haemers): H_f(C₇)/7=3.5/7=1/2; proper induced subgraphs are disjoint unions of paths, perfect so H_f=α; α(P_m)/m≥1/2 ⇒ h*(C₇)=3.5. So no drop.
**Archive status.** The only HTS computation is on weighted pentagons (r4_corner.md:257–284: "HTS cannot separate Θ from ϑ on any weighted pentagon"); minrank* only pre-scouted for frame graphs (literature_round1.md:91–125); no archive value f*(C₇ⁿ).
**Hidden assumption broken.** "The LP variation is stronger than its base f because it sees induced subgraphs": for f=θ it is exactly θ, and on vertex-transitive graphs it is a minimum induced-density ratio bound.
**Shape.** none at n=1 for f=θ,H_f; S conditionally for another f.
**First test.** n=2, f=H_f: compute min_{S nonempty ⊆ C₇²} H_f(C₇²[S])/|S| by oracle/column generation/orbit search; compare θ²/49=0.22463. Value < would be a new finite ratio witness. **Kill:** answer ≥θ²/49; or a proof f≥θ on induced subgraphs implies no improvement. **Calibration:** f=θ collapse holds for every graph incl. C₅ (θ*=√5). **Tags.** [Proved] θ*, averaging, n=1; [Idea] n≥2.

## 3. FHW-3 — WILDCARD (cross-field Ramsey): density Hales–Jewett line-free bound [Idea; expected Refuted]

**Claim.** Every independent set of C₇ⁿ is combinatorial-line-free in [7]ⁿ: in a line take the two points that use consecutive wildcard values i,i+1; they differ by 1 on every wildcard coordinate, i.e. by a vector in {−1,0,1}ⁿ∖{0}, forbidden. Thus α(C₇ⁿ)≤c_{n,7} (the (n,7) density Hales–Jewett number), and Θ(C₇)≤limsup c_{n,7}^{1/n}. The all-n claim is limsup c_{n,7}^{1/n}<θ.
**Source.** Hales–Jewett; Furstenberg–Katznelson density HJ; Polymath DHJ numbers.
**Hidden assumption broken.** "Everything is a level-k relaxation or a spectral point" (WALL_AUTOPSY W5/C): a pure Ramsey/lines obstruction, no entropy/PSD/Fourier.
**Nearest prior.** None: queries "density Hales Jewett Furstenberg multiple recurrence", "Hales Jewett Shannon capacity graph bound" return unrelated hits; no archive use of c_{n,7}.
**First test (cheap, literature).** Polymath-type lower constructions give near-full line-free families (e.g. Moser c′_{n,5}=5^{n−O(√log n)}, arXiv:1002.0374); if they transfer to k=7 then c_{n,7}^{1/n}→7>θ and the card is dead at the literature check (expected). **Kill:** a line-free A⊆[7]ⁿ of size >θⁿ (expected via Behrend/Polymath constructions). **Tags.** [Idea] (expected [Refuted]).

## 4. FHW-4 — Shannon Theorem 3 co-homomorphisms into a gap graph (G₂₇^k): narrow arithmetic window, no small test [Idea]

**Claim.** If there is an injective map φ:V(C₇ⁿ)→V(G₂₇^k) with "x,y nonadjacent in C₇ⁿ ⇒ φ(x),φ(y) nonadjacent in G₂₇^k" (a co-homomorphism; Shannon 1956 Thm 3 adjacency-reducing map), then α(C₇ⁿ)≤α(G₂₇^k), hence Θ(C₇)≤Θ(G₂₇^k)≤7^k (archived Haemers bound); so if k/n<log₇θ=0.616299 then Θ<θ.
**Necessary window.** α(C₇ⁿ)≥3.25884075ⁿ ⇒ 7^k≥α(C₇ⁿ) ⇒ k/n≥log₇(3.25884075)=0.607105. Useful ratios: [0.607105,0.616299). First rationals: (13,8),(18,11),(23,14),(26,16),(28,17). (5,3): 7³=343<367=α(C₇⁵) — impossible. (The θ-monotonicity θ(C₇)^n≤θ(G₂₇^k)=9^k gives only k/n≥log₉θ=0.5458.)
**Kneser targets killed.** A co-hom C₇ⁿ→KG(m,r) would give θ(C₇)^n≤θ(KG(m,r)) (θ is homomorphism-monotone on complements) =α(KG) (Lovász Thm 13) ≥θⁿ: never below θ. This kills the archived math-historian W3 Kneser target; a gap graph is the only target class with room.
**Nearest prior.** phase0/math-historian:37 (W3), 14–18; WALL_AUTOPSY G27 control; no prior instance (queries "co-homomorphism G27 target | homomorphism gap graph C7 G27 | adjacency reducing map G27").
**First test.** No small n by the window. Cheap: SAT/CSP existence for a non-useful small instance (C₇²→G₂₇²) to see whether any co-homs exist; scan calibration-graph list for an H with better ratio so first feasible n is small; use homomorphism-monotone spectral points as necessary cuts. **Kill:** a proof no gap graph meets the criterion or SAT-UNSAT throughout the window. **Calibration:** G₂₇ is exactly the positive control; C₅ untouched. **Tags.** [Idea].

## 5. What old proofs used that current relaxations forgot

1. **Multiplicativity, not strength.** θ′ is stronger one-shot but only supermultiplicative; θ′ fails to bound Θ (Sason). Only a submultiplicative closure becomes a spectral point; for C₇ θ′≡θ all n.
2. **Edge-transitivity / automorphism averaging does exact work** (θ′(C₇)=θ; HTS f* = ratio bound on vertex-transitive graphs).
3. **HTS's dual is the classic fractional cover (Körner–Pilotto–Simonyi), and for f=θ the primal is exactly the Lovász weight (Prop H)** — no new information.
4. **Shannon's adjacency-reducing (homomorphism) method** died with Kneser targets (θ=α there) but has room with a gap graph — the only classical arrow still visibly open (FHW-4).
5. Delsarte / Marton / graph entropy remain at θ or the 3.5 wall; Fekete–Szegő transfinite diameter has no constructible all-n claim (not a card).

## 6. Falsifier I would run first
(1) FHW-2 n=2 f=H_f min-density via averaging formula (one SDP oracle per induced subset, column generation). Expected ≥θ²/49, closing HTS. (2) Then CSP for a co-hom C₇²→G₂₇² (existence-of-object test for FHW-4). FHW-1 and FHW-2 θ* are proof-level no-gos needing no compute.

## 7. Why this is not a re-run
FHW-1: archive misclassifies θ′ as spectral point; no archived text has Sason's counterexample; the all-n θ′(C₇ⁿ)=θⁿ statement is new. FHW-2: first HTS value on any C₇ⁿ (n=1), new vertex-transitive averaging formula, f=θ collapse; no HTS C₇ compute exists. FHW-3: no archive hit for density Hales–Jewett; wildcard stated with its expected kill. FHW-4: new target class (gap graphs), new window, new Kneser impossibility (archived W3 never executed). No closed family re-opened.

## 8. Archive search log (local shim of scripts/archive_search.py, same memory/ARCHIVE_INDEX.sqlite; path literal patched because repo hard-codes /home/callard/shannon)
Queries (72; strongest): "Lovasz theta original proof orthonormal representation umbrella handle"; "Schrijver theta prime nonnegative stable set"; "Haemers bound rank minrank Shannon"; "Marton bound Shannon capacity graph entropy"; "Delsarte linear programming association scheme bound"; "Hoffman ratio bound least eigenvalue"; "Cvetkovic inertia bound independence number"; "Korner graph entropy zero error"; "Kneser graph Borsuk Ulam chromatic Lovasz"; "theta rigidity equality stability complementary slackness"; "Lovasz umbrella orthonormal representation dimension construction"; "Fekete transfinite diameter Chebyshev constant capacity"; "Oler Blichfeldt Minkowski cube packing torus geometry numbers"; "matroid rank polymatroid Shannon capacity"; "communication complexity partition bound rectangle"; "Lee scheme association scheme Delsarte Krawtchouk"; "rate distortion function zero error graph capacity slope"; "density Hales Jewett Furstenberg multiple recurrence"; "Borsuk conjecture Euclidean Ramsey diameter graph"; "index coding broadcast rate side information graph"; "tropical rank matrix independence number"; "Lovasz Schrijver hierarchy stable set theta body level"; "Sherali Adams hierarchy stable set C7"; "Chvatal Gomory rank stable set C7"; "odd cycle inequality Delsarte LP stable set"; "Frankl Wilson Ray-Chaudhuri Wilson intersection theorem C7"; "Hu Tamo Shayevitz linear programming variation Shannon capacity"; "minrank star bound"; "Rosenfeld Shannon capacity upper bound"; "theta-prime value C7 squared 49 vertices SDP"; "nonnegative theta C7 squared"; "tracial Haemers bound"; "co-homomorphism G27 target Shannon adjacency reducing map"; "homomorphism gap graph C7 G27"; "Shannon theorem 3 homomorphism capacity target graph".
Top hits: docs/REASSESSMENT_2026-12-17.md:20; phase0/math-historian/README.md:14–18,37,56–60,71–77,108–115; r4_corner.md:257–284; literature_round1.md:91–125; WALL_AUTOPSY_DRAFT.md:65–86,145; seats/field-analysis-dynamics.md:35–50; seats/field-algebraic-geometry.md:50–77; seats/field-information.md:36–53; seats/field-probability.md:43–69; seats/field-tcs-optimization.md:41–55; phase0/information-theory/README.md:17–35; S29_B_MG_ANTIPODAL_SHEAF.md:24–66.
External (web, not archive): Sason arXiv:2310.19169 §2.4 eq (2.42), Thm 5.14, Ex. 5.24; HTS arXiv:1804.05529 LP (5)–(6), Prop 4–6; arXiv:1002.0374; arXiv:1911.02297 (high-dim Hoffman — screened: 2-uniform reduces to Hoffman, 14.63 at n=2). Screened not cards: Fekete–Szegő; high-dim Hoffman; Cvetković inertia (17 at n=2); Seidel two-graph; matrix rigidity/approx rank; HTS minrk*.

## 9. Fusion / adversarial notes (seat memos read)
- **field-algebraic-geometry (AG-1, AG-2):** AG-1's level-3 type-limit SDP is Face II; FHW-1/2 are Face I closures. Adversarial: AG-2's Φ_Box(C₇²)≤11<θ² has no composition law, exactly HTS f*'s missing thing — don't promote either to an all-n bound.
- **field-information (FI-1, FI-4):** HTS dual is a fractional cover (Körner–Pilotto–Simonyi), same species as FI-4's fractional block Marton; for f=θ it equals θ (Prop H). Fusion: test FI-4's cover against HTS; gain needs non-block-induced covers. Adversarial: iid θ-design (FI-1) satisfies all block faces.
- **field-analysis-dynamics (FS-1):** non-monotone polynomial cohomomorphism is the only route without a new spectral point; my no-gos do not touch it.
- **field-tcs-optimization (FTC-2):** HTS LP variation ≠ Chvátal–Gomory; FHW-2 just says HTS is θ at f=θ. Use the same averaging check for CG on vertex-transitive graphs.
- **field-probability (FP-1, FP-2):** no interaction (nonlinear LC); **cartographer/WALL_AUTOPSY H4**: SDPI/EPI remains unexecuted, no explicit old inequality found here.

## 10. Honest residual
No new bound; corridor untouched. FHW-1/2 are proofs (FHW-2 includes exact n=1 rational values); FHW-3 expected to die at first literature check; FHW-4 has no small test. No numeric SDP was run (local Python has numpy but no scipy/CLARABEL); numbers above are symbolic/hand-exact. One sentence: the old canon does not supply a hidden engine; it supplies two precise closures (θ′, HTS f*) and one narrow homomorphism criterion (gap-graph targets).
