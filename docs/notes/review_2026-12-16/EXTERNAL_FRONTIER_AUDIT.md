# Step 22 external frontier audit — OpenAI + Anthropic, latest 12 months (to 2026-12-15)

**Seat:** external-audit (task-13) · **Date:** 2026-12-16 · **Repo:** wick `/home/callard/shannon` @ `3276242` (no commits, CPU only).
**Operation.** Item-by-item audit of OpenAI and Anthropic paper/model releases, walking 2026-12-15 backwards through 2026, for mechanisms that could transfer to Θ(C₇). Cutoff for "new": the cycle16 anchor — OpenAI through 2026-11-24 (`research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md` + scoreboard), plus the cycle26–28 OpenAI-family sweep, plus Stage 13's only Anthropic assessment (Alpöge Nov-20 RH architecture).
**Unchanged corridor:** `3.2588407547461085 ≤ Θ(C₇) ≤ ϑ(C₇) = 3.3176672073940954`; α(C₇²)=10, α(C₇³)=33.

## 0. Verdict (one screen)

- **NEW since Nov 24 — OpenAI.** Dec 4: 6 papers, family 381, exotic four-spheres (smooth 4D Poincaré conjecture false). Dec 12: 12 papers, families 382–384 — arithmetic tensor geometry + transcendence (8), Diophantine (3), ERH for Dedekind ζ (1). Dec 14: 4 papers, family 385 — Beal, Erdős–Mollin–Walsh, simultaneous adelic comparison, absolute spectral height. Plus model-only Dec 14/15 (GPT-6.3 Astra: Vaught, Whitehead) not in openai/math.
- **NEW — Anthropic/Claude** (only the Nov-20 RH architecture was assessed, Stage 13): Nov 20 RH+GRH and NS blow-up without force; Nov 23 VP≠VNP; Nov 30 lattices; Dec 2 invariant subspace; Dec 7 → Dec 12 → Dec 16 the 41-statement Lean release, proofs, and independent verification; earlier 2026: ζ-zero share 67.25%, 12 Hadamard orders, rank-30/31 elliptic curves, S⁶ complex structure, θ(p_c)=0, FLT, 3D Euler blow-up, 3SUM/APSP, ETH, Aaronson–Ambainis.
- **No new release contains a Shannon-capacity, Delsarte-type coding, or packing upper bound.** All 8 new PDFs grepped: no "Shannon capacity", no "Delsarte"; "Shannon" occurs only as Shannon entropy, "asymptotic spectrum" only as Strassen's *tensor* spectrum, "packing/coding" only as encoding bits. Nothing here decides Θ(C₇).
- **What is importable is methodological** (ranked §3): valuation-weighted rank, Stepanov–Bombieri multiplicity + rank increase, an adelic product-formula ledger, two-error rank stability, effective sum–product, an auxiliary-PDE Fourier method, quadratic-form rank from moments, Hadamard/OA constructions. All are [Idea]; none has been computed here except the cheap sanity observations noted.
- **Do not re-audit** cycle16 / cycle26–28 / Stage-13 territory (§4).

## 1. Chronology 2026 (newest first)

Flag: **AUD** = already audited in repo (cycle16 review, cycle26–28 sweep, or Stage 13); **NEW** = not previously imported; **NEW-A** = Anthropic, not covered by the OpenAI-only review.

| date | who | release (venue) | headline | Θ(C₇) read | flag |
|---|---|---|---|---|---|
| 12-15 | OpenAI (GPT-6.3 Astra) | model output, not in repo | Whitehead conjecture proof | none | NEW, not a paper |
| 12-14 | OpenAI fam.385 | 4 manuscripts (openai/math) | Beal; Erdős–Mollin–Walsh; Simultaneous adelic comparison; Absolute spectral heights | arithmetic tensor geometry | NEW |
| 12-14 | OpenAI (GPT-6.3 Astra) | model output | Vaught conjecture counterexample | none | NEW, not a paper |
| 12-12 | OpenAI fam.382–384 | 12 manuscripts (openai/math) | 8 transcendence (Schanuel, Mumford–Tate, odd ζ, Leopoldt, p-adic Schanuel), 3 Diophantine (abc, Vojta, Zilber–Pink), 1 ERH (Dedekind ζ) | new instruments (§2.2) | **NEW** |
| 12-12 | Anthropic (Alpöge–Claude) | 15 Lean projects, 59 thms | proofs of the 41 statements; 14.58M lines Lean, all checks pass | none direct | **NEW-A** |
| 12-07 | Anthropic (Alpöge) | 41 Lean statements only (alpo.ge) | statements for abc, Vojta, Bombieri–Lang, effective Faltings/Mordell/Roth/Subspace, ERH, Artin, Dedekind, Szpiro, Zilber–Pink, Erdős–Szemerédi, Skolem … | only Erdős–Szemerédi/Roth are combinatorially adjacent | **NEW-A** |
| 12-04 | OpenAI fam.381 | 6 manuscripts (openai/math) | smooth 4D Poincaré false (Khovanov skein lasagna; nonabelian monopoles; Yamabe; connected-sum monoid) | none | **NEW** |
| 12-02 | Anthropic | Lean project (anthropics/formal-math) | invariant-subspace counterexample on ℓ² | none | NEW-A |
| 11-30 | Anthropic | 4 lattice/crypto papers (formal-math) | quasi-polynomial quantum algorithms for integral and module lattices | none | NEW-A |
| 11-24 | OpenAI fam.379–380 | 9 manuscripts + Lean | Euclidean tensor geometry; matrix-multiplication exponent 9/4; strongly polynomial LP; Hirsch false; sunflower | already mined | AUD (cycle16) |
| 11-23 | OpenAI + Anthropic | Lean proofs | VP ≠ VNP | via asymptotic spectrum | AUD (cycle16; Anthropic copy not separately read) |
| 11-20 | Anthropic (Alpöge; Buckmaster–Alpöge) | Lean / papers | RH + GRH for Dirichlet L (17M-line Lean); NS blow-up without force | no (RH architecture tested) | RH AUD (Stage 13); NS NEW |
| 11-06 | Anthropic | paper | Aaronson–Ambainis conjecture | no | NEW-A |
| 10-26 | OpenAI | 3 papers | local smoothing (auxiliary PDE); ETH false; Yang–Mills existence | Fourier method — §3 I6 | in cycle16 scope |
| 10-06 | OpenAI; Anthropic | openai/math launch (722 mss, 372 families); 3SUM/APSP | huge release | already mined | AUD (cycle16+) |
| 09-14 | Anthropic (Buckmaster–Alpöge) | paper | 3D Euler finite-time blow-up with smooth forcing (+Boussinesq, porous media) | none | NEW |
| 09-08 | OpenAI | web + Lean | Navier–Stokes finite-time singularity | none | NEW |
| 09-04 | Anthropic | Lean | computer-checked FLT | none | NEW-A |
| 08-28 | Anthropic | Lean | θ(p_c)=0 in critical percolation, d≥2 | none | NEW-A |
| 08-24 | Anthropic (Alpöge) | manuscript | complex structure on S⁶ (Hopf) | none | NEW-A |
| 08-10…20 | Anthropic | papers | ζ-zero share 41.6%→67.25%; 12 Hadamard orders (668…1964); rank-30/31 elliptic curves | rank-from-moments §3 I7; Hadamard §3 I8 | NEW-A |
| 08-01 | OpenAI | Ten Advances + Lean (`ten-proofs`) | sphere packing; binary/spherical codes; non-sofic groups; Connes; circuit bounds; quantum parallel repetition; CVP; Ehrhart; multicolor Ramsey; extremal numbers | codes → Face II | AUD (cycle16 review; only MetricCodes probed) |
| 07-16…27 | OpenAI; GPT-5.6; Anthropic | papers | cycle double cover; Jacobian counterexample; Dinitz–Garg–Goemans; Crouzeix | low (Crouzeix later F325) | NEW (low) |
| 05-20 | OpenAI | web + arXiv expositions | unit-distance conjecture disproof | none | NEW (low) |
| 02-14 | OpenAI | First Proof submissions | (challenge entries) | none | NEW (low) |

Out of scope (not audited): Google DeepMind, Epoch AI, Axiom, etc.

## 2. What is actually NEW (detail)

### 2.1 OpenAI Dec 4 — family 381 (6 ms): exotic four-spheres
Statements: smooth 4D Poincaré conjecture false; Khovanov skein lasagna module detects exotic 4-spheres (both 1- and 3-handles needed); smoothly knotted 2-sphere with infinite cyclic knot group; polynomial nonabelian monopole degrees ⇒ infinitely many smoothings, Yamabe invariant ≤ −8√2π (one exact); connected-sum monoid not finitely generated, contains a free cyclic submonoid. Instruments: framed skein lasagna modules, sweep operators (rank-two trace identities), monopole degree polynomiality, exact Yamabe bounds. **C7 read: none.** The connected-sum monoid (free cyclic submonoid; disjoint-index sums) is only an analogy to gluing, no invariant of independent sets. Do not import.

### 2.2 OpenAI Dec 12 — families 382–384 (12 ms)
- **382 Transcendence (8):** Arithmetic tensor geometry [lead instrument]; Adelic comparison for tensors and Hodge filtrations; Monodromy and algebraic relations among periods; Schanuel; Mumford–Tate; algebraic independence of odd ζ-values; Leopoldt & Gross–Kuz'min; p-adic Schanuel.
- **383 Diophantine (3):** effective abc; Vojta + strong Bombieri–Lang; effective Zilber–Pink.
- **384 ERH for Dedekind ζ (1):** Stepanov–Bombieri method with a tensor replacing the determinant; Frobenius power at an auxiliary prime q gives multiplicity m for free while retaining a rank increase (base-q digits); arithmetic-tensor-geometry functional H replaces log rank. This is the only *proof architecture* in the new batch that is not a relaxation.
- **Arithmetic tensor geometry (Dec 9–11) in one line:** place tensor legs at points of a plane; a shared index on S costs ½·perimeter(conv S)·log₂ q; for a triangle 3/2·log₂ q. Theorem 1.1: two-error bound (relative norm error α, divisible error β=b/(b+q)) ⇒ `(1−α−β)P(Y)−P(Z) ≤ (α+β)diam(S)log D_Y + Δ(S)log 3`; Cor 1.2: per-copy lower bound n·w(Y)−o(n). A cut (two-point flattening) misses this (Coppersmith–Winograd triple).
- **Adelic comparison (Thm 1.3):** one geometric tensor functional H over Q + for each prime p a Borel law on local (valuation-weighted) tensor functionals P_λ, with `P_λ(T) ≤ H(T)` on the whole support and `Σ_p E[H(T)−P_λ(T)] ≤ λ h_∞(T)` for every integral placed tensor and every λ>0. For a rank-q matrix, H=log q and P=log Σ_j |d_j|_p^{−λ} (Smith factors). The paper develops probes, angular sectors, Bose law for powers, momentum profiles, windows, Witt jets/Frobenius collisions (§§3–15).

### 2.3 OpenAI Dec 14 — family 385 (4 ms)
Beal's conjecture (x^i+y^j=z^k, i,j,k≥3 ⇒ common prime; equal exponents ⇒ new FLT proof; Nagell–Ljunggren, signed Catalan); Erdős–Mollin–Walsh (no three powerful integers in AP; d>n^{1−3/√10}/52; computer-assisted search in pairs of ideal lattices); Simultaneous adelic comparison (frequency-interval measurements); Absolute spectral height inequalities on P¹ (two-layer p-adic/Fontaine A_inf data: valuations c_v and first-order lift derivative d_v, explicit quadratic form b_T(c,d), Σ n_v b₂(c_v,d_v)² < 2h₂(x)−0.8588). Instruments: height inequalities from arithmetic tensor geometry; Newton-cut height inequality; Witt jets. **C7 read: arithmetic tool only.**

### 2.4 Anthropic — what was never in the OpenAI review
- **ζ-zero 67.25% (Aug 10):** Weil quadratic form; positive- and negative-definite subspaces from zeros on/off the line; **an inequality on the rank of a quadratic form from first- and second-moment information**, quadratic form allowed non-diagonal. This is the one late-2026 lemma type with a plausible spectral-bound analogue (§3 I7).
- **41 statements (Dec 7; proofs Dec 12):** abc ×3, Vojta, Bombieri–Lang ×3, effective Faltings ×2, effective Mordell ×2, effective Roth, effective subspace, effective Ridout, effective Shafarevich, ERH, Artin holomorphy, Dedekind, Szpiro ×2, Zilber–Pink ×2, Erdős–Szemerédi, Skolem ×2, polynomial values, four-term equation, Fueter–Pólya ×2, … — arithmetic geometry/number fields, not finite fields. Combinatorially adjacent: Erdős–Szemerédi (effective sum–product; 3-set + h-fold; tower constants), Effective Roth, Effective Subspace, Skolem problem. Verification: all 41 proved; 59 theorems/56 files; 100,327 modules, 14,579,190 lines of Lean; 8 independent checks pass; page last updated 2026-12-16 16:08 UTC.
- Earlier Anthropic: Hadamard constructions for 12 orders (668,…,1964; 668 smallest open since 2005); rank-30/31 elliptic curves; S⁶ complex structure; critical-percolation θ(p_c)=0 (with OpenAI); FLT Lean; 3D Euler blow-up; NS blow-up without force; VP≠VNP; lattices; invariant subspace (copy+micro-perturbation tower → norm-limit operator whose only closed invariant subspaces are {0},ℓ²).

## 3. Top import hypotheses into Θ(C₇), ranked (all [Idea])

Ranking = plausibility of bypassing a named seal × cheapness of the first test. Calibration always means `scripts/calibration_suite.py`: C₅→√5; nonlinear keyed-flat C₅⁴→25; G₂₇→≤7 (< ϑ=9); W32.3 window (if x=f(C₇)<ϑ then y=f(C̄₇)∈(7/x, min(f(C₅),7/3)], f(C₅)∈[√5,5/2]); G1-tight c=√5 forces the triple crossing.

### I1 — Valuation-weighted ("Smith–Haemers") spectral point  [rank 1]
- **Source/technique:** ATG §1–2 + adelic Thm 1.3. Replace rank by `P_λ(T)=log Σ_j |d_j|_p^{−λ}` (Smith factors), interpolating rank_Q (λ→0) to rank_{F_p} (λ→∞); the comparison is P_λ≤H and Σ_p E[H−P_λ]≤λ h_∞.
- **Seal it might bypass:** Face I — "every known spectral point has f(C₇)≥ϑ" and the D1 field-sensitive door (all known finite-field points are *unweighted* ranks = 3.5). A valuation-weighted rank is a genuinely new candidate spectral point, not a mixture/interpolation.
- **First cheap test:** take the C₇ Haemers fitting matrix (and its C₇⊠C₇ blow-up), compute its Smith normal form over Z; form φ_λ = log Σ_j|d_j|_p^{−λ} per copy; scan p∈{2,3,5,7}, λ. Kill if min ≥ 3.3177 or if it fails multiplicativity on C₅.
- **Calibration:** must give √5 on C₅ and ≤7 on G₂₇; check whether the best point lands in the W32.3 window (x≈3.30 needs y∈(2.1212,2.2361]).

### I2 — Stepanov–Bombieri multiplicity + tensor rank increase  [rank 2]
- **Source/technique:** ERH §2, §§9–14. Two linear maps Φ (injective) and Ψ (has kernel) agree on S; nonzero object with vanishing multiplicity m; at Z, Fermat congruence in a Vandermonde determinant gives multiplicity at every p, Frobenius at an auxiliary prime q gives m-th powers for free while keeping q choices (= rank increase); arithmetic tensor geometry H replaces log rank.
- **Seal it might bypass:** "fixed-level SDP / Delsarte type-LP strength-blind (Q-Ψ); polynomial-method CLP/slice-rank and Hasse-derivative multiplicity sealed (G33(a), G37, S43)" — this is an auxiliary-object existence proof, not a relaxation and not a degree bound.
- **First cheap test:** on F₇^d (d=2,3; α=10,33 known) write the smallest Bombieri pair built from the independence relation (1_S * 1_A)|_S=0 (A=adjacency; convolution operators in the Fourier basis). Does a nonzero kernel object exist, and is the resulting inequality strictly stronger than Hoffman/Delsarte? (1 day.)
- **Calibration:** C₅→√5, C₅⁴ nonlinear 25, G₂₇→≤7; if it only reproduces the LP value on all three, kill.

### I3 — Adelic product-formula ledger for spectral values  [rank 3]
- **Source/technique:** adelic Thm 1.3, Cor 2.2, Thm 2.11 (height inequality with Newton cuts), Thm 8.2 (profile theorem), Thm 10.12/13.7 (window capacity; cost = (F(n,r)−β/r)₊); not a geometric mean (mixtures are superadditive, not spectral points) but a budget `Σ loss ≤ λ h_∞`.
- **Seal it might bypass:** the closure of "known necessary conditions live in a relaxation whose limit is ϑ"; a product formula couples an archimedean spectral value and p-adic/Smith data that no single-place relaxation sees.
- **First cheap test:** instantiate the ledger on an integral C₇ fitting matrix: compute h_∞ and the local Smith values; check the inequality is non-vacuous and whether any λ gives an admissibility constraint on (x,y,c) sharper than xy≥7. Try the 2-place version (θ, H_f^{F_7}) first.
- **Calibration:** must reproduce complement-product law; C₅, G₂₇; W32.3 window.

### I4 — Two-error rank stability → quantitative approximate-packing bound  [rank 4]
- **Source/technique:** ATG Thm 1.1 + Cor 1.2: if Y=Z+G+L with Z dyadic, G divisible by 2q, ‖L‖→0, then (1−α−β)P(Y)−P(Z) ≤ …; per-copy `liminf P(Z_n)/n ≥ w(Y)`. A two-error (norm + congruence) rank/price stability theorem.
- **Import:** a near-extremal independent set S⊂C₇^d is an approximate design. If S is near an object of sublinear "wire" cost, the theorem gives a contradiction; could turn the observed OA-like Fourier-mass collapse (P3: wt1 4.9e-2→1.4e-4, wt2 0.747→2.2e-3 for d=2..5) into a quantitative stability statement. Does not by itself decide Θ<ϑ.
- **First cheap test:** compute the flattening/wire defect of the known optima (10,33,108,367) and compare with the theorem's bound; check the bound is non-vacuous on random sets of the same size.
- **Calibration:** C₅→√5; nonlinear C₅⁴; G₂₇.

### I5 — Effective sum–product (Erdős–Szemerédi) as a nonlinear constraint  [rank 5]
- **Source/technique:** Alpöge's Dec-7 `ErdosSzemeredi` statement: for A,B,C in a number field (h-fold version too), |A|^(h−1/(n+1)) ≤ c·max(|hA|,|hA_mult|) with explicit towers; plus Effective Roth/Subspace.
- **Seal it might bypass:** "all known necessary conditions lie in a relaxation of limit ϑ; only MR (non-convex marginal realizability) can separate", and Q-Ψ strength-blindness. A sum/product dichotomy is nonlinear and no LP sees it.
- **First cheap test:** fix F₇^d ≅ F_{7^d}; for the 33-set (d=3) and 367-set (d=5) compute |S+S| and |S·S| (and h-fold); if both are already ≈7^d (random-like), the dichotomy carries nothing → kill in 10 min. Need the *effective finite-field* version; the number-field statement does not literally apply.
- **Nearest prior:** Thm A6.4 (additive energy alone cannot cut the linear cone), BSG/PFR branch NL-1, F159 Kelley–Meka sweep (cycle26) — so only new *effective sum-product* content could help.
- **Calibration:** C₅, C₅⁴ nonlinear, G₂₇, W32.3.

### I6 — Auxiliary-PDE Fourier method (local smoothing)  [rank 6]
- **Source/technique:** OpenAI Oct 26 local smoothing: a novel auxiliary PDE proves Sogge local smoothing in every spatial dimension; yields Kakeya maximal/dimension conjectures and Stein spherical restriction (interior range).
- **Seal it might bypass:** "all 2-point power-spectrum statistics sealed for n≥4 (W21.3)": a multi-scale wave/PDE inequality is structurally not a 2-point statistic.
- **First cheap test:** write the d=1 discrete analogue on Z₇; check it collapses to Parseval and cannot beat 3 on C₇; then d=2,3 against α=10,33, with C₅→√5 as gate. Cheap symbolic/numeric; if the discrete analogue is just Hoffman, kill.
- **Calibration:** C₅, C₅⁴ nonlinear, G₂₇, W32.3.

### I7 — Quadratic-form rank from first/second moments (Anthropic ζ-zero 67.25%)  [rank 7]
- **Source/technique:** Aug-10 Claude proof: Weil quadratic form on a function space, positive-/negative-definite subspaces from zeros on/off the line, then **a rank inequality for a possibly non-diagonal quadratic form from first- and second-moment information**; "treat the entire space, positive and negative definiteness together".
- **Seal it might bypass:** Face II (n-uniform level≥2 SDP) and the inertia-bound failure (cycle23: π₊(I+cA) fails G1/G3 because it does not tensorise). A non-diagonal quadratic-form rank certificate is not a diagonal/inertia relaxation.
- **First cheap test:** formulate the rank-from-moments inequality for C₇² (α=10) in the D₇≀S₂ commutant: a non-diagonal quadratic form whose moment data are the 2-point/3-point statistics; check whether it can beat level-2 and pass C₅² (5) / G₂₇.
- **Calibration:** C₅, C₅⁴ nonlinear, G₂₇, W32.3.

### I8 — Hadamard constructions → OA / keyed-coset constructions (Anthropic, Aug 12)  [rank 8]
- **Source/technique:** 12 new Hadamard orders 668,716,892,1132,1244,1388,1436,1676,1772,1916,1948,1964 (smallest 668 open since 2005); constructions by Alpöge–Voinov–Reynolds-Haertle with Claude.
- **Seal it might bypass:** Branch A's missing construction — keyed-coset OA census gave 105<108 at d=4 and 343<367 at d=5 (negative); the OA blueprint is LP-consistent (Q-Ψ) but no algebraic OA beyond Singleton is known.
- **First cheap test:** extract one construction (difference-set / Williamson / Goethals–Seidel form) and test whether it yields a d=4 keyed-coset set beating 105 or a nonlinear OA of strength ≥2 over Z₇; if it only yields strength-2 binary OAs, kill.
- **Calibration:** d=4 exhaustive best 105; d=5 367; C₅⁴ 25; C₅⁶ 125.

### Lower-confidence pool (not ranked; do not start without a lead)
- **Invariant-subspace tower** (Anthropic Dec 2): copy + micro-perturbation + norm limit → finite levels all splittable but limit unsplittable. Possible use: a limit object from finite approximations. No concrete C7 statement yet.
- **Record-cost / angular-sector decomposition** (adelic §§3–5): `cost of a record = Π(T′)−Π(T)`, additive under sector subdivisions; could define an information-accounting lower bound on recording a membership function. Loose.
- **Witt jets / Frobenius collisions** (§15): higher-order readings from two ordinary readings; possible higher-order spectral data (compare the record's Galois-doubling 16-B1). Loose.
- **Two-layer absolute-height quadratic form** (Dec 14, b_T(c,d)): use valuation + first-order lift derivative as two-layer constraints on Delsarte dual polynomials. Loose.
- **Non-sofic groups / Connes** (Aug 1): "approximate homomorphism vs exact representation" is only a metaphor for MR, not a technique. Do not chase.

## 4. Do-not-redo list

- **Search terms that are empty:** none of the new releases has a Shannon-capacity/Delsarte/coding-bound theorem. Do not re-grep or re-ask for C₇ in these papers.
- **cycle16 (OpenAI through Nov 24), already closed:** F379 Euclidean prices (sweep-cut & single-coordinate clique gates), F107 shared-leg/determinant concavity, F095 hyperbolicity cones, F119 noise-semigroup, F266/F172 character/tensor lifts, F126 PSD rank, F378, F380, ten-proofs Ch.2 moving stabilizer subspaces (D₇≀Sₙ 2-pt/3-pt LS₁⁺, Choi D/d_E), F156–F189, F266, F272–F277, F325, F329.
- **cycle26–28 OpenAI-family sweep, retired:** F088, F091, F101, F110, F113, F116, F157, F159, F161, F169, F175, F176, F179, F182, F186, F196, F229, F234, F262, F265, F272, F273, F276, F294, F298, F299, F300, F325, F326, F329 (see cycle26/27/28 scoreboards). Do not reopen.
- **Stage 13 — Alpöge Nov-20 RH architecture:** the theta-lift chain, Behrend sphere-shells, glued lattices, orthomorphisms, toy-to-target transfer — no-go A1-1..A1-4 recorded; do not redo. (Dec-7 statements and Dec-12 proofs are new but are not the same architecture.)
- **Method-sealed (do not re-instantiate without a structurally new twist):** CLP/slice-rank polynomial methods (G37, S43), Hasse-derivative multiplicity (G33(a)), inertia bound π₊(I+cA) (cycle23 G1/G3 fail), continuous-torus Cohn–Elkies (P25.2a), all 2-point power-spectrum statistics for n≥4 (W21.3), Q-ψ grid except validation, HTS for weighted C₅, the ≥10-day [13,8]₇ DFS, sub-C23 finite trophies.
- **Don't brand "additive energy" new:** prior Thm A6.4, BSG/PFR branch NL-1, F159. Sum–product must be the effective finite-field form to count.
- **Don't re-fetch the Step-21 lit_scout list** (arXiv IDs, Zenodo, Tao's 9a page): it is in `socratic_step21_breakthrough/lit_scout/SOURCES_FETCHED.md`.

## 5. URLs fetched (2026-12-16; web_fetch + curl on wick)

- OpenAI repo: `https://raw.githubusercontent.com/openai/math/main/history.md`, `.../CONTENTS.md`; `https://api.github.com/repos/openai/math/commits`, `...?path=history.md`, `.../contents/preprints`; `https://openai.com/index/ten-advances-in-mathematics/`; `https://raw.githubusercontent.com/openai/ten-proofs/main/README.md`; `https://openai.com/index/navier-stokes-solution/`.
- Dec-2026 PDFs (raw.githubusercontent.com/openai/math/main/preprints/<dir>/paper.pdf): Arithmetic-tensor-geometry-December-11-2026; Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026; Simultaneous-adelic-comparison-and-arithmetic-tensor-geometry-December-14-2026; Absolute-spectral-height-inequalities-on-the-projective-line-December-14-2026; The-abc-conjecture-December-11-2026; The-extended-Riemann-hypothesis-for-Dedekind-zeta-functions-December-11-2026; Beals-conjecture-and-primes-of-order-three-December-14-2026; The-Erdos-Mollin-Walsh-conjecture-and-gaps-in-powerful-progressions-December-14-2026.
- Anthropic/Alpöge: `https://math.mit.edu/~drew/alpoge-anon-claude/index.html`; `https://raw.githubusercontent.com/AndrewVSutherland/alpoge-anon-claude/main/README.md`; `https://alpo.ge/statements_only.tar.gz` (41 Lean statements unpacked); `https://api.github.com/repos/anthropics/formal-math/contents` (+ `/commits`, `README.md`); `https://www.anthropic.com/research/riemann-zeta`; `https://eu.36kr.com/en/p/4095684059431424` (invariant-subspace report).
- Context/chronology: `https://en.wikipedia.org/w/index.php?title=List_of_mathematical_discoveries_made_with_artificial_intelligence&action=raw`; `https://arxiv.org/abs/2610.17090` + `https://arxiv.org/html/2610.17090v1` (Oct-release instrument survey); `https://thenextweb.com/news/navier-stokes-blow-up-without-force-buckmaster-alpoge`; `https://api.github.com/repos/anthropics/formal-math/commits`.
- Zenodo API records: 24519376 (Anatomy of Alpöge–Claude RH), 24985078 (consequences), 24891762 (Nov monthly report), 24900923 (cumulative index), 24168179 (two AI proofs of critical percolation), 24543399 (Aug monthly report), 24553288 (Sep), 24677957 (Oct).
- Not fetched, search-snippet only (not evidence): news items for GPT-6.3 Astra Vaught/Whitehead, Nov/Dec monthly-report leads. 8 arXiv/PDF texts were downloaded to wick `/tmp/extaudit_pdf` and grepped; stray files only in `/tmp`.

*All claims tagged by section as [Idea]; the only [Proved]/[Numerical] items are the quoted repo ground truth (unchanged) and the quoted source theorems. Nothing here is a new bound on Θ(C₇).*
