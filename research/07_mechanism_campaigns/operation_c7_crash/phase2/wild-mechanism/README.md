# OPERATION C₇ CRASH — Phase 2 · seat `wild-mechanism` (task-51)

**Date** 2026-12-16 · **Anchor** origin/main `01cd173` · wick CPU only · no commits
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Tags** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. **Read:** PHASE0/1 syntheses + all 8 phase-0 field memos, all 4 phase-1 memos; Phase-2 peers read in full: `bias-mechanism`, `proof-architect3`, `red-team3`, `entropy-mechanism`, `arithmetic-mechanism` (plus `rigidity-mechanism` via PA3/RT3).

## 0. One screen

1. **What this seat adds.** 13 wild fusions (§2), 3 mechanism cards (§3), a fusion/attack note (§4), and three small exact computations (§6): a Galois-orbit census of the 980 optima; the full-Fourier-support and difference-support facts; a false-positive audit of naive log-concavity testing.
2. **Card W1 — the bias phase diagram.** After E1 (`M_all` is max-multiplicative, not multiplicative) the bias object is a one-parameter family of *spectral points* Θ_δ := lim_n (max{|C|^{1/n}: C indep., M_all(C)≥δ}), with Θ = sup_{δ>0} Θ_δ. The closure is the two-obligation lemma BU_δ+BD_δ. d=2: Θ_{.7115} ∈ [3.162, 3.246]; d=3 forbids any uniform BDC with δ>.54596. *The object that would make the problem easy* is a bias-slice point Θ_δ<θ together with its matching inverse theorem.
3. **Card W2 — LC as a universal theorem, not a C₇ fact.** Conjecture: s↦ln m_n^G(s) is concave for **every** graph G and n (on [u₁,.60] for C₇). n=1 is [Proved] for all G (a minimum of affine functions is concave, and positive concave ⇒ log-concave); 64 four-vertex graphs at n=1/2, 1024 five-vertex at n=1, and entropy-mechanism's exact n=2 two-phase Sturm proof (branch-conditional) support it. If LC is a general graph theorem, IT-GAP needs one finite-n analytic inequality (SP) plus a general amplifier — the only cross-field target that does not see C₇. **Audit warning:** naive multistart SLSQP reports false LC violations (K₄).
4. **Card W3 — bias-conditioned entropy gap (the W1×W2 fusion).** Recorded IT-GAP minimisers are strongly biased: M_all = .554958 (n=1,u₁), .591009 (n=2,u₁), .638763 (n=2,.60). Claim: prove Δ_n(s₀)≥c only on the bias slice {M_all(p)≥δ}, where the minimiser lives; this couples the bias level-concentration LP (bias m ⇒ a hyperplane carries ≥.317 of the mass at m=.7115) to the entropy gap. First test small (n=2).
5. **No corridor move.** Honest negatives: at n=2 a top-character hyperplane is an independent line (slicing bound 7·7=49: slice/quotient recursion vacuous); additive-structure/Freiman route dead (|C−C|=225 at n=3, 8575 at n=5); Fourier support is full (48/48) so support-uncertainty is vacuous; the n=1 coincidence θ = adjacency-Hoffman fails at n=2 (Hoffman 14.63 ≫ θ²=11.0069).

## 1. Synthesis matrix — method × closure shape (S/W/D/R), after Phase 1 and E1

| method | closure | Phase-1/2 status | untried composition (this memo) |
|---|---|---|---|
| bias (character) SDP | S (theorem, two obligations) | corrected algebra E1; d3 kills uniform BDC | **W1**: Θ_δ phase diagram, T6 |
| IT-GAP / coupling constant | S | R30-1 proved; LC+SP missing; closest | **W2**: LC as a general graph theorem; **W3** bias-conditioned Δ |
| entropy (Marton λ, Körner) | S | λ exact; no engine | biased-minimiser entropy (W3) |
| θ-SDP / Delsarte LP | S | θ^n tight; bias price curve (smooth) | bias×level-2 (diag is linear); rank×bias |
| θ-rank / Lasserre | D | AG-1 lemma proved; no degree theorem | rank of θ-face max-bias point; τ(3) |
| IDel / D_pc / count vectors | S | n=2 tooth proved; n=3 tooth ≤1 | Galois-orbit e-triple census (§6) |
| R0 identity / ε | R | retired (LP exact, ε=0 achieves θⁿ) | — |
| equivariant homology/Lefschetz | none | 3·1⊕5good⊕6bad; quotient tower Q_g | character law; Lefschetz multiplicative? |
| neighbourhood complex / topology | lower only | Lovász χ≥3 only | — |
| weighted pentagon (type capacity) | S | only proved strict-gap location | corner weights P_K (HR-3) |
| complement W32.3 | constraint | new point must be complement-asymmetric | — |
| local limit / exchangeable window | S | untried | no local constraint (global box): demoted |
| additive combinatorics / uncertainty | S | full Fourier support; no small doubling | **negative at n=3,5** (§6) |
| cube packing / Keller, compression | S | dictionary only; archived dead ends | shift normal form untested [Idea] |
| number theory (Galois, norm, heights) / AG flat ext. | S/R | e-integrality not binding; flat defect non-canonical | **e-triple census** (§6) |
| algebraic geometry / moment cone | R | θ-face is relaxation not equality stage | — |

**Proof-from-another-field wish list.** Analyst: a concavity/interpolation amplifier (W2). Probabilist: a *local* limit — fails because the constraint is global (no window restriction on C−C). Stat-mech: bias phase diagram Θ_δ (W1). Number theorist: cyclotomic integer lattice (arithmetic seat). Topologist: equivariant index (no closure shape). Combinatorialist: compression/shifting (dormant). Information theorist: IT-GAP (W2/W3).

## 2. Thirteen wild fusions (one line + first test; verdict in brackets)

| # | fusion | first test |
|---|---|---|
| W1 | bias SDP × spectral-point theory (Zuiddam): Θ_δ family; Θ=sup_δ Θ_δ | T6: BC_diag at d=3, δ=.54596, all 19 orbits [open] |
| W2 | IT-GAP × negative dependence / Lorentzian polynomials: LC as a general theorem | certified counterexample search for LC on small graphs; proof of LC₂ |
| W3 | bias × IT-GAP: bias-conditioned entropy gap | n=2 min Δ on {M_all≥δ}; bias of minimisers (.555/.591/.639) [Numerical] |
| F4 | bias × D_pc: integer level counts at the blind orbit | already negative at d=3 (bias-mechanism B4) [Refuted] |
| F5 | bias × additive combinatorics: level concentration ⇒ density increment | at n=2 the top-character hyperplane is an independent line: slice bound 7·7=49 [Refuted] |
| F6 | IT-GAP × bias: biased minimiser ⇒ level concentration ⇒ support entropy | no entropy lower bound follows from concentration [Idea] |
| F7 | Lovász/Hoffman equality theory (intriguing sets, perfect codes, Lloyd) | n=1 θ=Hoffman is coincidence; n=2 adjacency-Hoffman=14.63>θ² [Refuted as route] |
| F8 | cube packing / Keller twin pair / Minkowski–Hajós in T₇ⁿ | archived Stage 14/26/36 Keller probes; no α bound [Refuted as new] |
| F9 | Beurling–Selberg / large sieve: dual extremal majorant on the torus | Delsarte dual is already the LP optimum θⁿ; a nonlinear majorant needed [Idea, low] |
| F10 | Fourier uncertainty (Donoho–Stark/Maassen–Uffink) | all 980 optima have full Fourier support 48/48; bound |supp Ŝ|≥4.9 vacuous [Refuted] |
| F11 | equivariant Lefschetz character profile × bias | is there a supermultiplicative character law? L₂: 7(good),0(bad); L₃ four values [Idea] |
| F12 | compression / algebraic shifting (FE-6) | no order on Z₇; no shift preserving box-avoidance known [Idea, dormant] |
| F13 | weighted pentagon corner weights P_K (red-team HR-3) | compute λ(P_K), weighted type-LP at n=2,3 [open] |

## 3. Mechanism cards

### W1 — Bias-slice spectral points Θ_δ and the two-obligation closure (after E1)

**Definitions & proved algebra.** For C⊂Z₇ⁿ independent let M_all(C):=max_{ℓ≠0}|Ŝ_C(ℓ)|/|C| and M_prim(C):=max_{ℓ_i≠0 ∀i}|Ŝ_C(ℓ)|/|C|.
- [Proved; E1, bias-mechanism/proof-architect3/red-team3] M_all(C×D)=max(M_all(C),M_all(D)) (absorbing); M_prim(C×D)=M_prim(C)M_prim(D). Hence {M_all≥δ} is ⊠-product-closed.
- [Proved; Fekete] Θ_δ := lim_n (max{|C|^{1/n}: C⊂Z₇ⁿ indep., M_all(C)≥δ})^{1/n} exists = sup_n, is nonincreasing in δ, ≤θ; and Θ=sup_{δ>0}Θ_δ (M_all(C)>0 for every nonempty C: otherwise 1_C is constant).
- **Closure lemma [Proved].** If ∃δ>0,c>0 with (BU_δ) Θ_δ≤θ−c and (BD_δ) ∀n∀C: M_all(C)<δ ⇒ |C|≤(θ−c)^n, then Θ≤θ−c. (Proof: every C is in one of the two cases, take n-th roots, Fekete.)
- **Warning [Proved].** BU alone is NOT sufficient: Θ=sup_δ Θ_δ can be θ while every Θ_δ<θ (sup not attained at δ>0). Both obligations are needed (matches proof-architect3's C1).

**Data.** d=2: Θ_{.7115}∈[√10, √10.5354]=[3.1623,3.2458] (lower: 980 optima; upper: BC_diag orbit (1,3); unconditional 10.6849^{1/2}=3.2688). d=3: a valid 33-code has M_all=.54596 < θ-face max .7435 at (2,2,3), so any uniform BD threshold must be ≤.54596; top orbit is not stable across d (d2 (1,3), d3 (1,1,3)/(3,1,1)).

**Old no-go broken.** E1 removes 'bias is multiplicative ⇒ powers unbiased ⇒ BDC only at rate θ' (the only stated reason bias was demoted). The 'smooth price curve, not a separator' objection is an objection about the *relaxation*, not about Θ_δ. Bias becomes a *phase diagram* δ↦Θ_δ.
**Nearest prior.** Phase-0 FE-2 magnetic moment; Phase-1 bias-sdp; Stage-26 STABILITY (coordinate bias only); asymptotic spectrum (Zuiddam); Fourier bias in additive combinatorics.
**Path to Θ.** BU_δ+BD_δ at one δ ⇒ Θ≤θ−c; or a bias-conditioned spectral point <θ with its inverse theorem.
**First decisive test.** T6 (red-team3): BC_diag at d=3, δ=.54596 over all 19 orbits. If ≥33 at every orbit, BU at the empirical threshold has no d=3 support. Next: compute Θ_δ^{-1/n} at the next n (BC at d=4 at an observed orbit; observe whether the relative deficit d2 .043 → d3 .0075 stabilises). Also can one show Θ_δ<θ for δ near 1 trivially? (δ=1 forces a subgroup-like code; Γ-arithmetic).
**Kill criterion.** Θ_δ=θ for every δ>0 (biased near-θ sequence); or a rate-θ sequence with M_all→0 (BD false); or T6 ≥33 at all orbits (BU at δ=.546 dead).
**Status.** [Idea]+[Proved algebra]; no all-n BU or BD; two finite-n slices only.

### W2 — LC as a universal graph theorem (the missing amplifier is not C₇-specific)

**Exact claim.** For a finite loopless graph G with adjacency A and n≥1 let m_n^G(s):=min_{p∈Δ(V(G)^n)} p^T(I+sA)^{⊗n} p. **Conjecture LC:** for every G,n, s↦ln m_n^G(s) is concave on [0,1] (C₇ needs only [u₁,1]).
- [Proved] n=1, every G: m_1^G(s)=min_p[p^Tp+2s p^TAp] is a minimum of affine functions of s ⇒ concave; m_1>0 ⇒ ln m_1 concave. This is the only general proof step known.
- [Numerical] all 64 four-vertex graphs at n=2 and 1024 five-vertex at n=1 (entropy-mechanism); 64 four-vertex + 15 random five-vertex at n=2; C₇ n≤4 on [u₁,.62]; C₇ n=5 (T7, 6-point grid, no kill); K₄ has m₂=(1+3s)²/16 (grid to 1e−12) which is log-linear. entropy-mechanism proved **n=2 LC exactly on the two-phase rational KKT branch** (phase boundary s*=.56354618; exact Sturm, conditional on global optimality: DNN gap 2.4e−3).
- **Caution from my own experiment.** A multistart SLSQP scan of random 4-vertex graphs n=2 at s∈[.05,3] reported 10/25 LC 'violations'; the K₄ 'violation' disappeared at the exact value (1+3s)²/16. The earlier SLSQP runs had found non-global local minima. The 63-graph evidence is a point on a coarse grid at local minimisers; a certified (global) re-audit is needed. It is also possible LC holds on [0,1] but not on all of [0,∞) (K₄: m₂→1/4 as s→∞ after m₂(1)=1).

**Closure theorem [Proved conditional; combines itgap-proof (P3) + the valid entropy–slope floor].** Let Δ_n(s):=min_{p∈argmin m_n(s)}(H(p)+ln m_n(s))/n, F_s(x)=h₂(x)+x ln(2s). If (SP) ∃s₀∈(u₁,1),c>0: ∀n Δ_n(s₀)≥c, and LC holds for C₇ on [u₁,1], then Λ_n(s)/s is nonincreasing in s, Λ_n(s₀)≥F_{s₀}^{−1}(c), and
  Θ ≤ θ·exp(−(1−u₁/s₀)·F_{s₀}^{−1}(c)) < θ.
(No interval IT-GAP is needed; this is the repaired Phase-2 form of the Phase-0 single-point IT-GAP idea.)
**Old no-go broken.** 'Single-point IT-GAP does not imply CC-1 because Λ_n has no monotonicity' is exactly what LC supplies. Crucially the missing lemma is a statement about *all graphs* (a negative-dependence / Lorentzian / log-concavity theorem), not a C₇-specific computation.
**Nearest prior.** itgap-proof (P1–P3, 63-graph scan); R30-1 identity; Chudnovsky–Seymour (independence polynomials of claw-free graphs are real-rooted); Brändén–Huh Lorentzian polynomials; Lee–Yang/negative dependence.
**First decisive test.** (i) Certified global LC counterexample search on small graphs (use exact QP or interval bounds; naive SLSQP is unreliable). (ii) Prove LC₂ (49 variables; note fixed-p log f_p is not concave at the minimiser, so an envelope/KKT argument is required). (iii) Try a general proof: is a symmetric exchangeable minimiser forced? is m_n^G the partition function of a 'negative-dependence' measure in s?
**Kill criterion.** Any G,n,s with (ln m_n^G)''>0 (then LC is C₇-specific and the general theorem route is dead); or a counterexample for C₇ at n=5.
**Status.** [Conjecture] (LC), [Proved] (n=1; conditional closure), [Numerical] (support).

### W3 — Bias-conditioned entropy gap (the W1×W2 fusion)

**Exact claim.** ∃δ>0, s₀∈(u₁,.60), c>0: for every n and every minimiser p of m_n(s₀), M_all(p)≥δ and Δ_n(s₀)≥c.
- [Numerical, proof-architect3] minimiser biases: M_all=.554958 (n=1,u₁), .591009 (n=2,u₁), .638763 (n=2,.60) — the IT-GAP minimisers are not the unbiased/translation-averaged θ-face points. [Numerical] Δ_n(s)≥.1815 for n≤4, s≤.60 (itgap-proof).
- **Why a fusion.** bias m ⇒ hyperplane mass ≥.317 (level-concentration LP, bias-mechanism §1.2) gives a level parametrisation p(x)=q_{ℓ·x}g(x); one may hope to prove the entropy gap on that slice (a 7-level problem times (n−1) fibre variables) — the phase-0 IT-GAP was only ever measured at biased laws, and its unconditional form (over all p with the same m) may be false/empty (minimisers are the only place it is defined).
**Old no-go broken.** 'IT-GAP needs the global minimiser over all of Δ(Z₇ⁿ)' — the recorded minimisers are biased, so a bias-conditioned statement is an equivalent, smaller target. (Version of proof-architect3 F1.)
**Nearest prior.** itgap-proof; bias-mechanism B1/B5; proof-architect3 F1.
**First decisive test.** (a) compute M_all of minimisers at n=3,4 and the bias-slice minimum of Δ: min{Δ_n(p): p minimises m_n(s₀), M_all(p)≤δ}; (b) test whether the level-concentration inequality plus entropy gives any lower bound on H(p) at the minimiser (likely no: concentration lowers entropy); (c) n=2 is a 49-variable problem — try an SOS certificate on the bias slice.
**Kill criterion.** a minimiser with M_all→0; or Δ_n≤.18 at n=3,4 (already ruled out numerically for n≤4); or the bias slice does not reduce the problem.
**Status.** [Idea]+[Numerical] (biases); same target as entropy-mechanism EM-4 and proof-architect3 F1 (attribution). entropy-mechanism found 4 valid n=2 KKT points, all with bias .64–.79 (tiny sample); no low-bias low-Δ KKT point found. Not a closure yet.

## 4. Fusion / adversarial-attack note (peer memos read: bias-mechanism, proof-architect3, red-team3, entropy-mechanism, arithmetic-mechanism; rigidity-mechanism via PA3/RT3)

- **Adopted corrections.** (i) E1: I had drafted W1 on the Phase-1 'M_all multiplicative' statement; the corrected law is M_all(C×D)=max(M_all(C),M_all(D)). This is decisive for W1: it makes {M_all≥δ} product-closed and Θ_δ a Fekete limit (and voids the Phase-1 objection to bias). (ii) d=3 bias data (.54596 valid 33-code; θ-face .7435 at (2,2,3)) force δ≤.546 in T6. (iii) tolerance caveat: 'θ-face max .50054' is a θ²−1e−7 slice value (exact θ² gives .50000). (iv) IT-GAP P1–P3 + slope floor from itgap-proof/PA3/entropy; I did not re-derive F_s. (v) entropy-mechanism's Var−E=+.01622 shows fixed-p LC fails at the minimiser — LC is an envelope-response theorem. (vi) arithmetic-mechanism: D_pc is supermultiplicative (L_pc exists); every scalar/conv(T) relaxation is θ-tight at n=3; their earlier 'n=3 infeasible' was a bug (withdrawn).
- **Fusion with entropy-mechanism (EM-2 = my W2).** Their exact n=2 LC on the two-phase rational branch (s*=.563546, Sturm; conditional on global optimality: DNN gap 2.4e−3), the proof of n=1 LC for every graph, the 64 4-vertex + 1024 5-vertex n=1 and 64+15 n=2 checks, and their 'LC only on [u1,.60]' point all upgrade W2; my W2 adds the all-graphs conjecture framing and asks whether LC is a general theorem (negative-dependence/Lorentzian).
- **Attacks on entropy-mechanism.** (a) LC evidence is local/branchy; after my SLSQP false-positive episode, 'no violation on a grid at local minimisers' is weak. (b) n=2 LC is branch-conditional — the global-optimality certificate (DNN fails, t*=2.4e−3) is a real gap. (c) LC at the phase boundary s* (support switch) is exactly where a proof is hardest. (d) Their 'LC = no first-order transition' phrasing is wrong (they corrected it): LC allows downward jumps of Λ; the condition is sΛ′≤Λ. (e) The all-graphs framing is missing: their tests are 'many graphs' but the conjecture is stated C7-specific; making it a general theorem opens the only cross-field amplifier proof.
- **Attacks on proof-architect3 C2.** (a) LC evidence is local grid; (b) for n≥2 p^T W_s^{⊗n}p is degree n in s, so the n=1 'min of affine' proof does not extend; (c) the 63-/64-graph scan is n=2 only and uses local minimisers; (d) LC is needed only on [u1,.60] (entropy-mechanism), not [0,1]. Conversely: if W2's general LC holds, IT-GAP's missing amplifier disappears.
- **Attack on the two-obligation lemma (C1/B1).** It is right as stated; note explicitly '∃δ Θ_δ<θ' alone is NOT a closure (Θ=sup_δ Θ_δ can be θ with all Θ_δ<θ). T6's failure at δ=.546 kills only that δ.
- **Attack on red-team3 HR-1 (re-open bias inverse theorem after E1).** Agree with re-opening, but d=3 data make a uniform BDC unlikely: a 33-code has bias .546 while all-orbit BC needs δ>.7435 at ε≈.11. The only live bias closure is the rate-relative two-obligation one (W1); T6 is its cheap test.
- **Attack on bias-mechanism B5 (level-set condensation/density increment).** My line-structure computation confirms the block: at n=2 the top-character hyperplane is an independent line (kernel of ℓ=(1,3) has direction (3,−1)), so the slice bound |C|≤Σα(H_a)=49 is vacuous; concentration cannot start an induction at n=2.
- **Attacks on arithmetic-mechanism.** (a) L_pc is supermultiplicative only, so L_pc<θ is the only closure and is as hard as Θ<θ (their own bet L_pc=θ concedes that). (b) The e-triple census (M=10) does not restrict M=36 (different size); descriptive, not a cut. (c) D_pc(7,3)∈[33,36] open; CP-SAT over 57 orbit variables is the decisive next computation. (d) arithmetic×bias remains untried (their §4).
- **Fusion proposals.** (F1) all-graph LC (W2) + SP: the cleanest amplifier; (F2) T6 + Θ_δ diagram; (F3) bias-conditioned Δ on the KKT locus (W3/EM-4); (F4) use entropy-mechanism's n=2 rational branch as the finite certificate in PA3's amplification normal form with P1 as amplifier; (F5) λ-slice entropy: the minimiser has a 5-level KKT a_x-profile (entropy §1) — is there an inequality forcing its entropy ≥c?

## 5. If I could make one bet

I would bet the first corridor move is an *amplifier*, not a new finite invariant: a concavity/interpolation statement about a one-parameter family (LC-type for the thermal curve m_n(s), or its entropy-gap shadow) that is provable by a general graph theorem (negative dependence / Lorentzian / log-concavity). My second choice is the corrected bias phase diagram: after E1, Θ_δ is a genuine spectral point and the two-obligation closure is exact, but the d=3 data say any uniform BDC threshold must fall below .546 and T6 may kill the empirical-threshold slice. I would spend the next hour on (i) an all-graph LC attack (and the n=2 global-optimality certificate it relies on), (ii) T6, (iii) the entropy-mechanism finite n=2 certificate + P1. I would not bet on a new finite-n relaxation, on topology, or on the local-limit method (the box constraint is global).

## 6. Small exact computations and honest negatives

- **Galois-orbit census (new).** For all 980 d=2 optima and each of the 8 projective character orbits, the Galois triple of |Ŝ(ξ)|² has integer elementary symmetric functions (e₁,e₂,e₃). Values per orbit: (1,0) 1 value; (1,1)/(1,6) 4 (counts 490/196/196/98); (1,2),(1,3),(1,4),(1,5) 11 each (orbit (1,3): nine values ×98, two ×49). E.g. orbit (1,3): e-triples include (55,222,29),(55,306,449),(27,152,197),(20,47,29),(34,40,8); e₃=1 occurs. This is descriptive arithmetic structure at M=10 (a new census; not a cut for M=36, where the admissible e-triples are a different finite set).
- **Full Fourier support.** All 980 d=2 optima have |supp Ŝ|=48 (all nonzero characters). Min nonzero |Ŝ|² ∈ {0.1351, 0.2547, 0.0188} for the three classes (392/392/196). Difference support |C−C|: 29–33 at n=2; 225/343 at n=3 (33-code); 8575/16807 at n=5 (367-code) ⇒ no small-doubling / Freiman structure, no sparsity uncertainty.
- **Top-character hyperplane is an independent line at n=2.** For ℓ=(1,3) the kernel line is independent (7 points pairwise non-adjacent); top-fibre counts are [4,3,2,1,0,0,0]. So the naive fibre/slice recursion gives 7·α(line)=49 — vacuous.
- **The n=1 Hoffman coincidence.** θ(C₇)=Hoffman(adjacency C₇) exactly; but for C₇² adjacency-Hoffman is 49·3.4058/(8+3.4058)=14.63 ≫ θ²=11.0069; the θ-optimal matrix is a tensor of the 1D Delsarte matrix, not adjacency. Any 'Hoffman equality / intriguing set' reading must use the Delsarte matrix, where equality is impossible (θ irrational).
- **Corrections/retractions in my own reasoning:** (a) I initially used M_all multiplicative (Phase-1 error, corrected by E1); (b) my first LC scan (SLSQP, 6 restarts) reported 10/25 random 4-vertex-graph violations and a K₄ violation at s=.4 — all local-minimum artifacts; the exact K₄ value is m₂=(1+3s)²/16; (c) 'bias × product' dilution argument void.

## 7. Files, repro, honesty

- No new scripts were committed; computations ran on wick via `.venv/bin/python -B` (CUDA_VISIBLE_DEVICES=''): Galois-orbit census (read 980_optima.txt), Fourier-support census, difference-support census (c7_d3_chiral_best.json, d5_chiral_367_champion.json), K₄/random LC checks.
- Reproduce: read `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/980_optima.txt` (each line: 10 points as x*7+y); Fourier census and e-triple arithmetic are self-contained. Everything else cites Phase-1/2 seat files.
- Honest negatives: no new spectral point, no corridor move, no proof of LC; W3 untested at n≥3; W1 has no all-n BU or BD; my Galois filter is a suggestion, not evaluated against D_pc(7,3).
