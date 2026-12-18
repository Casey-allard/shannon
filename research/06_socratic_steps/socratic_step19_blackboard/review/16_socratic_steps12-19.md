# Digest 16 — Socratic Steps 12–18 and Step 19 (blackboard rounds 1–8)

Reader partition: `research/06_socratic_steps/socratic_step12_triad`, `socratic_step13_theta_lin`, `socratic_step14_triad`,
`socratic_step15_thm14_1_proof`, `socratic_step16_triad`, `socratic_step17_theta_tr_c7`,
`socratic_step18_c7_head_to_head`, and `socratic_step19_blackboard/` (all except `review/`).

Layout of this file (written incrementally, so the order is: chronological account first, consolidated
sections last):

- Part A — Steps 12–18: chronological account with per-step results, kills, open threads.
- Part B — Step 19 rounds 1–8: chronological account, then an adversarial proof audit of each headline result.
- Part C — Consolidated sections 1, 3, 4, 5, 6, 7, 8 of the review brief (coverage; results that stand;
  mechanisms and how they ended; open threads; later-document errors; ideas worth a second look; objects on disk).

Status words are the source's own unless I say "my reading".

---------------------------------------------------------------------------------------------------

# PART A — SOCRATIC STEPS 12–18 (section 2 of the brief, chronological)

All seven steps report the certified corridor as UNCHANGED (3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇)).
Every report in Steps 12–18 is written in a promotional register ("LANDMARK", "breakthrough", "permanently
sealed"); the tier tags below are the source's bracketed tags, not my endorsement. None of the proofs is
written out at paper length in these reports: "PROVED — 3 LINES" means a few-line sketch in the report plus a
numerical verifier script. I did not re-derive them.

Notation used throughout these steps: ϑ₇ = ϑ(C₇) = 3.3177; ϑ̄₇ = ϑ(C̄₇) = 2.1099; u₁ = 0.8019377358,
u₂ = 0.3568958679 (Lovász Fourier weights, 1+2u₁+2u₂ = ϑ₇); Core = frequencies in {0,±1,±2}ⁿ (no ±3);
F₀ʳ = 1 + Σ_Core(V_S) for a 2r-column cut; β₀ = 0.554958; "Gate G1" = must not kill C₅ powers;
"C23" = the d=700 lower-bound checkpoint 3.2588407547; Θ_lin = capacity restricted to F₇-linear codes;
α_tr / Θ_tr = tracial (non-commuting projection) relaxation.

## Step 12 — triad (file: `socratic_step12_triad/STEP12_TRIAD_SYNTHESIS.md`; 1 md, 41 py, 4 cpp, 16 json)

Question: three parallel tracks. A: characteristic-0 / non-circulant rank ("W10") lower bounds on C̄₇*ⁿ / C₅*ⁿ
and "Theorem 11.1" Fourier-dual tracial projections. B: is Θ_lin(C₇) < ϑ(C₇) (all-r proof via cuts of
3-block linear codes and "Edmonds" basis minimisation). C: exact α of the quotient graph Z4_H150_152_4D
(decides whether two B₅ symmetry classes in d=5 can exceed 367) and 6D multi-frame/quasicrystal primals.

Outcomes (source tags in brackets):
- Core-Sum identity (Track A; "verified to 4.44e-15 across 45 bases", i.e. numerical verification of an
  identity said to be exact): for every edge-free linear H = ker P ≤ F₇^d with dual V,
  |H| = ϑ₇^d / (1 + Σ_Core(V)), Σ_Core(V) = Σ_{ξ∈V∩{0,±1,±2}^d∖0} u₁^{w₁(ξ)} u₂^{w₂(ξ)}.
  Equivalence stated: Θ_lin(C₇) < ϑ(C₇) ⇔ ∃c>0 with Σ_Core(H^⊥) ≥ e^{cd} − 1 for all edge-free H.
- Theorem B5 (Parseval/Rényi-2 hole bound, "1-line Cauchy–Schwarz"): |Z(S)|/7ʳ ≤ R₂/(1+R₂). "Two-pole"
  picture (flat/low-R₂ "Dual-Bohr" pole Y6_neg with ϑ′/F₀⁶ = 0.4573; spiked/high-R₂ coloop pole). Empirical
  Spearman(R₂,|Z|)=+0.9488.
- Theorem B4 [verified 2.01e-15]: |L|·α_tr(Γ/L) ≤ α_tr(Γ) (quotient lifting); kills two Stage-40
  Lovász-saturating 3D orbits: α_tr(C₇³/span(k)) ≤ 35.2437/7 = 5.03481 < 5.21675.
- Theorem A1 [PROVED + SYMPY]: n=2 C*-algebra kill on the face Z₀(C₇²) via Halmos two-projection theorem.
  n=3 tracial kill by explicit Farkas dual; at n=4 the orbit (1,1,1,3) crosses (β₀/u₁³ = 1.0760 > 1), 16
  orbits / 1,576 modes survive — "refuting Z₀-face pruning as an all-n bound".
- Theorem A2 [PROVED + EXACT SYMPY] ("landmark"): border-minrank collapse — explicit rank-2 real 5×5
  family M(ε) and matching 7×7 family give, for every odd cycle and every n,
  border-minrk_ℝ(C̄_{2k+1}^{*n}) = border fractional Haemers over ℂ = 2ⁿ = α(C̄_{2k+1}^{*n}). Consequence
  stated: border-rank / projective-closure / unregularised continuous approaches to "W10" are sealed; only
  affine (pole-excluding) Nullstellensatz or compact Hermitian ξ_f survive.
- Char-2 record [INDEPENDENTLY VERIFIED, 0 violations on 6,561 points]: F₁₆ fitting value 365 on C₅^{*8}
  and C̄₇^{*8}: Θ(C̄₇^{*8}) ≤ H_f^{F₁₆}(C̄₇^{*8}) ≤ 365 < 392.755 = ϑ(C̄₇^{*8}); rate 2.090675; "Ψ^{F₁₆}(C₇) ≥
  3.348200". Witness `track_a/c5_star8_f16_witness.json`. (NB: this is the OR-/co-normal power "*", not ⊠.)
- Track B theorems [PROVED]: B0 (cut subset-invariance and monotonicity), B1 (shortened-subcode
  factorisation), B2 (min-B_W primal–dual frontier, verified 1.09e-10), B3 (Cauchy–Davenport rigidity, 16,416
  exhaustive cases: no edge-free rank-1 shear H₅^{⊕t}+u ṽᵀ with ≥6 coupled blocks).
  Edmonds minimisation collapses all six Stage-41 extremisers (e.g. th_219: 0.8835→0.64658). Adversarial MCMC
  finds [10,6]₇ witnesses with no BUT/[1,1,3] subcode — "refuting" the naive pivot-to-BUT proof.
  "LU_share" decays as (F₀/7)ʳ = 19.818^{-t}: L_U-localised analytic duals vanish for r ≥ 12.
- Track C: α(Z4_H150_152_4D) ≤ 28 by a 3-line argument (beats Stage 23's ≤29); 42/52 orbits closed < 27;
  6D multi-frame code 1,099 (> 33² = 1,089, ≪ 1,198 = C23⁶ target); "5D domain-wall penalty" for frame
  unions; Theorem C-QC1: unimodular irrational Hajós shears lock periodic MIS to 3^d; cubic Meyer sets from
  ℤ[2cos 2π/7] cap at 3.5·0.569654 = 1.9938.

How it ended: nothing decides Θ vs ϑ. Border-rank route proved impossible (A2). Z₀-face pruning refuted at
n=4. High ϑ′ on 2-block quotients shown to be an integrality-gap mirage (α(G(M_Opus)) = 4).

## Step 13 — `socratic_step13_theta_lin/STEP13_REPORT.md` (1 md, 8 py)

Question: can restricting Schrijver's dual to zero-±3 ("Core-only") frequencies still prove
Θ_lin(C₇) < ϑ(C₇)?
- Theorems 13.1–13.4 [each "PROVED — 3 LINES", verified < 1e-10]: Core-minimax bound; exact K=2 and K=1
  box-capped Core-L¹ dualities, ϑ′(G_S) ≤ F₀ʳ − min_g Σ_Core w(ξ)|ĝ(ξ)| over g ≥ 0 supported on {0}∪Z(S),
  g(0)=1; Core-subtraction form; soft-tile obstruction.
- Scaling table r = 2..8 (up to 5,764,801 vertices): K=2 Core-only bound captures "87%–100%" of the full
  Schrijver gap and stays below F₀ʳ on all tested benchmarks (numerical).
- Stated remaining bottleneck (open, one harmonic-analysis inequality): for every edge-free 3-block code
  there is a full-rank cut S with Σ_Core w|ĝ| ≥ (1−γʳ)F₀ʳ for all admissible g.
- Parked threads recorded: final 10/52 orbits of Z4; post-A2 affine char-0 bounds.

## Step 14 — `socratic_step14_triad/STEP14_TRIAD_SYNTHESIS.md` (1 md, 36 py, 2 cpp, 13 json, 3 txt)

- Theorem 14.1 [proved, verified r=2..8]: one-sided Huber-L² duality; ϑ′(G_S) ≤ 1 + sqrt((F₀ʳ−1)·V⁺_{L²}(S));
  tensor-multiplicative on M_{H5}^{⊕t} (1+V = 2.131706^t). Track 3 "proved" that Thm 13.2 and 14.1 lift to all
  non-commuting tracial projections on linear quotients.
- Refuted in this step: adversarial L²/L⁴ Hölder route (single-mode L⁴ spiking); unconstrained Thm 13.4
  tiling route; operator-norm capping 0 ⪯ Q(ξ) ⪯ 2w(ξ)I (fails Gate G1: 72/80 Core modes of keyed-flat C₅⁴
  violate it). On the full C₇ⁿ, the product Lovász matrix has Core-L¹ = 0, so Thm 13.2/14.1 collapse to ϑ₇ⁿ
  without {0,1} integrality — i.e. these linear-quotient duals say nothing about nonlinear codes.
- High-R₂ 6D Dual-Bohr primal hypothesis falsified (Spearman(R₂, MIS) = −0.43 on 17 [12,6] codes).
- Z4 graph: 28.75 = 115/4 is exact for Las₁ + RLT + 760 vertex-RLT + 400 Schrijver cuts + 69 subgraph cuts
  (a "global torus barrier"); 47/52 orbits closed.
- Track 3: Thm 14-3A.1 closed-form Chebyshev error for "Thm 10.5" rational SOS (needs level growing
  Ω(n·3ⁿ) on G₂₇ⁿ); Thm 14-3A.2 Krein–Schur product decomposition giving α(C₅⊠G₂₇) ≤ 14 < 15.65 = 7√5 by a
  5×5 SDP; Thm 14-3A.3 "C₇ symmetric inertia wall" (p=3 ⇒ q ≥ 2); Thm 14-3B.1/2: scalar compactness + PSD +
  all 2-point clique bounds fail the G₂₇ positive control (ϑ_clq(G₂₇) = 9.000); any affine char-0
  Nullstellensatz beating 365^{n/8} needs an even-integer certificate 2^m ∈ I_r(M(X)).

## Step 15 — `socratic_step15_thm14_1_proof/STEP15_REPORT.md` (1 md, 11 py, 4 json)

- Theorem 15.1 (scale-free Huber identity; E_neg); Theorem 15.2 (variable-k cut duality, exact k-variable
  polynomial identity, near-optimal C₇^{⊠k} Schrijver primal ν_{I_k}); Theorem 15.3 (shifted-block R₂
  contraction ≤ 0.91587218 and Cauchy–Davenport hole partition for DenseV shears). All tagged
  [PROVED + INDEPENDENTLY VERIFIED].
- Six "kills": signed μ (E_sgn) useless; low-degree dual ansatzes fail at r=6; un-Edmondsed 2-block cuts lose
  rate (E_neg → 1); unweighted Bochner Core-cliques give exactly Lovász; layer-0-only and block-separable
  duals on DenseV; 1-block Cauchy–Davenport + Hausdorff–Young bottoms out at 3.31767 = ϑ₇.
- **Correction made later (Step 16, Thm 16-B2 / Kill 16-1D):** STEP15_REPORT line 22's lower bound
  ϑ̄ᵏ ≤ α_tr(G_S) is FALSE at k=1 (C₅: 2 < √5; C₇: α_tr(C̄₇) < ϑ̄₇). Correct chain: ϑ̄ᵏ ≤ ϑ′(G_S) ≤ ϑ̄ᵏe^{εn},
  and 2ᵏ ≤ α_tr(C̄_q^{⊠k}) ≤ α_tr(G_S). The Step 15 report itself was not edited (the false line is still there).

## Step 16 — triad (`STEP16_TRIAD_SYNTHESIS.md` + three track reports; 4 md, 33 py, 12 json)

- Track 2 [PROVED EXACT, 3-solver audited]: **α(Z4_H150_152_4D) = 26** (52/52 orbits; 5,929 leaves;
  SCIP = HiGHS = CP-SAT on 12 sampled leaves; standalone verifier). Corollary: B₅ classes cls 150 (Q₈) and
  cls 152 (Z₈) of C₇⁵ give |S| ≤ 4·90+3 = 363 < 367. Benchmark facts: ϑ = 30.1959, ϑ′+cliques = 30.1370,
  geometric LP = 28.75 exactly, α = 26 — a 566-vertex graph with a certified gap that SDP/LP cannot see;
  wit26 has "14.16% Z₄-enforced spectral leakage", top modes the orbit of (1,1,1,3).
- Track 1: Theorem 16-B1 [PROVED + verified 1e-15]: Core-Sum identity and the k-variable polynomial
  identity hold for ALL nonlinear independent sets and ALL tracial projection families:
  Σ_ξ P_spec(ξ) w(ξ) = ϑ_qⁿ/λ. Theorem 16-B2 [PROVED + SYMPY]: α_tr(C̄₇) < ϑ̄₇ in 5 lines
  (Q(1) = (1+2cos 2π/7)·Q(2), impossible for projections). Theorem 16-B3 [PROVED EXHAUSTIVELY, B&B 1,508 nodes]:
  over F₇, any ε=0 linear code needs dim span(∂₁⁺(j)) ≥ 3 at every coordinate (max 2D sum 0.397359 < β₀);
  over F₅ one vector suffices (u₁⁽⁵⁾ = β₀⁽⁵⁾) — a C₅/C₇ arithmetic split. Theorem 16-A1 (layer-sum floor).
  DenseV: block-specific product duals certify < F₀⁸ on a 5.76M-vertex shear (0.98416 F₀⁸), but
  rank-1-per-layer duals degrade to rate → 1 at r=8 (Kill 16-1B); k=2 marginal polytope adds nothing (16-1C).
- Track 3: Theorem 16-3A.2 [PROVED + zero-trust SLP]: 15-vertex graph G_min with minrk_{F₂} = 6 < 7 ≤ minrk_F
  for all char ≠ 2; explicit 16,802-node division-free straight-line program proving literal 2 ∈ I₆(M_{Gmin})
  ⊂ ℤ[a,b] (`gmin_parity_cert_receipt.json`). Theorem 16-3A.1: minor-norm gcd of Mergen's A₁₁ circulant on
  C₅^{*3} is 2⁴·5¹⁸ (p=2 unique unramified prime of rank drop); minrk_F(C₅^{*3}) ≥ 10 all fields (CaDiCaL
  UNSAT); minrk_F(C̄₇^{*2}) = 5 all fields. Theorem 16-3B.1 [VERIFIED DUAL-SOLVER — numerical]: full
  DualNPA₂^tr gives 10.2106 on C₇² (root 3.1954) and 4.1032 on C̄₇^{⊠2}; Anchored1.5 gives 35.2437 on C₇³
  and 8.9815 on C̄₇^{⊠3} and is DFT-equivalent to Stage 29's Primal Tracial_NC. Stated honestly: fixed-order
  DualNPA_k is not ⊠-submultiplicative; no all-n bound. Theorem 16-3C.1: α(C₅⊠G₂₇) ≤ 14 (true α = 13);
  α(C₇⊠G₂₇) = 19 exact (CP-SAT). Kills: entrywise G_W bounds inactive; channel spreading dilutes on
  (C₅⊠G₂₇)^{⊠2} (277.15); complex Hermitian spin-2 inertia wall on C₇.
- "Step 17 pivot" proposed: restrict {Q(ξ)} to the forced 3D core-free span to keep idempotency.

## Step 17 — `socratic_step17_theta_tr_c7/STEP17_REPORT.md` (1 md, 4 py, 4 json)

Question: is Θ_tr(C₇) < ϑ(C₇)? (direct all-n attack on Fourier-dual projections).
- Theorem 17.1 [PROVED + SYMPY]: operator Core-Sum Σ_Core w(ξ)Q(η+ξ) = e^{εn}I; exact ε=0 duality
  α_tr(C₇ⁿ) = ϑ₇ⁿ ⇔ α_tr(C̄₇ⁿ) = ϑ̄₇ⁿ; a canonical unital channel; and the exact "dilution" statement: the
  difference between the constraint and uncorrelated random projections is −1 out of e^{εn}.
- Theorem 17.2 [PROVED + VERIFIED]: Chebotarev support floor — a nonzero h supported on {−1,0,1}ⁿ has
  |supp ĥ| ≥ 5ⁿ. Consequence: no frequency subset of size < 5ⁿ (in particular no subspace of dimension
  < 0.827n, including Step 16's 3D proposal) inherits any linear relation among the Q(ξ). **This kills the
  Step-16 "Step 17 pivot" one step after it was proposed.**
- Theorem 17.3 (projection-sum trace inequality); Theorem 17.4 (Grassmannian DOF/EQS = 2·0.703305ⁿe^{εn} → 0).
- Kill 17-1: 2-point clique-packing on H_n = C̄₇^{⊠n} at ε=0 is dodged for all n ≥ 2
  (min-max clique sum 1.1099, 0.9936, 0.8858, 0.7907, 0.7051 for n=1..5).
- Primal: Grassmannian L-BFGS on C₇² (b=161,r=16), C̄₇² (b=81,r=20), C₇³, C̄₇³: no non-commuting family
  beats classical α; "padded-classical walls" (numerical search, not a proof).
- Outcome: Θ_tr(C₇) vs ϑ(C₇) left open; three proof routes closed.

## Step 18 — head-to-head (`STEP18_HEAD_TO_HEAD_SYNTHESIS.md` + two track reports; 3 md, 15 py, 3 cpp, 7 json, 3 txt)

Track 1 (primal):
- Theorems 1A-1/2/3 [PROVED, all d, with short proofs written in TRACK1_REPORT §1.1]: L₁-box conflict
  bijection for torus lattices; any lattice with a conflict has Cayley-MIS ≤ det/2; exact shifted-floor
  deletion bound (α(C₇⁵) ≥ 349.06 from Y₅ = neg(3,−1,−1,0,−1); floored MIS 356).
- Lattice ceiling (numerical/exhaustive within stated search ranges): no zero-conflict cyclic/negacyclic
  lattice beats √10 = 3.162278 for d = 3..13 (L1 ≤ 7); general SA lattices: d=4: 105 (3.201086), d=6: 1,092
  (3.209005), d=7: 3,255, d=8: 11,025, d=9: 34,125 — "hard jamming wall ~3.21" (empirical). Mahler-measure
  scan: 0/2,744 Laurent polynomials with M(P) ≥ C23 survive weight-≤3 impulses (heuristic explanation via
  Jensen + residues; not a theorem).
- Theorem 1B-1: 7-wrap rigid force chains on all 5 axes of I_tandon(367), X_tandon(367), Y5_box(366) → zero
  continuous Keller slack. Cavity scan: all 67,161 pair deletions give no induced C₅; slab/ball cavities have
  ϑ(H_free) ≤ k + 0.009.
- G_710 (the 710 vertices of "baseR5", uncompressed): 368.417935 ≤ ϑ(G_710) ≤ 368.703547 [certified
  both sides, `verify_step18_track1.py`]; rate ≥ 3.260379 > H₆ quotient's 3.259317. G_bridge900:
  ϑ ≈ 368.943 (cert UB 368.953), rate 3.261308. But α(G_710) = 367; exact α_w(H_atom²) = 134,753 (CP-SAT
  OPTIMAL) = 367²+64, below C23¹⁰. Bridge census in all of C₇⁵ ∖ (I∪X): (1,1): 6, (1,2): 0, (2,1): 2,
  (2,2): 15, (2,3): 43, (3,2): 47.
  **Internal inconsistency in the source:** the synthesis says "exact C23¹⁰ = 135,092.55, integer break
  135,093, +404 above 367²" and calls it a "precision fix"; TRACK1_REPORT still uses "C23¹⁰ = 135,105" and
  "+416 needed" in its tables. Two values for the same constant in the same step. (3.2588407547¹⁰ ≈ 135,09x;
  the synthesis value is the corrected one per the source.)
Track 2 (dual):
- Theorem 2A-1 [PROVED + dual-solver]: every PSD fitting matrix has λ_max(M) ≤ ϑ(Ḡ); the Schatten-θ /
  principal-minor functional inf_θ Tr(M^θ) is a sound bound on Θ but is ≥ ϑ(G) for vertex-transitive G.
- Theorem 2A-2: diagonal-sign-invariant seminorms collapse to |V|; X_{I,I}=J class tensors under the
  OR-product (fails G1); permanents/immanants are not ⊗-submultiplicative (exact SymPy witnesses).
- Theorems 2B-1/2B-2: Alon–Füredi / Croot–Lev–Pach obstruction for adaptive polynomials (need D < 0.7584n
  vs forced ≥ 2n; CLP rate 6.1562); optimal C₇^{1..4} codes have generic Hilbert functions over F₇
  (indistinguishable from random ghosts); exact Lovász isometry U_I*U_I = I.
- Theorem 2C-1 [PROVED 4 lines + SYMPY]: Σ_qB_q = 2I, det B_q = 2; fixed-degree SOS/NPA in void variables
  W_y or inverse-box S_x is IDENTICAL to Las_k/NPA_k in P_x — closes Stage 29's "Open Lemma S29-MacroSOS"
  in its fixed-degree reading ("12-stage-old misconception"). Void-Schrijver LP snaps to ϑ₇⁴ at n=4.
- Stated surviving dual frontier after Step 18: (A) char ≠ 2 affine pole-excluding bounds on
  H_f^ℂ(C̄₇^{*n}) / ξ_f exploiting det(B₇) = 2 ("char-0 completely unprobed on C̄₇^{*n}"); (B)
  exponential-degree (k ~ p_F⁻¹ = 1.055ⁿ) / genuinely multi-party void-exclusion.
- Stated primal frontier: multi-frame / high-power substitution over G_710 / G_bridge900 (m=3,4; K ≥ 4
  frames); d=6 non-lattice search from Y₆ = 1,092 targeting ≥ 1,198.

---------------------------------------------------------------------------------------------------

# PART B — STEP 19 BLACKBOARD (rounds 1–8), chronological

Files: `00_BRIEF.md`, `STEP19_BLACKBOARD_SYNTHESIS.md`, `blackboard/*.md` (rounds 1–8), tracks `track_h`,
`track_m`, `track_p`, round work directories `r3_*`, `r4_corner`, `r5_*`, `r6_*`, `round7_*`, `round8_*`,
`verify/`, `misc/`.

## B.0 The Step-19 brief (`00_BRIEF.md`)

States the "five-fold pattern": on the primal side, graphs inside C₇⁵ with ϑ above the C23 threshold never
turned that into capacity (H₆: ϑ_w 367.8178, best powers 367, 134,753, 49,496,015, 18,184,225,401; G₁₁, G₁₅,
G₄₄, G₇₁₀, G_bridge900 similarly). Thresholds: 367.5485 per 5 dims (corrected in round 1 to 367.549380);
d=6 needs ≥ 1,198, record 1,118 (stage 25) "not 1,109". Notes "never tried in 18 steps: any upper bound on
Θ(G) for these graphs other than ϑ itself". Lists the sealed list (all ⊗-closed conic/SDP/copositive,
fixed-level Las_k, ⊠-sound rank/slice-rank (≥3.5), quantum single-party, equivariant topology, single
lattices, local moves, S3b/hetGao/substitution "fuel-burn" ceiling 3.258714517, catalytic automata ≤ 3.258530).
(My note: the brief's port description "6 of type (1,1) and 2 of type (2,1)" is corrected by Track M to
"6 of (1,1) and 2 of (1,5)".)

## B.1 Round 1 — tracks H, M, P and five theorists

### Track H (`track_h/TRACK_H_NOTES.md`) — Haemers/minrank on G₇₁₀ = 32K₁ ⊔ G₆₇₈
- Facts (computed): G₆₇₈ = S₁∪S₂∪P, |S₁|=|S₂|=335, bipartite part has a perfect matching, 8 pairwise
  non-adjacent ports each with a unique anchor; triangle-free; χ̄ = χ̄_f = 339 (as stated).
- Theorem H1 [PROVED; red-team: CONFIRMED WITH REPAIR — simpler field-free proof, and one data misstatement:
  ports 553 and 575 meet the other side in 2 vertices, not "5–6"]: minrk_F(G₆₇₈) ≥ 336 over every field.
  So Haemers gives ≥ 368 on G₇₁₀ and can never get below the C23 threshold 367.549.
- H-fact 6 [NUMERIC]: every radius-2 and radius-3 ball around a port has ϑ = α, yet ϑ(G₆₇₈) − α = 1.54:
  the excess is global. Red-team: numerics confirmed; the interpretation "real capacity must come from long
  odd cycles" is UNSUPPORTED.
- Left open by Track H: fractional Haemers H_f^F(G₆₇₈) — "the only remaining spectral point that could
  certify ≤ 335.5485". (Settled in round 3: Theorem D1 below gives H_f = 339 exactly.)

### Track M (`track_m/TRACK_M_REPORT.md`, `blackboard/track_m_digest.md`, `RESULTS.json`)
- **Correction of Step 18:** certified ϑ(G₇₁₀) ∈ [368.510471, 368.511005] (lead-verified with an independent
  checker to [368.510472, 368.511006]); Step 18's "primal" values 368.5398 (G₇₁₀) and 368.9432 (G_bridge900)
  "exceed the certified upper bounds here. They were SCS overshoots, not lower bounds." ϑ(G₇₁₂) ∈
  [368.889936, 368.890434]; G_bridge900 ≤ 368.910743 (≤ 368.901440 by an SCS-dual certificate not run
  through the checker). So Step 18's headline interval "368.417935 ≤ ϑ(G₇₁₀) ≤ 368.703547" is consistent,
  but its "converged ≈ 368.540" is wrong; and rate 3.260544 replaces 3.260595.
- No frame map: X_tandon is not an Aut(C₇⁵)- nor AGL₅(F₇)-image of I_tandon (|Stab| 1 vs 5; Fourier spectra
  differ); the "rotation" T = Y_X Y_I⁻¹ does not iterate into further good frames (boxes give α 275–282 for
  k = 2..5). Ports are frame flips; the flip closure is exactly G₇₁₂ (12 frames, 712 vertices).
- Whole frames barely move ϑ (random third frame +0.04; most independent +0.74). All ϑ excess of
  G₇₁₀/G₇₁₂ sits on the 8–10 flip ports. α = 367 (CP-SAT OPT) on every union up to 1,642 vertices; squares
  134,753 (OPT on the 27-atom quotient of G₇₁₂); cubes 49,496,015 (no gain from hours of local search on
  G₇₁₀³, 358M vertices). Certified UBs α(G₇₁₀²) ≤ 135,703.7, α(G₇₁₀³) ≤ 50,039,286 — "nothing is excluded".
- Verdict: "I see no sign of capacity above 367.5485 per 5 dimensions here." Jobs for lowe/rand K=4..8 were
  still running at hand-back (cert files for K up to 8 exist on disk in `track_m/theta_m2/`; the report was
  not updated with their values — see section 6).

### Theorists, round 1
- `asymptotic_constructor_round1.md`: Thm 1 [PROVED] concatenation over a fixed inner vertex set S has rate
  exactly Θ(C₇ᵐ[S])^{1/m}; Thm 2 [PROVED] Θ(G₇₁₀) = 32 + Θ(G₆₇₈); α(G₆₇₈²) ≥ 112,289 (vertex-verified) so
  every integer-valued bound gives ≥ 368 on G₇₁₀. 6-letter weighted graph R (pentagon + heavy pendant),
  ϑ_w(R) = 335.817754; α_w(R^m) = 335; 112,289; 37,654,383 (OPT), ≥ 12,630,782,657 (m=4), ≥ 4,237,253,748,431
  (m=5) → rate 3.2583756 at m=5 (best baseR5-letter value at the time; below C23). Conjecture "pendant
  peeling" Θ_w(R) = 290 + Θ_w(Q), Q = pentagon (37,26,8,8,19), α_w(Q²) = 2089 → would give
  Θ(C₇) ≥ (322+√2089)^{1/5} = 3.259120 > C23. No-go results: (5a) no uniform embedding [PROVED]; (5b),(5c)
  rigid/constant-filler families decrease with m. Mixed-dimensional slab packing: x^d ≥ Σ m_j x^j framework;
  d=3 example root 3.2145; not competitive.
- `port_capacity_round1.md`: Thm PC-2 localisation Θ(G) ≤ Θ(G[S]) + χ̄(G−S) [PROVED]; Thm PP-UB [PROVED]
  α_w(Hᵐ) ≤ Z_m = Σ_j C(m,j) α_w(Qʲ) 322^{m−j}, so Θ_w(H₆) ≤ 322 + Θ_w(Q); Lemma PP-R (B-forest
  realisation) [PROVED]; exact equality α_w(H₆ᵐ) = Z_m at m = 1,2,3; Conjecture PP∞ (lower half);
  Lemma 4.1 Haemers floor; Lemma 4.2 no first-order gain at fixed m:
  α_w(P_Kᵐ) ≤ (K+1)ᵐ + 5ᵐK^{m−2}. "New record" α_w(H₆⁴) ≥ 18,185,407,553 — red-team: UNVERIFIED (code not
  dumped); Track P could not reproduce it and saved 18,185,404,993 instead.
- `dual_algebra_round1.md`: DA-1 [PROVED; red-team: correct but "routine corollary of Zuiddam duality +
  compactness"]: Θ_cat(G;H) := lim_q Θ(G⊠H^q)/Θ(H)^q = min{φ(G): φ ∈ Δ, φ(H) = Θ(H)}; W32.3 window
  non-empty ⇔ Θ_cat(C₇;C₅) < ϑ₇; complement lock is the case H = C̄₇. DA-2 barrier. Observation: the W32.3
  C₅-tightness premise has no positive control (Haemers on G₂₇ has φ(C₅) = 5/2). Conjecture R ("ϑ is the
  only spectral point with φ(C₅) = √5"). Catalytic table: α(C₇⊠C₅) = 7, α(C₇²⊠C₅) = 23, α(C₇⊠C₅²) = 15
  (two solvers). DA-3: circulant minrank of C̄₇^{*n} over ℂ = signed cubature node count; N_n ≥ 2ⁿ+1;
  positive weights force N ≥ ϑ̄₇ⁿ; exhaustive n=2: N₂ = 7 (no saving). C̄₇ ≅ K_{7/3}.
  Red-team wording repair: "the only known graph with Θ < ϑ is G₂₇" is false.
- `literature_round1.md`: no public lower bound exceeds C23 (best public: Kawane 12 Dec 2026,
  3.2588407477593); no public upper bound below ϑ. Unused externally-known tools: Hu–Tamo–Shayevitz LP
  closure minrk*; rank-type spectral points on the frame graphs; donor libraries (Kawane, Feng) not in the
  mixed700 selector (bookkeeping only). Lemma: LP closure of ϑ gives nothing (ϑ* = ϑ). Diagnostic re-derived
  from Vrana: every convex-hull point of known spectral points is ≥ ϑ on a vertex-transitive graph.
- `redteam_round1.md`: confirms PP-UB, localisation, PP-R, the exact identities, DA-1/DA-2, H1 (repaired).
  **REFUTES** "PP holds in the B-dominant regime" and "OSL-B" (round 2) with exact counterexamples
  (e.g. q = [32,21,10,10,18], n = 189: α_w(H³) = 12,349,131 < Z₃ = 12,350,751). PP∞ for baseR5 is
  "UNVERIFIED, still open … instance-specific luck". ϑ is pendant-additive in all 300 random instances, so
  ϑ cannot decide.

### Track P (`track_p/TRACK_P_REPORT.md`, `blackboard/track_p_round2_digest.md`)
- Marked-skeleton families: one finite set of skeletons gives a code for every m; validity for all m by a
  reduction lemma [PROVED] + brute force to m ≤ 2T (lead-verified, 0 conflicts). Best verified rate
  367.415645 at m = 64 → Θ(C₇) ≥ 3.2586036 (**below C23**; best baseR5-letter value).
- Obstruction: Lemma T (top relations) [PROVED]; C3 [CP-SAT OPT]: 94,453 on a 3-set only if the top
  function is a 3-cycle (else ≤ 94,005); I4 [SAT]: Lovász-product core codes cannot sit on all 4-subsets
  for m ≥ 5; [CP-SAT INFEASIBLE] at m=4: all ≤3-patterns optimal and 4-pattern ≥ 4,321,937 is impossible.
  Core efficiency e₃,e₄,e₅ = 0.990, 0.970, 0.959 → 45.36, 45.23 per core position < needed 45.549.
  W/Z_m falls about 0.999 per coordinate, faster than the kill rate 0.999575.
- Open number: α_w(H₆⁴) ∈ [18,185,407,553 (unsaved), 18,233,657,876].

## B.2 Round 2 — pendant peeling (PP) attacked from both sides

- `port_capacity_round2.md`: one-step lemma OSL(G): α_w(G⊠H) = α_w(G⊠Q) + n·α_w(G). Lemma 1.1 (three
  equivalent forms) [PROVED]; Theorem 1.2 [PROVED implication; red-team confirmed as an implication only]:
  OSL on 𝒦 = {H^a⊠Q^b} ⇒ exact PP ∀m ⇒ PP∞ ⇒ Θ(C₇) ≥ 3.2591177. Conjecture OSL-B. Explicit **retraction**:
  the round-1 "per-port excess 0.18 summing to 1.45" was a quotient computation, "I retract any reading of
  them as local pentagons". Also: [PROVED] no computation at m ≤ 15 on H₆ can exceed C23 whatever the truth
  of PP (Z_m^{1/m} < 367.5494 for m ≤ 15) — so stage 36's "B1 retirement" on m ≤ 4 data was uninformative.
- `prover_osl_round2.md`: **OSL-B is FALSE** even with the exact baseR5 core (G = C₅(106,82,76,94,116):
  deficit 74; two solvers), and false on 𝒦 for balanced strictly B-dominant cores (e.g. (14,11,12,12,11),
  two solvers; (9,8,7,7,8) CP-SAT only — the independent check "did not finish in about 25 min"). Lemma O.1
  (OSL truth independent of n) and O.2 [PROVED]. Within baseR5's own family q(h) = (45−h,19,h,h,26), OSL(Q²)
  holds for h ≤ 13 and fails from h = 14 (baseR5 is h = 8): "numeric margin, not an identity". [CONJ] exact
  PP for baseR5 fails at some finite m. Deficit-tolerant recursion [PROVED]: relative deficits ≤ ε give
  Θ_w(H) ≥ n + (1−ε)Θ_w(Q); beats C23 iff ε < 0.3418%. Rigidity lemma §6 [PROVED]: product-of-pairs
  B-forests collapse to the fixed-pair product, rate ≤ √134,753 = 367.087 (the S2a value).
  Status table: PP∞ for baseR5 OPEN.

## B.3 Round 3 — everything reduces to one weighted pentagon

- `r3_dual_prover.md` (lead-verified digest in `r3_pentagon_reduction_digest.md`):
  - **Theorem D1** [PROVED + VERIFIED (exact Fraction certificates, calibration on C₅, C₇, G₂₇)]: for every
    field F, fractional Haemers = fractional clique cover on the whole letter route: H_f(Q) = 49,
    H_f(H₆) = 371, H_f(R) = 339, H_f(C₅[q]) = max(α_w, |q|/2) for every weighted pentagon, and
    **H_f^F(G₆₇₈) = minrk_F(G₆₇₈) = 339, H_f^F(G₇₁₀) = 371** over every field; 371 ≤ H_f(G₇₁₂) ≤ 372.
    Proof is written (subspace-intersection lemma + two-line certificate + G₆₇₈ is a spanning subgraph of
    R[w] + perfect matching). Closes Track H's open item negatively. Both known families of spectral points
    (ϑ, H_f) are exactly pendant-additive.
  - **Theorem D2 (pentagon sandwich)** [PROVED + VERIFIED]: P* = C₅[359,19,8,8,348];
    Θ_w(P*) ≤ Θ_w(H₆) ≤ 322 + Θ_w(Q); ϑ_w(P*) ∈ [367.5885373, 367.5893002] (exact rational certificates);
    P_R = C₅[327,316,8,8,19] ≤ R[w] ≤ G₆₇₈ with ϑ_w ∈ [335.5903412, 335.5904297]. Consequences: (a) sealing
    the letter route requires proving Θ < ϑ on an explicit weighted 5-cycle with margin ≥ 0.039157;
    (b) if Θ_w = ϑ_w on P* then Θ(C₇) ≥ 3.2589102 > C23 (via P_R: 3.2589134).
  - α_w(Q⁴) ∈ [4,363,921, 4,406,924] (not closed); α_w(H₆⁴) ≤ 18,185,534,140; ϑ′ and level-1 lifts are
    blind (= ϑ^m at m = 2, 3).
- `r3_literature_weighted_pentagon.md`: the fixed-type capacity C(C₅,P) is unknown for every non-uniform P
  with full support (Tuncel et al. 2009; Charpenay–Le Treust–Roumy 2023–25, quoted). Vrana's G-join theorem
  gives log Θ(C₅[q]) = max_p[C(C₅;p) + Σp_i log q_i] ([DERIVED] one-line corollary, "check independently").
  No published sub-ϑ bound for any weighted odd cycle. 134,753 is exactly the Lovász diagonal code on P*
  ([DERIVED check]). Marton: λ(G,P)+λ(Ḡ,P) = H(P). Time-sharing between uniform Lovász and perfect-P₄ faces
  lies strictly below Marton's λ.
- `r3_constructor.md`: no code reached 367.549380. New exact optima [VERIFIED: CP-SAT OPT + independent
  checker]: α_w(P*⁴) = 18,172,133,441 (367.15672); α_w(P_R⁴) = 12,620,017,857; α_w(P*⁵) ≥ 6,674,139,634,159
  (367.18003). Theorem A (injective tops ⇒ cyclic order) [PROVED]; Segment Lemma and Theorem B′ [PROVED];
  **Conjecture B** (growth(K) ≤ 45 for every gap-closed language, i.e. Track P's whole marked-skeleton class
  converges to 367) — supported numerically only; Certification lemma (D) [PROVED]; pair-based families:
  best binary hierarchy F = 0.73222 < required ≈ 0.77–0.78, idealised rate ≤ 367.51642 < 367.54938 [exact
  DP]; every 3-pattern is below threshold (45.5413 < 45.5494). **WPSS refuted** (cube beats square on P*,
  P_R).
- `r3_mechanism_theorist.md`: the five-fold pattern = heavy weighted pentagon P_K = C₅[K,1,1,1,K];
  f_ϑ(K) = ϑ_w(P_K) − (K+1) ↓ 3 − 2√2 = 0.171573 [VERIFIED numerically]; per-port excess on G₇₁₀/G₇₁₂
  (0.1888/0.1890) matches f_ϑ(2.8125) = 0.18834 to 0.3% ("consistency evidence, not a proof"). Corner
  reduction: Θ_w(P_K) − K → e^κ [tagged PROVED "with uniformity of o(ρ) assumed"]; κ_ϑ = ln(4−2√2) = 0.1584.
  **Conjecture CORNER**: κ < κ_ϑ. **WPSS stated then REFUTED and withdrawn** in the same file. Lemma 3.2a:
  blow-up profile of any spectral point is convex [PROVED]. Balanced-core design target (k ≥ 4 would have
  more room than baseR5) — a search proposal, not executed in this file.

## B.4 Round 4 — the corner of the heavy pentagon P_K = C₅[K,1,1,1,K] (`blackboard/r4_corner.md`)

- Theorem C1 [PROVED + VERIFIED]: α_w(P_Kᵐ) ≥ (K+1)ᵐ − Kᵐ + m K^{m−1}; hence the "strong form κ = 0" of
  CORNER is false; liminf_K [Θ_w(P_K) − (K+1)] ≥ 0.0715.
- Π₅ pattern code [VERIFIED]: adds C(m,4)K^{m−4}; corner constant c = 1.103400 (60.3% of 3 − 2√2).
- Lemma 3.1 [VERIFIED exhaustively for levels ≤ 4, level 5 partially; CONJECTURE beyond]: ≤ 2 compatible
  patterns per level, so order-invariant 1-zone codes cap at c_oi = 1.10340 (conditional on the conjecture).
- Reduction [PROVED]: k-zone pattern codes = weighted independent sets of G(T)^{⊠k} (pattern graph);
  2-zone record c ≥ 1.112804 (65.7% of the ϑ corner excess) [VERIFIED code; CP-SAT FEASIBLE, not optimal].
  Ladder 1 → 1.0715 → 1.1034 → 1.1128 → ? ≤ 1.1716. "suggestive of saturation, but not evidence strong
  enough to decide CORNER". CORNER stays open: c* ∈ [1.1128, 1.1716].
- Proposition H [PROVED + VERIFIED with two LP solvers]: the Hu–Tamo–Shayevitz LP closure is ≥ ϑ_w on every
  weighted pentagon for every f ≥ ϑ on induced subgraphs (ϑ, minrk over any field, geometric mixtures);
  minrk* = χ̄_f exactly. **HTS cannot separate Θ from ϑ on any weighted pentagon.** (This disposes of the
  literature scout's "Import A1".)
- Transfer to P*: 2-zone pattern codes give α_w(P*¹⁶) ≥ 109,849,337,461,015,639,128,190,597,743,108,033,933,569,
  rate 367.324453 [VERIFIED, 87,440 words]; 55.1% of P*'s ϑ-excess; the target needs 93.3%.

## B.5 Round 5 — multi-zone codes vs the zone-uniform ceiling (three seats + shared board)

Files: `r5_brief.md`, `r5_shared.md` (append-only board), `r5_ceiling.md` (Seat U), `r5_constructor.md`
(Seat C), `r5_theory.md` + `r5_theory/notes_family.md` (Seat T).

- Seat U (ceiling): Lemma B, **Theorem U1** [PROVED]: every k-zone pattern code with zone lengths m_i has
  weight ≤ ∏ϑ_w(G_{m_i}); per-letter cap c(m) = ϑ_w(G_m)^{1/m} for every k. Lemma R1 (domination exact for
  ϑ), R2, **Lemma Q** (orthonormal-sum quotient), **Theorem U2** (ϑ_w(G_{a+b}) ≤ ϑ_w(G_a)ϑ_w(G_b)) [PROVED;
  red-teamed and re-proved by T], Prop U3 (tilted Chernoff tail), Theorem U4 (Poisson limit:
  c_U(T) → 4 − 2√2 as T → 0, so pattern closure is free to first order) [PROVED].
  Certified P* ceilings (certificate files `r5_ceiling/cert_Pstar_m*_L*.json/.npz`; I read the JSONs):
  c(1) = 367.588558; c(2) ≤ 367.581607; c(3) ∈ [367.574034, 367.574100]; c(4) ∈ [367.565450, 367.566351];
  c(5) ≤ 367.564273; c(6) ≤ 367.549555 (**above** the target by 0.00017 — undecided; levels ≤ 4 alone are
  below it); **c(7) ≤ 367.541456** (`cert_Pstar_m7_L4.json`, below_target: True); **c(8) ≤ 367.534277**.
  With U2 and mixed splits (T's N10) every zone length ≥ 7 is below 367.549380.
  **Result (family ceiling, not a bound on Θ):** every k-zone P* pattern code with all zones of length ≥ 7
  has rate < C23⁵, for every k. The r4 P* record (zones 8+8) lives in a closed family.
  H₆: c_H6(m) = ϑ_w(H₆) = 367.8177545 to solver precision for m = 1,2,3; c_H6(6) ≥ 367.81055 —
  [CONJECTURE U5] ϑ(S_m) = ϑ(H₆)^m: the zone ceiling closes nothing on H₆.
  **Document defects:** `r5_ceiling.md` says "(SECTION 0 — verdict and table: filled in at the end of the
  round.)" and it was never filled in; there is no §5; the c(7) certificate exists on disk but the report
  and the shared board only ever say c(7) "≲ 367.5416 … certificate at tmax". The shared board has U's
  c(8) entry tagged "[NUMERICAL-certified; independent re-checks queued]" — I found no record that
  `v_ceiling_cert.py` was run on m = 6, 7, 8 (it was run on m ≤ 5).
- Seat C (constructor): 2-zone marked-skeleton codes on H₆; **best verified H₆ rate 367.453427** at 8+8
  (`r5_constructor/best_H6_2z_m8x8.txt`, 213 tuples, 309,369 words; verified by C, by T, and by the lead's
  `verify/v_h6_zone_words.py`) → Θ(C₇) ≥ 3.258670 < C23 (gap −0.0960 in the 5-dim rate). Ladder peaks at
  zones of 8; ≥ 3 zones: no gain from any search (stated to be a solver failure: CP-SAT returns the warm
  start beyond ~5k variables; all statuses FEASIBLE with useless bounds). Super-skeletons fail (366.35,
  367.12). A uint8 overflow bug in the first LNS was caught by the builder's own assertion; no file from
  that version kept.
- Seat T (theory/red team): all of C's codes re-verified. Blocked patterns PC(s,M) [PROVED strictly larger
  than plain patterns, not covered by U's ceiling]; one blocked zone of length 4 attains α_w(P*⁴) exactly
  [VERIFIED]; blocking breaks r4's Lemma 3.1 at level 2 in the corner (N₂(2) ≥ 10 > 8, FEASIBLE);
  no record from blocking. **Type diagnostic** [NUMERICAL, heuristic]: the P* record's weighted letter
  type caps its rate at 367.528 < target by Marton's bound; H₆ codes are in the "B regime" (82% B, 14% N)
  while the ϑ type wants 65% B, 29% N (type ceiling 367.655 at the code's type).
  Proved notes N1–N7 (wall-pinning, decoration, hierarchy, blocked nesting, T→0 limit, sign-revelation
  form, Bollobás–Tuza product-event bounds = χ̄_f). N8 [NUMERICAL]: the ϑ-optimal X is entrywise ≥ 0 at
  the corner and on P*, so ϑ′ is blind. Second-order coefficient γ₂ ≈ 0.0098 [NUMERICAL].
  **Corrections recorded by T:** (i) "nested acceptance sets ⇒ lossless closure" posted then REFUTED by own
  test; refined conjecture: lossless iff {N,A,D} is the α-optimum; real H₆ sits exactly on the boundary
  322+19+26 = 367 = 359+8. (ii) "decompositions using a part < 7 do not help" — wrong, corrected. (iii)
  "both c(7) and c(8) needed" → only c(7). (iv) U's log line "ceiling ≤ 368.29" for H₆ m=6 exceeds the
  trivial bound and should be min'd with ϑ(H₆).
  Conjecture S_T (symmetrisation): every code can be replaced by a T-zone pattern code at loss ≤ ε — would
  prove CORNER (first Θ < ϑ on a weighted odd cycle); "No argument for S_T is known."
- Lead entry on the shared board: Track M K=6, 7 unions [VERIFIED]: U_lowe_K6 ϑ ∈ [370.287687, 370.353274],
  U_rand_K6 [367.993573, 368.076942], U_lowe_K7 [373.351262, 373.384946], U_rand_K7 [371.974370,
  371.980442]. **"So 'whole frames barely move ϑ' (round 2) fails for K ≥ 6."** α of these unions not
  computed. (Track M's report still carries the old sentence.)

## B.6 Round 6 — the pivot: "what kind of mechanism could decide Θ(C₇)" (Seats A, B, S)

Files: `r6_mechanism_framing.md`, `r6_brief.md`, `r6_shared.md`, `r6_branchA.md`, `r6_branchB.md`,
`r6_spectrum.md` (+ board-post sources and notes in `r6_branchA/`, `r6_branchB/posts`, `r6_spectrum/`).

- Framing (lead): "Step 19 rounds 1–5 drifted into nudging the lower bound … That stops here"; rounds 1–5
  "are lower-bound engineering. Their verified results stand, but they decide neither branch. They are
  closed as a direction." The framing's own claim "the C₅ mechanism … is provably unavailable on the Θ = ϑ
  side for C₇ / no finite object can witness it" carries an in-file marker **"[CORRECTED 2026-12-15, see
  r7_tight_fill.md §0] … overstates: Seat S's Prop S6-4 shows a finite ⊔-relation could certify Θ = ϑ."**
  (My note: the framing writes "ϑ(C̄₇) is a root of x³ − 7x² + 7x + 7. Its conjugates are 3.3177, 1.2741,
  −11.5918" — those three numbers are the conjugates of ϑ(C₇), roots of y³+7y²−49y+49, not of ϑ(C̄₇).)
  The framing notes Las₂'s limit is "undecided, not ≥ ϑ" (L_∞⁺(C₇) ∈ [3.2721, ϑ], Stage 41), "retired
  because the finite trend points to ϑ … It was not refuted."

- Seat B (complement asymmetry):
  - Theorem B1 [PROVED; exact SymPy + independent float check; lead re-built G₂₇ independently]: on a
    primitive SRG the same eigenspace E_s is the Euclidean ϑ-certificate of Ḡ (real handle) and a Lorentzian
    rank-(g+1) fitting matrix of G (timelike handle); in-algebra Haemers beats ϑ(G) iff (1+g)ϑ(Ḡ) < v.
    G₂₇: E_s − J/18 = −(A−I)/6 (Picard form, rank 7). Table: G₂₇ 7<9, Higman–Sims 23<80/3, McLaughlin 23<55.
  - Theorem B1′ [PROVED/exact]: C₇ lacks it — non-adjacency has two distance classes; flipped certificate
    zeroes only one; cheapest Lorentzian system has rank 5; in the D₇ⁿ⋊S_n-symmetric algebra the minimum
    fitting rank of C₇ⁿ is exactly 5ⁿ for n ≤ 4 (computed; stated caveat on what the enumeration covers).
  - Theorem B2.1 (gain budget) [PROVED]: g_F(G)+g_F(Ḡ) ≤ ln(|V|/(αω)) for VT G; C₇ budget ln(7/6).
  - Theorem B2.5 (handle-sign dichotomy) [PROVED; lead proof-read]: any sound, tensor-submultiplicative cost
    depending only on (signature, handle overlap) is ≥ a+b once b ≥ 1; so all Lorentzian/indefinite-handle
    hybrids are ≥ min(Euclidean value, minrk_ℝ) ≥ ϑ on C₇. Hypothesis (H2) is "how submultiplicativity of
    such functionals is always proved" — the theorem covers that proof pattern, not every conceivable
    functional.
  - Lemma B2.6 [PROVED]: Θ(C₇) = 7/lim χ(C₇ⁿ)^{1/n}; minrk_F(C̄₇^{*n}) ≤ χ(C₇ⁿ); so
    Θ(C₇) ≤ 7/limsup minrk_F(C̄₇^{*n})^{1/n}. Char 2 (365 at n=8; "F₁₆ dies at n = 6, 87 < 88.22") is a
    Haemers asymmetry on the OR-power side — "the wrong side for Branch B".
  - Killed: B3.1 Lorentzian hybrids; B3.2 transplanted eigenspace trick (5ⁿ); B3.3 clique-complex Betti
    numbers (multiplicative, multi-body, but unsound: β(Cl(C₇)) = 2 < 3); B3.4 Vrana combinations.
    Open: B3.5 char-0 OR-power minrank (finite tests: is minrk_ℂ(C̄₇^{*3}) ≤ 9? ≤ 19 at n = 4? — **not
    decided by anyone in round 6**; plain ALS "failed calibration"; pure circulant ansatz has minimum 7 at
    n=2 so cannot answer); B3.6 growing-degree SOS; B3.7 Li's O_p (Conj 37-C1 unproved).
  - **Self-correction/withdrawal:** B's "capture ratio" contrast (ϑ captures ≥ 75% on C₇ but little on known
    gap graphs) was killed by Seat A with Higman–Sims (κ_ϑ ∈ [0.766, 0.810]) and retracted by B.
- Seat A (existence):
  - Thm A1.1 [PROVED] vacuity of optimal-dual complementary slackness at rate ϑe^{−o(n)}.
  - Thm A1.2 [PROVED + VERIFIED] information identity (Stage 26 prior art) and forced sums: the constants
    0.0548586442 and 0.0535010809 = ln(3.5/ϑ) are forced as sums D+I for every independent set.
    **Correction recorded:** A first posted that "quietness at a* is an unproved hypothesis"; wrong — Stage
    26 proves Q(a) = min(Θ, 7/(1+2a)); the laws are "some near-ϑ family", not "every".
  - Thm A1.3 block-Marton law [PROVED]; S(C₅) = S(C₇) = S(C̄₇) = S(G₂₇) = {uniform}; the ϑ-optimal face of
    C₇^{⊠2} is non-trivial (x₀ ∈ [0, 0.592827], affine hull ≤ 132-dim) [VERIFIED two methods] → ϑ-duality
    forces 1-wise uniformity only. Thm A1.4 pair-type window [PROVED; window numerical]: dominant pairs of
    a near-ϑ code have ≥ 2.83% adjacent coordinates. Obs A1.5: 42-vertex ϑ-core of C₇^{⊠2} [VERIFIED].
  - **Thm A2.1 (ghost theorem for existence) [PROVED]:** the fractional product TH point satisfies every
    block-Marton/TH-face/pair-type law with zero deficit at rate ϑ(G); on G₂₇ that is 9 while
    α(G₂₇ⁿ) ≤ (7ⁿ+5ⁿ)/2; so no existence engine built on those laws + vertex-transitivity is sound.
  - J(9,3,1) calibration [VERIFIED 3 ways]: Θ ≤ 9 (F₂ rank) < ϑ = 147/13 < χ̄_f = 12 — kills "ϑ = χ̄_f is
    what makes G₂₇ fail". Only proved separator between C₇ and known Θ<ϑ graphs: some field's fitting rank
    < ϑ (characteristic-uniform).
  - Kills: random F_{7^s}-linear codes → 7/3 (A3.1); pairwise-uniform ensembles → N/d (A3.2); type-class
    GV circular (A3.3); substitution/weighted-core routes have bounded amplification ρ ≤ 5/4, so "the
    Step-19 weighted-pentagon route cannot prove Branch A even if Θ_w = ϑ_w is proved for all weighted C₅"
    (A3.4). Exact reformulation (Stage 26 prior art): Branch A ⇔ zero integrality gap of a-quiet packings
    for a ∈ (0.5549581, 0.5740015).
- Seat S (spectrum geometry):
  - Convention fixed: G ≤ H iff hom Gᶜ → Hᶜ (Lean `shannonCapacity_mono_cohom`).
  - The never-executed Stage-34 squeeze was run: **A1: C̄₇³ ≤ 2C₅² ⊔ K₁ FALSE; A2: C̄₇⁴ ≤ 2C₅³ FALSE**
    [PROVED via Lemma S6-7 + Thm S6-8: M₁(n,C₅) = 7·3^{n−1} for all n, by an exactly checked potential
    function over 917 maximal shadow maps, cross-checked by CP-SAT and two enumerations].
  - Thm S6-1: no true C₅-squeeze with a ≤ 8 can shrink the wedge's F(C₇)-range beyond C23.
  - **Thm S6-3 [PROVED]:** any finite set of product-type relations over any finite graph family leaves a
    neighbourhood of the wedge apex uncut (uses: ϑ₇ has minimal polynomial y³+7y²−49y+49 with conjugates
    of distinct moduli, so ϑ₇^N ∉ ℚ; a ℚ-linear functional λ on the multiplicative group mod ℚ).
    **Prop S6-4 [PROVED]:** irrationality is *not* an obstruction once ⊔ is allowed (hypothetical relation
    K̄₄₉⊠C₇ ≤ C₇³ ⊔ 7C₇² ⊔ K̄₄₉ would prove Θ = ϑ in one line; real instance C₅⊔K₁ with Θ = 1+√5).
    Prop S6-6 [PROVED]: all certificates with left side of degree ≤ 1 in C₇ are false. Loophole stated
    exactly [OPEN]: ϑ-tight ⊔-relations whose left side has a tight vertex partition into "ϑ-cores of the
    complement". This loophole is what round 7 works on.
  - Table of 17 decided small relations with LRAT/witness certificates (`r6_spectrum/proofs`, `witnesses`);
    one (C̄₇² ≤ 2C₅ ⊔ K̄₂ FALSE) has two CP-SAT encodings but **no LRAT certificate** (run stopped at 21 GB).
    Left undecided: C̄₇⁴ ≤ 2C₅³ ⊔ K₁.

## B.7 Round 7 — the Galois obstruction (`r7_tight_fill.md` §0–18, `r7_SUMMARY.md`, seats Γ, Δ, Ω)

`r7_tight_fill.md` is the lead's proof file ("Done in conversation"; only §3 arithmetic was scripted).
It was then reviewed by the lead (§11) and independently audited by Seat Ω (`round7_c9audit.md`, own
scripts). Section B.9 below gives my line-by-line reading of each headline result; here is the chronology.

- §0 two corrections to round 6: "rank-completeness at C₇" is not a reduction (it restates the problem);
  the round-6 framing claim "no finite object can witness Θ = ϑ" was wrong (Prop S6-4).
- §2 T1–T6 tight-fill structure [PROVED except T6 = NUMERICAL]: a ϑ-tight relation splits each left copy
  into parts S with ϑ(C₇ᵏ[S]) = |S|(ϑ/7)ᵏ; fill equation; two-sided (Descartes); even jump; K₁ and C₇
  targets admit only trivial refills (j = 1: "exact enumeration over exponent sets up to 40 … [NUMERICAL].
  A proof for all exponents is still missing").
- §4 **R7**; §5 **R8**; §6 gadget case G0–G3; §7 N1, G4; §8 C1–C4 (monotone derivations; Fritz literature
  check); §9 Theorem E + Galois entropy; §10 **R9**; §11 the lead's own review (corrections listed in B.10);
  §12 **R10** (Galois affinity Φ_s); §13 **R11**; §14 **R12** (conditional) and a non-proved "lead
  analysis" of why (★) should fail; §15 **Theorem BD** and the F_c candidate; §16 "three blocked routes",
  **R8′** and the odd-cycle classification {3,5,9}; §17–18 C₉ arithmetic and scoping (§18 later REFUTED by Ω).
- Seat Ω audit verdicts: R7 PASS; R8 theorem PASS, scope list REPAIRED (joint linear disjointness, with an
  explicit conductor-63 counterexample to the per-graph wording; perfect graphs are covered via G0, not R8
  step 1); R8′ PASS with a clean proof of {3,5,9} (verified by formula to odd n ≤ 5001, exact min-polys to
  n ≤ 25); BD PASS and strengthened (derivative always finite: D(G) ∈ [−ϑ ln ϑ, ϑ ln(χ̄_f/ϑ)]); **R10
  REPAIRED** — the weakened admissibility does not give continuity at s = 0; restore R9's support
  condition; and "every affine hull in play" must include the components G⊠M. **§18 REFUTED**: every part
  from C₉ᵏ (k ≥ 1) has irrational ϑ so ϑ(part) > α(part) ≥ 2; the 27-vertex piece cannot exist; no C₉²
  target can be filled (exhaustive exact enumeration); smallest conceivable C₉ certificate targets C₉³
  with compressions from C₉⁵. Parity: C₉⊠C₉ is *not* Galois-silent (ϑ(C₉)² has the positive conjugate
  3.5768), so "silence" is not power-stable and "the dichotomy conjecture cannot be a statement about
  general vertex-transitive graphs". C₉² has no proper parts [NUMERICAL, not to be extended]. A C₉³ face
  probe was requested and then WITHDRAWN after the user's compute correction — never run.
- Seat Γ (`round7_galois.md`): Γ-1 [PROVED] Galois orbits of frequencies are lines; orbit data = 1-D
  shadows; mixed-product ("distance-class mixing") certificates are linear in the autocorrelation hence
  already inside Delsarte = ϑᵏ. Lemma Γ-1′ the product ghost fails exactly on coordinate lines (true for
  every odd n — Ω). **Γ-2 [PROVED; exact over ℚ(cos 2π/7); lead and Ω re-checked]**: an explicit point of
  F_Lov(C₇²) whose every 1-D shadow is the power spectrum of a strictly positive function; tensor powers
  plus an ε-floor pass every per-orbit test with value ≥ ϑ^{2j} − 2. No-go: Delsarte + any per-orbit
  (one Galois orbit at a time) constraint cannot prove an exponential gap. **Scope limit (Γ and Ω both
  state it): exact per-line integer realizability is not covered** (only a heuristic/sketch).
  Γ-3 [PROVED]: |S| = F_cᵏ(1 + D_B(S)) exact identity; the F_c code bound ⇔ a "spectral parity balance".
  Γ-4: a Galois-shaped bound needs ≥ 3-point (≥ 2-D shadow) coupling. **Conjecture Γ-C** (every fixed r is
  blind) — the r = 2 test was a compute request, deferred, "Not run".
- Seat Δ (`round7_derivation.md`): Δ1 closure form of BD + per-family dichotomy [PROVED]; Δ2 first-order
  one-sidedness (only the conjugate-hull side (★z) can break Leibniz for J) [PROVED]; Δ3 dual Galois
  entropy J′ [PROVED "assuming Slater"]; Δ4 mixed bounds + Sandwich [PROVED "modulo R9's density step with
  Ω's support repair, and Slater"]; Δ5 gap theorem; Δ6 symmetrisation lemma. Gadgets: G1 = C₇⊔C̄₇ + matching
  (non-proportional but split, hence Galois-tight — kills "non-proportional ⇒ door"); Gmix (14 vertices,
  ϑ to 160 digits, field degree > 12; coupling direction in L_{Gmix²} is NUMERICAL with solver status
  "optimal_inaccurate"); new symmetric 42-vertex ϑ-core D_{0..5} [NUMERICAL]. Conjecture Δ-C1 (dual faces
  tensorise). "No certificate was found and no obstruction proved for the residual door."

## B.8 Round 8 — "the coupling" (`r8_coupling.md` §0–8, seats α, β, γ, ω)

`r8_coupling.md` (lead):
- §1 synthesis: Γ's ghost and Δ's door are one object — the *excess optimal face* of a product (Stage 26:
  the optimal diagonal laws of ϑ(C₇ⁿ) have affine dimension 7ⁿ − 5ⁿ − 2n; one letter is rigid).
- §2 **Lemma C1** [PROVED; counts enumeration-checked]: the largest ℚ-rational subspace of the face
  direction space V_n is spanned by characters whose frequency has a coordinate in each of the three
  distance classes; dimension 7ⁿ − 3·5ⁿ + 3·3ⁿ − 1 = 0, 0, 48, 768 for n = 1..4. For n ≤ 2 the only rational
  point of aff P_n is uniform. **Same-day correction in the file:** the first version said "the face is
  invisible to rational objects except along V^Gal — that overclaimed"; codes are never inside aff P_n
  (Stage 20 Lemma A1) and C1 does not restrict their Fourier data.
- §3 target T-r8 (tensor-stable inequality from idempotence Ŝ∗Ŝ = 7ⁿŜ on V^Gal) [HEURISTIC]; §6.1
  **KILLED** in its Fourier-shell form: Delsarte saturation at rate ϑⁿe^{−o(n)} imposes no structure on how a
  code's Fourier mass splits between shells (dilution; Stage 20 data: KL distance of codes to the face
  grows 0.25 → 0.72 for d = 1..5).
- §4, §6.2 Las₂: "a mis-filed seal" — Stage 41 retired Las₂ only relative to C23 (L∞⁺ ≥ 3.2721 > C23).
  For deciding Θ vs ϑ, L∞(Las₂) < ϑ would suffice and is OPEN in [3.2721, ϑ] (Stage 38 Door 1 Q1).
  Table: Las₂(C₇²) = 10.0167; Las₂(C₇³) ≤ 34.375 (≥ 34.10); Las₂(C₇⁴) ∈ [114.63, 116.38] (elsewhere in the
  same file [114.955, 116.706], with the lower end "conditional on A41-1 (off-block leakage)").
  O-Las [PROVED as stated — it is an observation]: none of R7/R8/R8′/C1 applies to Las₂ (it imposes no
  rationality). **Conjecture Las-ϑ**: L∞(Las₂)(C₇) = ϑ.
- §7 ghost-building: Lemma G1 (Las_k monotone under cohomomorphism), G2 (class {Las₂ = ϑ} closed under ⊠,
  ⊔) [PROVED, "probably standard"]; §7.2 substitution/blow-up ghost collapses to the product [PROVED kill];
  §7.3 check Las₂(C₇) = 3.000000 (two solvers) and **Conjecture M** (ℓ_{n+1} ≥ ϑ·ℓ_n); §7.4 the 4 → 5 check
  SCOPED, NOT RUN (est. 6–22 days of ADMM after extending the Stage 41 engine beyond S₄ irreps);
  §7.5 lift check on C₇² [NUMERICAL, SCS only, accurate to ~0.004]: lexicographic variant = 9.0000,
  lift = 9.0198 ≪ 9.953 — proving M by fibre-lifting is KILLED; §7.6 **withdrawal** of §7.5 item 4 (the
  n=2 Las₂ optimum is, to 0.17%, the uniform mixture of the 980 real 10-codes — "there is essentially no
  ghost at n = 2"); so only two steps (2→3, 3→4 conditionally) bear on M; §7.7 n = 3 measurements against
  all 16,672,544 33-codes (1,016 orbits) [NUMERICAL].
- §7.8–7.9 corrections from the red team (see B.10). §8 synthesis: "**No mechanism was found.** The corridor
  is unchanged."

Seat α (`round8_arith.md`) — arithmetic at the prime above 7:
- α-1 [PROVED; reuse of Stage 38's submodular-wall proof with a non-unit diagonal; "did not have it
  independently audited" — ω says it checked the hinge step and wall proof line by line]: a p-adic
  Schatten bound with non-integral fitting matrices is sound (one copy: 2 on C₅ vs 2.5) but every
  tensor-stable version is ≥ (m+½)ⁿ on odd cycles; classification of multiplicative Smith-form bounds.
- α-2 [PROVED; exact]: (ϑ(C_p)) = 𝔭^{d−1}; geometric mean of the conjugates = p^{(p−3)/(p−1)} = the
  linear-code bound (Thm G15); linear codes are exactly those with 𝔭-integral normalised spectrum. C₅ is
  "balanced", C₇ is not (GM 3.6593). No spectral point is non-archimedean.
- α-3: mod 𝔭 the Lovász kernel of every odd prime-power cycle is the second difference — the first 𝔭-adic
  digit is identical for C₅, C₇, C₉. α-4 subcode erasure: deleting one codeword makes all Fourier
  coefficients 𝔭-units, so no 𝔭-adic valuation of code data can bound rates. α-5: quenched parity is a
  restricted pair statistic; per-coordinate cap μ_S(ξ_i = ±3) ≤ 0.480849 (ghost 0.526048) — not
  tensor-stable (K7), and Γ-2's ghost passes it (ω-5).
Seat β (`round8_pairs.md`) — gadget pairs:
- Lemma β1 (kernel containment for excess directions) [PROVED; ω re-derived]; Theorem β2 (rigid gadgets:
  J exactly Leibniz) [PROVED given Δ4, Δ6]; **refutation of Δ's Gmix coupling** (rank-1 block; span
  7.2e-3 was √(solver error)); Theorem β3 (linear formula for the excess face under (H×)); table of face
  dimensions (C₇² 20 = bound; C₅² 8 < 12: (H×) fails on C₅² because the 10 perfect codes span the face);
  **gadget G₉** (9 vertices; ϑ = 1 + ϑ(C₇), data in ℚ(ϑ₇) by PSLQ at 60 digits; γ(G₉) = 0.0751;
  J(G₉⊠G₉) = 29.30682 (one solver, status optimal_inaccurate) vs Leibniz 29.32871; solver-free feasible
  pair 29.32320); Lemma β6 (disjoint-field gadgets are neutral); Theorem β5 (dual face = diagonals);
  **Theorem β6** (under (H×) + strict complementarity + span hypotheses, J′ is exactly Leibniz);
  **Conjecture β-H** ((H×) holds whenever ϑ(G⊠H) is irrational; "Evidence: four pairs; proof: none").
  Withdrawn by β itself: "Conjecture β-C" (kernel bound always attained).
Seat γ (`round8_parity.md`) — parity and the Lasserre-2 limit:
- P1 [PROVED]: r₁η₁ = aI + bτ: the Lovász flat ghost is a mixture of parity involutions; valid as a mixture
  only for q ≤ 7 (a ≥ 0) — "P1 is not Galois structure" (splits {C₅,C₇} from {C₉,…}).
- γ-2 [PROVED]: conditioning bounds of every fixed order collapse on C₇ⁿ (≥ ϑⁿ(1 − k(3/7)ⁿ)); two-vertex
  conditioning is level 3. γ-4 [PROVED given Stage 26]: an exact level-2 ghost (Las₂(C₇ⁿ) = ϑⁿ) must have
  pair spectrum zero on R and on the 2n pure-axis ±3 frequencies; γ-4′: no product-type or flat-type pair
  function can be it. γ-5 [exact LA + LP]: the symmetric face prefix F₂ is a single point X*. γ-6 [PROVED]
  clique sandwich Las_k(G)Las_k(H) ≤ Las_k(G⊠H) ≤ χ̄_f(H)Las_k(G).
- Conjecture B (bounded defect), Question FE (is Las₂(C₇ⁿ) = ϑⁿ for some finite n? not excluded at n = 5 by
  γ-6; excluded at n ≤ 4) — both OPEN.
- Erratum recorded for the read-only Stage 38 D1 §2.1: η₁(±3) = 0.24698, not 0.356896 (theorem unaffected).
Seat ω (`round8_outside.md`) — outside mechanisms and red team:
- ω-1 [PROVED; 98/98 circulants verified]: every basic solution of the Lovász LP on a prime circulant has
  the same 𝔭-adic size p^{−deg(Ḡ)/(p−1)}; so ϑ, r₂, r₁ of C₇ are indistinguishable at 𝔭. α-2's "geometric
  mean" reading holds only when ϑ is a unit outside 𝔭 (36/98 cases).
- ω-2 interlacing count (walled); ω-3 Gmix not a door gadget [PROVED given a numerical rank with gap 8.65];
  ω-3′ a door gadget needs an invariant dual block of corank ≥ 2; ω-4 G₂₇ vs Conjecture M; ω-5.
- Transfer audit K-ω1…K-ω10 (magic functions, Haemers, slice rank, support functionals, quantum capacities,
  interlacing, Grothendieck rounding, Elias–Bassalygo restriction, fusion categories, multiplier-invariant
  codes) — all KILLED, mostly "unchanged" re-citations of earlier seals.
- Localisation table: rank-type = Galois-symmetric (≥ 3.5); PSD at one real place = Galois-blind (ϑ; Las₂
  limit open); 𝔭-adic = symmetric; "only the last row is not sealed": a functional coupling the two
  positive real places asymmetrically (F_c, J, J′, parity balance). "That is a localisation, not a mechanism."
- Not verified by ω (stated): the Cayley structure of the Briët–Buhrman–Gijswijt graphs; Thompson
  interlacing and the valuation form of Chebotarev "used from memory".

---------------------------------------------------------------------------------------------------

## B.9 Adversarial audit of the Step-19 headline results (my reading of the proofs as written)

Method: I read each proof line by line in the file named and re-derived the short ones by hand. Where I
say "I re-derived" it is pencil-level checking plus one throwaway numeric check (roots of
y³+7y²−49y+49 = −11.5918, 1.27413, 3.31767; min h(e) = 0.02416 for e ≥ 1 and min h(−n)/n = 0.02810 with
α = 0.05; silent odd n ≤ 2001 = {3,5,9}; C1 dimensions 0, 0, 48, 768). I ran no SDPs. "Audited" below
means another seat or the lead re-derived it; "not audited" means only its author vouches for it.

**What these theorems are, in one sentence (applies to R7–R12):** they are statements about a *proof
format* — "a finite set of exact cohomomorphism relations among polynomial expressions in a fixed family of
graphs, used through monotonicity/additivity/multiplicativity of spectral points" — and show that this
format cannot force F(C₇) ≥ ϑ. None of them bounds Θ(C₇), and none excludes Θ = ϑ.

| Result | File / § | Proof in the file complete? | Steps asserted without proof; numerics; dependencies | Independent audit |
|---|---|---|---|---|
| **T1–T5** tight-fill structure | r7_tight_fill §2 | Yes (short). | Uses S6-5 (proved in r6_spectrum) and ϑ(H)ϑ(H̄) ≥ \|V\|. | Ω re-derived T1 as part of R7. |
| **T6** K₁, C₇ targets trivial | §2 | **No.** j = 0 proved; j = 1 is "exact enumeration over exponent sets up to 40 … [NUMERICAL]. A proof for all exponents is still missing." | Subsumed later by R7 (which gives all targets trivial in ℕ[C₇]) — T6 is not needed. | — |
| **R7** (ϑ-tight A⊠L ≤ A⊠R in ℕ[C₇], A vertex-transitive ⇒ trivial) | §4 | **Yes.** I re-derived all five steps (parts; rational fill polynomial ⇒ m divides ⇒ conjugate identity at r₂; χ̄_f budget Σw_eλ^e ≤ 1 with λ = 3.5/ϑ; Farkas weight h(e) > 0 for e ≠ 0; counting). | Standard facts used without proof: ϑ, χ̄_f multiplicative on ⊠ and additive on ⊔; ω multiplicative; χ̄_f is a spectral point. No numerics needed (the two tail bounds are analytic: 0.00496 for e ≥ 1, 0.0267n for e = −n). | Lead review §11; Ω PASS with own scripts (60-digit margins, HiGHS LP infeasible with χ̄_f, feasible without, feasible for C₅). |
| R7 corollary ("no finite set of such relations proves Θ(C₇) ≥ ϑ") | §4 | Yes, 4-line argument. | Scope is exactly ℕ[C₇] with one VT catalyst. | Ω. |
| **R8** (Galois curve; finite VT family with a σ positive on all ϑ-values) | §5 | **Yes.** Exact identity along the curve, conjugation of a rational-coefficient identity, convexity of Σw e^{−τe} with equal endpoints. I re-derived it. Does not use χ̄_f. | Hidden hypothesis made explicit by Ω: one embedding σ must be positive on *all* generators simultaneously. **The scope list in §5 was wrong as written**: "any graph whose ϑ-field is linearly disjoint from ℚ(cos 2π/7)" must be joint disjointness of the compositum (Ω's conductor-63 counterexample), and non-VT perfect graphs are covered by G0, not by R8. The file `r7_tight_fill.md` was **not edited** to reflect Ω's repair. | Lead §11; Ω PASS (theorem) / REPAIRED (scope). |
| **R8′** (any VT G with a conjugate in (0, ϑ(G))) | §16 | Yes ("R8 verbatim"). | Same positivity hypothesis on the whole family. | Ω PASS. |
| Odd-cycle classification {3, 5, 9} | §16 | Mostly: the reduction to "some odd k coprime to n with 1 < k < n/2" is proved; the case n ≥ 11 is one sentence ("the odd primes ≤ n/2 have product greater than n") **asserted**, with "table verified for n ≤ 45". | Ω supplied a clean proof (smallest odd prime p ∤ n + Bertrand) and checked odd n ≤ 5001; exact minimal polynomials n ≤ 25. | Ω PASS. Caveat (Ω): silence is **not power-stable** — C₉⊠C₉ is not silent. |
| **G0** (gadget equivalent to a VT graph is harmless) | §6 | Yes. | — | Lead. |
| **G1** (ϑ-cores not equivalent to C₇⊠C₇) | §6 | Rests on numerics: χ̄_f(core) = 12.000000 by LP (primal and dual agree) vs 12.25. | LP numerics; a direct CP-SAT fold search returned UNKNOWN. | Lead only. |
| **G2** (cores cannot be tightly filled from C₇-powers) | §6 | Proof is R7's Farkas with a smaller budget — fine. | **Rests on ϑ(core) = ϑ² exactly, which is numerical (agreement 2e-11)** — stated in the file. | Lead only. |
| **G3**, **N1** | §6–7 | G3 is a first-order observation. N1's "iff" was overstated and corrected in review to a transport condition. | — | Lead. |
| **G4** (one-sided linear gadgets eliminable) | §7 | Yes after the review fix (multipliers were swapped in the first version). | Uses R8 on the composed VT relation. | Lead only. |
| **C1 (r7 §8)** cores not ϑ-balanced | §8 | Numerical table (CLARABEL, 1e-7). | — | — |
| **C3**, **Theorem E** | §8–9 | C3 "iff" corrected to one direction. Theorem E: **scope corrected** — single-step reduction only; "a global extension by Zorn needs the lemma relative to every intermediate extension"; plus a "realisability caveat" (cross-multipliers must be graphs). So Theorem E is a partial reduction, not an equivalence. | Fritz's theorems cited from the literature; the boundary case "appears open" (literature search, not a proof of openness). | Lead only. |
| **R9** (Galois entropy J; monotone, additive, Galois on VT, Leibniz for gadget × VT) | §10 | Properties (1)–(4) have proofs that I could follow (push-forward via antiblocker, rational maps commute with σ, log-sum, pairing lemma). | (a) The definition needs "a number field K over which every affine hull in play is defined" with a **real** embedding extending ϑ₇ ↦ r₂ — existence is a hypothesis (it is one of the "doors"). (b) "A_G is semialgebraic over ℚ, hence defined over real algebraic numbers" is asserted. (c) The remark that (x′, σx′) pairs are dense is asserted; Seat Δ later *uses* it ("R9's density step") in Δ4. (d) Everything is conditional on **admissibility** (J < ∞). (e) The only concrete non-VT gadget discussed, the 42-core, is **not shown admissible**: its face is "numerically a single point", "no small-height ℚ(ϑ) relation at 6-digit precision", admissibility "needs an exact algebraic solution … not a small computation". So R9 was, at the time, a theorem with no verified non-trivial instance. (Round 8 supplies G₉ and D_{0..5}.) | Lead §11; Ω checked the push-forward, row-sum lemma, (U), (L). |
| **R10** (Galois affinity Φ_s; exact curve to all orders) | §12 | **Had a real gap, found by Ω**: the weakened admissibility (A_G^σ ∩ ℝ_{≥0} ≠ ∅) does not give Φ_s → ϑ(G) as s → 0, so the clause "every non-tight relation holds for small s" can fail. I found the same gap independently on first reading. Repair: use R9's support condition. Also "every affine hull in play" must include the components G⊠M. | With the repair, (a)–(f) are fine. **`r7_tight_fill.md` §12 still shows the unrepaired statement**; the repair exists only in `round7_c9audit.md` §2 and the round-7 board. | Ω REPAIRED. |
| **R11** (multiplicativity with a Galois-proportional factor) | §13 | Yes (row-sum lemma for all graphs; (U), (L); Hölder attained). | Needs σϑ(H) > 0 and the K-rationality set-up of R9. | Ω passed the lemmas. |
| **R12** (conditional multiplicativity) | §14 | Conditional theorem: "[PROVED, modulo the cited standard fact]". Its hypotheses (★x), (★z) are verified only in the cases R11 already covers. | The paragraph "why (★) is expected to fail" is "[lead analysis, not proved]". **Δ2 later showed (★x)/theta-body curvature is irrelevant at first order**, so half of §14's expectation is superseded. | Not audited by Ω (not in its list). |
| **Theorem BD** (Θ < ϑ ⇒ a monotone ϑ-derivation with D(C₇) < 0) | §15 | Proof is 5 bullets; original tag "[PROVED, assuming the one-sided derivative is finite]". Ω discharged the hedge (F₁(G,P) ≥ 1 ⇒ D(G) ∈ [−ϑ ln ϑ, ϑ ln(χ̄_f/ϑ)]). | **Rests on Vrana's interpolation theorem** (external: arXiv:1903.01857; in-repo Stage 34 Thm 34-T2.1, which is outside my partition and which I did not read) and on "on VT graphs P is uniform". Additivity/Leibniz of the *derivative* are one-line assertions. | Ω PASS + strengthened. |
| BD corollary; "first-order certificate would prove Θ = ϑ" | §15 | Follows from BD by Farkas. | — | Ω; Δ1 gives the closure form. |
| **F_c "spectral for some c > 0 iff α(C₇ᵏ) ≤ ϑᵏ(r₂/ϑ)^{ck} for all k"** | §15 | **Asserted in two lines** ("By Fritz Part I Thm 7.17 … and Strassen on ℕ[C₇]"). As stated it conflates two things: a spectral point taking the value F_c(C₇) on C₇ exists iff the code bound holds (true by Strassen duality — it is just F_c(C₇) ≥ Θ(C₇)); but F_c is *defined on all σ-positive VT graphs*, and that whole function being (the restriction of) a spectral point needs F_c(G) ≥ Θ(G) and all relations for every such G, which the C₇ code bound does not give. My reading: the "iff" is correct only for the single value on C₇. Not flagged by any seat. | No audit. |
| "F_c has no shortcut" (not PSD; not Galois transfer; not refutable) | §16 | Tagged "[PROVED as stated]" but these are three informal arguments, each leaning on earlier seals (B2.5, handoff §3A) — a survey of why known tools do not apply, not a theorem. | — | No. |
| C₉ arithmetic §17 | §17 | (a), (b) LP-verified/proved. **§17(c) "j ≥ 3" was withdrawn in §18, then §18 itself was REFUTED by Ω**, which restored j ≥ 3 for a different reason. | §18's "smallest integral fill" is wrong (27-vertex piece impossible). **The file still contains §18 unmarked.** | Ω. |
| **Γ-1, Γ-1′, Γ-2, Γ-3, Γ-4** | round7_galois | Proofs written; Γ-2 is an explicit exact object verified in ℚ(cos 2π/7) by a standalone script; lead re-checked feasibility/value; Ω re-checked the convolution step, the ε-floor, and all 400 lines of ℤ₇⁴ by direct search. | **Scope gap stated by both Γ and Ω:** the no-go covers per-orbit constraints satisfied by all positive functions with norm ≥ 1; *exact per-line integer realizability* is not covered (Γ: "[HEURISTIC]"; Ω: a sketch "should fall to the same ghost"). Γ-1(d) relies on "X_Lov^{⊗k} is Delsarte-feasible with value ϑᵏ" (prior seal). **Conjecture Γ-C (every fixed shadow dimension r is blind) is open; the r = 2 test was never run.** | Lead + Ω. |
| **Δ1** (closure form + dichotomy) | round7_derivation | Short proof; fine given BD with Ω's finiteness. Part (b) is a separation argument on finitely many generators "extended by Leibniz" — on ℕ[𝒢] only. | — | Not separately audited. |
| **Δ2** (first-order one-sidedness; criterion) | same | Proof sketched; Ω confirmed DV/Sion and both directions of the criterion. | — | Ω. |
| **Δ3** (dual Galois entropy J′) | same | Tagged "[PROVED; the sup-form and the upper bounds assume Slater]". Six properties each with a 2–4 line proof. | Slater condition assumed, not verified on any gadget in round 7. | **Not audited**: Δ asked Ω to red-team "J′ monotonicity via the pull-back" in its last board post; the board contains no reply. |
| **Δ4** (mixed bounds, Sandwich) | same | Tagged "[PROVED, modulo R9's density step with Ω's support repair, and Slater]". The J lower bound uses an "LP duality gives w* ∈ aff W_H with c·σw* ≥ b" step that Δ itself asked to have red-teamed. | Depends on Δ3, on the R9 density remark, on Slater. | **Not audited** (same unanswered request). β later uses Δ4 and Δ6 "as stated by Seat Δ". |
| **Δ5** (gap theorem) | same | Two-line proof from monotonicity; fine given Δ3–Δ4. | Inherits Δ3/Δ4's hypotheses. | Not audited. |
| **Δ6** (symmetrisation) | same | One-line convexity argument; fine. | — | Used by ω, β. |
| Δ's gadget claims | same §3 | G1 (C₇⊔C̄₇ + matching): face "single point … [VERIFIED numerically, 1e-10]"; "split hence Galois-tight [PROVED]". **Gmix "coupling direction lies in L_{Gmix²}" [NUMERICAL, solver status optimal_inaccurate] — WITHDRAWN in round 8 (artefact of size √(solver error)).** D_{0..5}: ϑ = ϑ₇² [NUMERICAL 1e-9]. | Conjecture Δ-C1 open in round 7; proved under (H×) by β6. | β, ω. |
| **Lemma C1 (r8)** rational part of the C₇ⁿ face | r8_coupling §2 | Yes, 5 steps; I re-derived it and the dimension formula. | **Entirely dependent on Stage 26's face theorem** (V_n = span{χ_t : t ∈ Z*_n}; `stage26_theta_c7/dual/cycle4_theta_face/README.md`, outside my partition, not read by me). The file's own correction limits its meaning: it constrains rational points *inside* aff P_n only; codes are never there. | Not audited by a seat (round 8 seats were told to "cite, do not re-derive"). |
| O-Las, Lemma G1, G2, §7.2 | r8_coupling §6–7 | O-Las is an observation. G1/G2 have short proofs ("probably standard"); §7.2's collapse is argued via a Schur complement with "an exact identity" asserted, not displayed. | Las₂ values come from Stages 23/38/41 (not my partition); the n = 4 lower bound is "conditional on A41-1". | γ-6 re-derived by lead via G1. |
| §7.5 lift check | r8_coupling | "[NUMERICAL, SCS only]" — the file says Clarabel could not be used, SCS accurate to ~0.004. Variant C tested with one choice of y^H only. | Single solver. | No. |
| **α-1** (p-adic Schatten wall) | round8_arith | Soundness (a),(b) proved (Thompson interlacing / max–min). The wall (d) is "a proof by reuse of the Stage 38 argument … I re-derived each of its four steps … but did not have it independently audited". | Depends on Stage 38 Thm CS38-Submod-Wall (not my partition). | ω says it checked the hinge step and re-read Stage 38 §3.2 "line by line"; the lead "Not checked". |
| **α-2, α-3, α-4, α-5** | same | Short exact proofs; α-2 verified exactly for n = 5…13. α-5's "Reading" paragraph is [HEURISTIC]. | α-2's "geometric mean of conjugates = linear-code bound" is special to cycles (ω: 36/98 circulants). Thm G15 (linear-code bound) is from `upper_attack_v6/gen5`, not my partition. | ω; lead checked the p = 7 identity by hand. |
| **β1** kernel containment | round8_pairs | Yes; ω re-derived. | — | ω. |
| **β2** rigid gadgets | same | "[PROVED, given Δ6 and Δ4 as stated by Seat Δ]" — inherits un-audited Δ4. | ϑ(D_{0..5}) = ϑ₇² is [NUMERICAL, 1e-9]; the closed form J(D_{0..5}) = ϑ₇²(2τ* + 0.4770) is conditional on it (the board post says 0.4768 — two values in the same seat's outputs). | No. |
| **β3** linear formula for the excess face | same | Proof under (H×) is 4 lines and fine; without (H×) only "⊆". | **(H×) is checked numerically pair by pair** (SDP sampling of face dimension); it *fails* on C₅². | No (β asked ω to attack; no reply on the board). |
| **G₉ and the J-defect** | same | **Not a proof.** Own tag: "[NUMERICAL on exact algebraic data; one solver-free certificate]". Chain: (i) ϑ(G₉) = 1 + ϑ(C₇) and X ∈ ℚ(ϑ₇) by 60-digit solve + PSLQ ("An exact (symbolic) proof … Not done"; the σ(X)σ(Z) = 0 cross-check is unavailable because the dual is not unique); (ii) single-point face by √δ scaling; (iii) (H×) for G₉² "holds numerically" (SDP-sampled dimension 20 = formula); (iv) J(G₉²) = 29.30682 from **one solver with status optimal_inaccurate**; (v) the "solver-free" pair (29.32320 < 29.32871) is feasible only if P_{σL}(ρ⊗ρ) really lies in σ(L), i.e. only if the linear formula gives L exactly, i.e. only given (iii). So the defect (≥ 0.0055 solver-free; 0.0219 by solver) **rests on PSLQ identification + numerical (H×)**. | Lead verified only ϑ(G₉) = 4.31766721 = 1 + ϑ₇ and α = 4 by two solvers ("β reports (not re-derived by the lead)"). ω was asked to attack the PSLQ identification and (H×); **no reply**. |
| "Δ's right-hand door is real" | r8_coupling §8.2, WORKING_STATE | A conclusion from the G₉ numerics; and even granted, "a defect is necessary for a certificate, not sufficient" (β) and "J failing Leibniz does not open the BD door" (Ω). No ϑ-tight relation with G₉² on its right side is known. | — | — |
| **β5** dual face = diagonals | round8_pairs | Proof written (3 steps) "for face points with positive coordinates". | Checked on a scan of 111 small graphs. | **Not audited** (β asked ω to attack the diag argument; no reply). |
| **β6** (J′ exactly Leibniz under (H×)) and its corollary | same | Proof written under four hypotheses: strict complementarity of G, H; positive relative-interior face points; **(H×)**; span W = 𝔡 for both factors; the corollary additionally assumes Δ3's Slater condition and "(H×) on every monomial". | For ℕ[C₇] the corollary cites "Stage 26 proves (H×) for all powers" (not my partition; not checked). For ℕ[C₇, G₉] it is "on the numerical evidence for (H×) at degree 2" only. | **Not audited.** |
| **Conjecture β-H** | same | Conjecture: "Evidence: four pairs above; counter-evidence: none; proof: none." | — | — |
| **β6 lemma (disjoint-field gadgets neutral)** | same | Short proof via linear disjointness (cubic Galois field of prime degree). Fine. | — | No. |
| **P1, γ-2, γ-4, γ-4′, γ-5, γ-6** | round8_parity | P1, γ-2, γ-6 have complete short proofs (γ-6 re-derived by lead). γ-4 is "[PROVED, given Stage 26]"; γ asked ω "does Stage 26's proof really apply to X^a, whose diagonal has an atom 1/M at a and zeros on N(a)?" — **no reply on the board**; lead: "Not re-derived by the lead: γ-4, γ-4′, P1, γ-2, the n = 3 class table". γ-5 is LP/linear algebra (one seat). | γ-4 depends on Stage 26; measurements depend on the Stage 41 engine (ADMM residuals 5e-6) and the 33-code classification file. | Partial. |
| **ω-1** | round8_outside | Proof in 4 steps; step 3 is "Chebotarev's lemma, valuation form", **used from memory** ("standard … with ω-1 checked numerically on 98 cases"). | Lead: "Not checked by the lead: ω-1's proof, the corank criterion." | 98/98 numeric check only. |
| **ω-3** (Gmix not a door) | same | "[PROVED given a numerical rank with gap 8.65]". | Numerical rank (gap is large). | β independently. |
| K-ω5 remark (Briët–Buhrman–Gijswijt graphs are abelian Cayley on ℤ₂ᵐ with Θ < ϑ) | same | **Recalled, not verified**: "I confirmed the abstract, not the construction." The first board post states it without the hedge. | External. | No. |

**Summary of the audit.** Complete and independently audited: R7, R8 (formal statement), R8′ + odd-cycle
classification, BD (with Ω's finiteness), Γ-1/Γ-2 (within their stated scope), β1, γ-6, Thm D1/D2 (round
3), U1/U2 (round 5), S6-3/S6-7/S6-8 (round 6), B1/B2.5 (round 6, lead proof-read). Repaired after audit:
R8's scope list, R10's admissibility. Conditional or resting on numerics or on un-audited steps: G1/G2
(numerical ϑ(core) = ϑ²), R9–R11 as applied to any actual gadget (admissibility; real embedding), R12
(conditional), Δ3–Δ5 (Slater; density step; never red-teamed), β2 (inherits Δ4), β3/β6 ((H×), numerical),
the G₉ J-defect (PSLQ + numerical (H×) + one inaccurate solve), γ-4 (Stage 26; unanswered red-team
question), ω-1 (lemma from memory), α-1(d) (reuse of a Stage 38 proof). Wrong and still in the files
unmarked: r7 §18 (C₉ fill), r7 §5 scope bullets, r7 §12 weakened admissibility, r7 §14's (★x)
expectation, round7_derivation §3 Gmix conclusion (the withdrawal is recorded in r8_coupling §7.8 and
round8 reports, not in round7_derivation.md itself).

## B.10 Ledger of corrections, withdrawals and refutations recorded in the partition

Steps 12–18:
1. Step 15 Thm 15.2 lower bound ϑ̄ᵏ ≤ α_tr(G_S): FALSE at k = 1; corrected in Step 16 (Thm 16-B2, Kill 16-1D).
   `STEP15_REPORT.md` line 22 unchanged.
2. Step 16's "Step 17 pivot" (restrict Q(ξ) to the 3-D core-free span): sealed by Step 17 Thm 17.2.
3. Step 18 "C23¹⁰ = 135,105 / +416" → "135,092.55 / 135,093 / +404" (synthesis "precision fix"; track report
   keeps the old numbers).
4. Step 18 "primal" ϑ values 368.5398 (G₇₁₀) and 368.9432 (G_bridge900): SCS overshoots above the
   certified upper bounds (Step 19 Track M; lead-verified ϑ(G₇₁₀) ∈ [368.510472, 368.511006]).
5. Step 18 Thm 2C-1 itself corrects a "12-stage-old misconception" about Stage 29's Open Lemma S29-MacroSOS.
Step 19, rounds 1–5:
6. Brief: threshold 367.5485 → 367.549380 (asymptotic constructor); record d=6 "1,118 not 1,109"; ports
   "(2,1)" → "(1,5)" (Track M).
7. Track H data misstatement (ports 553, 575 meet the other side in 2 vertices, not 5–6); H1 proof replaced
   by a simpler one (red-team). H-fact 6's interpretation "must come from long odd cycles" — UNSUPPORTED.
8. "PP holds in the B-dominant regime" and Conjecture OSL-B — REFUTED (red-team; prover_osl).
9. Port-capacity round-1 "each port acts like a heavy pentagon; excesses sum to ≈ 1.45" — retracted as a
   vertex-level statement (round 2).
10. "New record α_w(H₆⁴) ≥ 18,185,407,553" — never reproduced or saved; verified value 18,185,404,993.
11. Dual-algebra wording "the only known graph with Θ < ϑ is G₂₇" — false (red-team).
12. Stage 36 "B1 retirement" of H₆ on m ≤ 4 data — shown to be a fixed-m artefact (no m ≤ 15 can decide).
13. WPSS conjecture (Θ_w(C₅) = √α_w(C₅²)) — stated and REFUTED/withdrawn in round 3.
14. Strong CORNER (κ = 0) — REFUTED in round 4 (Thm C1).
15. Track M "whole frames barely move ϑ" / synthesis "larger frame unions still add nothing" — wrong for
    K ≥ 6 (lead, r5 board; synthesis §6b).
16. Round 5 Seat T: "nested acceptance ⇒ lossless" REFUTED by own test; "parts < 7 do not help" wrong;
    "both c(7) and c(8) needed" → only c(7). Seat U: c(3) ≤ 367.576692 superseded by 367.574100; H₆ m=6
    log "≤ 368.29" exceeds the trivial bound. Seat C: uint8-overflow LNS bug (no file kept). r4's Lemma 3.1
    (≤ 2 patterns per level) is broken by blocked patterns (T).
17. Synthesis §9 calls the round-5 U/T outputs "stopped mid-run … unreviewed" — yet they contain finished
    reports and certificates; conversely those certificates were never lead-verified.
Rounds 6–8:
18. r6 framing "Θ = ϑ needs a limit object; no finite object can witness it" — wrong (Prop S6-4); marked
    in the framing file and in r7 §0.
19. "Rank-completeness at C₇" (round-6 convergence question) — not a reduction, restates Θ = ϑ (r7 §0).
20. Seat B's capture-ratio contrast — killed by Higman–Sims, retracted. Seat B's SRG criterion needed the
    SRG hypothesis stated (Seat A).
21. Seat A: "quietness is an unproved hypothesis" — wrong, corrected (Stage 26 proves Q(a)).
22. Seat S: area percentages restated as absolute; A1/A2 squeeze relations FALSE.
23. Seat Γ: "killed iff some m" → "killed if"; own exact-verifier first failed on an over-strict assert.
24. r7 review (§11): N1 "iff", G4 typo, C3 "iff", Theorem E scope, R9 door list (second-order cuts), core
    numerics wording — all corrected in place.
25. Ω: R8 scope list REPAIRED; R10 REPAIRED; §18 REFUTED; §18's "minimal ϑ-core of C̄₉ has ≥ 4 vertices"
    → exactly 9; BD hedge removed; "Galois-silent ⇒ finite certificate possible" killed as a principle for
    general VT graphs. Ω's C₉³ compute request WITHDRAWN (never run).
26. Δ: "non-proportional ⇒ door" killed (G1 split); "Galois-proportional is the right harmlessness notion"
    → Galois-tight; "(★x) can break first-order Leibniz" killed.
27. r8: Lemma C1's first "meaning" overclaimed (corrected same day); T-r8 Fourier-shell target KILLED;
    §7.5 item 4 WITHDRAWN (§7.6); §7.8 item 1 (C₇/G₂₇ "opposite directions" as evidence) corrected in §7.9
    (forced by χ̄_f(G₂₇) = ϑ); "Las-ϑ ⇒ constant degree cannot decide" needs every fixed level (Las₃(C₇²) = 10
    < Las₂ = 10.0167); **Seat Δ's "Gmix is a door gadget" WITHDRAWN** (solver artefact).
28. Round 8 seats: β withdrew Conjecture β-C; ω corrected its door-gadget criterion (corank ≥ 2) and two
    rounded numbers; γ withdrew the G₂₇ inference, the Galois reading of P1, "X* supergraph face is a
    point", and remark K8; Conjecture M killed as a general law (false on C₅ at 2→3; impossible on G₂₇);
    α's "Galois-averaged" reading holds only for cycles; ω's K-ω10 own attempt killed by a 3-point
    counterexample. Stage 38 D1 §2.1 erratum (η₁(±3) = 0.24698) recorded but not applied (read-only).
