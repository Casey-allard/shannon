# Step 23 Convocation — seat `probabilist` (task-33): probability & statistical physics

**Seat:** probabilist · **Date:** 2026-12-16 · **Anchor:** origin/main `58723bb` · **Dir:** `research/06_socratic_steps/socratic_step23_convocation/probabilist/`
**Read:** STEP23_BRIEF; ROUND7_TRAcial; ROUND5/6_SYNTHESIS; BLACKBOARD; HYPOTHESIS/KILL/ASSUMPTION ledgers; WORKING_STATE tail; PROBLEM_ANATOMY_PHYSICS; `wave1/stat_mech/README.md` + `ROUND3_DEEP.md`; `stage30.../S30_1_COUPLING_LAMBDA.md`; `stage29.../S29_B_MG_ANTIPODAL_SHEAF.md` §1; `stage28.../ATTACK3_EXACT_MECHANISM.md` §2.1–2.4; `round6/archive_synth/README.md`; memos of conjecturer, algebraic_geometer, combinatorics_architect, proof_architect.
**Own files:** `verify_formula.py`, `verify_formula2.py` (first-principles Λ₁, Λ₂), `p2star_find.py` (p₂* reproduction), `lp_ascent_more.py` (n=3 search), `n4_lean.py` (n=4 search), `budget.py`/`budget2.py`, `inspect_p2.py`, `inspect_p1.py`, `summary.json`, arrays `q1_p1.npy`, `p2star.npy`, `p3_best.npy`. CPU only; no commits.
**Corridor unchanged:** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ = 3.3176672073940954.

## 0. One screen

- **Field verdict.** Probability / statistical physics has **no new all-d upper-bound mechanism this round**: every tool in the inventory is either sealed by the record (G0, annealed–quenched gap, RSB/liquid, RG, Borell, Lee–Yang) or is a *reformulation* of the coupling-constant program (Thm R30-1) — the only all-d quantitative probability object with positive finite-n data. This memo adds **no Θ bound**; it sharpens that one live object and states a falsifiable prediction about it.
- **New here:**
  1. **[Proved + re-derived] Initial-slope quadratic.** With M_n = {p∈Δ(ℤ₇ⁿ) : p̂(ξ)=0 for all ξ∈{0,±1,±2}ⁿ∖0} (the Lovász-optimal face), S₁ = {ξ : exactly one coordinate ∈{±3}}, and Q(p) := (ϑ/7)^{n−1}·n⁻¹Σ_{ξ∈S₁}(∏_{k≠j(ξ)} ŵ_{u₁}(ξ_k))|p̂(ξ)|², one has exactly
     **Λ_n(u₁⁺) = (ϑ/7)(2u₁ − Q_n)**,  Q_n := max_{p∈M_n} Q(p),  2u₁ = 1.109916.
     Derived from the definition (not from the record's formula); p₁, p₂* and Λ₁, Λ₂, Λ₃ reproduced independently (§2).
  2. **[Numerical] New searches past the record.** n=3: 48 seeds (2 product blocks incl. p₂*⊗p₁, all 6 coordinate permutations of p₂*⊗p₁, 40 random LP vertices), each ×3 perturbations (t=0,.05,.15 = 144 LP-ascent runs): never exceeds the product value Q₃=0.672333 (Λ₃=0.207394). n=4: the LP linearisation at the product seed p₂*⊗p₂* returns Q=0.700521 — the seed is a local max (no ascent direction; 441-support vertex, same objective).
  3. **[Conjecture P1] Block-product saturation.** Q_{2k}=Q₂, Q_{2k+1}=((2k)Q₂+Q₁)/(2k+1); hence Λ_{2k}=Λ₂=0.1940341, Λ_{2k+1}=((2k)Λ₂+Λ₁)/(2k+1) and **Λ_∞ = 0.1940341 > 0**. Kill: any p∈M₃ with Q>0.672333, or p∈M₄ with Q>0.700521.
  4. **[Conjecture P2 / budget].** If Λ_n(s) ≥ Λ_∞ on the liquid branch up to the freezing onset s_c, then the Clausius–Clapeyron budget δ_lo=0.01789035 forces **s_c ≥ 0.60856**. The record's heuristic s_c≈0.59–0.61 is consistent and tight (flat Λ=0.194 to s=0.61 overshoots δ_lo by 2.6%; to s=0.60 undershoots).
- **Cross-pollination:** §5 — the conjecturer's route list omits the coupling-constant route; AG-1 θ-rank and CA-1 Bragg spike compared with the structure of p₂*.
- **Honest negatives:** no new all-d inequality; LP-ascent is a heuristic (max, not proof); Q₂ is only bracketed [0.700521, 0.816417] ⇔ Λ₂∈[0.139106, 0.194034].

## 1. Probability / statistical-physics ledger: what is closed and why

| mechanism | state | decisive fact / pointer |
|---|---|---|
| random sets / first moment (annealed) | [Refuted] | random subset at density ρ=η(ϑ/7)ⁿ is flat with weighted conflict degree ≈η (G0, Stage 34): every soft/conflict-tolerant functional is blind; the plain first moment threshold is c=7/3 (Bethe) |
| second-moment / entropy method / Shearer | [Refuted] | all single-marginal and clique-cover entropies → 3.5 (Kahn–Lovász), ≥ϑ for LP/type-LP (Q-Ψ closed d≤12); EKR-type compressions absent |
| annealed Gaussian spin glass + Guerra 1RSB | [Refuted at first test] | exact HS representation exists (S28 Thm 3A.1b) but annealed–quenched gap = (α_n−(7/3)ⁿ)/(2n) = .333, 1.139, 3.383 at n=1..3 → not o(n); Guerra m∈(0,1) only bounds the quenched value (sign obstruction) |
| RSB / overlap order parameters | [Refuted] | exact optima are liquid: 980 d=2 optima, 20 translation orbits, overlap fills 0..9 (mean .203), no clustering; 1-vertex deformable V_FP(k)=α |
| real-space RG / block decimation | [Refuted] | all linear decimations scalar×W or W²; W→W² flows to trivial uniform fixed point; eigenvalues do not match e^{−δ} |
| Gaussian / log-Gaussian fields | [Refuted] | Borell caps all correlated Gaussian/Log-Gaussian fields at 2.4339 / 2.8316 (Stage 18 Thms 1A, 4B.3) |
| hard-core phase transition, Lee–Yang, cluster expansion | [characterised, not a bound] | first-order freezing at s_c(d)≈0.59–0.61 for d≥5; Lee–Yang zeros pinch at e^{−O(n)}; exact coupling-constant identity Thm R30-1 is the surviving quantitative object |
| SDPI / Mrs Gerber / entropy-PFR (Door 5/H4) | [partly executed; not closed] | exact 1D spectrum s*=cos²(π/7)=.811745 etc. (S29-B1); 16× stop-band contraction; entropy-PFR reduces to almost-linear capacity but no contradiction (S29-B2); candidate inequality never written |
| holonomy / defect flux | [first profile done; no violation] | Γ₁=d₁=1/3, Γ₂=d₂=.4 exact; Γ₃≥.340, Γ₄≥.141 vs d₃=.455, d₄=.204; Q_N≤0.3647 limsup consistent, no violation |
| martingale / optimal transport | [no surviving instantiation] | transport/Schur concavity is Hamming-specific (weighted C5 transfer fails); Klartag torus-martingale curvature ≤1/(2L²(N+1))→0; no new OT inequality |
| fractional moments / Rényi θ_α | [Refuted] | every θ_α ≥ θ (Mghirbi–Douglas 2026); all known spectral points =θ except Li's O, O_p (live, §4) |
| entropy-power / Brascamp–Lieb on W_{s0} | [not executed — the one unrun door] | H4/Door 5: a *nonlinear, tensorising* inequality on the full-support W_{s0} kernel; must vanish on C₅^{2m} (Λ=0 there) and be positive on C₇; no candidate exists |

**The one probability-native all-d target.** By Thm R30-1, with m_n(s)=min_{p∈Δ}pᵀW_s^{⊗n}p and Λ_n(s)=s m_n′(s)/(n m_n(s)):
  (1/n)ln α_n = ln ϑ − ∫_{u₁}^{1} Λ_n(s) ds/s,  u₁=1/(2cos(π/7)).
A Θ<ϑ proof from probability is exactly a uniform-in-n positive lower bound on this equilibrium conflict — equivalently ∃s₀∈(u₁,1), c>0: m_n(s₀)≥c^n ∀n. All conic relaxations give c=1/ϑ (θ-ceiling); the proof must use p≥0 *nonlinearly* (record: 'positivity is a strictly rank-one phenomenon'). No such inequality is in the record; §2 gives the only finite-n quantitative data point on it that is not a relaxation.

## 2. P1 — the initial-slope quadratic on the Lovász face (exact statement + numerics)

**Definition (verified).** ŵ_{u₁}=Fourier spectrum of W_{u₁}=I+u₁A(C₇): ŵ(0)=7/ϑ=2.10991626, ŵ(±1)=1.69202147, ŵ(±2)=0.75302040, ŵ(±3)=0. M_n = {p∈Δ : p̂(ξ)=0 ∀ξ∈{0,±1,±2}ⁿ∖0} (the minimiser face of m_n(u₁)). For ξ∈S₁ (exactly one coordinate ±3) let j(ξ) be that coordinate. Then
  Λ_n(u₁⁺) = 2u₁ϑ/7 − (ϑ/7)ⁿ·n⁻¹ Σ_{ξ∈S₁} (∏_{k≠j} ŵ_{u₁}(ξ_k)) |p̂(ξ)|² = 2u₁ϑ/7 − (ϑ/7) Q_n,
where Q_n := (ϑ/7)^{n−1} max_{p∈M_n} n⁻¹Σ_{S₁}(∏_{k≠j}ŵ)|p̂|²; 2u₁ϑ/7=0.52604754, ϑ/7=0.47395246, 2u₁=1.109916. Q_n∈[0,2u₁] (Λ_n≥0). [Proved: envelope theorem on m_n, the derivative term is Σ_j λ′(ξ_j)∏_{k≠j}λ(ξ_k), non-zero only on {0}∪S₁; verified numerically against a direct pᵀ(∂_sW_s^{⊗n})p computation at n=1,2.]

**Independent numbers (this session).** `verify_formula.py` builds W_{u₁}^{⊗n}, computes m_n and m_n′ directly, and confirms Λ₁=0.23411318 (p₁ support 5: `K₁+P₄`, values .2417,.1076,.1076,.2417,.3014), Λ₂=0.19403411 (p₂*). `p2star_find.py` reproduces the record's 21-vertex p₂* from scratch by LP ascent (Q₂=0.70052055, Λ₂=0.19403411, support 21, values {.00744,.03757,.05099,.06771,.08443}); H(p₂*)=2.8465 vs log49=3.8918; ‖p₂*‖²=.06317; marginals [.173,.122,.1503,.1503,.122,.173,.1094] (non-uniform). `verify_formula2.py` confirms the weighted sum equals the record's formula: n=1 S=0.615957; n=2 S=1.478040.

| n | Q_n (record convention) | Λ_n(u₁⁺) | source |
|---|---:|---:|---|
| 1 | 0.615957 | 0.234113 | exact (p₁) |
| 2 | 0.700521 | 0.194034 | p₂* (§), lower bound 0.139106 certified (K₁ SDP) ⇒ Q₂∈[0.700521,0.816417] |
| 3 | ≤0.672333 | ≤0.207394 | product p₂*⊗p₁; our 144-run LP-ascent finds no larger Q |
| 4 | ≤0.700521 | ≤0.194034 | product p₂*⊗p₂*; our LP linearisation at the seed returns the same Q (no ascent) |

Record: nΛ_n(u₁⁺) is subadditive (Track 30-2), so Λ_∞=inf_n Λ_n→lim Λ_n; products give equality in the subadditivity. Since Q₃<Q₂, Q_n is *not* monotone; the best bound is the n=2 value.

**Conjecture P1 [Conjecture].** Block-product saturation: for every n, Q_n = max over partitions of n into blocks of sizes 1,2 of the block-average, i.e. Q_{2k}=Q₂, Q_{2k+1}=((2k)Q₂+Q₁)/(2k+1) (equivalently Λ_{2k}=Λ₂, Λ_{2k+1}=((2k)Λ₂+Λ₁)/(2k+1)); **Λ_∞=Λ₂=0.19403411**. Reading: the whole all-d obstruction is a *two-coordinate molecule* p₂* (a 'rotated bump' of 21 points); no genuinely higher-dimensional law is needed. This would mean the first-order freezing is already captured by a 2-body object, and the 'stabilisation' question of S30 §3.3 has the affirmative answer.
**First tests:** (a) done — LP ascent at n=3 (48 seeds/144 runs), n=4 (seed); (b) n=5 from p₂*⊗p₂*⊗p₁; (c) certify p₂* optimal *exactly* at n=2 (the record's certified lower bound 0.139106 is far from 0.194034; an SOS/dual certificate for 'Q(p)≤Q₂ on M₂' would settle the only non-product datum); (d) prove a marginal-'compression' inequality reducing Q_n to Q₂.
**Kill:** any p∈M₃ with Q>0.672333 (i.e. Λ₃<0.207394) or p∈M₄ with Q>0.700521 (Λ₄<0.194034). **Calibration:** C₅^{2m}: Λ≡0 exactly (record), so a P1-type law must be C₅-invisible; C₆: Λ≡0. No G27 statement (this is not a spectral point).

## 3. P2 — Clausius–Clapeyron budget vs freezing onset

[Numerical, exact arithmetic] δ_lo=ln(ϑ/Θ_lo)=0.017890352; δ=ln(ϑ/Θ)∈[0,δ_lo]; δ_n=ln(ϑ/α_n^{1/n})=∫_{u₁}^{1}Λ_n ds/s. If Λ_n(s)≥Λ_∞=0.1940341 on [u₁,s_c], then 0.1940341·ln(s_c/u₁) ≤ δ ≤ δ_lo ⇒ **s_c ≥ 0.608560**. Flat Λ=0.194 to 0.61 would give 0.018349 (2.6% above budget); to 0.60 gives 0.015142. Record heuristic: s_c(d)≈0.59–0.61 for d=5..8. So the data sit at the edge: if block saturation (P1) holds and the profile is flat to the transition, the freezing onset is pinned to ≥0.6086. At d=2 the liquid branch [u₁,0.575] carries only 13.1% of δ₂=0.047969, so a flat-branch profile is *not* what happens at small n; P2 is a large-n consistency condition, not a theorem.
Falsifier: a large-n equilibrium profile with Λ_n≤0.194034 throughout [u₁,s_c] and s_c<0.608560 (would contradict the C23 lower bound).

## 4. Live-lead notes (non-negative-language audit)

| lead | probability content / action |
|---|---|
| coupling-constant initial slope Λ_∞, χ_n, s_c | **the only probability-native lever** (P1,P2); see §2–3 |
| ILas₂(C₇³)∈{33,34} | none: finite integer feasibility; probabilistic link is only the flat-extension (Curto–Fialkow) reading (AG-2) |
| Li O(C₇) indefinite-S SDP | none: finite 7×7 Hermitian witness; note O(C₇)<θ would settle Branch B without any probability |
| mixed-LM (L_int) | no probabilistic input; (L_int) is a convexity statement about (1/d)log Ψ_{d,k}; pointwise log-concavity already false (proof_architect O1f), so only minimiser-level arguments can work |
| θ-ceiling d=4 | dual witness: exactly the statement that the conic (DNN/LP) dual cannot beat θ; the failure of all conic relaxation is what forces the 'nonlinearity' in §1 |
| char-7 M2 | none |
| SDPI / EPnI (Door 5, H4) | **unexecuted**; the only concrete candidate inequality on the board besides coupling-constant; calibration: must be exactly tight on C₅^{2m} (I₅^m: Y₁ uniform), match S30's 505/49 at C₇²; no candidate yet |

## 5. Cross-pollination (memos read: conjecturer, algebraic_geometer, combinatorics_architect, proof_architect)

- **conjecturer (task-31).** Their route list conditional on Branch B (new classical spectral point .20 / entanglement-assisted .20 / weighted-pentagon .20 / unbounded-level SDP .15 / direct structural .25) does **not name the coupling-constant route (Thm R30-1)**; I would add it to 'direct structural'. Their W4 ('first proof not an unbounded-level SDP limit', .85) and W10 (arithmetic essential .65) are *supported* by P1: block saturation would make the missing object a two-coordinate **quadratic-form/positivity** fact about the explicit 21-point law p₂*, not a spectral point. Cheap decisive falsifier they price at .20 (O(C₇)<θ, Li SDP) is orthogonal to this seat.
- **algebraic_geometer AG-1 (θ-rank τ).** If Θ<θ then τ(C₇ⁿ)→∞; P1 gives the complementary picture on the *primal* side: the initial-slope obstruction is reproduced already at n=2 by a rank-one-ish 21-atom law. AG-2 flat extension is the determinantal form of the same 'integrality' the coupling-constant data need. I would pair P1 with an exact n=2 optimality certificate (SOS/dual) rather than a bounded-θ-rank search.
- **combinatorics_architect CA-1 (Bragg spike).** Exact optima have a *mixed-support, high-weight* Fourier spike (|Ŝ(ℓ)|/|S| up to .674 at d=5) and are flat in every coordinate direction. Note p₂* (a probability law on the Lovász face, not a code) also has its largest Fourier amplitudes at mixed-support characters (±1,±3),(±3,∓1) (|p̂|=.591) — different object, same 'mixed-support character' flavour; a shared 'affine marginal' mechanism is worth one test (AMR on the p₂* face: do optimisers of Q_n concentrate on an affine hyperplane of frequency space?).
- **proof_architect (task-30).** Their (L_int)-alone reduction removes (E′) from the obligation list; the (UB) obligation (∃θ₀: lim h_d(θ₀)<logϑ) they name is an all-d **upper** bound — exactly the kind that the coupling-constant/lower-bound machinery cannot supply. Their (L_int) data cliff at d=7 (Ψ₇₆≥4026 vs 3786) lives in the same 'first-order transition' window as s_c; no direct fusion found.
- **Seat pairing that would pay most:** `optimization_architect` — the natural next step after P1 is an exact certificate/verification of the n=2 optimum (QCQP dual / SOS on M₂) and a proper global search at n=5, both SDP-adjacent. `number_theorist` for the char-7 side is unrelated to this memo.

## 6. Reproduction

On wick, `cd research/06_socratic_steps/socratic_step23_convocation/probabilist && CUDA_VISIBLE_DEVICES= /home/callard/shannon/.venv/bin/python -B <file>`:
`verify_formula.py` (direct m_n, m_n′ → Λ₁,Λ₂), `verify_formula2.py` (weighted-sum formula), `p2star_find.py` (LP ascent → p₂*, Q₂), `lp_ascent_more.py 3` (48-seed/144-run n=3 search), `n4_lean.py` (n=4 LP step), `budget.py`/`budget2.py` (δ_lo, s_c). `summary.json` holds the quoted numbers. All writes confined to this seat dir; no commits; CPU only.

**Decision for the lead.** Treat P1 as a **conjecture with falsifier** (not a result): its value is that it turns the live all-d initial-slope question into a finite, checkable statement about a 21-point measure, and it predicts Λ_∞=0.194034 and s_c≥0.60856. Neither P1 nor P2 moves the corridor.
