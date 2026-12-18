# OPERATION C₇ CRASH — Phase 3 · seat `wild-fallback` (task-61): FALLBACK / WILD MECHANISM SEARCH

**Date** 2026-12-16 · **Anchor** origin/main `9bdadb2` · wick, CPU only, no commits · `research/07_mechanism_campaigns/operation_c7_crash/phase3/wild-fallback/README.md`
**Corridor (unchanged):** 3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ θ := 3.3176672073940954.
**Read:** PHASE0/1/2 syntheses; phase2 {entropy-mechanism, proof-architect3, red-team3, wild-mechanism, arithmetic-mechanism, rigidity-mechanism, fresh-eyes2}; phase1 itgap-proof, bias-sdp; Step-23 AG-1/θ-rank; Stage-41 Las₂ report. archive_search run on θ-rank, exchangeable Lasserre, tracial, Schrijver, projective rank, theta-body hierarchy, slice rank, additive energy, hypercontractive, diametric (no new lever surfaced).
**Tags:** [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted]. This seat: 8 fusions, 2 mechanism cards, 4 small new computations (§6).

## 0. ONE SCREEN — what this seat adds

1. **The fallback bet is the θ-rank ladder (WF-A).** If M1 dies, the next most promising bet is the
   *Lasserre level as the resource*: AG-1 is the only proved all-n implication needing no new inequality.
   But the data say its Branch B (L_T<θ) is not where the probability is: the L₂ sequence
   Las₂⁺(C₇ⁿ)^{1/n} = 3.1636 (n=2), 3.2386–3.2405 (n=3), 3.2721–3.2845 (n=4) has
   θ−root = .154, .079, .046; ratios .513, .577 ⇒ exponent → ~2 and n²·gap = .616,.711,.729
   (≈.65–.73). **Extrapolation: L₂ = θ** (θ-ceiling), not a plateau below θ. The ladder's content is
   then a *necessity theorem*: any Θ<θ proof must prove τ(n)→∞. First test in §5.
2. **New small facts [Numerical].** (i) τ(C₇̄)=2: θ(C₇̄)=2.109916; **Las₂⁺(C₇̄)=Las₂(C₇̄)=2=α(C₇̄)**
   (15×15 moment SDP, value 2.00000001). (ii) Hence Las₂(C₇)·Las₂(C₇̄)=3·2=6<7: **the θ-product
   inequality θθ̄≥7 does NOT lift to the Lasserre ladder** — a level-2 'sacrifice' bound does not exist;
   W32.3 is a level-1 phenomenon. (iii) The θ-face max-bias point at (3,3) (bias .500542, value θ²−1e−7)
   has a returned optimal solution of rank **18–19**, while the δ=.7115-constrained θ-SDP optimum
   (value 10.5354, phase-1 file) is **rank 9**, and the rank-9 θ-optimal X₁⊗X₁ has bias 0
   ⇒ no rank–bias tradeoff is visible (WF-3).
3. **Second card (WF-B): the complement-sacrifice gate for Face I.** Any ⊠-submultiplicative Φ with
   Φ(C₇)<θ must have Φ(C₇̄)>7/θ=2.109916 (W32.3). The only live Face-I candidate is Li's O(C₇)
   (Θ≤Θ*≤O; O(C₇)≤4 from a 4-dim orthonormal rep). New: O(C₇̄)≤3 from an explicit 3-dim orthonormal
   rep (u_i=(a cos 4πi/7, a sin 4πi/7, b), a²+b²=1, b²=−a²cos(4π/7)) — still above 7/θ, so the gate
   does not kill O; **first test: compute O(C₇̄); if ≤7/θ the O-route is dead by W32.3.**
4. **Eight fusions (§2)**: two cards + rank–bias (negative), τ_arith (arithmetic), mixed-LM ×
   Lasserre (the two all-d gates), 7-adic/Eisenstein θ (refuted), flat-extension defect × θ-rank
   (idea), recursive-construction 'state' principle (speculative).
5. **No corridor move.** Nothing here proves Θ<θ.

## 1. Starting point (one paragraph)

After Phase 2 the ledger is: every *convex* relaxation is θ-tight at every computed level (type-LP d≤4,
Las₁; Las₂ close to θ; tracial n=4 within 3e−5 of θ⁴; Q-Ψ), no new spectral point exists
(all known ≥ θ), the bias two-obligation lemma was killed at d=3, and D_pc(7,2)=10<11 is the only
place where integrality ever beat the LP floor. M1 (IT-GAP via LC/P1/SP) is the one lane with an
exact all-n implication (R30-1 + (P1)–(P3)) and is being executed by the other Phase-3 seats.
This seat asks: if M1 fails, what is left, and what is the cheapest decisive first test?

## 2. EIGHT FUSIONS (exact content · first test · verdict)

| # | fusion (fields) | exact content | first test | status |
|---|---|---|---|---|
| **WF-1** | θ-rank × exchangeable/type-limit Lasserre | τ(n)=min{T:Las_T(C₇ⁿ)=α}; L_T:=lim Las_T^{1/n}; AG-1: τ(n)≤T i.o. ⇒ Θ=L_T; L₂ data; n-uniform 'type-limit' SDP (S_n≀D₇-invariant moments). | Las₂(C₇⁵); τ(3). **CARD WF-A** | [Proved lemma]+[Numerical] |
| **WF-2** | spectral point × complement-sacrifice | any ⊠-submultiplicative Φ: Φ(C₇)Φ(C₇̄)≥7, Φ(C₇)<θ ⇒ Φ(C₇̄)>7/θ; O(C₇)≤4, O(C₇̄)≤3; τ(C₇̄)=2 and Las₂(C₇)Las₂(C₇̄)=6<7. | compute O(C₇̄) vs 7/θ; d=7 indefinite-S for O(C₇). **CARD WF-B** | [Proved gate]+[Numerical] |
| **WF-3** | θ-rank × bias | rank–bias profile of the θ-face: max-bias face point (3,3) rank 18–19; δ=.7115-constrained optimum (10.5354) rank 9; rank-9 θ-optimal X₁⊗X₁ bias 0 ⇒ no monotone tradeoff. | done [Numerical] | weak negative |
| **WF-4** | θ-rank × arithmetic | τ_arith(n)=min{k: D_pc^{(k)}(7,n)=α_n}; k-point count-vector hierarchy; joint profiles ⊠-supermultiplicative ⇒ L_pc^{(k)}; τ_arith(n)≤K i.o. ⇒ Θ=L_pc^{(K)}; τ_arith(2)=1 (D_pc(7,2)=10=α₂). | does D_pc^{(2)}(7,3) cut 36? (D_pc^{(1)}(7,3)∈{33,…,36} open) | [Idea] |
| **WF-5** | mixed-LM (L_int) × Lasserre ladder | the two all-d gates side by side: (L_int) needs Ψ₇₆≥4026.3 (best tensor LB 3786.6); θ-ceiling needs τ(n)→∞. | compute Ψ₇₆ (multistart/blur at (7,6)); if ≥4026 the analytic lane stays alive | [Idea/open] |
| **WF-6** | p-adic/Eisenstein θ × Diophantine | the Newton polygon of x³+7x²−49x+49 at 7 is one segment of slope −2/3 (v₇(θ)=2/3). N_n:=Norm(α_n−θ)=α_n³+7α_n²−49α_n+49 = −8,1259,41992,1336117,50355752,1372492904,50175118463 (n=1..7); **v₇(N_n)=0** ∀n≤7. | done | [Refuted as lever] |
| **WF-7** | flat-extension defect × θ-rank | AG-2: a uniform lower bound on rank M_{T}−rank M_{T−1} (θ-rank >T) would prove τ(n)>T; n=2 level-2: rank M₁=50, rank M₂≈798 (defect 748); n=1 flat (7=7); 10-code defect 0. | defect sequence at n=2,3 for level 2/3 (is it ~c·θⁿ?) | [Idea] |
| **WF-8** | construction recursion × dual ('state' principle) | arXiv:2608.30273: a recursive lower-bound construction's value is a *state* (main set + auxiliary structure), not a scalar. Dual analogue: an SOS certificate is also a state (family); no formal claim. | find a scalar vs state gap in the 367/3686 recursion tables | [Idea, speculative] |

## 3. CARD WF-A — the θ-rank ladder (fallback bet; all-n resource = Lasserre level)

**Exact statements.** τ(G):=min{T: TH_T(STAB(G))=STAB(G)} = min Lasserre level exact for G [GP-T];
τ(n):=τ(C₇ⁿ); Las_T(C₇ⁿ) its level-T value; L_T:=lim_n Las_T(C₇ⁿ)^{1/n} (exists: Las_T is
⊠-supermultiplicative). **AG-1 [Proved]:** τ(n)≤T on an infinite subsequence ⇒ Θ=L_T.
Corollaries [Proved]: (i) ∃T L_T<θ ⇒ Θ≤L_T<θ; (ii) if L_T=θ ∀T (θ-ceiling) then ∃T∀n τ(n)≤T
⇒ Θ=θ; (iii) hence **any proof of Θ<θ forces τ(n)→∞**: no fixed-level relaxation can prove it.
Data: τ(1)=2, τ(2)=3 (numerical), τ(3)≥3, τ(4)≥3; L₁=θ; Las₂⁺(C₇²)=10.0085966,
Las₂⁺(C₇³)∈[33.9687,34.0290], Las₂⁺(C₇⁴)∈[114.63044,116.37658] (the L₂ lower endpoint 3.2721 is
conditional on Stage-41 A41-1, which was never computed).

**New this seat — the θ-ceiling extrapolation [Numerical].** nth roots of the plus sequence:

| n | Las₂⁺ | root | θ−root | n·gap | n²·gap |
|---|---|---|---|---|---|
| 2 | 10.0085966 | 3.163637 | .154031 | .308 | .616 |
| 3 | [33.9687,34.0290] | 3.238617–3.240533 | .07905–.07714 | .237–.231 | .711–.694 |
| 4 | [114.63044,116.37658] | 3.272088–3.284478 | .04558–.03319 | .182–.133 | .729–.531 |

Successive gap ratios .513 (2→3) and .577 (3→4) give exponents p≈1.65→1.91 in gap≈c/n^p, i.e.
n²·gap is stable around .65–.73: the quadratic (not constant) decay is what the θ-ceiling predicts.
**Reading: L₂=θ is the numerically supported case; there is no sign of a plateau L₂<θ.**
(Caveat: 3 points, wide brackets, lower endpoint conditional — this is evidence, not proof.)

**Why a mechanism (ANF: B; C; L; A; ε).** B = the Lasserre ladder {Las_T(C₇ⁿ)}; C = the finite
brackets above; L = Fekete limit L_T; A = AG-1 (the amplifier); ε = L_T<θ or τ growth. It is the
only remaining S/D schema that needs no new inequality: the level itself is the n-dependent resource.

**Old no-go broken.** `fixed-level Las₂ is retired` ⇒ `every growing-level Lasserre family is dead`:
the level is n-dependent (τ(n)); the limit L_T is a number not on the board; the θ-ceiling is an
explicit hypothesis (conjecturer: .80), not a theorem.

**Nearest prior.** Gouveia–Parrilo–Thomas theta bodies (odd-cycle θ-rank 2); Stage-38/41 Las₂;
AG-1 (Step 23); the 'type-limit SDP' idea (representation_theorist R2).

**Path.** TR-B: prove ∃T L_T<θ (one all-n level-T bound) ⇒ Θ<θ. TR-A: an n-uniform degree-T
Positivstellensatz family + the ceiling ⇒ Θ=θ.

**First tests (in order of cost).**
(a) **Las₂(C₇⁵)** via the S_n≀D₇-invariant level-2 Lasserre reduction: the ceiling prediction is
θ−.65/25=3.2917 (range 3.288–3.294). Root <3.28 ⇒ L₂<θ alive (then build the n-uniform type-limit
LSDP: moments indexed by S_n≀D₇-orbit types of independent ≤4-subsets, the n→∞ 'type-Lasserre');
root ≥3.29 ⇒ ceiling confirmed, the ladder is only the necessity theorem, go to (b).
(b) **τ(3)**: full level-3 SDP on C₇³ (15,444 states; only the sparse 167-state bound 34.11 exists).
If Las₃(C₇³)>33 then τ(3)≥4 while τ(2)=3: τ is growing, i.e. the degree lower bound is real.
(c) type-collapsed (S_n-symmetric) level-2 SDP as a cheap proxy for (a).

**Calibration.** C₅: τ(C₅)=2, Las₂(C₅)=α=2, L₂(C₅)=√5=θ → consistent. G₂₇: α=6, θ=9,
Las₂(G₂₇)=6, τ≤2 (so any claim τ(G₂₇)≥3 is false). Any TR-B proof must give L₂(C₅)=√5.

**Kill.** L_T=θ ∀T and τ(n)→∞: not a contradiction, but then the ladder yields only necessary
conditions, never a bound. Confirmed if Las₂(C₇⁵) lands at the ceiling prediction.
**Status.** [Proved transfer]+[Numerical data, extrapolation]+[Idea].

## 4. CARD WF-B — complement-sacrifice gate, and the Lasserre ladder has no complement duality

**Gate [Proved; W32.3, Lean-certified].** α(C₇⊠C₇̄)≥7 (diagonal) and θ(C₇)θ(C₇̄)=7 ⇒ for any
⊠-submultiplicative Φ≥α: Φ(C₇)Φ(C₇̄)≥7. Hence Φ(C₇)<θ ⇒ Φ(C₇̄)>7/θ=2.109916 (and ≤7/3, ≤Φ(C₅)=√5).
So a Face-I point must live in the window f(C₇)∈[3,θ), f(C₇̄)∈(2.109916, 2.3333] (also ≤√5).
The known 3.5-points are not candidates (they are >θ); the gate matters only for a new point.

**New [Numerical]: τ(C₇̄)=2 and no complement duality at level 2.** Solving the level-1 and level-2
Lasserre SDPs for C₇̄ directly (15×15 moment matrix, CLARABEL): θ(C₇̄)=2.10991627 (=7/θ),
**Las₂⁺(C₇̄)=Las₂(C₇̄)=2.00000001 = α(C₇̄)**; since θ(C₇̄)>2, τ(C₇̄)=2. But τ(C₇)=3 and
Las₂(C₇)=3=α(C₇) at n=1, so **Las₂(C₇)·Las₂(C₇̄)=6<7**: the level-1 product identity θθ̄≥7 is NOT
a level-2 identity. Consequence: L_T is not a ⊠-submultiplicative spectral point and W32.3 does not
constrain the Lasserre ladder — the 'sacrifice' hurdle is specific to Face I.

**Face-I candidate ledger (the only live ones).**
| candidate | C₇ | C₇̄ | note |
|---|---|---|---|
| θ | 3.317667 | 2.109916 | tight, product 7 |
| fractional Haemers / projective rank | 3.5 | ≥2 (=7/3.5) | product ≥7; 3.5>θ |
| **O(C₇)** (Li 2612.15316) | **≤4** (4-dim orthonormal rep) | **≤3** (new 3-dim rep) | Θ≤Θ*≤O; only live Face-I point; must be <θ |
| tracial L_NC | ~θ at n=4 (121.148858 vs θ⁴=121.152193) | — | on life support |
| char-7 fractional Haemers | 3.5 char-0 | — | n=3 probe negative; no rank-rise signal |

**First tests.** (i) Resolve the Step-37 Fork F-O conflict (O_p(C₇)=3.5 for r≤4,d≤21 vs O(C₇)≤4).
(ii) Run the rank-one d=7 indefinite-S alternating optimisation for O(C₇) (fix S: linear constraints
on u_g, generalised eigen; fix u: SDP in S; trace-norm objective linear in (P,N)); calibrate on C₅
(must give ≥√5). (iii) **Cheaper gate test: compute O(C₇̄)**; if O(C₇̄)≤7/θ=2.109916 then, modulo O's
⊠-submultiplicativity (needed for W32.3; Li's Theorem 7 as quoted gives Θ≤Θ*≤O only), O can
never be a <θ point and the route is dead without touching O(C₇).

**Hidden assumption broken.** 'all known spectral points ≥θ' is only a list statement; O is new (2026),
not on the list, and the gate is the only thing that constrains a new point's complement value.
**Kill.** O(C₇)≥θ (an SDP at d=7 or a vertex-transitive proof), or O(C₇̄)≤7/θ; char-7 signal stays absent.
**Status.** [Proved gate]+[Numerical τ(C₇̄)]+[open candidate].

## 5. IF M1 DIES: the next most promising bet, its first test, and what comes after

Ranked by (proved transfer × data support × cost):

1. **θ-rank ladder / L₂ (WF-A) — the bet.** Only proved all-n implication that needs no new inequality,
   and the only uncomputed all-n number on the board. Its Branch B is numerically disfavoured
   (extrapolation says L₂=θ), so the bet is really: *prove τ(n)→∞*. Concrete first test: **Las₂(C₇⁵)**
   against the ceiling prediction 3.2917 (root <3.28 reopens L₂<θ; ≥3.29 ⇒ ceiling + τ programme).
   Cheap companion: **τ(3)** (full level-3 C₇³; 15,444 states; sparse 167-state bound 34.11 exists).
2. **The integer boundary (WF-4).** The only place a relaxation ever failed: D_int(7,2)=10<11,
   ILas₂(C₇²)=10. No all-n inequality, but a finite decisive test: D_pc(7,3) (57-orbit CP-SAT;
   D_pc(7,3)∈{33,34,35,36}). D_pc(7,3)=36 ⇒ the tooth is a finite-n artifact, arithmetic lane dead.
3. **Mixed-LM (L_int) (WF-5).** The only all-d analytic programme left: d=7 needs Ψ₇₆≥4026.3,
   best tensor LB 3786.6 (ratio .9405). First test: a better Ψ₇₆ (multistart/blur at (7,6)).
4. **Face I (WF-B).** Only O(C₇) is live; gate test O(C₇̄)≤7/θ first, then d=7 indefinite-S.
5. **Branch A construction.** No engine; 'state' principle (WF-8) is an analogy, not a plan.

If the §1-level tasks all come back negative, the honest map is: all convex/conic relaxations are
θ-tight (a theorem-shaped ceiling), so the only surviving doors are non-convex: the degree of SOS
τ(n), integer realisability (D_pc/D_int), or a new spectral point. Nothing else in the archive
(homology, number theory, representation theory, local limits) has a closure shape left.

## 6. Small computations run this seat (all in this dir; CPU only; no commits)

- `complement_las2.py` → θ(C₇̄)=2.10991627, **Las₂⁺(C₇̄)=Las₂(C₇̄)=2.00000001**, 15-state moments
  (plus and signed agree; runs in seconds). Fixes the level-2 complement fact of §4.
- `face_max_33_rank.py` → re-solves the phase-1 (3,3) θ-face max-diagonal-bias SDP; value
  .5005421637711918 (= recorded .50054), returned solution rank 18 (eig>1e−3), 19 (eig>1e−6);
  `face_max_33_X.npy` saved. Rank of an SDP optimum is not intrinsic — quote as observed only.
- Arithmetic: norms N_n=α_n³+7α_n²−49α_n+49 and v₇(N_n) (WF-6) — no signal.
- The L₂ sequence table / extrapolation numbers (§3) recomputed from the Stage-41 endpoints.

## 7. Honest negatives, limits, and what NOT to repeat

- No new spectral point, no new bound, no corridor move. WF-1's Branch B is *numerically disfavoured*
  by the L₂ extrapolation; WF-2's gate is a filter, not a proof; WF-3, WF-6 are negative.
- The L₂ lower endpoint 3.2721 is conditional (A41-1 never computed); brackets are wide (n=4 root
  spans .0124); the extrapolation has 3 points. Do not quote L₂=θ as proved.
- Rank of an SDP optimum depends on the solver/point on the optimal face; only min rank is intrinsic.
- W32.3 needs ⊠-submultiplicativity; for O it is not verified in the record. The O gate test is
  meaningful only if O is submultiplicative (else the W32.3 implication does not formally apply).
- Do not re-run: homology/Lefschetz, tracial n=4 SDP (at θ), Q-Ψ type-LP (θ-tight d≤12),
  θ-ceiling d5, fixed-level Las₂, Galois/height spectral points, bias dichotomies at d≥3.

## 8. Repro

On wick: `cd research/07_mechanism_campaigns/operation_c7_crash/phase3/wild-fallback && CUDA_VISIBLE_DEVICES= PYTHONDONTWRITEBYTECODE=1 /home/callard/shannon/.venv/bin/python -B -W error complement_las2.py` (seconds).
Sources: `research/06_socratic_steps/socratic_step23_convocation/algebraic_geometer/README.md` §2 (AG-1), §4 (O(C₇));
`research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md` lines 29, 64 (Las₂ values);
`docs/BREAKTHROUGHS.md` §3.1 (W32.3); phase1/bias-sdp files (face bias, X_diag_07115.npy).
