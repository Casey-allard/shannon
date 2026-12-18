# C7 DISCOVERY LAB — FINAL REPORT

**Date:** 2026-12-17. **Director:** lead. **Location:** `research/07_mechanism_campaigns/c7_discovery_lab/`.
**Corridor (unchanged):** $3.258840066218353\le3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$.

## 0. Bottom line

Five sprints were run on wick CPU: fresh-eyes forge, wall autopsy, nine field scouts, adversarial tournament, deep dives with decisive tests, synthesis. **No proof of either branch and no corridor movement.** Both $\Theta<\vartheta$ and $\Theta=\vartheta$ remain open.

What the lab did add:
- **A decisive no-go on the only fresh finite test in the reassessment.** MH-1 `EXCH-θ` is vacuous: $q_k=\text{uniform}^{\otimes k}$ is an exchangeable consistent θ-design for every $k$ (proved three ways; T-01). It was already implied by the G27 ghost theorem.
- **A refutation of a new sufficient LC conjecture.** The pointwise conditional self-bounding inequality CSB (from n=2 data) fails at the n=3 33-code branch and both n=5 plateaus (T-02). The averaged conditional-variance identity survives; only the pointwise strengthening died.
- **One new all-n inequality candidate survives its first corrected tests.** FI-4 fractional-cover block-Marton: uniform 33-code margin $+.03489785$; three 33-code orbits and a 108-code at n=4 (correct all-pairs weight 1/3) also pass (T-03). It is θ-strength only, not a proof. Its natural weighted-theta Shearer proof route (FSθ) is numerically false (T-07; SCS only); the exact missing lemma is code-aware.
- **One new arithmetic relaxation.** NT-1 Hasse-norm $D_{HN}$; first n=2 test is partial: the quoted 28-dimensional optimal face actually has dimension 8, the Galois-covariant HN relaxation is feasible at M=11, no admissible point found and the local norm filter is unvalidated (T-05).
- **A corrected new curvature inequality.** $g_n(\beta)=\log m_n(e^{-\beta})$ is conjectured concave, equivalently $\Phi_n\ge E_q[a]$ (corrected from the factor-n (E_q[a]/n\) slip). Passes all 10 Phase-5 rows and the n=3 33-code .60/.62 branches (T-04). Its first Dirichlet truncation $C_1\ge0$ is the lab's best bet.
- **A recovered early cohomomorphism test.** The recorded CS-4 Part C degree-2 cohomomorphisms are valid but leave $[3,\infty)$ (or $[2.56,\infty)$) containing the corridor; the degree-3 candidate is exactly $\Theta=\vartheta$ (T-06).

**Best bet.** The all-n response–Dirichlet LC budget: $C_1=2\operatorname{Var}_p(h)+E_q[a]-\operatorname{Var}_q(r)\ge0$ for every KKT minimiser, plus the entropy floor SP. The next test is an exact n=2 Sturm/SOS certificate for $C_1\ge0$ on the recorded rational lumped chains: the exact rational target is now fixed (T-08), but no certificate was closed in this pass. One page: `BEST_BET.md`.

## 1. Sprint 0 — Fresh-eyes forge (anti-anchoring)

Before reading the reassessment, the lead wrote 20 raw ideas (`IDEAS.md` §Sprint 0). Two fresh-eyes seats, given the problem statement only, wrote 18 ideas each (`seats/fresh-eyes-a.md`, `seats/fresh-eyes-b.md`). After the state was read, all 56 were classified: **44 old, 5 restatement, 7 new-weak**.

New-weak kept: quadratic-phase code (L02), Y-system/Mahler (L10), Markov-proposal greedy (A7), adaptive covering arrays (A12), brick-wall phase (B2), matrix-product theta certificate (B6), hidden-state Markov entropy (B8), Bratteli infinite-state (B12). None reached the tournament top five; most were screens for older lanes or construction heuristics. The full classification is in `IDEAS.md`.

## 2. Sprint 1 — Wall autopsy

Cartographer's final `WALL_AUTOPSY.md` separates theorem barriers (T), numerical facts (N), inventory (I), absence of construction (A), and untested (U) and lists six unproved load-bearing assumptions plus 19 exact 'where the wall is not proven' items:

| hole | what is not proved |
|---|---|
| H1 | Fixed-level Lasserre rate: $L_t=\vartheta$ for every fixed $t$ (Conj L∞) is open; $L_2\ge3.27208497$. |
| H2 | θ-ceiling only verified d≤4 (numerically); d≥5 and all-d open; even all-d bounds only scalar-profile families. |
| H3 | Q-ψ strength-blindness only d≤12 (numerical), no analytic all-d theorem. |
| H4 | SDPI/nonlinear entropy-power was never executed (H22-011). |
| H5 | Symmetry-lossless is false for mixed-LM and untested for nonconvex θ-ceiling/minimisers. |
| H6 | NonPerron excludes only a single finite automaton attaining θ exactly; Fekete sequences are not excluded. |

Unproven assumptions named in the map: convexity/conic completeness, fixed level, abelian/projective, symmetry lossless, product structure (P1 is false on $(.595688,1]$), two-point sufficiency, marginal realizability, spectral-gap equivalence, uniform bias threshold, finite state. The full list W1–W19 and escape map are in `WALL_AUTOPSY.md`.

## 3. Sprint 2 — Cross-field scouts

Nine field scouts were run (number theory/arithmetic geometry; algebraic geometry/representation theory; topology; combinatorics; probability/statistical physics; information theory; theoretical CS/optimization; analysis/dynamics; history/wildcard), after the cartographer and the two fresh-eyes seats. They produced about 30 live/no-go cards; 20 live cards entered the score table in `TOURNAMENT.md`, and 11 no-go cards are in `KILL_LOG.md`. Each seat read at least two other memos and recorded fusion/adversarial notes (cross-pollination appended for fresh-eyes a/b as well).

Selected no-gos (all in KILL_LOG): conditional negative dependence/conditional real-rootedness fails; height/norm gap exponent 3.65 vs needed 1.20; annealed Prékopa–Leindler fails at n=1; Arikan list bound cannot apply (1-uniform channel, k=1 gives 3.5); all 127 type-union Turán inequalities at n=2 leave LP at θ²; topology Krull dimension equals linear-code dimension, Lefschetz character virtual. Several additional assumptions were repaired in red-team audit.

## 4. Sprint 3 — Tournament and adversarial review

The proof-architect scored all 20 field cards on six axes (N/Q/S/F/C/R; max 30). Pre-audit top five: **FI-4 25, NT-1 24, FS-1 22, FP-2 22, AG-1 22**. Red-team corrections changed: FI-4 Q=5→4 (total 24, tie with NT-1); NT-1 24→22 (Fourier inversion missing factor M); AG-1 22→20 (n=2 triple-type count 14878 not 172; the 25/172 counts are B1 local alphabets); AG-2 22→20 (unproved Θ_Box≤θ); FI-3 18→16 (missing logs). Red teams also caught T-03's object mismatch (KKT p marginals vs uniform code), an invalid n=4 α=1/2 cover, and the false claim 'uniform∈S(H) for every H' (P3 counterexample; T-01 only uses vertex-transitivity).

The retained lines after audit/deep dive: **FP-2′/C1 (best bet), NT-1, FS-1, AG-1, FI-4**. The full scoring and reasons are in `TOURNAMENT.md`; the five cards with exact missing lemmas are in `MECHANISM_CARDS.md`.

## 5. Sprint 4 — Deep dives and decisive tests

All tests are detailed in `TEST_LOG.md` with scripts in `checks/`.

| test | object | result |
|---|---|---|
| T-01 | MH-1 exchangeable consistency | **[Proved] vacuous**; uniform$^k\in P_k$, consistent all k; CLARABEL+SCS check. |
| T-02 | conditional self-bounding CSB | **[Refuted]**: 136/1438, 293/1168, 19/66, 17/56 violations; min slack −1.37, −1.86, −.457, −.454. |
| T-03 | FI-4 fractional-cover block-Marton | **[Numerical pass after correction]**: uniform 33-code margin +.03489785; 3 orbits pass; n=4 108-code α=1/3 margin +.108763. |
| T-04 | corrected FP-2 $\Phi_n\ge E_q[a]$ | Passes all 10 Phase-5 rows and n=3 33-code .60/.62 (Φ=3.179799649/E=.433376298; Φ=1.709597949/E=.364637491). |
| T-05 | NT-1 Hasse test n=2 M=11 | Partial: face dim 8 (not 28); Galois-covariant HN linear LP feasible at 11; rational α infeasible; local filter unvalidated; no point. |
| T-06 | FS-1 cohomomorphism first test | Recovered degree-2 records roots 3.0/2.56, corridor inside component; 5712 induced C7 sweep; k=3 root 3.09198; degree-3 candidate = Θ=θ. |
| T-07 | FSθ weighted-theta Shearer | [Numerical, SCS] false at n=2 (5/12) and n=3 (2/2); kills natural FI-4 proof route; FI-4 remains open. |
| T-08 | C₁ exact n=2 certificate | Partial: exact rational target fixed ($4A_2−E^2+E−B_2−2H_{xy}$); SymPy solve stopped before sign result. |
| AG-1 calibration | n=3 pair-type D7≀S3 LP | HiGHS optimum 36.51728326918372 = θ³ with dual certificate (ag1-tester). Actual level-3 value still blocked. |

Other scout first checks are in `KILL_LOG.md` and the seat memos. Calibration selftest passed: C5 $\sqrt5$, G27 bound 9 with Haemers 7, W32.3 window, C5⁴ keyed-flat witness. No live top card claims a multiplicative Φ, so no G1/G27 over-kill is triggered.

## 6. Sprint 5 — Synthesis and loop decision

**No corridor move. No new theorem.** The most important strategic result is that the reassessment's only new finite test (MH-1) is provably vacuous. The strongest surviving lanes are the response–Dirichlet LC budget (best bet), the Hasse-norm arithmetic relaxation, the polynomial cohomomorphism equality route, the level-3 type-limit SDP, and the fractional-cover block-Marton inequality. These are now precisely specified, calibrated, and have pre-registered falsifiers.

The loop **continues** on the best bet: (1) exact n=2 Sturm/SOS certificate for $C_1\ge0$; (2) all-n $C_1$/Φ proof via the response–Dirichlet spectral identity and SP; (3) in parallel NT-1 local test (face dim 8; rational interior), AG-1 χ=0 block or 423-dim type-Lasserre, FI-4 weighted-theta Hölder/Λ₃. Do not re-run bias-conditioned θ, support-conditioned θ, count-vector milestones, θ-ceiling, K2/K3 SOS, Li O(C7) fits, bubble analogies, heights/valuations without a new assumption.

## 7. Files and record

`IDEAS.md`, `WALL_AUTOPSY.md`, `MECHANISM_CARDS.md`, `TOURNAMENT.md`, `TEST_LOG.md`, `KILL_LOG.md`, `BEST_BET.md`, `SEAT_BRIEF.md`, `checks/` (scripts + JSON results), `seats/` (all seat memos), `TOURNAMENT_DRAFT.md`, `WALL_AUTOPSY_DRAFT.md`, `BEST_BET_DRAFT.md`.
State anchors/ledgers updated: `memory/WORKING_STATE.md`; `research/06_socratic_steps/socratic_step22_grand_blackboard/{HYPOTHESIS,KILL,ASSUMPTION}_LEDGER.md`; lab ledger additions are in the appended Discovery Lab sections.

**Honest status:** neither branch is proved; the corridor is unchanged. The lab's product is an adversarial map plus five precise surviving mechanism lines, two decisive no-gos, and a one-page next bet.

## 8. Follow-up (2026-12-17) — exact n=2 C1 certificate CLOSED, conditional on G2

The pre-registered next test from BEST_BET was completed. On the recorded rational two-phase candidate branch, exact rational interpolation gives C1(s)=P(s)/Q(s) with degrees 54/54 on S21 over [5549/10000,5636/10000] and 38/38 on S20 over [5635/10000,3/5]. Exact Sturm root counts are 0 for both P and Q on both intervals; after sign normalization both are positive. Thus C1(2,s)>0 on the recorded branch window, **conditional on G2** (the n=2 branch is not proved globally optimal). This is not an all-n proof and the corridor is unchanged. Full details, factorization, exact coefficients and scripts: C1_N2_CERTIFICATE.md, checks/c1_n2_certificate.json, TEST_LOG T-09. Next: (i) close G2 or (ii) extend C1 to all n / n=3; SP all-n remains the other open input to the P3 bound.
