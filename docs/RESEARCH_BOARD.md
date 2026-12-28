# Shannon C7 research board

Updated 2026-12-28 UTC. Casey sets the objective and accepts delivery. Codex directs research, assigns Gemini work through `agy`, coordinates Wick, reviews proofs and integrates changes. Start with [live state](../memory/WORKING_STATE.md), the [atlas](MATHEMATICAL_ATLAS.md) and [playbook](SYNTHESIS_PLAYBOOK.md). The [Gemini handoff](ASTRA_HANDOFF.md) and [older plan](../PLAN.md) provide history.

**Delivery means an exact asymptotic value with a checkable proof.** A strict upper improvement would resolve the Lovász equality question while leaving the exact value to determine. No such improvement is established here.

[Active campaign](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/README.md) · [Workflow and Gemini assignments](SHANNON_WORKFLOW.md)

Run `python3 -B scripts/shannon_turn.py` for the current decision and next action. The campaign's **Current decision** owns the queue.

## Current decisions

Read the [campaign evidence map](CAMPAIGN_EVIDENCE.md) for the 228 earlier campaigns and the [Move 96 proof](../research/08_open_exploration/2026-12-27_move96-tilted-activity/README.md) for the current reduction. The board separates two ways to settle sharpness. Strictness would still require matching lower and upper rates to give the exact value.

| Question | Owner and priority | Evidence that would change the decision |
|---|---|---|
| S1. Strictness | Codex leads. Gemini independently checked the entropy implication. | B53–55 leave the exact optimizer case open. The weighted row and entropy criteria remain available. |
| S4. Equality | Primary. Codex leads [Move 98](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/README.md). | The [quotient lift](../research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/PHASE9_SYNTHESIS.md) gives $7^k\alpha(Q_H^{\boxtimes k})\le\alpha(C_7^{\boxtimes 3k})$. A sequence approaching the quotient theta rate suffices. A gap on the quotient alone decides nothing about equality on the cycle. [Move 9](../research/08_open_exploration/2026-12-23_move9-s2s4-qh-sq-tracial-npa2/README.md) already studied its square. |
| S2. Tracial relaxation | Secondary. Codex and Gemini reviewed [Move 95](../research/08_open_exploration/2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/README.md). | Open. The reported 505 is numerical. Even if feasible, $7^3<505<9^3$. A single power bounds the relaxed supremum below. Product closure for continuous parameters needs all the moment constraints. |
| S3. Global functionals | Open. | Specify the functional on all graphs, prove its product and order laws and identify the hypothesis escaped in B16, B38 and B39. A graph order compares values of the same functional. |
| S6. Mixed kernels and weighted types | Open. | [M90](../research/08_open_exploration/2026-12-26_move90-wiles-exact-qc-k1-copositive-cert-fiber-pf-d10-and-d3-collapse/README.md) and [M91](../research/08_open_exploration/2026-12-26_move91-wiles-fiber-gram-bridge-exact-qc-fluid-k1-and-gm-u1-face/PROOF_NOTE_M91.md) give small-block certificates and an exact-face identity. A rate needs control as rank grows proportionally. In [D2](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/r3_dual_prover.md), a gap on the weighted pentagon is necessary to seal the larger graph and alone is insufficient. |
| S5. Three-point and entanglement-assisted questions | Closed in the stated models. | The [two-sided lift](../research/08_open_exploration/2026-12-27_s5a-coupled-theta3-m0bar-all-d-proof/README.md) gives the theta root limit for the specified three-point system. Fixed-cardinality identities and a ratio limit of one are separate questions. The [square](../research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/README.md) and [cube](../research/08_open_exploration/2026-12-27_alpha-star-c7-cube-exact-rational/README.md) Farkas certificates constrain individual powers. |

## Current blackboard

**Move 98.** [The partial-coset criterion](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/FIBERS.md) allows adjacent quotient words if the occupied parameters avoid a specific shift. At average density $e^{-o(n)}$, the induced support must have fractional Haemers value within a subexponential factor of its size over the field of seven elements. [B56](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/EXTRACTION.md) shows that any exponential one-parity separation requires exponential trellis width in every coordinate order. [An entropy argument](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/DENSITY.md) handles arbitrary dense partial fibers under the stated mixture condition. [B57](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/FACE.md) forces ordinary quotient marginal uniformity at the theta rate. The [projection theorem for checks](../research/08_open_exploration/2026-12-27_move98-quotient-fibers/SECTORS.md) reduces persistent bias under a shared parity to six all-length product tests. Neither unrestricted C7 bound has changed.

## What a theta-rate code must contain

The [mixed-pair proof](../research/08_open_exploration/2026-12-27_move96-tilted-activity/MIXED_PAIRS.md) excludes root rates above $3.174847921342$ for codes avoiding pairs with both a one-step and a two-step difference and no three-step difference. At the integrated lower rate, almost every word needs at least $1.375^n$ such partners at Hamming distance $\ge 0.075n$. For any sequence approaching theta the requirements strengthen to $1.5905^n$ partners at distance $\ge 0.09n$. Both estimates apply eventually, with an exponentially small exceptional fraction.

**Move 97 decision.** The [exact avoidance theorem](../research/08_open_exploration/2026-12-27_move97-localized-extraction/AVOIDANCE.md) gives $\max_C\alpha(G_J(C))=3^k A_{n-k}$. On any optimizer the retained fraction is at most $3^k/A_k$ for every block. This rules out the proposed Move 96 extraction cost at any nonvacuous rate threshold. [The successor](../research/08_open_exploration/2026-12-27_move97-localized-extraction/EXPANSION.md) keeps contacts and measures line occupancy after each expansion. [Feedback trees](../research/08_open_exploration/2026-12-27_move97-localized-extraction/SUBCODES.md) defeat the resulting criterion even after subexponential thinning of near-rate codes (B54). [Simultaneous matching](../research/08_open_exploration/2026-12-27_move97-localized-extraction/REPLACEMENT.md) on boxes and two unrestricted axes also allows high occupancy (B55). The exact-optimizer case remains open. The unrestricted corridor is unchanged.

## Move 96. A test of sharpness on actual sets

Fix $u_1<s\le1$ and $M_n=\lceil\vartheta^n\rceil$. For each $M_n$-set $S$ of words, let $N_j(x)$ count its words differing from $x$ by one cycle step in exactly $j$ coordinates and agreeing elsewhere. Include $N_0(x)=1$. The precise question is

$$\lim_{n\to\infty}\frac1n\log\min_{|S|=M_n}\max_{x\in S,\ 0\le j\le n}s^jN_j(x)>0\,?$$

At $s=1$ this is equivalent to strictness. A positive answer for any interior $s$ suffices. A zero answer at an interior $s$ alone is inconclusive. The proof uses bounded extra coordinates, collision control and deletion. The maximum over shells costs only a factor $n+1$ relative to the whole row. Equivalently one can minimize the spectral radius of the actual induced kernel. The diagonal is included in both formulations.

**What this changes.** M80's endpoint activity infimum is zero even for uniform laws. In its tuned range the tilted objective recovers the energy exponent exactly. Searching it as an independent source of a gap would duplicate the same problem. The new task is to find a constraint on simultaneous shell counts across centers of one set. B51's integral two-point data and B44's relaxed three-point model admit the theta exponent. Neither implies that a common set of centers realizes those data. Cycle 25 already explained why multiplying total degree by the smallest edge weight fails. Keep the actual distance weights throughout.

### Constructive side of the same reduction

Move 96 §5 gives an [exact code extractor](../research/08_open_exploration/2026-12-27_move96-tilted-activity/extract.py). At $t=1$, for each input distribution $p$, it extracts at least $\lceil B(p)/E_s(p)\rceil$ independent words in its support. The numerator is an explicitly weighted sum of squared Fourier coefficients on $\{0,\pm3\}^n$. The implementation uses the discrete weights specified in §5. A sequence with $E_s(p)\le\vartheta^{-n}e^{o(n)}$ and $B(p)\ge e^{-o(n)}$ would imply equality. **Section 6 rules out this strategy at fixed $s<1$ for every mask with linearly many independent bounded factors in its second moment**, even allowing arbitrary correlations on the remaining coordinates. This includes the product implementation. The obstruction concerns the ratio guarantee only. Seek a growing-block construction or a sequence of weights tending to one before investing in further mask optimization.

## S1 entropy proof obligation

This is the existing [interval argument](../research/08_open_exploration/2026-12-18_c1-sp-stress-test/README.md). It avoids the B45 and [Convocation 11](../research/08_open_exploration/2026-12-25_convocation11-post-move46-contradiction-trajectory-review/memos/04_T4_conv11_provocateur_audit.md) extrapolation by requiring global optimality above the endpoint throughout an interval of fixed width. The counterexamples to fixed slack and [M86 mixtures](../research/08_open_exploration/2026-12-26_move86-wiles-phi1-analytic-nogo-and-supercritical-log-supersaturation-c7n8/PROOF_NOTE_M86.md) still apply to their original proxies.

Write $K_s=(I+sA)^{\otimes n}$ for the cycle adjacency matrix $A$, $m_n(s)=\min_{p\in\Delta}p^T K_s p$ and $u_1=1/(2\cos(\pi/7))$. Fix a global minimizer $p$ and put $q(x,y)=p_xp_yK_s(x,y)/m_n(s)$. The simplex optimality conditions give $(K_sp)_x=m_n(s)$ on the support, so both marginals are $p$. Write $r=\mathbb E_q[d_H(X,Y)]/n$. On the support of $q$, $K_s(x,y)=s^{d_H(x,y)}$. Thus, with natural logarithms,

$$\frac{H(p)+\log m_n(s)}n=\frac{H_q(Y\mid X)}n+r\log s\le h_2(r)+r\log(2s).$$

The upper estimate encodes which coordinates change and one of two directions for each change. At differentiability points of the minimum, every active minimizer gives $r=s(\log m_n)'/n$. For each fixed $n$, the envelope is Lipschitz on $[u_1,1]$ and bounded away from zero, so switches do not affect integration. The endpoints are $\vartheta^{-n}$ and $1/\alpha_n$.

**Missing step.** Find $u_1<a<b<1$ and $c>0$ independent of $n$ such that every global minimizer has $(H(p)+\log m_n(s))/n\ge c$ throughout $[a,b]$. Then continuity at zero of $h_2(r)+r\log 2$ forces $r\ge r_0>0$ there, and integration gives

$$\log\vartheta-\frac1n\log\alpha_n\ge r_0\log(b/a).$$

**Weaker sufficient condition from the independent review.** For an unbounded sequence $n_j$, it suffices to have measurable $E_j\subset(u_1,1)$ of length at least $\ell>0$ on which **one** global minimizer at each $s$ has entropy excess per coordinate at least $c>0$. Both constants must be independent of $j$. At every differentiability point the chosen active function touches the envelope from above, so its derivative equals the envelope derivative. No measurable choice of minimizer is needed. Integrate $r/s\ge r_0$ over $E_j$ and use nonnegativity elsewhere. The finite log gap is at least $\ell r_0$ along the subsequence. Fekete convergence then gives $\Theta\le\vartheta e^{-\ell r_0}$. This only reduces the quantifiers in a sufficient condition. The required sets and minimizers have yet to be established.

The live issue is uniformity in dimension, including support changes. A local KKT branch, endpoint collision bound or positive finite sample cannot supply this quantifier. On even powers of $C_5$ the two endpoint minima coincide. For $s>u_1(C_5)$ any minimizer must have zero positive-degree coefficients in $p^T K_s p$, since they are nonnegative and its value already equals the minimum at the endpoint. It is therefore uniform on an optimal independent set by equality in Cauchy–Schwarz. This gives zero excess even for the maximum over minimizers and includes the nonlinear keyed $C_5^4$ example. For odd powers the product of this construction with a two-word code has vanishing log deficit per coordinate, so no subsequence can pass the positive-measure condition. Any purported proof must explain precisely where that case is excluded.

## What the earlier work rules out

- **Phases 01–02.** [Complement duality](../ShannonC7/ComplementDuality.lean) requires a complementary cost for an improved multiplicative bound. The [Stage 23 prototype](../research/02_discovery_stages/stage23/lean_proto/Stage23C2.lean) records the fractional Haemers floor and relaxation obstructions. Prototype and integrated Lean scopes differ.
- **Phases 03–05.** Finite power probes, Boolean and linear-code tests and [Stage 41](../research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md) distinguish feasibility in a relaxation from an actual independent set. A feasible primal for a maximization gives a lower bound on that relaxation. Preserve the precision and lifting hypotheses.
- **Phases 06–07.** [Tight-fill obstructions](../research/06_socratic_steps/socratic_step19_blackboard/blackboard/r7_tight_fill.md) have embedding hypotheses. [Non-Perron](../ShannonC7/NonPerronBarrier.lean) and [finite unattainability](../ShannonC7/CubicBounds.lean) restrict finite mechanisms while leaving limiting equality possible. [Wave 6](../research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE6_VERIFY.md) separates local and global minima.
- **Phase 08.** B51 closes the stated integral two-point route. [Convocation 14](../research/08_open_exploration/2026-12-25_convocation14-post-move66-council-trajectory-and-unlocked-tracks/README.md) identifies the missing independent-set constraint in Galois-only tests. Moves 92–94 show why nonlinear optimal pentagon codes must be included before interpreting Fourier signatures. See the [54 records](OBSTRUCTION_MATRIX.json) for the precise hypotheses and [campaign registry](../research/README.md) for source paths.

## Review record

The baseline at `08d16a920` has 228 registered campaigns across eight phases. At that revision the [registry](../research/README.md) had 65 campaigns in phases 01–07 and 163 in phase 08. Move 96 is campaign 229. Archive coverage is checked against the indexer's eligible files. Raw runs, staging copies and binary artifacts need separate inspection when a claim depends on them.

- **G-01**, Gemini Neon XHigh via `agy`, reviewed the M95 excerpts at `61d3fbeee`. Codex checked the implementation and accepted the objections about the supremum, product example and threshold evidence. The calibration only needs the classical upper bound of 7.
- **G-02**, Gemini Neon High via `agy`, derived the S1 entropy implication independently. Codex checked the weaker positive-measure version above. This remains a sufficient hypothesis on actual global minimizers. [Move 49](../research/08_open_exploration/2026-12-25_move49-qhp-exact-alpha-graphop-and-s-gt-u1-audit/README.md) samples stationary branches and does not certify that hypothesis.
- **G-03**, Gemini Neon XHigh via `agy`, checked the tilted activity identity, the collision constraint and the penalty range. Codex verified the capped activity equivalence in Move 96 §3. The separate Codex reviews cover the classical pair theorem and extraction limits.
- **Verification.** At `17479dc25` Wick completed `lake build ShannonC7` (2,819 jobs) and `bash verify/run_e2e.sh --no-build --tier 1` (70/70 in 2,840.25 s, including trust-level-zero kernel replay). Under `ShannonC7/` only the approved Wave26 test line changed. The three Move 96 checks passed locally and on Wick at `4de9d4b86`. The intervening commits left Lean sources and the verification harness unchanged. The new written proofs are outside the replay. The C7 cube verifier checks matching denominator scales and identifies its low-rank witness as PSD. The S5(a) certifier checks exact final root signs and every entry enclosure. Historical physical separation for the dimension-700 packets was not replayed in full.

## Operating protocol

Follow the [research workflow](SHANNON_WORKFLOW.md). Codex directs Gemini via fresh `agy` tasks, validates results and records decisions. Consult the active campaign for current job ownership and the next mathematical test.
