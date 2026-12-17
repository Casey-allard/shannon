# OPERATION C₇ CRASH — PHASE 2: THE MECHANISM HUNT

**Opened:** 2026-12-16 ~22:10 ET · **Anchor:** origin/main 01cd173 · **Read first:** PHASE0_SYNTHESIS.md, PHASE1_SYNTHESIS.md, seat READMEs, memory/WORKING_STATE.md, ledgers.

**Goal.** Settle **Θ(C₇)**: either **Θ(C₇)<ϑ=3.3176672073940954** or **Θ(C₇)=ϑ** (corridor 3.258840066218353 ≤ 3.2588407547461085 < Θ ≤ ϑ). Both outcomes are wins. No permission needed; no arbitrary caps; CPU only (no RTX 4090).

**Where we are.** Phase 0 (8 fields) and Phase 1 (4 decisive tests) produced new objects but no corridor move:
- **R0 identity:** θⁿ−M=θⁿQ(C), Q=(1/(7ⁿM))Σ_{k∉Z_n}L(k)|Ŝ(k)|². Out-of-Z_n mass ε decays .067→.020 (d2→7); the identity-only LP permits ε→0 ⇒ ε-column retired.
- **Bias separator:** all 980 d=2 optima M(C)=max_{ℓ≠0}|Ŝ(ℓ)|/|C| ∈ {.7115,.7406,.7741}; the whole θ-optimal SDP face has max diagonal bias .50054. Bias-conditioned θ SDP at d=2 gives 10.53544 (max 10.68493) < θ²=11.00692 but > α₂=10; d3 bias-only does not cut; bias is multiplicative M(C×D)=M(C)M(D).
- **Arithmetic:** D_pc(7,2)=10 proved (computer-assisted); D_int(7,3)∈{35,36} (corrected from {33,34}); e1/e2/e3 integrality not binding; D_pc(7,3) unknown; θ-rank data τ=(2,≥3,≥3,≥3); θ-rank lemma: τ(C₇ⁿ)≤T infinitely often ⇒ Θ=L_T.
- **IT-GAP / coupling constant (repaired):** interval IT-GAP, integrated IT-GAP, or single-point IT-GAP + log-concavity of m_n(s) ⇒ Θ<θ. Log-concavity numerically holds n≤4; n=4 minimiser p₂⊗p₂. Entropy–energy inequality is a tautology.
- **Other:** equivariant homology/Lefschetz invariants (no bound); geometry/AG/θ-rank; mixed-LM (L_int) d7; char-7 M2; weighted pentagon; α(U_lowe_K6) 367..370; bubble-seed (Stage37: no exact match).
- Dead: Q–ψ; pass-band; θ-ceiling (θ-tight through d4); DNN/mixed-LM; O(C₇) (≈3.5 near-dead); θ⁴ ceiling.

## This phase: synthesise methods into a MECHANISM

A **mechanism** is a precise proof architecture closing one of:
1. an all-n upper bound with limit < θ (sequence theorem);
2. a new spectral point f with f(C₇)<θ;
3. a contradiction from assuming Θ=θ (equality-case rigidity);
4. an explicit construction proving Θ=θ.

It says: exact claim + quantifiers, the old no-go it breaks, why it is a mechanism (not just a new invariant), nearest prior, first decisive test, kill criterion.

## Deliverables (in phase2/<seat>/README.md, <=220 lines)
- **Synthesis matrix**: methods (bias, θ-SDP/SOS, DNN/copositive, entropy-gap, coupling constant, IDel/count-vector, θ-rank, homology/Hodge, representation theory, number theory, physics analogs) × closure required; find untried compositions.
- **Mechanism cards** (2–5): precise. Include exact statement, quantifiers, nearest prior, path to Θ(C₇), first test, kill criterion.
- **A fusion/attack note** after reading at least two other seats' memos: co-write a fusion or hostile review.
- **"If I could make one bet..."** one paragraph.
- Honest dead ends and corrections.

## Rules
- Use archive_search before calling anything new; prior hits are diagnostic, not a ban.
- Tag [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].
- Cross-pollination is mandatory: read two other Phase-2 memos before finalizing; add a fusion or an adversarial attack.
- Do not stop at the first cute thing.
- Write only in phase2/<seat>/; no commits (lead integrates); message lead; claim team task; complete.
