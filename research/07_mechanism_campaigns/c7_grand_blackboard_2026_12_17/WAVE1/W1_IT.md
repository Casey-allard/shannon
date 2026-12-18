# W1_IT — INFORMATION THEORY · C7 GRAND BLACKBOARD v2 · WAVE 1

**Seat:** W1-IT · **shared task:** task-6 · **timeline task:** w1-it · **tree:** tree-bba8c42c2ad1a828 · **date:** 2026-12-17
**Write scope:** this file only (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_IT.md`). No commit. No other file edited.
**Status vocabulary:** PROVED / NUMERICAL / CONJECTURE / CONDITIONAL / REFUTED (CROSSREF_PROTOCOL §5).

**Truth anchor (unchanged; this memo claims no corridor movement):**
`3.258840066218353 ≤ 3.2588407547461085 < Θ(C7) ≤ ϑ(C7) = 3.3176672073940954`. Both `Θ<ϑ` and `Θ=ϑ` remain open.

---

## 0. Reading receipt

| source | lines read | what was taken |
|---|---|---|
| `CHARTER.md` | all 39 | mission, ground truth, non-negotiables, gates |
| `AMENDMENT_1.md` | all 27 | adopted frontier slate F1–F9; F6 top priority; `path_to_theta` + assumption ledger + cost estimate required on every card |
| `CROSSREF_PROTOCOL.md` | all 235 | §2 mandatory links, §3 two-way reply, §4 dup_check, §5 Evidence Card fields, §6 calibration quartet |
| `WAVE1_SEAT_BRIEFS.md` | common contract §0 and W1-IT brief | W1-IT roster, live/closed list, mandatory Wave-1 outputs (lines 30–52, 81–85) |
| `HISTORICAL_BASELINE_V2.md` | §1 (57–69), §2 (71–107), B (144–171), D (206–232), J (371–395) | ground truth, aliases, θ/spectral and entropy/stat-mech taxonomy |
| `claim_ledger.seed.jsonl` | all 38 ids; full rows C7-HIST-005..008, 018..022, 032, 038 | statuses of the seeded claims cited below |
| `memory/WORKING_STATE.md` | all 569 (three blocks 1–209, 210–419, 420–569) | live state post-Step-23 and all T-01..T-09 lab outcomes |
| `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-information.md` | all 140 | FI-1..FI-4, Arikan screen, archive log |
| `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md` | all 181 | H1–H6 holes; H4 SDPI; W13; SG spectral-gap row |
| `research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md` | all 24 | C1 budget, SP, pre-registered kill |
| `research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md` | all 101 | FI-4, FP-2, correction notes |
| `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md` | all 49 | exact n=2 C1 Sturm certificate conditional on G2 |
| `research/07_mechanism_campaigns/c7_discovery_lab/seats/fi4-prover.md` | all 108 | FI-4, FSθ refutation, conditional Marton, missing lemma M |
| `research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md` | all 126 | Φ/Θ/C1 identities, C_m hierarchy, exact missing lemma, no spectral gap |
| `research/07_mechanism_campaigns/operation_c7_crash/phase5/proof-architect5/README.md` | 1–60 | (LC–Φ) quantifier normal form, (P3), dictionary |
| `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md` | 36–60 | Thm S30-3A.Bridge Gibbs entropy–slope identity, F_s |
| `research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_b_mg_sheaf/S29_B_MG_ANTIPODAL_SHEAF.md` | 20–82 | exact 1-D SDPI spectrum, Mrs-Gerber super-tensorization boundary |
| `research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md` | 122–135 | H4 SDPI claim and first test |
| `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/ROUND3_DEEP.md` | 159–162 | H22-011 deferred |
| `research/06_socratic_steps/socratic_step22_grand_blackboard/HYPOTHESIS_LEDGER.md` | 17 | H22-011 raised / not executed |
| `research/07_mechanism_campaigns/c7_discovery_lab/TEST_LOG.md` | T-03 (44–63), T-07 (81–83), T-09 (90–92) | FI-4 test numbers, FSθ refutation, C1 Sturm closure |
| `research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md` | K-06, K-11 | Arikan screen; FSθ refuted |
| `docs/REASSESSMENT_2026-12-17.md`, `docs/HANDOFF_CLAUDE_STEP19.md` | not opened directly; quoted via baseline / WORKING_STATE | corridor, spectral point inventory, open problems |

Also seen: `REDTEAM_PLAN_AUDIT.md:320–324` via an FTS snippet (KT-F6 all-n LC/C1 + SP), `OAI_EVIDENCE_CARDS.md` grep for entropy/SDPI (no relevant card; line 534 records entropy/SDPI as already explored).

**Archive-search receipt (honest deviation).** `scripts/archive_search.py` hardcodes `REPO_ROOT=/home/callard/shannon` (`scripts/archive_search.py:18–19`); invoking it on this macOS host raises `FileNotFoundError` and the lead warned that its sync path wiped the shared index. I did not run it again. Instead I took a **read-only snapshot** of the repaired shared FTS index (`/private/tmp/w1it_index.sqlite`, 285,609,984 bytes, 92,406 chunks, 5,760 files) and ran SQLite FTS5 queries directly. The shared `memory/ARCHIVE_INDEX.sqlite` was not modified by me. All query strings and top hits are logged in §9. Exactness of every quoted backlink was verified as a literal substring of the cited line (see §7).

**Cross-seat receipt.** Bilateral link acceptances were exchanged by message with W1-STAT, W1-SPEC, W1-COMB, W1-OPALG, W1-CONIC, W1-TCS, W1-NUM, W1-WILD. Full ledger and reply states in §6. Independent duplicate reviewers have NOT yet confirmed any verdict (author may not self-confirm, CROSSREF §4); all `dup_check.verdict` fields are therefore `candidate — independent review pending`.

---

## 1. One-screen position

| card | one-line claim | type / sign | frontier | status |
|---|---|---|---|---|
| **W1-IT-01** | Response–Dirichlet LC budget: `C1 = 2Var_p(h)+E_q[a]−Var_q(r) ≥ 0` at every KKT minimiser of `m_n(s)` (equivalently `Θ_n + E_q[(h(X)−h(Y))²] ≥ 0`). | structural / `C1≥0 ⇒ Θ_n≥0 ⇒ Φ_n≥0 ⇒ LC`; +SP ⇒ `Θ<θ` | F6 | **CONJECTURE**; [NUMERICAL] at all recorded KKT points (10 Phase-5 rows + 20 n=3 u1 KKT points) + 2 audited here; n=2 exact conditional on G2 |
| **W1-IT-02** | Nonlinear SDPI / entropy–power defect: a sharpening `Λ_n(s0) ≤ G(Δ_n(s0))` with `F_s(G(x)) ≤ x−ε` would close the entropy floor SP; the object is the entropy–slope slack `F_s(Λ)−Δ`. | nonlinear entropy/entropy-power inequality (non-conic) | F6 | **CONJECTURE** (never executed; first calibration numbers given here) |
| **W1-IT-03** | Fractional-cover Λ-Shearer defect: `log|C| ≤ Σ_j α_j Λ_{B_j}(q_j)` for every fractional coordinate cover; missing lemma M is a code-aware Shearer-defect charge. | entropy inequality (θ-strength only) | F6 | **CONJECTURE**; [NUMERICAL] survives n=3 33-code (+0.03489785), two more orbits, n=4 108-code (+0.108763); weight-only FSθ route **REFUTED (numerical)** |

**Theorem candidate.** W1-IT-01 is the separately named theorem candidate **T-IT-1** (§3). **Pre-registered kill test:** W1-IT-K1 (§4). **Small reproducible compute path:** W1-IT-C1 (§5).

**First new numbers (this memo, reproducible in 0.32 s CPU, §5).** At the n=3 33-code KKT point (`research/07_mechanism_campaigns/c7_discovery_lab/checks/rt2_code33_0.600.npy`, 66-support): `E=.433376297681`, `Vh=.149796580816`, `Var_q(r)=.502283848477`, `Θ_3=.097197620228`, `C1=.230685610836`, `Φ_3=3.17979965307`, `⟨u,Ku⟩=.083052585480`, `1−Kuu/Vh=.445564`. Truncation hierarchy: `C_0=.097197620228`, `C_1=.230685610899`, `C_2=.342119450941`, `C_3=.437745456688`, `C_4=.520652834696`, `C_5=.593075974019` (all > 0). At the n=2 s=.60 branch (support S20, 20 states): `E=.299808754171`, `Vh=.093671571998`, `Var_q(r)=.2265247568`, `Θ_2=.171004665314`, `C1=.260627141366`, `Φ_2=1.31266454128`, `1−Kuu/Vh=.478387`; `C1/Θ=1.524`, CS margin `2Vh²/((Var−E)Kuu)=21.98`. A new negative observation: unlike n=2 (where `c_j²` sits on 8 eigenvalues, effective rank 6.36, top share .222), at n=3 it has 65 nonzero components (>1e-4: 58, >1e-3: 48; effective rank 18.10, top share .159) — **no small spectral sector generalises from n=2 to n=3**.

---

## 2. Mechanism cards

### W1-IT-01 — Response–Dirichlet LC budget: the m=1 reversible-chain Dirichlet inequality (THEOREM CANDIDATE T-IT-1)

| Evidence-Card field | value |
|---|---|
| claim_id | **W1-IT-01** (= T-IT-1) |
| seat / category | W1-IT / **D** (primary), **B**, **J** |
| frontier | **F6** (AMENDMENT_1: C1 / Φ_n response–Dirichlet restored as top priority) |
| status | **CONJECTURE** (all-n). Evidence: [NUMERICAL] at all recorded KKT points; exact n=2 branch positive but CONDITIONAL on G2; no proof, no counterexample |
| type / sign | structural / sufficient upper-bound engine. `C1≥0 ⇒ Θ_n≥0 ⇒ Φ_n≥0 (LC)`; with SP ⇒ `Θ<θ` |

**Statement (exact, quantified).** Let `n≥1`, `s∈[u1,3/5]` with `u1=1/(2cos(π/7))=.554958…`, `W_s=I+sA(C7)`, `m_n(s)=min_{p∈Δ(Z7^n)} pᵀW_s^{⊗n}p`; let `p∈Argmin m_n(s)` (KKT: `(W_s^{⊗n}p)_x=m_n(s)` for `x∈supp p`, `≥m_n(s)` otherwise). Put

- `q(x,y)=p_x p_y (W_s^{⊗n})_{xy}/m_n(s)`, `a(x,y)=#{i: x_i∼y_i}`, `E=E_q[a]`, `Var=Var_q(a)`, `h(x)=E_q[a|X=x]`, `u=h−E`, `K_xy=p_y(W_s^{⊗n})_{xy}/m_n(s)`, `r=a−h(X)−h(Y)+E`;
- `Θ_n := 2Var_p(h) − (Var−E)`, `Φ_n := 2⟨u,(K|_T)^{-1}u⟩_p − (Var−E)` (T={v: E_p v=0}).

**Conjecture.** `∀n≥1 ∀s∈[u1,3/5] ∀p∈Argmin m_n(s):  C1(n,s;p) := 2Var_p(h)+E_q[a]−Var_q(r) ≥ 0.`
Equivalently `Var_q(r) ≤ E_q[a]+2Var_p(h)`, or `E_q[(h(X)−h(Y))²] ≥ −Θ_n`.

**Exact identities (proved in the record; re-verified here).** (i) `q` has both marginals `p`; `K` is `p`-reversible, `K1=1`, spectrum in `[0,1]` on `T`. (ii) `Var=2Vh−2Kuu+Var_q(r)` (`Vh=Var_p(h)`, `Kuu=⟨u,Ku⟩_p`). (iii) `s²(log m_n)″(s)=Var−E−2⟨u,K^{-1}u⟩=−Φ_n`. (iv) `Φ_n=Θ_n+2Σ_j c_j²(1/λ_j−1)` and `C_m:=Θ_n+2Σ_{k=1}^m⟨u,(I−K)^k u⟩_p`, `Φ_n≥C_m`, `C_m↑Φ_n`, with `C1=Θ_n+E_q[(h(X)−h(Y))²]=2Vh+E−Var_q(r)`.

**Mechanism.** `K` is the reversible response/Glauber chain of the two-replica Gibbs pair `q`; `Γ(h)=½E_q[(h(X)−h(Y))²]=Vh−Kuu` is its Dirichlet form. `C1=Θ_n+2Γ(h)` is the m=1 truncation of the resolvent series `C_m↑Φ_n`. So the LC curvature budget reduces to a mean-square displacement bound for the response observable `h` between two replicas: **`Θ_n + E_q[(h(X)−h(Y))²] ≥ 0`**. No spectral gap is needed: the chain has `λ_max<1=.9886` and `λ_min=.0025` at n=2 s=.60 (no uniform spectral gap), but `C1` uses only the Dirichlet form. No product minimiser is assumed (P1 is false).

**Invariant/sign.** The invariant is the Dirichlet budget `C1=Θ_n+2(Vh−Kuu)`; its sign is the sign of `2Vh+E−Var_q(r)`. Sign chain: `C1≥0 ⇒ Θ_n≥0 ⇒ Φ_n≥0 (LC)`.

**path_to_theta.** Proving `C1≥0` gives LC; with the separate entropy floor SP (`∃s0∈(u1,3/5), c>0, ∀n: Δ_n(s0)≥c`) the proved (P3) (proof-architect5:37) plus R30-1 gives `Θ ≤ θ exp(−F_{s0}^{-1}(c)(1−u1/s0)) < θ`, hence `Θ<θ`. Without SP the card yields LC only — no strictness.

**Assumption ledger.** §8-A: A1 global minimiser; A2 s∈[u1,3/5]; A3 K|_T≻0; A4 SP+LC for the corollary; A5 n=2 conditional on G2; A6 no symmetry/P1/spectral gap; A7 calibration.

**Formal correspondence (OBJECT → POSITIVITY SIGN → COMPLEXITY → ARGUMENT SHAPE).**
- **OBJECT:** reversible Markov kernel `K` (conditional law in the two-replica Gibbs measure `q`) with invariant `p`; observable `h=conditional mean overlap`; Dirichlet form `Γ(h)=Vh−⟨u,Ku⟩`.
- **POSITIVITY SIGN:** sign of the quadratic budget `C1 = Θ_n + 2Γ(h) ≥ 0` (a variance/Dirichlet positivity, not an SDP eigenvalue).
- **COMPLEXITY:** support-size dependent (20 states at n=2 .60; 66 at n=3 33-code branch); KKT-specific; **no** level-t SDP hierarchy, no symmetry reduction required by the statement.
- **ARGUMENT SHAPE:** fluctuation–dissipation / reversible-chain Poincaré (Dirichlet) inequality; truncation of the resolvent series `C_m↑Φ_n`; statistical-mechanics dictionary: pressure curvature `(log m_n)″` ↔ two-replica overlap variance ↔ susceptibility.
- Cross-field mapping: **B** spectral (eigenbasis `λ_j`, weights `c_j²`, resolvent) ↔ **D** entropy (curvature of log partition pressure, LC) ↔ **J** stat-mech (two-replica Gibbs measure, specific heat / fluctuation–response).

**Why new after nearest prior.** The object `C1` is the record's CJ-1 / BEST_BET (ledger C7-HIST-019 covers the same LC budget). This card is **EXTENDS, not a new object**: it (a) states the all-n conjecture as a single standalone inequality, (b) fixes the `m=1` Dirichlet form as the operative sufficient leaf, (c) corrects the reading that a spectral-gap proof is needed (none exists), (d) adds the two-point audit of §5 (new numbers above) and (e) records that the n=2 concentration/small-sector picture does **not** generalise to n=3. If the CRO judges the object identical to seeded C7-HIST-019 / CJ-1, merge to the canonical claim (`equivalent-to`) and count once — do not double-count.

**Falsifiable consequence / kill.** One certified global KKT point `(n,s,p)` with `C1<0` (or any point showing `C1≥0` is equivalent to `Θ_n≥0`, which kills the 'cheap sufficient' reading). Pre-registered test W1-IT-K1 in §4.

**Calibration quartet.**
- **C5 — PASS (no over-kill):** the statement is C7-specific and asserts no strictness theorem for vertex-transitive graphs; no C5 value is contradicted. (Not tested on C5; not claimed there.)
- **G27 — N/A:** C7-specific KKT inequality; yields no all-graph bound.
- **vacuity/MH-1 — PASS:** not satisfied by `uniform^{⊗k}`: for `s>u1`, `uniform` is not a KKT minimiser (`⟨u,W_s^{⊗n}u⟩=(1+2s)^n/7^n>m_n(s)`); the claim quantifies only over actual minimisers. Conclusion is not θ (only LC, conditionally).
- **prior-art — PASS:** 8 exact historical backlinks below; queries §9; nearest prior addressed; **independent dup_check pending** (candidate reviewer W1-SPEC / CRO).
- W32.3 / G0 / A38-3: not triggered (no multiplicative spectral point, no code witness).

**Historical backlinks (exact path:line + exact quote; ≥3 distinct files).**
- **HB-IT01-A** `research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:40` — `C_1 = Θ_n + E_q[(h(X)−h(Y))²] = Θ_n+2(Vh−Kuu) = 2Vh + E − Var_q(r)` — relation `extends` — target_status **PROVED** (exact algebra in record).
- **HB-IT01-B** `research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:12` — `**hierarchy of sufficient conditions** `C_m := Θ_n+2Σ_{k=1}^m⟨u,(I−K)^k u⟩_p`: `Φ_n ≥ C_m`, C_0=Θ_n, C_m↑Φ_n.` — relation `extends` — **PROVED** (identity).
- **HB-IT01-C** `research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md:7` — `**C₁(n,s) := 2Var_p(h) + E_q[a] − Var_q(r) ≥ 0** for every n≥1, every s∈[u₁,.60], every KKT minimiser p of m_n(s),` — relation `extends` — target_status **CONJECTURE**.
- **HB-IT01-D** `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:15` — `Hence $C_1(2,s)>0$ on the recorded branch (in fact exactly positive, not only nonnegative).` — relation `extends` — **CONDITIONAL** (on G2).
- **HB-IT01-E** `research/07_mechanism_campaigns/operation_c7_crash/phase5/proof-architect5/README.md:37` — `(P3)  : LC on [u1,s0] + Δ_n(s0)≥c ∀n ⇒ Θ ≤ θ exp(−F_{s0}^{−1}(c)(1−u1/s0))  [Proved]` — relation `requires` — **PROVED** (implication).
- **HB-IT01-F** `research/05_exact_theta_stages/stage30_exact_breakthrough/phase2_track3_linear_w323/S30_3_LINEAR_CONJD_IA.md:50` — `$$H(Y_s \mid X_s) \;=\; H(p) + \ln m - n\,\Lambda_n(s; p)\,\ln s.$$` — relation `requires` — **PROVED** (Gibbs entropy–slope identity).
- **HB-IT01-G** `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:98` — `But K has NO uniform gap (λmax<1=.9886 at .60; λmin=.0025); cⱼ=0 on the bottom of the spectrum is numerical only (lc-proof §4.1, §5).` — relation `calibrates` — **NUMERICAL/SOURCE**.
- **HB-IT01-H** `research/07_mechanism_campaigns/operation_c7_crash/phase5/proof-architect5/README.md:52` — `The corrected phase-5 covariance identity is `Var=2Var_p(h)−2⟨u,Ku⟩+Var_q(r)`; its surviving sufficient form is `δ:=Var_q(r)−E ≤ 2Var_p(h) ⇒ CS` (δ≤0 fails at n=5 sparse500).` — relation `extends` — **PROVED/NUMERICAL** (note: `δ≤2Vh` is `C1≥0`; `δ≤0` is `Θ_n≥0`).

**Cross-seat links (two-way accepted by message; CRO to record).**
- `CITE-IT-STAT-01` → **W1-STAT-01** (stat-mech pressure second derivative + Gibbs two-replica reading of the LC budget); label `extends`; reply state **accepted** (w1-stat message 2026-12-17).
- `CITE-IT-SPEC-01` → **W1-SPEC-02** (bordered Schur-complement / effective-resistance form of the all-n LC budget); label `extends`; reply state **accepted** (w1-spec). I record the no-uniform-gap clause (`1−λ_min=.0025`; `1−Kuu/Vh=.4784` n=2, `.4456` n=3) in this card; W1-SPEC-02 mirrors it.
- `CITE-IT-NUM-01` → **W1-NUM-01** (Hasse-norm arithmetic relaxation of the Delsarte face); label `extends`; reply state **accepted** (w1-num).
- `CITE-LOGIC-IT-01` → **W1-LOGIC-02** (conditional formal-proof-architecture card; its theorem candidate is G2 + C1 all-n + SP ⇒ Θ<θ; W1-IT-01 supplies the C1 claim, SP is an open premise not a separate IT claim); label `requires`; reply state **accepted** (w1-logic).
- `CITE-IT-GAME-01` → **W1-GAME-01** (symmetric potential-game duality for G2: KKT = symmetric Nash equilibrium of Q_s=W_s^{⊗2}; CE/CCE LP duals collapse exactly to −m=−.093257070 at s=3/5, so no equilibrium-polytope LP certifies G2); label `calibrates`; reply state **accepted** (w1-game). This is the game-theoretic control for the n=2 branch on which the exact C1 certificate is conditional.

**Dependencies / grader.** No logical dependency for the conjecture (SP is a *separate* open conjunct for the final `Θ<θ` implication; G2 is needed only to call the exact n=2 branch certificate a global statement). Independent grader: Verification Lead (W1-VERIFY), with W1-SPEC-02 as independent matrix-algebra replica. `dup_check`: reviewer W1-SPEC or CRO — **pending** (verdict `EXTENDS` candidate; do not record confirmed).
**Cost estimate.** W1-IT-C1 script = 0.32 s wall, <100 MB, CPU only, numpy. No solver. Trivial re-run.

---

### W1-IT-02 — Nonlinear SDPI / entropy–power defect on the response kernel (SDPI–EP)

| Evidence-Card field | value |
|---|---|
| claim_id | **W1-IT-02** |
| seat / category | W1-IT / **D** (primary), **B**, **J** |
| frontier | **F6** (restored top priority; H4/W13 never executed) |
| status | **CONJECTURE** (programme card: the statement below is the proposed implication; the required function `G` is conjectural; first calibration numbers are new) |
| type / sign | nonlinear entropy-power / non-conic inequality; sign: `F_s(G(x)) ≤ x−ε` on `(0,x0]` plus `Λ≤G(Δ)` forces `Δ≥x0` |

**Statement (SDPI–EP target, exact).** Fix `s∈(u1,3/5)`, `n≥1`, `p∈Argmin m_n(s)`; use `q,a,h,E` from W1-IT-01 and define the per-coordinate overlap density and entropy gap
`Λ_n(s;p) := E_q[a]/n`,   `Δ_n(s;p) := (H(p)+ln m_n(s))/n = H(p)/n − ln(1/m_n(s))/n`,
and `F_s(x) := h₂(x) + x ln(2s)` (`h₂` binary entropy; strictly increasing on `[0,2s/(1+2s)]`). **Proved (Stage 30, Thm S30-3A.Bridge):** `Δ_n(s;p) ≤ F_s(Λ_n(s;p))`, i.e. `Λ_n(s;p) ≥ F_s^{-1}(Δ_n(s;p))`.

**SDPI–EP conjecture.** There exist `s0∈(u1,3/5)`, `x0>0`, `ε>0`, and a concave nondecreasing `G:[0,∞)→[0,∞)` with `G(0)=0` such that for all `n≥1` and all `p∈Argmin m_n(s0)`
1. `Λ_n(s0;p) ≤ G(Δ_n(s0;p))`  (a nonlinear SDPI upper bound on the overlap density in terms of the entropy gap), and
2. `F_{s0}(G(x)) ≤ x−ε` for every `x∈(0,x0]`.
Then `Δ_n(s0;p)∉(0,x0]`; with `Δ_n(s0)>0` at every minimiser this gives `Δ_n(s0)≥x0 ∀n`, i.e. **SP**, and via (P3)+R30-1 `Θ<θ`.

**Mechanism.** This is the exact functional slot the record calls 'nonlinear SDPI / entropy-power' (H4, H22-011). The proved entropy–slope inequality uses the *max-entropy* fact `H(Y−X|X)≤H(Y−X)≤nF_s(Λ)`; its slack is `D_n:=F_s(Λ)−Δ≥0`. A genuinely nonlinear inequality is supposed to bound `Λ` from *above* by a function of `Δ` that is strictly smaller than the inverse of `F_s` near 0 (equivalently, force the entropy–slope ceiling not to be asymptotically tight). The object to test is the **slack** `D_n` and the ratio `Δ/F_s(Λ)`; a 'defect' mode would mean this ratio is bounded away from 1.

**Invariant/sign.** Invariant: the entropy–slope slack `D_n=F_s(Λ)−Δ≥0` (proved) and the ratio `Δ/F_s(Λ)`. Sign: the conjectured composition sign `F_s(G(x))−x ≤ −ε < 0` on `(0,x0]`.

**path_to_theta.** SDPI–EP (i)+(ii) ⇒ `Δ_n(s0)≥x0` for all `n` = **SP**; with LC (W1-IT-01) and the proved (P3) ⇒ `Θ<θ`.

**Assumption ledger.** §8-B: B1 entropy–slope identity PROVED (S30-3A.Bridge); B2 elementary implication; B3 `Δ_n(s0)>0`; B4 existence of G is the conjecture; B5 `s0∈(u1,3/5)`; B6 C5 equality control open.

**Formal correspondence (OBJECT → POSITIVITY SIGN → COMPLEXITY → ARGUMENT SHAPE).**
- **OBJECT:** the pair `(Λ_n, Δ_n)` of overlap density and entropy gap of the two-replica Gibbs pair; the `F_s` curve `Δ=h₂(Λ)+Λ ln(2s)`.
- **POSITIVITY SIGN:** sign of `F_s(G(x))−x+ε` on `(0,x0]`; the SDPI inequality is an *upper* envelope on Λ (opposite monotonicity to the proved lower envelope `F_s^{-1}`).
- **COMPLEXITY:** non-convex, non-conic, dimension-dependent functional inequality; no SDP lift (cf. W1-CONIC-03, W1-TCS-03).
- **ARGUMENT SHAPE:** entropy-power / Mrs-Gerber / strong-data-processing contraction of the entropy gap; large-deviation rate-function (Legendre) reading of `Δ` vs the 'energy' `Λ`.
- Imported field: **large deviations / information theory entropy-power** (D ↔ J); also adjacent to B (spectral gap of the response chain is absent).

**Why new after nearest prior.** H22-011 was 'raised (not executed)'; WALL_AUTOPSY H4/W13 say the nonlinear all-n object was never written. This card writes the *implication form* and the *object to measure* (`D_n`, `Δ/F_s(Λ)`), and gives the first calibration values. **No archive hit for this implication form**; the nearest prior is the Stage-30 entropy–slope identity (it supplies `F_s`) and the 1-D SDPI spectrum (Stage 29), neither of which is the `Λ≤G(Δ)` statement. Status stays CONJECTURE: no inequality candidate `G` is proved here.

**First calibration numbers (new, from the §5 minimiser data).** n=2 s=.60: `Λ=.149904377`, `Δ=.181535178`, `F_s(Λ)=.449873984`, slack `D=.268338806`, ratio `Δ/F_s(Λ)=.403525`. n=3 33-code: `Λ=.144458766`, `Δ=.132092123`, `F_s(Λ)=.439313547`, slack `D=.307221424`, ratio `.300678`. The slope floor is **not close to tight** at these points (ratio ≈0.30–0.40); no defect signal yet. 1-D exact SDPI constants available as controls: `s*(U±3)=cos²(π/7)=.811745`, `s*(B)=cos⁴(π/7)=.658930`, `s*(T_{1/8})=.022213` (Stage 29). Upper Mrs Gerber **super-tensorizes** at θ (`1.842336<1.892409=log(2θ)`; codes exceed the envelope) — a warning that a single-letter envelope is false and the required `G` must be genuinely n-uniform.

**Falsifiable consequence / kill.** (K2-a) exhibit a KKT point with `Δ∈(0,x0]` and `Λ>G(Δ)` for any proposed `G`; (K2-b) exhibit a KKT sequence at fixed `s0` with `Δ_n(s0)→0` and `Δ_n/F_{s0}(Λ_n)→1` (then no `G` with (2) can exist); (K2-c) `Δ_n(s0)=0` for some n (boundary). Current data: no kill; neither (a) nor (b) observed.

**Prior art (historical backlinks).**
- **HB-IT02-A** `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:46` — `### H4 — SDPI / entropy-power: the nonlinear all-n inequality was never executed` — relation `extends` — **SOURCE/U (untested)**.
- **HB-IT02-B** `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:49` — `What is proved: exact 1-D SDPI constants (s*(U±3)=cos²(π/7)=0.811745) and that linear/entropy inequalities are θ-tight. The genuinely nonlinear, tensorizing object (H4) was never written or evaluated (`phase0/information-theory/README.md:28,41`).` — relation `extends` — **SOURCE**.
- **HB-IT02-C** `research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:129` — `**Claim.** By Thm R30-1, Θ<ϑ ⟺ ∃s₀∈(u₁,0.60): Θ_COP(s₀)<ϑ. A genuinely **nonlinear, non-conic, tensorizing** functional inequality (entropy-power / Reverse Brascamp–Lieb, 2026 EPnI import) on p∈Δ(ℤ₇ⁿ) for the full-support kernel W_{s₀} can beat the conic walls that snap back to ϑ (𝒦₁, 𝒦₂, perfect-support, MDS time-sharing).` — relation `extends` — **CONJECTURE (H4)**.
- **HB-IT02-D** `research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md:131` — `**Nearest prior.** Stage 30 Thm R30-1 + three-term defect decomposition 2u₁−Q_j=D_incoh+D_subext+D_phase; Stage 32–33 conic seals; Stage 38 Door 5 (100% unexecuted). **First test:** evaluate a candidate entropy-power inequality on the exact d=2 optimiser (the `9K₁+K₄` crystal for s∈[.70,.95], 505/49 at s=.75, and the certified p₂* bump) and demand exact equality on the C5 control (I₅^m has zero defect).` — relation `extends` — **CONJECTURE**.
- **HB-IT02-E** `research/06_socratic_steps/socratic_step22_grand_blackboard/wave1/stat_mech/ROUND3_DEEP.md:161` — `Not executed. After the Round-2 retraction of H22-006 (pass-band = Delsarte LP) no concrete SDPI candidate` — relation `extends` — **SOURCE**.
- **HB-IT02-F** `research/06_socratic_steps/socratic_step22_grand_blackboard/HYPOTHESIS_LEDGER.md:17` — `| H22-011 | nonlinear entropy-power inequality (SDPI) | stat_mech | raised (not executed) | deferred to Round 2 |` — relation `extends` — **SOURCE (raised/not executed)**.
- **HB-IT02-G** `research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_b_mg_sheaf/S29_B_MG_ANTIPODAL_SHEAF.md:37` — `**$s^* = \cos^2(\pi/7) = \mathbf{0.811745}$**` (prefix `**$U_{\{0,1\}} \equiv \delta_{-3} * U_{\pm 3}$:** $H = 0.693147$, $\lambda_2 = \cos(\pi/7) = 0.900969$, `) — relation `calibrates` — **PROVED (1-D SDPI spectrum)**.
- **HB-IT02-H** `research/05_exact_theta_stages/stage29_grand_discovery/phase2_track_b_mg_sheaf/S29_B_MG_ANTIPODAL_SHEAF.md:56` — `**`[BOUNDARY]` Exact Failure of Upper Mrs. Gerber Tensorization:** On 1D $\mathbb{F}_7$ at $h = \log\vartheta_7 = 1.199262$, numerical optimization proves $\max_{H(p)=h} H(U_{\{0,1\}} * p) = \mathbf{1.842336} < \mathbf{1.892409} = \log(2\vartheta_7)$` — relation `calibrates` — **NUMERICAL**.
- **HB-IT02-I** `research/07_mechanism_campaigns/operation_c7_crash/phase5/lc-proof/README.md:89` — `The natural entropy-gap quantity (Phase-1 Δ_n) is a different object; its only general inequality is the tautology H(p)≥−log⟨p,Wp⟩. A tensorizing entropy-power/BL inequality would have to beat the product value, impossible since m_2<m_1². Recorded as an unused door, with no candidate inequality.` — relation `extends` — **SOURCE**.
- **HB-IT02-J** `research/07_mechanism_campaigns/c7_discovery_lab/seats/cartographer.md:45` — `- **Claim.** A nonlinear all-n inequality on distributions supported on independent sets (e.g. Σₓμₓ²≥θ^{−n}, or an SDPI entropy-power inequality on W_s) whose validity is tested off the conic ladder. **Field:** information theory (SDPI; nonlinear entropy-power).` — relation `extends` — **CONJECTURE (CAR-3)**.
- **HB-IT02-K** `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:154` — `4. **SDPI H4 first evaluation** (H4): write the nonlinear inequality and evaluate it on the exact d=2 optimiser; fail ⇒ kill; equality on C5 required.` — relation `requires` — **SOURCE**.

**Cross-seat links.**
- `CITE-IT-STAT-02` → **W1-STAT-01** (SDPI secondary; stat-mech pressure/Gibbs reading); label `extends`; reply state **accepted** (w1-stat, message).
- `CITE-IT-OPALG-01` → **W1-OPALG-01** (θ-body domination / all-n tracial θ-ceiling, W8); label `calibrates`; reply state **accepted** (w1-opalg).
- `CITE-IT-OPALG-02` → **W1-OPALG-03** (free-cumulant / Ursell transform of the independence polynomial; exact rational table, κ4(C5)=−25/16 refutes positivity); label `calibrates`; reply state **accepted** (w1-opalg). It is an independent nonlinear-invariant control of the same non-conic/nonlinear type; its C5 negativity is a warning that nonlinear invariants need not be sign-definite.
- `CITE-IT-CONIC-01` → **W1-CONIC-03** (F5 non-conic/proof-complexity card; conic-ladder no-go, why a nonlinear all-n inequality is needed); label `extends`; reply state **accepted** (w1-conic).
- `CITE-IT-TCS-01` → **W1-TCS-03** (non-conic/non-SDP proof-system barrier; CG/odd-cycle no-go); label `extends`; reply state **accepted** (w1-tcs).
- `CITE-IT-LOGIC-01` → **W1-LOGIC-01** (Boolean Nullstellensatz degree barrier; an independent no-go control for bounded-degree non-conic routes); label `calibrates`; reply state **accepted** (w1-logic).
- `CITE-IT-GAME-02` → **W1-GAME-03** (replica-symmetric overlap / Gibbs-stability reading of q(x,y)=p_x p_y W_xy/m and Φ_n/C1); label `extends`; reply state **accepted** (w1-game). Shares the same two-replica Gibbs pair and overlap observable as W1-IT-02; it supplies the duality/stability reading of the (Λ,Δ) object.

**Calibration quartet.** C5: N/A (no C5 claim; equality control not yet written — flagged as an open test, see H4 text). G27: N/A (C7-specific). vacuity: PASS — the statement is not satisfied by `uniform^{⊗k}` (not a minimiser; `Δ=0` there is excluded by the hypothesis `Δ>0`); conclusion is not θ. prior: PASS — 11 backlinks, queries §9, nearest prior addressed; independent dup_check pending.
**Dependencies / grader.** No proved dependency; uses Thm S30-3A.Bridge (PROVED) for `F_s`. Grader: Verification Lead; independent review of the inequality form by W1-STAT / W1-CONIC. `dup_check`: pending (candidate novelty: **NEW** implication form; nearest prior H4/H22-011 which never wrote an inequality).
**Cost estimate.** The suggested first evaluation is pure arithmetic on the recorded minimisers (<1 s); constructing/testing a candidate `G` is a small LP/SOS on the `(Λ,Δ)` data (minutes). No large compute requested.

---

### W1-IT-03 — Fractional-cover Λ-Shearer defect (FI-4) and the code-aware charge

| Evidence-Card field | value |
|---|---|
| claim_id | **W1-IT-03** |
| seat / category | W1-IT / **D** (primary), **A**, **B** |
| frontier | **F6** (also the seat live list; θ-strength only) |
| status | **CONJECTURE** (open); [NUMERICAL] surviving tests; FSθ weight-only strengthening **REFUTED (numerical, SCS; dual-solver pending)** |
| type / sign | entropy inequality (all-n), θ-strength only: proves `Θ≤θ`, not strictness |

**Statement (FI-4, exact quantifiers).** Let `C⊆C7^n` be independent, `U` uniform on `C`, `q_B` the `B`-marginal of `U`. A fractional cover is `(B_j,α_j)` with `B_j⊆[n]`, `α_j>0`, `Σ_{j:i∈B_j}α_j=1` for all `i`. With `Λ_B(q)=H(q)+max_{x∈TH(C7^B)}Σ_v q_v log x_v = inf_{w>0}[log θ_B(w)−⟨q,log w⟩]`,
`∀n ∀ independent C⊆C7^n ∀ fractional covers (B_j,α_j):  log|C| ≤ Σ_j α_j Λ_{B_j}(q_j).`
Equivalent **Λ-Shearer defect** form (missing lemma M): `Σ_j α_j(H(q_j)−Λ_{B_j}(q_j)) ≤ Σ_j α_j H(q_j)−H(U)`. A partition (`α=1`, disjoint blocks) is E5; the three-pair cover is a vertex of the fractional-cover polytope and is not a convex combination of partitions.

**Proved pieces.** Conditional Marton lemma: for any block `B` and `R=[n]\B`, `H(U_B|U_R)≤Λ_B(q_B)` (condition on `U_R`, E5 on the fiber, concavity of `Λ_B`). It re-derives E5 for partitions; it does not extend to fractional covers by itself. `Λ_B(q)≤H(q)`; for `q` uniform on C7, `Λ_1=logθ<log7=H` — the missing amount is exactly the θ-saving (`fi4-prover:67`).

**What is dead (do not re-run).** FSθ: `log θ_{C7^n}(∏_j w_j^{∘π_{B_j}^{α_j}}) ≤ Σ_j α_j log θ_{C7^{B_j}}(w_j)` for all `w_j>0` — numerically false at n=2 (5/12 random-weight trials, ratios 1.014–4.798) and n=3 (2/2, ratios 2.168, 2.033), SCS eps=1e-6, calibration θ(C7)=3.31766685, θ(C7²)=11.00691650, θ(C7³)=36.5172832692; CLARABEL re-solve pending. So no weight-only Hölder/Shearer proof of FI-4 exists.

**New formal proposal in this card (candidate, untested): CMI charge.** In Shearer's random-order proof, with `π` uniform, the defect decomposes as
`D_Sh := Σ_j α_j H(U_{B_j})−H(U) = Σ_i E_π Σ_{j∋i} α_j I(U_i; U_{π(<i)\setminus B_j} | U_{π(<i)}∩B_j)`.
By conditional Marton, each block's θ-saving satisfies `S_j:=H(q_j)−Λ_{B_j}(q_j) ≤ I(U_{B_j};U_{B_j^c})`. Candidate sufficient route: prove a **charge inequality** that allocates the savings to the conditional-MI terms (`S_j` charged to the random-order CMI leaving `B_j` at the last coordinate of `B_j`), in particular test whether `Σ_j α_j I(U_{B_j};U_{B_j^c}) ≤ D_Sh` holds on the recorded 33-code (this particular sum is **not** known; a false answer would only kill that allocation, not FI-4). This is the information-theoretic content: Shearer defect ↔ conditional mutual information allocation.

**Invariant/sign.** Invariant: the Shearer defect `D_Sh=Σ_jα_jH(q_j)−H(U)≥0` and the θ-savings `S=Σ_jα_j(H(q_j)−Λ_{B_j}(q_j))≥0`; the missing sign is `D_Sh−S≥0` (FI-4 ⇔ this).

**path_to_theta.** None by itself (θ-strength only): proving FI-4 forces `Θ≤θ`, not strictness, because the iid uniform θ-design saturates all block faces. It can matter only if the equality case (simultaneously `q_{B_j}∈S(C7^{B_j})` for overlapping blocks) is shown incompatible with a θ-rate code, or combined with a nonlocal condition (e.g. K-flat/FC-1, or W1-IT-02). (The missing lemma M and the equality analysis are the only route; state honestly that the path is blocked at equality.)

**Assumption ledger.** §8-C: C1 FI-4 as stated; C2 q_j uniform-code marginals; C3 conditional Marton PROVED; C4 FSθ dead (numerical); C5 CMI charge untested; C6 θ-strength only.

**Formal correspondence.** OBJECT: fractional coordinate cover and the θ-body functionals Λ_B; POSITIVITY SIGN: Shearer defect must dominate total θ-savings (`D_Sh−S≥0`); COMPLEXITY: all-n, non-SDP, block-overlap consistency; ARGUMENT SHAPE: Shearer's entropy splitting / random-order conditioning + θ-body duality + conditional Marton. Field D ↔ A/B.

**Why new after nearest prior.** FI-4 itself is the discovery-lab candidate (field-information FI-4). This card **EXTENDS** it by: (i) recasting it as the defect inequality M; (ii) recording the FSθ refutation and the *code-aware* requirement; (iii) supplying the CMI charge decomposition as the next mechanism; (iv) noting the corrected n=3/n=4 numbers. It is **θ-strength only**: the iid uniform θ-design saturates all block faces, so FI-4 alone cannot prove strictness; its use is as a potential extra constraint on θ-tight sequences, not an engine.

**First decisive tests (already passed) and next.** n=3 orbit-0 33-code, three-pair cover α=1/2: `H=3.2024451212`, `Λ₂=2.3560458252, 2.3509693795, 2.3557956152`, `½ΣΛ₂=3.5314054100 > log33=3.4965075615`, margin **+0.0348978485** (CLARABEL/SCS agree <3e-7). Two more 33-code orbits: +0.04072, +0.04842. n=4 108-code, six-pair cover α=1/3 (not 1/2): `(1/3)ΣΛ₂=4.7908942183` vs `log108=4.6821312270`, margin **+0.108763**. The lead's first number `+.04477` was the 66-support KKT-p marginal, not the uniform code law — do not quote it as the code test. Next unrun falsifier: n=3 `Λ₃` at the 33-code (343-state theta-body SDP) or n=4 triples α=1/3; kill on any code/cover with RHS<log|C|.

**Prior art (historical backlinks).**
- **HB-IT03-A** `research/07_mechanism_campaigns/c7_discovery_lab/seats/fi4-prover.md:21` — `**FI-4.** For every fractional coordinate cover $(B_j,\alpha_j)$: $B_j\subseteq[n]$, $\alpha_j>0$, $\sum_{j:i\in B_j}\alpha_j=1\ \forall i$,` — relation `extends` — **CONJECTURE (open)**.
- **HB-IT03-B** `research/07_mechanism_campaigns/c7_discovery_lab/seats/fi4-prover.md:72` — `$$\sum_j\alpha_j\big(H(q_j)-\Lambda_{B_j}(q_j)\big)\ \le\ \sum_j\alpha_jH(q_j)-H(U).\qquad\text{(M)}$$` — relation `extends` — **CONJECTURE (missing lemma M)**.
- **HB-IT03-C** `research/07_mechanism_campaigns/c7_discovery_lab/seats/fi4-prover.md:62` — `**Conditional Marton lemma [Proved].** For any block B and $R=[n]\setminus B$, $H(U_B\mid U_R)\le\Lambda_B(q_B)$.` — relation `requires` — **PROVED**.
- **HB-IT03-D** `research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:12` — `- **One-sentence claim:** Block-Marton extends from partitions to fractional coordinate covers: $\log|C|\le\sum_j\alpha_j\Lambda_{B_j}(q_j)$ for every independent $C\subseteq Z_7^n$ and every $B_j\subseteq[n]$, $\alpha_j>0$, $\sum_{j:i\in B_j}\alpha_j=1$.` — relation `extends` — **CONJECTURE**.
- **HB-IT03-E** `research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:19` — `margin +.0348978485 over log33=3.4965075615; it still PASSES (CLARABEL/SCS agree <3e−7).` — relation `calibrates` — **NUMERICAL**.
- **HB-IT03-F** `research/07_mechanism_campaigns/c7_discovery_lab/TEST_LOG.md:61` — `1/2ΣΛ₂ =3.53140540997, margin +0.0348978485 over log33=3.4965075615. Still PASSES.` — relation `calibrates` — **NUMERICAL** (object-corrected T-03).
- **HB-IT03-G** `research/07_mechanism_campaigns/c7_discovery_lab/MECHANISM_CARDS.md:14` — `**This strengthening (FSθ) is numerically false** at n=2 (5/12 random-weight trials, ratios up to 4.80) and n=3 (2/2 trials) under SCS (T-07; CLARABEL pending); the weight-only proof route is dead.` — relation `refutes` — **NUMERICAL (FSθ REFUTED, CLARABEL pending)**.
- **HB-IT03-H** `research/07_mechanism_campaigns/c7_discovery_lab/seats/field-information.md:98` — `**Exact claim and quantifiers.** ∀n, ∀ independent C⊂C₇ⁿ, ∀ fractional covers (B_j,α_j). For a partition (α=1, disjoint) this is E5. For the n=2 cover {1},{2},{12} it is a convex combination of two valid partition bounds (trivially true). For general covers with ≥3 blocks it is new and unproved.` — relation `extends` — **CONJECTURE**.

**Cross-seat links (two-way accepted by message).**
- `CITE-IT-COMB-01` → **W1-COMB-01** (Q-ψ design-strength LP boundary / symmetrised Delsarte type-LP + OA strength); label `extends`; reply state **accepted** (w1-comb).
- `CITE-IT-SPEC-02` → **W1-SPEC-01** (G2 Schur certificate / exact branch control for the finite-branch tests); label `calibrates`; reply state **accepted** (w1-spec).
- `CITE-WILD-IT-1` → **W1-WILD-01** (holographic entropy-cone / MMI test for zero-error code entropy vectors; negative MMI on a 28-code); label `extends`; reply state **accepted** (w1-wild).

**Calibration quartet.** C5: N/A (no C5 claim; FI-4 is a general inequality about zero-error code marginals and does not over-kill C5 — the n=2 C5 optimum saturates). G27: N/A. vacuity: PASS — `uniform^{⊗k}` saturates block faces `q∈S(...)` and gives equality only in the iid limit; the inequality is about the uniform-on-code law and is not a tautology (for `q` uniform C7, `Λ_1=logθ<log7=H`). prior: PASS; independent dup_check pending.
**Dependencies / grader.** Depends on E5/conditional Marton (proved) and on the definition of `Λ_B` via the θ-body (proved). Grader: Verification Lead; independent algebraic reviewer (W1-COMB / W1-CONIC). `dup_check` pending. **Cost estimate.** Existing tests: 49-state SDP per pair (seconds); next 343-state Λ₃/4-triple SDP: minutes–hours CPU; no arbitrary cap.

---

## 3. Theorem candidate T-IT-1 (= W1-IT-01)

**Exact statement.** `∀n≥1 ∀s∈[u1,3/5] ∀p∈Argmin m_n(s):`
`C1(n,s;p) := 2Var_p(h)+E_q[a]−Var_q(r) = Θ_n(s;p)+E_q[(h(X)−h(Y))²] ≥ 0`,
with `q,K,a,h,E,r,Θ_n` as in W1-IT-01; equivalently `Var_q(r) ≤ E_q[a]+2Var_p(h)`. **Status: CONJECTURE** (not proved).

**Proof-obligation DAG (each edge is in the record and re-checked here).**
1. [PROVED] KKT ⇒ `q` has marginals `p`, `K` reversible, `K1=1`, `K|_T∈(0,1]` on support where stated; envelope identity `s²(log m_n)″=Var−E−2⟨u,K^{-1}u⟩=−Φ_n` (lc-proof:25,50).
2. [PROVED] `Θ_n=2Vh−(Var−E)=2Kuu+E−Var_q(r)`; covariance identity `Var=2Vh−2Kuu+Var_q(r)` (lc-proof:14,57; proof-architect5:52).
3. [PROVED] `Φ_n=Θ_n+2Σ_{j≥1}c_j²(1/λ_j−1)`; `C_m=Θ_n+2Σ_{k=1}^m⟨u,(I−K)^k u⟩_p`, `C_m↑Φ_n`; `C1=Θ_n+2(Vh−Kuu)=Θ_n+E_q[(h(X)−h(Y))²]` (lc-proof:11–13,32–44).
4. [PROVED] `C1≥0 ⇒ Θ_n≥0 ⇒ Φ_n≥0 ⇔ LC` (lc-proof:26).
5. [PROVED] `(P3)`/R30-1: LC on `[u1,s0]` plus SP at `s0` ⇒ `Θ ≤ θ exp(−F_{s0}^{-1}(c)(1−u1/s0)) < θ` (proof-architect5:37; BEST_BET:10).
**Missing lemma (the only open edge):** `C1(n,s;p)≥0` for every KKT minimiser. A weaker sufficient target is CS: `2Vh² ≥ (Var−E)Kuu` (numerics margin 21.98 at n=2 .60; 2.670 at n=3 33-code; ≥2.41 at all recorded rows).

**Dependency list / statuses.** SP — CONJECTURE/open (separate; not proved). G2 — open (conditional only for the exact n=2 certificate; not assumed by the all-n conjecture). P1 — REFUTED at .60, not used. C7-HIST-019 — CONJECTURE (same LC budget; merge candidate).
**Falsifier.** One certified global KKT point with `C1<0`. **Quantifier warning:** a negative `C1` at a merely local/near-KKT point refutes only the local-branch form.

---

## 4. Pre-registered kill test W1-IT-K1 (for T-IT-1 / W1-IT-01)

**Test.** Reconstruct the n=2 s=.60 S20 branch and load the saved n=3 33-code KKT vector; compute `C1`, `Θ_n`, `Φ_n`, the `C_m` truncation, and KKT residual. Run §5 script.
**Pass / kill thresholds.** PASS if `C1≥0` and `|KKT residual|≤1e-9` at every tested KKT point; **KILL** if `C1<0` at any certified KKT point (any n, s∈[u1,.60]). A KKT residual >1e-7 invalidates the point's use as an example, not the conjecture.
**Result already obtained (2026-12-17).** n=2 .60: `C1=+.260627141366`, KKT residual 1.4e-17; n=3 33-code: `C1=+.230685610836`, KKT residual 4.1e-11. Recorded ten Phase-5 rows all have C1≥.20 (C1/Θ∈[1.24,2.48], BEST_BET:12). **No kill.** Also new: n=3 `C_m=0.2307, 0.3421, 0.4377, 0.5207, 0.5931` for m=1..5, all positive; no sign crossing.
**Cost.** 0.32 s CPU, numpy only. **What it kills.** A negative C1 kills the all-n C1 route (then the LC budget would need Φ/CS directly); it would not kill LC/Θ_n itself.

---

## 5. Small reproducible compute path W1-IT-C1

**Inputs (read-only, repo root):** `research/07_mechanism_campaigns/c7_discovery_lab/checks/rt2_code33_0.600.npy` (343-vector, 66 nonzero entries) and the S20 support list from `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md:12` / phase2 entropy-mechanism. **Command:** save the block below as `w1it_audit.py` and run `python3 w1it_audit.py` from the repo root (Python 3.15 + numpy 2.5.4; CPU only). **Artifact:** this memo's numbers (stdout only; no extra files written). **Expected output:** the four lines quoted below the code. **Runtime:** 0.32 s wall (measured).

```python
# W1-IT-C1 — Dirichlet-budget audit (numpy only)
import numpy as np

A = np.zeros((7,7))
for i in range(7): A[i,(i+1)%7] = A[i,(i-1)%7] = 1.0

def stats(p, s=0.60):
    n = int(round(np.log(len(p))/np.log(7)))
    W1 = np.eye(7) + s*A; W = np.array([[1.0]])
    for _ in range(n): W = np.kron(W, W1)
    m = p @ (W @ p); supp = p > 1e-14; wp = W @ p
    kkt = max(np.abs(wp[supp]-m).max(), (m-wp[~supp]).max() if (~supp).any() else 0.0)
    co = np.array([[ (i // (7**(n-1-j))) % 7 for j in range(n)] for i in range(7**n)])
    a = np.zeros((7**n,7**n))
    for i in range(7**n):
        for j in range(7**n): a[i,j] = sum(A[co[i,k],co[j,k]] for k in range(n))
    Q = np.outer(p,p)*W/m; E = (Q*a).sum(); Var = (Q*(a-E)**2).sum()
    h = np.zeros(7**n); h[supp] = (Q[supp,:]*a[supp,:]).sum(axis=1)/p[supp]
    Vh = (p*(h-E)**2).sum(); r = a - np.add.outer(h,h) + E; Var_r = (Q*r*r).sum()
    idx = np.where(supp)[0]
    Ks = np.sqrt(p[idx])[:,None]*W[np.ix_(idx,idx)]*np.sqrt(p[idx])[None,:]/m
    lam, V = np.linalg.eigh(Ks); c = V.T @ ((h[idx]-E)*np.sqrt(p[idx]))
    Kuu = float(np.sum(c*c*lam)); Theta = 2*Vh-(Var-E); C1 = 2*Vh+E-Var_r
    Phi = 2*np.sum(c*c/lam)-(Var-E)
    return n,m,kkt,E,Var,Vh,Var_r,Theta,C1,Phi,Kuu,lam,c

idx = np.array([0,4,5,7,9,16,17,18,20,22,23,24,27,31,33,35,36,40,44,45])
W2 = np.kron(np.eye(7)+0.6*A, np.eye(7)+0.6*A)
x = np.linalg.solve(W2[np.ix_(idx,idx)], np.ones(len(idx))); m2 = 1.0/x.sum()
p2 = np.zeros(49); p2[idx] = m2*x
p3 = np.load('research/07_mechanism_campaigns/c7_discovery_lab/checks/rt2_code33_0.600.npy')
for p in (p2, p3):
    n,m,kkt,E,Var,Vh,Var_r,Theta,C1,Phi,Kuu,lam,c = stats(p)
    print('n=%d m=%.15g kkt=%.2e E=%.12g Vh=%.12g Var_r=%.12g'%(n,m,kkt,E,Vh,Var_r))
    print('  Theta=%.12g C1=%.12g Phi=%.12g Kuu=%.12g 1-Kuu/Vh=%.6f'%(Theta,C1,Phi,Kuu,1-Kuu/Vh))
    if n==3:
        for mm in range(6):
            print('  C_%d=%.12g'%(mm, Theta+2*sum(c[j]**2*sum((1-lam[j])**k for k in range(1,mm+1)) for j in range(len(lam)))))
```

**Expected stdout (measured):**
```
n=2 m=0.0932570701676299 kkt=1.39e-17 E=0.299808754171 Vh=0.0936715719975 Var_r=0.2265247568
  Theta=0.171004665314 C1=0.260627141366 Phi=1.31266454128 Kuu=0.0488603339716 1-Kuu/Vh=0.478387
n=3 m=0.0286046394945827 kkt=4.05e-11 E=0.433376297681 Vh=0.149796580816 Var_r=0.502283848477
  Theta=0.0971976202279 C1=0.230685610836 Phi=3.17979965307 Kuu=0.0830525854798 1-Kuu/Vh=0.445564
  C_0=0.0971976202279
  C_1=0.230685610899
  C_2=0.342119450941
  C_3=0.437745456688
  C_4=0.520652834696
  C_5=0.593075974019
```

**What this establishes.** [NUMERICAL] only: at the two audited KKT points `C1>0`, the truncation hierarchy is positive to m=5, and the spectral/Dirichlet identities hold to ~1e-11. It does **not** prove the all-n conjecture. It is independent of the record's own scripts (reconstructed from the documented support/vector).

---

## 6. Cross-seat link ledger (two-way accepted by message; CRO to confirm/record)

| cite_id | my claim | target seat / claim | label | reply state | source |
|---|---|---|---|---|---|
| CITE-IT-STAT-01 | W1-IT-01 | W1-STAT-01 | extends | accepted | w1-stat message |
| CITE-IT-STAT-02 | W1-IT-02 | W1-STAT-01 | extends | accepted | w1-stat message |
| CITE-IT-SPEC-01 | W1-IT-01 | W1-SPEC-02 | extends | accepted | w1-spec message |
| CITE-IT-SPEC-02 | W1-IT-03 | W1-SPEC-01 | calibrates | accepted | w1-spec message |
| CITE-IT-NUM-01 | W1-IT-01 | W1-NUM-01 | extends | accepted | w1-num message |
| CITE-IT-COMB-01 | W1-IT-03 | W1-COMB-01 | extends | accepted | w1-comb message |
| CITE-IT-OPALG-01 | W1-IT-02 | W1-OPALG-01 | calibrates | accepted | w1-opalg message |
| CITE-IT-OPALG-02 | W1-IT-02 | W1-OPALG-03 | calibrates | accepted | w1-opalg message |
| CITE-IT-GAME-01 | W1-IT-01 | W1-GAME-01 | calibrates | accepted | w1-game message |
| CITE-IT-GAME-02 | W1-IT-02 | W1-GAME-03 | extends | accepted | w1-game message |
| CITE-IT-CONIC-01 | W1-IT-02 | W1-CONIC-03 | extends | accepted | w1-conic message |
| CITE-IT-TCS-01 | W1-IT-02 | W1-TCS-03 | extends | accepted | w1-tcs message |
| CITE-WILD-IT-1 | W1-IT-03 | W1-WILD-01 | extends | accepted | w1-wild message |
| CITE-LOGIC-IT-01 | W1-IT-01 | W1-LOGIC-02 | requires | accepted | w1-logic message |
| CITE-IT-LOGIC-01 | W1-IT-02 | W1-LOGIC-01 | calibrates | accepted | w1-logic message |

**Per-card counts.** W1-IT-01: 5 accepted two-way cross-seat links (STAT-01, SPEC-02, NUM-01, LOGIC-02, GAME-01). W1-IT-02: 7 accepted (STAT-01, OPALG-01, OPALG-03, CONIC-03, TCS-03, LOGIC-01, GAME-03). W1-IT-03: 3 accepted (COMB-01, SPEC-01, WILD-01). Every card ≥2. (CRO must still record them; message acceptances are not graph records until then.)

**Declined / not used.** W1-TENSOR offered CITE-TENSOR-IT-01 for a Face-I / entropy spectral-point card; W1-IT has no such card, so the link was declined rather than stretched. W1-WILD-02/03 (causal-order and geodesic no-go) were also declined (no shared formal structure with an entropy inequality). W1-GAME did not confirm a claim id (no link recorded). No self-citations count.

---

## 7. Backlink verification

All quotes in the cards above were checked as literal substrings of the exact source line on 2026-12-17 (script: load line text; `assert quote in line and len(quote)<=240`). The check covers HB-IT01-A..H, HB-IT02-A..K, HB-IT03-A..H. Sources are repo-relative paths from the repo root. Where a quote begins with markdown syntax/space, the substring inside the line is used. `target_status` for a seeded ledger claim is copied from its ledger row; for a source node it is the status recorded in that source or its baseline row (marked SOURCE/NUMERICAL/PROVED accordingly).

---

## 8. Assumption ledger

**W1-IT-01 (T-IT-1).** A1 `p` is a global minimiser (Argmin; KKT/SONC only); local KKT points define a weaker local-branch statement. A2 `s∈[u1,3/5]`; statements at phase breakpoints are one-sided. A3 `K|_T≻0` for Φ; C1 needs no inverse. A4 the final `Θ<θ` corollary additionally assumes SP at some `s0` and LC on `[u1,s0]` (both open). A5 the exact n=2 branch is conditional on G2. A6 no symmetry assumption; no P1; no spectral gap. A7 calibration quartet as stated.
**W1-IT-02.** B1 uses Thm S30-3A.Bridge [PROVED]. B2 the implication (1)+(2) ⇒ SP is elementary (contrapositive on `0<Δ≤x0`). B3 `Δ_n(s0)>0 ∀n` (a boundary case to check; true at all recorded points). B4 existence of `G` is the conjecture itself (no candidate claimed). B5 `s0∈(u1,3/5)`. B6 C5 equality control not written yet (open).
**W1-IT-03.** C1 FI-4 as stated. C2 `q_j` are marginals of the uniform law on `C` (not a KKT p-law; corrected T-03). C3 conditional Marton [PROVED]. C4 FSθ is dead (numerical, CLARABEL pending). C5 the CMI charge inequality is a proposed sufficient lemma, untested. C6 all-n quantifier; no strictness claim (θ-strength only).

---

## 9. Duplicate-check / archive-search log

**Search method.** Read-only FTS5 snapshot `/private/tmp/w1it_index.sqlite` (92,406 chunks / 5,760 files), SQLite `MATCH` over token-OR of the query; top hits by bm25. Exact query strings (representative):
- `nonlinear SDPI entropy power` → WALL_AUTOPSY_DRAFT:46; cartographer.md:44; PROBLEM_ANATOMY_PHYSICS:127; round6/archive_synth:91; stage38 history check:96
- `response Dirichlet log concavity` → phase2 entropy-mechanism:62; PHASE2:30; REASSESSMENT:41; PHASE3:23; conjecturer:47; phase3/m1-lc:22
- `entropy floor SP minimiser` → phase4 wild-fallback:54; conjecturer:127; phase1 itgap-proof:86; phase5 red-team5:91
- `SDPI strong data processing inequality spectrum cos pi/7` → cartographer:44; round6 archive_synth:91; S29_B_MG_ANTIPODAL_SHEAF:26; field-analysis:223
- `Renyi entropy power C7` → field-analysis:223; spectral_synth:81; stage38 blueprint:153; stage32 beat2:167; cycle24 packing:41
- `guessing number graph entropy` → mechanism-hunter:45; WAVE1_SEAT_BRIEFS:81; no in-repo work (lower-bound direction; screened out)
- `list decoding C7` → KILL_LOG:37; field-information:54; spectral_synth:88; cycle15:40
- `FI-4 fractional cover Shearer Lambda` → fi4-prover:21; MECHANISM_CARDS:12; TEST_LOG:44; field-information:90
- `H4 SDPI never executed` → WALL_AUTOPSY:46,49,76,118,154; HYPOTHESIS_LEDGER:17

**Nearest prior and object keys.**
- W1-IT-01 object key: `C1-RESPONSE-DIRICHLET-BUDGET | POSITIVE | KKT-CURVATURE (all-n) | DIRICHLET-FORM / FLUCTUATION-RESPONSE`. Aliases: `δ≤2Vh`, `L1′`, `C_1`, `m=1 truncation of Φ`, `response–Dirichlet LC budget`. Nearest prior: CJ-1 / BEST_BET:7,12,16; C7-HIST-019; lc-proof:40. Candidate verdict: **EXTENDS** (ledger formalisation of the same object; merge if CRO judges equivalent).
- W1-IT-02 object key: `SDPI-EP | POSITIVE (upper envelope) | NON-CONIC-NONLINEAR | ENTROPY-POWER / MRS-GERBER`. Aliases: `nonlinear SDPI`, `entropy-power inequality`, `H4`, `H22-011`, `CAR-3`. Nearest prior: H4/H22-011 (never executed), Stage-30 entropy–slope identity (supplies F_s), Stage-29 1-D SDPI spectrum. Candidate verdict: **NEW** implication form (not seen in archive).
- W1-IT-03 object key: `FI-4-LAMBDA-SHEARER | NONNEGATIVE DEFECT | ALL-N ENTROPY INEQUALITY | SHEARER + THETA-BODY`. Aliases: `fractional-cover block-Marton`, `FI-4`, `Λ-Shearer defect`, `M`. Nearest prior: r6_branchA Thm A1.3 partition Marton (E5); FSθ (refuted); conditional Marton. Candidate verdict: **EXTENDS** (existing FI-4 card; adds defect form + CMI charge proposal).

**Screened out in this sitting (do not count as cards).** (i) Arikan list bound — K-06 killed (k-uniform hypothesis unavailable; k=1 gives 3.5). (ii) Naive `Σμ²≥θ^{-n}` on supports — this is the Delsarte θ bound in disguise; no new content. (iii) Spectral-concentration / small-sector reduction at n=2 — does not generalise (n=3 effective rank 18.1); recorded only as a negative note. (iv) Guessing-number / index-coding — no in-repo work; guessing number is a lower-bound (construction) direction; not pursued. (v) Naive `Σα I(U_B;U_{B^c}) ≤ D_Sh` CMI charge — flagged untested, not claimed.

**Independent-review status.** Author cannot confirm novelty. Proposed independent reviewers: W1-SPEC (W1-IT-01), W1-STAT/W1-CONIC (W1-IT-02), W1-COMB (W1-IT-03). Verdicts pending; do not mark confirmed in the ledger until CRO records them.

---

## 10. Calibration quartet summary

| claim | C5 | G27 | vacuity/MH-1 | prior-art | W32.3 | G0/A38-3 |
|---|---|---|---|---|---|---|
| W1-IT-01 | PASS (no over-kill; no C5 claim) | N/A (C7-specific) | PASS (uniform not a minimiser; not θ) | PASS (6 backlinks; dup pending) | N/A (no point) | N/A |
| W1-IT-02 | N/A (no C5 claim; equality control open) | N/A | PASS (not uniform; not θ) | PASS (11 backlinks; dup pending) | N/A | N/A |
| W1-IT-03 | N/A (no C5 claim) | N/A | PASS (uniform saturates block faces; not tautology) | PASS (8 backlinks; dup pending) | N/A | N/A |

Notes: none of the three cards claims a strictness theorem for all vertex-transitive graphs, so C5 is not over-killed. Priority of the quartet under AMENDMENT_1 remains: prior-art + calibration are gate conditions, not research limits.

---

## 11. Caveats and remaining work (short report to lead)

- **Corridor:** unchanged; no bound moved. **Cards:** W1-IT-01 (C1 Dirichlet budget), W1-IT-02 (nonlinear SDPI/entropy-power defect), W1-IT-03 (Λ-Shearer defect). **Theorem candidate:** T-IT-1 = W1-IT-01. **First test:** W1-IT-K1, PASS (no kill): C1=.260627141 (n=2 s=.60), .230685611 (n=3 33-code). **Links:** 15 accepted two-way cross-seat cite_ids; ≥3 accepted per card; all 27 historical backlinks quote-verified.
- **What is genuinely new here:** (a) independent two-point Dirichlet-budget audit with the n=3 `C_m` hierarchy and the negative n=3 spectral-spread observation (no n=2 small-sector concentration); (b) the SDPI–EP implication form and the slack numbers `F_s(Λ)−Δ` (.268, .307); (c) the CMI charge decomposition for FI-4 (proposed, untested). Everything else is ledger-ready formalisation of record objects.
- **Unresolved blockers:** all-n proof of C1; SP; G2 (n=2 global optimality); a written nonlinear inequality `G`; Λ₃ at the 33-code. Independent dup_check verdicts pending (CRO). The macOS archive-search tool is unusable (hardcoded root; index sync wiped the shared DB once); lead is repairing. No commit made.
- **Next step:** hand to CRO for admission/dup review; if admitted, the cheapest next computation is the 343-state Λ₃ theta-body SDP for the 33-code (or the CMI-charge numeric on the same code) and an SOS/algebraic attempt at C1 on the 5–6-state lumped n=2 chain (lc-proof §5).
