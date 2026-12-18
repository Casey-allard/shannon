# RED TEAM PLAN AUDIT — C7 GRAND BLACKBOARD v2

**Seat:** p0-auditor (independent Red Team Lead, Phase 0-E) · **Date:** 2026-12-17 · **Mode:** read-only audit; no plan text rewritten; no other file edited; no commit.

**Audited at 13:41 ET:** PLAN, CROSS, CHARTER, STAFF, plus the archive facts cited below. `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/` then contained only `CHARTER.md` and `STAFFING_MATRIX.md`; the other Phase-0 deliverables were in flight. This is an independent red-team opinion, not a consensus or a gate decision.

**Post-snapshot note (~13:50 ET).** After the audit snapshot, `CROSSREF_PROTOCOL.md`, `WAVE1_SEAT_BRIEFS.md`, `OAI_EVIDENCE_CARDS.md` and `claim_ledger.seed.jsonl` appeared in the campaign directory. I did not audit them line by line and they are not the subject of the findings below; spot-checks show `CROSSREF_PROTOCOL.md` already adds `nearest_prior`, `assumption_broken`, `dup_check` and independent-replica fields. Where a finding below asks for something the new protocol already defines, read it as “apply and enforce this, and surface it in the ledger”; the main gaps remain F1/F3 status, the missing F6–F9 routes, no `path_to_theta` or cost estimate, the 14-seat/role count vs the 8-slot limit, and the undefined confidence/metrics.

## Citation keys

| key | file |
|---|---|
| PLAN | `research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md` |
| CROSS | `research/07_mechanism_campaigns/c7_discovery_lab/OPENAI_MATH_CROSSWALK_AND_GRAND_BLACKBOARD_2026-12-17.md` |
| CHARTER | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CHARTER.md` |
| STAFF | `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/STAFFING_MATRIX.md` |
| WST | `memory/WORKING_STATE.md` |
| REASSESS | `docs/REASSESSMENT_2026-12-17.md` |
| LAB | `research/07_mechanism_campaigns/c7_discovery_lab/FINAL_REPORT.md` |
| KILLLOG | `research/07_mechanism_campaigns/c7_discovery_lab/KILL_LOG.md` |
| TOURN | `research/07_mechanism_campaigns/c7_discovery_lab/TOURNAMENT.md` |
| BEST | `research/07_mechanism_campaigns/c7_discovery_lab/BEST_BET.md` |
| C1N2 | `research/07_mechanism_campaigns/c7_discovery_lab/C1_N2_CERTIFICATE.md` |
| G2BV | `research/07_mechanism_campaigns/c7_discovery_lab/G2_BRANCH_VALIDITY_2026-12-17.md` |
| P4 | `research/07_mechanism_campaigns/operation_c7_crash/PHASE4_SYNTHESIS.md` |
| P5 | `research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md` |
| RT1 | `research/07_mechanism_campaigns/c7_discovery_lab/seats/red-team-1.md` |
| RT2 | `research/07_mechanism_campaigns/c7_discovery_lab/seats/red-team-2.md` |
| WALL | `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md` |
| S41 | `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md` |
| V1 | `research/06_socratic_steps/socratic_step22_grand_blackboard/DISPATCH_PLAN.md` |
| G1PD | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md` |
| G2FV | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen2/redteam/gen2_final_verdict.md` |
| G3P | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/spectrum/gen3_proposal.md` |
| G3PD | `research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/spectrum/gen3_phase_d.md` |
| P3K2 | `research/07_mechanism_campaigns/operation_c7_crash/phase3/m1-global-cert/README.md` |
| BB22 | `research/06_socratic_steps/socratic_step22_grand_blackboard/BLACKBOARD.md` |
| AUDATA | `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/AUDIT_A_PROOFS_OPUS55.md` |

All citations are repo-relative `path:line`. Where I say “not found”, that means a filesystem grep over `research/` plus a read-only FTS query against `memory/ARCHIVE_INDEX.sqlite` at the snapshot above.

---

## 0. Verdict in one screen

**CONDITIONAL — do not run Wave 1 on the plan as written; apply the P0 items in §7 first.** The plan has the right ingredients: a mechanism-based (not chronological) taxonomy, claim ids with exact prior-art links, two-way citation, a ban on analogy-only cards, a calibration quartet, independent verification, and adversarial red teams. What it lacks is decision-grade machinery: a mandatory route from a card to Θ(C₇), a live-route inventory that survives contact with the latest closures, and metrics that cannot be satisfied by activity alone. Read against the record, v2 is a reprise of the Step 22 Grand Blackboard → Step 23 convocation → C7 Crash → Discovery Lab pattern. Those four broad campaigns in sequence left the corridor unchanged; the last one scored 20 cards, retained 5, and proved no theorem (LAB:8, 49–51, 73). Without the amendments the most likely v2 outcome is a fifth such cycle.

The six highest-damage defects, ranked:

1. **The two most live routes are missing.** The immediately preceding lab's best bet — the all-n response–Dirichlet/LC budget `C1`/`Φ_n` plus the entropy floor SP, with the n=2 exact certificate conditional on G2 — is not in F1–F5. Neither is any construction / Branch-A route (the only route that can prove Θ = θ), nor θ-rank/Conj L∞, nor the sub-partition-rank invariant named in WST:46–52. §5.
2. **The frontier slate is stale or unprovenanced.** F1's “Family 379 Escape B/C” rests on a 2026-12-01 Gen-1 audit but ignores later closures (Stage 41 `CS41-Cross-All-s`; Gen-2 R-F379; Gen-3 S5). F3's numbers (`181/2397/5061`, `9.2M/2.08B/9.28B`) and “Γ3” exist nowhere in the repo except in the plan and crosswalk. “K2 exhausted” and “branch validity exact” are stronger readings than the receipts support. §2.2, §3.1.
3. **The org chart cannot be staffed at the real 8-concurrent-agent limit.** The “core office, always active” list has 16 named offices plus an Advisory Board; Wave 1 is described as four divisions × 8–12 seats (32–48) in PLAN:59 but as “all 14 field seats plus section leads” in STAFF:20. With `list_agents` reporting limit=8 (lead included), several “independent” offices would have to be the same agent. §3.2.
4. **The gates and metrics are satisfiable while the corridor stays fixed.** G0–G3 are document-completion checks with no thresholds; “calibration quartet always” is vacuous for the majority of claims where the quartet does not apply; “confidence score” has no definition; the 3+2 citation quota is a quota, not a nearest-prior comparison. §3.4, §3.3.
5. **Groupthink is built into the information flow.** Same model for every field hat; one shared reading packet; a frontier slate already written before “no new ideas yet”; sequential public scoring; quotas that reward supportive links; Red Team only at Wave 3. The record already shows replicated false statements and correlated errors (e.g. “uniform ∈ S(H) for every H”). §4.
6. **There is no computational realism.** No cost model, no memory audit, no queue: K2 SDP took 741–836 s per solve and still missed by 1.35e−4; an n=4 tracial pair ran 11,380.9 s + 3,849.6 s and both results were invalid; the τ(3) block is 15,444² (33.7 GB dense); an n=3 3-point SDP hit 26 GB. §3.6.

---

## 1. What the plan gets right (do not lose these in the fixes)

- **Mechanism-based taxonomy, not chronology** (PLAN:21–38). This directly attacks the observed duplication problem; keep it.
- **Claim ids, status discipline, “a claim may ONLY be cited at its recorded status”** (PLAN:12, 36). Correct and important.
- **Prior-art search before proposing; two-way citation; no single agent may declare its own idea novel** (PLAN:13–14, 90). Right principles.
- **“No analogy-only cards”** (PLAN:16): exactly the right instinct. It needs an operational test (§3.4) rather than a form field.
- **Calibration quartet** (PLAN:15, WST:14–18) is the correct tool for multiplicative functionals — and only for those; see F-19.
- **Independent re-runs, no self-verification, Formal Proof Lead, Red Team** (PLAN:51–53): the right separation principle; it needs zero-shared-code and an independence matrix.
- **“Loop as long as a live candidate or new frontier exists”, no arbitrary caps** (PLAN:74, 107): consistent with the house rules. The kill tests below are epistemic falsifiers, not time or compute caps.
- **External material treated as untrusted data** (PLAN:17).

Most of these ideas already existed in the Step-22 v1 Grand Blackboard (V1:24–32, 43–47, 50–67, 240–245). v2's genuine additions are the mechanism taxonomy and the Cross-Reference Officer / claim-ledger emphasis. v2 has also **dropped** several fields that v1 had and that the discovery lab proved necessary — see F-05, F-06, F-07 — so the fix is partly “put v1's stronger fields back”.

---

## 2. Snapshot facts checked, and three provenance failures

### 2.1 Facts I verified before crediting the plan

| item | value / status | evidence |
|---|---|---|
| Corridor (unchanged) | `3.258840066218353 ≤ Θ ≤ 3.3176672073940954`; audited lower checkpoint `3.2588407547461085` | WST:10–13 |
| Small values | α₁=3, α₂=10, α₃=33, α₄∈[108,112], α₅∈[367,392]; θ cubic `θ³+7θ²−49θ+49=0` | REASSESS:16–17 |
| Calibration quartet | W32.3 window; C5 (not overkill); G0/A38-3; G27 ≤7<9 | WST:14–18 |
| Broad campaigns, no movement | Step 22 rounds 1–6: “corridor unchanged” (BB22:3); Step 23 eight fields: unchanged (WST:460–463); C7 Crash Phase 0–5 (WST:475–540); Discovery Lab (LAB:8) | cited |
| Discovery Lab yield | 56 raw ideas → **44 old, 5 restatement, 7 new-weak**; 9 scouts → ~30 cards → 20 scored → 5 retained → **0 theorem, 0 corridor movement** | LAB:22, 43, 51, 73 |
| Best bet after lab | all-n response–Dirichlet LC budget `C1 = 2Var_p(h)+E_q[a]−Var_q(r) ≥ 0` for KKT minimisers + entropy floor SP; P3 implication to Θ<θ | BEST:5–18; P5:15 |
| C1 n=2 certificate | exact Sturm positivity on S21 (deg 54/54) and S20 (deg 38/38); **conditional on G2**; independent verifier PASS | C1N2:1–15, 36–40 |
| G2 status | n=2 global optimality open; K2 dual `.093122280` vs candidate `.093257070` at .60, gap 1.35e−4; K2 solved and failed to close | P4:6–18 |
| G2 branch validity | exact on [0.555,l] and [h,0.60]; s* bracket [.5635461759667167, .5635461759667169]; “residual bookkeeping” [u1,.555] + transition still to state in writing | G2BV:20, 25–30 |
| Unsealed shapes after Stage 41 | (i) non-complement-symmetric Φ in W32.3; (ii) strictly sub-partition-rank invariant; (iii) growing-degree multivariate SOS; (iv) aperiodic/growing-dimension construction | WST:46–52 |
| Latest closures to beat | `CS41-Cross-All-s`: every OpenAI R1 crossing sum, all orders, all characteristics (S41:25, 111; AUDATA:26); Gen-2 R-F379: complete Family-379 closure including shifted-crossing sums (G2FV:14); Gen-3 S5 leaves approximate nonzero-error catalysts / crossing-wire exception (G3P:111–130; G3PD:13–18) | cited |
| Harness reality | `list_agents` reports `limit: 8` (lead included); at audit time 5 subagents running | this session |

### 2.2 Three provenance failures in the frontier slate as written

**P-1 (F1 — stale status).** PLAN:78 names “Family 379 Escape B/C: non-wire primitives (shifted crossings, border closure, catalytic wire borrowing) and graph-limit spectral points.” The crosswalk's only support is CROSS:20, which points at the **2026-12-01** Gen-1 audit G1PD:30–34, where Escape A/B/C were the then-surviving residues. But the later record claims: (i) Stage-41 `CS41-Cross-All-s` seals **all OpenAI R1 crossing sums at every order s ≥ 2 and every characteristic** (S41:25, 111; the line-by-line audit says “every OpenAI R1 crossing sum, at every order s, is ≥ H_f” — `AUDATA:26`); (ii) Gen-2 `R-F379` claims “COMPLETE CLOSURE OF OPENAI FAMILY 379 ON T-FITTING TENSORS … PLUS arbitrary m-summand ordinary sums & shifted-crossing sums” (G2FV:14); (iii) Gen-3 `S5` closes approximate nonzero-error catalysts except a crossing-wire SWAP exception (G3P:111–130; G3PD:13–18). I have not adjudicated which reading is final; the point is that **CROSS/PLAN did not reconcile the 2026-12-01 state with the later closures.** F1 cannot be dispatched until it names the exact surviving primitive and the theorem it escapes.

**P-2 (F3 — unsourced numbers, undefined object).** PLAN:80 and CROSS:33 state “Γ3 … monomial orbit counts 181/2397/5061 … pair-orbit counts 9.2M/2.08B/9.28B” and PLAN:27/CROSS:33 use “Gamma3” as if it were an established hierarchy. I could not find `5061`, `2397`, `9.2M`, `9.28B`, or `2.08B` in any context matching Γ3 in the repo other than PLAN and CROSS (filesystem grep over `research/`; FTS query). “Γ3”, its definition, symmetry group, and the level it belongs to appear nowhere else. No script, no receipt, no claim id. Treat as **UNVERIFIED** until a rerunnable derivation exists (KT-F3.1). A frontier whose whole feasibility argument is 9.2M–9.28B pair orbits must not be scheduled on a number nobody can trace.

**P-3 (F2 — over-compressed status words).** “K2 exhausted” (PLAN:79; CROSS:33) means only that the degree-8 Parrilo level-2 SOS was constructed, solved and **did not close** the n=2 global-optimality gap (P4:6–18: at .60, dual bound .093122280 vs candidate .093257070, gap 1.35e−4; “next gate: K3 (degree 10/12) or a non-SOS argument” — P4:18). It does not mean K2-class certificates are exhausted or that K3 has been tried. Likewise “branch validity exact” (PLAN:79) is ahead of the written receipt: G2BV:20 says “essentially closed except the tiny s* bracket and the u1-boundary bookkeeping”; G2BV:23–30 closes the bracket but still records “residual bookkeeping: explicitly state the [u1,0.555] segment with endpoint-zero and the transition argument”. These are fixable by naming the exact claim and the remaining statements — not by changing the words silently.

*Crosswalk note.* CROSS is a useful scout map, but it is not an evidence base: it has no URL/commit/exact-quote anchors for external claims (e.g. “752 manuscripts, 380 result families, ~42% Lean-formalised”, CROSS:8; “No OAI result says Shannon capacity, zero-error, theta, or independent-set”, CROSS:28), no search log for the negative claim, and its “our existing status” entries mostly cite no line. The OAI evidence cards (Phase 0-C) must supply those before any CROSS claim enters the ledger.

---

## 3. Plan-level defects and fixes (F-01 … F-32)

### 3.1 Strategy and problem framing

**F-01 (High) — no delta against four no-move campaigns.** PLAN has no post-mortem or “why this time is different” section, and it repeats design moves that Step 22 already had. Evidence: V1:24–32, 43–47, 50–67, 240–245 (goal primacy, assumption-broken field, path-to-Θ, assumption ledger, win definition); BLACKBOARD:3 (Step 22, rounds 1–6, corridor unchanged); WST:460–463 (Step 23, 8 fields, unchanged); WST:475–540 (Crash, unchanged); LAB:8, 73. REASSESS:61 says it in one line: “**Do not start another broad relaxation sweep. The marginal value is small; the map is already dense.**” Without a written answer to that, v2 is a broad field sweep by another name. *Fix:* before any seat starts, write `WHY_V2_IS_NOT_V1.md` with (i) the exact failure mode of each prior campaign, (ii) which of their cards closed, (iii) the three design changes that answer it, (iv) which v1 fields were lost and are being restored.

**F-02 (High) — “no new ideas yet” is contradicted by a pre-committed frontier slate.** PLAN:67 says Stage 0 is “Baseline and taxonomy … no new ideas yet”; PLAN:76–82 already fixes F1–F5 as “initial frontier slate (first build wave)”, written before the baseline exists. This anchors every Wave-1 reading packet (PLAN:87 includes “three frontier entries”). *Fix:* label §7 “provisional hypotheses to be tested against the baseline — not the map”; generate the final slate after G0; add at least one blind stream that never sees the slate first (see AGT-2).

**F-03 (High) — the frontier slate is stale/incomplete in status and unprovenanced.** P-1, P-2, P-3 above; F5 is only a topic (“number-theoretic/algebraic exact structure and non-SDP proof systems”), not a claim; F4 is only a field name. *Fix:* a one-page **frontier evidence card** per entry with: exact statement or object; current strongest closure theorem (path:line) and why it does not cover this; the assumption broken; nearest prior; the first kill test; cost; status. No card, no dispatch.

**F-04 (High) — missing routes (details in §5).** F1–F5 contain no entry for (a) the all-n response–Dirichlet `C1`/`Φ_n` budget + SP + G2 chain (BEST:5–18; C1N2; P5:15); (b) Branch A / aperiodic / growing-dimension construction (WST:52; S41:129–130; WALL H6); (c) θ-rank / fixed-level Lasserre limit `Conj L∞` (WALL H1; REASSESS:22, 48); (d) strictly sub-partition-rank tensor invariants (WST:50; S41:111). The plan's own unsealed-shapes list (WST:46–52) maps almost one-to-one to what is omitted. *Fix:* add F6–F9; publish the coverage map in §5.5; any unmapped shape gets an explicit “no live route known” note.

**F-05 (High) — no mandatory path to Θ, and no win definition.** v1 required a three-line “If this is true, how do we get from it to Θ(C₇) exactly?” and a section “Evaluation: what counts as a win” (V1:24, 59, 240–245). v2's ledger columns (PLAN:86) have no `path_to_theta` or consequence field; its card recipe (PLAN:69) is “3 mechanism cards, one theorem candidate, one kill test, one compute path”; its gates (PLAN:95–98) never ask what would change. A theorem candidate can be a restatement (see the Discovery Lab's FI-4: θ-strength only, cannot prove Θ<θ — TOURN:48). *Fix:* make `path_to_theta` and `if_true_then` mandatory; add the v1 win chart (ceiling outcome / high-value intermediate / not enough by itself / number-label rule — V1:240–245); classify outcome-neutral cards as annotations, not candidates.

**F-06 (Med) — the assumption ledger is gone.** v1 had one (V1:25, 44); v2's taxonomy categories cannot replace it. The record's actual battlefield is WALL H1–H6 (`WALL_AUTOPSY.md:24–63`) and W1–W19. *Fix:* import an `ASSUMPTION_LEDGER` from WALL; require every card to name the one load-bearing assumption it breaks, or be admitted only as a side note. This is also the anti-duplication mechanism: a candidate that breaks no known assumption is overwhelmingly likely to be old.

**F-07 (Med) — no consolidated “what not to re-run” register.** v2 speaks of prior-art search (PLAN:13) but its outputs list (PLAN:99) has no kill register, no assumption ledger, no novelty register. v1 had `KILL_LEDGER` and `NOVELTY_REGISTER` (V1:44–46). *Fix:* add `KILL_REGISTER.md` + `ASSUMPTION_LEDGER.md` to outputs; seed them from WST:22–43, REASSESS:25–40, KILLLOG, and the unsealed-shape list.

### 3.2 Staffing, governance and roles

**F-08 (High) — the staffing arithmetic is internally inconsistent and exceeds the harness by 2–6×.** STAFF:3–17 lists **16 always-active core offices** (Program Director; Chief Scientist; PMO; 4 Area PMs; Evidence Librarian; CRO; Integration Officer; Verification Lead; Red Team Lead; Formal Proof Lead; OpenAI Liaison; Operations Lead; Writing Director) plus an Advisory Board. PLAN:59 says “four divisions each with 8–12 seats” (32–48) while STAFF:20 says “Wave 1: all 14 field seats plus section leads”. The harness reports `limit: 8` concurrent subagents **including the lead**. By pigeonhole, at least nine of the 16 “always active” offices cannot be a separate agent; whichever way it is resolved, some “independent” roles collapse into the same person. *Fix:* publish one canonical `WAVE1_ROSTER` table: seat, named owner (agent), deliverable, write scope, expected cross-read; total distinct agents ≤ 8; an explicit independence matrix (author vs verifier vs red team vs adjudicator). Do not claim independence for a role that shares an agent with the author or the verifier. Prefer fewer, deeper seats per wave; wave count can grow.

**F-09 (High) — role labels are not field diversity or independent evidence.** All seats are prompt-instantiated instances of the same model reading the same archive. Fourteen field hats are a change of vocabulary, not a change of error distribution. The record shows correlated errors surviving across many seats: “uniform ∈ S(H) for every H” was repeated by expert seats and refuted by a P3 counterexample (RT1:28; RT2:56); the T-03 “33-code” test actually used the 66-support KKT vector (RT2:9); FI-4's own text said Q=4 while the score table gave Q=5 (RT2:52). *Fix:* treat agreement as weak evidence; add blind fresh-eyes seats, independent derivations from definitions, zero-shared-code reimplementation, external/human input where possible, and controls (KT-P7). Do not describe “the 14-field consensus” as evidence of truth.

**F-10 (High) — Red Team only at Wave 3, after the investment.** PLAN:59 puts independent red teams in Wave 3, after Wave 1 broad recon and Wave 2 cross-pollination. In the lab, the red teams found the most consequential errors late (T-03 object mismatch, α=1/2 cover, Q inconsistency, false universal claim — RT2:9, 52–56; RT1:69–71). *Fix:* one dedicated adversarial seat in Wave 1; every card gets an assigned adversarial reader (not its author); a fast `triage` pass before any deep dive; Red Team never grades its own authored card. The “top 5” decision should require an adversarial sign-off, not just a score.

**F-11 (Med) — authority and adjudication are undefined.** PLAN:45 gives PMO “conflict resolution”, PLAN:43 gives the Program Director “final sign-off”, PLAN:14 gives a seat “right of reply”, PLAN:91 says “all disagreements recorded, no silent overrides”; but no rule says who decides, on what evidence, or when a reply is closed. The Advisory Board has no membership, term, or decision rule (`STAFF:17`). Four offices overlap on synthesis maps (Chief Scientist “cross-field map”; Integration Officer “causal/DAG map”; Formal Proof Lead “proof DAG”; Writing Director “final synthesis”). *Fix:* write a one-paragraph adjudication rule (author reply → lead adjudicates in a ledger field, with citations; minority preserved; new evidence reopens); name membership or remove the Advisory Board; give the proof DAG one owner.

**F-12 (Med) — “weekly” cadence and role output quotas do not match the campaign clock.** PLAN:45, 91 requires weekly reports/memos while the prior teams completed multi-seat campaigns in hours (the lab and crash timestamps are all 2026-12-16/17). *Fix:* wave-completion artifacts only; drop weekly unless the user asks; time-boxed cadence is not needed to keep the loop honest.

**F-13 (Med) — shared mutable state with many writers; commit policy conflict.** PLAN:17, 74 requires every artifact committed and `WORKING_STATE` appended by the team, while the Phase-0 dispatch to this auditor says “no edits other than one file, no commit”. Many seats appending one 120 KB state file invites lost updates; the master ledger is a single file. *Fix:* seat writes to its own shard (`claims/<seat>.jsonl`, `seats/<seat>.md`), single-writer compiler at wave end merges into `claim_ledger.jsonl`, `CROSSREF_GRAPH`, `WAVE_N_SYNTHESIS.md`; write scopes declared on the shared task board; only lead commits. Decide explicitly whether phase 0 outputs are committed and record that decision.

### 3.3 Prior art, duplication, novelty

**F-14 (High) — the 3+2 citation quota is not a duplication test.** PLAN:88 requires “at least 3 backward historical links and 2 cross-seat links”. Link count says nothing about the **nearest** prior claim; a card can cite three irrelevant old claims and two friendly seats. The Discovery Lab's cold-start baseline was 49/56 non-new (**44 old + 5 restatement = 87.5%**, LAB:22) — without any citation quota. A quota will not lower that; it will formalise post-hoc citations. *Fix:* replace the quota with a **nearest-prior dossier**: the 3 closest known claims (path:line, one-line definition), an explicit subsumption/equivalence check for each, the assumption broken, and one discriminating test. An independent reader signs it. A card with no nearest prior found must show the query list + primitives searched and the index date.

**F-15 (High) — duplicate detection is under-specified and has no verdict classes.** PLAN:90 is one sentence: “keyword + mathematical-object matching over archive plus a semantic review by separate seat; no single agent can declare its own idea novel.” No classes, no evidence standard, no disagreement handling. The record has many aliases and re-derivations (Step 19 duplication audit: “most of … restates earlier work”, WST:371). *Fix:* define D-classes: **D0** exact restatement; **D1** same mechanism, new name; **D2** special case / implied by a prior theorem; **D3** already killed; **D4** new. For D1/D2 give the equivalence argument (definition map or two-sided inequality) and a discriminating evaluation on C5/C7/G27/W32.3. Reviewer signature + verdict field in the ledger; allow “UNCERTAIN → adjudicate”; never let the author set `novel?` (CRO only).

**F-16 (High) — no assumption-broken field; “no analogy-only” has no operational test.** PLAN:16 asks for “exact structural correspondence, the invariant, the sign, and a falsifiable consequence” but there is no field in the ledger (PLAN:86) for the assumption broken, and no criterion for “exact”. *Fix:* make every card carry (a) `assumption_broken` (one item from ASSUMPTION_LEDGER) and (b) a `structural_map` that an independent reviewer can restate from definitions, plus one numeric prediction (graph, value). “The sign” must be a signed inequality with stated domains. If the reviewer cannot restate the map without using the author's words, it is analogy-only and stays out of the tournament.

**F-17 (Med) — search protocol and absence-of-hit claims are not auditable.** PLAN:13 says “run archive_search on its topic and its mathematical primitives”; no query log is required, and the plan does not say what makes a negative search credible. CROSS:28 (“No OAI result says Shannon capacity …”) has no corpus version, no query list. *Fix:* record `search_queries` (terms + primitives + synonyms), corpus index date, top hits; a negative claim requires ≥3 query families and a named corpus snapshot. Prior hits are diagnostic; a hit list is evidence of nearest prior, not a veto.

### 3.4 Vacuity, gates and metrics

**F-18 (High) — G0–G3 are documentary, not epistemic, and have no thresholds.** PLAN:95–98: G0 “baseline coverage & statuses approved”; G1 “all ideas pass prior-art search and the calibration quartet”; G2 “numerical claim independently re-run; dual-solver/coercive check”; G3 “proof architecture complete and verifier signs off”. “Approved”, “complete” and “pass” are undefined; none requires that anything about Θ changes. The whole programme can pass every gate and report “no corridor movement” again. *Fix:* write acceptance criteria as observables: G0 = every historical claim has id, status, and ≥1 exact citation; a sample double-checked; every live frontier has a current-status evidence card. G1 = every admitted card has all fields, an independent nearest-prior sign-off, a non-N/A calibration outcome, and a kill test already run or marked UNTESTED. G2 = zero-shared-code rerun from the statement; dual solver agrees within declared tolerance; witness path + hash stored. G3 = every DAG node has a status; no cycle; verifier signs; finite claims exact/Lean. Also adopt the v1 win definition (V1:240–245).

**F-19 (High) — “calibration quartet always” is vacuous for most claims; the quartet's “vacuity/MH-1” leg is itself dead.** The quartet's four tests are statements about multiplicative graph functionals; the lab's own red team noted “no scored top card claims a multiplicative Φ, so W32.3/C5/G27 gates are not triggered” (RT2:88). So a brute G1 “all ideas pass the quartet” can only pass by N/A or by bad tests. Worse, PLAN:15's “vacuity/MH-1 (no tautologies)” names MH-1, which T-01 proved **vacuous** (KILLLOG:7–15; LAB:11): the only fresh finite test the reassessment offered was already implied by the G27 ghost theorem. *Fix:* an applicability matrix per card: `is_multiplicative_functional?`, `C5`, `G27`, `W32.3`, `G0`; **N/A is not a pass**; for non-multiplicative claims use domain controls (n=1 exact, n=2 α=10 / m₂ branch, C5 exact, G27) and say which. Replace “vacuity/MH-1” with an actual vacuity test (KT-P5).

**F-20 (High) — the undefined “confidence score” is the only proposed aggregation.** PLAN:71 says every surviving card gets “a confidence score and required proof steps”; nothing says the scale, who sets it, whether it is blinded, how it aggregates, or how it is scored against outcomes. PLAN:86 includes a `grader` column that is never defined. This invites uncalibrated authority and centralisation. *Fix:* separate three quantities — (a) **evidence grade** (PROVED paper/Lean/computer-assisted, exact certificate, independent numerical, single numerical, conjecture); (b) **decision leverage** (can it decide a branch? direct / conditional / no); (c) optional author **credence** 0–1 with a resolution criterion, later Brier-scored. Pre-register the rubric; blind double-score a sample and report agreement (KT-P6). If not defined, remove `confidence` from ranking.

**F-21 (High) — “kill condition” can be a tautology; there is no template.** PLAN:86, 88 requires a kill condition but not that it be executable. “Will be falsified if wrong” passes. *Fix:* mandatory `kill_test` object: statement of negation; runnable command/spec; expected observation if claim true; expected if false; tolerance; artifact path; cost. A card whose kill test cannot be executed this wave is `UNTESTED`, not `passed`. Kill conditions must be pre-registered before the first result.

**F-22 (Med) — quota metrics reward volume.** PLAN:69 requires 3 mechanism cards + 1 theorem candidate per seat — a field like topology will produce filler. *Fix:* “one strong card beats three weak”; allow `no card` with a reason; measure survivors per seat, not cards per seat; remove raw card/link counts from any decision.

**F-23 (Med) — no blind scoring, no inter-rater reliability, no controls.** PLAN:71 has “independent scorecards” but no blinding or agreement measure. Six-axis scores are known to be fragile: the lab's score table had FI-4 Q=5 while its own text said Q=4 (RT2:52), and five of the top-20 scores changed after audit (TOURN:34–40). *Fix:* double-score a blind sample, report agreement, include a known-false control statement; if agreement is low, treat scores as signals only. Require a `MINORITY_REPORT` line in every synthesis.

**F-24 (Med) — “novel? yes/no” is a single self-assessed bit.** PLAN:86 `novel? (yes/no)`; PLAN:90 says the separate seat reviews. It needs a verdict class, a reviewer name, and evidence; otherwise it is an honor system. *Fix:* CRO sets `novelty_verdict ∈ {D0,D1,D2,D3,D4,UNCERTAIN}` with argument + sign-off; random re-audit of a sample; report precision of “novel” flags.

### 3.5 Cross-reference, evidence, external material

**F-25 (Med) — the cross-reference graph's edge labels need semantics.** PLAN:89 labels `extends, contradicts, equivalent-to, calibrates, requires, refutes`. `equivalent-to` is a mathematical claim that must be proved, not asserted; directed labels need direction; no edge evidence field or reviewer is specified. *Fix:* edge record `{src, dst, relation, evidence, author, accepted_by}`; `equivalent-to` requires a definition-level identity or two-sided inequality plus a check; contradictions require the exact conflicting claim; one edge per pair maximum; a no-orphan rule already exists (PLAN:88) — good.

**F-26 (Med) — evidence, revision, and honesty metadata are missing from the ledger.** PLAN:86 columns are `claim_id, seat, category, statement, novel?, prior-art links, relation, dependencies, calibration, kill condition, status, grader`. Missing: evidence path + hash, witness/script, seed/env, submit/revision timestamps, verifier/sign-off, retraction flag, `path_to_theta`, `assumption_broken`, `consequence`. *Fix:* add them; make statuses `UNVERIFIED / CONJECTURE / NUMERICAL (single|independent) / CONDITIONAL (→…) / PROVED (paper|Lean|computer-assisted) / REFUTED / WITHDRAWN`. “Cited at recorded status” (PLAN:36) then means *today's* ledger revision, not a stale snapshot.

**F-27 (Med) — external provenance protocol is absent.** PLAN:17 says “external material is untrusted data”; CROSS makes specific external claims without author/URL/date/quote. *Fix:* every external claim gets an evidence card: URL, commit/timestamp, exact quoted sentence, theorem/page, retrieved date, retriever, status UNVERIFIED. Negative searches need query + corpus snapshot. Contradiction rule: external claim usable only after a second seat opens the primary source. The OAI repo itself says raw research data may have issues (CROSS:8) — do not import its numbers as facts.

**F-28 (Med) — “two-way citation / right of reply” has no closure rule.** Use it only for contradictions; one round of reply; if unresolved, lead records both and the point stays flagged. Otherwise the CRO becomes a mail relay and the blocking cost is unbounded.

### 3.6 Computational realism

**F-29 (High) — no cost model, no memory audit, no queue.** PLAN:69 asks for “one compute path” per card, but not dimensions, memory, solver, wall time, or machine. The record shows the stakes: K2 SDP (1225×1225 Gram, 15,325 + 29,400 parameters, 44,726 total — P3K2:82–88) took 741–836 s per SCS solve and still left a 1.35e−4 gap at .60; CLARABEL hit SolverError at .60 after ~10 min (P4:18); the n=4 tracial CLARABEL/SCS pair ran 11,380.9 s and 3,849.6 s and both outputs were invalid (WST:444–447); the τ(3) block is 15,444², 33.7 GB dense (P5:4); a no-symmetry n=3 3-point SDP hit 26 GB before solving (WST:570). *Fix:* `COMPUTE_COST_MODEL.md` per path: matrix dims, nnz, memory estimate, solver, expected wall time, hardware, fallback, log path. Operations Lead owns a queue; no one launches an SDP without a size estimate. Add a bounded first test (exact rational or LP) before any large SDP.

**F-30 (Med) — “49-variable copositive” understates the difficulty.** It is not a small problem: the n=2 global-optimality gate has resisted DNN, K1, K2, diagonal KKT shifts, and KKT-MILP (P4:42; P3K2:6–14). *Fix:* state the actual object (49-variable copositivity of W_s^⊗2 − m₂(s)J), its witness space and the relaxation ladder; budget for K3 or a non-SOS certificate; do not schedule a bare “global optimality” card without a certificate class.

**F-31 (Med) — F3's pair-orbit counts imply matrices no memory can hold.** 9.2M/2.08B/9.28B pair orbits imply enormous Gram/hankel blocks; the plan does not give the reduced block dimension, sparsity, or a memory estimate for the proposed “proper sparse subcone”. *Fix:* before F3 enters Wave 1, state the intended block, its exact dimension and symmetry reduction, a memory estimate, and whether the first test is an SDP or an LP. If not, the frontier is a wish.

**F-32 (Med) — no compute/queue coordination with a shared 32-core box.** PLAN:59 mentions “concurrency staged to the available subagent limit” but not to the actual CPU/RAM. Two SDPs at once can OOM; lab history includes 26 GB OOM. *Fix:* Operations Lead holds a simple queue with memory reservation; sequential heavy jobs; logs in tracked paths.

---

## 4. Groupthink audit — structural, not attitudinal

Groupthink here would not come from rude or timid agents; it comes from the information flow the plan specifies. The prior record shows that this risk is already realised, not hypothetical.

| pathway | where the plan creates it | evidence it already happened | countermeasure |
|---|---|---|---|
| one model, many field hats | 14 field seats, one model, one corpus (PLAN:57, 63) | the false claim “uniform ∈ S(H) for every H” was repeated across expert seats (RT1:28; RT2:56); T-03's object mismatch survived into the tournament (RT2:9) | blind derivations; zero-shared-code checks; external/human input; treat consensus as weak |
| shared reading packet | every seat gets the same category + adjacent categories + 3 frontier entries + quartet (PLAN:87) | cold-start 56 raw ideas were already 44 old + 5 restatement (LAB:22); after a shared packet the overlap can only grow | require write-first from definitions; let at least one seat see the problem unslanted |
| precommitted frontier slate | PLAN:76–82 before Stage 0; PLAN:67 says “no new ideas yet” | four consecutive broad campaigns ended with the same corridor (WST:10–13) | provisional slate; per-seat question; allow new categories; do not treat F1–F5 as exhaustive |
| public sequential scoring | “independent scorecards” then “confidence score” (PLAN:71); weekly memo (PLAN:91) | the pre-audit score table violated its own rubric for FI-4 (Q=5 vs text Q=4 — RT2:52); five of twenty scores changed after audit (TOURN:34–40) | blind double scoring; pre-register the rubric; report agreement; record disagreement |
| citation / cross-link quotas | PLAN:88 (3 historical + 2 cross-seat links) | 87.5% cold-start duplication despite no quota (LAB:22); most Step-19 “findings” restated prior work (WST:371) | nearest-prior dossier + explicit equivalence check; count relevance not links |
| office labels as authority | 16 always-active offices; Advisory Board without names (STAFF:3–17; PLAN:47) | with 8 slots, several roles are one person; “independence” is then a name, not a fact | seat→agent map; separation-of-duty matrix; do not call shared-agent roles independent |
| adversarial review last | Red Teams in Wave 3 (PLAN:59, 71) | the big catches (object mismatch, α=1/2 cover, Q inconsistency, false universal claim) came after broad investment (RT1/RT2; TOURN:34–40) | red-team seat from Wave 1; adversarial reader per card; kill before deep dive |
| no prediction discipline | “confidence score” undefined (PLAN:71); no pre-registered numbers | the lab pre-registered its kill tests well and that part worked (T-01, T-02); but scores were not calibrated | pre-register numeric predictions; resolve; Brier or simple hit-rate |
| no minority procedure | “all disagreements recorded” (PLAN:91) but no dissent sign-off | several corrections only appeared because a second team happened to re-run | MINORITY_REPORT field; named dissenter in synthesis |

### 4.1 Concrete anti-groupthink protocol (AGT-1 … AGT-10)

- **AGT-1 Write-first.** Every seat writes its first-pass claim list/memo from the problem statement **before** reading other seats' memos; hash it; compare later. The Discovery Lab's fresh-eyes Sprint 0 is the right precedent (LAB:20–24) — keep it, and report the before/after vocabulary overlap.
- **AGT-2 Permanent blind control seat.** At least one seat sees only the problem statement, corridor and definitions — no archive reading packet, no frontier slate. Its job is to say what it would try. If its ideas coincide with the anchored seats, that is information; if not, they enter the slate.
- **AGT-3 Blind double scoring + a known-false control.** Score a random sample blind; include at least one known-false control such as “uniform^k ∈ S(G) for every graph G” (false: P3; RT1:28) and one known-true control. Anyone who endorses the false control fails the calibration test; report the score.
- **AGT-4 Red team from Wave 1.** One dedicated adversarial seat is active at the first sitting; every card gets a different seat as assigned adversarial reader. Promotion requires an adversarial sign-off; disagreement goes to the lead in writing.
- **AGT-5 Force contradiction.** Each seat must record at least one explicit contradiction/refutation edge, and one paragraph “strongest case against my own card”. A set of cards with only supportive cross-links is not a review.
- **AGT-6 Pre-register numbers.** Every card states, before its first test: “if true, computation Y will give ≥ X; if false, < X”. Record outcome; score hits. This replaces undefined confidence with something resolvable.
- **AGT-7 External collision check.** For each candidate mechanism, run the archive search plus a small external literature query; record queries and results. Internal consensus is not evidence of novelty or truth.
- **AGT-8 Preserve minority.** Every synthesis carries a `MINORITY_REPORT` field (who, what, evidence) and a `DISAGREEMENTS` block. No “all agree” without named assent.
- **AGT-9 Model/observer diversity where available.** Prefer at least one audit from a different model family or a human/expert if available. If not available, say so explicitly in the write-up rather than calling same-model repeats “independent replication”.
- **AGT-10 Rotation.** Field seats rotate (PLAN:57); do not let one seat be both the only (a) author and (b) adversarial reviewer of a claim; reassign when a conflict is detected.

### 4.2 What would falsify this concern

If a blind seat independently reproduces nontrivial numbers (not just wording) and a blind double-score agrees with the unblinded order, and control questions are answered correctly, the groupthink risk is lower. I would then treat consensus as more informative. The plan should ask for exactly these checks, not assume them.

---

## 5. Missing realistic routes and the coverage gap

### 5.1 The lab's best bet — all-n response–Dirichlet (LC) budget + SP — is not in F1–F5

**What it is** (from BEST:5–18; P5:15; C1N2:5–7). For `m_n(s) = min_{p∈Δ} p^T W_s^⊗n p`, `W_s = I + sA(C7)`, `s ∈ [u1, .60]`, `u1 = 1/(2 cos(π/7)) ≈ .5549581321`, let at a KKT minimiser `q(x,y)=p_x p_y W_xy/m`, `a=a(x,y)=# adjacent coordinates`, `h(x)=E_q[a|X=x]`, `E=E_q[a]`, `r=a−h(X)−h(Y)+E`. The first truncation target is

`C1 = 2 Var_p(h) + E_q[a] − Var_q(r) = Θ_n + Dirichlet(h) ≥ 0`.

The stronger intact target is `Φ_n ≥ E_q[a]` (equivalently `(log m_n(e^{−β}))″ ≤ 0`). Together with the entropy floor SP `∃s0∈(u1,3/5), c>0, ∀n: Δ_n(s0) := min_{p∈argmin m_n(s0)} (H(p)+ln m_n(s0))/n ≥ c`, the proved P3 gives `Θ ≤ θ e^{−c(1−u1/s0)} < θ` (P5:15).

**Status.** n=1 LC holds for all graphs; n=2 exact on the recorded rational two-phase branch **conditional on G2** (C1N2:38–40; independent verifier PASS); n=3 33-code branch C1=.230685611 vs Θ=.097197620; C1/Θ ∈ [1.24,2.48] over the ten Phase-5 rows (BEST:12); no counterexample found; the pointwise strengthening CSB is refuted (KILLLOG:17–23). P1 block saturation is false on (.595688,1] (P5:8–12); so the finite reduction is lost and the remaining obligation is G2 + all-n LC + SP all-n. This is a *target*, not a promise — but it is the last all-n inequality candidate that passed its first corrected tests.

**Why it matters to the plan.** v2's §7 F2 is “G2 global optimality: 49-variable copositive Q_s − m(s)J; branch validity exact; K2 exhausted; low-rank-negative spectral/Schur/hyperbolicity routes.” That both (i) treats G2 as the frontier when G2 is only a conditional side gate, and (ii) never mentions the all-n LC/`C1`/`Φ_n`/SP chain which is the only reason G2 matters for Θ. (A plain text search of PLAN and CROSS finds no C1, Φ_n, LC, or SP frontier; only the word `Lasserre` in the taxonomy.) F4 (free probability) may be the same object in another language — if so, merge; do not list both.

**Proposed F6 (add).** “All-n response–Dirichlet LC budget `C1`/`Φ_n` plus entropy floor SP, conditional on n=2 G2.” Required fields: exact statement incl. quantifiers; dependency G2; first kill test (any KKT point with C1<0); the P3 chain and constants; known positive/negative data; cost.

### 5.2 Branch A — no construction / aperiodic route is in the first build wave

The upper bound is θ=3.3176672073940954 and the best audited lower bound is the d=700 C23 code at 3.2588407547461085 (WST:10–13). **Every** F1–F5 item aims at an upper bound, a structural lemma, or a finite SDP; if Θ=θ (the Step-23 conjecturer put Branch A at .35 vs Branch B .65 — `research/06_socratic_steps/socratic_step23_convocation/STEP23_SYNTHESIS.md:26`), no F1–F5 success proves the equality. `WST:52` lists “Aperiodic / growing-dimension constructive packing family” as one of the four unsealed shapes; `WALL:59–63` (H6) says the NonPerron barrier only excludes a *single finite automaton* whose growth rate equals θ, not a sequence approaching θ (Fekete); and S41:129–130 explicitly names an Option 3 above-C23 target (d=6 ≥1,198; d=7 ≥3,904; d=8 ≥12,721; or a non-periodic multi-frame Dual-Bohr at d=5: 368). None of this appears in F1–F5.

**Proposed F7 (add).** “Aperiodic / growing-state construction family above C23.” First tests: explicit zero-conflict code sequence, independent verification, rate per letter v. C23; compare to the S41 Option-3 targets. Kill: rate ≤ C23, or a finite-state automaton at exactly θ (NonPerron scope). This is also the only route that would falsify Θ<θ.

### 5.3 θ-rank / fixed-level Lasserre limit (Conj L∞) is not a frontier entry

WALL H1: `L_t := lim_n Las_t(C7^n)^{1/n}`; `L1=θ`; `L2≥3.27208497` (A41-1); `τ=(2,3,≥3,≥3)`; `τ(3)` blocked by a 15,444² block; Conj L∞ (`L_t=θ` for every fixed t) is open. If `L_t<θ` for any t then Θ≤L_t<θ at once; proving L_t=θ for all t closes the convex/SOS ladder. v2's taxonomy has “Lasserre” (PLAN:27) but the frontier slate has no entry for this. It may be what “Γ3” is intended to cover, but Γ3 is undefined (P-2). **Add F8 (or state that F3 covers it, with the definition).**

### 5.4 Strictly sub-partition-rank invariants are missing

WST:50 names “strictly sub-partition-rank border tensor invariant (Q̃ < pr̃) outside Haemers's 3.5 floor” as unsealed; S41:111 says the same: “Must break: use strictly sub-partition-rank invariants … or non-crossing-sum F_S(T) outside the Haemers floor.” It is not in F1–F5. **Add and give one concrete candidate object / evaluation.**

### 5.5 Coverage map: the four unsealed shapes vs F1–F5

| unsealed shape (WST:48–52) | in v2's F1–F5? | required fix |
|---|---|---|
| (1) non-complement-symmetric Φ ∈ Δ(G) inside W32.3 | partly, via F1 Escape C | F1 must state the W32.3 window and evaluate on C5, C7, C7bar, G27; not just say “spectral points” |
| (2) strictly sub-partition-rank invariant Q̃ < pr̃ | **none** | add; WST:50, S41:111 |
| (3) growing-degree multivariate SOS / non-quantum Bell-type | maybe F3 if Γ3 is this; undefined | define Γ3; otherwise add |
| (4) aperiodic / growing-dimension construction | **none** | add F7; WALL H6, S41:129–130 |
| extra: all-n LC/C1 + SP (lab best bet) | **none** | add F6; BEST:5–18; P5:15 |
| extra: θ-rank / Conj L∞ | **none** | add F8; WALL H1 |

### 5.6 Other omissions worth naming (lower priority)

- **No no-go / impossibility track.** Sometimes the next theorem is a closure; the plan has no “prove this candidate cannot work” frontier except the red team. This is acceptable if red team is continuous, but make it an explicit output class (`no-go lemma`), as the Discovery Lab did.
- **No external collision search beyond openai/math.** CROSS only inspects the OpenAI repo. Add a concrete external query list for the two live faces (asymptotic spectrum / Shannon capacity odd cycles; response–Dirichlet inequalities; non-SOS all-n upper bounds) with snapshots. Treat as untrusted evidence; no “no literature exists” claim without a logged search.
- **Finite exact data are calibration, not frontiers.** α₄∈[108,112], α₅∈[367,392] (REASSESS:16) are good controls; putting them in a frontier slate would repeat the retired finite-trophy chase (REASSESS:63).
- **No explicit allocation for proof effort.** The plan has 5 waves and a Formal Proof Lead, but no named candidate proof target; formalization should not start before a finite claim has passed G2/G3. Put a single `PROOF_DAG` ownership rule in place.

---

## 6. Exact kill tests

These are **epistemic falsifiers**, not time/compute caps or quit gates. A kill retires a *card or route* into `KILL_REGISTER.md` (with the exact reason and the assumption that failed). Re-entry requires a new assumption-breaking argument. Use the cheapest test first; record PASS / FAIL / UNTESTED.

### 6.1 Programme-level kill tests (KT-P)

| id | what is tested | exact test | what a failure means |
|---|---|---|---|
| **KT-P1** | Frontier provenance | For every numeric/status assertion in F1–F5, produce a rerunnable source or recomputation (path:line, script+output). Specifically: recompute the Γ3 orbit counts and define Γ3; check F1 against S41:25,111 / G2FV:14 / G3P:111–130; quote G2 branch items against G2BV:29. | If a number has no source: mark UNVERIFIED and do not dispatch. (I found no source for F3's counts except PLAN/CROSS.) |
| **KT-P2** | Replay / delta | Write `WHY_V2_IS_NOT_V1.md` + classify each F1–F5 in D-classes (D0–D4, §3.3). | If ≥3/5 are D0–D2 (restatement / same mechanism / implied) the “frontier” is not new: rebuild the slate before Wave 1. |
| **KT-P3** | Staffing feasibility | Fill a `WAVE1_ROSTER` table (seat, agent, deliverable, write scope, independence). Count distinct agents ≤ 8. | No roster, or an “independent” role sharing an agent with author/verifier → the independence claim is void; collapse roles. |
| **KT-P4** | Calibration applicability | Per card, fill the 4× applicability matrix (is multiplicative? C5, G27, W32.3, G0/A38-3) with a computed value or an explicit N/A + alternative control. | Any “quartet passed” with 0 non-vacuous tests = false pass; mark the gate unpassed. |
| **KT-P5** | Vacuity / consequence | Every admitted card must state `IF TRUE THEN`, `PATH_TO_THETA`, and `KILL_TEST`; check whether the truth value changes any bound/rank. | If it cannot move a bound or decide a branch: annotate as “side note”, not candidate. |
| **KT-P6** | Blind novelty precision | CRO + one blind seat independently assign D-class to a sample of cards; report disagreements. | If “novel” precision is low (majority D0–D2), the prior-art gate is not working; change it (never self-declare novel). |
| **KT-P7** | Groupthink controls | Before discussion, all seats answer 2 control claims: known-false “uniform^k ∈ S(G) for every graph G” (P3 counterexample; RT1:28) and known-true T-01. Also blind double-score a card sample. | If the false control is endorsed, or blind/unblind rankings disagree strongly, consensus is not evidence — add independent derivations. |
| **KT-P8** | Link relevance | Sample links; independent reviewer says whether each is a nearest prior / relevant relation. | If filler rate is high, the 3+2 quota is rewarding clutter: replace with nearest-prior dossier. |
| **KT-P9** | Ledger concurrency | Dry-run four shard writes → merge. Check no lost claims; all touched paths are in write scopes. | If merge is lossy/unsafe → single-writer compiler before Wave 1. |
| **KT-P10** | External provenance | For every external claim carried: URL, snapshot/commit, exact quote, retrieval date; for negative claims the query log. Re-open one source independently. | No provenance / cannot reproduce → downgrade to UNVERIFIED; do not cite. |
| **KT-P11** | Compute cost model | For every planned computation: dims, nnz, memory, solver, wall estimate, hardware, fallback; check against the known costs below. | If unknown or exceeds box → queue; replace with an exact/LP first test. |

Known costs to calibrate KT-P11: K2 SDP 1225×1225 Gram, 44,726 parameters (P3K2:82–88) → SCS 741–836 s per solve at .56/.58/.60; CLARABEL SolverError at .60 after ~10 min (P4:18); n=4 tracial CLARABEL 11,380.9 s and tight SCS 3,849.6 s, both invalid (WST:444–447); τ(3) block 15,444² → 33.7 GB dense (P5:4); no-sym n=3 3-point SDP hit 26 GB before solving (WST:570).

### 6.2 Frontier kill tests (KT-F)

#### KT-F1 — Family 379 Escape B/C (PLAN:78)
- **Status kill (no compute).** Read the exact statements of S41 `CS41-Cross-All-s` (S41:25, 111; `AUDATA:26`), G2FV:14 (`R-F379`), G3P:111–130 / G3PD:13–18. Is a “shifted-crossing sum” an R1 crossing sum or an ordinary sum covered by `R-F379`? Is the `catalytic wire-borrowing` primitive an approximate nonzero-error catalyst (Gen-3 S5)? **If covered → that Escape-B part is dead.** The crosswalk must name what still escapes, not cite Gen-1 only.
- **Calibration kill.** Any surviving candidate functional must be written down and satisfy C5=√5, G27 ≤7, C7 <θ, and the W32.3 window (Φ(C7bar)∈(2.109916264,√5]). Failure on any → dead. No candidate formula = no frontier.
- **Escape C.** If the claim is “intrinsic graph-limit spectral points”, specify the point family and evaluate; otherwise it cannot be tested.

#### KT-F2 — G2 global optimality (PLAN:79)
- **Kill witness.** Find `p∈Δ49` and `s∈[u1,.60]` with `p^T W_s^⊗2 p < m₂^cand(s)` by more than tolerance (then rational-certify). At .60, candidate `.093257070`; K2 dual bound `.093122280` (gap ≥1.35e−4; P4:14–18). A witness kills the recorded branch and **voids the C1 n=2 certificate** (C1N2:38), which was conditional on G2.
- **Positive test.** Produce an exact global certificate (rational SOS/Sturm/POS or a proof) for `p^T W_s^⊗2 p ≥ m₂^cand(s)` on the s-window. If K3/SOS also stops short, G2 stays open — record the dual obstruction exactly (this is how K2 was handled).
- **Cheap first correction.** Complete the two residual statements in G2BV:29 ([u1,0.555] endpoint-zero; transition bracket). Until written, say “branch validity: essentially closed, two statements pending”, not “exact”.
- **Scope guard.** G2 is a conditional side gate; it is useful only via the all-n C1 chain (KT-F6). Do not let it absorb the wave.

#### KT-F3 — Γ3 restricted symmetry (PLAN:80)
- **Kill the numbers first.** Recompute 181/2397/5061 (monomial orbit counts?) and 9.2M/2.08B/9.28B (pair-orbit counts) from the stated symmetry action; publish the script + group + level. If counts differ → the feasibility argument is void. Define Γ3.
- **Block test at s=.60.** Build the smallest non-full block (the |O|=1 / 181-orbit block if that is the intended object) and solve. For a valid lower-bound relaxation the value must be ≤ m₂^cand(.60)=.093257070; if equal (exact dual cert) → G2 may close. If strictly below → not sufficient. If above → unsound relaxation.
- **Name collision check.** Is Γ3 just the next SOS level (K3; P4:18 “next gate K3 (degree 10/12)”)? If so, call it K3 and use its cost model; if not, define the difference.

#### KT-F4 — Free probability / spin glass / cavity (PLAN:81)
- **Claim test.** Demand one exact equation or inequality about `α(C7^n)` or `m_n(s)` with quantifiers. The plan's own rule bans analogy-only cards (PLAN:16). If it cannot predict a number, it is not a frontier.
- **Small-n kill.** Check it reproduces α₁=3, α₂=10 (and α₃=33), C5=√5, and the n=2 m₂ branch; a miss kills. If it is the LC/`C1` inequality in other language, merge into F6.
- **Duplicate check.** 1RSB (annealed–quenched gap exponential), real-space RG, Lee–Yang are in the no-go map (REASSESS:32); SDPI was **never executed** (WALL H4:46–50). Name the assumption broken or retire.

#### KT-F5 — Number theory / non-SDP proof systems (PLAN:82)
- **Scope test.** Enumerate what the claim is and check against the closure list (REASSESS:33; WST:30). “Valuation / Galois / height / 7-adic” are largely closed; the only tooth named is integrality (D_int, D_pc).
- **Integrality test.** Compute `D_pc(7,3)` (bracket 33..36; WST:491, 493) or `D_int(7,3)` ({35,36}). If the best possible value is 36=θ³ → no rate change; if lower, check whether supermultiplicativity gives an asymptotic lower bound and whether a finite-n constant can force a sub-θ rate (REASSESS:33 says tooth ≤1). A finite trophy is not a frontier.
- **Non-SDP proof system test.** Require a named target inequality and at least one leaf lemma; otherwise the phrase is category, not claim.

#### KT-F6 — Add: all-n LC/C1 + SP (BEST:5–18)
- **Kill.** Any KKT minimiser (any n, any s∈[u1,.60]) with `C1<0`; any KKT point with `Φ_n < E_q[a]`; a proof that C1≥0 is equivalent to Θ≥0 (no gain); or a counterexample to P3's constant/implication.
- **First test.** Recompute C1/Φ_n on all recorded KKT points (they pass); the exact n=2 certificate (C1N2) is conditional on G2. Then: (i) complete G2 (KT-F2); (ii) attempt the n=3 exact C1 certificate by the same modular/Sturm method; (iii) the all-n inequality proof; SP all-n proof.
- **Kill the dependency if it breaks.** If G2 is killed by a lower point, the n=2 C1 certificate must be recomputed on the new minimiser — do not carry it forward.

#### KT-F7 — Add: Branch A construction above C23
- **Kill.** Any explicit candidate family whose rate ≤ C23 = 3.2588407547461085; a claimed finite-state transfer matrix with growth exactly θ (NonPerron scope — WALL:59–63); no actual code family.
- **First test.** Build the family at small d; independent zero-conflict verification; compute rate per letter; compare to C23 and to S41 Option-3 targets (d=6 ≥1,198; d=7 ≥3,904; d=8 ≥12,721; d=5 368 — S41:130). A rate above C23 moves the corridor (this is the definitional test).
- **Duplicate guard.** The proposal must state which prior construction family it extends (e.g. Dual-Bohr, multi-frame) and what assumption it breaks; the plan's “no analogy-only” applies.

#### KT-F8 — Add: θ-rank / Conj L∞ (WALL H1)
- **Test.** For t=3: attack the 15,444² block (or the χ=0 / 423-dim type-Lasserre reduction). If any `L_t<θ` is certified → Θ≤L_t<θ (win). If `L_t=θ` for all t is proved → close the convex/SOS ladder. Record current: L2≥3.27208497; τ=(2,3,≥3,≥3).
- **Kill.** A claimed L_t<θ certificate that is not valid; a proof that the route is equivalent to an already-sealed statement; a claimed τ(2)=3 beyond the numeric bracket (Las₃(C7²)∈[10,10.000025], WALL:27).

#### KT-F9 — Add: sub-partition-rank invariant (WST:50; S41:111)
- **Kill.** Any candidate reduces to a known slice/support/quantum functional or gives ≥3.5 on C7; evaluate C5=√5, G27≤7. Require a concrete tensor/functional and a first finite test (e.g. the `Q̃ < pr̃` box). If only words: not a frontier.

### 6.3 What should never count as a passed kill test

- “We searched and found nothing” without a query list/snapshot.
- A numerical solver residual quoted as a proof (see CLAUDE.md zero-shared-code rule; the SCS 1e-5 overshoot lesson).
- A calibration result when the test is N/A for the claim (quadruple for non-multiplicative claims).
- A “decision” by the author or co-author of the card (no self-verification).
- A score or confidence number without a pre-registered rubric and a blind check.

---

## 7. Priority improvements

### P0 — before the first Wave-1 seat (cheap, mostly textual; adopt all)

1. **Write `WHY_V2_IS_NOT_V1.md`** with the failure modes of Step 22, Step 23, Crash and Discovery Lab and the three changes that answer them (F-01). State the delta on mechanisms, frontier and process.
2. **Frontier evidence cards** for F1–F5: current status vs the later closures, definition, nearest prior, kill test, cost (P-1, P-2, P-3; F-03). Do not dispatch F1/F3 until this is done.
3. **Add F6 (all-n LC/C1+SP), F7 (Branch A construction), F8 (θ-rank/Conj L∞), F9 (sub-partition-rank)**; publish the coverage map of all four unsealed shapes (F-04; §5.5).
4. **Restore the mandatory fields**: `path_to_theta` (3 lines), `assumption_broken`, `if_true_then`, `nearest_prior` with a subsumption argument, `kill_test` object (F-05, F-06, F-16, F-21). Add v1's win chart / “not enough by itself” list (V1:240–245).
5. **Add ASSUMPTION_LEDGER, KILL_REGISTER, NOVELTY_REGISTER** to outputs; seed from WALL H1–H6, WST:22–52, REASSESS:25–40, KILLLOG (F-06, F-07).
6. **Fix staffing**: one canonical `WAVE1_ROSTER` with ≤8 distinct agents, named owners, write scopes; independence matrix; drop or name the Advisory Board; collapse overlapping map ownership (F-08, F-11).
7. **Replace the 3+2 link quota** with the nearest-prior dossier and CRO D-class sign-off; independent reviewer; query log (F-14, F-15, F-17).
8. **Add the calibration applicability matrix**; N/A is not a pass; replace “vacuity/MH-1” with the actual vacuity test (F-19).
9. **Define the metrics**: evidence grade (categorical), decision leverage (direct/conditional/none), optional author credence 0–1 with a resolution rule; delete the undefined `confidence score` from ranking; define `grader`; blind double-score a sample (F-20, F-23, F-26).
10. **Anti-anchoring**: at least one blind/fresh seat; label the slate provisional; allow new categories; write-first protocol (F-02; AGT-1/2).
11. **Concurrency / ledger**: single-writer compiler from seat shards; write scopes on tasks; only lead commits; state the phase-0 commit decision (F-13).
12. **External provenance + statuses**: URL/snapshot/quote/date; negative query log; add UNVERIFIED/WITHDRAWN; evidence path + hash (F-26, F-27).
13. **Cost model + queue** (F-29, F-31, F-32); **red team from Wave 1** with per-card adversarial readers (F-10).
14. **Rewrite G0–G3 as observable criteria** (F-18) and run KT-P1…KT-P11 before dispatch.

### P1 — during Wave 1

- Run the KT-P checks at the wave boundary and report PASS/FAIL; include a `MINORITY_REPORT`.
- Adopt zero-shared-code independent replication for numbers; record witness hash, seed, solver versions, tolerance; dual-solver where feasible.
- Enforce: every card has an adversarial sign-off before promotion; at least one contradiction/refutation edge per seat; every card's kill test pre-registered.
- Interleave red-team triage in Wave 1 (not only after Wave 2); kill cards early so effort goes to survivors.
- Track number of survivors, not number of cards; retire quota language.
- Keep `confidence` out of ranking; use pre-registered hit rate when it exists.

### P2 — Wave 2+ / continuous

- Score pre-registered predictions (Brier or hit rate) as calibration data for future scoring.
- Periodically re-audit novelty precision with a blind sample.
- Invite external/human or different-model audit for the top 1–2 cards if available.
- Keep the assumption ledger current: every refutation adds the failed assumption; every new mechanism names the assumption it breaks.
- Preserve the honest “no corridor movement” line in every synthesis (v1 §8).

---

## 8. Pre-dispatch checklist (yes/no; from the findings above)

- [ ] `WHY_V2_IS_NOT_V1.md` exists, and names the failure modes of the four prior campaigns.
- [ ] F1 reconciled with S41 `CS41-Cross-All-s`, G2FV `R-F379`, G3P `S5`; the exact surviving primitive is named.
- [ ] F3 orbit counts have a rerunnable derivation; Γ3 is defined; the first block + its size/memory is stated.
- [ ] F2 wording fixed: “K2 solved, gap 1.35e−4 at .60”; branch validity residual statements listed.
- [ ] F6 (C1/LC+SP), F7 (Branch A), F8 (θ-rank/L∞), F9 (sub-partition rank) added; coverage map filled.
- [ ] Every frontier has: exact statement, nearest prior, assumption broken, path to Θ, first kill test, cost.
- [ ] `WAVE1_ROSTER` has ≤8 distinct agents, named owners, write scopes, and an independence matrix.
- [ ] Ledger/schema includes path_to_theta, assumption_broken, nearest_prior, kill_test, evidence path+hash, verifier, statuses incl. UNVERIFIED.
- [ ] Calibration applicability matrix + vacuity test in place; N/A is not a pass.
- [ ] Scoring rubric pre-registered; blind double scoring + controls scheduled; confidence undefined → removed from rank.
- [ ] Blind/fresh seat + provisional slate + write-first protocol in the Wave-1 plan.
- [ ] Single-writer ledger/shard merge and commit policy written; no unowned writes.
- [ ] Cost model and compute queue populated for the first wave.
- [ ] `G0`–`G3` rewritten as observable criteria; the v1 win chart adopted.
- [ ] Phase-0 A–D deliverables spot-checked (sample claims, citations, crosswalk quotes) before any ledger import.

---

## Appendix A — Short exact anchors (for quick verification)

- “Do not start another broad relaxation sweep. The marginal value is small; the map is already dense.” — REASSESS:61.
- “No proof of either branch and no corridor movement.” — LAB:8; “No corridor move. No new theorem.” — LAB:73.
- “44 old, 5 restatement, 7 new-weak” (56 raw ideas) — LAB:22.
- “no scored top card claims a multiplicative Φ, so W32.3/C5/G27 gates are not triggered” — RT2:88.
- “T-03 did not test FI-4 as stated.” — RT2:9; FI-4 Q=5 vs own Q=4 — RT2:52; n=4 α=1/2 invalid — RT1/RT2:70/33; “uniform ∈ S(H) for every H” false — RT1:28; RT2:56.
- “the quoted 28-dimensional optimal face actually has dimension 8” — LAB:14.
- “K2 does NOT close the n=2 gate … gap 1.35e−4” — P4:6–18 (candidate .093257070, K2 dual .093122280).
- “K2 exhausted” — PLAN:79 / CROSS:33; “branch validity exact” — PLAN:79; “residual bookkeeping … [u1,0.555] … transition” — G2BV:29.
- “all ideas pass prior-art search and the calibration quartet” — PLAN:96; “confidence score” — PLAN:71; “3 backward historical links and 2 cross-seat links” — PLAN:88; “no new ideas yet” — PLAN:67; “four divisions each with 8–12 seats” — PLAN:59; “all 14 field seats plus section leads” — STAFF:20; “Core office (always active)” — STAFF:3–17.
- “Only these structural mechanism shapes have NOT been sealed …” — WST:48–52.
- “The plan states an initial frontier slate F1–F5” — PLAN:76–82.
- “the last two algebraic corners” and “COMPLETE CLOSURE OF OPENAI FAMILY 379” — G2FV:14; “all OpenAI R1 crossing sums” — S41:25, 111; “CS41-Cross-All-s” — S41:25.
- “C1 = 2Var_p(h)+E_q[a]−Var_q(r) ≥ 0 … + SP → Θ<θ” — BEST:5–18; P5:15.
- “conditional on G2” — C1N2:1, 38; “K2 has 1225×1225 Gram, 44,726 parameters” — P3K2:82–88; “τ(3) block 15,444², 33.7 GB dense” — P5:4; “tracial CLARABEL 11,380.9 s + SCS 3,849.6 s invalid” — WST:444–447.
- The harness reports `limit: 8` concurrent subagents (lead included) — this session, `list_agents` at 13:41 ET.

---

*This audit is deliberately one file: `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/REDTEAM_PLAN_AUDIT.md`. No plan text was rewritten, no other file edited, no commit made. The audit does not recommend stopping; every killed route is redirected to the kill register and re-entry is by a new assumption-breaking argument.*