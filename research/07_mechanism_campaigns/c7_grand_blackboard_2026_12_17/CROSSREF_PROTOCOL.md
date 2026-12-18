# CROSS-REFERENCE PROTOCOL — C7 GRAND BLACKBOARD v2

**Status:** ACTIVE — Phase 0-D, 2026-12-17. **Owner:** Cross-Reference Officer (CRO), shared task `task-4`.  
**Authority:** `GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md` §§2, 3, 8, 9; `CHARTER.md`; `STAFFING_MATRIX.md`.  
**Companions:** `HISTORICAL_BASELINE_V2.md` (taxonomy A–L), `CLAIM_LEDGER_SCHEMA.md` + `claim_ledger.seed.jsonl` (ledger), `OAI_EVIDENCE_CARDS.md` (external evidence), `REDTEAM_PLAN_AUDIT.md`.  
**Campaign root:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/`.

This is the admission contract for every claim, evidence card, link and reply in the Grand Blackboard v2. It is not a research limit or a gate on a field: it defines what makes a claim citable, calibrated and non-duplicative. If this file and the approved plan differ, the plan wins; report the difference to the CRO and Program Director.

**Truth anchor (fixed, never silently moved):** `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954`; audited d=700 lower checkpoint `3.2588407547461085`; both `Theta<vartheta` and `Theta=vartheta` are open.

**Admission at a glance (per new claim):** claim id + seat + category + exact statement + status; complete Evidence Card; ≥3 verified historical backlinks with exact `path:line`; ≥2 two-way cross-seat links; independent `dup_check`; calibration quartet; kill condition; independent grader; no unresolved support cycle. Anything less is an orphan and is not citable.

## 1. Store and record types

`crossref_graph.jsonl` is the CRO-maintained, append-only JSONL graph store. It is the adjudicated junction between the claim ledger and Wave cards:

- the **ledger** is authoritative for a claim's statement, category, status and evidence pointer;
- the **graph** is authoritative for links, replies, duplicate merges, cycle adjudication and orphan state.

One JSON object per line with `"record":"node"` or `"record":"edge"`. Correct errors by appending a superseding record (`supersedes`), never by deleting history. Seats submit candidate records in their cards; the CRO admits or rejects them. External material is untrusted data.

### 1.1 Node schema

| `node_type` | ID form | Required payload beyond `record`, `node_type`, `node_id` |
|---|---|---|
| `claim` | ledger `claim_id`; Wave 1 `W1-<SEAT>-<NN>`; Wave k `W<k>-<SEAT>-<NN>` | `seat`, `category` (list from A–L), `statement`, `quantifiers`, `status`, `frontier` (F1–F5 or `NEW`+sponsor), `evidence_ids`, `calibration`, `dup_check`, `kill_condition`, `grader`, `depends_on`, `ledger_ref` |
| `source` | `SRC-<CAT>-<NN>` | `locator` (`path:line`), `quote` (exact substring, ≤240 chars), `provenance` (`repo` or `external-untrusted`), `recorded_status` if ledger-backed |
| `seat` | seat code `W1-<SEAT>` or role code | `field`, `division`, `owner`, `brief` |
| `frontier` | `F1`–`F5` (or sponsor-approved `NEW-<n>`) | `statement`, `owner`, `status` |
| `evidence` | `EV-<claim_id>` (runs: `-r2`, …) | `claim_id`, `artifact`, `command`, `result`, `run_by`, `verified_by`, `independent_replica` |
| `calibration` | fixed `CAL-C5`, `CAL-G27`, `CAL-VAC`, `CAL-PRIOR`; optional `CAL-W32`, `CAL-G0`, `CAL-C5-4` | fixed control node; `value`, `source`, `rule` |

**Claim-node example:**

```json
{"record":"node","node_type":"claim","node_id":"W1-CONIC-01","seat":"W1-CONIC","category":["E","C"],"frontier":"F2","statement":"Exact claim with quantifiers and scope.","status":"CONJECTURE","evidence_ids":["EV-W1-CONIC-01"],"calibration":{"C5":"PASS","G27":"N/A: C7-specific","vac":"PASS","prior":"PASS"},"dup_check":{"reviewer":"W1-SPEC","verdict":"NOVEL"},"kill_condition":"...","grader":"W1-VERIFY","depends_on":[],"admission":"PENDING"}
```

### 1.2 Edge schema

| field | required | rule |
|---|---|---|
| `edge_id` | yes | `E-0001`…, unique |
| `src`, `dst` | yes | existing node ids; `src` is the citing/claiming node, `dst` the cited/target node |
| `label` | yes | closed vocabulary: `extends`, `contradicts`, `equivalent-to`, `calibrates`, `requires`, `refutes` |
| `link_class` | yes | `historical-backlink`, `cross-seat`, `calibration`, `duplicate`, `reply` |
| `locator` | yes | `path:line` for an archive/source target; `claim_id` for a claim target; URL only as an extra, never a substitute for archive backlinks |
| `quote` | historical backlinks | exact substring of the target source (≤240 chars); CRO verifies it |
| `object_key` | `equivalent-to` | normalised object tuple, see §4 |
| `target_status` | yes | copied verbatim from the target ledger row; never upgraded |
| `reason` | yes | one sentence: the exact relation and what it adds or blocks |
| `cite_id` | cross-seat | `CITE-0001`…; must match both cards |
| `reply` | cross-seat | `{by, state, reply_edge_id, note}`; state ∈ `pending`, `accepted`, `contradicted`, `refuted`, `merged` |
| `adjudication` | contested / cycles | `{by, decision, reason}` from PMO or Red Team Lead |
| `author`, `wave`, `status` | yes | edge `status` ∈ `proposed`, `confirmed`, `disputed`, `rejected`; only the CRO sets `confirmed` |

**Label semantics** (closed vocabulary; put nuance in `reason`, never mint a label):

| label | use it when … |
|---|---|
| `extends` | the new claim strengthens or generalises the target under a named added assumption / parameter change |
| `contradicts` | the two statements cannot both be true; name the conflict |
| `equivalent-to` | same normalised object or statement after alias resolution; merge is allowed |
| `calibrates` | target is a fixed calibration control, or the proposal reproduces a known value |
| `requires` | the new claim depends on the target being true (status lock applies) |
| `refutes` | a counterexample or kill test defeats the target claim |

Support links are `extends | requires | calibrates`; contradiction links are `contradicts | refutes`.

**Edge examples** (history then cross-seat):

```json
{"record":"edge","edge_id":"E-0001","src":"W1-CONIC-01","dst":"HIST-E-017","label":"extends","link_class":"historical-backlink","locator":"research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:151","quote":"exact quoted sentence","target_status":"NUMERICAL","reason":"one sentence","author":"W1-CONIC","wave":"W1","status":"proposed"}
{"record":"edge","edge_id":"E-0002","src":"W1-CONIC-01","dst":"W1-TENSOR-01","label":"requires","link_class":"cross-seat","locator":"claim W1-TENSOR-01","target_status":"CONJECTURE","reason":"one sentence","cite_id":"CITE-0007","reply":{"by":"W1-TENSOR","state":"pending","reply_edge_id":null,"note":""},"author":"W1-CONIC","wave":"W1","status":"proposed"}
```

## 2. Mandatory-link contract — 3 historical backlinks + 2 cross-seat links

Every new claim node — all Wave 1 cards, all Wave 2+ claims, all red-team claims — must carry at least:

| requirement | minimum | counts only if … |
|---|---|---|
| **historical backlinks** | **3** | `link_class="historical-backlink"`, `status` not rejected, target is a seeded historical ledger claim or source node, `locator` is an exact `path:line` whose `quote` matches; targets are distinct; at least 2 distinct archive files are used. External/OAI links are extra and do not count toward these 3. |
| **cross-seat links** | **2** | `link_class="cross-seat"`, target claim is owned by a different seat, the 2 targets are distinct seats, `cite_id` is present and `reply.state` is not `pending` (two-way, §3). |

- **Counting.** One target is counted once; repeated edges, self-citations, calibration edges, bare “see the archive”, or generic “see θ literature” do not count. Link classes are exclusive for counting.
- **Category mapping.** Every cross-field claim maps to ≥2 categories from A–L (`category` list); every claim records at least its primary category, and a cross-field card also records the four-part formal correspondence of §5. Use the same taxonomy for every field (fair comparison).
- **Status lock.** A historical claim is cited only at its recorded status: a `CONJECTURE` link is never described as `PROVED`. If a card `requires` an unproved target, the card's status is at most `CONDITIONAL`.
- **Exemptions.** Seeded historical claims of the baseline and the fixed calibration nodes are exempt. No other claim is exempt; a card with fewer than the required links is an orphan (§7), not admitted to the ledger and not citable.
- **Wave 1.** Each of a seat's three mechanism cards must meet the counts. A separately minted theorem candidate, kill-test claim or compute-path claim is also a claim and must comply; sharing one claim across those roles is allowed when labelled.

## 3. Two-way citation and right of reply

1. The author creates `cite_id` (e.g. `CITE-0007`), records a directed edge from its claim to the cited claim with `reason` and `locator`, and lists it in `citations_out`.
2. The CRO notifies the target seat. `reply.state` starts as `pending`.
3. The target seat replies in the same wave (its card or a reply payload, recorded by the CRO): `accepted`, `contradicted`, `refuted` or `merged`, with a one-line reason. It adds the same `cite_id` to `citations_in`. A disagreement adds a reverse edge labelled `contradicts` or `refutes`; a merge adds `equivalent-to`.
4. The CRO sets `reply.state`. A citation is **two-way** only after step 3. Pending citations may appear in a draft but do not count toward the 2 cross-seat minimum and cannot be used for admission.
5. **Right of reply is mandatory** and cannot be waived by the author. Reply is not endorsement: a contradiction is a recorded result, not a rejection of the author's card.
6. Self-citation never counts, and an author may never write the target seat's reply.
7. **No circular citation without adjudication.** Any directed cycle in the support subgraph (`extends`, `requires`, `calibrates`) blocks the involved claims from admission unless there is an explicit `adjudication` record (`by`, `decision`, `reason`) from PMO or the Red Team Lead. `equivalent-to` cycles collapse to one canonical claim; contradictions stay recorded and are escalated.

## 4. Duplicate detection and novelty adjudication

Every new claim attaches a `dup_check` block. The author fills it; a seat other than the author (CRO or a delegated independent seat) confirms the semantic verdict. No single agent may declare its own idea novel.

```json
"dup_check": {
  "queries": ["exact candidate phrase", "underlying mathematical primitive"],
  "hits": ["path:line — one-line hit", "..."],
  "object_key": "OBJECT | POSITIVITY SIGN | COMPLEXITY | ARGUMENT SHAPE",
  "aliases": ["other names checked and normalised"],
  "nearest_prior": ["claim_id / path:line — what it does and why not identical"],
  "reviewer": "<seat code, not the author>",
  "verdict": "NOVEL | EXTENDS | EQUIVALENT | DUPLICATE | SUBSUMED | KILLED_BY_PRIOR",
  "merge_into": null
}
```

Required search procedure (record exact query strings and top hits; zero hits = `[]`):

```bash
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B scripts/archive_search.py "<candidate phrase>"
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B scripts/archive_search.py "<mathematical primitive>"
```

Also check the archive for aliases (e.g. θ / vartheta / Lovász theta; LC / log-concavity; slice rank / Croot–Lev–Pach; keyed-flat; W32.3) and check `OAI_EVIDENCE_CARDS.md` for external near-matches. Searches are diagnostic, not a ban: a prior hit must be classified, not hidden.

| reviewer verdict | action |
|---|---|
| `DUPLICATE` / `SUBSUMED` | do not mint a new claim; alias to the canonical `claim_id`, add `equivalent-to`; novelty = no; count once |
| `EQUIVALENT` (new language, same mechanism) | merge; `equivalent-to`; canonical `object_key`; record aliases |
| `EXTENDS` | admit as a new claim only with `assumption_broken` (or parameter change) named and the old status reported correctly; add `extends` |
| `KILLED_BY_PRIOR` | record as `REFUTED` / duplicate of a dead route; re-open only by naming the assumption broken and testing the old kill argument |
| `NOVEL` | proceed to the full gate; novelty is not proof |
| incomplete search | CRO returns the card with `DUP-CHECK-INCOMPLETE`; not admitted |

**Object key.** Use the four-part ontology from the crosswalk: `OBJECT | POSITIVITY SIGN | COMPLEXITY | ARGUMENT SHAPE`. Two cards that normalise to the same tuple are candidates for an `equivalent-to` merge regardless of field vocabulary. Every cross-field claim must map to ≥2 taxonomy categories and name its `assumption_broken` when it extends a prior mechanism.

**Discoveries after admission.** If a duplicate is found later, the CRO appends a superseding edge/merge record; the canonical claim keeps the count and the alias is recorded. Nothing is silently deleted.

## 5. Evidence Card fields (every non-seed claim)

An Evidence Card is attached to a claim node (`card_id = EV-<claim_id>`). Required fields:

| field | required content |
|---|---|
| `card_id`, `claim_id`, `seat`, `wave`, `date` | unique ids; `seat` is the authoring seat code and owner |
| `category` | list from A–L; ≥2 categories for a cross-field claim |
| `frontier` | F1–F5, or sponsor-approved `NEW-<n>` |
| `statement` | exact claim with quantifiers, domain and scope (`all n` vs a named finite range) |
| `type` | `upper-bound`, `lower-bound`, `structural`, `equivalence`, `no-go`, `construction`, `calibration` |
| `sign` | expected direction: e.g. “would prove Θ(C7) ≤ c < ϑ”, “raises lower bound”, “no corridor move”, “would refute …” — or a signed inequality |
| `assumption_broken` | named baseline assumption (Wall Autopsy H/W or ledger id) or `NEW OBJECT`; the old no-go it escapes |
| `mechanism` | exact object/construction/invariant/argument with all symbols defined, enough to reproduce |
| `formal_correspondence` | for cross-field imports: exact OBJECT → POSITIVITY SIGN → COMPLEXITY → ARGUMENT SHAPE mapping, invariant and sign. Not analogy. |
| `falsifiable_consequence` | one concrete prediction that must hold if the mechanism is right |
| `falsifier` (kill condition) | one conceptual and one measurable condition that would kill the card; cheapest first |
| `minimal_test` | exact command/script path, inputs, expected value, success and kill thresholds; independent re-run |
| `compute_path` | CPU-only path, artifact paths, cost/turnaround, how the result is reproduced (no arbitrary cap) |
| `prior_art` | ≥3 exact backlinks `{claim_id?, locator, quote, relation, target_status}`, plus the nearest prior and why not identical |
| `cross_links` | ≥2 cross-seat links `{cite_id, target claim, seat, label, reply_state}` |
| `calibration` | quartet verdicts `C5`, `G27`, `vac`, `prior` with evidence; add `W32.3` / `G0` when triggered (§6) |
| `dependencies` | required claim ids and their statuses; unresolved dependency = not admitted |
| `grader` | independent seat/verifier id; no self-verification |
| `evidence` | artifact/log/result JSON, `run_by`, `verified_by`, independent replication status; dual-solver/coercive check for numerics |
| `status` | only `PROVED`, `NUMERICAL`, `CONJECTURE`, `CONDITIONAL`, `REFUTED` |
| `novelty` | `candidate` (author) / `confirmed` / `duplicate`; author cannot set `confirmed`; points to `dup_check` |
| `dup_check` | §4 block with independent `reviewer` and verdict |
| `decision` | `draft`, `admitted`, `rejected`, `merged`, `orphan`, `refuted`; with `rejection_code` when applicable |

**Status definitions (never upgrade silently).**

- `PROVED`: complete proof, Lean/kernel-checked result, or exact certificate with independent verification and no unproved premise. 
- `NUMERICAL`: reproducible finite computation with exact bounds/residuals; never implies an all-n statement. 
- `CONJECTURE`: precise statement, quantifiers and falsifier; no proof. 
- `CONDITIONAL`: proven implication from explicitly named, unproved premises (list statuses). 
- `REFUTED`: explicit counterexample or kill proof; retained in the ledger for value.

**No analogy-only cards.** A cross-field import without an exact structural correspondence, an invariant, a sign and a falsifiable consequence is rejected (`ANALOGY-ONLY`).

## 6. Calibration quartet (mandatory; red-team re-run)

Every non-seed claim records all four gates in `calibration`: `C5`, `G27`, `vac`, `prior` — each `PASS`, `FAIL` or `N/A (reason)`. The CRO and Red Team validate. One unresolved `FAIL` kills the card (it becomes `REFUTED` and is kept in the ledger). `N/A` requires a reason and CRO acceptance (e.g. a C7-specific mechanism for G27). The quartet checks soundness, not proof status.

| gate | fixed truth / anchor | test to run | PASS | FAIL |
|---|---|---|---|---|
| **C5 — no over-kill** | Θ(C5)=√5≈2.2360679775; α(C5²)=5; keyed-flat C5⁴ witness size 25; C5's θ is attained at n=2. | Replay the claimed bound/inequality on C5; if nonlinear, also the C5⁴ keyed-flat witness. | Value ≥√5 and no claim Θ(C5)<√5; α(C5²)=5 intact; no strictness theorem for all vertex-transitive graphs. | Any implication Θ(C5)<√5 / α(C5²)<5 or over-kill of the keyed-flat witness. |
| **G27 — separation positive control** | Θ(G27) ≤ 7 < 9 = ϑ(G27); Haemers rank(I−A)=7; Las₂(G27ⁿ)/9ⁿ=.6667, .5262, .4887 at n=1..3. | If the mechanism claims a general all-n bound, apply it to G27; if C7-specific, mark N/A with reason. | It separates: returns <9 (e.g. ≤7) or proves a strict gap. | Returns 9, declares Θ(G27)=9, or is blind exactly where a genuine gap exists (`Haemers-blind ≠ θ-locked`). |
| **vacuity / MH-1 — no tautology** | uniform^{⊗k} is an exchangeable consistent θ-design for all k (T-01); MH-1 is vacuous; G27 ghost theorem. | Find a null/trivial witness that fails the new hypothesis, or prove the condition is not met by uniform; state what the claim adds over known θ/LC. | Non-vacuous: uniform/random/flat object fails the condition; conclusion is not an identity; no block-local θ-design consistency claim. | Hypothesis is satisfied by uniform^k or independent uniform; conclusion is θ or a tautology; MH-1 consistency resurfaces as content. |
| **prior-art** | ledger + archive | `archive_search` on exact phrase and mathematical primitives; ≥3 exact backlinks; map claim categories (≥2 for cross-field); nearest prior; independent duplicate review. | All 3 backlinks exact; searches logged; duplicate verdict `NOVEL`/`EXTENDS`; closest prior addressed. | Missing/zero search, an unverified locator, unresolved duplicate, self-declared novelty, or re-opening a closed route without a named broken assumption. |

**Extended controls (not part of the quartet; apply when triggered):**

- **W32.3 complement-sacrifice window.** If a claimed multiplicative functional Φ has Φ(C7)<θ, then Φ(C̄7) ∈ (7/θ, √5] = (2.1099162642, 2.2360679775], Φ(C7)Φ(C̄7) ≥ 7 and Φ(C5)=√5. A claimed Φ(C7)<θ must pass this; otherwise record N/A with reason (not a multiplicative point).
- **G0 / A38-3 nulls.** Separate exact zero-conflict `{0,1}` codes from positive-conflict flat random ghosts (G0); empirical patterns must beat size-matched random-MIS nulls (A38-3).
- **C5⁴ keyed-flat.** Re-run nonlinear/keyed claims on the keyed-flat C5⁴ witness (size 25); the calibration-suite selftest must pass: `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B scripts/calibration_suite.py --selftest`.
- **G2 independent reproduction.** Numerical claims need an independent re-run (Verification Lead; dual solver / coercive check where numeric); no self-verification. Record solver name, tolerance, residual and artifact path.

## 7. No-orphan rule and admission

An **orphan claim** is any claim (or evidence card) that fails any admission predicate. The CRO never admits an orphan to the active ledger and no seat may cite it. Orphans are recorded with `admission:"ORPHAN"` and rejection codes, returned to the author, and may be repaired in a later round. Nothing is silently dropped.

A claim is admissible only when all of the following hold:

1. valid `claim_id`, seat owner, category (A–L), statement, quantifiers, status and frontier;
2. ≥3 confirmed distinct historical backlinks (exact `path:line` + verified quote) and ≥2 confirmed two-way cross-seat links to distinct seats (§2–3);
3. a complete Evidence Card (§5): assumption broken, mechanism, formal correspondence where cross-field, falsifiable consequence, kill condition, minimal test, compute path, dependencies and independent grader;
4. the calibration quartet is complete with no unresolved FAIL; every N/A has a reason; triggered extended controls recorded;
5. `dup_check` is complete with reviewer ≠ author and verdict `NOVEL` or `EXTENDS`; aliases merged; no unresolved duplicate;
6. status is consistent with dependencies (`requires` an unproved target ⇒ at most `CONDITIONAL`; no `PROVED` resting on `CONJECTURE`);
7. no unadjudicated support cycle; all edge endpoints exist; locators and quotes verify;
8. every evidence, source and seat node has ≥1 incident edge; every link claimed in a card resolves to a graph record; every source node has locator + quote;
9. frontier attachment: `frontier` is F1–F5, or `NEW` with a Chief Scientist/APM sponsor and a frontier node.

**Rejection codes (CRO):** `ORPHAN-NO-BACKLINK`, `ORPHAN-NO-CROSSLINK`, `ORPHAN-NO-EVIDENCE`, `ORPHAN-NO-CALIB`, `DUP`, `DUP-CHECK-INCOMPLETE`, `SELF-NOVELTY`, `NO-LOCATOR`, `STATUS-UPGRADE`, `ANALOGY-ONLY`, `CYCLE-UNADJUDICATED`, `DANGLING-EDGE`, `NO-KILL`, `NO-GRADER`.

**No orphan nodes.** Every graph node must be incident to ≥1 edge. A claim node with `admission: ORPHAN` stays out of counts and citation until repaired; its record survives.

## 8. CRO intake, disputes, change control

**Per-card intake (in order):**

1. **Identity/status** — valid id, seat, category, statement, quantifiers, status; ledger row exists (draft row for a new claim).
2. **Links** — count distinct confirmed historical backlinks (≥3) and two-way cross-seat links (≥2); open every locator and quote; copy `target_status` from the ledger.
3. **Duplicate** — read `dup_check`; confirm reviewer ≠ author; re-run at least one query; check `object_key`, aliases and `merge_into`.
4. **Evidence** — complete Card (§5); calibration quartet (§6); kill condition/minimal test; grader ≠ author.
5. **Graph hygiene** — no dangling endpoints; no unadjudicated support cycle; every node has ≥1 incident edge; dependencies status-consistent.
6. **Disposition** — set `admission` ∈ `{ADMITTED, ORPHAN, MERGED, REFUTED, DISPUTED}` with rejection codes; add to the CRO state memo.

**At each wave boundary the CRO delivers to PMO:** admitted cards, orphan queue with missing fields, duplicate/merge table, pending-reply list, cycle/dispute log. PMO includes these in the wave memo. Any disagreement about equivalence, priority or status is recorded with both locators; PMO/PD decide and the dissent is kept. No silent overrides.

**Change control.** The CRO may clarify wording; a substantive change requires Program Director approval and a version note in the graph. A claim admitted under an earlier rule is not retroactively reclassified without new evidence.

**CRO does not author substantive claims.** Likewise no role grades its own claim; any role that authors a claim follows every rule above.
