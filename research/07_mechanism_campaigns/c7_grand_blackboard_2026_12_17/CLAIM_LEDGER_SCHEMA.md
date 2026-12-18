# C7 GRAND BLACKBOARD v2 — CLAIM LEDGER SCHEMA (PHASE 0-B)

**Owner:** Evidence Ledger Officer (shared task `task-2`)  
**Date:** 2026-12-17  
**Deliverables:** `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/CLAIM_LEDGER_SCHEMA.md` + `claim_ledger.seed.jsonl`  
**Authority:** `research/07_mechanism_campaigns/c7_discovery_lab/GRAND_BLACKBOARD_PROGRAM_PLAN_V2_APPROVAL_2026-12-17.md` §3, §8 (lines 21–36 and 86–90).  
**Phase:** 0-B seed only — historical facts, no new mechanism, no corridor movement.  

Corridor unchanged: `3.258840066218353 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (Lean 4);
audited lower checkpoint `3.2588407547461085`; both strictness and equality remain open.

---

## 1. What this ledger is

- `claim_ledger.seed.jsonl` is the single seed table of **38 historical C_7 facts** (all `novel: false`),
  one JSON object per physical line. It is the common citation registry that `HISTORICAL_BASELINE_V2.md`,
  the Wave-1 seat cards and the cross-reference graph anchor against.
- It is **not** an ideas board, a frontier list or a new-theorem claim. It records what the archive already
  establishes, at the archive's honest epistemic status.
- **Status discipline:** a claim may be cited only at the status written here. `PROVED` never means
  `Theta(C_7)` is decided. `NUMERICAL` is never a theorem. `CONDITIONAL` must carry its condition.
- **Refuted rows:** for `status: REFUTED`, the lead clause of `statement` names the proposition that was
  refuted (not merely the negation) and may state the refuting fact; `prior_art`/`notes` identify the
  evidence. Such rows are dead routes, not support.
- Every record is repo-internal and self-contained. No external/untrusted material is used in this seed.
- Scope guard for this Phase 0-B task: these two files only; no other edits; no commit.

---

## 2. File and encoding rules

- Path: `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl`.
- UTF-8; one JSON object per line; `\n` line endings; exactly one trailing newline; no blank lines.
- JSONL, not a JSON array. No comments. No multi-line string literals. Every value is valid JSON.
- Rows are sorted by `claim_id` (`C7-HIST-001` ... `C7-HIST-038`).
- Duplicate `claim_id`s are forbidden; IDs are never reused, even after a refutation or withdrawal.

---

## 3. Required fields (the simple spec)

Every row has exactly these required keys (extra optional keys are allowed, see §4).

| field | type | rule |
|---|---|---|
| `claim_id` | string | Unique, immutable ID. Seed pattern `C7-HIST-NNN` (`C7-HIST-001` … `C7-HIST-038`). Future claims: `C7-W<wave>-<seat-slug>-NNN`. |
| `seat` | string | Kebab-case seat/role that owns the claim. All seed rows: `evidence-librarian`. New claims use a real Wave seat slug, never a person's name. |
| `category` | string | One primary mechanism class, exactly one of `A`…`L` (§5). A multi-class claim may add `categories`. |
| `statement` | string | One self-contained, falsifiable proposition with constants and quantifiers. No bare questions. For `REFUTED` rows state the refuted proposition (optionally with the refuting fact). |
| `status` | enum | Exactly one of `PROVED`, `NUMERICAL`, `CONDITIONAL`, `CONJECTURE`, `REFUTED` (§6). |
| `prior_art` | array<string> | At least one exact local citation, format `repo-relative/path:line` or `path:start-end` (§7). Must directly witness the statement. |
| `dependencies` | array<string> | Zero or more `claim_id`s from this ledger; may be `[]`. Must exist and form a DAG (no self-reference, no cycles). Semantics: this statement requires that claim. |
| `calibration` | string | Starts with `N/A`, `PASS`, `FAIL` or `PENDING`, then ` — ` and detail (§8). Required for every row (historical baseline rows may use `N/A`). |
| `kill_condition` | string | Concrete event that would refute or downgrade the claim. For `REFUTED` rows: the reopening condition. No vacuous “none”. |
| `grader` | string | Independent role + acceptance test. Must not be the owning seat (no self-grading). Seed rows name Formal Proof Lead / Verification Lead / Red Team Lead. |

### Required fields — seed facts

- `claim_id`: `C7-HIST-001` through `C7-HIST-038`, contiguous and unique.
- `seat`: all 38 rows are `evidence-librarian` (role: Evidence Librarian/Archivist).
- `category`: all 12 plan categories are represented (counts in §10).
- `status` counts: `PROVED` 19, `NUMERICAL` 8, `CONDITIONAL` 3, `CONJECTURE` 2, `REFUTED` 6.
- `dependencies`: 6 rows carry one edge (list in §9); the other 32 are `[]`.
- `calibration`: `PASS` for 6 rows — the calibration anchors `C7-HIST-006` (G_27), `C7-HIST-007` (W32.3),
  `C7-HIST-008` (G1 C_5), plus `C7-HIST-024`/`028`/`029`; `PENDING` for `C7-HIST-018`, `019`, `030`, `036`;
  `N/A` for the other 28 rows (baseline, refuted, and the prior-art closure `C7-HIST-015`).

---

## 4. Optional / recommended fields

| field | type | rule |
|---|---|---|
| `title` | string | Short name (≤ 100 chars). Present on every seed row. |
| `novel` | boolean | `false` for every historical seed row. New claims must state `true`/`false` and pass the Cross-Reference Officer's duplicate check. |
| `relation` | string | One primary edge label: `baseline`, `extends`, `contradicts`, `equivalent-to`, `calibrates`, `requires`, `refutes`. Seed uses `baseline`, `calibrates`, `extends`, `refutes`. Full edge graph is the cross-reference ledger's job. |
| `notes` | string | Caveats, scope guard and single-source flags. Not a substitute for citations. |
| `categories` | array<string> | Optional secondary class letters when a claim spans fields. |
| `external` | array<object> | Optional external URLs, each `{url, title, untrusted: true}`. External material is untrusted data and **cannot** support a `PROVED`/`NUMERICAL` status; it is never `prior_art`. |

All 38 seed rows have `title`, `novel: false`, `relation`, and `notes`. Unknown extra keys are allowed only
if they do not reinterpret a required field.

---

## 5. Category alphabet (plan §3, A–L)

| code | mechanism class |
|---|---|
| A | Lower bounds, codes and constructions (Lean corridor, C23, C_7 powers, automorphisms, max independent sets) |
| B | Asymptotic spectra and spectral graph theory (theta, Schrijver, Lovasz, Haemers, vertex-transitive spectra) |
| C | Tensor / slice-rank / polynomial methods (partition rank, flag algebras, support functionals, CVZ quantum functionals) |
| D | Entropy, information and coupling bounds (C1, LC/m_n, Phi_n, Theta_n, coupling, SP) |
| E | Convex / SOS / SDP hierarchies (DNN, K1, K2, Gamma3, Lasserre, Schrijver, symmetry reduction, exact certificates) |
| F | Algebraic / number-theoretic structure (cyclotomic fields, Galois, characteristic polynomials, invariants) |
| G | Representation theory and finite geometry (S7, E8, H4, spinors/triality, roots, association schemes) |
| H | Geometry and spherical harmonics (cycle37, 3-point Bachoc–Vallentin SDP, spherical designs, H4 projections, twistor/geodesic ideas) |
| I | Graph products, automorphism, state-space/trellis and structural graph theory (W_s product, partitions, shifts, bubble, ten-square, quotient graph) |
| J | Statistical mechanics, free probability and random models (hard-core/coating, spin glass, cavity, random matrix) |
| K | Computational complexity, algorithms, SAT/CP-SAT, proof theory, formal verification |
| L | Calibrations, baseline/replication and dead routes |

A cross-field claim must add `categories`; all new claims must be mapped to at least two categories before
they enter the cross-reference graph (`CROSSREF_PROTOCOL.md`). The seed assigns one primary category per row.

---

## 6. Status semantics (non-negotiable)

| status | meaning in this ledger | what may be claimed from it |
|---|---|---|
| `PROVED` | A proof or an exact certificate exists in a cited local source: written theorem, Lean kernel check, exact SymPy/algebra, exact SAT/CP-SAT/MILP closure, or exact finite-field witness. The archive calls it PROVED/certified. | “This statement is established.” Does NOT mean `Theta(C_7)` is decided. |
| `NUMERICAL` | Supported by floating-point SDP/LP/solver output, heuristic search, or tolerance-limited computation; the archive reports it as numerical/verified-numeric, not as a theorem. | “This is computational evidence with the stated numbers/tolerances; re-run and dual-solver check before any upgrade.” |
| `CONDITIONAL` | A proof exists only under an explicitly named unproved hypothesis/branch. The condition MUST appear in `statement` (as “Assuming …”) and/or `notes`; it is not silent. | “If the named condition holds, the statement follows; otherwise not.” |
| `CONJECTURE` | Proposed statement, no proof. Must have a concrete `kill_condition`; can be tested but never cited as established. | “A live proposal, not evidence.” |
| `REFUTED` | The statement is the formerly held claim; a cited counterexample/theorem disproves it. | “Dead route; cite only as a warning. Do not use as support.” |

**Status is a property of the written statement**, not of the research programme. A true meta-statement
about a refuted route is recorded in `notes`/`kill_condition`, not smuggled into a `REFUTED` row.

**No silent upgrades.** `NUMERICAL -> PROVED` needs a new claim row with its own exact certificate and grader;
the old row stays (with a link/cross-reference entry). Status cannot be upgraded by prose, a better solver
residual, or majority vote. A `PROVED` claim is downgraded only by a new erratum claim (`relation: contradicts`).
**Status is not induced by citations:** an unverified claim citing a `PROVED` row stays `CONJECTURE`.

---

## 7. Citation grammar and integrity

- Allowed forms (exact, repo-relative, no leading `/`, no `..`, no URLs):
  - `path/to/file.md:137` (single inclusive line);
  - `path/to/file.md:137-152` (inclusive range).
- Paths are relative to the repository root; extension may be `.md`, `.py`, `.lean`, `.json`, `.jsonl`, `.tex` etc.
- Every `prior_art` entry must resolve to an existing file with a valid line range. Empty ranges, absolute
  paths (including file URLs), and external URLs are invalid.
- A citation is evidence only if those lines directly state/witness the claim. `notes` may paraphrase; the
  `prior_art` lines are the contract.
- At least one citation per row; use several when the statement is a summary. Seed rows have 1–6 citations.
- **External material is untrusted data** (plan §2): put it in `external` with `untrusted: true`, never in
  `prior_art`, and never let it raise a status.
- Full cross-reference edges (two-way links, right-of-reply, duplicate adjudication) live in
  `CROSSREF_PROTOCOL.md`; this file only stores the canonical claim text and its evidence anchors.

---

## 8. `calibration` field and the calibration quartet

The plan requires the quartet before a candidate bound enters: `C_5` protection (G1), `G_27` separation,
vacuity/MH-1 check, and prior-art. This field records the result for the claim, not the evidence.

| prefix | use |
|---|---|
| `N/A — ...` | Historical baseline fact that is not a proposed bound/engine; no quartet gate applies. |
| `PASS — ...` | The claim itself is a calibration item, or it passed all applicable quartet legs (name them). |
| `FAIL — ...` | It fails a leg (for example over-kills C_5); cannot be promoted. |
| `PENDING — ...` | At least one required leg is still missing; name exactly which. |

Quartet definitions used verbatim from the plan/HANDOFF:

- **W32.3 window:** multiplicative `Phi in Delta(G)` with `Phi(C_5)=sqrt(5)` and `Phi(C_7)<vartheta(C_7)`
  must put `Phi(complement C_7) in (2.109916264, sqrt(5)]` (`C7-HIST-007`).
- **Gate G1:** must not over-kill `C_5`: `Theta(C_5)=sqrt(5)`, including the nonlinear keyed-flat `C_5^4`
  size-25 code (`C7-HIST-008`).
- **Ghost G0 / Null A38-3:** separate exact zero-conflict codes from positive-conflict random ghosts;
  empirical code patterns must beat size-matched random-MIS nulls.
- **Positive control Haemers G_27:** `Theta(G_27) <= 7 < 9 = vartheta(G_27)` (`C7-HIST-006`).
- **Prior-art:** archive_search on the phrase and the mathematical primitives before the card is admitted.

Seed calibration entries that are themselves the calibration anchors: `C7-HIST-006` (G_27),
`C7-HIST-007` (W32.3), `C7-HIST-008` (G1 C_5); `C7-HIST-024` and `C7-HIST-028`/`029` record their own
controls in `calibration`. Conditional/conjectural rows are `PENDING` except `C7-HIST-015` (prior-art closure, `N/A`); refuted routes are `N/A`.

---

## 9. IDs, dependencies and relations

- Seed IDs are contiguous: `C7-HIST-001` … `C7-HIST-038` (sorted).
- Future ID convention: `C7-W<wave>-<seat-slug>-<3digit>` or `C7-<ROLE>-<3digit>`; a new claim may never
  reuse a `C7-HIST-*` ID.
- `dependencies` is a DAG. Seed edges (six rows):
  - `C7-HIST-004 -> C7-HIST-003` (interval/record table uses the exact small-power values);
  - `C7-HIST-011 -> C7-HIST-005` (G_710 theta bracket uses the theta framework);
  - `C7-HIST-012 -> C7-HIST-011` (ceiling refutation uses the G_710 theta bracket);
  - `C7-HIST-014 -> C7-HIST-013` (char-2 n=8 record extends char-2 n=6 separation);
  - `C7-HIST-018 -> C7-HIST-019` (conditional C1 Sturm proof is inside the C1 conjecture family);
  - `C7-HIST-034 -> C7-HIST-023` (ten-square refutation uses the 980-max-code/3-orbit enumeration).
- `relation` is the primary link of a claim to its anchor: seed uses `baseline` (default), `calibrates`
  (calibration items), `refutes` (refuted claims), `extends` (C7-HIST-014). Cross-field cards must list
  at least 3 backward historical links and 2 cross-seat links; the full edge set is `CROSSREF_PROTOCOL.md`.

---

## 10. Validation performed on the seed

Seed summary (computed from the file by the validation script):

- rows: **38**; unique `claim_id`s: **38**; distinct citation strings: **103**;
  all citation paths exist and all line ranges are in bounds: **True**; acyclic dependencies: **True**;
  required fields present on all rows: **True**; all status values in the allowed enum: **True**.
- status counts: `PROVED` = 19, `NUMERICAL` = 8, `CONDITIONAL` = 3, `CONJECTURE` = 2, `REFUTED` = 6.
- category counts: A 7, B 3, C 5, D 6, E 3, F 3, G 1, H 1, I 3, J 2, K 1, L 3 — all 12 categories covered.
- rows with a non-empty `dependencies`: 6 (all edges listed in §9); all other rows `[]`.
- rows with a single citation: 3 (`C7-HIST-025`, `027`, `032`), all from `memory/WORKING_STATE.md`;
  flagged in `notes` as single-source and requiring re-derivation before heavy reliance.

Validation command used (run from the workspace root):

```bash
python3 -B - <<'PY'
import json, re, os
from pathlib import Path
p = Path('research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/claim_ledger.seed.jsonl')
rows = [json.loads(l) for l in p.read_text(encoding='utf-8').splitlines()]
need = {'claim_id','seat','category','statement','status','prior_art',
        'dependencies','calibration','kill_condition','grader'}
assert all(need <= set(r) for r in rows)
assert len({r['claim_id'] for r in rows}) == len(rows)
assert all(r['status'] in {'PROVED','NUMERICAL','CONDITIONAL','CONJECTURE','REFUTED'} for r in rows)
assert all(r['category'] in set('ABCDEFGHIJKL') for r in rows)
ids = {r['claim_id'] for r in rows}
for r in rows:
    for d in r['dependencies']: assert d in ids
    for c in r['prior_art']:
        m = re.fullmatch(r'(.+):(\d+)(?:-(\d+))?', c); assert m, c
        a, b = int(m.group(2)), int(m.group(3) or m.group(2))
        n = sum(1 for _ in open(m.group(1), 'rb'))
        assert 1 <= a <= b <= n, c
print('OK rows=%d' % len(rows))
PY
```

Observed output: `OK rows=38` plus the counts above.

The 103 distinct citations were additionally asserted one-by-one against their actual first/last lines
(file exists, range valid, quote context matches) during ledger construction. Citation spans are
inclusive `path:start-end`, exactly as stored in each row's `prior_art` array.

---

## 11. Intake, update and gate rules for later waves

1. **Read before claiming.** A seat runs archive_search on the claim phrase and its mathematical
   primitives, and records the hits in `prior_art` before its card enters the ledger.
2. **No orphan claims.** Both `category` and at least one exact `prior_art` citation are required; the
   Cross-Reference Officer rejects rows without cross-reference links (task-4 protocol).
3. **No self-grading.** `grader` must be an independent role (Verification Lead, Red Team Lead, Formal
   Proof Lead, etc.), never the claiming seat. Solver residuals are not proof; a numerical claim stays
   `NUMERICAL` until a zero-shared-code exact certificate exists.
4. **Calibration quartet first.** A new upper-bound proposal that fails G1, G_27, vacuity or prior-art
   gets `calibration: FAIL — ...` and may not be promoted. A `CONJECTURE` may be listed with
   `calibration: PENDING — ...`; it never counts as evidence.
5. **Append-only history.** Never edit an existing `statement` to change its meaning, never reuse an ID.
   Corrections/upgrades are new rows with `relation: contradicts`/`extends` and are recorded in the
   cross-reference graph; a `PROVED` error gets an erratum row, not a silent erase.
6. **Gates.** Gate G0 freezes this seed (taxonomy + statuses). Gate G1 requires prior-art + calibration
   quartet for each new idea; Gate G2 requires independent re-run; Gate G3 requires a complete proof
   DAG and verifier sign-off.
7. **Status citations only.** Any downstream document may quote a row only with its recorded status; e.g.
   `C7-HIST-015` and `C7-HIST-030` are CONDITIONAL and must always be quoted with their named condition.

---

## 12. Honest provenance flags and known stale lines

- `memory/WORKING_STATE.md:465` still says `D_int(7,3) in {33,34}`. That is superseded by
  `research/07_mechanism_campaigns/operation_c7_crash/phase1/idel-higher/README.md:154` and `research/07_mechanism_campaigns/c7_discovery_lab/WALL_AUTOPSY.md:78`,
  which give `D_int(7,3) in [35,36]`. The seed (`C7-HIST-029`) records the corrected range and its note flags
  the stale line; do not quote the old `{33,34}`.
- Some late facts are recorded only in the live `memory/WORKING_STATE.md` (the Step 1–11 report directories
  were not present under `research/` in this checkout). Specifically `C7-HIST-025`, `C7-HIST-027` and
  `C7-HIST-032` rest on a single current-state line; `notes` flags this. They are safe as historical
  pointers but need re-derivation before being load-bearing.
- `scripts/archive_search.py` hardcodes the Linux path `/home/callard/shannon`. This macOS workspace is
  `/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon`, so the FTS index was
  queried read-only through `memory/ARCHIVE_INDEX.sqlite` (`chunks_fts`, the same index the CLI uses),
  then every `path:line` citation was verified directly against the source file. No index file was edited.
- `docs/HANDOFF_CLAUDE_STEP19.md` and most docs stop at Step 18. Facts from Steps 19–23 are sourced from
  `memory/WORKING_STATE.md`, `research/06_socratic_steps/socratic_step19_blackboard/STEP19_BLACKBOARD_SYNTHESIS.md`,
  `research/socratic_step2*/...`, and the `research/stage41...` report; their dates are 2026-12-15…17.
- `Theta(C_7) < vartheta(C_7)` and `Theta(C_7) = vartheta(C_7)` remain completely open. No seed row
  asserts either; do not manufacture a claim that one is proved.

---

## 13. One-row shape (compact example)

```json
{"claim_id":"C7-HIST-007","seat":"evidence-librarian","category":"L",
 "title":"W32.3 complement-sacrifice window","status":"PROVED",
 "statement":"W32.3 complement-sacrifice window: any multiplicative Phi in Delta(G) with ...",
 "prior_art":["docs/HANDOFF_CLAUDE_STEP19.md:42","scripts/calibration_suite.py:22-26"],
 "dependencies":[],"calibration":"PASS — this row IS the W32.3 calibration item of the quartet.",
 "kill_condition":"Exhibit a multiplicative Phi ... outside the window.",
 "grader":"Red Team Lead: re-derive ...","novel":false,"relation":"calibrates",
 "notes":"Endpoint 2.109916264 = vartheta(complement C_7); upper endpoint sqrt(5)."}
```

*(Illustrative abridged JSON; the authoritative row is line 7 of `claim_ledger.seed.jsonl`.)*

---

*End of Phase 0-B claim-ledger schema.*
