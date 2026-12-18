# Pan-Mathematics Synthesis Swarm for Θ(C₇) — session 1

| Field | Value |
| :--- | :--- |
| Status | **closed** — audit-only negative screen; superseded by [invention-first blackboard](../2026-12-18_invention-first-blackboard/README.md) |
| Started | 2026-12-18 |
| Question | Can a field-gatherer → field-expert → cross-pollination → adversarial → integration network produce new mathematical objects or a new all-n inequality that reopens Θ(C₇)? |
| Builds on | The whole repository: `REPO_ATLAS.md` (80 campaigns, 8 phases), `docs/REASSESSMENT_2026-12-17.md`, `docs/OPEN_PROBLEMS.md`, `memory/WORKING_STATE.md`, `PLAN.md`, and the campaign `2026-12-18_weighted-c5-type-adaptive` (W-01: one relaxation killed, weighted-pentagon field still open). |
| Assumption it breaks | That Θ(C₇) can only be attacked by further local relaxations inside the conic/SDP/entropy/rank loop. This session imports formal objects from 24 fields of mathematics and forces cross-field fusions, adversarial kills, and an integration readout. |

## 0. One-screen answer to "did it completely fail?"

No. W-01 killed the **type-refined fractional-Haemers relaxation** because it fails the
required exact uniform-C₅ calibration (`H_f(C5)=5/2≠sqrt5`, `H_f(C5²)≥21/4≠5`). The
weighted-pentagon route itself (`C(C5,p*)<lambda(C5,p*)` → Θ(C7)<ϑ via Step-19 Thm D2)
remains open, and W-01 recorded a clean negative screen at n=2. What failed is the
repetition of local relaxations; the project now needs a new **object** or **all-n
inequality**, and a systematic way to generate candidates from all of mathematics.
This campaign is that reset.

## 1. The session architecture (the "neural network")

```
L−1 repository memory   REPO_ATLAS.md + 92,406-chunk local FTS archive (read-only search)
   ↓
L0  research gatherers  24 FieldPassports — archaeology, repository-first
   ↓
L1  field experts       24 × 2 MechanismCards + inverse questions + interfaces
   ↓
L2  synapse agents      12 cross-pollination pairs → FusionCards
   ↓
L3  adversarial teams   36 red-team agents (field + fusion) → KILL/WEAKEN/SURVIVE/COMPUTE
   ↓
L4  integration         3 seats → portfolio, missing lemma, revision queue, synthesis
   ↓ feedback
L5  revision queue      red-team verdicts returned to field experts (next round)
```

- **Nodes** are mathematics fields / role seats; **edges** carry the structured
  messages; **weights** are evidential scores; **activations** are cards that survive the
  gates.  The full protocol, gates and scoring are in [`CHARTER.md`](CHARTER.md).
- The 24 fields (with gatherer/expert seeds) are in [`FIELD_MAP.md`](FIELD_MAP.md).
- Message formats are in [`MESSAGE_SCHEMA.md`](MESSAGE_SCHEMA.md); prompt templates are
  in [`BRIEFS.md`](BRIEFS.md).
- The step-back diagnosis is in [`00_REEXAMINATION.md`](00_REEXAMINATION.md).
- The repository map and archive search seeds are in [`REPO_ATLAS.md`](REPO_ATLAS.md).
  Local search wrapper: [`tools/archive_local.py`](tools/archive_local.py).

## 2. What ran (2026-12-18)

First wave, all 24 fields, as a 99-agent `workflow` fan-out (completed):

| layer | count | output |
|---|---:|---|
| L0 research gatherers | 24 | `wave1/passports/F01.json` … `F24.json` |
| L1 field experts | 24 | `wave1/cards/F01.json` … `F24.json` (48 cards) |
| L2 cross-pollination | 12 | `wave1/fusions/X01.json` … `X12.json` |
| L3a field red team | 24 | `wave1/redteam/F01.json` … `F24.json` |
| L3b fusion red team | 12 | `wave1/redteam/X01.json` … `X12.json` |
| L4 integration | 3 | `wave1/integration/INT-1-portfolio.json`, `INT-2-critique.json`, `SYNTHESIS.md` |

The workflow is `panmath-wave1` (job `workflow-8fa2cfbfdef3426c`).  `wave1/manifest.json`
fixes the field ids and 12 cross-field pairs.

## 3. Wave-1 results

**Completed: 99 agents; 24/24 field passports, 24/24 field-expert files (48 cards),
12/12 fusion files (20 cards), 24+12 red-team files, 3 integration files.**  The audit
is in `wave1/ledger.json` / `wave1/LEDGER.md`; the synthesis memo is
`wave1/integration/SYNTHESIS.md`; the run record and caveats are in
`wave1/README.md`.

### 3.1 The readout in one screen

- **No new all-n mechanism, no new spectral point, no corridor movement.**  The truth
  anchor is unchanged (`3.258840066218353 <= 3.2588407547461085 < Theta(C7) <=
  vartheta(C7) = 3.3176672073940954`; both branches open).
- **68 adjudicated targets: 30 KILLED, 37 WEAKENED, 1 SURVIVES.**  Field layer:
  20 KILLED / 27 WEAKENED / 1 SURVIVES; fusion layer: 10 KILLED / 10 WEAKENED.
  A SURVIVES verdict is not a proof; the single one is a local obstruction (F17-C1).
- **Common missing lemma: none yet.**  The six-entry portfolio does not share a
  defined lemma; "a tensor-compatible all-n strict-gap certificate" would only restate
  the open problem.
- **The strongest new formal object is X12** (F24↔F02), the repaired
  three-point-completed four-point flag cone.  Its n=2 type-constant repaired cone is
  **numerically theta-tight** (CLARABEL+SCS, float), so its first falsifier has fired
  numerically; the next step is exact re-certification, then n=3.  This is a test
  object, not a route.
- **Wave-2 correction (2026-12-18): the wave-1 "strongest finite decider" F04-C1 is
  withdrawn.**  The inertia bound is only **supermultiplicative**; a finite `nu_2` is a
  lower bound on the asymptotic rate `kappa`, not an upper bound.  The claimed
  implication `nu_2=11 => Theta<theta` is invalid.  The restored bracket is
  `10 <= nu_2(C7^2) <= 12` (exact witness 12; lower bound alpha=10), and no finite
  decider remains.  See
  [`wave2/CORRECTION_F04.md`](wave2/CORRECTION_F04.md) and
  [`wave2/README.md`](wave2/README.md).
- **Other portfolio entries are recorded theory or finite diagnostics, not routes:**
  F17-C1 (exact n=1 Fisher–Rao/Hellinger Hessian obstruction; only SURVIVES),
  F06-C2 (recorded FI-4 plus one untested n=4 cover probe), F03-C2/F05-C1 (recorded
  level-3 Lasserre diagnostic), F16-C1 (recorded Chvátal–Gomory question).  Promote
  no WEAKENED residue to a route.

### 3.2 A sampling of the hard kills (all of them in `wave1/integration/SYNTHESIS.md` §5 and `wave1/ledger.json`)

| target | hard witness (agent-reported) | what it kills |
| :--- | :--- | :--- |
| X02 | 27-word independent set in C7^3; `F(12)+F(13)-F(123)-F(1) = -0.02901745`, CLARABEL+SCS agree | submodularity of the theta-corner entropy profile; Shearer route to FI-4 |
| F02-C2 | 3-dim B-free `U <= F7^5`; thinning of `U^m` gives `H(S)/|S| -> 0` with `|S|=Theta(7^{3m})` | box half-density / Conjecture H / X12b |
| F21-C1, X06 | keyed selection gives exactly r-uniform independent sets with `R6 -> infinity` | isotypic-block LP and global-influence route |
| F22-C1 | Hiai–Petz projection free entropy `chi_proj = -infinity` on orthogonality pairs | projection free-entropy capacity |
| F11-C1 | rank separator forces `theta(C7)^d <= 7^{N(s-r)} <= R` | every rank-separator LP below theta |
| F23-C1 | mixed volume satisfies `alpha(G)alpha(Gbar)-1 <= F(G) <= alpha(G)alpha(Gbar)`; `Phi(C7)>=6.51768>theta` | mixed-volume/BKK capacity route |
| F17-C2 | `delta_0^{tensor n} in M_{n,k}(epsilon)` eventually; `R6 ~ (1/15) 9.2638^n` | local/global marginal-rigidity route |
| F13-C1 | exact F2 barcode of C5⊠C5 ... vs predicted Künneth | skeletal-barcode multiplicativity |

All numbers in this table are **numerical (agent-reported)** and were not replayed by
the lead; they are recorded as red-team evidence, not as independently verified facts.

### 3.3 Integration dissents and caveats (not smoothed)

- **Ranking disagreement.**  INT-1 ranked F04-C1 first; INT-2's `corrected_portfolio`
  keeps F04-C1 #1 and X12 #2, while INT-3's synthesis memo presents X12 first (as
  "strongest formal object") and F04-C1 second.  The ranking of these two is
  unresolved; both agree neither is a route and nothing is promoted to a proof.
- **X12 is numerical.**  The n=2 theta-tightness is a floating-point CLARABEL+SCS
  result (`P` min eig ~ -2.8e-10, residuals <=3.4e-9); the cone containment and F24
  repairs are still open.
- **F17-C1 scope.**  It refutes Hessian/geodesic convexity at n=1; a non-Hessian
  argument would bypass, not refute it.  It is a local obstruction, not a route.
- **ID collisions.**  Raw fusion files reuse `X05` (X04.json and X05.json) and `X09`
  (X08.json and X09.json); `wave1/ID_NORMALIZATION.md` gives the aliases (`X04b`,
  `X08b`) without editing raw messages.  After aliasing the 68 target entries have 68
  distinct ids.
- **Result-return caveat.**  The workflow returned null result objects for four seats
  that did write valid files (passports F04, F24; experts F01, F06, F07); the ledger
  and this summary use the files (24/24 each).  See `wave1/README.md`.
- **Repository-first compliance.**  All 24 passports have queries and prior uses:
  385 archive queries total; 96 prior-use paths, all existing from the repo root.

### 3.4 Status table

| Outcome | Status | Evidence | Independent replay |
| :--- | :--- | :--- | :--- |
| 24 passports, 48 field cards, 20 fusion cards, 68 target entries, verdict counts | computer-assisted (exact arithmetic: file/ledger audit) | `wave1/ledger.json`, `wave1/LEDGER.md` | `tools/build_ledger.py` rerun by lead |
| X12 n=2 type-constant repaired flag cone is theta-tight | numerical (agent-reported; not replayed) | `wave1/redteam/X12.json`, `wave1/integration/SYNTHESIS.md` §2 | none yet |
| F17-C1 n=1 Hessian obstruction | numerical (agent-reported exact eigenvalue; not replayed) | `wave1/redteam/F17.json` | none yet |
| X02 theta-corner entropy not submodular at n=3 | numerical (agent-reported, two solvers; not replayed) | `wave1/redteam/X02.json` | none yet |
| all other hard kills | agent-reported obstruction/numerical; see `LEDGER.md` | `wave1/redteam/` | none yet |
| corridor unchanged; no new all-n mechanism | no proof produced; no corridor claim | no theorem in the ledger | — |

No agent-reported numerical result above was independently replayed by the lead; none
is promoted to a theorem.  This is a wave-1 synthesis, not a proof.

### 3.5 What the session recommends next

From `wave1/integration/SYNTHESIS.md` §7 (adopted; ranking dissent above):

1. **Backward revision before new probes.**  Repair or withdraw the six portfolio cards
   to match their red-team `required_fix`; resolve the X05/X09 collisions.
2. **X12/F02/F24 first:** fix cone containment, then exactly re-certify the existing
   n=2 point before any n=2 re-test; n=3 type-constant feasibility is the next test.
3. **F04-C1 is withdrawn after wave-2 correction** (supermultiplicativity direction;
   no finite decider).  Do not spend a probe on `nu_2` as a Θ decider.
4. **Finite diagnostics only:** F06-C2's n=4 cover probe, F03-C2's chi=0 423-block,
   F16-C1's cg profile.  Treat F17-C1 as a closed local obstruction.
5. **No promotion:** no WEAKENED residue becomes a route; no corridor claim without a
   proof.  After the correction the only new formal object is the X12 flag cone, with
   n=2 numerically theta-tight; its next probe is exact re-certification, not a
   promised route.

## 4. Ground rules for reading this session

- Every message is a structured JSON message; all agent texts are saved verbatim under
  `wave1/`.
- A card that survives red-team is a **candidate object**, not a theorem.  Statuses in
  the claim table will follow CONTRIBUTING.md: proved (Lean), proved (written proof,
  independently reviewed), computer-assisted (exact arithmetic), numerical, refuted,
  conjecture.
- No finite-level number is quoted as a Θ bound.  No corridor movement is claimed.
- The session is allowed to return "all candidates killed / no new object yet" — that is
  a legitimate synthesis outcome and will be recorded as such.
