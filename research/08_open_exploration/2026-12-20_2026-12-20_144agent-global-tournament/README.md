# 2026 12 20 144agent global tournament

| Field | Value |
| :--- | :--- |
| Status | active (Round 1 and Round 2 hard-sync audits complete; residual blockers recorded) |
| Started | 2026-12-20 |
| Question | Can six isolated 24-agent pods, filtered by the Buckets 1-28 map and executable Species 1/2 gates, produce a verified all-d mechanism or exhaustive new obstruction for Theta(C7)? |
| Builds on | `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28), the exp111 high-d record codes, and the Vrana five-axiom formulation in map §5 |
| Assumption it breaks | It forbids all five auto-rejected families and asks each pod to name the specific closed assumption it breaks; no candidate enters the pool without a runnable 60-second gate |

## Plan

Round 1 (hours 0–4, isolated divergence): 144 teammates in six 24-agent pods.
The shared protocol, word-for-word global rules, artifact contract, and isolation
constraints are in `COMMON_BRIEF.md`. The executable gate is
`checks/verify_candidate.py`; templates are in `templates/`.

- Pod 1: six four-agent cross-domain transplant sub-teams.
- Pod 2: five-axiom Vrana dual-corner search (Species 2).
- Pod 3: global-in-d optimal-face dichotomy (Species 1), d=4..7.
- Pod 4: d=6,7,8 extremal witness and counterexample lab.
- Pod 5: scratch-only Lean 4 staging and formalization.
- Pod 6: adversarial gate harness, duplicate audit, `SYNC_01.md`.

Round-1 start: 2026-12-20 17:43 EST. Hard-sync target: 2026-12-20 21:43 EST.
At the barrier the root freezes pod writes, Pod 6 audits every candidate, and
dead teams are reallocated to surviving partials or a fresh Pod-1 transplant.
All six pods completed their Round-1 artifacts early; the freeze and Pod-6
audit were triggered once every pod had reported (19:08 EST).

## Log

Dated entries, newest last. Record negative results too.

- **2026-12-20 17:43 EST** — Campaign created. Baseline protocol, Bucket 1–28
  JSON, candidate templates, and the 60-second Species 1/2 gate are in place.
  Gate self-test: `8/8 PASS` (`python3 -B checks/verify_candidate.py --selftest`).
- **2026-12-20 19:08 EST** — Hard-sync audit complete. 144 official teammates
  in six 24-agent pods. Gate v6 (`16/16` self-tests) rerun fresh on 135
  candidate manifests; Pod-6 independent checker agreed on all 135. **0
  proof-verified survivors; 34 formal v6 passes are gate-only.** No corridor
  movement. `SYNC_01.md` / `SYNC_01.json` published; master-map errata and
  structural refutations integrated in map §6.
- **2026-12-20 19:15 EST** — Round 2 reallocation launched per `ROUND2_BRIEF.md`
  and SYNC_01 ORD-1..ORD-9: PO-1 global tensor closure, PO-1b finite-poset
  globalization, PO-2 global submultiplicativity, plus T-1..T-4 fresh
  transplants; Pod4 witnesses and Pod5 Lean retained.
- **2026-12-20 19:43 EST** — Round 2 hard-sync audit complete (gate v7,
  selftest 17/17): both Round-1 provisional candidates refuted, all fresh
  transplants killed or finite-only, **0 proof-verified survivors**, corridor
  unchanged. Gate v7 adds small-poset co-homomorphism monotonicity
  (`P3,C4<=Kbar2`, `P6<=Kbar3`, `P6<=C7`). `SYNC_02.md` / `SYNC_02.json`
  published; map §7 integrates the verified refutations/no-gos. Residual:
  PO-1b finite-poset globalization unresolved; T-4 three finite gate-only
  diagnostics; p1b-w1 partition-rank floor has a proof gap and is not certified.
- **2026-12-20 19:48 EST** — Late targeted audit closed. An unrostered backup
  worker's candidate `P3-W23-EDGE-SHELL-GIBBS-KL` passes gate v7 but is excluded
  from official counts: it assumes `|I|=vartheta(C7)^d` (non-integer for
  d=4..7), is positive on the tight C5 control, and is a Bucket-25-dual
  necessary-condition diagnostic, not a Θ bound. `SYNC_02_ADDENDUM.md` records
  the independent audit; official verdicts unchanged.
- **2026-12-20 20:39 EST** — Complete 144/144 `run_workflow` Round-1 execution &
  Hard Sync Barrier (`p6_lead`, agent #144 of 144) closed with **0 agent errors**.
  `sync_01_inventory.json`: `265` submissions, `254` manifests, `23` gate-passed
  entries (`12` unique IDs, all hardcoded tables or refuted functionals) + `24`
  Python-3.15 v7 reruns (`15` additional numeric passes, all rejected as
  all-`d` theorems), **`0` proof-verified survivors (`escalation_triggered: false`)**.
  Pod 5 compiled **`21/21` standalone pure Lean 4.32.2 modules** (`24,793` lines,
  `1,993` source theorems, `434/434` `#print axioms`, zero `sorry`, `ShannonC7/`
  untouched). Pod 4 double-verified **`276/276` witnesses** incl. two
  non-isomorphic maximal `d=8 M=12,127` sets and stronger R2 flat-spectrum sets.
  **Buckets 29–37** integrated into `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §8
  (preserved in `SYNC_01_AGY.md`, `SYNC_01_AGY.json`, and
  `MASTER_OBSTRUCTION_MAP_APPEND_01_AGY.md`; DeepSeek's `94724efc` `SYNC_01.*` /
  `MASTER_OBSTRUCTION_MAP_APPEND_01.md` preserved intact). Note
  `verify_candidate.py` default PATH `python3` (3.14) vs Python 3.15
  (`numpy`/`scipy`/`cvxpy`/`clarabel`/`scs`) must be pinned in Round 2.
- **2026-12-21 03:18 EST** — Complete **Round-2 AGY** (`runs/round2_agy/`,
  144/144 unique agents, 0 errors, strict isolation from `runs/round2/`) under
  **Gate v8 (`2026-12-20-v8`, pinned to Python 3.15, `27/27 PASS`)**:
  `5/5` standard `manifest.json` fail Gate v8 (`0` proof-verified survivors,
  `escalation_triggered: false`, corridor unchanged); off-name diagnostic
  `r2_p2_w13/blindspot_manifest.json` passes `55/55` as an intentional killed
  trap. **NEW `d=6` RECORD `M=1,119`** (`10/10` unique maximal sets, rate
  `3.222095050286`); **`d=4` 3-point Terwilliger SDP** breaks Buckets 25–26 on
  `P_4(vartheta)` (`cl=True: max Phi_4=0.941844, min E_edge=0.042270`,
  `CLARABEL optimal`) while saturating `P_4(3.30)` at `(1, 0)`; **Bucket 27
  `d=4` erratum corrected** (`theta_3(C_7^4) ≈ 119.5367`, root `3.306552`,
  `alpha<=119`); **`p2_w12` proved for all `k>=1`** and killed as a `Theta(C_7)`
  engine; **`Paley(17)` `H_8`** (`3.301694`) supersedes `Petbar`; **`21/21`
  standalone pure Lean 4.32.2 modules** (`0` errors, `0` `sorry`, `19/21` strict
  zero-warning, `429/429` inline `#print axioms`, `ShannonC7/` untouched).
  **Buckets 38–44** integrated into `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §9;
  full brief in `SYNC_02_AGY.{md,json}` and
  `MASTER_OBSTRUCTION_MAP_APPEND_02_AGY.md`.

## Claims

| Claim | Status | Evidence | Independent check | Calibration quartet |
| :--- | :--- | :--- | :--- | :--- |
| 144-agent Round-1 audit finds no proof-verified spectral-point survivor | computer-assisted (exact arithmetic) | `SYNC_01.md`; `runs/round1/pod6_redteam/sync_audit_results.json` | independent Pod-6 v6 checker = shared gate on 135/135 | gate v6 16/16; C5 and G27 controls in map remain intact |
| d=6 record is M=1118, not 1109 | computer-assisted (exact arithmetic) | `runs/round1/pod4_witness/data/d6_stage25_1118.txt`; `d6_stage25_1118_cycle2.txt` | root rerun + Pod-6 witness audit: 1118 unique, 0 conflicts | record lower bound only; no corridor change |
| d=8 record M=12143 verified | computer-assisted (exact arithmetic) | `runs/round1/pod4_witness/data/d8_stage21_12143.txt` | root rerun + Pod-6 audit: 12143 unique, 0 conflicts, rate 3.2399682128 | record lower bound only |
| Gate v7 invalid-candidate checks | proved (written proof) / computer-assisted | `checks/verify_candidate.py`; tests in `checks/test_verify_candidate.py` | selftest 17/17; rejected rounding, below-Θ(C7), P3/C4/P6/C9/Pet, and co-hom monotonicity violations | does not over-kill C5 or G27 |
| `P2-W04-CLOSEDWALK-FCC` and `P2-W22-MS-QUAD-47` are not Vrana spectral points | refuted | `SYNC_02.md`; map §7 E2/E3 | Pod-6 fresh v7 + exact co-hom/LP/KKT checks | both fail monotonicity; no Θ bound |
| Round-2 fresh transplants produce no proof-verified survivor | computer-assisted (exact arithmetic) / refuted | `SYNC_02.md`; `runs/round2/*/ROUND2_REPORT.*` | Pod-6 fresh v7 on 50 manifests, agreement 50/50 | corridor unchanged; 3 T-4 finite gate-only diagnostics not bounds |

Status is one of: proved (Lean), proved (written proof, independently reviewed), computer-assisted (exact arithmetic), numerical, refuted, conjecture. See `CONTRIBUTING.md`.

## Operational notes

- All six pods finished earlier than the nominal four-hour horizon, so the
  hard-sync barrier was invoked at 19:08 EST once every pod had reported
  (no additional work was fabricated to fill the clock).
- During a Round-1 roster check the Pod 3 lead and the root briefly spawned
  overlapping worker sets. The root's 23 backups were stood down immediately;
  the official Pod 3 roster is the lead plus its 23 descendants, and backup
  artifacts are quarantined and excluded from the 144-agent headcount and all
  verdict counts.

## Closing summary (this two-sync tournament)

The tournament moved no Θ(C₇) bound: the certified corridor is still
`3.258840066218353 ≤ Θ(C₇) ≤ 3.3176672073940954`. It strengthened the
diagnostic map with verified errata (E1–E3), exact structural refutations
(R1–R3), and Round-2 impossibility no-gos (map §7): the two gate-only
provisional Species-2 candidates are refuted by Vrana monotonicity, the
T-1 auxiliary-polynomial and T-3 positive-hard-core routes have exact no-gos,
and T-2/T-3/T-4 yield no proof-verified survivor. The remaining live target is
the unresolved PO-1b finite-poset globalization / closure question and the
all-d proofs for the three T-4 diagnostics; the p1b-w1 partition-rank floor
needs its proof gap repaired or retracted. All 144 official teammates
completed Round 1; Round-2 reallocation obeyed SYNC_01 ORD-1..ORD-9.
