# Pod 6 — Adversarial Red-Team, Gate Filter & Sync Synthesizer — Round-1 report

- **Timeline:** tree `c5f2cc0dd3e255de`; tasks `pod6-redteam,sync1`.
- **Shared task:** `task-6` (status: in_progress until the post-sync audit + SYNC_01 deliverables are complete).
- **Phase:** pre-sync Round 1 complete; ready for the root hard-sync signal.
- **Headcount:** **24 = 1 lead (`pod6-redteam`) + exactly 23 direct workers (`p6-w01` … `p6-w23`)**.
  No worker spawned any agent. Machine-readable roster: `roster.json`; full per-member report: `POD_REPORT.json`.
- **Contract validation:** `validate_pod.py` → `ok: true`, `headcount: 24`, `worker_dirs: 23`, `members_ok: 24`,
  0 errors, 0 warnings (each member directory has `submission.json`, runnable script(s), exact captured
  output, `README.md`; no `__pycache__`, no ELF binaries, repo `scratch/` has only `.gitkeep`).
- **Isolation:** pre-sync Pod 6 read only the common brief, master obstruction map, `checks/`, templates,
  repository source files and its own outputs. No Pods 1–5 outputs were read. The root-reported `p2_w12`
  numbers were used only as numbers from the root message to construct a synthetic table; the candidate
  is **not** declared a survivor.

## 1. Roster (24 members, distinct assignments)

| Agent | Role | Assignment | Status |
|---|---|---|---|
| `pod6-redteam` | Lead | Roster/contract, v5 gate audit, strict-margin named test, duplicate checklist, collection/report; post-sync audit + SYNC files | computer-assisted (exact arithmetic) |
| `p6-w01` | Worker | Independent Species-2 gate reimplementation + 61-case matrix | computer-assisted (exact arithmetic) |
| `p6-w02` | Worker | Independent Species-1 gate reimplementation + 177-case boundary matrix | computer-assisted (exact arithmetic) |
| `p6-w03` | Worker | Metadata-bypass/manifest-integrity probe (127 probes, 35 weaknesses) | computer-assisted (exact arithmetic) |
| `p6-w04` | Worker | Tolerance-abuse/floating-point boundary attack (53 tables) | refuted |
| `p6-w05` | Worker | Submultiplicativity direction/coupling loopholes (27 cases) | computer-assisted (exact arithmetic) |
| `p6-w06` | Worker | Process-level attack surface (32 probes, 10 weaknesses) | computer-assisted (exact arithmetic) |
| `p6-w07` | Worker | Fresh-process gate audit runner (`fresh_gate.py`, 31/31 assertions) | numerical |
| `p6-w08` | Worker | 28-bucket duplicate audit CLI (77/77 cases, 1239/1239 assertions) | computer-assisted (exact arithmetic) |
| `p6-w09` | Worker | 28-bucket signature database (329 regex, 198 negative controls, 24/24 checks) | computer-assisted (exact arithmetic) |
| `p6-w10` | Worker | Exact small-d structure: α(C7)=3, α(C7²)=10 with certificates; d=3 witness 33, upper 35 | computer-assisted (exact arithmetic) |
| `p6-w11` | Worker | d=1..7 local-decay `(3/7)^d` kill script (255/255 assertions) | computer-assisted (exact arithmetic) |
| `p6-w12` | Worker | Fake-certificate/stale-evidence detector (20/20 selftests) | computer-assisted (exact arithmetic) |
| `p6-w13` | Worker | High-precision constants/threshold/ULP audit (60 digits) | computer-assisted (exact arithmetic) |
| `p6-w14` | Worker | Prior-art/archive audit (36 FTS queries + 11 ripgrep passes; map errata) | computer-assisted (exact arithmetic) |
| `p6-w15` | Worker | Bucket-washing normalizer/detector (57/57 checks, 8/8 cases) | numerical |
| `p6-w16` | Worker | Evaluator AST integrity scanner (106/106 selftests, 8/8 CLI) | numerical |
| `p6-w17` | Worker | Independent-set witness validator d=1..7 (17 seed files accepted, 0 conflicts) | computer-assisted (exact arithmetic) |
| `p6-w18` | Worker | Lean lemma inventory (74 modules) + static Lean-claim checker (11/11) | computer-assisted (exact arithmetic) |
| `p6-w19` | Worker | Species-2 axiom consistency panel + Vrana checklist (15/15 probes) | computer-assisted (exact arithmetic) |
| `p6-w20` | Worker | Gate selftest mutation testing v1 (7/26 killed, 19 survivors) | computer-assisted (exact arithmetic) |
| `p6-w21` | Worker | d=1..7 record/ϑ-ceiling kill script (78/78 tests) | computer-assisted (exact arithmetic) |
| `p6-w22` | Worker | Species-1 scaling/units/derivation red-flag audit (23 codes, 37/37 assertions) | numerical |
| `p6-w23` | Worker | Hard-sync audit driver skeleton + reallocation-order logic (5/5 fixture verdicts) | computer-assisted (exact arithmetic) |

Every worker directory contains `submission.json`, runnable script(s), exact `output.json`, `README.md`.

## 2. Gate version history and current v5 audit

The root patched `checks/verify_candidate.py` mid-flight; Pod 6 recorded every version:

| Version | sha256 | Selftest | Change |
|---|---|---|---|
| v1 | `d5e87c70…d280539` | 8/8 | original nine-key Species-2 gate; raw float strict bounds (all worker probes ran here) |
| v2 | `9fe528bf…f1e3961` | 9/9 | `STRICT_MARGIN = 1e-9` on both Gate-3 strict inequalities |
| v3 | `a179bd4c…ad86589` | 10/10 | gate0 lower bounds C5_sq≥5, C7≥3.258840066218353, C7_sq≥10, C7_x_Cbar7≥7 |
| v4 | `18030cef…8e78a8a` | 13/13 | required P3,C4,P6 keys with α anchors 2,2,3 |
| **v5 FINAL** | `cbd50cc9…093fd0e` | **15/15** | required C9,Pet keys with α≥4 → 14 Species-2 keys; lead audit rerun here |

**v5 FINAL Species-2 key set:** `Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Pet, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7`.

**Fixed by v2–v5 (lead re-run under v5):** float-rounding-equality Gate-3 passes (root-reported `p2_w12`
C7=3.317667207394095, nearest-binary64 ϑ, nextafter boundaries) now fail `gate3.C7_below_vartheta`;
tiny-C7/huge-Cbar7 and negative product tables fail gate0; C7 clearly below the certified Lean lower
bound fails; old 9/12-key tables fail `output.values_present/finite`; P3/C4/P6/C9/Pet anchors enforced.

**Still accepted by v5 (lead `pod6-redteam/output.json`):**
- `Cbar7=2.30 > C5=2.24` (violates map §4 co-order/squeeze); `C5=100, Cbar7=100` (violates C5≤2.5);
- `Kbar_4=1e9` (no upper bound / Vrana S1–S2 normalization check);
- 1e-12 tolerance slacks: `C7=3.258840066218353−5e-13`; `C5_sq=5−5e-13`; `C5=√5−4e-13` with
  `C5_sq=5−1e-12`; true product `7−3.29e-13 < 7`;
- Species-1 unchanged: constant 0.1, `(3/7)^d+1e-6`, linear `0.02d`, `ϑ^d`, `0.5ϑ^d`, conditioning scale
  all pass; `d4=-1e9` passes; hardcoded tables pass; no units/derivation/7^d-scope check;
- metadata length-only: `a×20/b×20/c×40`, `[1,1]`, `["x"]` boilerplate passes; `source` never
  cross-checked; absolute/`../`/symlink evaluator paths accepted; README/output.json unchecked;
- process layer (v1–v5 code unchanged): orphan child survives, uncapped stdout, self-modification
  undetected, forged `gate_result.json` persists if `--json-out` omitted (`p6-w06`).

**Named strict-margin test (`pod6-redteam/strict_margin_test.py`, v5; 10/10 PASS):** a strict-gate pass
requires absolute ≥1e-9 **and** relative ≥1e-9 margin beyond floating error for both strict inequalities.
v5 rejects the root-reported `p2_w12` numbers, nearest-binary64 ϑ, nextafter boundaries and exact
threshold equality; accepts C7=ϑ−1e-8 (rel 3.01e-9) and C7=ϑ−1e-7. **Residual gap:** v5 implements an
absolute-only 1e-9 margin, so C7=ϑ−2e-9 (rel margin 6.02e-10 < 1e-9) passes v5 but fails the named
abs+rel rule. Recommendation: enforce `abs ≥ max(1e-9, 1e-9·threshold)` and record both margins.
**Root-reported `p2_w12_nonhermitian_hyperbolic_pencil` is NOT a survivor;** likewise the root-reported
`POD1F-W3-SHIFTRADIUS` (v3 gate0 rejects it on C7/C7_sq) is not a survivor.

**Float-baseline finding (Species 1):** `(3.0/7.0)**d` is below exact `(3/7)^d` at every d=1..7
(0,−1,−1,−1,−2,−2,−2 ULP). At d=5,6,7 the correctly rounded equality floats and
`nextafter((3.0/7.0)**d,+inf)` pass the shared strict `>` without strictly beating exact `(3/7)^d`
(complete passing table = `float((3/7)^d)` for d=4..7). `p6-w11`, `p6-w02`, `p6-w13`.

## 3. Independent harness, tests, evidence and bucket-audit kit

- **Independent gates (no import of the shared verifier):** `p6-w01/` Species-2 exact rational checker
  (61 cases; 9 v1 tolerance-vs-shared disagreements, alias/threshold analysis); `p6-w02/` Species-1
  checker (177 cases; 16 disagreements: baseline ULP, fallback/coercion rules, `10**400` OverflowError);
  `p6-w04/` tolerance window quantification; `p6-w05/` direction/coupling loopholes; `p6-w19/` 15-probe
  axiom panel with PROVED-NECESSARY vs VRANA-CONDITIONAL classification and Vrana 5-axiom checklist.
- **Process/evidence integrity:** `p6-w07/fresh_gate.py` (fresh verifier run, two evaluator reruns,
  determinism, hashes, AST flags; 31/31); `p6-w12/evidence_audit.py` (VERIFIED_FRESH vs STALE_OUTPUT /
  GATE_RESULT_FORGED / MISSING_ARTIFACT / PROSE_ONLY / NONDETERMINISTIC / EVALUATOR_ERROR; 20/20);
  `p6-w16/ast_audit.py` (106/106 selftests); `p6-w06/` process attacks (32 probes); `p6-w20/` mutation
  testing.
- **Duplicates / Buckets 1–28:** `DUPLICATE_AUDIT_CHECKLIST.md` (procedure + full 28-row table + five
  auto-rejected families + rejection labels); `p6-w08/bucket_audit.py` (77/77 cases, 1239/1239 assertions);
  `p6-w09/bucket_signatures.json` (28 buckets, 329 regexes, 198 negative controls, 0 cross-bucket hits,
  24/24 validation); `p6-w15/bucket_wash.py` (57/57 checks); `p6-w14/prior_art_audit.json` (36 FTS +
  11 ripgrep; all 11 closed mechanisms mapped; only open overlap = Vrana Target (b));
  `p6-w18/lean_inventory.json` + `audit_lean_claim.py` (74 modules; 11/11 static selftests).
- **Mutation test (v1 selftest):** 7/26 mutants killed (26.9%); 19 survivors incl. removing complement
  duality, loosening tolerances, changing strict boundaries, dropping metadata length checks. v5's suite
  is 15 tests but has not yet been mutation-tested.

## 4. d=1..7 kill/audit ground truth

- **Graph structure (p6-w10):** C7^⊠d on Z7^d, regular degree 3^d−1 (not 7^d−1; degree values 2, 8, 26);
  edges 7, 196, 4459; vertex-transitive; relation verified equal to strong product.
- **Exact small d:** α(C7)=3 (exhaustive), α(C7²)=10 (181-node branch-and-bound certificate, replayed);
  d=3 explicit independent set of size 33; certified upper bound 35 via slice double count
  2α(C7^⊠3) ≤ 7α(C7^⊠2)=70; d=3 exact α=33 is a read-only Lean theorem (not recompiled here).
- **Record codes (p6-w17, p6-w21):** 17 repository seed files accepted with exact sizes and **0 conflicts**
  (d4 108; d5 367; d6 1109; d7 3670 and 3686). Exact `floor(ϑ(C7)^d)` for d=1..7 =
  **[3, 11, 36, 121, 401, 1333, 4424]** certified by rational bisection on the cubic for cos(π/7).
  Best finite roots (3.2237, 3.2579, 3.2173, 3.2303, 3.2323) lie below certified lower bound
  3.258840066218353. Any claimed M above the ceiling is impossible; exact-known α(C7²)=10, α(C7³)=33
  override the looser theta ceiling at d=2,3.
- **Local-decay kill (p6-w11):** exact baselines b_d=(3/7)^d as Fractions + 60-digit decimals; d5
  0.014458261438686261676…, d6 0.006196397759436969290…, d7 0.002655599039758701124…. Flags
  `LOCAL_DECAY_ONLY`, `scaled_local_decay` (constant ratio within 1%), `SUB_BASELINE_AT_D4`.
- **Scaling red flags (p6-w22):** 23 codes incl. `HARDCODED_RESULTS`, `NEGATIVE_VALUES`,
  `ABOVE_VARTHEMA_CEILING`, `SCALED_LOCAL_DECAY`, `TRIVIAL_SCALE_NO_INFORMATION`, `LINEAR_SCALING`,
  `MISSING_GLOBAL_COORDINATE_DEFINITION`, `NO_GLOBAL_COMPUTATION_IN_EVALUATOR`, `MISSING_UNITS`.
  10/10 synthetic candidates pass the shared gate; 9/10 carry red flags.

## 5. Prior-art and map errata (for the append; master map not edited by Pod 6)

- `scripts/archive_search.py` hardcodes `/home/callard/shannon` and fails on this macOS checkout; p6-w14
  queried `memory/ARCHIVE_INDEX.sqlite` read-only (mode=ro, immutable, hash unchanged) replicating its
  scope, excluding Round-1 pod files from FTS results. All 11 assigned mechanisms are documented as closed
  or open-target in the map; the only open overlap is Vrana Target (b).
- **Map Bucket 27 parenthetical numerically off by +1:** `(1−(3/7)^d)ϑ(C7)^d` gives 8.985237, 33.642745,
  117.065010 for d=2,3,4 whereas the map prints 9.985, 34.643, 118.065 (= formula + 1.000000). Asymptotic
  ratio→1 conclusion unaffected; needs correction or the missing +1 term.
- **Lean count mismatch:** comment/string-stripped scan finds 20,030 theorem+lemma declarations in 74
  modules (13,596 theorem + 6,434 lemma; `sorry` 0, `admit` 0, `axiom` 0, `unsafe` 0, `native_decide` 0)
  versus CLAUDE.md's "20,010 theorems"; counting convention unresolved.
- **Minor:** literal "Borell" occurs 0 times in the master map while the archive has 60 FTS hits; the
  hypercontractivity/Bohr-bias material is covered by Buckets 9/17/18.
- Source corroboration: sqrt5 at ShannonC7/Lovasz.lean:367; ϑ(C7) at ShannonC7/LovaszC7.lean:21–22;
  α(C7)=3 and α(C7²)=10 at ShannonC7/SmallPowers.lean:76,97; record codes M=108/367/1109 are Lean
  lower bounds and 3670/3686 have witness files (exact line counts match).

## 6. Sync readiness and procedure

- **Ready:** all 24 member directories complete and validated; all scripts deterministic and captured.
- **On root hard-sync signal:** run `sync_snapshot.py` (record every file hash across all pods), then:
  1. discover every candidate manifest / submission across Pods 1–5 (pod layout varies: pod1 subteams,
     pod2/3/4 candidates, pod5 Lean staging);
  2. rerun **every** candidate fresh under gate **v5 FINAL** in a new process (`p6-w07/fresh_gate.py` or
     lead driver) and record gate version/sha; old `gate_result.json` records are stale;
  3. apply independent checker (v5 14-key logic), named abs+rel strict-margin rule, evidence audit
     (`p6-w12`), duplicate audit (`p6-w08` + `p6-w09` + `p6-w15` + `p6-w14`), AST scan (`p6-w16`), witness
     validator (`p6-w17`), Species-1 scaling/decay/ceiling audits (`p6-w11`, `p6-w21`, `p6-w22`), Species-2
     axiom panel (`p6-w19`), Lean static audit (`p6-w18`);
  4. reject prose-only/definition-free claims and every known false positive (p2_w12, POD1F-W3-SHIFTRADIUS,
     p2-w13/p2-w08 as root-reported);
  5. write campaign-root `SYNC_01.md` (only: verified survivors with exact scripts/numbers; newly compiled
     Lean lemmas; newly proved impossibility theorems for the map; reallocation orders for dead subteams),
     `SYNC_01.json`, and `MASTER_OBSTRUCTION_MAP_APPEND_01.md`.
- **Rejection labels:** `GATE_FAIL`, `INDEP_GATE_DISAGREE`, `FLOATING_EQUALITY_NO_MARGIN`,
  `DUPLICATE_BUCKET_k`, `PROSE_ONLY`, `STALE_OR_FORGED_EVIDENCE`, `NONDETERMINISTIC`,
  `DEFINITION_NOT_AUDITABLE`, `WITNESS_FAIL`, `LEAN_FAIL`.
- **No corridor movement claimed:** 3.258840066218353 ≤ Θ(C₇) ≤ 3.3176672073940954 remains the certified
  sandwich; Pod 6 declares no candidate and edits no master-map file.
