# Requirement-to-test compliance matrix (lq-p6-w08)

**Machine-readable authority:** `COMPLIANCE_MATRIX.json` (same directory). This Markdown is its readable mirror.
**Scope:** mandatory verifier requirements and evidence-contract rules extracted from the five mandated sources, mapped to concrete selftests and SYNC_01/SYNC_02 audit checks. No Pods 1–5 Round-1 output was read; no shared file was edited.

**Inventory:** 114 mandatory requirements, 71 tests/audits, 23 ambiguities with proposed exact wording, 37 closed buckets + 4 extra closed/inadmissible items, 17 path-audit cases.

## 1. Read-only sources and provenance

| Source | Repo-relative path | Lines | SHA-256 |
| --- | --- | --- | --- |
| COMMON_BRIEF.md | research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/COMMON_BRIEF.md | 212 | 23d216a942ef07b38e750b240fd250fbc05f9dff46b1b8ddc1c7228337de8acd |
| TARGETS.md | research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/TARGETS.md | 58 | 83d878f80789d59a8f593ccf74d378bc613df9b88b18f9c408479739b915ad8a |
| WITNESS_FORMAT.md | research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/WITNESS_FORMAT.md | 88 | 21cf76e673993a2d5990137aed9b0e850d60e2d49a182dd429bb5acc7210f99b |
| checks/README.md | research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/checks/README.md | 27 | bf9a9286bee1243af77e44fcfd72f8d75b518985b7ba1d2adf2716b9d50c8b52 |
| master map | research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md | 287 | 735c93f7443cec3441cf74e67e73248da7387d474a55ffc533721ce16717654f |
| discrete template | research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/templates/discrete_witness.json | 13 | 030801a070503ba430ff492fde1ccc63d0cd0aff2fb9def044815d66c5c895f4 |
| torus template | research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/templates/torus_witness.json | 13 | 10296f7eb72d33b600453dfc936c03995e66bbe13c3fa4c9fb4af2ecf891449d |
| submission template | research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/templates/submission_template.json | 14 | 81f7e3a67ab0d4fcca38d6fa093b34af7c7e6ed22672fc12638d46960653a47b |
| seeds README | research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/README.md | 17 | fbe0805fad8e71ce6b9639075ed23c2942662b43d2c461b2df506ad6ed17eeab |

## 2. Exact target thresholds

Baseline: `3.2588407547461085` = `6517681509492217/2000000000000000`. Exact rule: `Fraction(M) > Fraction('3.2588407547461085')**d`. Equality and sub-baseline counts are not improvements.

| d | Minimal M to beat baseline | M^(1/d) display | In TARGETS table? |
| --- | --- | --- | --- |
| 1 | 4 | 4.000000000000000 | derived validation |
| 2 | 11 | 3.316624790355400 | derived validation |
| 3 | 35 | 3.271066310188590 | derived validation |
| 4 | 113 | 3.260390438695134 | derived validation |
| 5 | 368 | 3.259639438692658 | yes |
| 6 | 1198 | 3.258938285739359 | yes |
| 7 | 3904 | 3.258913474021245 | yes |
| 8 | 12721 | 3.258855894814645 | yes |
| 9 | 41455 | 3.258847982729343 | yes |
| 10 | 135093 | 3.258841848015585 | yes |
| 11 | 440246 | 3.258841362306746 | yes |
| 12 | 1434689 | 3.258840818218377 | yes |
| 13 | 4675422 | 3.258840760599402 | yes |
| 14 | 15236456 | 3.258840763859564 | yes |
| 15 | 49653182 | 3.258840755504372 | yes |
| 16 | 161811813 | 3.258840755325536 | yes |

**Threshold correction:** d=6/7/8 values 1186/3865/12596 beat old integer records but not the certified baseline; required values are 1198/3904/12721. d=5 M=368 does beat it. d=1..4 rows are exact consequences of the same rule (d=4 M=113 would be needed; old M=108 does not).

## 3. Pass/fail semantics

- **PASS:** The stated pass predicate holds and evidence is present; for an intentional bad fixture the expected rejection occurred deterministically.
- **FAIL:** The pass predicate does not hold; claim may not be certified/admitted and failure code is recorded.
- **INCONCLUSIVE:** Evidence is insufficient, numerical-only for an exact target, or open/unresolved; never rounded up to PASS.
- **NOT_APPLICABLE:** Only when the claim class makes the check inapplicable; rationale must be recorded, never used for a mandatory applicable gate.

**Adjudication:** A corridor-moving or record claim requires every applicable mandatory gate PASS with exact evidence plus independent red-team agreement on an explicit witness. Gate-only or numerical passes remain labelled numerical/diagnostic.

## 4. Mandatory requirements and mapped tests

### admission (9)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| ADM-001 | Buckets 1-37 of the master obstruction map are closed and auto-rejected for upper-bound proposals; a passing numerical gate never overrides closure. Sources: COMMON_BRIEF.md:26-29; MASTER_OBSTRUCTION_MAP_2026-12-20.md:9-12,16-47,269-287 | AUD-CLOSED-01 | REJECT_CLOSED_BUCKET |
| ADM-002 | POD1C, the T4-SHEARER-TC-1118 line, and single-vertex P3^tensor-d local-field variance floors are also closed. Sources: COMMON_BRIEF.md:26-29 | AUD-CLOSED-01 | REJECT_CLOSED_BUCKET |
| ADM-003 | The target is a new constructive lower-bound witness; no new classical upper-bound proposal is allowed; only Pod-4's quantum decision alpha*(C7^2) in {10,11} is permitted upper-bound work. Sources: COMMON_BRIEF.md:14-22; TARGETS.md:51-58 | AUD-CLOSED-01, AUD-SUBMISSIONS-01 | REJECT_OUT_OF_SCOPE |
| ADM-004 | Any proposed spectral point must pass the mandatory three-gate filter: (G1) validity and strong-product submultiplicativity; (G2) phi(C5)>=sqrt(5); (G3) complement duality phi(C7)phi(complement C7)>=7, forcing phi(complement C7)>1+sec(pi/7)=2.109916... when phi(C7)<vartheta(C7); applicable Vrana monotonicities also hold. Sources: MASTER_OBSTRUCTION_MAP_2026-12-20.md:9-12,79-89,204-237 | AUD-CLOSED-01 | REJECT_GATE_FAILURE |
| ADM-005 | The old degree-3 NPA near-feasible SCS point is not a certificate and not a code; SCS-only evidence is not accepted for a quantum conclusion. Sources: COMMON_BRIEF.md:142-144; TARGETS.md:51-58; WITNESS_FORMAT.md:70-88 | ST-Q-OLD-SCS-01, ST-Q-SCS-ONLY-01, AUD-Q-RECEIPT-01 | REJECT_INADMISSIBLE_QUANTUM_EVIDENCE |
| ADM-006 | No duplicate proposals and no closed-bucket dressing; check the map and repository before proposing. Sources: COMMON_BRIEF.md:62-64 | AUD-DUPLICATE-01, AUD-CLOSED-01 | REJECT_DUPLICATE_OR_DRESSED |
| ADM-007 | A negative result is accepted only as a precise falsifier or obstruction, not as a prose claim; it is not admitted as a new spectral point/upper bound. Sources: COMMON_BRIEF.md:62-64 | AUD-NEG-01 | REJECT_PROSE_ONLY_NEGATIVE |
| ADM-008 | Each submission must state which closed bucket(s)/constraint the work avoids; absent/malformed evidence is discarded or rejected. Sources: COMMON_BRIEF.md:180-188; templates/submission_template.json:10-13 | ST-SUBMISSION-01, AUD-CLOSED-01 | REJECT_MISSING_CLOSED_BUCKET_CHECK |
| ADM-009 | Closed-bucket screening applies to the claimed new output/mechanism, not blanket keyword matching against allowed lower-bound search heuristics (e.g. Lovasz-field variance in Pod 1). Sources: COMMON_BRIEF.md:99-109; MASTER_OBSTRUCTION_MAP_2026-12-20.md:16-47 | AUD-CLOSED-01 | FALSE_CLOSED_REJECTION |

### write_scope (7)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| WIT-001 | Teammates may write only under the new campaign root; Pod 6 may write only its assigned area, and a direct worker only its own runs/.../agents/<agent-name>/ directory. Sources: COMMON_BRIEF.md:5-6,30-33,180-184 | AUD-PATH-01, AUD-SUBMISSIONS-01 | REJECT_WRITE_SCOPE |
| WIT-002 | Each agent writes its artifacts in its own subdirectory runs/round1/podN_.../agents/<agent-name>/ (Pod 4 upper/lower halves; assigned agent dir). Sources: COMMON_BRIEF.md:180-184 | AUD-PATH-01, AUD-SUBMISSIONS-01 | REJECT_WRITE_SCOPE |
| WIT-003 | Never write to protected paths ShannonC7/, papers/, RESULTS.md, research/02_discovery_stages/, research/05_exact_theta_stages/. Sources: COMMON_BRIEF.md:30-33 | AUD-PATH-01 | REJECT_PROTECTED_PATH |
| WIT-004 | Do not modify any file outside this campaign; only the root alone updates campaign registry/indexes at the end, and every such path is subject to path audit. Sources: COMMON_BRIEF.md:30-33 | AUD-PATH-01, SYNC02-05 | REJECT_OUTSIDE_CAMPAIGN_WRITE |
| WIT-005 | The previous 2026-12-20 tournament is strictly out of scope: never modify, delete, or use as scratch; treat it as read-only external history and do not use its changing files as evidence. Sources: COMMON_BRIEF.md:7-13 | AUD-PATH-01, AUD-ISOLATION-01 | REJECT_OLD_TOURNAMENT_TOUCH |
| WIT-006 | No teammate runs git operations: no commit, push, branch switch, stage, git restore, or git clean. Only the root commits after independent path audit. Sources: COMMON_BRIEF.md:34-37 | AUD-PROCESS-01, AUD-ENV-01, AUD-PATH-01 | REJECT_TEAMMATE_GIT |
| WIT-007 | The root independently verifies that its staged/final diff has zero protected paths and zero files in the 2026-12-20 tournament before committing. Sources: COMMON_BRIEF.md:34-37,177-178,210-212 | AUD-PATH-01, SYNC02-05 | REJECT_ROOT_DIFF |

### environment (6)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| WIT-008 | Every Python invocation must be prefixed with CUDA_VISIBLE_DEVICES="". Sources: COMMON_BRIEF.md:38-46; checks/README.md:20-24 | AUD-ENV-01, ST-ENV-01 | REJECT_ENV_LOCK |
| WIT-009 | Use exactly /opt/homebrew/opt/python@3.15/bin/python3 -B -W error for all Python; the mandated verifier selftest command is recorded in checks/README.md. Sources: COMMON_BRIEF.md:38-46; checks/README.md:20-24 | AUD-ENV-01, ST-ENV-01 | REJECT_ENV_LOCK |
| WIT-010 | Available packages are numpy, scipy, cvxpy, clarabel, scs; OR-Tools is not installed; install no packages; use SciPy/HiGHS or exact custom search for MILP. Sources: COMMON_BRIEF.md:38-46 | AUD-ENV-01, ST-ENV-01 | REJECT_ENV_LOCK |
| WIT-011 | Do not use wick GPU; avoid remote compute. Sources: COMMON_BRIEF.md:38-46 | AUD-ENV-01, ST-ENV-01 | REJECT_ENV_LOCK |
| WIT-012 | Use TMPDIR inside this campaign or /tmp only for temporary small files; do not leave scratch/cache files in the repo. Sources: COMMON_BRIEF.md:38-46 | AUD-ENV-01 | REJECT_ENV_HYGIENE |
| WIT-013 | Leave no __pycache__, .pyc, compiled binaries, or large temp files in the campaign/repository. Sources: COMMON_BRIEF.md:38-46 | AUD-ENV-01, ST-ENV-01 | REJECT_ENV_HYGIENE |

### isolation (4)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| WIT-014 | Before the root hard sync, Pods 1-5 must not read another Pod's Round-1 outputs. Sources: COMMON_BRIEF.md:47-53 | AUD-ISOLATION-01 | REJECT_ROUND1_ISOLATION |
| WIT-015 | Before the sync signal Pod 6 may read prior repository sources and the shared protocol but not Pods 1-5 Round-1 outputs (and not its own audit reports authored by other Pod-6 agents). Sources: COMMON_BRIEF.md:47-53 | AUD-ISOLATION-01 | REJECT_ROUND1_ISOLATION |
| WIT-016 | Once checks/verify_lower_and_quantum.py exists all pods may invoke it, but must not read Pod-6 audit reports before sync; post-sync Round 2 may read everything. Sources: COMMON_BRIEF.md:47-53 | AUD-ISOLATION-01, AUD-ENV-01 | REJECT_ROUND1_ISOLATION |
| WIT-017 | Pod 6 must not touch other pods' files or the master obstruction map; its only shared target is campaign-root checks/verifier and, post-sync, SYNC reports. Sources: COMMON_BRIEF.md:158-178 | AUD-PATH-01, AUD-VERIFIER-01 | REJECT_WRITE_SCOPE |

### process (2)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| WIT-018 | No arbitrary time caps or quit talk; work until the assigned deliverable exists or a concrete falsifier/blocker is written; write artifacts continuously. Sources: COMMON_BRIEF.md:65-68 | AUD-PROCESS-01, AUD-SUBMISSIONS-01 | PROCESS_VIOLATION |
| WIT-019 | All agents read COMMON_BRIEF, TARGETS and the full master obstruction map before work; templates/seeds README inspected as applicable. This matrix records their exact hashes as provenance. Sources: COMMON_BRIEF.md:3 | AUD-PROCESS-01 | PROCESS_VIOLATION |

### discrete (13)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| DISC-001 | Discrete schema requires witness_id, kind=discrete_z7, d, claimed_M, points, source provenance; d is a JSON integer (not bool) in 1..16. Sources: WITNESS_FORMAT.md:6-32; templates/discrete_witness.json:1-13 | ST-META-01, ST-DISC-SCHEMA-01 | SCHEMA_DISCRETE |
| DISC-002 | claimed_M must be a nonnegative JSON integer equal to len(points); certification additionally requires a positive count. Sources: WITNESS_FORMAT.md:10,24-27 | ST-DISC-SCHEMA-01 | SCHEMA_DISCRETE |
| DISC-003 | Each point must be a list of exactly d JSON integers in [0,6]; floats, booleans and strings are rejected, not coerced. Sources: WITNESS_FORMAT.md:24-27; COMMON_BRIEF.md:54-58 | ST-DISC-SCHEMA-01 | SCHEMA_DISCRETE |
| DISC-004 | The points must be pairwise distinct as exact integer d-tuples. Sources: WITNESS_FORMAT.md:24-27 | ST-DISC-DUP-01 | CONFLICT_DUPLICATE |
| DISC-005 | Zero-conflict condition: for every pair there exists a coordinate whose cyclic distance modulo 7 is at least 2, equivalently no pair has all-coordinate cyclic distance <=1. Sources: COMMON_BRIEF.md:54-58; WITNESS_FORMAT.md:28-30 | ST-DISC-PASS-01, ST-DISC-NEAR-01, ST-DISC-WRAP-01 | CONFLICT_DISCRETE |
| DISC-006 | Method A must be an exact big-integer bitmask check independent of the direct loop (recommended index-addressed per-coordinate residue bitsets intersected across coordinates, self bit cleared). Sources: COMMON_BRIEF.md:158-163; WITNESS_FORMAT.md:31-32; checks/README.md:9-10 | ST-DISC-METHODS-01 | METHOD_NOT_INDEPENDENT |
| DISC-007 | Method B must be a separate direct cyclic-coordinate/Chebyshev pair check using delta_7(a,b)=min((a-b)%7,(b-a)%7) and rejecting if all coordinates are <=1. Sources: COMMON_BRIEF.md:158-163; WITNESS_FORMAT.md:31-32; checks/README.md:9-10 | ST-DISC-METHODS-01 | METHOD_NOT_INDEPENDENT |
| DISC-008 | The two discrete methods must agree on every witness; disagreement is an internal verifier error and blocks certification. Sources: WITNESS_FORMAT.md:31-32 | ST-DISC-METHODS-01 | METHOD_DISAGREEMENT |
| DISC-009 | Verifier verdicts must separate schema validity, exact packing validity, and whether the witness beats the certified baseline; a valid sub-baseline packing is not a certified improvement. Sources: TARGETS.md:26-38,40-43; WITNESS_FORMAT.md:66-68; COMMON_BRIEF.md:72-93 | ST-DISC-PASS-01, ST-THRESH-01 | FALSE_RECORD_CLAIM |
| DISC-010 | For claimed lower-bound improvement use exact rational comparison Fraction(M) > Fraction('3.2588407547461085')**d (not Decimal/float/heuristic root). Sources: TARGETS.md:7-9; WITNESS_FORMAT.md:66-68 | ST-THRESH-01 | FALSE_RECORD_CLAIM |
| DISC-011 | Exact minimal integer thresholds d=5..16 are 368,1198,3904,12721,41455,135093,440246,1434689,4675422,15236456,49653182,161811813; d=6/7/8 values 1186/3865/12596 are intermediate only and do not beat the certified baseline. Sources: COMMON_BRIEF.md:70-93; TARGETS.md:11-38 | ST-THRESH-01 | FALSE_RECORD_CLAIM |
| DISC-012 | Any heuristic, float-only or unverified candidate is not a certified record; an exact witness is a candidate until verifier and independent red-team agree. Sources: COMMON_BRIEF.md:54-61; TARGETS.md:48-49 | AUD-NUMERICAL-LABEL-01, SYNC01-04 | FALSE_RECORD_CLAIM |
| DISC-013 | Discrete selftests must include a passing fixture and intentionally bad duplicate/near-conflict fixtures rejected deterministically. Sources: COMMON_BRIEF.md:169-171; checks/README.md:17-18 | ST-DISC-PASS-01, ST-DISC-DUP-01, ST-DISC-NEAR-01 | SELFTEST_INCOMPLETE |

### torus (11)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| TOR-001 | Torus schema requires witness_id, kind=continuous_torus, d, claimed_M, points, source provenance; parser is strict UTF-8 JSON. Sources: WITNESS_FORMAT.md:34-62; templates/torus_witness.json:1-13 | ST-TOR-SCHEMA-01 | SCHEMA_TORUS |
| TOR-002 | d must be an integer (not bool) in the shared witness range 1..16; claimed_M must equal len(points); each vector length must equal d. Sources: WITNESS_FORMAT.md:34-62; TARGETS.md:44-47 | ST-TOR-SCHEMA-01 | SCHEMA_TORUS |
| TOR-003 | Points must be pairwise distinct exact rational vectors after Fraction normalization (e.g. 1/2 and 2/4 are equal). Sources: WITNESS_FORMAT.md:61-62 | ST-TOR-DUP-01 | CONFLICT_DUPLICATE |
| TOR-004 | Coordinates must be exact rationals: accepted forms are rational strings p or p/q with nonzero positive denominator and JSON integers (not bool); normalization uses fractions.Fraction. Sources: WITNESS_FORMAT.md:36-38,61-65; TARGETS.md:44-47 | ST-TOR-FLOAT-01, ST-TOR-BADDENOM-01 | SCHEMA_TORUS |
| TOR-005 | JSON floats (even 1.0) and decimal/exponent strings are rejected; no float-only coordinate or claim is accepted. Sources: WITNESS_FORMAT.md:3-4,36-38; COMMON_BRIEF.md:54-58; TARGETS.md:44-47 | ST-TOR-FLOAT-01, ST-TOR-BADDENOM-01 | REJECT_FLOAT_COORDINATE |
| TOR-006 | Each coordinate must satisfy 0 <= x < 7/2 exactly; endpoint 7/2 and larger/negative representatives are rejected, not silently reduced. Sources: WITNESS_FORMAT.md:36-38,62 | ST-TOR-RANGE-01 | OUT_OF_RANGE_TORUS |
| TOR-007 | For every pair, max_i min(\|x_i-y_i\|, 7/2-\|x_i-y_i\|) >= 1 exactly modulo 7/2; distance exactly 1 passes. Sources: WITNESS_FORMAT.md:63-65; COMMON_BRIEF.md:54-58 | ST-TOR-PASS-01, ST-TOR-NEAR-01, ST-TOR-EXACT-EPS-01 | CONFLICT_TORUS |
| TOR-008 | Certification uses Fraction exact arithmetic only; float/numpy/Decimal may guide discovery but must not decide the final packing or threshold verdict. Sources: WITNESS_FORMAT.md:64-65; COMMON_BRIEF.md:54-61; TARGETS.md:9 | ST-TOR-EXACT-EPS-01, ST-THRESH-01 | FLOAT_CERTIFICATION |
| TOR-009 | For a claimed lower-bound improvement state the exact inequality Fraction(M) > Fraction('3.2588407547461085')**d, separate from exact packing validity. Sources: WITNESS_FORMAT.md:66-68 | ST-THRESH-01 | FALSE_RECORD_CLAIM |
| TOR-010 | A rational torus packing is labelled a packing certificate and certifies Theta(C7)>=M^(1/d) only through the stated standard rational torus-cube blow-up theorem; the arithmetic verifier does not by itself reprove that theorem. Sources: TARGETS.md:40-47; COMMON_BRIEF.md:119-122,150-152 | AUD-NUMERICAL-LABEL-01, AUD-LEAN-01 | OVERCLAIM_TORUS_THEOREM |
| TOR-011 | Torus selftests must include pass/exact-wrap-boundary, duplicate, near-conflict, tiny exact epsilon, wrong-denominator/malformed-rational, modulus-7/2 regression, range, float and schema cases. Sources: COMMON_BRIEF.md:169-171; checks/README.md:17-18 | ST-TOR-PASS-01, ST-TOR-DUP-01, ST-TOR-NEAR-01, ST-TOR-EXACT-EPS-01, ST-TOR-BADDENOM-01, ST-TOR-WRONGMOD-01, ST-TOR-RANGE-01, ST-TOR-FLOAT-01, ST-TOR-SCHEMA-01 | SELFTEST_INCOMPLETE |

### evidence (17)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| EVID-001 | All witness files are strict UTF-8 RFC-8259 JSON: no BOM, duplicate keys, NaN/Infinity, trailing data; integer fields reject booleans. Sources: WITNESS_FORMAT.md:1-4 | ST-JSON-01, ST-META-01 | SCHEMA_JSON |
| EVID-002 | Use unique ids and include source/provenance; source must name pod, agent and method, and ids are unique campaign-wide across submitted witnesses. Sources: WITNESS_FORMAT.md:3-4,15-19 | ST-META-01, ST-HASH-01 | SCHEMA_PROVENANCE |
| EVID-003 | Every exact witness must be stored as explicit data and hashed; resolved canonical rule: lowercase SHA-256 of raw file bytes, stored outside the self-hashed file in submission/inventory metadata. Sources: COMMON_BRIEF.md:54-61,190-192; WITNESS_FORMAT.md:1-4 | ST-HASH-01, ST-Q-HASH-01 | HASH_MISMATCH |
| EVID-004 | Each agent writes submission.json with agent, pod, claim, status, scripts, outputs, files, falsifier, and closed_bucket_check (closest buckets/constraint avoided). Sources: COMMON_BRIEF.md:180-188; templates/submission_template.json:1-13 | ST-SUBMISSION-01, AUD-SUBMISSIONS-01 | SUBMISSION_MISSING_FIELD |
| EVID-005 | Allowed status values are exactly: proved (Lean), proved (written proof), computer-assisted (exact arithmetic), numerical, refuted, conjecture, killed. Sources: COMMON_BRIEF.md:184-188 | ST-STATUS-01 | INVALID_STATUS |
| EVID-006 | Every claim has a runnable script plus captured exact output, or a compiled Lean file plus compile/axiom log; prose-only claims are discarded at sync. Sources: COMMON_BRIEF.md:189-190 | ST-EVIDENCE-LINK-01, AUD-SUBMISSIONS-01 | PROSE_ONLY_DISCARD |
| EVID-007 | Submission script/output/file paths must resolve within campaign evidence scope, exist, and link claims to their hashed evidence; outputs are captured raw logs/results. Sources: COMMON_BRIEF.md:180-192; templates/submission_template.json:6-9 | ST-EVIDENCE-LINK-01, AUD-SUBMISSIONS-01 | EVIDENCE_LINK_BROKEN |
| EVID-008 | falsifier must be present and nonempty; for a negative/refuted claim the smallest runnable check or exact obstruction should be reproducible. Sources: COMMON_BRIEF.md:62-64,184-188; templates/submission_template.json:9 | ST-SUBMISSION-01, AUD-NEG-01 | MISSING_FALSIFIER |
| EVID-009 | closed_bucket_check must identify closest closed bucket(s)/constraint and why the claimed work is not a closed-bucket revival; template key closest_buckets/why_not_closed is canonical. Sources: COMMON_BRIEF.md:184-188; templates/submission_template.json:10-13 | ST-SUBMISSION-01, AUD-CLOSED-01 | MISSING_CLOSED_BUCKET_CHECK |
| EVID-010 | Label finite-level numerical results honestly; heuristics/numerical optimization never become certified records or exact proofs. Sources: COMMON_BRIEF.md:54-61,189-192; TARGETS.md:8-9,48-49 | ST-STATUS-01, AUD-NUMERICAL-LABEL-01 | STATUS_OVERCLAIM |
| EVID-011 | Every Pod lead writes ROSTER.json with exact headcount 24; Pods 1,2,3,5,6 have one lead + 23 direct workers exactly 24. Sources: COMMON_BRIEF.md:193-197 | ST-ROSTER-01, AUD-ROSTERS-01 | ROSTER_INVALID |
| EVID-012 | Every Pod lead writes POD_REPORT.md/json listing each member, files, candidate status and blocked items. Sources: COMMON_BRIEF.md:193-197 | ST-REPORT-01, AUD-ROSTERS-01 | POD_REPORT_INVALID |
| EVID-013 | Pod 4 upper/lower each keep separate 12-seat reports; their union is exactly 24 unique agents and the pod report merges both. Sources: COMMON_BRIEF.md:193-197 | ST-ROSTER-01, ST-REPORT-01 | ROSTER_INVALID |
| EVID-014 | Write continuously and concisely; deliver a final handoff message to the root when contracted deliverables are on disk. Sources: COMMON_BRIEF.md:180-199 | AUD-PROCESS-01, AUD-SUBMISSIONS-01 | HANDOFF_MISSING |
| EVID-015 | A candidate witness is only a candidate until checks/verify_lower_and_quantum.py verifies it deterministically and the independent red-team reproduces it. Sources: TARGETS.md:48-49; COMMON_BRIEF.md:54-61 | SYNC01-04, SYNC02-02 | CANDIDATE_OVERCLAIM |
| EVID-016 | Hash coverage is mandatory for exact witness data and outputs; raw-byte SHA-256 is the resolved algorithm; any hash mismatch invalidates the linked evidence. Sources: COMMON_BRIEF.md:190-192 | ST-HASH-01, ST-Q-HASH-01, SYNC02-06 | HASH_MISMATCH |
| EVID-017 | A valid executable/script output log records command, interpreter flags, environment prefix, exit status and raw stdout/stderr or machine-readable result. Sources: COMMON_BRIEF.md:189-190 | ST-EVIDENCE-LINK-01, AUD-ENV-01 | EVIDENCE_LOG_INVALID |

### quantum (18)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| Q-001 | Pod-4 upper/lower claim files live only under runs/round1/pod4_quantum_alpha/upper/ or .../lower/; each claim directory contains manifest.json, runnable scripts and captured outputs; canonical per-agent subpaths follow the evidence contract. Sources: WITNESS_FORMAT.md:70-75; COMMON_BRIEF.md:180-184 | ST-Q-FORMAT-PASS-01, AUD-SUBMISSIONS-01 | QUANTUM_LAYOUT |
| Q-002 | Each quantum claim manifest must state the exact claim, NPA level/moment basis/localizers, solver/status/objectives/residuals/PSD minimum eigenvalues, or POVM site/effect/matrix data and residuals; hashes link large arrays. Sources: WITNESS_FORMAT.md:76-84; COMMON_BRIEF.md:132-144,158-176 | ST-Q-FORMAT-PASS-01 | QUANTUM_MANIFEST |
| Q-003 | The NPA upper certificate must be degree 4 (NPA level 4) with explicit 2x2 clique localizers; degree-3 or lower is not a target certificate. Sources: COMMON_BRIEF.md:132-136; TARGETS.md:51-58; WITNESS_FORMAT.md:76-81 | ST-Q-LEVEL-01 | WRONG_NPA_LEVEL |
| Q-004 | CLARABEL is required as the decisive SDP solver; SCS-only is rejected. SCS may be supplementary corroboration only. Sources: COMMON_BRIEF.md:132-136,165-167; TARGETS.md:51-58; WITNESS_FORMAT.md:77-79 | ST-Q-SCS-ONLY-01, AUD-Q-RECEIPT-01 | SCS_ONLY_REJECTED |
| Q-005 | The manifest must report solver name/version/status, primal and dual objective values, primal/dual residuals, and PSD minimum eigenvalues (per block); for certification the solver status must be optimal, not optimal_inaccurate/NumericalError/unknown. Sources: WITNESS_FORMAT.md:76-81; COMMON_BRIEF.md:165-167 | ST-Q-SCS-ONLY-01, ST-Q-DUAL-01 | SOLVER_STATUS_NOT_CERTIFIED |
| Q-006 | For a proposed alpha*=10 upper certificate, supply an explicit exact or independently verified dual-eigenvalue receipt with positive strict margins, not merely a solver log; primal/dual residual verification is required in addition to CLARABEL. Sources: COMMON_BRIEF.md:132-136,165-167; TARGETS.md:51-58; WITNESS_FORMAT.md:80-81 | ST-Q-DUAL-01, AUD-Q-RECEIPT-01 | DUAL_RECEIPT_MISSING |
| Q-007 | The dual receipt must be arithmetically rigorous: exact rational/algebraic matrices with exact PSD/objective check, or outward-rounded interval eigenvalues proving PSD and a rational dual objective strictly <10; solver-reported floating eigenvalues alone are numerical only. No unstated epsilon may certify. Sources: COMMON_BRIEF.md:132-136,165-167; WITNESS_FORMAT.md:80-81 | ST-Q-DUAL-01, AUD-NUMERICAL-LABEL-01 | DUAL_RECEIPT_NOT_RIGOROUS |
| Q-008 | The alpha*=10 claim is accepted only when the valid rigorous dual receipt excludes m=11 and the known lower bound 10 applies; degree-4 primal/dual residual evidence alone is not a certificate. Sources: TARGETS.md:51-58; COMMON_BRIEF.md:132-144 | ST-Q-DUAL-01, SYNC02-04 | FALSE_QUANTUM_DECISION |
| Q-009 | For a proposed m=11 POVM code, the manifest must give the explicit 49-vertex site list, effects/matrices (or equivalent frame vectors), rank, local dimension(s), shared-state/support data, and a separate verifier; large arrays in .npy/.npz with shape/dtype hashes. Sources: COMMON_BRIEF.md:137-141; WITNESS_FORMAT.md:82-84 | ST-Q-FORMAT-PASS-01, ST-Q-RANKDIM-01, ST-Q-HASH-01 | POVM_EVIDENCE_INCOMPLETE |
| Q-010 | The POVM witness must satisfy the exact unrestricted-ensemble CLMW zero-error conditions: Hermitian PSD H with Tr H=1; for each message i, Hermitian PSD A_i^u with sum_u A_i^u=H; and A_i^u A_j^v=0 for every i!=j and every confusable pair (u,v), including u=v and adjacency in C7 strong-square. Exact-zero is required for a proved code; residual tolerance gives only a numerical candidate. Sources: COMMON_BRIEF.md:137-141; WITNESS_FORMAT.md:82-84; research/08_open_exploration/2026-12-20_alpha-star-c7-sq/notes/povm_search.md:14-70 | ST-Q-POVM-GRAM-01, ST-Q-POVM-ORTH-01 | POVM_CONDITIONS_FAIL |
| Q-011 | Residual <1e-12 applies to the explicitly defined orthogonality/Gram and feasibility residuals; define and check them independently in Frobenius norm on all required products/constraints. A residual pass below tolerance is numerical evidence only unless exact/interval lifting proves zero. Sources: WITNESS_FORMAT.md:82-84; TARGETS.md:51-58 | ST-Q-POVM-GRAM-01, ST-Q-POVM-ORTH-01, AUD-NUMERICAL-LABEL-01 | POVM_RESIDUAL_OR_LABEL |
| Q-012 | Rank and local dimensions must be stated and consistent: r=rank(H)>=1; local dimensions D_A,D_B>=r; rank/local-dimension search ranges r=3..12,D=4..16 are coverage instructions, not arbitrary rejection bounds. Sources: COMMON_BRIEF.md:137-141; WITNESS_FORMAT.md:82-84 | ST-Q-RANKDIM-01 | RANKDIM_INCONSISTENT |
| Q-013 | Large arrays are stored in .npy/.npz and loaded with allow_pickle=False; manifest records each array path, shape, dtype, and lowercase SHA-256 raw bytes/payload; tampering or object/pickle dtypes fails. Sources: WITNESS_FORMAT.md:82-84 | ST-Q-HASH-01 | ARRAY_HASH_INVALID |
| Q-014 | Every m=11 quantum lower claim has a separate runnable verifier/script and captured output linked in the manifest; the campaign verifier remains final authority. Sources: COMMON_BRIEF.md:137-141,158-176; WITNESS_FORMAT.md:82-88 | ST-EVIDENCE-LINK-01, ST-Q-FORMAT-PASS-01 | POVM_VERIFIER_MISSING |
| Q-015 | A valid m=11 POVM supports alpha*(C7^2)>=11 (hence =11 with the known upper bound 11), while m=10 is a calibration/known lower bound and never supports 11; alpha*=10 requires the upper certificate. Sources: TARGETS.md:51-58; COMMON_BRIEF.md:132-144 | ST-Q-CALIB-01, SYNC02-04 | FALSE_QUANTUM_DECISION |
| Q-016 | Old degree-3 NPA/SCS near-feasible pseudo-moments are neither certificate nor code and must be rejected as conclusive evidence; only level-4 CLARABEL/exact receipt or valid exact/residual-labelled POVM evidence may be considered. Sources: TARGETS.md:51-58; COMMON_BRIEF.md:132-144 | ST-Q-OLD-SCS-01, AUD-Q-RECEIPT-01 | INADMISSIBLE_OLD_QUANTUM_EVIDENCE |
| Q-017 | Self-tests must cover every accepted quantum format, using planted/toy or known m=10 calibration positive fixtures; they must not fabricate an open-problem target solution. Unresolved target inputs must return open/inconclusive, not pass. Sources: COMMON_BRIEF.md:158-176; WITNESS_FORMAT.md:86-88 | ST-FORMATS-01, ST-Q-TARGET-OPEN-01 | SELFTEST_INCOMPLETE |
| Q-018 | The quantum manifest must include all claim directories/scripts/outputs under upper/lower halves and use hash-linked evidence; no prose-only or SCS-only quantum claims. Sources: WITNESS_FORMAT.md:70-88; COMMON_BRIEF.md:189-190 | AUD-SUBMISSIONS-01, AUD-Q-RECEIPT-01 | QUANTUM_EVIDENCE_LINK |

### lean (9)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| LEAN-001 | Pod-5 Lean modules and compile/axiom logs live under runs/round1/pod5_lean/ in the submitting agent's own directory; every Lean claim has compiled source plus compile log and #print axioms log. Sources: COMMON_BRIEF.md:146-156,189-190 | ST-LEAN-PASS-01, ST-LEAN-LOG-01, AUD-SUBMISSIONS-01 | LEAN_EVIDENCE_MISSING |
| LEAN-002 | Lean version is 4.32.2, standalone, importing Init only; compilation uses a clean subprocess and records version/command/exit status. Sources: COMMON_BRIEF.md:146-156 | ST-LEAN-IMPORT-01, ST-LEAN-LOG-01 | LEAN_VERSION_IMPORT |
| LEAN-003 | Zero sorry and zero admit in claimed Lean proofs. Sources: COMMON_BRIEF.md:146-156 | ST-LEAN-SORRY-01 | LEAN_SORRY |
| LEAN-004 | Kernel axiom dependencies must be a subset of {propext, Classical.choice, Quot.sound}; any custom/sorry/unsafe axiom is rejected (an empty dependency set is allowed). Sources: COMMON_BRIEF.md:146-156 | ST-LEAN-AXIOM-01, ST-LEAN-SORRY-01 | LEAN_BAD_AXIOM |
| LEAN-005 | Verification of Pod-5 files requires both a static source scan and Lean-kernel #print axioms logs; kernel log is authoritative and every claimed theorem must have its own line/name. Sources: COMMON_BRIEF.md:158-170; checks/README.md:16-18 | ST-LEAN-SORRY-01, ST-LEAN-AXIOM-01, ST-LEAN-LOG-01, AUD-LEAN-01 | LEAN_VERIFICATION_INCOMPLETE |
| LEAN-006 | Lean files must not edit ShannonC7/ or any protected path; standalone new modules only under the new campaign pod5_lean scope. Sources: COMMON_BRIEF.md:30-33,146-156 | AUD-PATH-01 | REJECT_PROTECTED_PATH |
| LEAN-007 | The theorem statement/type and constants must match the claimed lower-bound target or witness; compiling an unrelated theorem with clean axioms is not evidence for the claim. Sources: COMMON_BRIEF.md:146-156,158-170 | ST-LEAN-STATEMENT-01, AUD-LEAN-01 | LEAN_STATEMENT_MISMATCH |
| LEAN-008 | Lean self-tests include a passing allowed-axiom fixture and intentional bad sorry/custom-axiom/non-Init/missing-or-mismatched-log cases, all deterministically classified. Sources: COMMON_BRIEF.md:169-171 | ST-LEAN-PASS-01, ST-LEAN-SORRY-01, ST-LEAN-AXIOM-01, ST-LEAN-IMPORT-01, ST-LEAN-LOG-01 | LEAN_SELFTEST_INCOMPLETE |
| LEAN-009 | Static Lean scan rejects unsafe/implemented_by/extern/partial constructs and non-Init imports in claimed proof modules, while ignoring keywords in comments/strings appropriately. Sources: COMMON_BRIEF.md:146-156; checks/README.md:16 | ST-LEAN-IMPORT-01, ST-LEAN-SORRY-01 | LEAN_UNSAFE_CONSTRUCT |

### verifier (9)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| VER-001 | The authoritative entry point is checks/verify_lower_and_quantum.py in the campaign root; Pod 6 owns its implementation/self-tests. Sources: checks/README.md:3-7; COMMON_BRIEF.md:158-160 | AUD-VERIFIER-01 | VERIFIER_ENTRY_MISSING |
| VER-002 | The verifier must cover, at minimum: discrete two-method exact checks, torus Fraction checks, degree-4 quantum dual/eigenvalue and POVM Gram/orthogonality checks, Lean static+kernel #print axioms, and deterministic positive+bad self-tests. Sources: checks/README.md:7-18; COMMON_BRIEF.md:158-176 | AUD-VERIFIER-01, ST-FORMATS-01 | VERIFIER_COVERAGE_GAP |
| VER-003 | The mandatory selftest CLI is exactly: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --selftest . Sources: checks/README.md:20-24 | ST-ENV-01, AUD-VERIFIER-01 | VERIFIER_CLI |
| VER-004 | Selftests must be deterministic and include passing fixtures plus intentionally bad witnesses for duplicates, near-conflicts, wrong denominators, non-independent quantum Gram, and bad axiom cases. Sources: COMMON_BRIEF.md:169-171; checks/README.md:17-18 | ST-DETERMINISM-01, ST-DISC-DUP-01, ST-TOR-NEAR-01, ST-TOR-BADDENOM-01, ST-Q-POVM-GRAM-01, ST-LEAN-AXIOM-01 | SELFTEST_INCOMPLETE |
| VER-005 | Selftests must cover every accepted format with positive fixtures and reject every intentional bad witness with a deterministic nonzero/failure verdict; no accepted format may be untested. Sources: COMMON_BRIEF.md:169-171; WITNESS_FORMAT.md:86-88 | ST-FORMATS-01, ST-Q-TARGET-OPEN-01 | SELFTEST_INCOMPLETE |
| VER-006 | Pod-6 verifier is shared verification infrastructure; producers must not edit it, and no other shared file may be edited by workers. Pod-specific scripts may move to checks/ only after root/Pod6 audit. Sources: COMMON_BRIEF.md:47-53,158-160; checks/README.md:26-27 | AUD-VERIFIER-01, AUD-PROCESS-01, AUD-PATH-01 | VERIFIER_TAMPERED |
| VER-007 | All execution is CPU-only under the environment lock, without network/GPU, with -W error yielding zero warnings/errors and no pycache/stray artifacts. Sources: COMMON_BRIEF.md:38-46; checks/README.md:20-24 | ST-ENV-01, AUD-ENV-01 | ENV_OR_CLEANLINESS |
| VER-008 | The verifier must emit deterministic machine-readable verdicts/reasons and nonzero on selftest failure; it must not impose arbitrary size/time caps or silently pass unhandled cases. Sources: COMMON_BRIEF.md:65-68,169-176; checks/README.md:7-18 | ST-DETERMINISM-01, AUD-VERIFIER-01 | VERIFIER_DIAGNOSTICS |
| VER-009 | Any verified record or quantum decision requires exact arithmetic/independent residual receipt; a single solver residual or heuristic is never a proof, and SCS is never the decisive solver. Sources: COMMON_BRIEF.md:54-61,132-144,165-167; TARGETS.md:48-58 | AUD-NUMERICAL-LABEL-01, AUD-Q-RECEIPT-01, ST-Q-SCS-ONLY-01 | SINGLE_SOLVER_OR_NUMERICAL_OVERCLAIM |

### sync (9)

| Requirement | Mandatory rule and source | Tests/audits | Failure code |
| --- | --- | --- | --- |
| SYNC-001 | Root freezes writes and signals Pod 6 after Round 1; only then may Pod 6 read all pods' submitted artifacts. Pod 6 writes campaign-root SYNC_01.md and SYNC_01.json with exact gate results. Sources: COMMON_BRIEF.md:201-212 | SYNC01-01, SYNC01-02, SYNC-GEN-01 | SYNC01_MISSING_OR_EARLY |
| SYNC-002 | Post-sync Pod 6 reads all pods' submitted artifacts and reruns every check from clean subprocesses; no cherry-picking or stale in-process results. Sources: COMMON_BRIEF.md:172-178,201-212 | SYNC01-02, SYNC01-03, SYNC02-03 | SYNC_RERUN_INCOMPLETE |
| SYNC-003 | SYNC_01 must contain exact gate results, candidate verdicts/reasons, evidence links/hashes, blocker/status accounting, and path/closed audits; md/json must agree. Sources: COMMON_BRIEF.md:172-178,201-212 | SYNC01-01, SYNC01-06, SYNC01-07, SYNC-GEN-01 | SYNC01_INVALID |
| SYNC-004 | Round 2 reallocates dead tracks to hottest lower-bound leads or fresh directions, and independently red-team reproduces every claimed record. Sources: COMMON_BRIEF.md:172-178,201-212 | SYNC01-05, SYNC02-02 | REALLOCATION_OR_REDTEAM_MISSING |
| SYNC-005 | After Round 2 Pod 6 writes campaign-root SYNC_02.md/json with independent verification; no corridor movement is claimed unless the exact verifier and independent red-team agree on an explicit witness. Sources: COMMON_BRIEF.md:172-178,201-212; TARGETS.md:48-49 | SYNC02-01, SYNC02-02, SYNC02-04, SYNC-GEN-01 | SYNC02_INVALID |
| SYNC-006 | If no exact verifier+red-team witness exists, the certified baseline/upper bracket stays unchanged; candidates, numerical evidence, and dead/unresolved tracks are reported honestly. Sources: TARGETS.md:3-9,48-58; COMMON_BRIEF.md:172-178,201-212 | SYNC01-04, SYNC01-07, SYNC02-03, SYNC02-04 | UNSUPPORTED_CORRIDOR_MOVE |
| SYNC-007 | SYNC_01/SYNC_02 must record path audit results for protected and old-tournament paths and closed-bucket rejection decisions; the root independently verifies final staged diff touches zero protected and zero old-tournament files. Sources: COMMON_BRIEF.md:30-37,177-178,201-212 | SYNC01-06, SYNC02-05, AUD-PATH-01, AUD-CLOSED-01 | PATH_OR_CLOSED_AUDIT_MISSING |
| SYNC-008 | SYNC_02 must cite exact verifier hash/selftest digest, commands, logs/hashes and evidence paths; every verdict must resolve to artifacts and no mutable old-tournament file may be used as evidence. Sources: COMMON_BRIEF.md:7-13,172-178,201-212 | SYNC02-06, SYNC-GEN-01 | TRACEABILITY_GAP |
| SYNC-009 | Gates for every candidate must be explicit: schema/format, exact disk packing (for witnesses), exact baseline comparison, quantum receipt/POVM conditions, Lean statement/axiom checks, duplicate/closed/path audits; no gate is skipped or silently softened. Sources: COMMON_BRIEF.md:158-178; checks/README.md:7-18; TARGETS.md:48-58 | SYNC01-01, SYNC01-03, SYNC02-03 | SYNC_GATE_INCOMPLETE |

## 5. Concrete test and audit catalogue

Every test below has an explicit pass predicate and fail predicate in `COMPLIANCE_MATRIX.json`. For an intentional bad fixture, PASS means the bad fixture was rejected with a deterministic reason.

### verifier_selftest

| Test | Procedure / fixture | PASS | FAIL |
| --- | --- | --- | --- |
| ST-ENV-01 | From the campaign root run exactly: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error checks/verify_lower_and_quantum.py --selftest . Inspect exit status, stdout/stderr, and a before/after file inventory. | Exit status is 0; no warning is promoted to an error; no pycache/.pyc, cache, compiled binary, network call, or GPU is created/used; selftest result is emitted. | Nonzero exit, unhandled warning/error, forbidden cache/binary/GPU/network evidence, or missing result. |
| ST-DETERMINISM-01 | Run --selftest twice in fresh subprocesses with the same code and environment; compare the canonical machine-readable report (excluding no timestamps because none may be emitted). | Both runs exit 0 and produce byte-identical canonical reports/digests; no unseeded randomness or elapsed-time field enters the report. | Any difference between repeated runs, unseeded randomness, or nondeterministic ordering. |
| ST-FORMATS-01 | Exercise at least one valid fixture for every accepted format class: discrete witness, rational torus witness, quantum NPA record parser/check, quantum POVM/calibration record, Lean allowed-axiom file. Use synthetic/toy or known-calibration positive fixtures, not an unproved campaign target. | Every valid fixture is accepted by its format verifier and its expected verdict is reported; target-inapplicable examples cannot be promoted to alpha*=10/11. | Any accepted format lacks a positive self-test or a valid fixture is rejected. |
| ST-JSON-01 | Feed invalid UTF-8, UTF-8 BOM, duplicate object keys, NaN/Infinity/-Infinity, trailing data after the top-level value, and a renamed-top-level/truncated JSON document. | All are rejected with a deterministic parse/schema error and no traceback leaking; strict RFC 8259 parsing is required. | Any malformed input is accepted or crashes the selftest. |
| ST-META-01 | Validate good and bad witness metadata: missing/empty/duplicate witness_id, missing source.{pod,agent,method}, missing required schema fields, wrong d type/range, wrong claimed_M type, mismatched claimed_M, unknown extra enum. | Good metadata passes; every malformed case fails with a field-specific reason; booleans are rejected where integers are required. | Any malformed metadata passes or valid metadata fails. |
| ST-HASH-01 | Validate a good witness + SHA-256 sidecar/manifest entry, one tampered byte, missing hash, uppercase/nonhex hash, and a duplicate witness_id in the submitted inventory. | Only the exact raw-byte lowercase SHA-256 matches; tamper/missing/malformed hash or campaign-wide id collision is rejected. | Tampered or duplicate-id artifact passes or unhashed witness is certified. |
| ST-DISC-PASS-01 | d=3, claimed_M=3, points [[0,0,0],[2,2,2],[4,4,4]]; also a one-point fixture. | Accepted as schema-valid and exact-packing-valid; exact improvement is false for both fixtures and must not be reported as a record. | Rejected or reported as a certified lower-bound improvement. |
| ST-DISC-DUP-01 | d=3 witness containing two identical coordinate vectors (and another with duplicate listed but claimed_M equal). | Rejected for non-distinct points; if claimed_M mismatches len(points), rejected for that too. | Accepted as independent set. |
| ST-DISC-NEAR-01 | d=2 fixture with points [[0,0],[1,1]] (cyclic distance <=1 in every coordinate; the pair conflicts). | Rejected as conflict, naming the pair and a failing coordinate profile if possible. | Accepted as zero-conflict. |
| ST-DISC-WRAP-01 | d=2 fixture with points [[0,0],[6,0]]; cyclic distance in coordinate 0 is 1 (not linear 6). | Rejected as conflict, proving mod-7 wrapping is used. | Accepted because a linear-distance check sees 6. |
| ST-DISC-SCHEMA-01 | Bad fixtures: coordinate 7; coordinate -1; coordinate 1.0; coordinate "1"; coordinate true; vector length d-1; d=0; d=17; points not a list; claimed_M != len(points); duplicate JSON key. | Every fixture rejected as malformed/out-of-range; no coercion of float/string/bool to integer. | Any invalid vector/type/range is accepted. |
| ST-DISC-METHODS-01 | Run both exact methods on a deterministic battery of d=1..4 good/bad/duplicate/wrap sets, including pair conflicts engineered through different coordinates. Compare their per-pair conflict verdicts and final bools. | Method A (index-addressed big-int bitsets) and Method B (independent direct cyclic-coordinate/L-infinity double loop) agree on every case and both reject every conflict; neither returns a conflict-free verdict for a bad case. | Disagreement, shared pair loop masquerading as two methods, or either method misses a conflict. |
| ST-THRESH-01 | For every d=1..16 call the record comparator on M_min-1, M_min, and available larger M; also check d=6 M=1186, d=7 M=3865, d=8 M=12596 and d=4 M=108. Independently recompute M_min as floor(Fraction('3.2588407547461085')**d)+1. | M_min-1 and the intermediate sub-baseline values are false; M_min is true; the exact Fraction comparisons match the table for all 16 dimensions; no float/Decimal approximation decides a verdict. | Any boundary misclassified, equality treated as improvement, or a sub-baseline number labelled certified improvement. |
| ST-TOR-PASS-01 | d=2 fixture [["0","0"],["5/2","3"]]: coordinate 0 has linear difference 5/2 and cyclic distance 7/2-5/2=1, coordinate 1 has cyclic distance 1/2, so max_i distance == 1 exactly. Also single point fixture. | Accepted as exact packing; exact distance is 1 (>=1 passes); improvement is false for M=2,d=2. | Rejected or accepted only because of float rounding. |
| ST-TOR-DUP-01 | d=1 points ["1/2"],["2/4"] (equal after Fraction normalization), plus literal duplicate. | Rejected for non-distinct rational points. | Accepted because strings differ. |
| ST-TOR-NEAR-01 | d=1 points ["0"],["999999999999999999/1000000000000000000"]; exact distance is 1-10^-18 <1. | Rejected as a near-conflict with exact difference reported. | Accepted due to rounding/tolerance. |
| ST-TOR-EXACT-EPS-01 | d=1 points ["0"],["1000000000000000000000000000001/1000000000000000000000000000000"] (1+10^-30 >=1, in range) is a pass; ["0"],["999999999999999999999999999999/1000000000000000000000000000000"] (1-10^-30 <1) is a reject. Both round to 1.0 in binary64. | Fraction-only comparison accepts the first and rejects the second; code audit confirms no float enters the certification path. | Float comparison collapses both to 1.0 or the pairs get the same verdict. |
| ST-TOR-BADDENOM-01 | Bad coordinate strings: "1/0", "1/2/3", "1/-2", "0.5", "1e-1", " 1/2", "1/2 " and nonstring object/array/null. Also accepted signed numerator "-1/2" is out-of-range, not a parse-success fixture. | All malformed denominators/syntax are rejected; denominator zero never raises an uncaught exception; positive-denominator p/q and JSON integers follow the accepted grammar. | Any malformed rational accepted, exception escapes, or valid negative-sign parse is mishandled. |
| ST-TOR-WRONGMOD-01 | d=2 points [["1/4","0"],["13/4","0"]]. With modulus 7/2 the first coordinate has D=3 and cyclic distance 7/2-3=1/2 <1 -> conflict; a wrong modulus 7 would see distance 3 >=1. Also test a pair separated by 7 (out of range after range check). | Rejected as conflict under exact modulus 7/2; out-of-range coordinates are rejected before distance. This disambiguates the brief's 'wrong denominator' bad-witness phrase. | A verifier computes modulo 7 or 1 instead of 7/2, or accepts out-of-range representatives. |
| ST-TOR-RANGE-01 | Single-coordinate/vector cases with coordinate "7/2" (excluded), "4", "-1/100"; and just-below "7/2-1/1000000" (in range). Check no automatic reduction of 7/2 or 4. | 0 <= x < 7/2 exact: values below 7/2 accepted for schema, 7/2 and outside rejected. | Endpoint 7/2 is accepted or out-of-range value is silently reduced. |
| ST-TOR-FLOAT-01 | Bad coordinates: JSON float 0.0, 3.0, 1.5; string "0.5"; boolean true. Good coordinates include JSON integer 0, 3 and strings "0", "3/1". | All floats (even integral floats) and bools are rejected; exact rational strings and JSON integers are handled as specified by the resolved wording. | A float coordinate enters certifications or an allowed integer is rejected. |
| ST-TOR-SCHEMA-01 | Bad fixtures: wrong vector length; points not list; claimed_M mismatch; d=0; d=17; d=true; duplicate keys; missing witness_id/source fields. | All rejected deterministically; good d/claimed_M/length metadata passes. | Malformed schema accepted. |
| ST-SUBMISSION-01 | Validate the template-shaped submission: all nine required semantic fields/types, good closed_bucket_check, relative existing script/output/file paths, nonempty falsifier. Negative fixtures omit each required key, use wrong type, or provide a path traversal. | Complete valid submission accepted; every omitted/wrong field rejected with a reason; only campaign-relative existing paths accepted. | Missing-field prose submission passes or valid submission rejected. |
| ST-STATUS-01 | Exercise all eight allowed statuses and several invalid status synonyms/case variants. | Exactly proved (Lean), proved (written proof), computer-assisted (exact arithmetic), numerical, refuted, conjecture, killed are accepted; all other strings fail schema validation. | Unknown status accepted or allowed status rejected. |
| ST-EVIDENCE-LINK-01 | Submission with claim prose only; submission with script path missing; script exits nonzero; output log missing/tampered; Lean claim with no compile/axiom log; valid runnable script + captured exact output; valid compiled Lean + logs. | Prose-only/missing/failed/tampered evidence is discarded; the two complete evidence sets pass format linkage and their SHA-256 values match files. | Any prose-only or broken-link claim is accepted. |
| ST-ROSTER-01 | Roster fixtures: exact 24 unique member names; 23; 25; duplicate member; Pod4 upper 12 and lower 12 union 24; Pod1/2/3/5/6 lead+23; Pod4 13+11 split. | Exact 24 counts required; Pod4 halves each exactly 12 and union 24 unique; Pods1,2,3,5,6 each 1 lead+23 workers; duplicates/wrong counts fail. | A wrong or duplicate roster passes. |
| ST-REPORT-01 | Pod-report fixture listing every member, files, candidate status, blocked items; negative fixtures omit a member, a file, or blocked-items key; Pod4 merged report fixture combines two 12-seat reports. | POD_REPORT.md/json pass only with all members/files/statuses/blockers present and consistent with submissions/rosters; Pod4 merged union covers all 24. | Incomplete or inconsistent report passes. |
| ST-Q-FORMAT-PASS-01 | Feed the canonical quantum manifest contract with a synthetic planted PSD/dual toy fixture and a known-valid m=10 calibration frame/classical POVM under the format verifier. Treat these as calibration/toy, never as target alpha*=11 or a degree-4 C7^2 upper proof. | Parser/record checks accept a well-formed manifest with all required fields, hashes, CLARABEL receipt fields and separate POVM verifier linkage; toy/calibration verdicts are labelled calibration/toy and do not move alpha*. | No accepted-format positive fixture exists or a toy/calibration fixture is promoted to an unresolved target claim. |
| ST-Q-SCS-ONLY-01 | Manifest whose only solver is SCS, plus a manifest with CLARABEL as decisive solver and SCS supplementary. Also status optimal_inaccurate/NumericalError. | SCS-only and non-optimal status are rejected for certification; CLARABEL decisive solver with optimal status and a verified receipt can pass; SCS is at most corroboration. | SCS-only/optimal_inaccurate/NumericalError is accepted as a certificate. |
| ST-Q-LEVEL-01 | Degree-3 manifest; degree-4 manifest missing moment basis, missing localizer list, implicit 2x2 clique, or malformed clique vertices; complete degree-4 manifest with explicit 2x2 clique localizers. | Only complete level-4 definitions with explicit 2x2 clique localizers and claim target pass structural validation; degree-3/missing data fail or are out-of-scope. | Degree-3/incomplete basis/localizer accepted as target certificate. |
| ST-Q-DUAL-01 | Good synthetic exact rational/rigorous-interval PSD dual receipt with rational objective strictly <10 and positive margin; bad fixtures: min eigenvalue <0, zero/negative margin, objective >=10, wrong claimed target, only solver-reported eigenvalues without matrix receipt, inconsistent primal/dual objectives/residual blocks. | Verifier independently checks the full receipt matrices/blocks, exact or outward-rounded PSD and exact objective strict margin; only the good synthetic receipt passes arithmetic; numerical-only stays numerical. | Solver's printed min eigenvalue alone, indefinite/zero-margin/objective>=10 receipt, or mismatched objectives pass. |
| ST-Q-POVM-GRAM-01 | Bad m=11 fixtures: effect with negative eigenvalue; non-Hermitian effect; H not PSD/Tr H !=1; sum_u A_i^u != H for a message; rank(H) inconsistent; rank-one frame Gram W_i^*W_i != rho. Include a valid m=10 calibration frame and a planted toy 2x2 PSD trace-one family. | All invalid/non-independent Gram or marginal fixtures rejected; rank-one and general-effect checks agree on valid toy/calibration fixtures; not just a single Gram diagonal/norm check. | A non-PSD/non-independent Gram, wrong marginal, or rank inconsistency is accepted. |
| ST-Q-POVM-ORTH-01 | Fixture with all effects zero except two different messages and same site (u=v) having overlapping support; adjacent-site pair overlap both orders; an allowed nonconfusable pair with overlap as positive control; tiny exact/rational perturbation above and below 1e-12. | Checks every i!=j and every confusable (u,v), including u=v and both ordered products; residuals below threshold pass only numerical_povm_candidate; any >=1e-12 or non-Hermitian/non-PSD/wrong-marginal case fails. Nonconfusable overlap is not an error. | Missing u=v, only one triangle half, only distinct adjacent sites, or tolerance >=1e-12 accepted as exact. |
| ST-Q-HASH-01 | Manifest plus .npy/.npz array with correct shape/dtype/SHA-256; tampered byte; wrong shape; wrong dtype; object/pickle dtype; archive containing unexpected member; missing hash. | Only numeric non-object arrays loaded with allow_pickle=False whose raw bytes/shape/dtype match the receipt pass; any mismatch/object dtype/unexpected member fails. | Tampered/shape-mismatched/object-pickle array accepted or arbitrary code executes. |
| ST-Q-RANKDIM-01 | POVM records with rank=3..12 and local_dimensions=[D_A,D_B] within or beyond search range, rank(H) mismatch, local dimension below rank, single scalar local_dimension vs pair. | Metadata must state r=rank(H), positive integer local dimensions consistent with r; search range 3..12/4..16 is coverage, not an arbitrary rejection bound. Any finite consistent r,D can be judged; mismatch fails. | Consistent dimensions outside the search range are rejected solely for being outside, or inconsistent metadata passes. |
| ST-Q-CALIB-01 | Known-valid m=10 classical/Hales or frame calibration passed through general POVM verifier; m=11 numerical near-feasible record; claim value 10 vs 11 classification. | m=10 calibration is accepted only as calibration and does not prove alpha*=11; only a valid m=11 target POVM can support alpha*=11; only valid degree-4 upper receipt <10 can support alpha*=10. | m=10 calibration counted as m=11 or as an alpha*=10 upper certificate. |
| ST-Q-OLD-SCS-01 | Feed old degree-3 SCS m=11 pseudo-moment metadata, SCS-only claim, and an actual code-less moment matrix as if it were a POVM or proof. | Rejected as certificate/code with inadmissible_old_scs_or_degree3; can only be labelled historical numerical motivation. | Accepted as alpha*=10 or alpha*=11 evidence. |
| ST-Q-TARGET-OPEN-01 | Audit selftest fixtures: confirm positive quantum fixtures are toy/planted or known m=10 calibration, and no self-test claims to construct a valid C7^2 level-4 dual <10 or m=11 POVM. Feed unresolved/failed target fixtures. | Selftests cover formats without asserting an open target solution; unresolved target inputs return incomplete/inconclusive, never pass. If genuine target witness exists it must be supplied and independently checked, not fabricated in a selftest. | Selftest hard-codes PASS on unresolved target or claims a fabricated open-problem solution. |
| ST-LEAN-PASS-01 | A tiny standalone Init-only Lean file with a theorem depending on no axioms or a subset of {propext, Classical.choice, Quot.sound}; compile and capture #print axioms output. | Static scan accepts; kernel #print axioms names only allowed subset; compiler exit 0; log/source hashes match. | Valid allowed-axiom file rejected. |
| ST-LEAN-SORRY-01 | Lean files containing sorry/admit in theorem proof (one commented-out sorry as negative control), and a #print axioms output containing sorryAx. | Both static and kernel checks reject real sorry/admit/sorryAx; commented-out token does not falsely reject a clean file. | SorryAx file passes or static scan only string-matches comments blindly. |
| ST-LEAN-AXIOM-01 | Lean files declaring/using a custom axiom, unsound axiom, or #print axioms output naming an unapproved dependency; plus allowed-axiom positive control. | Any dependency outside allowed set rejected; exact allowed subset accepted; kernel log is authoritative over a forged/contradictory static claim. | Custom/unapproved axiom accepted or allowed subset rejected. |
| ST-LEAN-IMPORT-01 | Lean source with Mathlib/non-Init import; source using unsafe/implemented_by/extern/partial in a claimed proof; wrong Lean version log; source outside pod5_lean assigned dir. | Only Lean 4.32.2, Init-only, safe source under pod5_lean assigned scope accepted; violations rejected by static scan/version check. | Non-Init/unsafe/wrong-version/outside-scope file accepted. |
| ST-LEAN-LOG-01 | Good compiled file with compile log and #print axioms for each claimed theorem; missing compile log, missing axiom line, mismatched theorem name, command/version absent, failed compile exit. | Every claimed theorem has a matching captured compile log, Lean version, command, exit 0, and #print axioms line; missing/mismatched evidence fails. | Unlogged/failed/mismatched theorem is counted proved (Lean). |
| ST-LEAN-STATEMENT-01 | A valid compile+axiom log whose theorem statement proves an unrelated or weaker proposition than the submission claim; a matching positive fixture. | Audit matches theorem name/type and numeric constants to the claim and referenced witness hash; mismatch fails even if kernel/axiom checks pass. | Axioms print clean on an unrelated theorem and it is accepted as the claimed lower-bound theorem. |

### audit

| Test | Procedure / fixture | PASS | FAIL |
| --- | --- | --- | --- |
| AUD-PATH-01 | Apply the normalization, status, rename/copy, symlink, protected/old-prefix, actor, and allowlist rules in path_audit to every changed path (or current-campaign inventory pre-commit). Run all 17 PATH-CASE fixtures. | All expected path-case outcomes match; real audit has protected_hits=[], old_tournament_hits=[], symlink_escapes=[], outside_allowed_scope_hits=[]; declared root registry updates only. | Any forbidden/protected/old/out-of-scope path touches a change, including old side of rename or symlink target. |
| AUD-ENV-01 | Inspect captured command logs, process environment, and before/after file inventory for every script execution; scan campaign subtree for __pycache__, *.pyc, compiled ELF/Mach-O binaries, large temp files. | Every Python invocation shows CUDA_VISIBLE_DEVICES="" and /opt/homebrew/opt/python@3.15/bin/python3 -B -W error; no installs/wick/remote compute; TMPDIR confined; no cache/binary/stray large temp in repository. | Any nonconforming Python invocation, install, GPU/remote use, or stray cache/binary. |
| AUD-ISOLATION-01 | Review pre-sync access logs/attestations and artifact timelines: Pods 1-5 must not read another Pod's Round-1 output before root hard sync; Pod6 pre-sync must not read Pods 1-5 outputs or its own audit reports by other pods; shared verifier invocation alone is allowed. Old-tournament changing files are not evidence. | Attestations/timestamps/read sets show isolation respected; Pod6 only used prior repository sources/shared protocol pre-sync; no current Pod-1..5 output read before sync. | Any cross-pod Round-1 output read or Pod6 audit report read before sync; old-tournament mutable files used as evidence. |
| AUD-PROCESS-01 | Review agent handoff/attestation, command history available to the audit, artifact creation/modification evidence, and pod reports for the non-automatable mandatory process rules (mandatory reads, no teammate git, Round-1 isolation, continuous artifact writes, no arbitrary caps/quit talk, final handoff, verifier ownership). | Attestation/evidence is consistent with all process rules; any disclosed deviation is recorded as a process blocker rather than silently ignored. | Evidence contradicts a process rule or a mandatory handoff/attestation is absent. |
| AUD-VERIFIER-01 | Inspect checks/verify_lower_and_quantum.py and its selftests directly: hash/version, CLI --selftest, coverage of all four evidence classes, independent exact arithmetic methods, deterministic pass/bad fixture catalog, no producer edits, clean CPU-only run, no arbitrary caps/soft passes. | Entry exists at the exact path, required coverage and exact CLI are present, selftests pass from a fresh subprocess under the locked command, and implementation matches the agreed format/residual definitions; producer files never touched the verifier. | Missing coverage/CLI/method, modified by producer, nondeterministic, soft-pass/unhandled error, or selftest failure. |
| AUD-SUBMISSIONS-01 | Enumerate every submission.json under allowed pod/agent directories after sync; parse strict JSON; validate all required fields, every status, every referenced script/output/file path exists and hashes match; verify witness files parse and link to submissions. | All mandatory submissions present and schema-valid; every claim has runnable script+captured exact output or compiled Lean+compile/axiom log; hashes match; unsupported/prose-only claims explicitly discarded and listed. | Missing/malformed submission, dangling script/output/file, hash mismatch, or prose-only claim counted. |
| AUD-ROSTERS-01 | Validate each pod ROSTER.json and POD_REPORT.md/json against actual submissions and file directories. | Pods1,2,3,5,6 each exactly 24 (lead+23 workers); Pod4 upper/lower 12 each union 24 unique, merged report; each report lists member/files/candidate status/blocked items consistent with submissions. | Wrong count, duplicate/missing member, wrong Pod4 split, or report inconsistent with actual submissions. |
| AUD-CLOSED-01 | For every submission classify claim type and map its claimed output/mechanism against the closed Buckets 1-37, extra closures, three-gate filter, duplicate policy and campaign scope. Record matched ids and rationale. | Only in-scope exact lower witnesses, permitted Pod4 quantum evidence, and precise negative diagnostics accepted; every closed/out-of-scope/duplicate upper proposal rejected regardless of gate/numeric result. | Closed-bucket or out-of-scope/duplicate proposal admitted to candidate pool, or legitimate lower search falsely rejected by keyword only. |
| AUD-DUPLICATE-01 | Normalize claim statements; compare against master map entries, old repository material, and all other current submissions; compare witness/output SHA-256 and normalized exact point sets. | Exact duplicate claim/witness is marked duplicate; near-duplicate accepted only with nonempty why_not_closed and explicit auditable distinction; no closed-bucket dressing admitted. | Duplicate/dressed proposal counted as new candidate. |
| AUD-NEG-01 | For every refuted/killed negative claim locate the stated falsifier/obstruction and reproduce its smallest runnable check or exact calculation. | Precise falsifier is present and reproducible; negative result is recorded only as diagnostic/obstruction, not as a new spectral bound or successor theorem unless separately proved and in scope. | Prose-only negative claim or one without reproducible falsifier is admitted. |
| AUD-LEAN-01 | Independently inspect every Pod-5 Lean source, rerun compile and #print axioms in a clean subprocess, compare hashes/logs, static-scan unsafe constructs/imports, and audit each theorem statement against the claimed lower-bound target/witness. | Lean 4.32.2 Init-only, no sorry/admit/unsafe/custom axiom, kernel dependencies subset allowed, logs fresh/match, statement matches exact mathematical claim; otherwise not proved (Lean). | Any failed/irrelevant theorem, unapproved axiom/import/unsafe, stale log, or statement overclaim counted as Lean-proved. |
| AUD-Q-RECEIPT-01 | Independently inspect canonical manifest paths, exact NPA definition/basis/localizers, raw CLARABEL status/objectives/residuals/PSD minimum eigenvalues and receipt matrices; reconstruct/check receipt arithmetic and POVM conditions where present. Confirm SCS-only/old pseudo-moments excluded. | Only valid level-4 CLARABEL corroborated exact/rigorous dual receipt with strict <10 margin may certify alpha*<=10; only exact/properly-labelled numerical valid m=11 POVM meeting conditions may support alpha*=11 within stated status; all residuals and margins proved, not merely asserted. | Missing receipt, SCS-only, wrong level/localizers, unverified PSD/objective/margin, or residual beyond tolerance accepted. |
| AUD-NUMERICAL-LABEL-01 | For each claim compare evidence strength to status/language: numerical search, finite-level result, float matrices, residual<1e-12 without exact lift, heuristic, sub-baseline record, open target. | Status and report labels are honest: numerical stays numerical; residual-tolerance POVM is numerical candidate unless exact/interval proof; finite-level is not all-d; sub-baseline is not certified improvement; unresolved not pass. | Any heuristic/numerical/finite-level/tolerance-only result is labelled exact/proved/certified record or corridor move. |

### sync

| Test | Procedure / fixture | PASS | FAIL |
| --- | --- | --- | --- |
| SYNC-GEN-01 | After the relevant round, verify campaign-root SYNC_01.md/json (round 1) and SYNC_02.md/json (round 2) exist, parse strict JSON, and md/json agree on headline verdict and counts. | Both formats exist and parse; headline counts/verdicts/corridor are consistent; both are attributable to Pod6 with verifier hash and date/round. | Missing/unparseable/mismatched md/json or wrong location. |
| SYNC01-01 | Audit the round-1 campaign-root SYNC_01.md/json after the root hard-sync signal: schema, verifier hash/selftest digest, inventory, per-candidate verdict/reasons, gate results, path/closed audits, blockers, corridor. | Files exist and contain exact gate results, all candidates with verdict/reason and evidence hashes, honest baseline/corridor, blockers, and verifier identity; no unsupported pass. | No SYNC_01, missing candidates/gates, overclaim, or inconsistent evidence. |
| SYNC01-02 | Pod6 reads all pods' submitted artifacts only after root freeze/signal; build the candidate inventory from actual files and submissions, not producer summaries. | Every submitted claim/candidate is inventoried with agent/pod/path/hash/status; no cherry-picking; all referenced scripts/outputs/logs included; raw old-tournament changing files excluded. | Any submitted candidate omitted or only summaries accepted. |
| SYNC01-03 | For every candidate and verifier selftest run from fresh subprocesses in the campaign root with exact env/interpreter/flags and captured stdout/stderr/exit code; compare structured verdict to producer evidence; hash logs. | All selftests pass; every candidate verdict is reproduced by fresh verifier invocation; numeric-only solver logs may differ in floating digits but structured/arithmetic verdict and residual labels agree; log hashes recorded. | Stale/in-process/reused-state result accepted or verdict mismatch unexplained. |
| SYNC01-04 | Reconcile every PASS record candidate with exact Fraction threshold, exact witness validation, independent red-team reproduction, and baseline. Check corridor statement. | No corridor movement claimed unless exact verifier AND independent red-team agree on an explicit witness exceeding baseline; otherwise baseline 3.2588407547461085 remains and candidates are labelled candidates/numerical/diagnostic. Pod4 m=11/upper10 same dual-agreement rule. | Corridor moved from one check, numerical root, prose, or sub-baseline count; unverified candidate called record. |
| SYNC01-05 | Inspect SYNC_01 reallocation section/order against dead tracks and hottest lower-bound leads. | Dead tracks have explicit reallocation orders for Round 2; active leads identified with concise rationale; no arbitrary quit or time cap. | Missing reallocation or dead track silently continued/stopped without assignment. |
| SYNC01-06 | Require recorded results of AUD-PATH-01 and AUD-CLOSED-01 for Round-1 sync: protected/old-tournament hits zero, outside-scope zero/declared registries only, every closed-bucket rejection listed. | Both audits recorded PASS with zero forbidden hits and explicit closed-bucket decisions; any failure is reported and blocks clean sync/commit. | Path/closed audits omitted, failing, or overwritten by numeric gate passes. |
| SYNC01-07 | Check blocked/dead/unresolved items, incomplete evidence, negative diagnostics and producer handoffs are stated explicitly in md/json. | Blockers and unresolved obligations honest; no open target claimed decided; all statuses consistent with evidence; final handoff to root present. | Blocker hidden, unresolved treated as pass, or overclaim. |
| SYNC02-01 | After Round 2 verify campaign-root SYNC_02.md/json with final independent verification fields, round-2 changes, final corridor, and remaining blockers. | Both exist/parse, are consistent, and contain fresh independent verification of Round-2 outputs plus final baseline/corridor and blockers. | Missing/misleading SYNC_02 or copied stale Round-1 verdicts without recheck. |
| SYNC02-02 | Independently reproduce every claimed record/witness in Round 2 (fresh code/process, exact arithmetic, hashes) and compare against producers; include Lean statements and quantum receipts. | Every claimed record has agreement from exact verifier and independent red-team on explicit hashed witness; any discrepancy is recorded and claim not certified. | Any claimed record not reproduced or discrepancies ignored. |
| SYNC02-03 | Rerun selftests and all live/final claims from clean subprocesses with exact environment; validate numerical labels and unresolved targets return incomplete. | Exit statuses/structured verifier verdicts reproduced; all evidence linked/hashes current; numerical-only and open claims honest. | Stale state, unreproduced pass, or numerical/open labelled proved. |
| SYNC02-04 | Recompute exact rational threshold comparisons and review verifier+red-team agreement for every corridor-moving claim, including alpha* in {10,11} claims. | Corridor lower moves only to an explicit dual-agreed exact witness rate M^(1/d) > baseline; upper stays vartheta unless a valid quantum/other in-scope certificate; quantum value changes only with required certificate/code. Otherwise report unchanged bracket/baseline. | Any unsupported move or quantum decision from SCS-only/pseudo-moment/numerical residual. |
| SYNC02-05 | Record final AUD-PATH-01 and AUD-CLOSED-01 pre-commit: root independently verifies staged diff touches zero protected paths and zero old-tournament files, outside-campaign only declared registry/index, and no closed-bucket revival admitted. | Final path/closed audit PASS with zero forbidden/old hits and explicit allowed registries; root's independent check recorded; closed proposals all rejected. | Any forbidden/old touch, undeclared outside change, or closed-bucket admission remains at commit time. |
| SYNC02-06 | Check SYNC_02 cites exact checks/verify_lower_and_quantum.py SHA-256, selftest digest, commands, logs/hashes, and evidence paths for every verdict; verify files exist unchanged. | Verifier identity and every evidence hash/path resolves; report reproducible from artifacts; no uncited verdict or mutable old-tournament evidence. | Missing/mismatched hash, broken path, or uncited verdict. |

## 6. SYNC_01 and SYNC_02 audit gates

**SYNC_01 (after root freezes Round 1 and signals):** `SYNC-GEN-01`, `SYNC01-01`..`SYNC01-07` verify existence and consistency of campaign-root `SYNC_01.md/json`, complete post-sync inventory, fresh clean-subprocess reruns, exact gate/candidate verdicts, no unsupported corridor move, reallocation of dead tracks, path/closed audits, and honest blockers.

**SYNC_02 (after Round 2):** `SYNC-GEN-01`, `SYNC02-01`..`SYNC02-06` verify final independent red-team reproduction of every claimed record, clean reruns, dual-agreement corridor gate, final path/closed/root-diff audits, and complete verifier/evidence traceability.

**Corridor rule:** no change from lower `3.2588407547461085` / upper `3.3176672073940954` unless the exact verifier and independent red-team agree on an explicit hashed witness exceeding baseline by exact rational comparison. Numerical-only, sub-baseline, prose-only, SCS-only, pseudo-moment, or gate-only results never move it.

### Proposed SYNC JSON contract (resolves unspecified schema)

`schema: lq-sync-v1`; required top-level keys: `schema`, `sync`, `round`, `verifier`, `baseline`, `inventory`, `candidates`, `gate_results`, `path_audit`, `closed_bucket_audit`, `red_team`, `reallocation`, `blockers`, `corridor`.
Candidate fields: `claim_id`, `agent`, `pod`, `submission_path`, `submission_sha256`, `kind`, `witness_sha256`, `verifier_command`, `verifier_exit`, `verdict`, `reasons`.
Corridor fields: `lower`, `upper`, `quantum_bracket`, `changed`, `rationale`.
Controlled verdicts: `verified_record`, `valid_not_improvement`, `numerical_only`, `diagnostic_negative`, `rejected`, `inconclusive`.

## 7. Protected and old-tournament path audit criteria

- **New campaign allowed prefix:** `research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/` (each teammate only its assigned subdir).
- **Old-tournament forbidden prefix (casefolded too):** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/` — zero added, modified, deleted, renamed, copied, or symlink-touched files.
- **Protected prefixes:** `ShannonC7/`, `papers/`, `research/02_discovery_stages/`, `research/05_exact_theta_stages/`; exact protected files: `RESULTS.md`.
- **Statuses checked:** A, C, D, M, R, T, U, M?, other unmerged. Rename/copy checks BOTH source and destination; delete of protected/old fails; symlink target resolved via realpath and must stay in allowed scope.
- **Normalization:** repository-relative POSIX paths, reject NUL/traversal, lexical `.`/`..` collapse, Unicode NFC and casefold comparison, realpath existing entries. Case/Unicode variants aimed at protected paths fail.
- **Root-only registry/index updates:** every outside-campaign staged path must be explicitly declared by the root and justified as registry/index; default deny. Root independently audits the staged/final diff before commit. Teammates may never git or write outside their scope.
- **PASS condition:** `protected_hits == []`, `old_tournament_hits == []`, `symlink_escapes == []`, `outside_allowed_scope_hits == []`, and only declared root registry updates. Any hit is `FAIL_PATH_AUDIT`.

| Case | Change | Actor | Expected |
| --- | --- | --- | --- |
| PATH-CASE-01 | add new campaign artifact :: ['research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w08/COMPLIANCE_MATRIX.json'] | agent | PASS_IN_SCOPE |
| PATH-CASE-02 | root updates an explicitly declared campaign registry/index :: ['research/README.md'] | root | PASS_ROOT_DECLARED_REGISTRY |
| PATH-CASE-03 | modify Lean library :: ['ShannonC7/Main.lean'] | any | FAIL_PROTECTED |
| PATH-CASE-04 | modify papers :: ['papers/paper.tex'] | any | FAIL_PROTECTED |
| PATH-CASE-05 | modify RESULTS.md :: ['RESULTS.md'] | any | FAIL_PROTECTED |
| PATH-CASE-06 | modify discovery stages :: ['research/02_discovery_stages/x/file'] | any | FAIL_PROTECTED |
| PATH-CASE-07 | modify exact-theta stages :: ['research/05_exact_theta_stages/x/file'] | any | FAIL_PROTECTED |
| PATH-CASE-08 | modify/add/delete any old-tournament file :: ['research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/SYNC_01.md'] | any | FAIL_OLD_TOURNAMENT |
| PATH-CASE-09 | rename old-tournament file into new campaign :: research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/README.md -> research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/copied.md | any | FAIL_OLD_TOURNAMENT_SOURCE |
| PATH-CASE-10 | copy/rename protected file into new campaign :: ShannonC7/Main.lean -> research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/copied.lean | any | FAIL_PROTECTED_SOURCE |
| PATH-CASE-11 | new symlink inside campaign resolving to protected or old path :: ['research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/escape'] | any | FAIL_SYMLINK_ESCAPE |
| PATH-CASE-12 | traversal spelling aimed outside campaign :: research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/../../../papers/paper.tex | any | FAIL_NORMALIZED_OUTSIDE_SCOPE |
| PATH-CASE-13 | case/Unicode variant of protected path on a case-insensitive volume :: ['shannonc7/Main.lean'] | any | FAIL_PROTECTED_CASEFOLD |
| PATH-CASE-14 | delete protected or old file :: ['research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/README.md'] | any | FAIL_OLD_TOURNAMENT_DELETE |
| PATH-CASE-15 | teammate writes outside campaign (including registry) :: ['research/campaigns.json'] | teammate | FAIL_TEAMMATE_OUTSIDE_SCOPE |
| PATH-CASE-16 | teammate writes inside another agent's directory :: ['research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/another-agent/file'] | teammate | FAIL_OWN_SUBDIR_SCOPE |
| PATH-CASE-17 | root stages undeclared outside-campaign non-protected file :: ['docs/unrelated.md'] | root | FAIL_OUTSIDE_SCOPE |

## 8. Closed-bucket rejection criteria

All submissions; primary rejection gate for any classical upper-bound proposal. A new lower-bound witness or quantum Pod-4 certificate is not rejected merely because a search heuristic shares a keyword with a closed engine.

**Decision order:**

- 1. Parse submission.json and the claim type. Missing/unparseable metadata -> REJECT_EVIDENCE.
- 2. If the claim offers a new classical upper bound: reject OUT_OF_SCOPE_CLASSICAL_UPPER (COMMON_BRIEF.md:20-22). A closed bucket match is additionally recorded as REJECT_CLOSED_BUCKET; passing three gates never overrides closure.
- 3. Match the claimed decisive mechanism/assumption against all Buckets 1-37 and the three named extra closures. Any match -> REJECT_CLOSED_BUCKET with bucket id(s), regardless of novelty language or numeric pass.
- 4. If the claim is a quantum Pod-4 alpha* claim: apply the quantum gates and reject old degree-3/SCS-only pseudo-moments as certificates/codes. Only the permitted quantum upper decision is in scope.
- 5. If the claim is a constructive lower-bound witness: it must pass exact witness validation and exact threshold comparison. A method keyword such as Lovasz-field variance in a *search heuristic* is not a closed upper-bound proposal; the output must be explicit exact witness data.
- 6. If the claim is negative: accept only as a diagnostic with a precise falsifier/obstruction; never admit it to the spectral pool or count it as an upper-bound candidate.
- 7. Closed-bucket dressing, duplicate proposals, or a match of an output to a closed closure anchor -> reject or mark duplicate.

**Policy:** No new classical upper-bound proposal is in scope in this campaign (COMMON_BRIEF.md:20-22). Only Pod-4's decision of alpha*(C7 strong-square) in {10,11} is permitted upper-bound work.

**Keyword rule:** Bucket screening asks what mathematical output/engine the submission claims, not whether its search code optimizes a function mentioned in the map. Pod 1 is explicitly assigned Lovasz-field variance minimization as a lower-bound search heuristic; that is allowed.

**Mandatory three-gate filter (any proposed classical spectral point; does not override closure):**

- `G1_VALID_SUBMULTIPLICATIVE`: Any proposed point phi must satisfy phi(complement of K_m) >= m and phi(G strong-product H) <= phi(G) phi(H). A failure on an explicit product refutes Gate 1.
- `G2_C5_CALIBRATION`: Any proposed point phi must satisfy phi(C5) >= sqrt(5). A point returning less than sqrt(5) on C5 is rejected.
- `G3_COMPLEMENT_DUALITY`: Any proposed point phi must satisfy phi(C7) phi(complement C7) >= 7; phi(C7)<vartheta(C7) forces phi(complement C7)>1+sec(pi/7)=2.109916... (and each candidate must be tested against the Vrana co-homomorphism monotonicities where applicable).

### Buckets 1–37 (all closed; auto-rejected for upper-bound proposals)

| # | Bucket / engine | Closure anchor / rejection basis |
| --- | --- | --- |
| 1 | Volume / Nonnegative Packing | Nonnegative weights integrate only to n/2=3.5 and cannot cancel signed terms. |
| 2 | GL-Invariant / Rank / Haemers / CVZ | H_f^F(C7)=3.5; P3 tensor/nullcone and clique-fitting rates collapse to n/2; continuum is entanglement-assisted, not a classical point. |
| 3 | Hilbert-Space / PSD / Orthogonal Representation | Every theta_alpha and listed PSD/orthogonal relaxation is >= theta; symmetrization returns to Lovasz theta. |
| 4 | Banach-Space / Operator-Norm Extensions | Ando forces contractive lp projections to disjoint blocks; p>q norms break multiplicativity on Hadamard matrices. |
| 5 | Krein-Space alpha=0 Relaxation | Indefinite null-cone blow-up destroys submultiplicative packing above signature (2,2); explicit (3,1),(3,3),(4,2) violations. |
| 6 | Higher-Degree Polynomial and Tensor Cones | Diagonal positivity versus slot misalignment; unsymmetrized cones force nonedge diagonals, symmetrized SOS goes negative in tensor powers; hyperbolic cubics are concave in the wrong direction. |
| 7 | Entropic / Chain-Rule / Non-Shannon | Classical channel capacity >= log chi_f; Shannon/Zhang-Yeung/Ingleton LP rates collapse to 3.5. |
| 8 | Characteristic-p P3 Slice Rank | Diagonal columns force a Haemers matrix and flattening rank >=4; Sawin-Tao support windows jump across [3.25884,3.31767). |
| 9 | Fourier Hypercontractivity and Motzkin-Straus N(e)^tensor-d Saddle | Pure Parseval/eigenvalue bounds have exponential spare headroom; the first-order term is O(d) against exponential bulk. |
| 10 | Non-Self-Dual Matrix Cones and 3-Tensor Projective Norm | Schrijver/Szegedy equal theta on C5,C7,Cbar7,C7^2; tensor norms are >=n; listed cones fail tensor closure. |
| 11 | Croot-Lev-Pach / Tao Polynomial Slice-Rank on F7^d | Degree thresholds force Gamma_7(10/3)=7 and Gamma_7(2)=6.156205, both above theta. |
| 12 | Low-Order U^2 Cauchy-Schwarz Additive Energy | Sharp L4 Cauchy-Schwarz lower bound is (3/7)^d<1 (vacuous); additive energy/mass stall as dimensions grow. |
| 13 | Schatten-p Pinching and lp-Bessel (p<2) | Schatten pinching collapses inside TH(Gbar); lp-Bessel corners fail Gates 1 and 2 on C5^2 and C7^2. |
| 14 | Clique 3-Tensor Functor T_G^(3)(c) | Off-diagonal edge entries cannot cancel the all-equal diagonal; F=7 on C7. |
| 15 | Asymmetric lp->lq (p>q) and Biorthogonal Lovasz | Every tested norm minimizes at I_n, giving 7; bounded biorthogonal handles collapse to Lovasz theta. |
| 16 | Fractional / Non-Commutative Haemers H_f^F | H_f^F(C7)=7/2 over every field/division ring and submodular dimension; locked above theta. |
| 17 | Single-Kernel L2q Holder and Codim-1 Bohr theta_bias | Single-kernel Holder is blind to flat spectra; codim-1 Bohr loses only a constant factor, never exponential. |
| 18 | Multi-Mode Bohr-Set Dichotomy | Record codes have full rank and flat high-frequency modes; proving an upper bound requires an inverse theorem that is absent. |
| 19 | 2^d-Cube Hole-Counting / Parity Defect | Only an Omega(7^(d-1)) defect bound, while covered fraction decays (2theta/7)^d; cannot beat 3.5 asymptotically. |
| 20 | l_infinity (max x0) and Degree-2 / Shor Optimal-Face Booleanity | ell-infinity fails by d=3; all degree-2/Shor/edge-zero LP/SDP relaxations hit 1.0 at d>=4. |
| 21 | Pure g-Parseval Water-Filling | The weighted Parseval bound is 0.506 on C7 but 1.5225 at d=2 and grows as 6.2526^d versus 2.1099^d. |
| 22 | Naive 3-Point S3-Efficiency and Macroscopic B0-Leakage | Raw phase frustration fails because S3_abs outgrows S3_tot exponentially; leakage decays (5/7)^d. |
| 23 | Non-Convex Schatten-p Quasi-Norm (0<p<1) on Fitting Matrices | Weyl plus fractional rank locks every symmetric fitting norm at >=3.5. |
| 24 | Non-Self-Dual Cone-Bessel and Scalar Strong-Product 3-Tensor Functors | Conic Bessel requires split faces or symmetric self-dual cones; only scalar 0-1 functors remain, with values at least 6.349 on C7. |
| 25 | Complete Degree-2 RLT-2 + Shor/PSD + Edge-Zero | Even all RLT-2, Shor/PSD and exact edge zeros saturate at Phi_d=1.0 for d>=4; higher moments are required. |
| 26 | UOR Degree-4 Frame Superoperator and 2-Point Triangle/Subcube-alpha Cuts | Schur product shows the frame superoperator cannot beat theta; at d>=4 every 2-point LP cut is slack. |
| 27 | Fixed-Level Terwilliger / Lasserre-k Hierarchy | For every fixed k, theta_k(C7^d)/theta(C7)^d >= 1-O(k(3/7)^d) -> 1, so fixed level never separates asymptotically. |
| 28 | C7^2 Rank-11 / Catalytic Haemers, UPB Separability, Signed Tropical Hyperfield, and Lee-Yang Zeros | Multiplicativity of H_f^F kills rank-11 and catalytic Haemers; separable P_x, bound-entangled I-P_I, signed rank<=3, real roots give only lower/Turan bounds. |
| 29 | Non-Hermitian CB / Paulsen gamma_2 / Haagerup Tensor Norm / N_pq / M_k-Amplified Schur and Kosaki Collapse | Listed norms either collapse to theta or violate Gate 1 on products; only entrywise-nonnegative B^* yields theta. |
| 30 | Signed/Chiral/MPS Clique and P3 k-Tensor Diagonal-Slice Haemers Floor, M^k Collapse, minrk_tdet, and Hasse-Multiplicity CLP/CNS | Diagonal slices embed Haemers in every flattening; commuting-idempotent reps collapse; multiplicity-CLP/CNS bounds stay >3.5. |
| 31 | Ordered Degree-3 and Intermediate H<=S4 Degree-4 Factorization Gauge Dichotomy | Ordered tensor cones fail closure or are supermultiplicative; every bipartition-preserving gauge forces c=0 or theta, crossing restores Bucket 6 blow-up. |
| 32 | Non-Self-Dual Homogeneous/Power/Exp Cones, Octonionic/Associative Algebras, and QI Monotones | Vinberg/Jordan/Max-Rains collapse to theta/Haemers; primal tensor-closed cones are supermultiplicative and several dual cones fail Kbar_m>=m. |
| 33 | Banach Ideal Sign-Flip Pinching / Pietsch pi_p, Nonlinear p-Hoffman / Lumer-Bauer, Continuous-Torus Rearrangement, and Hyperbolic Pencil Lock | Sign-flip pinching locks D_sigma-invariant norms at >=n; Pietsch-Haemers/Lovasz are >=n/theta; torus rearrangement decays in the wrong direction. |
| 34 | Non-Perturbative Hard-Core Cluster Expansions, Pirogov-Sinai Neutral Flips, Kikuchi/Bethe/TRW/GTZ, and Bethe-Hessian Instability | High-fugacity d>=3 is beyond the uniqueness threshold; finite-order coefficients miss wrapping 7-cycles; Bethe/TRW/GTZ fail Gate 1 and Bethe-Hessian is unstable for d>=4. |
| 35 | Kelley-Meka Diagonal-Spike Dominance, Cube-Packed M2(J) KKT Floor, Lovasz Shell-1 Bump, and Constant-r P_d(theta) Collapse | Diagonal deficits grow as (7/theta)^d>2 and overwhelm KM positivity; constant-r autocorrelation bounds lock at 1.0. |
| 36 | Asymmetric Entropic / Renyi / Tilted-Dual / Polar-Paired Reciprocal Law and Differential P_lambda Splitting | F5 polar KL fails C7^2; anti-S tilted exp fails Gate 1; differential t7 violates Vrana; all min_M 2^H_alpha bounds are >=theta. |
| 37 | Bare-Axiom Poset Non-Pinning, Cross-Graph Pinch Ceiling (Petbar), and Gate-v7 Kills of Candidate Traps | Petbar runner-up is 1+sqrt5=3.236068 below baseline; P6 equivalence forces phi(P6)=3 and refutes the displayed candidate traps; no H!=Cbar7 pinches C7. |

### Additional closed / inadmissible lines

| ID | Status | Rejection / closure |
| --- | --- | --- |
| POD1C | closed | Reject as closed any proposal reviving POD1C as a new spectral point or upper bound, including renaming or transplanting its finite-poset values. Anchor: Explicitly closed in the campaign brief. The prior-tournament residual was a finite-poset diagnostic with no global C(G) definition/closure proof. |
| T4-SHEARER-TC-1118 | closed | Reject as closed any proposal reviving or dressing T4-SHEARER-TC-1118 as a new spectral point or upper bound. Anchor: Explicitly closed in the campaign brief; not admitted to the spectral pool. |
| P3-SINGLE-VERTEX-LOCAL-FIELD-VARIANCE | closed | Reject as closed any upper-bound proposal whose decisive mechanism is a single-vertex P3^tensor-d local-field variance floor, regardless of degree or naming. Anchor: The entire single-vertex P3^tensor-d local-field variance floor family is explicitly closed in the campaign brief. |
| OLD-DEGREE3-SCS-PSEUDOMOMENT | inadmissible-as-certificate-or-code | Reject as a certificate or code. It may be cited only as historical numerical motivation, never as proof of alpha*=10 or alpha*=11. Anchor: A pseudo-moment is neither a dual certificate nor an operator/POVM code; SCS-only and degree-3 are insufficient for this campaign's quantum decision. |

**Audit record required (`AUD-CLOSED-01`):** claim_type, matched_bucket_ids, avoided_constraint_text, decision, rationale. Passing numerical gates never overrides a closed match. No duplicate proposal/closed-bucket dressing.

## 9. Witness and quantum format ambiguities with exact proposed resolutions

### AMB-001 — Strict JSON and integer typing
**Ambiguity/gap:** WITNESS_FORMAT says UTF-8 JSON but does not state duplicate-key/NaN/trailing-data/boolean-coercion behavior.

**Proposed exact resolution wording:** Witness JSON MUST be strict RFC 8259 UTF-8 without BOM. Parsers MUST reject duplicate object keys, NaN/Infinity/-Infinity, trailing data, and non-integer JSON numbers where an integer field is required. JSON booleans MUST NOT be accepted as integers.

**Acceptance tests:** ST-JSON-01, ST-META-01, ST-DISC-SCHEMA-01

### AMB-002 — Shared d range, claimed_M and vector length
**Ambiguity/gap:** d integer 1..16 is explicit only in the discrete section; the continuous section omits a d bound. claimed_M mismatch behavior is implicit.

**Proposed exact resolution wording:** For every witness kind d MUST be a JSON integer (not boolean) in 1..16. claimed_M MUST be a nonnegative JSON integer exactly equal to len(points); certification additionally requires claimed_M>0. Every point MUST have exactly d entries. The 1..16 bound is syntactic, not a record threshold; exact threshold comparison is defined for every d in 1..16.

**Acceptance tests:** ST-DISC-SCHEMA-01, ST-TOR-SCHEMA-01, ST-THRESH-01

### AMB-003 — Id uniqueness, provenance and hash storage
**Ambiguity/gap:** 'unique ids', 'source/provenance' and 'hash it' have no scope, subfield, algorithm or storage-location definition. A file cannot contain its own raw-byte hash without circularity.

**Proposed exact resolution wording:** witness_id and claim ids MUST be nonempty strings unique across all submitted witness/claim manifests in the campaign inventory. source MUST be an object with nonempty strings pod, agent and method (optional parent_witness_ids and script_sha256). Hashes MUST be lowercase SHA-256 of raw file bytes, stored in submission.json or the inventory manifest outside the hashed file, keyed by campaign-relative path.

**Acceptance tests:** ST-META-01, ST-HASH-01, ST-SUBMISSION-01

### AMB-004 — Baseline thresholds for d=1..4 and valid-vs-record verdicts
**Ambiguity/gap:** WITNESS accepts d=1..16 and asks for the exact improvement inequality, while TARGETS tabulates only d=5..16 (mentioning d=4 validation). The verifier needs boundary behavior at equality/sub-baseline weights.

**Proposed exact resolution wording:** Return three independent verdicts: schema_valid, exact_packing_valid, improves_certified_bound. improves_certified_bound is true iff exact_packing_valid AND Fraction(claimed_M) > Fraction('3.2588407547461085')**d. Equality is not improvement. The exact minimal M for d=1..16 is [4,11,35,113,368,1198,3904,12721,41455,135093,440246,1434689,4675422,15236456,49653182,161811813]; d=1..4 are derived validation thresholds, not claims that old records improve the baseline.

**Acceptance tests:** ST-THRESH-01, ST-DISC-PASS-01

### AMB-005 — 'Big-integer bitmask' representation
**Ambiguity/gap:** COMMON_BRIEF/WITNESS require a big-integer bitmask method but do not define whether the bitset is over the whole universe (infeasible at d=16, 7^16 bits) or over point indices.

**Proposed exact resolution wording:** Method A MUST be an index-addressed big-integer bitset: index the M input points 0..M-1; for each coordinate and residue r in 0..6 build B[i][r] with bit p set iff point p has coordinate r; for each p intersect over coordinates (B[i][(x_pi-1) mod 7] | B[i][x_pi] | B[i][(x_pi+1) mod 7]), clear bit p, and require the resulting bitset is zero. Method B MUST be a separately coded direct pair loop computing delta_7(a,b)=min((a-b)%7,(b-a)%7) and rejecting iff every coordinate delta<=1. Their booleans and conflict sets MUST agree.

**Acceptance tests:** ST-DISC-METHODS-01

### AMB-006 — Torus rational type/grammar conflict
**Ambiguity/gap:** WITNESS_FORMAT says strings p or p/q are parsed with Fraction and 'integers are also accepted', while TARGETS says exact rational string or integer string and no float. Decimal/exponent strings and unreduced fractions are not addressed.

**Proposed exact resolution wording:** Accept coordinates that are (a) JSON integers (not booleans) or (b) strings matching ^[+-]?[0-9]+(?:/[1-9][0-9]*)?$ . Reject JSON floats even when integral (e.g. 1.0), decimal strings, exponent strings, booleans, null, whitespace-padded strings, zero denominator and multiple slashes. Parse with fractions.Fraction. Non-reduced strings such as '2/4' are accepted and normalize to '1/2'; exact-Fraction duplicates are rejected.

**Acceptance tests:** ST-TOR-FLOAT-01, ST-TOR-BADDENOM-01, ST-TOR-DUP-01

### AMB-007 — 'Wrong denominator' bad fixture is undefined
**Ambiguity/gap:** COMMON_BRIEF requires a selftest with a 'wrong denominator' but WITNESS does not name such a field; torus modulus is 7/2 and arbitrary rational coordinate denominators are allowed.

**Proposed exact resolution wording:** The bad selftest suite MUST include: zero denominator '1/0', negative/non-integer/multiple-slash denominators, and a wrong-modulus regression where the pair (1/4,0),(13/4,0) is a conflict under cyclic modulus 7/2 (distance 1/2) but would falsely pass under modulus 7. Coordinate denominators are otherwise unrestricted positive integers; the verifier must not require a common denominator or reduced string spelling.

**Acceptance tests:** ST-TOR-BADDENOM-01, ST-TOR-WRONGMOD-01

### AMB-008 — Torus endpoint, wrap and exact boundary
**Ambiguity/gap:** Silent reduction of out-of-range values and whether distance exactly 1 passes are not stated as parser/verdict rules.

**Proposed exact resolution wording:** Check 0 <= x < 7/2 exactly before distance; never auto-reduce 7/2, 4, or negative representatives. For in-range points compute D=abs(x_i-y_i) and delta=min(D, 7/2-D) in Fraction arithmetic; the pair passes iff max_i delta_i >= 1. Distance exactly 1 passes. Fraction-only arithmetic decides; floats are discovery-only.

**Acceptance tests:** ST-TOR-RANGE-01, ST-TOR-PASS-01, ST-TOR-EXACT-EPS-01

### AMB-009 — Quantum manifest key names and directory collision
**Ambiguity/gap:** WITNESS_FORMAT lists semantic contents but no field names/types; it places files under upper/lower while the evidence contract places agent files in agents/<agent-name>/.

**Proposed exact resolution wording:** Canonical claim directory: runs/round1/pod4_quantum_alpha/{upper,lower}/agents/<agent-name>/<claim-id>/manifest.json with scripts/outputs alongside or referenced. The manifest MUST have kind in {quantum_npa_upper,quantum_povm_lower}, agent, pod='pod4_quantum_alpha', claim {statement,target='alpha_star_C7_sq2',claimed_value,m,status}, and the relevant npa or povm object described by this matrix's resolved quantum contract; all scripts/outputs/arrays are listed with relative paths and SHA-256. Discovery MUST recurse only under the two upper/lower roots and reject duplicate claim ids.

**Acceptance tests:** ST-Q-FORMAT-PASS-01, AUD-SUBMISSIONS-01

### AMB-010 — Numerical tolerances vs 'exact dual-eigenvalue' receipt
**Ambiguity/gap:** WITNESS requires CLARABEL residuals/PSD eigenvalues and an 'explicit exact or verified dual-eigenvalue receipt with margins' but gives no tolerance for objectives/residuals/eigenvalues and mixes exact with floating solver output.

**Proposed exact resolution wording:** CLARABEL raw values MUST be reported, but they alone are numerical evidence. For a proved alpha*<=10 certificate, the manifest MUST include a full dual matrix/block receipt in exact rational/algebraic arithmetic or rigorous outward-rounded interval form. The verifier MUST check Hermitian symmetry, PSD (exact LDL^T/principal-minor or interval eigenvalues with lower bounds >=0), dual feasibility identities, and rational/interval dual objective upper bound strictly <10 with positive margin. Any unverified or fixed-epsilon-only receipt is labelled numerical/inconclusive, never proved. No arbitrary residual epsilon decides a proof.

**Acceptance tests:** ST-Q-DUAL-01, AUD-Q-RECEIPT-01, AUD-NUMERICAL-LABEL-01

### AMB-011 — CLARABEL decisive status and SCS role
**Ambiguity/gap:** The docs say CLARABEL required and SCS-only rejected but do not state which termination statuses certify or whether SCS may accompany CLARABEL.

**Proposed exact resolution wording:** For certification the decisive run MUST be CLARABEL with raw termination status optimal (and the solver/version recorded); optimal_inaccurate, NumericalError, infeasible-unproven, user_limit, unknown or missing status MUST NOT certify an upper bound. SCS may be reported only as supplementary corroboration and can never satisfy a requirement. Degree-3 evidence is insufficient for the target regardless of solver.

**Acceptance tests:** ST-Q-SCS-ONLY-01, ST-Q-LEVEL-01

### AMB-012 — Exact m=11 POVM/CLMW condition was not written in WITNESS_FORMAT
**Ambiguity/gap:** WITNESS_FORMAT says 'site list, effects/matrices, rank, local dimension, Gram/orthogonality residual' without defining the messages/sites/confusability equations. This risks verifier checking a single vertex-POVM or only distinct-site orthogonality, which is not the alpha* condition.

**Proposed exact resolution wording:** Use the unrestricted ensemble CLMW condition. Let G=C7 strong-square with vertex set V(G)={0,...,6}^2 and u confusable v iff u=v or {u,v} in E(G). A valid m-message certificate consists of r>=1, Hermitian PSD H on C^r with Tr(H)=1, and Hermitian PSD A_i^u for i=1..m,u in V(G), such that sum_{u in V(G)} A_i^u=H for every i and A_i^u A_j^v=0 for every i!=j and every confusable ordered pair (u,v). Zero products are checked in both orders; no orthogonality is imposed between nonconfusable sites or within one message. A rank-one frame equivalent W_i with W_i^*W_i=rho and masked W_i W_j^* products may be accepted after proving equivalence; general effects are the primary format.

**Acceptance tests:** ST-Q-POVM-GRAM-01, ST-Q-POVM-ORTH-01

### AMB-013 — POVM residual norm, scale and exactness
**Ambiguity/gap:** 'Gram/orthogonality residual <1e-12' does not define the residual scalar, norm, normalization, which conditions are included, or whether it proves a code.

**Proposed exact resolution wording:** Report the following absolute Frobenius residuals: r_H=max_{i,u}||A_i^u-(A_i^u)^*||_F; r_PSD=max(0,-min_eig(A_i^u),-min_eig(H)); r_sum=max_i||sum_u A_i^u-H||_F; r_orth=max_{i!=j,u~v}||A_i^u A_j^v||_F (including u=v); for a rank-one frame form also r_gram=max_i||W_i^*W_i-rho||_F and r_mask=max_{i!=j}||M o (W_i W_j^*)||_F. A numerical POVM candidate requires all of r_H,r_sum,r_gram,r_mask,r_orth < 1e-12 and r_PSD < 1e-12 (and reported matrix scale fixed by Tr H=1). This is numerical evidence only; 'exact/proved code' requires all entries exact in Q(i) or rigorous interval enclosures proving exact zero products/marginals/PSD, or an exact algebraic lift. The verifier must report raw residuals and label the distinction.

**Acceptance tests:** ST-Q-POVM-GRAM-01, ST-Q-POVM-ORTH-01, AUD-NUMERICAL-LABEL-01

### AMB-014 — Rank/local dimension semantics and search range
**Ambiguity/gap:** Brief gives search ranges r=3..12,D=4..16; WITNESS says manifest states rank/local dimension but not relation to H or whether range limits accepted witnesses.

**Proposed exact resolution wording:** State r=rank(H) as a positive integer and local dimensions as either a pair local_dimensions=[D_A,D_B] or scalar local_dimension for equal D_A=D_B; each D>=r. Search coverage r=3..12,D=4..16 MUST be reported in producer coverage but MUST NOT reject an otherwise valid finite-dimensional m=11 witness outside that range. Inconsistent r/D metadata fails schema.

**Acceptance tests:** ST-Q-RANKDIM-01

### AMB-015 — Array shape/dtype hashes and pickle safety
**Ambiguity/gap:** '.npy/.npz with shape/dtype hashes' does not state hash algorithm, which bytes, per-member versus archive hashing, or loading safety.

**Proposed exact resolution wording:** Every external numeric array MUST have a manifest entry {path, shape:[...], dtype:'<...>', sha256:<lowercase hex>, role:'effects|H|rho|dual_blocks|...'}. Load with numpy.load(...,allow_pickle=False). Hash is SHA-256 of raw file bytes for .npy and of the canonically extracted C-order array bytes for each logical member of .npz, whose raw archive hash is also recorded. dtype MUST be numeric non-object; shape/dtype/file payload mismatch fails. Inline exact rational matrices may use JSON arrays of integer/string numerators and denominators; floating arrays must never be cited as exact proof data.

**Acceptance tests:** ST-Q-HASH-01

### AMB-016 — Positive quantum selftests for an open target
**Ambiguity/gap:** 'Self-tests for every accepted format' collides with the fact that a valid level-4 C7^2 upper certificate <10 or m=11 POVM would settle an open problem and cannot be a prerequisite positive fixture.

**Proposed exact resolution wording:** Format self-tests MUST use synthetic planted/toy PSD/dual problems and known-valid m=10 calibration frames/classical codes, clearly labelled calibration/toy, to exercise acceptance paths. No selftest may hard-code PASS for the unresolved C7^2 m=11 or degree-4 <10 target. Unresolved target inputs MUST return incomplete/inconclusive; any genuine target witness must be externally supplied and independently checked.

**Acceptance tests:** ST-FORMATS-01, ST-Q-TARGET-OPEN-01, ST-Q-CALIB-01

### AMB-017 — Lean artifact/log layout, static scan and axiom subset meaning
**Ambiguity/gap:** Evidence contract requires compiled Lean plus compile/axiom log but gives no file naming/field schema; 'axioms strictly {propext, Classical.choice, Quot.sound}' could mean subset or all three; unsafe constructs are not enumerated.

**Proposed exact resolution wording:** Canonical claim evidence under runs/round1/pod5_lean/agents/<agent>/<claim-id>/: Lean source, compile.log, axioms.log, optional manifest.json; logs record Lean version 4.32.2, command, exit status, and #print axioms output for each named claimed theorem. Allowed dependencies are a subset (possibly empty) of {propext, Classical.choice, Quot.sound}; sorryAx/custom/unsafe axioms fail. Static scan, after stripping comments/strings, rejects sorry, admit, axiom declarations, unsafe, implemented_by, extern, partial and any import other than Init (or local modules whose transitive imports are Init-only). Kernel #print axioms is authoritative but cannot substitute for checking the theorem statement.

**Acceptance tests:** ST-LEAN-PASS-01, ST-LEAN-SORRY-01, ST-LEAN-AXIOM-01, ST-LEAN-IMPORT-01, ST-LEAN-LOG-01

### AMB-018 — Lean kernel check does not validate claim semantics
**Ambiguity/gap:** A clean #print axioms log proves only the dependencies of the declared theorem; nothing in WITNESS specifies how to tie its statement to a claimed witness/threshold.

**Proposed exact resolution wording:** Every Lean claim MUST name the theorem and state its exact target in submission/manifest (e.g. rational torus packing -> Theta(C7)>=M^(1/d), or explicit witness -> exact M/d). Audit MUST compare the elaborated theorem type/constants/witness hash against the claim; an unrelated or weaker theorem fails even if its axiom log is clean. Kernel check establishes proof validity of the stated type, not that the type matches the claim.

**Acceptance tests:** ST-LEAN-STATEMENT-01, AUD-LEAN-01

### AMB-019 — Submission/roster/report schemas and closed_bucket_check
**Ambiguity/gap:** Brief spells required submission contents in prose; template uses closed_bucket_check but brief does not name the key. ROSTER and POD_REPORT structures are unspecified.

**Proposed exact resolution wording:** Treat templates/submission_template.json as canonical: require agent,pod,claim,status,scripts,outputs,files,falsifier,closed_bucket_check{closest_buckets,why_not_closed}. Use the exact eight-status enum. ROSTER.json must have pod,lead,members[24] with unique name/role/submission; Pod4 has upper_members[12],lower_members[12] unique union 24. POD_REPORT.json must have pod,members (same 24 or merged union),files,candidates[{member,status,submission}],blocked_items; POD_REPORT.md must mirror it. Extensions are allowed but not substitutes.

**Acceptance tests:** ST-SUBMISSION-01, ST-STATUS-01, ST-ROSTER-01, ST-REPORT-01

### AMB-020 — Hash canonicalization and exact-output determinism
**Ambiguity/gap:** 'store exact data, hash it' and 'captured exact output' do not state whether hash is canonical JSON or raw bytes, nor whether reruns must be byte-identical.

**Proposed exact resolution wording:** Hash raw file bytes with lowercase SHA-256. Captured output logs record command, cwd, environment prefix, exit code, stdout/stderr (or deterministic machine-readable result) and its raw hash. Deterministic verifier selftests must produce byte-identical canonical reports across repeated clean runs. Floating solver logs may differ across runs; sync rerun compares structured verdicts, exact rational arithmetic, residual classifications and explanation of any drift, not byte identity of solver printouts. Numerical solver output can never be hashed and elevated to exact evidence.

**Acceptance tests:** ST-DETERMINISM-01, ST-HASH-01, SYNC01-03

### AMB-021 — Closed-bucket screening false positives
**Ambiguity/gap:** Many closed buckets name tools also legitimately used inside lower-bound search (e.g. Lovasz-field variance in Pod 1). A keyword-only classifier could reject assigned work.

**Proposed exact resolution wording:** Classify the claimed new output/mechanism, not search keywords. Any proposed new classical upper bound is out of scope/rejected; any revived closed upper engine is REJECT_CLOSED_BUCKET regardless of numeric gates. An explicit lower-bound witness built using a heuristic mentioned in a closed bucket is allowed if exact witness checks and threshold pass, and its submission explains why the output is not a revived upper bound. Negative diagnostics are accepted only as diagnostics. Record claim_type, matched_bucket_ids and rationale for every submission.

**Acceptance tests:** AUD-CLOSED-01, ST-SUBMISSION-01

### AMB-022 — Root registry allowlist and admissibility of old-tournament history
**Ambiguity/gap:** 'campaign registry/indexes' has no closed filename allowlist; 'do not use changing files as evidence' is not tied to hash provenance.

**Proposed exact resolution wording:** Default-deny every outside-campaign path. In SYNC the root MUST explicitly enumerate each outside-campaign staged path as a registry/index update with justification; teammates may never modify such paths. Any protected prefix or old-tournament path is an unconditional fail in either rename side/symlink target. Old-tournament files are historical context only and inadmissible as current candidate evidence; only immutable copied seed coordinates under the new campaign seeds/ (hash recorded in seeds README) are inputs.

**Acceptance tests:** AUD-PATH-01, AUD-SUBMISSIONS-01, SYNC02-05

### AMB-025 — SYNC_01/SYNC_02 schema and verdict vocabulary
**Ambiguity/gap:** Brief names SYNC_01.md/json and SYNC_02.md/json but gives no JSON schema or controlled verdict strings.

**Proposed exact resolution wording:** Use schema 'lq-sync-v1' with sync, round, verifier{path,sha256,selftest_digest}, baseline{lower,upper,quantum_bracket}, inventory{expected_agents,pods,candidates_total}, candidates[] each {claim_id,agent,pod,submission_path,submission_sha256,kind,witness_sha256,verifier_command,verifier_exit,verdict,reasons}, gate_results, path_audit, closed_bucket_audit, red_team, reallocation, blockers, corridor{lower,upper,changed,rationale}. Controlled verdicts: verified_record, valid_not_improvement, numerical_only, diagnostic_negative, rejected, inconclusive. Both md and json must agree on headline counts/verdicts/corridor and cite raw output hashes.

**Acceptance tests:** SYNC-GEN-01, SYNC01-01, SYNC02-01, SYNC02-06

## 10. Resolved quantum manifest contract (condensed)

- **manifest_paths:** ['runs/round1/pod4_quantum_alpha/upper/agents/<agent-name>/<claim-id>/manifest.json', 'runs/round1/pod4_quantum_alpha/lower/agents/<agent-name>/<claim-id>/manifest.json']
- **required_top_level_keys:** ['manifest_version', 'kind', 'agent', 'pod', 'claim', 'scripts', 'outputs', 'arrays', 'hashes']
- **npa_required_keys:** ['level', 'moment_basis', 'localizers', 'solver', 'status', 'primal', 'dual', 'residuals', 'psd_min_eigenvalues', 'receipt']
- **povm_required_keys:** ['m', 'vertices', 'rank', 'local_dimensions', 'shared_state', 'effects_or_frames', 'residual_definitions', 'reported_residuals', 'separate_verifier']
- **residual_formulas:** {'r_H': 'max_{i,u} ||A_i^u - (A_i^u)^*||_F', 'r_PSD': 'max(0, -min_eig(H), max_{i,u} -min_eig(A_i^u))', 'r_sum': 'max_i ||sum_u A_i^u - H||_F', 'r_orth': 'max_{i!=j, u~v} ||A_i^u A_j^v||_F including u=v', 'r_gram': 'max_i ||W_i^* W_i - rho||_F for rank-one frame form', 'r_mask': 'max_{i!=j} ||M o (W_i W_j^*)||_F for rank-one frame form'}
- **numerical_candidate_threshold:** all listed residuals < 1e-12; numerical_only, never exact/proved without exact/rigorous-interval lift
- **exact_code_requirement:** entries exact in Q(i) or rigorous interval enclosures prove PSD, marginals, trace and all confusable zero products
- **clmw_condition:** G=C7 strong-square; H PSD Hermitian Tr H=1; A_i^u PSD Hermitian; sum_u A_i^u=H for every message i; A_i^u A_j^v=0 for every i!=j and u=v or {u,v} in E(G)

## 11. Validation and reproduction

Run only with the locked CPU environment; `-B` prevents bytecode. `validate_compliance_matrix.py` re-reads the five mandatory files plus templates/seeds README, verifies source hashes, exact d=1..16 thresholds, all requirement/test/ambiguity references, all 37 buckets, all path cases, and hashes of outputs; it writes `VALIDATION.json` only in this directory.

```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w08/build_compliance_matrix.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round1/pod6_verifier/agents/lq-p6-w08/validate_compliance_matrix.py
```

