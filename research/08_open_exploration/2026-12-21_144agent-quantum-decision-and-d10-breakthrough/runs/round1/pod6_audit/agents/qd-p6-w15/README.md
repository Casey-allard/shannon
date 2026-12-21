# qd-p6-w15 — Prior-audit lessons learned (verifier, manifests, protected paths, SYNC checklist)

**Purpose.** Read-only distillation of the prior campaign
`research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/`
(Round-2 Pod-6 audit artifacts, `SYNC_01.md/json`, `SYNC_02.md/json`) for the new
campaign `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`. No
Pod-1..5 Round-1 outputs of the current campaign were read. All reads were
read-only; this directory is the only write location.

**Sources read.** `COMMON_BRIEF.md`, `TARGETS.md`, `PRIOR_STATE.md`,
`CERTIFICATE_FORMAT.md`, `checks/README.md` (new campaign); prior
`runs/round2/pod6_audit_round2/{audit_pod1_r2,audit_pod2_r2,audit_pod3_r2,
audit_pod4_lower_r2,audit_pod4_upper_r2,audit_pod5_r2,audit_protected_paths}.json`,
`audit_round2.py`, `build_sync02.py`; prior `SYNC_01.md/json`, `SYNC_02.md/json`;
prior `runs/round1/pod6_verifier/README.md`; live `checks/verify_lower_and_quantum.py --help/--schema`.

---

## 1. Shared verifier quick reference

- Path: `checks/verify_lower_and_quantum.py`; **v1.1.0**; sha256
  `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`;
  selftest **64/64**.
- Always run with `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1` and
  `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, from the campaign root.
- CLI flags (exact):
  - `--selftest` — 64 deterministic positive + intentional-failure fixtures; exit 0 on pass.
  - `--witness PATH` (repeatable) — `discrete_z7` or `continuous_torus` witness JSON.
  - `--manifest PATH` (repeatable) — `npa_degree4`, `povm_code`, or `lean_module` manifest.
  - `--scan-dir DIR` (repeatable) — recursive deterministic discovery; only objects tagged with a recognized `kind` / `manifest_kind` are verified.
  - `--json-out PATH` — also write the same report; stdout is deterministic JSON.
  - `--authorize-pod-scan` — REQUIRED with `--scan-dir` on any
    `runs/round{1,2}/pod{1..5}*` dir (root hard-sync only); otherwise
    `sync_gate.pod_scan_authorized` fails. Pod-6 dirs are unrestricted.
  - `--rerun-lean` — independent kernel replay for `lean_module` manifests (see below).
  - `--schema` — print complete machine-readable interface and exit 0.
- Exit codes: **0** all checked objects pass; **1** any check fails; **2** CLI/usage error.
- Report fields: `ok`, `mode`, `summary`, `results[]` (each with `kind`, `id`,
  `path`, `ok`, `accepted`, `status`, `checks[]`, `details`), `discovery`,
  `selftest` (when requested). `accepted` is the certificate flag; `ok` only
  means the object verified structurally/internally. A valid control can be
  `ok=true, accepted=false`; a positive synthetic fixture can be `ok=true` and
  still must NOT be counted as an official candidate.
- `--rerun-lean` is safe independent replay: it does **not** execute a
  manifest-supplied command. It finds pinned Lean 4.32.2, copies each source to
  a fresh temp dir with appended `#print axioms <decl>` commands, runs
  `lean --json --trust=0 <basename>` with a sanitized environment (no
  `LEAN_PATH`/`ELAN_TOOLCHAIN`), maps messages by `pos.line`, rejects errors /
  sorry warnings / conflicts, runs a baseline `import Init` + `#print axioms`
  check so Init-predefined names fail (`replay.*.not_predefined_in_Init`), and
  compares fresh replay to the saved capture and manifest `axioms` claims.

## 2. Exact formats accepted (v1.1.0 `--schema`)

Strict JSON only everywhere: UTF-8, **no duplicate keys, no NaN/Infinity**,
finite numbers only.

### `discrete_z7` witness
Required: `witness_id` (non-empty, globally unique), `kind`, `d` (JSON int 1..16),
`claimed_M` (JSON int >=1, `== len(points)`), `points`, `source` with non-empty
strings `source.pod`, `source.agent`, `source.method` (optional `notes` string).
`points`: `claimed_M` lists of `d` JSON **integers** (bools/floats/strings
rejected) in `[0,6]`. Duplicates detected on integer tuples. Two independent
methods must both report zero conflicts and agree: big-int bitmask over points
(7^d cell bitmask for d<=10, coordinate-value bitsets for d>10) and direct cyclic
Chebyshev check (`min(|dx|,7-|dx|) <= 1` conflict). `details.bound_certificate`
records exact `Fraction(M) > Fraction("3.2588407547461085")**d` and the minimal
integer target. **`accepted=true` does NOT mean baseline-beating** — check
`bound_certificate.beats_certified_baseline`.

### `continuous_torus` witness
Same required header; `points` coordinates are JSON integers or exact rational
strings `^[+-]?[0-9]+(?:/[0-9]+)?$` (floats/bools/decimals/exponents/whitespace/
zero denominator rejected); exact `Fraction`; every coordinate `0 <= x < 7/2`
exactly; duplicates detected after rational normalisation; every pair has
`max_i min(|dx_i|, 7/2-|dx_i|) >= 1` exactly (distance exactly 1 passes).
Small/medium (`pairs*d <= 2e6`) direct Fraction; larger sets exact integer LCM
scaling (no floats) + deterministic Fraction sampled cross-check; `details.method`
records the route. `details.exact_bound_certificate` gives the exact bound.

### `npa_degree4` manifest (quantum upper)
Required: `manifest_kind`, `claim_id`, `claim_type` (`upper|lower|diagnostic`;
only `upper` can be accepted), `level` (must equal 4; alias fields
`npa_level/degree/moment_degree` and `definition.{moment_degree,degree,npa_degree,level}`
must all agree), `definition` (non-empty string/object/list or explicit
`moment_basis`+`localizers`), `solver` (`{"name":"CLARABEL",...}`; any SCS name or
`scs_only`/`only_scs` flag rejected), `objectives` (`primal`,`dual` finite;
recomputed relative gap `<=1e-6*max(1,|primal|,|dual|)`; declared gap must match),
`residuals` (non-empty map of non-negative finite values `<=1e-6`; at least one
primal key and one dual/duality key, token-classified), `psd_min_eigenvalues`
(non-empty; every value `>= -1e-7`), `dual_receipt` (required for upper:
non-empty `matrices` or numeric `eigenvalues` list; min eig `>= -1e-7`).
Matrices: 2-D finite Hermitian numeric; declared raw `sha256` matches, `shape`
matches, `dtype` matches when present; Hermitian deviation `<=1e-9`; recomputed
min eig `>= -1e-7`; declared `min_eigenvalue` matches within
`1e-6*max(1,|eig|)`; `claimed_dual_objective` matches `objectives.dual`;
`claimed_margin` matches `threshold-dual`; for `upper`, `margin = threshold - dual
>= 1e-6` (default threshold 11.0), `claimed_bound` not below dual beyond tolerance.
Solver status must be one of `optimal`, `optimal_inaccurate`, `solved` (from
`solver.status` or top-level `solver_status`); missing/other fails. `accepted=true`
only if all checks pass AND `claim_type=="upper"`. `lower`/`diagnostic` may be
`ok=true` but `accepted=false` (`checks_passed_non_certificate`). Feasibility alone
is a relaxation control, never an m=11 code proof. Runtime `MaxTime`/non-PSD
garbage is a rejection, not a negative theorem.

### `povm_code` manifest (quantum lower)
Required: `manifest_kind`, `claim_id`, `claim_type` (`povm_m11_code` certificate
or `povm_control` control), `graph` (`C7⊠²`), `m`, `rank`, `local_dimension`,
`sites` (a **permutation of all 49** `[x,y]` vertices in effect-axis order),
`data` (`path` to `.npz` allow_pickle=False, raw `sha256`, `rho_key`,
`effects_key`, optional `vectors_key`).
Arrays: `rho` `(r,r)` Hermitian PSD trace 1, numeric rank `== r == manifest rank`;
`local_dimension >= r`; `effects` `(m,49,r,r)` Hermitian PSD. Convention:
effects are CLMW operators `beta_i^u` on the support of `rho`, i.e.
`sum_u beta_i^u = rho` and `beta_i^u beta_j^v = 0` for confusable pairs — not
Alice POVM effects (`sum_u A_i^u = I`); convert
`beta_i^u = rho^{1/2} (A_i^u)^T rho^{1/2}` or supply `vectors` `(m,49,r)`.
Tolerances: Hermitian/PSD `1e-9`, completeness Frobenius `<=1e-9`, Gram
(vectors vs effects if both) `<=1e-12`, **orthogonality Frobenius `<1e-12`** for
every distinct message pair and every confusable ordered pair `(u,v)` (441
ordered pairs including `u=v`), trace `1e-9`. `accepted=true` only for
`povm_m11_code` with `m==11`, graph `C7⊠²`, and all checks passing; controls
never accepted.

### `lean_module` manifest
Required: `manifest_kind`, `claim_id`, `files` (non-empty list of
`{path:'*.lean', sha256, declarations:[name,...]}`), `lean`
(`{version:'4.32.2', exit_code:0, stdout_path|log_path|print_axioms_output...,
command?:[...]}`), `axioms` (`{declaration: [axiom names]}` matching parsed
output). Static scan rejects the full forbidden blocklist (`sorry`, `admit`,
`axiom`, `sorryAx`, `native_decide`, `bv_decide`, `ofReduceBool/Nat`,
`unsafe`, `partial`, `implemented_by`, `extern`, `csimp`, `trustCompiler`,
`skipKernelTC`, `by_elab*`, `run_cmd/elab/meta/tac/io`, `initialize`,
`macro*`, `syntax`, `elab*`, `simproc`, `addDecl*`, `mkSorry`, `evalExpr/Const`,
`dbg_trace`, `prelude`, parser tools, and `#eval`, `#exit`, `#guard_msgs`,
`#guard_panic`, `#info_trees`, dangerous `set_option` namespaces). Comments and
string/char literals are blanked first; identifier substrings like
`sorry_free` are not flagged. Imports only `Init`/`Init.*`. Every declaration
must be introduced in the submitted source (built-ins cannot be claimed) and
must match `^[\w][\w'.]*$`. Captures may be plain stdout or Lean `--json` JSONL;
strict line-anchored `#print axioms` grammar (primed names, wrapped lists);
conflicting duplicates fail closed. `lean.exit_code == 0`, version contains
`4.32.2`. Parsed axiom set for every declared name must be a subset of exactly
`{propext, Classical.choice, Quot.sound}`, and equal the manifest `axioms` claim.

### New in this campaign: rational Farkas certificate
`CERTIFICATE_FORMAT.md` requires Pod 6 to deliver `checks/verify_rational_farkas.py`
with deterministic selftests. Semantics to verify: exact rational matrices or
polynomials for the symmetry-reduced SDP plus exact rational dual `Y >= 0` (or
exact rational PSD factorization); an exact algebraic identity/Farkas
infeasibility certificate (no float64 eigenvalue or SCS residual); explicit
reconstruction map from symmetry-reduced variables back to the full degree-4
moment/localizer system with hashes of equation/block data; a standalone script
recomputing the certificate deterministically. A CLARABEL/rationalized solve is
only the locator; only the exact object is a proof.

## 3. Verified counts in the prior campaign (audit outcomes)

### Round 1 (SYNC_01)
- Pod 1: 10 recognized `discrete_z7` objects → **2 official new intermediate
  candidates** exact-verified by both methods: d6 **M=1119** (sha256 `53f0c2b0…`)
  and d6 **M=1120** (sha256 `ed86c4fe…`); 6 baseline/control verified; 2 rejected;
  0 baseline beats. w06 r=1 M=1119 was a retracted false positive
  (`CORRECTION_NOTE.md`). A prior "1127" claim had no explicit witness — not
  counted.
- Pod 2: ledger 48 entries → **40/40 explicit witnesses verified** (38/38 torus,
  2/2 discrete); 8 compact/oversized entries handled separately (5 exact
  `(M,d)` below baseline; 3 subgroup H helper certificates with no M claim);
  d11 M=235298 oversized, not re-run, below baseline by exact comparison;
  0 baseline beats. Half-grid rounding lemma `M_torus(d)=alpha(C7^⊠d)`
  independently verified correct (6,216 + 6,132 exact cases, 0 violations).
- Pod 3: **63/63 unique positive explicit witness content groups verified**
  (38 discrete + 25 torus; 91 files); **119/119 non-materialized/compact objects**
  exact-bound-checked, 0 above baseline; 29 negative fixture files → 28 rejected;
  the one accepted `fixtures/negative/discrete_wrong_kind.json` is a
  mathematically valid `continuous_torus` d=1 M=1 witness (kind-mismatch only —
  not a false accept, not a record).
- Pod 4 upper: **0 official `npa_degree4` manifests / 0 accepted**; only 3
  synthetic selftest fixtures under `w11/outputs/selftest_fixtures/`.
- Pod 4 lower: **5 official `povm_code` manifests, all m=10 calibration
  controls** (`ok=true, accepted=false, status=checked_noncertificate`);
  0 accepted m=11 codes; best reported residual ~4.86e-5.
- Pod 5: **24/24 primary modules kernel-clean** under independent pinned Lean
  4.32.2 replay (`--json --trust=0`, sanitized env); **391 declarations**, axiom
  union `{Classical.choice, Quot.sound, propext}`; strict v1.1.0 manifest gate
  accepted **19/24**: w12/w14/w15/w18 had `#eval` diagnostic receipts, w23
  declared `Pod5.p5FloorLemma_indep''` (double prime) instead of actual
  `Pod5.p5FloorLemma_indep'`. w18 only claimed a 100-point subset packing
  (`p5SeedD5Sub_packing`), NOT the full 367-point `decide`.

### Round 2 (SYNC_02)
- Pod 1: 3/3 official witnesses exact-verified, all baseline/alias copies
  (d5 M367 ×1, d6 M1120 ×2). Extra recognized objects: 2 valid baseline copies
  (START d6 M1120 sha256 `1a78e17b…`; w12 d6 M1120) and 2 **rejected
  verifier-output JSONs mis-tagged `kind=discrete_z7`** (failed `schema.source`,
  `schema.points_integer_range`). 0 M>1120, 0 d5 M368, 0 baseline beats.
- Pod 2: ledger 34 → **19/19 official candidates exact-verified** (all d5 M=367
  or M=343; max 367); 15 fixture/control files → 14 negative fixtures rejected,
  1 positive control accepted, 0 expectation mismatches; 0 M=368, 0 beats.
- Pod 3: **6/6 explicit d6 witnesses verified** (4 × M=1120 copies, 1 × M=1119
  base copy, 1 × M=1078 order-49 structured quotient); max M=1120; 0 above; 0 beats.
- Pod 4 upper: 5 `manifest_kind=npa_degree4` objects total: 1 attempted official
  manifest rejected (`solver.status_decisive`, `objectives.primal_dual_agreement`,
  `residuals.bounded`, `psd.min_eigenvalues_bounded`), 1 schema checklist JSON
  with a `manifest_kind` field is **not a manifest**, 3 selftest fixtures
  rejected; **0 accepted certificates**.
- Pod 4 lower: 1 official `povm_code` manifest = m=10 control (`ok=true,
  accepted=false`); **0 accepted m=11 codes; 0 m=11 claim manifests**. Seven
  independent ensemble recomputations (from `.npz` arrays, not manifest prose):
  best polished d6 residual **2.5093447466420672e-06** (min eig beta
  -8.188e-19); corrected GNS `Gc` residual **3.263580081073688e-05**, min eig
  beta 2.581e-06, min eig rho 0.0188078, sum residual 1.082e-16, site variation
  **1.536e-03** (genuinely site-dependent); constant-block `Gu` variant residual
  2.290778307956164e-05 with deviation 1.80e-17. All `>> 1e-12`, not codes.
- Pod 5: **24/24 strict v1.1.0 manifests accepted with fresh pinned
  `--rerun-lean`**; 391 declarations; axiom union `{Classical.choice,
  Quot.sound, propext}`; 0 forbidden static hits; 0 `#eval` in primary modules;
  0 non-Init imports; w23 single-prime present/double-prime absent; master
  torus blow-up declarations present in lead/w11/w20; small kernel witnesses
  d1 M3, d2 M7/M10, d3 M33 verified; d6 M1119/M1120 Lean certificates were
  **NOT completed and NOT claimed**.
- **Round-2 official total: 3 + 19 + 6 = 28/28 exact-verified**, all baseline
  copies / sub-baseline controls; **campaign baseline-beating new records = 0**;
  corridor unchanged `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`;
  quantum bracket `10 <= alpha*(C7⊠²) <= 11` unchanged.
- Retained intermediate records only: d6 M=1119 (sha `53f0c2b0…`), d6 M=1120
  (sha `ed86c4fe…`); both below d6 threshold **M>=1198**.
- **Protected/old paths**: 0 protected-target mtime-newer files; old
  `2026-12-20_..._global-tournament` had 687 mtime-newer files from concurrent
  external Antigravity activity (classified separately, not from Pod 6/this
  campaign); Pod 6 wrote 0 protected or old-tournament paths and ran no git
  commands. Root must do the definitive staged-diff audit before commit.

## 4. Known traps and false-claim patterns

1. **`accepted` is not `beats_certified_baseline` and `ok` is not a certificate.**
   Always inspect `details.bound_certificate.beats_certified_baseline` or exact
   `bound_certificate`; a valid witness below baseline is `ok=true,
   accepted=true, beats_certified_baseline=false` and is NOT a record. Likewise a
   `povm_control` or NPA `diagnostic`/`lower` object can be `ok=true` with
   `accepted=false`.
2. **Copies and aliases counted as "new records".** Round 2 official candidates
   were identical-content copies (same sha256 repeated: d6 M1120 `ed86c4fe…`,
   d5 M367) or sub-baseline (M343, M1078). Deduplicate by sha256; compare against
   the known seed baseline; label baseline/alias copies explicitly.
3. **Verifier-output JSON mistaken for a witness.** Some files carry
   `kind=discrete_z7` but are produce-time verification receipts without the
   `witness_id`/`source`/valid `points` schema; they fail `schema.source`,
   `schema.points_integer_range`. Only top-level schema-complete objects count.
4. **Schema checklist / report JSON mistaken for a manifest.** An object with
   `manifest_kind: "npa_degree4"` but missing required fields
   (`claim_id`, `solver`, `objectives`, `definition`, `dual_receipt`, etc.) is
   rejected (8 failed checks in the prior w09 checklist).
5. **Synthetic selftest fixtures and positive controls counted as official
   candidates.** Segregate by path (`selftest_fixtures/`, `fixtures/`,
   `controls/`); test names beginning `bad_` must fail, `good_`/positive
   controls must pass (`ok=true`) but are never accepted certificates.
6. **Retracted or prose-only "records".** A 2026 prior r=1 M=1119 claim was
   retracted (`CORRECTION_NOTE.md`); a "1127" number existed only as an
   unattained quotient target with no explicit witness. Only explicit points
   passing both exact methods count. Negative/local-search evidence is NOT a
   global optimality proof.
7. **Wrong thresholds / sub-baseline targets.** d8 `12566` and d9 `40948` are
   below the certified baseline (`12566^(1/8)=3.2539`, `40948^(1/9)=3.2544`);
   true baseline-beating thresholds are d7=3904, d8=12721, d9=41455, d10=135093,
   d11=440246, d12=1434689. Verify with exact `Fraction` power comparison, not
   float roots. (The brief's d11 440247 and d12 1434696 do beat baseline.)
8. **Float near-candidates presented as POVM codes.** Orthogonality must be
   `<1e-12` and Gram residuals `<=1e-12`; PSD/Hermitian `>= -1e-9` /
   `<=1e-9`. Recompute directly from `.npz` arrays: Hermitian deviation, min
   eigenvalues of `rho` and every `beta`, completeness `||sum_u beta_i^u - rho||_F`,
   and max cross-product Frobenius over all 441 confusable ordered pairs
   (including `u=v`). Prior best residuals 2.5e-6 / 3.26e-5 are ~6–7 orders above
   threshold. Check site-dependence (Gc ≈ 1.5e-3 variation vs Gu ≈ 1.8e-17):
   a constant-block `Gu` is not the corrected site-dependent `Gc`.
9. **NPA / SDP traps.** SCS-only is rejected (`solver.clarabel_only`); the
   solver status must be decisive; both primal and dual residuals must be
   present and `<=1e-6`; PSD minimum eigenvalues must be `>= -1e-7`; matrix
   hash/shape/dtype/Hermitian must match; primal-dual relative gap `<=1e-6`;
   upper margin `threshold - dual >= 1e-6`; all degree-bearing fields must say
   level 4; `dual_receipt` required for upper. `MaxTime` after 1 iteration with
   non-PSD garbage (4,957-var full K-lift, 22 blocks) is NOT a certificate and
   NOT a negative proof. `max p` is not `alpha*`; exclusion needs Farkas
   infeasibility or a `D<=0` mapping. The full K export also had structural
   defects: 749,500 stored nnz vs 269,877 true, 552 valid zero rows missing in
   orbits X=3, E+177, T+186=372 cols, 23/44 inequalities rank-redundant.
10. **Lean metadata traps.** `#eval` diagnostics in a primary module fail the
    expanded static scan (move to non-manifest diagnostic files); declaration
    names in the manifest must exactly match actual source declarations
    (single vs double prime typo); do not count `#eval` receipts as proofs; do
    not claim a theorem that was only stated/planned (w18 only 100-point subset
    vs full 367 `decide`; d6 M1119/M1120 Lean cert not completed). Never edit
    `ShannonC7/`; never use `native_decide`/`sorry`/`admit`/custom `axiom`.
    `--rerun-lean` replays the source, not the manifest command; still inspect
    `#print axioms` log and kernel exit status.
11. **`--scan-dir` without `--authorize-pod-scan`** returns a sync-gate failure
    on Pod-1..5 dirs — do not misread as clean scan; a missing dir or zero
    recognized candidates also fails (`scan.dir_exists` /
    `scan.candidates_found`), never silent success.
12. **Protected-path mtime noise from concurrent external agents.** The old
    `2026-12-20_..._global-tournament` directory was being written concurrently
    by external Antigravity activity (687 newer files). Record per-target counts
    and classify separately; never attribute external writes to Pod 6 or the
    campaign, and never let that noise hide a nonzero protected-path count.
    Teammates run no git; root alone performs the definitive staged-diff check.
13. **Housekeeping.** No `__pycache__`, `.pyc`, or compiled binaries left in the
    repo; `scratch/` empty; CPU-only (`CUDA_VISIBLE_DEVICES=""`); no installs;
    only write inside your assigned dir.

## 5. Protected-path audit structure (prior implementation)

- Method: filesystem mtime scan; **no git commands run by Pod 6**.
- Cutoff: campaign `README.md` mtime minus 60 s
  (`cutoff_epoch = 1797818066.830473` in the prior campaign).
- Targets scanned (prior): `ShannonC7`, `papers`, `RESULTS.md`,
  `research/02_discovery_stages`, `research/05_exact_theta_stages`,
  `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament`.
- Output `audit_protected_paths.json` keys: `method`, `cutoff_epoch`,
  `protected_and_old_tournament_paths_scanned`, `newer_files_found[]`
  (`{path, mtime, mtime_ns}`), `count`, `newer_file_counts_by_target`,
  `protected_paths_only_count`, `old_tournament_mtime_newer_count`,
  `interpretation`, `pod6_writes[]`, `note`.
- Prior result: `count=687`, `protected_paths_only_count=0`,
  `old_tournament_mtime_newer_count=687` (external), Pod 6 wrote 0 protected /
  0 old-tournament paths. Root action: verify final staged diff has zero
  protected paths and zero old-tournament paths before commit.
- **New campaign additions:** also treat the prior
  `2026-12-21_144agent-lower-and-quantum-breakthrough/` as read-only/protected;
  scan it alongside the five protected targets, old tournament, and (if
  present) any other concurrent campaign. Report each target's newer-file count
  separately (protected vs old/concurrent). Keep `pod6_writes` list explicit.

## 6. What the new `SYNC_01` / `SYNC_02` should check

### Both syncs — metadata & format
- JSON header: `sync` (`SYNC_01`/`SYNC_02`), `campaign` name, `tree` ID, `tasks`,
  `shared_task`, `hard_sync` (1/2), `round` (optional for SYNC_01), `generated_by`,
  `generated_utc`, `verifier{path, version:"1.1.0", sha256, selftest, audit_driver}`;
  Markdown counterpart with same facts and per-pod verdicts.
- Executive fields: certified corridor before/after, baseline, upper bound,
  `corridor_movement` flags, `baseline_beating_new_records`, definite survivors
  (empty unless real), `alpha_star_c7_sq` / quantum bracket and decision status,
  Lean strict accepted / declarations / axiom union; `failed_or_blocked_items[]`;
  `pods{...}` each with headcount, verified counts, verdict; `artifacts{...}`;
  `protected_paths_audit{...}`. SYNC_01 also `structural_results_verified[]` and
  `round2_reallocation[]` with concrete orders (no arbitrary time/compute caps,
  no quit/pause talk). SYNC_02 sets `definite_survivors` and final totals.
- Record `generated_by`; mark shared task complete only after delivery.

### Both syncs — independent re-audit (fresh run, read-only)
- Run pinned verifier `--selftest` (expect 64/64, exit 0) and confirm sha256
  `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d`.
- Load each pod's report/ledger AND recursively discover recognized objects with
  strict JSON (`vlq.loads_strict`) + dispatch by `kind`/`manifest_kind`
  (`verify_discrete`, `verify_torus`, `verify_npa`, `verify_povm`, `verify_lean`).
  Reconcile counts: official candidates vs fixtures/controls vs copies/aliases
  vs non-witness JSONs. Deduplicate by sha256 and path.
- For every candidate: record `ok`, `accepted`, `failed_checks`, `sha256`, `d`,
  `M`, and exact `bound_certificate`. Compute exact
  `Fraction(M) > Fraction("3.2588407547461085")**d`; target thresholds
  d7=3904, d8=12721, d9=41455, d10=135093, d11=440246, d12=1434689.
- Negative fixtures must be rejected; positive controls accepted as
  `ok=true` but never as `accepted=true` certificates; selftest fixtures never
  counted as official candidates.
- Recompute Lean via `--manifest ... --rerun-lean --json-out ...` for every
  `lean_module`; parse declarations/axioms; verify 0 forbidden static hits,
  0 `#eval` in primaries, Init-only imports, declaration names exist in source
  and are not Init-predefined, axiom union subset allowed.
- Audit protected paths + hygiene (no git by teammates; only allowed dirs;
  no `__pycache__`/`.pyc`/binaries; `scratch/` empty; pod dirs complete with
  `submission.json`, `README.md`, scripts/outputs).
- Check kill-list / closed-bucket compliance (d5 M367 & d6 M1120 local polishing
  in K5 Bragg frame forbidden; circulant/skew-circulant d6..9 forbidden;
  non-symmetric Haemers minrank C7^2; single-copy CLP slice rank; Bukh–Cox k=2;
  unreduced 4,957-var CLARABEL K-lift with max-p; any closed Bucket 1–37
  mechanism re-proposed).

### New campaign specifics to verify each round
- **Pod 1 (new, quantum upper):** four prior blockers actually fixed: (i)
  symmetry quotient by `Aut(C7⊠²)=D7 wr S2` (order 392) and `S11` measurement
  permutation; remove explicit-zero bloat, 552 missing zero rows, 23 redundant
  inequalities; (ii) direct m=11 feasibility/Farkas rather than max-p; (iii)
  CLARABEL or high-precision conic + rationalized/interval-certified dual
  `Y>=0` (no float-only or SCS-only); (iv) Gap Lemma strip inequality
  (`Tr V_P<=3`, `S_a>=1`, d>=4) honestly tracked. Verify any rational Farkas
  package with `checks/verify_rational_farkas.py` (exact Q identity +
  reconstruction map + hashes + deterministic script); accept `npa_degree4`
  only via shared verifier. Do NOT accept max-p objective as alpha*.
- **Pod 2 (new, quantum lower):** corrected site-dependent GNS `Gc` polished,
  d=7..11 local dimensions (esp. d=7 Weyl–Heisenberg/Z7^2-covariant),
  non-commuting projective reps. Recompute Gram/orthogonality/PSD from arrays;
  only `<1e-12` survivor counts as numerical, and a claim resolving alpha*
  needs an exact cyclotomic/algebraic lift over Q(zeta7). No float-only m=11 claim.
- **Pod 3 (new, lower bound):** d10 from verified M=134705
  (sha256 `c44357cbb4a71cdf5e30f682dcff8019fe9c1ce9e474cad2d481fe3575c1027b`;
  only 388 short of 135093) and non-K5 twisted/multi-domain constructions in
  d=7,8,9,11,12. Every record must be explicit integer coordinates verified
  0-conflict by both exact methods; d8 12566 / d9 40948 are milestone markers
  only (below baseline). Check no inflated claims from sub-baseline lifts.
- **Pod 4 (new, upper frontiers):** only mechanisms not closed by Buckets 1–37
  or exp168–173 (asymptotic spectrum / Strassen–Zuiddam–Vrana duals; higher-order
  Lasserre/Schrijver `vartheta'` on C7⊠3 (343 vertices, D7 wr S3 order 2058,
  ceiling vs theta(C7)^3=36.517); asymmetric subrank/slice-rank beyond
  single-copy CLP). Confirm each proposed mechanism states which closed
  assumption it breaks; no re-run of closed families; honest status labels.
- **Pod 5 (new, Lean):** O(M) spatial-bucket independence checkers for d5 M367,
  d6 M1120, d10 M134705 (+ any new Pod3 record), and exact rational
  PSD/Cholesky Farkas verifier; pure Lean 4.32.2 Init-only (optionally
  `Init.Omega` if prior policy allows), zero `#eval`, zero `native_decide`, no
  `sorry`/`admit`/custom axiom, axioms subset `{Classical.choice, Quot.sound,
  propext}`, compile logs + complete `#print axioms`, never edit `ShannonC7/`.
- **Pod 6 (new):** deliver `checks/verify_rational_farkas.py` with deterministic
  selftests (exact rational Q, not float residual); two hard syncs; doc-format
  manifests `npa_degree4` / `povm_code` / `lean_module` / rational Farkas.

### Evidence discipline / labels
- Status vocabulary: proved (Lean), proved (written proof), computer-assisted
  (exact arithmetic), numerical, refuted, conjecture. No prose-only claims; no
  float-only records; label partial/negative results honestly (local/bounded
  evidence is not global optimality; a `MaxTime`/solver failure is not a proof).
- Every agent writes only under its own `runs/round1/.../agents/<agent>/`
  directory with `submission.json`, `README.md`, runnable scripts, and captured
  outputs; pod ROSTER counts exactly 24; Pod 6 reports are read-only audits and
  never modify Pod 1–5 or master-map files.
