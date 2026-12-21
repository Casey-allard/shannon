# SYNC_01 — independent adversarial audit of Round 1

**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
· **Base commit:** `a5a45703` · **Tree:** `a7e8c2de89848c9d` · **Shared task:** `task-40`
· **Auditor:** `qd-pod6` (Pod 6, 24 = lead + 23 direct workers)
· **Generated:** 2026-12-21 (America/New_York)
· **Machine-readable companion:** `SYNC_01.json`
· **Round-1 isolation lifted by explicit root `SYNC_01` signal.** Pods 1–5 were
read read-only; no Pod 1–5 file was modified. Pod 6 wrote only its own
`runs/round1/pod6_audit/**`, `SYNC_01.md`, `SYNC_01.json` (and its earlier
`checks/verify_rational_farkas.py`).

## 0. Executive verdict (no overclaim)

- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <=
  3.3176672073940954`.
- **Quantum bracket unchanged / undecided:** `10 <= alpha*(C7⊠²) <= 11`.
- **Verified baseline-beating lower-bound witnesses: 0.** No new record above
  the certified lower bound; all Pod 3 verified witnesses are below their
  per-dimension baseline-beating thresholds.
- **Accepted `alpha*<=10` certificates: 0.** No accepted `npa_degree4`, no
  accepted `rational_farkas` exclusion, no CLARABEL/high-precision primal-dual
  certificate.
- **Accepted m=11 POVM codes: 0.** The two `povm_code` results that the pinned
  v1.1.0 verifier marks `accepted=true` are Pod 2's intentional
  `CAVEAT-PROBE-not-a-claim` missing-data/null-data probes (the known v1.1.0
  missing-`data` bypass); the independent strict POVM gate rejects both
  (`data_not_object`) and counts **0**.
- **Lean:** all 24 official Pod 5 manifests re-run fresh with pinned
  `--rerun-lean` (Lean 4.32.2, sha256 `1b370cfc…6554`, commit `f3b06c70…580c`).
  Kernel replay is valid for **24/24** (exit 0, no problems, all declarations
  printed, parsed axioms match capture, axiom union `{propext, Classical.choice,
  Quot.sound}`). 23/24 pass the pinned verifier directly; the one exception
  (`qd-p5-w09`) is a **verifier false-negative artifact** (`baseline_clean`,
  Lean `maxErrors=100` truncation), resolved by a chunked `import Init`
  baseline check: **214/214 declarations unknown in Init, 0 problems**.
- **Lower-bound verification:** independent JSON walk of Pod 3 found **87
  `discrete_z7` files** (the Pod report says 78 catalogued), **72 unique raw
  sha256**, **47 unique canonical point sets**. **44 unique point sets are
  exactly verified valid** (39 small/medium + 5 large via exact structural
  checks); **3 invalid provisional d10 sets are rejected/quarantined**.
- **New verified below-baseline intermediates (not corridor moves):**
  d9 **M=39652** (+16 over prior 39636), d11 **M=411232** (heterogeneous Gao
  d5×d6), d12 **M=1352762** (product 367×3686). d10 **M=134753** is a
  recovery/equal of the prior BPZ record, not a new world record; d10 seed
  **M=134705** verified. All are far below baseline thresholds (d9 threshold
  41455, d11 440246, d12 1434689, d10 135093).
- **Rosters:** every Pod 1–5 reports headcount **24** with **24 agent dirs**,
  **24 `submission.json`**, **24 `README.md`** (verified from the filesystem
  inventory); all five `POD_REPORT.md/json` present.
- **Protected paths:** all observed drift is confined exclusively to the
  externally-active protected `2026-12-20_..._144agent-global-tournament/`
  subtree (`runs/round2_agy`); the other six protected roots (including
  `ShannonC7`, `papers`, `RESULTS.md`, `research/02`, `research/05`, prior
  2026-12-21 campaign) have **zero diffs**. Pod 6 wrote no protected path.

## 1. Verifiers and audit method

| Verifier | Version / sha256 | Fresh selftest |
| :--- | :--- | :--- |
| `checks/verify_lower_and_quantum.py` | v1.1.0 / `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d` (unchanged from base) | **64/64** |
| `checks/verify_rational_farkas.py` | v1.0.1 / `37bf62ac72620182d21b461e46c71d8061b3ae007230a9720698d8e554d72232` | **47/47** + parser/PSD units + exhaustive exact 3×3 **729/729** |

**Fresh output ledger:** `runs/round1/pod6_audit/out/audit_round1/audit_round1.json`
(driver `runs/round1/pod6_audit/scripts/audit_run1.py`; exact grid helper
`scripts/pinned_grid_check.py`).

**Witness deduplication and expensive witnesses.** Pod 3's 87 discrete files
reduce to 72 unique raw sha256 and 47 unique canonical point sets `(d, sorted
points)`. Every unique small/medium set was verified fresh with the pinned
verifier in parallel batches (6 workers). Five sets are large:

- `d=11, M=411232` (non-product heterogeneous Gao): verified with the pinned
  verifier's own exact `conflict_bigint_grid` algorithm in a fresh process
  (7^11-cell big-int shifts, 9.8 s, exact False/None) **and** the Pod-3 w23
  independent exact `boxsum` checker freshly re-run (accepted, no conflict).
- `d=11, M=411040` (two distinct canonical sets): pinned `conflict_bigint_grid`
  exact check (11.7 s / 10.1 s) + exact Cartesian-product decomposition
  (`1120×367` or `367×1120`) + fresh pinned verifier on both factors + fresh
  w23 boxsum (accepted).
- `d=12, M=1352762` (two distinct canonical sets): exact Cartesian-product set
  equality verified (splits `3686×367` and `367×3686`; set product equality
  checked exactly), both factors verified fresh with the pinned verifier
  (d7 M=3686, d5 M=367), and fresh w23 boxsum exact checker accepted both
  (4.4 s / 4.1 s inner). The pinned verifier's default d>10 path is impractical
  at this size (d11 M=411040 alone takes ~29m33s per Pod 3 w21); the exact
  product + factors + independent second exact implementation are rigorous.

**Compensating gates for known pinned v1.1.0 defects.** (The pinned verifier
was not edited; its hash remains the documented base copy.)

1. `povm_code` with missing/null/non-object `data` falsely accepts as
   `verified_m11_code` (w01 F4 / w05 F1). Every v1.1.0-accepted POVM result was
   independently re-gated from the manifest/array files; only the two Pod 2
   caveat probes are accepted by v1.1.0 and both are rejected by the strict
   gate → **0 counted m11 codes**.
2. `npa_degree4` can be accepted from self-declared float values/eigenvalue
   lists with no matrix files. No NPA manifest was accepted here; an accepted
   NPA would still be numerical evidence, not exact proof. Exact exclusion
   requires `rational_farkas`.
3. Lean captures are trusted without `--rerun-lean`; all 24 official manifests
   were replayed fresh with pinned Lean, and the pinned binary identity was
   checked from the replay details. One manifest (`w09`) fails a verifier
   baseline-hygiene check due to Lean `maxErrors=100` (see §2 Pod 5).
4. `--scan-dir` skips malformed JSON silently; our independent classification
   walk found **0 unparseable candidate-like JSON files** across Pods 1–5.
5. `rational_farkas` `accepted` proves infeasibility only of the manifest's
   supplied exact system; model binding to the C7⊠² degree-4 system remains a
   producer-side/audit obligation (no accepted certificate this round).

## 2. Pod-by-pod audit

### Pod 1 — quantum upper (`pod1_quantum_upper`)

- **Roster/deliverables:** headcount 24; 24 agent dirs; 24 submissions; 24
  READMEs; `POD_REPORT.md/json` present.
- **Outcome:** honest negative — **no alpha*≤10 certificate**, no exact/rational
  Farkas dual, no CLARABEL or high-precision solve; four blockers addressed per
  report (explicit zeros cleaned to 269,877 nnz; 552 structural zero variables
  eliminated; "23 redundant inequalities" claim **retracted**; max-p replaced
  by direct feasibility/Farkas).
- **Manifests re-run:**
  - `agents/qd-p1-w10/outputs/schema_checklist_npa_degree4.json` —
    `npa_degree4` diagnostic checklist: **rejected** by pinned verifier
    (missing `claim_id`/solver/level/definition/objectives etc.); not a
    certificate.
  - `agents/qd-p1-w10/outputs/pod1_diagnostic_package/rational_farkas_diagnostic_manifest.json`
    — `rational_farkas`, claim_type `diagnostic`: Pod 6 v1.0.1 parsed the full
    K-lift system exactly (66 PSD blocks = 22 K-blocks + 44 1×1 inequality
    slack blocks; 4,379 equations; 53 free variables; max block 96; 38,265 PSD
    entries), verified all 66 slack blocks PSD, and rejected only
    `farkas.dual_objective_negative` because `y = 0` gives `y·rhs = 0`
    (margin 0). This is a **useful system-packaging dry run, not an exclusion
    certificate**.
  - `agents/qd-p1-w10/outputs/schema_checklist_rational_farkas.json` —
    incomplete schema checklist: rejected (`claim_id` missing).
- **No accepted certificate, no accepted NPA manifest, no baseline move.**
- **Evidence/retractions noted:** SCS runs are diagnostics only (min PSD eig
  ≈ −5×10⁻⁵ etc.); CLARABEL cleaned run did not complete an iteration; prior
  row-major svec vs CLARABEL column-major issue recorded; V_Q Gram localizer
  probe is a Round-2 lead only (reported SCS max-p ≈ 0.00016974 after 158 s,
  still decreasing, min eig −1.28×10⁻⁵).

### Pod 2 — quantum lower (`pod2_quantum_lower`)

- **Roster/deliverables:** headcount 24; 24 agent dirs; 24 submissions; 24
  READMEs; `POD_REPORT.md/json` present.
- **Outcome:** honest negative — **no m=11 code**, no residual `<1e-12`, no
  accepted m=11 manifest; `alpha*(C7⊠²)` bracket unchanged.
- **All 22 `povm_code` manifests re-run fresh with pinned v1.1.0:** 10
  `ok=true` (controls, `accepted=false`), 12 rejected (negative tests, m=11
  near-candidates, tampered hash, controls failing orthogonality). **2
  `accepted=true`** are exactly:
  - `agents/qd-p2-w21/outputs/tests/manifest_CAVEAT_PROBE_no_data_key.json`
  - `agents/qd-p2-w21/outputs/tests/manifest_CAVEAT_PROBE_null_data.json`

  Both have `claim_id` explicitly `CAVEAT-PROBE-not-a-claim`, are intentional
  reproductions of the v1.1.0 missing-`data` bypass, and are rejected by the
  independent strict POVM gate (`data_not_object`). **Counted m11 codes: 0.**
- **Independent best-residual recomputation** (`audit_round1/pod2_best_recompute.json`,
  array `agents/qd-p2-w02/outputs/best/rlbfgs_d7_r49_best_arrays.npz`,
  sha256 `c86ebda8…a6234`): residual_metric **1.638784746466563e-6**
  (= max completeness 4.94e-16, cross-product Frobenius max 1.6388e-6 at
  i=0,j=6,u=v=45), min eig β −8.13e-19, min eig ρ 0.009788186, trace ρ = 1,
  hermitian errors 0. **Not feasible at 1e-12**; matches the reported best.
- Report-level structural result: exact covariant no-go `m≤7` for full
  Z7²-covariant d=7 ensembles (not re-proved here); prior polished d4/d5/d6/Gu
  artifacts identified as uniform `β=ρ/49`; corrected Gc formula documented.
- **No accepted m11 code, no corridor move.**

### Pod 3 — lower bound (`pod3_lower_bound`)

- **Roster/deliverables:** headcount 24; 24 agent dirs; 24 submissions; 24
  READMEs; `POD_REPORT.md/json` present.
- **Witness inventory:** 87 `discrete_z7` JSON files → 72 unique raw sha → **47
  unique canonical point sets**. All **44 non-quarantined sets are exactly
  verified valid**; **3 invalid provisional d10 sets are rejected** by the
  pinned verifier (both independent methods report conflicts):
  - `agents/qd-pod3/rejected_artifacts/witness_d10_M135002_cavity_ext_REJECTED.json`
    (M=135002; also fails `schema.source`),
  - `agents/qd-p3-w03/INVALID_bug_mask_cavity/qd-p3-w03-d10-M135002-cavity-ext-v1.json`,
  - `agents/qd-p3-w03/INVALID_bug_mask_cavity/qd-p3-w03-d10-M135036-cavity-lns-v1.json`.

  These are excluded from survivor counts and remain quarantined. (The 6
  auxiliary `discrete_z7` JSONs under Pod 5 are internal fixtures/templates
  without valid `source`; 5 are zero-conflict subsets, 1 is a deliberate
  synthetic duplicate; they are not claims and are not counted.)
- **Best verified witness by dimension (all exactly verified, all below
  baseline thresholds):**

  | d | best verified M | threshold | beats baseline? | note |
  |---:|---:|---:|:---:|:---|
  | 12 | 1,352,762 | 1,434,689 | no | product 367×3686; two distinct canonical sets verified |
  | 11 | 411,232 | 440,246 | no | heterogeneous Gao d5×d6; pure product best 411,040 verified |
  | 10 | 134,753 | 135,093 | no | recovery/equal of prior BPZ; 340 short; 134,705 seed also verified |
  | 9 | 39,652 | 41,455 | no | +16 over prior 39,636; below threshold |
  | 8 | 12,143 | 12,721 | no | seed |
  | 7 | 3,686 | 3,904 | no | seed |
  | 6 | 1,120 | 1,198 | no | seed |
  | 5 | 367 | 368 | no | seed |
  | 4 | 108 | 113 | no | seed |
  | 3 | 33 | 35 | no | below baseline^3 = 34.609 |
  | 2 | 10 | 11 | no | |
  | 1 | 3 | 4 | no | |

- **Verified new below-baseline intermediates:** d9 M=39652, d11 M=411232,
  d12 M=1352762. **d10 M=134753 is not a new record** (equal of prior BPZ).
- **Baseline-beating witnesses: 0.** Retractions confirmed: provisional
  M=135002 (lead) and M=135002/135036 (w03) invalid from a 2-D mask bug;
  quarantined and rejected.
- Pod 3 reported "78 witnesses catalogued"; our full walk found 87 JSON files
  (extra copies/inputs/factors included), 47 unique point sets — all accounted
  for.

### Pod 4 — upper frontiers (`pod4_upper_frontiers`)

- **Roster/deliverables:** headcount 24; 24 agent dirs; 24 submissions; 24
  READMEs; `POD_REPORT.md/json` present.
- **Candidate artifacts to re-run:** **none** — independent walk found 0
  `discrete_z7`, 0 `continuous_torus`, 0 `npa_degree4`, 0 `povm_code`, 0
  `lean_module`, 0 `rational_farkas` manifests.
- **Outcome:** no corridor move; no new upper bound below `vartheta(C7)`;
  **zero live candidates**. Fractional Haemers over F_p (p∈{2,3,5,7,11})
  killed/pinned at (7/2)^k; non-Lovász quantum functionals killed; higher
  `vartheta'(C7^3)=vartheta(C7)^3=36.51728326918374` reported exact (no gap at
  level 1; verified value against `(7cos(pi/7)/(1+cos(pi/7)))^3`); Lasserre-2
  C7^3 model built but not solved; tensor/rank methods killed.
- **Corrections recorded in report:** true group orders `|D7 wr S3|=16464` and
  `|C7 wr S3|=2058` (brief's 2058 was the rotation-only group);
  Bucket-27 `theta_3` printed value ~5.73e-4 loose vs true ~35.1273;
  exp168–173 absent from checkout; w11/w13/w15 errata.
- **Audit limitation:** theoretical kills/errata reviewed from report/evidence;
  no candidate artifact existed to re-run; no independent re-solve of killed
  mechanisms.
- **Carry-forward:** no live upper-bound candidate; redirect capacity.

### Pod 5 — Lean certification (`pod5_lean`)

- **Roster/deliverables:** headcount 24; 24 agent dirs; 24 submissions; 24
  READMEs; `POD_REPORT.md/json`; `LEAN_INVENTORY.json/md` present.
- **Official Lean manifests:** 24 (23 workers `agents/qd-p5-wXX/lean_manifest.json`
  + lead `agents/qd-pod5/lean_manifest.json`), each re-run fresh with
  `--manifest … --rerun-lean` under pinned Python/Lean. **23/24 accepted
  directly.** The remaining manifest (`agents/qd-p5-w09/lean_manifest.json`,
  214 declarations, 7-block d10 M=134705 certificate) **passes kernel replay**
  — all replay checks true: pinned Lean identity (sha256 `1b370cfc…6554`,
  commit `f3b06c70…580c`, version 4.32.2), file exit 0, no problems, not
  predefined in Init, all declarations printed, capture-parsed axioms match
  replay. Its only failed check is `replay.file[0].baseline_clean`: the pinned
  verifier's single-invocation `import Init` sanity check emits 214 `#print
  axioms` lines, and Lean's default `maxErrors=100` stops after 100 unknown-
  constant errors, so the remaining 20 lines have no messages and are flagged
  `baseline_unexpected`. A **chunked Init check** (6 chunks of ≤40) shows
  **214/214 unknown in Init, 0 problems, baseline clean**:
  `runs/round1/pod6_audit/out/audit_round1/pod5_lean/w09_chunked_baseline.json`.
  This is a verifier false-negative, not a soundness/proof failure.
- **Axioms/static hygiene:** manifest axiom mapping 1,442 entries; fresh
  parsed-axiom union `{Classical.choice, Quot.sound, propext}`; no custom or
  forbidden axioms; no forbidden static tokens accepted. (Pod report's 1,436
  declaration tally differs slightly from our 1,442 manifest-declaration
  entries; 1,413 unique names because some modules share declarations. No
  material claim depends on the tally.)
- **Excluded auxiliary JSONs:** 14 non-official `lean_module` JSONs
  (templates/scratch/synthetic/export demos/w13 mis-tagged submission) were
  not treated as official manifests; 6 auxiliary `discrete_z7` fixture files
  are not claims.
- **Reported kernel certificates (existing intermediate seeds, below baseline
  thresholds):** d5 M=367 (two independent methods + lead), d6 M=1120, d8
  M=12143, d10 M=134705 (lead + independent w09); generic bucket checker
  soundness/completeness/generic format; rational PSD/Cholesky/Farkas/
  Q(ζ7)/POVM-gram verifier modules ready. **No new record / no corridor move
  claimed.** No concrete Pod-1 dual or Pod-2 POVM existed to instantiate.

## 3. Aggregate counts

| Item | Count |
| :--- | ---: |
| Verified unique lower-witness point sets (Pod 3) | **44** |
| — small/medium unique sets (fresh pinned verifier) | 39 |
| — large unique sets (exact structural/grid/boxsum) | 5 |
| Rejected/quarantined invalid point sets (Pod 3) | 3 |
| Baseline-beating verified witnesses | **0** |
| `npa_degree4` checked / accepted | 1 / 0 |
| `rational_farkas` checked / accepted | 2 / 0 |
| `povm_code` checked / accepted by v1.1.0 | 22 / 2 (both CAVEAT probes) |
| POVM m=11 codes counted after strict gate | **0** |
| Official `lean_module` checked / accepted by v1.1.0 rerun | 24 / 23 |
| Kernel-replay-valid Lean manifests (w09 artifact resolved) | **24 / 24** |
| Pod 4 candidate manifests/witnesses | 0 |
| Protected roots with zero diffs (excluding concurrent tournament) | 6 / 6 |

Thresholds confirmed by Pod 6 w18 (95/95 exact assertions): d7 3904, d8 12721,
d9 41455, d10 135093, d11 440246, d12 1434689; d8 12566 and d9 40948 are below
the certified baseline.

## 4. Protected/old path audit

- Re-ran Pod 6 w13 mtime/stat check and w14 content-hash compare against the
  pre-sync baselines (see `audit_round1/protected_mtime_check.json`,
  `audit_round1/protected_content_compare.json`).
- **Content diff:** baseline 17,340 entries (17,338 regular files, 1.143 GB) →
  current 17,637 entries; added 298, removed 1, modified 9, metadata-only 21.
  **All of these are inside the concurrent protected
  `2026-12-20_..._144agent-global-tournament/`** (external writer active in
  `runs/round2_agy`, observed during and after baseline). Per-target diffs for
  `ShannonC7`, `papers`, `RESULTS.md`, `research/02_discovery_stages`,
  `research/05_exact_theta_stages`, and the prior `2026-12-21` campaign are
  **all zero**.
- **mtime diff:** baseline 19,590 entries → current 19,949; added 360, changed
  29, removed 1 — likewise all under the concurrent tournament subtree.
- **Pod 6 wrote no protected path.** Root should perform the definitive staged
  diff check before committing (no git commands by Pod 6; w14 earlier reported
  one read-only `git status --short | head -3` slip during hygiene, no state
  change).

## 5. Retractions / quarantine ledger

| Source | Artifact | Status |
| :--- | :--- | :--- |
| Pod 3 lead | d10 M=135002 provisional witness | invalid (2-D bitmask typo); quarantined; pinned verifier rejects |
| Pod 3 w03 | d10 M=135002, M=135036 | invalid (2-D mask bug); quarantined; pinned verifier rejects both |
| Pod 1 | prior "23 of 44 inequalities removable" | retracted; rank 21 ≠ semantic redundancy; model keeps 44 rows |
| Pod 1 | prior w04 shift bug; prior w06 row-major svec vs CLARABEL column-major | retracted/corrected in report |
| Pod 4 | early group orders / theta values / orbit counts | errata recorded in report |
| Pod 5 | w09 `baseline_clean` | verifier `maxErrors=100` artifact; kernel replay & chunked Init check clean |

## 6. Round-2 reallocation recommendations

1. **Pod 1 (primary quantum upper lead):** continue the strengthened degree-4
   model with the validated omitted V_Q Gram localizer blocks `K_V` (10 blocks,
   13,552 svec rows; reported SCS max-p 0.00016974 after 158 s, still
   decreasing, min eig −1.28×10⁻⁵). Converge high-precision / CLARABEL
   (COLUMN-major svec for PSD cones) or direct m=11 feasibility/Farkas; if a
   dual is found, rationalize into `checks/verify_rational_farkas.py` and then
   kernel-certify with Pod 5. SCS numbers remain diagnostics only.
2. **Pod 2 (redirect):** stop bulk polishing of near-uniform GNS candidates
   (best 1.6388e-6, ~6 orders above 1e-12, drifting to uniform floor); exact
   Z7²-covariant d=7 no-go `m≤7`. Keep a small exact Q(ζ7) construction cell;
   redirect the bulk to Pod 1 strengthened-model rebuild/high-precision support
   and Pod 3 d10 seed construction, or rational-certificate instantiation with
   Pod 5.
3. **Pod 3:** strongest baseline route is **d10**: verified M=134753 needs
   **+340** to 135093 (~0.25%). Attack the missing object — a d5 367-code/gadget
   with ≥21 compatible private pairs for the Gao product (binary Gao ceiling
   135089 with t≤20; need t1·t2 ≥ 404), alternate d5 gadget families, the four
   open size-358 cosets / giant c≤2 cavity MILP. Keep d9 39652, d11 411232,
   d12 1352762 as verified intermediates only. Do not re-polish d5 367 / d6
   1120.
4. **Pod 4:** no live candidates, no corridor move. Close the frontier sweep;
   redirect exact-algebra/SDP seats to Pod 1 V_Q strengthened-model
   certification / Pod 5 rational certificate instantiation; do not re-run
   closed Buckets 1–37 families.
5. **Pod 5:** rational-certificate readiness — instantiate exact rational
   PSD/Cholesky/Farkas kernel certificate as soon as Pod 1 supplies a rational
   dual; kernel-certify any new Pod 3 record (target d10 ≥135093); keep generic
   bucket compiler ready. Note the w09 verifier chunking artifact (not a proof
   issue).
6. **Pod 6:** proceed to Round 2 independent audit and `SYNC_02`.

## 7. Audit limitations / notes

- Pod 4 theoretical kills/corrections were reviewed from report/evidence; no
  candidate artifact existed to re-run and no independent re-solve of killed
  mechanisms was attempted.
- Pod 3 d11/d12 pinned verifier default path was not completed (d11 M=411040
  ~29m33s per w21; d12 impractical). Exact structural product + factor
  verification, the pinned verifier's own exact big-int grid algorithm (d11),
  and the independent Pod 3 w23 exact boxsum checker were run freshly; all
  agree. All 39 small/medium unique sets were verified with the pinned verifier
  directly.
- Pods 1–3 numerical solver claims (SCS/CLARABEL diagnostics, near-candidate
  residuals) were not re-solved except Pod 2 best d7/r49 residual; none were
  accepted as certificates.
- Auxiliary templates/fixtures were excluded from claim counts as documented.
- Full evidence: `runs/round1/pod6_audit/out/audit_round1/` plus per-pod
  reports under `runs/round1/pod*/POD_REPORT.md`.
