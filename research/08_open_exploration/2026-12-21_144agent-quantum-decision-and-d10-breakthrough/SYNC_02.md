# SYNC_02 — final independent adversarial audit of Round 2

**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
· **Base commit:** `a5a45703` · **Tree:** `a7e8c2de89848c9d` · **Shared task:** `task-40`
· **Auditor:** `qd-pod6` (Pod 6, 24 = lead + 23 direct workers; no new agents in Round 2)
· **Machine-readable companion:** `SYNC_02.json` · **Supersedes:** `SYNC_01` where
Round-2 corrections/retractions apply
· Pods 1–5 read-only; Pod 6 wrote only `runs/round2/pod6_audit/**` and
`SYNC_02.md/.json` (plus its previously owned `checks/verify_rational_farkas.py`,
upgraded to v1.1.0 for sparse large systems before the Round-2 freeze).

## 0. Executive verdict (final, no overclaim)

- **Certified corridor unchanged:** `3.2588407547461085 <= Theta(C7) <=
  3.3176672073940954`. **No corridor movement in Round 2.**
- **Quantum bracket unchanged / undecided:** `10 <= alpha*(C7⊠²) <= 11`.
- **Verified baseline-beating lower-bound witnesses: 0** (Round 2 and overall).
  No Round-2 d10 witness exceeds **M=134753**; M=134789 is only an
  arithmetic ceiling, not a materialized witness. d9 39652, d11 411232, d12
  1352762 remain the verified below-baseline intermediates from `SYNC_01`.
- **Accepted `alpha*<=10` certificates: 0.** No accepted `npa_degree4`, no
  accepted substantive `rational_farkas` exclusion/feasibility certificate for
  the VQ model, no exact Farkas dual. Corrected-sign VQ model is numerically
  **feasible near p≈1/49** (Lead SCS 0.02040740; Pod2 independent 0.020408282
  — report-level diagnostics, not certificates). Exact rational VQ dual-
  feasibility system exists as a diagnostic template only.
- **Accepted m=11 POVM codes: 0.** No POVM manifests exist in Round 2; Pod2
  reports best PSD-polished residual 1.2666899315e-6 (not <1e-12), no code.
- **Major Round-1/Round-2 retractions confirmed:** (ER-01) VQ sign erratum —
  pre-fix `+R` enforced invalid `K_V⪯0`, so Round-1 `scs_vq_probe`
  p≈1.697e-4 is **withdrawn** and the Round-1 VQ narrative is **refuted**;
  corrected `−R` export verified exactly. (ER-02) HiGHS 1.16.1 partial-MIP-
  start artifact — Round-1 claims "exact alpha=363 for large masks",
  "mask15401 proof", "C7^5 Optimal=367" are **retracted/open**; erratum files
  present. Valid survivors are re-stated below.
- **Lean:** all **24/24** official Round-2 manifests pass fresh pinned
  `--rerun-lean` kernel replay (all replay requirements + pinned identity
  true). 23/24 accepted directly; the lead manifest `qd-pod5` (132
  declarations) fails only the verifier's `baseline_clean` check because Lean
  stops after `maxErrors=100`; a chunked `import Init` check shows
  **132/132 unknown in Init, 0 problems**, so kernel replay is clean.
  **FULL kernel certificate for d10 M=134753 now exists** (lead
  `Pod5LeadR2Master.lean`, 132 declarations, plus independent support
  w03/w06/w07). This equals the prior BPZ recovery, 340 below threshold
  135093 — not a new record.
- **Round-2 witnesses:** Pod3's 19 `discrete_z7` JSONs reduce to **13 unique
  canonical point sets, all 13 exactly verified** (fresh pinned verifier);
  **0 invalid** in the Round-2 catalogue. Pod5 contributes one verified
  d10 M=134753 copy; its auxiliary d10 M=512 fixture lacks `schema.source`
  and is not a claim. Total verified unique point sets this round: **14**.
- **Rosters:** every Round-2 pod reports headcount **24**, 24 agent dirs,
  24 `submission.json`, 24 `README.md`, with final reports present.
- **Protected paths:** comparison is **identical to SYNC_01** — no new changes
  during Round 2. All observed diffs remain confined exclusively to the
  externally-active protected concurrent `2026-12-20` tournament subtree
  (`runs/round2_agy`, predating Round 2); the other six protected roots
  (including the prior 2026-12-21 campaign) have **zero diffs**. Pod 6 wrote
  no protected path.

## 1. Verifiers and audit method

| Verifier | Version / sha256 | Fresh selftest |
| :--- | :--- | :--- |
| `checks/verify_lower_and_quantum.py` | v1.1.0 / `da0a578ab9c4e7b9eba15d3b1648eb1ca47b11d320d665013e7b367023a2764d` (unchanged from base) | **64/64** |
| `checks/verify_rational_farkas.py` | v1.1.0 / `51f6f137dc1974f7063f11b9d2bbcaa864644b29245717156ae4b99860cd6886` | **50/50** |

The rational verifier was upgraded from SYNC_01's v1.0.1 after Pod-1 packaging
feedback: v1.1.0 keeps sparse constraint coefficient matrices sparse (no
densification), accumulates PSD slack and feasibility equations sparsely,
accepts sparse free-variable coefficient encodings
(`{"name": "...", "sparse": [[k, rational], ...]}`), and is backward
compatible. It parsed Pod-1's 8.06 MB exact rational VQ dual-feasibility
system (`vq_system.json`, sha256 `8d7c8266c4d152a5bda76d54b972a6a058a7ff136ddf2f85877f43335ef1d6b3`;
4,958 equations, 76 PSD blocks, 749 free variables, 64,921 PSD entries, max
block 96).

**Fresh audit ledger:** `runs/round2/pod6_audit/out/audit_round2/audit_round2.json`
(driver `runs/round1/pod6_audit/scripts/audit_run2.py`).
- Every unique small/medium discrete witness verified fresh with the pinned
  verifier in parallel batches (6 workers).
- All 24 official Lean manifests re-run fresh with `--manifest --rerun-lean`
  under pinned Python/Lean; replay identity checked
  (Lean 4.32.2 sha256 `1b370cfc…6554`, commit `f3b06c70…580c`).
- All 78 `rational_farkas` JSONs re-run fresh with Pod-6 verifier v1.1.0 and
  classified into fixtures/toy vs substantive claims below.
- Known pinned v1.1.0 defects compensated as in SYNC_01 (no accepted POVM/NPA
  results exist in Round 2; Lean rerun always used; independent JSON walk
  found only one unparseable candidate-like JSON, an intentional malformed
  fixture under Pod4 `w19/fixtures/raw/malformed.json`).

## 2. Round-2 corrections / retractions (must be read with SYNC_01)

### ER-01 — VQ sign erratum (Pod1/Pod2/Pod4)

- The initial Round-2 export stored the 13,552 VQ PSD rows as **`+R`** with
  `b=0`; conic slack `b−Ax = −svec(K_V(x))` then enforced the **invalid
  `K_V(x) ⪯ 0`**. Corrected export (`−R`) at ~11:23 ET.
- **Withdrawn:** Round-1 `scs_vq_probe` p≈1.697e-4, pre-errata Round-2
  `scs_long1/scs_longF1`, and the Round-1 narrative that the VQ Gram localizer
  was "the missing constraint". Pre-errata files are under
  `agents/qd-pod1/outputs/WITHDRAWN_prerratum/`.
- **Independent Pod-6 checks:** corrected model manifest
  `VQ_MODEL_SHA256.json` sha256 `ab7f1a54…e7b8a` — **21/21 listed model file
  hashes match** actual files; corrected key hashes
  `51caee1a…b199b2ad` (full Apsd rowmajor), `cd68fa43…70db8db9` (colmajor),
  `3d1a3a2d…5a9f8457` / `5fcc30dc…7b7c1724` (reduced); interface sha256
  `e0b93d1a11eddb64cc75061fee05ba72f2a25497b7e90614e1d940940e4bd434`.
  Direct array comparison: `max|VQ_tail − (−R)| = 0.0` while
  `max|VQ_tail − (+R)| = 1400.8226`. Old hashes `d31132f7 / e856cdd3 /
  df0cd59a / ff7e1246` are invalid and not in the current manifest.
  Evidence: `pod1_sign_and_hash_audit.json`, `pod1_model_hash_audit.json`.
- **Corrected numerical status:** VQ model appears feasible at m=11 near
  p=1/49 (Lead SCS p=0.02040740, dual bound +0.02040739, min PSD eig −6.72e-5;
  Pod2 independent p=0.020408282; also Pod4 independent near 1/49). **No
  exclusion, no rational dual.** SCS remains diagnostics only.
- **New stronger valid localizer M3 (not solved):**
  `M3=Gram{Hw, B0(Q0)w, V_Qw}`, 10 blocks, dims
  `[126,60,36,18,72,36,72,36,144,72]`, 30,324 svec rows
  (`VQM3_full_A_M3_rowmajor.npz` sha `fef0d53f…`; manifest sha `cb0112c1…`).
  At the corrected VQ SCS point K0/KV are PSD but M3 is violated in 8/10
  blocks up to −2.48e-4. **No M3-augmented SDP solve was run** — Round-3
  primary lead only.

### ER-02 — HiGHS partial-MIP-start artifact (Pod3 w06)

- HiGHS 1.16.1 with a partial MIP start first solves a fixed-fibre
  feasibility-completion sub-MIP and prints `Optimal Primal=Dual=-K` for that
  subproblem; the full MIP then starts and times out. `-K` only certifies the
  current fibre is maximal inside `allowed(c)`, not `alpha(allowed(c)) = K`.
- **Retracted/open:** Round-1 "exact alpha=363 for 336 masks of size 15867 and
  27 masks of size 15401" (and the 15401 subset-sandwich proof), any
  "full C7^5 Optimal −367" log claim, and Round-2 large-mask
  "exact alpha=fibre" statements.
- **Erratum files:** `runs/round1/pod3_lower_bound/ERRATUM_R2_w06.md`
  (sha256 `d5a52d9b…7eb6ca`); `runs/round2/pod3_d10_push/agents/qd-p3-w06/outputs/CORRECTION_NOTE.md`
  (sha256 `9b8c76d1…9b27bd`). Round-1 files otherwise untouched.
- **Valid survivors:** both M=134753 and M=134705 witnesses exact and maximal
  (0 addable points); 32 size-367 isolated cosets with allowed=16807;
  small-fibre MIS = fibre (exact branch-and-bound + no-warm-start MILP);
  structural bounds only for large masks (e.g. 134705 mask14566
  358≤alpha≤392; PS 14981/14636/14414/14123 359≤alpha≤393; full 16807
  367≤alpha≤401). `alpha(C7^5)=367` is **not proved**; large-mask alpha open.
- **M=134789** (w02) is an **unmaterialized arithmetic ceiling** (s=367,
  t=10), not a witness; our independent walk found no M=134789 witness.

### Other notes

- Pod1 `vq_exact_package/rational_farkas_manifest.json`
  (`pod1-vq-m11-diagnostic-template`, claim_type `diagnostic`) is a
  **template only**: Pod-6 v1.1.0 parsed the referenced exact system and hash,
  then rejected at `primal.block_keys` because no certificate blocks were
  supplied. w06 flags that its stationarity RHS/normalisation convention
  differs from the standard dual-feasibility normalisation and
  `y_N*c` is omitted; it must be reconciled before any real certificate is
  packaged. No certificate depends on it.
- Pod4 w15's accepted `rational_farkas` entry
  `manifest_row1_49p_feasibility.json` is feasibility of the **scalar row-1
  slice 49p≤1 only**, explicitly **not** a VQ certificate.
- Pod5 lead manifest baseline artifact ER-04: `replay.file[0].baseline_clean`
  false due Lean `maxErrors=100`; chunked Init check 132/132 unknown in Init,
  0 problems (`qd-pod5_chunked_baseline.json`). Kernel replay clean.

## 3. Pod-by-pod Round-2 audit

### Pod 1 — `pod1_quantum_upper_vq`

- Roster 24; 24 agent dirs; 24 submissions; 24 READMEs; Round-2 report md/json.
- **No certificate.** No npa/povm/witness candidates. **7 `rational_farkas`
  manifests re-run:** 4 accepted — all toy/selftest fixtures
  (`w06-selftest-vqlike-dual/primal`, `w13-vq-toy-formA/formB`); 3 rejected
  (`selftest bad_psd`, `bad_yeq`, diagnostic template). **0 substantive
  accepted claims.**
- Corrected model hashes/sign independently verified (ER-01); exact rational
  VQ system exists (4,958 eq, 76 PSD blocks, 749 free vars, parsed by v1.1.0)
  as diagnostic only.
- Report-level numerical: corrected-sign VQ model feasible ~1/49 (no
  exclusion); M3 localizer violated at corrected point but unsolved.
- **No alpha*≤10 claim; alpha* bracket unchanged.**

### Pod 2 — `pod2_vq_model_cert`

- Roster 24; 24 agent dirs; 24 submissions; 24 READMEs; reports present.
- **0 candidate manifests/witnesses.** Independent `K_V` validity proof
  (report-level) valid; sign erratum confirmed; corrected model SCS near
  1/49; best PSD-polish residual **1.2666899315e-6** (report-level, not
  independently recomputed this round; ~6 orders above 1e-12); 0 m11 codes;
  no certificate. `alpha*(C7⊠²)` bracket unchanged.

### Pod 3 — `pod3_d10_push`

- Roster 24; 24 agent dirs; 24 submissions; 24 READMEs; reports present.
- **19 `discrete_z7` JSON files → 13 unique canonical point sets; all 13
  exactly verified** with fresh pinned verifier; 0 invalid in the Round-2
  catalogue. Detailed verified list in `SYNC_02.json`.
- **Best verified d10 = 134753** (two distinct canonical point sets; plus
  copies); M=134705 seed; split-product d10 witnesses 116680, 117744, 118956,
  121106, 121430, 121638; d6 1120; three distinct d5 M=367 sets. All below
  baseline thresholds. **Baseline beats: 0.**
- Round-1 retracted claims confirmed via erratum (ER-02); Round-1 quarantine
  M=135002/135036 remains excluded. No new d10 record.
- **No corridor move.**

### Pod 4 — `pod4_vq_certification`

- Roster 24; 24 agent dirs; 24 submissions; 24 READMEs; reports present.
- **0 witnesses / npa / povm.** **54 `rational_farkas` JSONs re-run:** 19 ok,
  17 accepted. Of the accepted: **16 are fixtures/toy** (w14 prototypes, w19
  fixtures/templates/wrappers) and **1 is the non-VQ scalar slice** w15
  `49p≤1`; 35 rejected; 2 ok non-accepted diagnostics. **0 substantive VQ
  exclusion/feasibility certificates.** One intentional malformed fixture
  JSON (`w19/fixtures/raw/malformed.json`) is unparseable by design.
- Pod4 independently found the VQ sign error; corrected model audit PASS;
  corrected-model solves near 1/49; no certificate; no corridor move.
- Paper assessment: not applicable (report-level).

### Pod 5 — `pod5_lean_round2`

- Roster 24; 24 agent dirs; 24 submissions; 24 READMEs; reports + inventory
  present.
- **24 official Lean manifests fresh `--rerun-lean`:** 23/24 accepted
  directly. `qd-pod5` (lead `Pod5LeadR2Master.lean`, 132 declarations, full
  d10 M=134753) fails only `replay.file[0].baseline_clean` due Lean
  `maxErrors=100`; all replay requirements true, pinned identity true for all
  24; chunked Init check **132/132 unknown in Init, 0 problems** → **24/24
  kernel-replay valid**.
- **Manifest axiom audit:** 1,376 declaration entries (1,354 unique names),
  152 axiom-free; axiom union `{Classical.choice, Quot.sound, propext}`; no
  custom/forbidden axioms. **Tally note:** Pod5 report says "1597 declarations
  printed"; this was not reproducible from the 24 official manifests
  (1,376 entries); likely includes extra printed/auxiliary receipts. No
  soundness claim depends on the tally.
- **FULL kernel certificate d10 M=134753 present** (lead + w03 factors/
  separations + w07 structure audit + w06 n-ary theorem); equals prior BPZ
  recovery, 340 below threshold 135093 — no new record.
- Witness JSONs: d10 M=134753 copy verified; d10 M=512 auxiliary fixture
  rejected for missing `schema.source` (not a claim).
- **Rational Farkas:** 17 fixture manifests re-run: 9 accepted all fixtures;
  8 rejected tampered. **No rational certificate candidate existed.**
  Compilers/semantics modules ready for a future dual (M3 target).
- 3 auxiliary `lean_module` template manifests excluded from official count.

## 4. Aggregate Round-2 counts

| Item | Count |
| :--- | ---: |
| Verified Round-2 unique lower-witness point sets | **14** (13 Pod3 + 1 Pod5 copy) |
| Baseline-beating verified witnesses | **0** |
| Pod3 Round-2 invalid/quarantined unique sets | 0 |
| Round-2 best verified d10 M | **134,753** (threshold 135,093; 340 short) |
| `npa_degree4` checked / accepted | 0 / 0 |
| `povm_code` checked / accepted | 0 / 0 |
| `rational_farkas` checked | 78 |
| — accepted fixtures / toy / prototype | 29 |
| — accepted scalar-slice-only (not VQ cert) | 1 |
| — accepted substantive VQ exclusion/feasibility certificates | **0** |
| Official Lean manifests checked / accepted directly | 24 / 23 |
| Lean kernel-replay valid after qd-pod5 artifact resolution | **24 / 24** |
| Pod4 candidate witnesses / npa / povm | 0 / 0 / 0 |

## 5. Protected/old path audit (SYNC_02)

- Re-ran w13 mtime/stat check and w14 content-hash compare against the same
  pre-sync baselines. Content counts: added 298, removed 1, modified 9,
  metadata-only 21 — **identical to SYNC_01**; mtime counts identical too.
- **No new protected-path changes occurred during Round 2.** All diffs remain
  confined exclusively to the concurrent protected
  `2026-12-20_..._144agent-global-tournament/` subtree (`runs/round2_agy`,
  externally active before Round 2). Per-target diffs for `ShannonC7`,
  `papers`, `RESULTS.md`, `research/02_discovery_stages`,
  `research/05_exact_theta_stages`, and prior `2026-12-21` campaign are all
  zero. Pod 6 wrote no protected path; no evidence of old-tournament writes
  by our pods during Round 2. Root should verify staged diff before commit.
- Reports: `audit_round2/protected_content_compare.json`,
  `audit_round2/protected_mtime_check.json`.

## 6. Round-3 recommendations

1. **Pod 1 (primary):** new valid **M3 Gram localizer** — append
   `VQM3_full_A_M3_rowmajor.npz` (10 blocks, 30,324 rows; total 63,372 svec
   rows, ~6.95M nnz) to the corrected VQ model, run SCS then
   high-precision/CLARABEL; M3 is violated 8/10 blocks up to −2.48e-4 at the
   corrected VQ point but has **never been solved**. Any rational dual →
   `checks/verify_rational_farkas.py` v1.1.0 → Pod5 kernel. Reconcile w10
   dual-feasibility stationarity convention before packaging a real
   certificate.
2. **Pod 2:** independently validate M3 validity/spectra and run an
   independent corrected-sign M3 solve; continue Q(ζ7) readiness; no m11
   claim yet.
3. **Pod 3:** no witness >134753; keep verified intermediates only. If
   pushing d10, target the missing object (d5 367-code/gadget with ≥21
   compatible private pairs or auxiliary X of size s≥366 at t=10 / s=367 at
   t≥9); do not re-polish closed basins; treat large-mask alpha claims as
   open pending a sound MILP solve. M=134789 remains an arithmetic ceiling
   until materialized and verified.
4. **Pod 4:** corrected-model audit/sign erratum complete; redirect capacity
   to independent M3 certification / model-binding / rational certificate
   instantiation with Pod1/Pod5.
5. **Pod 5:** d10 M=134753 full kernel certificate delivered; rational
   Farkas compilers ready. Kernel-certify any M3 rational dual or new
   d10 record; note the `baseline_clean` chunking artifact for manifests with
   >100 declarations (lead 132).
6. **Pod 6:** task-40 closed after SYNC_02; no further audit round is
   scheduled unless root requests.

## 7. Audit limitations

- Pod1/Pod2/Pod4 numerical SCS/CLARABEL and M3-violation claims were reviewed
  from reports/evidence; only exact rational manifests, the corrected model
  hashes/sign, and Lean replay were re-run here. Numerical claims are
  diagnostics only and are not certificates.
- Pod4 theoretical/validity work and paper assessment reviewed from report;
  no candidate witness/npa/povm existed; rational fixtures/toy/scalar slice
  re-run.
- Pod3 Round-2 catalogue: all 13 unique point sets re-verified directly with
  the pinned verifier. Round-1 heavy d11/d12 intermediates were verified in
  SYNC_01 and not re-opened.
- Auxiliary fixture/template manifests and non-claim synthetic witnesses are
  excluded from claim counts as documented.
