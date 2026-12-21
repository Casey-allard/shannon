# qd-p4-w14 — Round 2: exact rational PSD/Cholesky verification of exposed V_Q blocks

**Agent:** `qd-p4-w14` · **Round-2 task:** task-44 (Pod 4, `pod4_vq_certification`)
**Only write dir:** `runs/round2/pod4_vq_certification/agents/qd-p4-w14/`

## Bottom line (honest)

1. **No exact rational block export of the real V_Q model existed at audit
   time.** Pod1's `VQ_MODEL_INTERFACE.md` §6 says the exact rational
   (`VQ_exact_rational_*`) export is **PENDING** (assigned to `qd-p1-w03`,
   not on disk when I finalized). The published model is float32/float64
   images of algebraic coefficients (basis factors √2, √(m−1)=√10); its VQ
   `R` arrays even carry float32 underflow noise on exact zeros. **Therefore I
   do NOT certify PSD/Cholesky of the real 32 blocks, and no rational Farkas
   manifest for the real strengthened SDP is issued.**
2. **Sign erratum recorded (pre-fix export):** the first export (~11:11 ET)
   stacked the 10 VQ blocks as **+R** instead of −R in `Apsd`, i.e. with the
   conic convention `A x + s = b` it enforced `K_V(x) ⪯ 0` (invalid). My audit
   detected `A_vq − (+R) = 0` (`max|A_vq + R| = 1400.82`), and it was
   independently confirmed by qd-pod4/w12/w08. Pod1 re-exported the corrected
   model at **2026-12-21T16:23:35Z**; my audit re-ran on the corrected files
   and verifies `A_vq = −R` exactly (float), interface hashes 21/21 OK.
3. **Exact toolchain proven on a faithful small prototype of the block
   format** using Pod5 `rational_verifier_ref.py` (exact `Fraction` LDL^T) and
   Pod6 `checks/verify_rational_farkas.py` v1.0.1:
   * feasible 3-block pencil (dims 12/24/6, 399 equations, 3 free variables,
     z*=(1,2,1)) → Pod6 `feasibility_certificate` **accepted=true, ok=true**;
     Pod5 `psd_blocks` LDL certificates (3 blocks) + explicit Cholesky
     `G Gᵀ` **PASS**;
   * infeasible pure-SDP block (6×6 `X = −P`, P=diag(2,3,1,1,2,5)) with exact
     Farkas dual `S = v vᵀ`, v=(1,1,0,0,0,0), `y·rhs = −5 < 0` → Pod6
     `exclusion_certificate` **accepted=true, ok=true**; Pod5
     `sdp_infeasibility` **PASS**;
   * negative controls (non-PSD feasibility block; tampered y) **rejected**
     (`accepted=false`, `ok=false`); both tools' `--selftest` exit 0.
4. **Exact rational snap checks on real exposed VQ blocks (bounded claim):**
   for each of the 10 VQ blocks, variable column **402** (an X-region
   variable, 392..411) snaps to exact rationals with max abs error ≤
   **9.6e−17** vs the exported float64 (entries are 0/±1 exactly). On these
   rational snaps, Pod5 exact LDL proves:
   * the **A-column** (= −R) is **exactly non-PSD** (min eig −1; negative
     pivot) — consistent with the corrected sign convention;
   * the **K-side coefficient** (−A-column = R) is **exactly PSD** for all 10
     VQ blocks, rank = d/2 → **40, 20, 12, 6, 24, 12, 24, 12, 48, 24** for
     dims 84, 40, 24, 12, 48, 24, 48, 24, 96, 48.
   This is an exact statement about the **rational snap**, not (yet) about the
   exact algebraic model until Pod1's exact export lands.

## What was verified on the corrected Pod1 export (16:23:35Z)

`outputs/audit_exposed_blocks.json` / `.log`:

* SHA-256 of all **21** files in `model/VQ_MODEL_SHA256.json` match on-disk
  bytes (0 mismatches, 0 missing). Corrected rowmajor hash
  `51caee1a03049087…` (full values in JSON), colmajor `cd68fa434fcf1784…`,
  red4208 rowmajor `3d1a3a2d6ae8e74f…`; exported_utc 2026-12-21T16:23:35Z.
* `Apsd` shape **33048×4957**, nnz **3,463,538**; 32 blocks with dims
  `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]` (22
  prior) `+ [84,40,24,12,48,24,48,24,96,48]` (10 VQ); svec rows 19,496 old +
  13,552 VQ = 33,048.
* `A_vq` (rows 19496:33048) equals **−R** of `VQ_blocks_rowmajor.npz` exactly
  (float equality, `vq_rows_equal_minus_R_float32 = true`, `+R` false).
* COLUMN-major matrix equals ROW-major rows permuted by
  `VQ_svec_col_row_perm.npy` (blockwise bijection, verified all rows).
* `b_psd` nonzero only at row **3444** (=1, `old:M2_triv` top-left constant).
* `exact_rational_export`: **ABSENT**; interface §6 status PENDING.

## Exactness gap: why the real blocks are not rational yet

* VQ `R` arrays are **float32** (from Round-1 `vq_blocks.npz`), assembled to
  float64; the w06 D4/S_m-adapted basis introduces factors √2 and
  √(m−1)=√10, so coefficients are algebraic, not rational.
* float32 storage leaves **denormal noise** where exact entries are zero
  (per-block counts of `|v|<1e-25` are in
  `arithmetic_structure.per_block`); e.g. `VQ:A1_triv` has 855,605 nnz of
  which a large tail is sub-1e-25 float32 underflow.
* Nearest-rational fit (den≤64, tol 3e−5) succeeds on ~87% of VQ entries after
  svec √2 unscaling for several blocks (e.g. VQ:A2_std 2432/2432 nonzero
  columns rational-fit), but this is empirical float evidence, **not** a
  proof of exact coefficient provenance.
* Needed from Pod1: `VQ_exact_rational_*` built in the w03 integer/Gaussian-
  integer isotypic basis (congruence preserves PSD), with hashes in the
  interface, and a mapping to the integer/Rational block pencils.

## Tools used (read-only, unchanged)

* `runs/round1/pod5_lean/agents/qd-p5-w23/rational_verifier_ref.py`
  (`exact_ldl_psd`, `--check`, `--selftest`).
* `checks/verify_rational_farkas.py` v1.0.1 (`--manifest --json-out`,
  `--selftest`); schema requires rational strings/integers only.
* Note: Pod5 `exact_psd.py` (w15) and Lean modules were available but not
  needed; the Python reference checker + Pod6 verifier already exercise exact
  LDL/Cholesky/Farkas end-to-end.

## Files

```
README.md, submission.json
scripts/audit_exposed_blocks.py        # model hash/layout/sign audit + rational snap exact LDL
scripts/exact_rational_prototype.py    # exact block-pencil prototype + Pod5/Pod6 runs
outputs/audit_exposed_blocks.json/.log
outputs/exact_rational_prototype.json/.log
outputs/prototype_feasibility_manifest.json (+ report, negative control/report)
outputs/prototype_infeasibility_manifest.json (+ report, negative control/report)
outputs/prototype_pod5_psd_certificate.json (+ report)
outputs/prototype_pod5_sdp_infeasibility_certificate.json (+ report)
```

Run (pinned): `CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/exact_rational_prototype.py`
(~12 s) and `... scripts/audit_exposed_blocks.py` (~29 s).

## Limitations

* No certificate exists for the real V_Q-strengthened SDP; real blocks remain
  unverified in exact arithmetic because the exact rational export is pending.
* The exact PSD/Cholesky results on column-402 slices are for the rational
  snap of the exported float values (snap error bounded in JSON); they do not
  cover the other 4,956 variable columns nor certify a dual/primal solution.
* The prototype is a synthetic exact-rational instance in the same block
  format (3 blocks dims 12/24/6, one 6×6 infeasible block); it proves tool and
  format readiness only, not anything about C7⊠² quantum protocols.
* Pre-fix export hashes (`d31132f7…`, `e856cdd3…`, `ff7e1246…`) are
  superseded/invalid; any numbers from runs started before 11:24 ET on the old
  export (including Round-1 `scs_vq_probe.py` p≈1.70e−4, withdrawn by Pod1)
  are not evidence for the valid strengthened model.
