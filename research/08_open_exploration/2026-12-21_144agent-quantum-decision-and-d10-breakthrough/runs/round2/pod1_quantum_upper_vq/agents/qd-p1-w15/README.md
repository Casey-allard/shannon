# qd-p1-w15 — Round 2: exact rational PSD / certification for VQ dual blocks

**Pod 1 (VQ-strengthened degree-4 K-lift, task-41), worker 15.**
**Status: exact PSD toolkit extended to VQ block sizes (real dim up to 96 /
complex Hermitian 48), Hermitian realification and Q(√2) svec dual blocks;
self-tested 26/26 PASS (incl. Round-1 regression 47/47 and live Pod-6
`psd_factors` acceptance on VQ dim 48). NO candidate `Y ⪰ 0` exists
(corrected model feasible p≈1/49), so NO exact factorisation was certified
and `alpha*(C7⊠²) <= 10` is NOT claimed.**

## Deliverables (all under this agent dir)

| file | role |
|---|---|
| `scripts/exact_psd.py` | extended toolkit: Bareiss LDL^T, Hermitian realification (48 complex = 96 real), exact Q(√2) LDL^T for svec dual blocks, VQ 32-block layout, loaders, `certify_block_set`, `certify_svec_dual_blocks`, Pod-6 encoders |
| `scripts/vq_exact_psd_selftest.py` | Round-2 self-test + synthetic VQ block benchmarks |
| `scripts/certify_w09_svec_candidate.py` | independent exact Q(√2) check of a w09 svec-dual candidate JSON |
| `outputs/exact_psd_selftest.json` | captured Round-2 selftest report (26/26 pass; also copied to `vq_exact_psd_selftest.json`) |
| `outputs/candidate_w09_scs_vq_feas_p_1e-3_exact_w15.json` | independent exact check of w09's only candidate file (32 blocks) |
| `README.md`, `submission.json` | this report + machine-readable submission |

No `__pycache__` / `.pyc` / binaries written (all Python runs use `-B` and
`PYTHONDONTWRITEBYTECODE=1`).

## Extensions in Round 2 (`scripts/exact_psd.py`)

1. **Hermitian blocks up to 48 complex = 96 real**:
   `hermitian_realification(Hre, Him)` builds the exact rational symmetric
   `[[Re,-Im],[Im,Re]]` (dim 2n; eigenvalues of H each twice);
   `ldlt_psd_hermitian(Hre, Him, shift=0, want_factor=...)` decides PSD
   exactly via Bareiss LDL^T on the realification and maps any non-PSD
   witness back to `z = u + i v`; `hermitian_quadratic_form_exact` verifies
   `z^H H z < 0`; `rationalize_complex_hermitian(H, bits)` rounds float
   Hermitian input to exact rational `(Hre, Him)` with rounding-error report.
2. **Exact Q(√2) dual blocks for the svec √2 convention** (needed because
   rowmajor svec dual z with off-diagonal √2 scaling gives
   `Z_ii=z_ii`, `Z_ij=z_ij/√2`, i.e. `W=2·Dz·Z` has `W_ii=2v_ii`,
   `W_ij=v_ij√2`):
   `Q2` exact real-quadratic-field arithmetic, `ldlt_psd_q2(M, want_factor)`
   exact LDL^T over Q(√2) (negative pivot or zero-pivot-nonzero-row exact
   non-PSD; zero-row singular boundary allowed; optional sparse L,D),
   `svec_q2_blocks_from_numerators(nums, dims, layout)` and
   `certify_svec_dual_blocks(...)` for all 32 blocks. Rowmajor (SCS) and
   colmajor (CLARABEL) svec layouts both supported.
3. **VQ 32-block layout / batch certification**:
   `VQ_BLOCK_LABELS`, `VQ_BLOCK_DIMS` (32 blocks, realified dims
   `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,
   84,40,24,12,48,24,48,24,96,48]`, total real dims 1219, total svec rows
   33,048, max real dim 96 = complex dim 48).
   `load_blocks(path)` reads candidate duals from `.json/.npz/.npy`
   (real/float, complex Hermitian, dict `{"matrix"}` / `{"Hre","Him"}`);
   `certify_block_set(blocks, bits=40, shift=0, auto_shift=False,
   want_factor=True, want_pod6=False, want_weights_vectors=False)` runs exact
   PSD decision + optional factorisation + Pod-6 encoders per block and
   returns an aggregate summary (all_psd_unshifted / all_psd_with_shift,
   n_psd, n_not_psd, total_svec_rows, per-block timings, witnesses).
   CLI: `exact_psd.py blocks INPUT [--bits 40] [--auto-shift] [--out OUT]
   [--pod6-out POD6.json] [--factors-out FACTORS.json]`.
4. **Pod-6 `psd_factors` encoders**: `factorization_to_pod6(factor)` →
   dense rational `{"L": [[...]], "D": [...]}`; and
   `factorization_to_weights_vectors(factor)` → `{"weights": [...],
   "vectors": [[...],...]}` (`M = Σ_j w_j v_j v_jᵀ`). Live-verified against
   `checks/verify_rational_farkas.py` (see below). Note: for Hermitian blocks
   the encoding is for the rational realified symmetric block; svec-derived
   Q(√2) blocks are not rational and are handled by the Q(√2) LDL path (the
   Pod-6 verifier's `psd_factors` are rational).
5. **Shift / boundary**: exact rational diagonal shift `shift=s`
   (`M+sI` PSD certifies `lambda_min(M) >= -s`, not PSD of M unless `s=0`);
   `find_psd_shift` / `auto_shift=True` searches a 2^-bits-grid shift
   (doubling) using a float eigenvalue only as a hint, then decides exactly;
   singular PSD via zero pivots verified as zero rows/columns; exact negative
   witness vectors for non-PSD blocks (verified by exact quadratic form).

## Captured self-test (`outputs/exact_psd_selftest.json`)

Command:

```bash
export CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
       OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
    scripts/vq_exact_psd_selftest.py --out outputs/exact_psd_selftest.json
```

Result: **`all_passed: true`, 26/26 cases PASS**, wall ≈ 36 s.

| group | cases | content |
|---|---:|---|
| round1_regression | 1 | Round-1 `exact_psd.run_selftest`: 47/47 pass unchanged |
| hermitian_fixtures | 5 | 2×2/3×3 Hermitian PSD/indefinite; realification LDL = Sturm; complex witness `z^H H z < 0` |
| hermitian_randomized | 1 | 24 random Hermitian PSD/indefinite: complex rank = realified rank/2, witness/Sturm agreement |
| hermitian_float_rationalization | 2 | 6×6 complex PD at 40 bits → PSD; indefinite → not PSD |
| complex_dimensions | 4 | complex 12/24/48 (real 24/48/96) PSD; factorization identity for complex 12 |
| vq_layout | 1 | 32 blocks, max real dim 96, total svec rows 33,048, total real dims 1219 |
| vq_blocks | 5 | all 32 dense PSD; all 32 rank-deficient boundary PSD (zero pivots = dim−rank); 31 PSD + one indefinite 96-block with verified witness; auto-shift 24-dim near-PSD (shift 33/32768) + verified factorization; Hermitian backend variant: 30 realified blocks as complex Hermitian + 2 real old_M2 blocks |
| q2_blocks | 4 | Q(√2) congruence PSD 6×6; Q(√2) indefinite 2×2; svec numerators → Q(√2) PSD block; non-PSD svec block detected |
| encoders | 1 | dim 48 (VQ:E_std): {L,D} and {weights,vectors} reconstruct exactly |
| pod6_integration | 1 | dim 48: `checks/verify_rational_farkas.py --manifest` exit 0 / ok=true for both {L,D} (2.28 s) and {weights,vectors} (1.69 s) |
| loaders | 1 | JSON + NPZ round-trip with float rationalisation (real + Hermitian) |

Timings recorded in the report (small-integer synthetic dense blocks, single
thread):
- complex Hermitian 12/24/48 (real 24/48/96) PSD decision: 0.003 / 0.173 / 0.817 s.
- all 32 VQ-dim dense PSD blocks: 2.76 s (decision only).
- all 32 rank-deficient boundary PSD: 2.70 s.
- 31 PSD + one indefinite 96-dim with witness: 5.36 s.
- all 32 Hermitian-backend blocks (30 Hermitian + 2 real): 5.13 s.
- ad-hoc 41-bit dense probe (not in JSON): real 96 Bareiss LDL 10.55 s
  decision / 13.09 s with factorisation; exact Fraction
  `verify_factorization` at 96 took 75 s (too slow for routine checks;
  verification identity is self-tested up to n=48 and complex 12→real 24).

## Candidate dual blocks (w09/w17/w07)

- **w09 exact candidate examined:** `../qd-p1-w09/outputs/
  cand_scs_vq_feas_p_1e-3_exact.json` (`schema qcert-vq-certificate-v1`,
  `status: not_certified`, corrected-model hash guard passed, z denominator
  2^40, 33,048 PSD numerators). Our independent `ldlt_psd_q2` on all 32
  blocks W=2·Dz·Z (Q(√2)) gives **22 PSD, 10 NOT PSD**, failed block
  indices `[0,1,2,6,8,10,14,15,22,30]` = labels
  `old:A1_triv, old:A1_std, old:A2_triv, old:B2_triv, old:E_triv,
  old:M2_triv, clique_K:A2_triv, clique_K:A2_std, VQ:A1_triv, VQ:E_triv`,
  **agreement 32/32 with w09's own block PSD pattern**, 3.97 s. Output:
  `outputs/candidate_w09_scs_vq_feas_p_1e-3_exact_w15.json`.
  This candidate is NOT a certificate (not PSD on 10 blocks; pairing
  positive; stationarity not exact).
- **w17 outputs at finalize:** SCS diagnostics only (`scs_vq_*.json/_y.npz`,
  `scs_vq_farkas_*`), no certified dual Y≥0; no exact rational dual blocks
  passed to the certifier. w07 outputs at finalize: SCS receipts/logs
  (`smoke_maxp_receipt.json`, `homog_red_long_*BADZERO*` artifacts flagged
  BADZERO), no candidate.
- **Honest outcome per lead:** corrected-sign VQ model remains feasible
  numerically at p≈1/49 (SCS), dual blocks have tiny negative eigenvalues;
  no valid exact dual `Y ⪰ 0` / Farkas exclusion exists, so there is no
  factorization to certify. `alpha*(C7⊠²) <= 10` is NOT claimed.

### What happens if a valid candidate appears

```bash
# rational block files (JSON/NPZ) -> exact decision + factorization + Pod-6 factors
python3 -B -W error scripts/exact_psd.py blocks CANDIDATE --bits 40 \
    --out cand_report.json --pod6-out cand_pod6_factors.json
# w09 qcert-vq svec candidate (Q(sqrt2)) -> exact 32-block PSD decision
python3 -B -W error scripts/certify_w09_svec_candidate.py \
    --candidate ../qd-p1-w09/outputs/<file>.json --out cand_w15_exact.json
```

Pod-6 `psd_factors` for a rational PSD block are produced by
`ep.factorization_to_pod6(result["factorization"])` (or
`factorization_to_weights_vectors`); the selftest confirms both encodings are
accepted by `checks/verify_rational_farkas.py`.

## Honest limitations

- Q(√2) svec-derived blocks cannot be directly encoded as rational Pod-6
  `psd_factors` (they live in Q(√2)); the Q(√2) LDL path decides them exactly
  and reports failure reasons/pivots. A rational-model (exact isotypic basis,
  Frobenius pairing) dual candidate can be certified through the rational
  encoders.
- A diagonal shift `s > 0` certifies `M+sI ⪰ 0` (i.e. `λ_min(M) ≥ −s`);
  objective cost accounting of the shift is the caller's responsibility.
- Exact Fraction verification of a dense n=96 factorization is slow (~75 s
  ad hoc); the primary Bareiss path does not require it for the verdict.
- Sturm / Sylvester cross-checks remain small-block only; exhaustive sweeps
  are 2×2/3×3.
