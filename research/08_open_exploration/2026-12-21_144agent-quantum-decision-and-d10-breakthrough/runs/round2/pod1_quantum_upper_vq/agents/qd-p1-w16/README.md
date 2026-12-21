# `qd-p1-w16` — Round-2 independent red-team audit of the V_Q-strengthened model

**Agent:** `qd-p1-w16` (Pod 1, Round-2 task-41) · tree `tree-a7e8c2de89848c9d` · parent `qd-pod1`
**Scope:** independent audit of `runs/round2/pod1_quantum_upper_vq/model/` (corrected export only; VQ tail `-R`), Round-2 receipts/scripts, hashes, conventions, hygiene. Writes only under `agents/qd-p1-w16/`.
**Outcome:** corrected model export is structurally valid and hash-consistent; `K_V` is a valid Gram localizer and is violated at the Round-1 SCS pseudo-moment by `-0.0426223` as expected; **no `alpha*(C7⊠²) ≤ 10` certificate exists** — honest negative, problem remains open.

## Deliverables
- `AUDIT_REPORT.md` — full report with pass/fail and evidence.
- `outputs/audit.json` (= `outputs/vq_round2_audit.json`) — machine-readable audit.
- `scripts/audit_vq_round2.py` — re-runnable audit (~50 s, read-only on all other dirs).
- `scripts/probe_kv.py` — early independent full-K_V rebuild probe (+ `outputs/probe_kv.log`, `outputs/audit_run.log`).
- `README.md`, `submission.json`.

## Pass/fail summary
| Item | Status |
|---|---|
| Hash manifest (21 declared files, SHA-256 + bytes; manifest sha `ab7f1a54…`, interface sha `49f5f472…`) | **PASS** (extra later `VQ_exact_rational_*` / `VQM3_*` files are separate artifacts not in this manifest) |
| 32 blocks dims/labels/coeffs; 33,048 = 19,496 old + 13,552 VQ svec rows | **PASS** (old rows == prior A_psd; VQ rows == −VQ_blocks_rowmajor; dims/labels match) |
| Row-major ↔ column-major svec permutation (full + reduced) | **PASS** (equals independently computed blockwise upper-triangle order; exact) |
| 749 equality rank (793 rows → 749) + T 4957×4208 | **PASS** (rank 749 mod two primes; 53 old + 552 zero columns matching Round-1 reference + 188 sum rules; T == Round-1 w04 exact parameterization; `E793@T=0` exact; rank(T)=4208) |
| 44 inequality rank 21 | **PASS** (equals prior; rank 21 mod two primes) |
| No explicit-zero bloat | **PASS** (0 explicit zeros across all sparse arrays) |
| K_V Gram validity + independent full 1080×1080 rebuild | **PASS** (explicit operator Gram PSD; valid Hales m=10 protocol PSD; spectra match exported blocks: 8.6e-9 on SCS candidate, rel <1e-6 on random x) |
| Adversarial test on Round-1 SCS candidate | **PASS as expected violation**: full K_V min eig `-0.04262229748`; exported VQ min `-0.04262229753`; matches interface `-0.042622297525739636` |
| Receipts / certificates / overclaims | **PASS honest negative**: 7 manifests (0 accepted-upper; toy/selftest + 1 diagnostic rational_farkas), 15 solver receipts all SCS diagnostics or CLARABEL NumericalError, 0 overclaims |
| Hygiene / protected / kill-list | **PASS**: 0 `__pycache__`, 0 `.pyc`, 0 ELF/Mach-O/PE binaries; no protected-path files newer than Round-2 interface; no substantive kill-list hits |

## Erratum (recorded; corrected export audited only)
Initial VQ export (~11:11 ET) stacked VQ rows as `+R` (enforced `K_V ⪯ 0`); caught by Pod2/Pod4 and fixed ~11:23 ET: `Apsd_vq = -(stack R0..R9)`, so `b − Ax = +svec(K_V(x))`. Withdrawn: pre-erratum hashes (full rowmajor `d31132f7…`, full colmajor `e856cdd3…`, red rowmajor `df0cd59a…`, red colmajor `ff7e1246…`), pre-erratum receipts (quarantined under `agents/qd-pod1/outputs/WITHDRAWN_prerratum/`), and Round-1 `scs_vq_probe` p=1.70e-4. Corrected hashes: full rowmajor `51caee1a…`, full colmajor `cd68fa43…`, red rowmajor `3d1a3a2d…`, red colmajor `5fcc30dc…`, manifest `ab7f1a54…`. Old-hash mentions remaining in `ROUND2_REPORT.json`/`submission.json`/assemble script are documentation; none appear in valid receipts.

## Notes / limitations
- The 188 sum-rule equality rows are verified for rank/consistency/hash and against w04's exact parameterization; their mathematical derivation was not re-derived from scratch here (Round-1 w04 construction).
- No explicit valid m=11 protocol is known (existence would prove α*≥11, the open question); exported m=11 blocks were therefore tested at x=0 and validated against an independent full K_V rebuild, while explicit valid protocol tests (self-adjoint operator Gram; Hales m=10 classical) test K_V itself.
- The model objective remains `q=-e_p` (max-p); an exclusion of m=11 requires infeasibility of the homogeneous cone `C_VQ ∩ {p=1}` / exact rational Farkas certificate, which does not exist yet.

## Reproduce
```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round2/pod1_quantum_upper_vq/agents/qd-p1-w16
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/audit_vq_round2.py
```
