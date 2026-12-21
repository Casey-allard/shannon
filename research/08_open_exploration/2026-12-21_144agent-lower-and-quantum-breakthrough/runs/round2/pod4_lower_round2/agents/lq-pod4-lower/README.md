# `lq-pod4-lower` — Round 2 lead (R2-6, task-33, tree-cf3b9aaf4be9b9c1)

## Verdict

**No m=11 zero-error EA POVM code was constructed in Round 2.** No candidate
reaches the `<1e-12` witness threshold and **no `povm_code` m=11 manifest was
prepared**. `10 <= alpha*(C7⊠²) <= 11` is unchanged. Best Round-2 results are
near-feasible PSD β-ensembles with residuals `~2.5e-6 .. 1e-5`, down ~20–100×
from Round-1's best `4.86e-5`. All near-candidate claims are numerical only.

## Round-1 GNS rank-16 candidate: formula audit (important)

Upper W08's `G_at` code computes `E[newidx]^T (L0 E)[newidx]`. Because the same
permutation is applied to both factors, this collapses to the **site- and
message-independent** matrix `E^T L0 E` (upper formula `Gu`): every
`β_i^u` is the same constant block. It is a valid PSD near-ensemble
(normalized rho = H0/Tr H0, cross residual 2.290778e-5 at r=16, min eig beta
+3.53e-6) but **not** the true GNS multiplication-operator extraction.
Reconstruction saved at `outputs/gns_r16/gns_r16_candidate.npz`; report at
`outputs/lead_gns_reconstruction.json`.

The mathematically correct conjugated extraction is
`Gc = invsqrt(lam) E[newidx]^T L0 E[newidx] invsqrt(lam)`. Lead reconstructed
it independently: r=16 normalized cross residual **3.263580e-5** (raw 1.508e-5
scaled), min eig rho **+0.0188078**, min eig beta **+2.58e-6**, sum residual
5.6e-17, `H0` min eig +0.00865. Independent W07 reconstruction agrees to all
digits. Saved at `outputs/gns_r16_correct/`; report at
`outputs/lead_gns_correct.json`. This correct Gc is itself an improved
PSD near-candidate over Round-1's 4.86e-5; W09 found Gc is **not** a projected
gradient stationary point (ratio 0.69) whereas Gu is stationary (ratio 5.6e-16).
Gc was not polished before the Round-2 wrap-up; only Gu was polished by W06/W08.

Lead's own `lead_gns_polish.py` PGD attempt on Gu (fixed rho, Dykstra inner=8)
stalled/eta-collapsed and did not improve; diagnostic only. W06's rho-free PGD
with alternating PSD/equal-sum projections was effective instead.

## Independent audit of all Round-2 saved candidates

`agents/lq-pod4-lower/scripts/lead_r2_candidate_audit.py` scanned **103 `.npz`**
files, checked **73** rho+beta(s) ensembles with `common.verify_ensemble`, found
**0 feasible at 1e-12** and **67 PSD within 1e-9**. Ledger:
`outputs/lead_r2_candidate_audit.json`.

| residual metric | r | min eig β | min eig ρ | file |
|---:|---:|---:|---:|---|
| 2.5093e-6 | 36 | -8.2e-19 | +3.5e-17 | `w06/outputs/arrays/polished_d6.npz` |
| 4.0337e-6 | 25 | +3.2e-19 | +5.1e-15 | `w06/outputs/arrays/polished_d5.npz` |
| 7.1692e-6 | 16 | +2.4e-15 | +2.2e-12 | `w06/outputs/arrays/polished_d4.npz` |
| 8.6006e-6 | 36 | -6.4e-19 | +2.1e-18 | `w02/outputs/gns/gns_r36.npz` |
| 9.7551e-6 | 16 | +9.7e-6 | +4.8e-4 | `w08/outputs/improved/gns_r16.npz` |
| 1.0597e-5 | 12 | +1.58e-3 | +8.33e-2 | `w08/outputs/improved/w07_r12_s2.npz` |
| 1.1931e-5 | 11 | +1.75e-3 | +9.09e-2 | `w08/outputs/improved/w07_r11_s2.npz` |
| 1.4903e-5 | 10 | +1.84e-3 | +9.99e-2 | `w08/outputs/improved/w07_r10_s2.npz` |
| 1.5813e-5 | 9 | +2.17e-3 | +1.10e-1 | `w08/outputs/improved/w07_r9_s2.npz` |
| 3.7258e-5 | 5 | +4.08e-3 | +0.200 | `w08/outputs/improved/w05_r5_cplx.npz` |

The r=36/25/16 rows from W06 and the r=16 row from W08 are polished versions of
the **upper-W08 formula (constant-block) Gu** ensemble, not the true GNS Gc;
they are still valid PSD β-ensembles. The strongest genuinely non-artifact
improvements are W08's polished W07 s=2 candidates at r=9..12 (1.06e-5..1.58e-5)
and W05 r=5 cplx (3.73e-5). All are ~6–7 orders of magnitude above 1e-12.

## Worker highlights (all 11 direct workers + lead; 12-seat roster)

- **W01** verified general-K block-frame library + independent warm-source
  aggregation (no new R2 sweep before wrap-up). Best known Fo table including
  K>1 round1 W11 values; m=10 calibration Fo=0; gradient FD err ~1e-8.
- **W02** PGD continuation: r=5 from W05 4.8617e-5→4.5023e-5; r=3 uniform
  7.14e-4→1.9545e-4; regenerated GNS Gu r16/r25/r36. No <1e-12.
- **W03** factor-rank-s engine + zero-step warm baselines (W05 r5 s=5 4.8617e-5;
  W07 s=2 r9..12 4.95e-4..2.86e-4); no optimisation run before wrap-up.
- **W04** independent audit of 38 unique arrays (0 ready, 0 <1e-12), exact-rational
  lift probe fails (D=12,60), shared Pod-6 m10 control passes as `povm_control`
  `checked_noncertificate`; confirms Gu and Gc values and Gu/Gc non-readiness.
- **W05** L-BFGS-B polish: r=5 cplx 4.8617e-5→4.7421e-5 (observed 4.7060e-5);
  r=5 real 4.7430e-5; r=4 6.30e-5; r=3 8.0154e-5; r=7 8.0154e-5; r=8 1.47e-4.
- **W06** rho-free PGD polish of GNS extraction: d4 r16 2.2908e-5→**7.1692e-6**
  (+2.45e-15 eig); d5 r25→**4.0337e-6**; d6 r36→**2.5093e-6** (PSD to ~1e-18).
- **W07** corrected GNS Gc reconstruction (3.26358e-5, matches lead), proved upper
  W08 Gu formula is site-invariant artifact; round1 factor arrays preserved.
- **W08** constraint-preserving PGD polish: W02 r3 7.14e-4→8.0555e-5; W05 r5
  4.86e-5→3.7258e-5; W07 s=2 r9..12 → 1.581e-5, 1.490e-5, 1.193e-5, 1.060e-5;
  GNS Gu r16→9.755e-6; all nonstationary with saddle-like negative curvature.
- **W09** rank/KKT diagnostics: rank budget violated massively by all candidates
  (general PSD β cannot be compressed to low rank); Gu stationary under projected
  gradient, Gc not stationary; one-step PGD smoke only, no improvement.
- **W10** reproduced GNS extraction r=4..36; block-frame K=r Adam on r16 GNS
  worsened cross to 8.08e-2 (Fo/ trace surrogate misaligned with Frobenius
  residual); r16 remains best raw.
- **W11** L-BFGS-B exact-sum POVM: W05 r5 →4.8505e-5; W02 r3 uniform →
  8.0154e-5; W02 r3 free →9.0126e-5; block-frame K=r continuation tiny Fo gains
  (r8 Fo .141352→.141130, cross 2.5625e-3→2.4176e-3); objective mismatch found.

## Files

- `scripts/lead_gns_reconstruct.py`, `lead_gns_polish.py`,
  `lead_r2_candidate_audit.py`, `build_round2_report.py`.
- `outputs/lead_gns_reconstruction.json`, `outputs/lead_gns_correct.json`,
  `outputs/lead_r2_candidate_audit.json`, `outputs/gns_r16/`,
  `outputs/gns_r16_correct/`, `outputs/lead_polish_gns16.json`.
- Round2 root: `ROSTER.json`, `ROUND2_REPORT.json`, `ROUND2_REPORT.md`,
  `common/c7sq.py`, `common/ROUND2_CONTEXT.md`.
