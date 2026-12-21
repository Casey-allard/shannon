# Pod 4 Lower half — ROUND-2 REPORT (R2-6, task-33, tree-cf3b9aaf4be9b9c1)

**Verdict:** R2-6 lower half constructed no m=11 code and no candidate reaches residuals <1e-12; no m=11 povm_code manifest prepared. Best round-2 near-feasible PSD beta ensembles: W06 polished GNS-extraction (upper-W08 Gu formula) d6/r36 2.5093e-6, d5/r25 4.0337e-6, d4/r16 7.1692e-6; W08 polished W07 s=2 r9..12 1.581e-5..1.060e-5; W08 W05 r5 3.7258e-5; all ~6-7 orders above the 1e-12 threshold, hence NOT codes/certificates. Bracket 10 <= alpha*(C7^2) <= 11 unchanged.

- `alpha*(C7⊠²) in {10,11}` unchanged; **0 accepted m=11 `povm_code` manifests**; no residual `<1e-12`.
- Roster headcount **12** (1 lead + same 11 direct workers; no new workers).
- Lead independent audit: 73 Round-2 rho+beta candidates checked from 103 `.npz`; **0 feasible at 1e-12**; 67 PSD within 1e-9.

## Best near-feasible candidates (lead independent audit)

| residual metric | rank r | min eig beta | min eig rho | file |
|---:|---:|---:|---:|---|
| 2.5093e-06 | 36 | -8.19e-19 | +3.47e-17 | `agents/lq-p4l-w06/outputs/arrays/polished_d6.npz` |
| 4.0337e-06 | 25 | +3.16e-19 | +5.12e-15 | `agents/lq-p4l-w06/outputs/arrays/polished_d5.npz` |
| 7.1692e-06 | 16 | +2.45e-15 | +2.22e-12 | `agents/lq-p4l-w06/outputs/arrays/polished_d4.npz` |
| 8.6006e-06 | 36 | -6.41e-19 | +2.09e-18 | `agents/lq-p4l-w02/outputs/gns/gns_r36.npz` |
| 8.6044e-06 | 36 | -1.97e-06 | -9.68e-05 | `agents/lq-p4l-w09/outputs/candidates/GNS_d6_r36_trace1.npz` |
| 8.6044e-06 | 36 | -1.97e-06 | -9.68e-05 | `agents/lq-p4l-w06/outputs/arrays/gns_norm_d6.npz` |
| 8.6044e-06 | 36 | -1.97e-06 | -9.68e-05 | `agents/lq-p4l-w06/outputs/arrays/start_projected_d6.npz` |
| 9.7551e-06 | 16 | +9.70e-06 | +4.75e-04 | `agents/lq-p4l-w08/outputs/improved/gns_r16.npz` |
| 1.0597e-05 | 12 | +1.58e-03 | +8.33e-02 | `agents/lq-p4l-w08/outputs/improved/w07_r12_s2.npz` |
| 1.1931e-05 | 11 | +1.75e-03 | +9.09e-02 | `agents/lq-p4l-w08/outputs/improved/w07_r11_s2.npz` |
| 1.4903e-05 | 10 | +1.84e-03 | +9.99e-02 | `agents/lq-p4l-w08/outputs/improved/w07_r10_s2.npz` |
| 1.5813e-05 | 9 | +2.17e-03 | +1.10e-01 | `agents/lq-p4l-w08/outputs/improved/w07_r9_s2.npz` |

All are numerical near-candidates only, ~6–7 orders of magnitude above the 1e-12 witness threshold. The r=36/25/16 W06 rows and W08 r16 row are polished versions of upper-W08's constant-block `Gu` formula; W08 r9..12 rows are genuine general-PSD polish of round1 W07 s=2 candidates.

## GNS rank-16 formula audit

- Upper-W08 formula `E[newidx]^T (L0 E)[newidx]` is site/message-constant (`Gu`): normalized cross residual `2.290778307956164e-05`, min eig beta `3.5303719463108672e-06`.
- Correct conjugation `E[newidx]^T L0 E[newidx]` (`Gc`, lead + W07 independent): normalized cross residual `3.263580081073688e-05`, min eig beta `2.580855819235434e-06`, min eig rho `0.018807804604573583`.
- Both are PSD near-ensembles, NOT codes. W09: Gu stationary under projected gradient (ratio 5.6e-16); Gc nonstationary (ratio 0.69). Gc was not polished before wrap-up.

## Members and artifacts

| seat | agent | role | status | files | scripts | outputs |
|---:|---|---|---|---:|---:|---:|
| 1 | `lq-pod4-lower` | lead | numerical | OK | 4 | 9 |
| 2 | `lq-p4l-w01` | worker | numerical | OK | 2 | 3 |
| 3 | `lq-p4l-w02` | worker | numerical | OK | 6 | 24 |
| 4 | `lq-p4l-w03` | worker | numerical | OK | 3 | 30 |
| 5 | `lq-p4l-w04` | worker | computer-assisted (exact arithmetic) | OK | 7 | 36 |
| 6 | `lq-p4l-w05` | worker | numerical | OK | 7 | 41 |
| 7 | `lq-p4l-w06` | worker | numerical | OK | 7 | 23 |
| 8 | `lq-p4l-w07` | worker | numerical | OK | 5 | 4 |
| 9 | `lq-p4l-w08` | worker | numerical | OK | 2 | 24 |
| 10 | `lq-p4l-w09` | worker | numerical (diagnostics/KKT/rank/targeted-move smoke); no m=11 code, no residual <1e-12, no povm_code manifest | OK | 3 | 15 |
| 11 | `lq-p4l-w10` | worker | numerical | OK | 2 | 9 |
| 12 | `lq-p4l-w11` | worker | numerical | OK | 7 | 40 |

### Member claims (from submission.json)

- **lq-pod4-lower** (`numerical`): Round-2 lower-half (R2-6): no m=11 zero-error EA POVM code found; no residual <1e-12; no povm_code m=11 manifest. Improved near-feasible PSD beta ensembles: W06 polished GNS-extraction (upper-W08 formula Gu) d6 r36 cross 2.5093e-6, d5 r25 4.0337e-6, d4 r16 7.1692e-6; W08 polished W07 s=2 r9..12 1.581e-5,1.490e-5,1.193e-5,1.060e-5; W08 W05
- **lq-p4l-w01** (`numerical`): General-K block-frame (N=49K, MK=M kron ones(K,K), W_i=Q_i diag(lam), Q_i^*Q_i=I_r, rho=diag(lam^2), K=r complete) m=11 implementation written and analytically verified (gradient FD err 2e-7, m=10 calibration Fo=0 for r=3..16/K in {2,4,r}, W11/W05/W07 warm reconstructions match reported Fo to <=8e-16 where applicable). No new Round-2 opti
- **lq-p4l-w02** (`numerical`): Numerical near-candidates only: no 11-message zero-error code on C7^2 reached all residuals <1e-12, so no m=11 povm_code manifest was created. Adaptive backtracking PGD continuation improved the round-1 r=3 PGD candidate cross_product_fro_max from 7.13995e-4 to 1.95445e-4 (best@33; final 1.99514e-4; Fo 5.37765e-4 -> 3.43140e-4) in 80 iter
- **lq-p4l-w03** (`numerical`): Round-2 R2-6 factor-rank-s general PSD beta search (beta_i^u = Y_i^u Y_i^{u*}, Y shape (11,49,r,s), r=3..16, s=2..min(r,8)) was prepared with a validated fast analytic-gradient engine in the exact block-frame form K=s (MK=M kron ones(s,s), W_i=Q_i diag(lam), Fo=2 sum_{i<j}||MK o (W_i W_j^*)||_F^2) and a runnable targeted driver (factor_se
- **lq-p4l-w04** (`computer-assisted (exact arithmetic)`): Round-2 W04 independent exact verification + rational/algebraic lift audit: audited 38 unique Round-2 candidate arrays (plus W07 Y A-factors, frames, lead gns_r16 and gns_r16_correct) with a fresh standalone residual implementation; 0/38 satisfy the <1e-12 readiness threshold (26 contain usable PSD ensembles, all NOT_READY). Best improvem
- **lq-p4l-w05** (`numerical`): Round-2 high-precision polish of the low-rank general-PSD POVM near-candidates and extension to r=6..8 found no m=11 zero-error POVM code and no residual below 1e-12. Best observed verify_ensemble residual_metric is 4.706035e-05 (r=5 real); best saved/independently re-verified array residual is 4.742089e-05 (r=5 complex, continued from ro
- **lq-p4l-w06** (`numerical`): Reconstructed upper-W08 GNS multiplication-operator extractions for d=4,5,6 (r=16,25,36) from the degree-3 SCS m=11 p=0.0005 pseudo-moment (upper-W08 formula G_a=diag(1/sqrt(lam)) E[newidx]^T (L0 E)[newidx] diag(1/sqrt(lam)); orientation confirmed against common.verify_ensemble: normalized cross residuals 2.29078e-5, 1.6732e-5, 8.6044e-6)
- **lq-p4l-w07** (`numerical`): R2-6: no m=11 witness found; all residuals >> 1e-12. Round-2 GNS r=16 correct site-dependent conjugation gives normalized residual_metric 3.263580081073688e-5 (PSD all G, min eig +1.1868885e-6; sum residual 2.32e-16; max Hi-H0 2.78e-17). Round-1 Upper-W08 GNS formula E[newidx].T@(L0 E)[newidx] is site-invariant (variation 1.84e-18) and is
- **lq-p4l-w08** (`numerical`): All seven assigned Round-1 near-candidates were reproduced with common/c7sq.verify_ensemble and driven to strictly smaller residuals by constraint-preserving projected-gradient descent in PSD beta-space; none is a stationary local minimum (nonzero projected gradient at every start), and negative sampled curvature was seen for W05 and W07 
- **lq-p4l-w09** (`numerical (diagnostics/KKT/rank/targeted-move smoke); no m=11 code, no residual <1e-12, no povm_code manifest`): Structural/KKT/rank diagnostics of round-1 m=11 near-candidates (W05 r=5, W02 r=3, W07 s=2 r=9..12, GNS r=16) and one-step targeted-move smoke tests. No candidate is a code: best independent residual is 2.29078e-5 (GNS d4 r16, upper-W08 Gu convention; corrected-conjugation Gc is 3.26358e-5). All candidates massively violate the per-vertex
- **lq-p4l-w10** (`numerical`): Round-2 SDP/GNS-guided search on C7 strong-square at m=11, ranks r=3..16. Reproduced upper-W08 GNS multiplication-operator extraction from the round-1 degree-3 m=11 SCS p=0.0005 pseudo-moment for d=2..6 (r=4,9,16,25,36), normalized to Tr rho=1 and verified with shared common.verify_ensemble. Best PSD GNS near-candidate is r=16 (d=4): min_
- **lq-p4l-w11** (`numerical`): Round-2 homotopy/continuation and smooth-penalty high-precision polish of round-1 near-candidates on C7 strong-square. Short exact-sum POVM L-BFGS-B polish (objectives O_A, sum ||beta_i beta_j||^2, block-frame trace Fo) from W05 r=5/r=4 and W02 r=3 candidates, plus short general-K K=r block-frame Adam continuation from round-1 W11 best ar

## Deliverable checks

- `roster_headcount_is_12`: `True`
- `n_agent_dirs`: `12`
- `all_have_submission`: `True`
- `all_have_readme`: `True`
- `all_have_script`: `True`
- `all_have_outputs`: `True`
- `missing_submissions`: `[]`
- `missing_readmes`: `[]`

## Exactness / honesty

- No m=11 code; no manifest claiming one; controls only as `checked_noncertificate`.
- W04 independent audit of 38 unique arrays and rational/algebraic lift probe: no candidate passes exact screen; lift fails (entry errors far above rational reconstruction threshold).
- Near-candidates all have residuals ~1e-6..1e-4 >> 1e-12 and are labelled numerical only; alpha*(C7^2) remains in {10,11}.
