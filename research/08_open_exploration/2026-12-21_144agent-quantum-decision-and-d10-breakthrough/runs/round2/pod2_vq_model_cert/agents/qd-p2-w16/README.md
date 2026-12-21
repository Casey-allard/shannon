# qd-p2-w16 — Independent residual audit of Pod-1 SCS points and V_Q model

Round 2, Pod 2 (`pod2_vq_model_cert`), task-42. Writes only under this agent
directory. No subagents, no installs, no git, CPU only, pinned Python
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

**Status: independent numerical residual audit only. No certificate, no
`<1e-12` claim, no m=11 feasibility/infeasibility claim.** The audit uses raw
sparse matrices and numpy/scipy only (it does not import Pod-1 construction or
verification code).

## 0. Executive summary

1. **The corrected Round-2 model (files stamped 11:22/11:23 ET) is internally
   consistent.** All 21 manifest hashes match on disk; old PSD rows (`0..19495`)
   and the 44 inequality rows are bit-for-bit equal to the raw prior w06
   export; `b_psd` nonzero only at row 3444 (=1), `b_ineq` at row 1 (=1),
   `q=-e_0`; the VQ tail is **A = −R** exactly for all 10 blocks (the earlier
   `+R` export was invalid and is superseded); `T_4208` is `4957×4208`, has
   `A793@T = 0` exactly, and `A749 = A793[idx749]`.
2. **CRITICAL: Round-2 `qd-pod1/outputs/scs_long1_xy.npz` + `scs_long1.json`
   and `scs_longF1_xy.npz` + `scs_longF1.json` are PRE-ERRATUM `+R` runs and
   must be discarded as evidence for the valid VQ model.** Their JSON mtimes
   are 11:34/11:36, but elapsed ≈944 s means they started ≈11:18–11:20, before
   the 11:22/11:23 replacement. Proof: every reported `VQ:*` block_min_eig
   equals exactly **minus the maximum eigenvalue** of the corrected slack
   `K_V(x)=R x` (long1 VQ:A1_triv reported `-1.4440403271e-4 = -max`, corrected
   min `-5.4758214350e-5`; longF1 reported `-6.6485243185e-6 = -max`,
   corrected min `-3.1928269742e-6`; all 10 VQ blocks match `-max` to
   `<=1.9e-26`). Their old 22 blocks are unaffected by the sign and reproduce
   Pod-1's numbers exactly.
3. **Round-1 `scs_vq_x.npz` is likewise from the withdrawn `+R` solve.** Its
   old `p≈1.6974e-4` number is not evidence for the valid model. Evaluated
   independently against the corrected model it has `p=1.6973879646e-4`,
   eq residual `4.9648e-8`, ineq violation `1.6244e-8`, old-22 min
   eigen `-1.27675e-5` (`old:M2_triv`), clique-K min `-3.950e-8`, VQ min
   `-2.12649e-6` (`VQ:A1_triv`).
4. **Round-1 `scs_aug_x.npz` satisfies the old 746-row basis
   (`max=1.2393e-8`) but violates the Round-2 749-row basis by `0.013559` at
   `cross_E(i=0,j=0)` (and `0.002948` at `cross_T`).** Round-2 adds 3
   independent cross rows (`cross_E(i=0,j=0)` plus two `cross_T` rows) beyond
   the Round-1 746-row basis; old "aug_eq_max" numbers are basis-dependent.
5. **No audited point is fully feasible for the corrected model.** Best
   corrected-model point is `qd-p1-w17 scs_vq_feas_p_1e-3` (`p=0.001`):
   eq `≈3.4e-20`, ineq violation `3.108e-9`, old-22 min `-2.6463e-7`
   (`old:A1_triv`, 5 blocks below −1e-9), VQ min `-1.020e-14`. It is a
   near-feasible numerical point only, not a certificate/witness.
6. **Reported PSD block spectra are numerically reproduced** for all points
   except the pre-erratum VQ sign issue: Round-1 `scs_probe_x` 22/22 blocks
   match to `1.2e-18`; `scs_aug_x` to `0`; `scs_vq_x` 32/32 to `1.3e-21`;
   `homog_feas_z` 22/22 unnormalized homogeneous-slack blocks to `8.6e-16`;
   corrected Round-2 `corrF1` 32/32 exactly, `w17` 32/32 to `<=1.8e-16`,
   `w07 smoke` summary values exactly. No arithmetic discrepancy in those
   comparisons.
7. **Warning on `K0_min_eig`:** our reduced 10-block union gives
   `-2.5312e-18` for `scs_probe_x`, while Pod-1's full-space 1080×1080 probe
   reported `-1.6186e-17`; both are 1e-17-scale roundoff zeros, not a
   substantive disagreement, but the numbers differ in the last digits.

## 1. What was audited and how

Sources (read-only):
- raw prior w06 export:
  `.../2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w06/outputs/sdp_export/m11/`
- Round-1 Pod-1 outputs: `runs/round1/pod1_quantum_upper/agents/qd-pod1/outputs/`
  (`scs_probe_x.npz`, `scs_aug_x.npz`, `scs_vq_x.npz`, `homog_feas_z.npz`,
  `reduction_map.npz`, `A_aug_rows.npz`; plus w04 `E_aug_full_793.npz` and
  labels).
- Corrected Round-2 model and new points:
  `runs/round2/pod1_quantum_upper_vq/model/` and
  `runs/round2/pod1_quantum_upper_vq/agents/qd-pod1/outputs/`,
  `.../agents/qd-p1-w17/outputs/`, `.../agents/qd-p1-w07/outputs/`.

Independent evaluation conventions (checked against raw arrays):
- Raw export rows: PSD `0..19495` (22 blocks, row-major √2 realified svec),
  old equalities `19496..19548`, inequalities `19549..19592`.
- For a PSD block, slack vector `v = b - A x`; `M` reconstructed with diagonal
  `v_i` and off-diagonal `v_k/√2`; PSD iff `min eig(M) >= 0`.
- `p = x[0]`. `homog_feas_z` stores `z=[x_red(4378), tau]`; full
  `x_full = T4378 @ x_red`, `tau = z[-1]`. The normalized original point is
  `x_full/tau`; `p_normalized = x_full[0]/tau`. (Pod-1's `homog` reported block
  minima are for the **unnormalized** homogeneous slack
  `b*tau - A x_full = tau * (b - A(x_full/tau))`, and we reproduce those
  exactly.) For all non-homogeneous points `tau=1`.
- Round-2 reduced points (`x` length 4208) are lifted by `x_full = T4208 @ x`;
  full points (`x` length 4957) are used directly.

Scripts: `scripts/audit_residuals.py` (Round-1 points + model consistency),
`scripts/audit_round2_points.py` (Round-2 points + erratum check).
Run both with `CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

## 2. Model consistency audit (corrected export)

`outputs/model_consistency_audit.json`:
- hashes: 21/21 manifest entries match on-disk bytes (`hashes_all_match=true`).
- `Apsd[:19496] − Araw_psd`: 0 nnz, max 0; `Aineq − Araw_ineq`: 0 nnz; 
  `b_psd[:19496]−braw_psd` max 0; `b_psd[19496:]` max 0; `b_ineq` and `q` max 0.
- VQ tail sign check: for every one of 10 blocks, `Apsd_VQ - (-R_k)` max
  absolute difference = 0; `Apsd_VQ - (+R_k)` max = `1400.82` for `R0`.
  `sign_convention` in manifest: `A=-R`, corrected 16:23:35Z (11:23 ET).
- equality structure: `A749` is exactly `A793[idx749]` (rank-749 basis);
  `A793@T4208` and `A749@T4208` have 0 nnz; T shape `[4957,4208]`.
- `A749` vs Round-1 `A746`: 7 rows are not byte-identical; 4 are
  `T_sum_left(c=81,...)` duplicates/implied (tiny residual at A746-feasible
  points) and the **3 genuinely new independent directions** are
  `cross_E(i=0,j=0)` and two `cross_T(i=0,j=0)` rows.

## 3. Full residual table (all audited points)

`outputs/residual_audit_full.csv` / `.json` merges both rounds. Key columns
(all values are normalized to the original `t=1` model; `τ=1` except homog):

| round | point | p | τ | A749 eq max | A746 eq max | ineq viol | old22 min eig (worst) | clique-K min | VQ10 min eig (worst) |
|---|---|---:|---:|---:|---:|---:|---|---:|---|
| R1 | `scs_probe_x` | 0.02040544716 | 1 | **4.27184** | **0.148397** | 0 | −5.30595e-5 (`old:E_triv`) | −2.531e-18 | −0.0426223 (`VQ:A1_triv`) |
| R1 | `scs_aug_x` | 0.02040779732 | 1 | **0.0135591** | 1.2393e-8 | 3.655e-9 | −6.02540e-5 (`old:E_triv`) | −7.137e-14 | −0.0239896 (`VQ:A1_triv`) |
| R1 | `scs_vq_x` *(from withdrawn +R solve)* | 1.69739e-4 | 1 | 4.9648e-8 | 4.9648e-8 | 1.624e-8 | −1.27675e-5 (`old:M2_triv`) | −3.950e-8 | −2.12649e-6 (`VQ:A1_triv`) |
| R1 | `homog_feas_z` | 0.999999993 /τ → 0.001976512 | 505.9417 | **1.26063** | **0.0333594** | 9.406e-7 | −1.25375e-6 (`old:A1_triv`) | −3.253e-19 | −0.00283684 (`VQ:B2_triv`) |
| R2 | `long1` *(PRE-ERRATUM +R — discard)* | 3.88801e-4 | 1 | 1.6e-22 | 1.6e-22 | 7.299e-8 | −6.00397e-5 (`old:M2_triv`) | −1.159e-6 | −5.47582e-5 (`VQ:A1_triv`) |
| R2 | `longF1` *(PRE-ERRATUM +R — discard)* | 1.84607e-4 | 1 | 5.8297e-8 | 5.8297e-8 | 2.000e-8 | −1.50346e-5 (`old:M2_triv`) | −1.262e-7 | −3.19283e-6 (`VQ:A1_triv`) |
| R2 | `pod1 corrF1` (corrected) | 0.02040740262 | 1 | 1.5407e-8 | 1.5407e-8 | 5.287e-9 | −6.71888e-5 (`old:A1_triv`) | −1.725e-14 | −2.778e-10 (`VQ:A1_std`) |
| R2 | `w17 feas_p_1e-3` (best) | 0.001 | 1 | 3.438e-20 | 1.271e-20 | 3.108e-9 | −2.64632e-7 (`old:A1_triv`) | −1.932e-10 | −1.020e-14 (`VQ:A1_triv`) |
| R2 | `w17 feas_p_cap` | 0.02040816139 | 1 | 3.179e-16 | 8.50e-17 | 0 | −4.05397e-4 (`old:E_triv`) | −1.835e-5 | −3.78068e-5 (`VQ:A1_triv`) |
| R2 | `w17 maxp150` | 0.02041556018 | 1 | 6.679e-16 | 1.023e-16 | 3.624e-4 | −1.66395e-4 (`old:E_triv`) | −2.582e-5 | −1.82218e-4 (`VQ:A1_triv`) |
| R2 | `w17 elastic_cap` | 0.02040816549 | 1 | 7.303e-16 | 1.076e-16 | 5.624e-5 | −1.85264e-4 (`old:E_triv`) | −2.032e-5 | −5.63966e-5 (`VQ:A1_triv`) |
| R2 | `w17 elastic_1e-3` | 0.00100000013 | 1 | 2.325e-16 | 4.901e-17 | 4.056e-5 | −5.96363e-5 (`old:A1_triv`) | −2.316e-8 | −1.25687e-4 (`VQ:A2_triv`) |
| R2 | `w07 smoke_maxp` | 0.02828884557 | 1 | 3.524e-18 | 3.524e-18 | **0.386153** | −3.46548e-2 (`old:A1_triv`) | −2.391e-4 | −1.43592e-4 (`VQ:A1_triv`) |

Per-block 22/32 min eigenvalues and full comparisons to every Pod-1 JSON are
in `outputs/residual_audit_table.json`, `outputs/round2_points_audit.json`, and
the per-point rows of `outputs/residual_audit_full.csv`.

### Which constraints each point still violates (details)

**Round-1**
- `scs_probe_x` (solved on cleaned model without augmented sum rules):
  - eq: A749 max `4.27184` at `cross_E(i=0,j=0)`, `cross_T +0.30292`,
    `E_sum_left(c=0,i=1) 0.14840`, `E_sum_left(c=24,i=1) 0.10410`,
    `E_sum_left(c=25,i=1) 0.09574`; family maxima: old 7.4e-18, zero cols 0,
    X 0.03808, E 0.14840, T 0.01538, cross 4.27184. A746 max 0.148397.
    raw-53 eq only 7.37e-18.
  - PSD: 5 old blocks < -1e-6 (min -5.30595e-5 `old:E_triv`); 5 VQ blocks
    < -1e-6 (min -0.0426223 `VQ:A1_triv`, then A2_triv -0.009240, E_triv
    -0.001195, B2_triv -0.000978, B1_triv -0.000894).
  - inequalities: none violated.
- `scs_aug_x`:
  - eq: A746 max `1.23935e-8` (`sum_row_24`), but A749 max `0.0135591` at
    `cross_E(i=0,j=0)` and `-0.002948` cross_T; all other families <=1.8e-15
    or 7.7e-12.
  - PSD: 6 old blocks < -1e-9 (5 < -1e-6), min -6.0254e-5 (`old:E_triv`);
    10 VQ blocks < -1e-9 (9 < -1e-6), min -0.0239896 (`VQ:A1_triv`), E_triv
    -0.010500, B2_triv -0.006229, A2_triv -0.005921, B1_triv -0.005790.
  - ineq: max `3.6550e-9` (rows 3/4 `a0<=S`), then a7>=0 1.03e-9, a9>=0
    0.99e-9.
- `scs_vq_x` (produced by invalid +R model; numbers below are against the
  **corrected** model):
  - eq A749 4.9648e-8 (`sum_row_24`), ineq violation 1.6244e-8 (b1>=0 and
    b4>=0 1.6244e-8, b0>=0 1.1137e-8, a0>=0 1.53e-9).
  - PSD: old-22 min -1.27675e-5 (`old:M2_triv`; also M2_std -1.91e-7,
    clique_K:A1_triv -3.95e-8), VQ min -2.1265e-6 (`VQ:A1_triv` only).
  - The old JSON's p=1.697e-4 and VQ values were obtained under the invalid
    sign model and are **withdrawn**.
- `homog_feas_z` (normalized `x/tau`):
  - eq: A749 max `1.26063` (`cross_E -1.26063`), `cross_T +0.040950`,
    `E_sum_left 0.033359`; A746 max 0.033359; raw-53 eq 2.7e-20.
  - PSD (normalized): old-22 min `-1.25375e-6` (`old:A1_triv`, 7 blocks
    < -1e-9), VQ min `-0.00283684` (`VQ:B2_triv`, 5 blocks < -1e-6).
  - ineq normalized: max `9.4057e-7` (`a1>=0`), then a2>=0 1.55e-7, a0<=S
    1.45e-7. Pod-1 reported unnormalized values are tau times these and are
    reproduced to <=8.6e-16.
  - `tau=505.941675116`, `p_raw=0.9999999927`, `p_normalized=0.0019765124`
    (`d_eff=10.3253`); the old `homog_feas_probe` used Ared without augmented
    equalities, which is why A746/A749 residuals are large.

**Round-2**
- `long1`, `longF1`: PRE-ERRATUM +R runs (see §0 item 2). On corrected model
  both still violate PSD: long1 old-22 min `-6.00397e-5` (`old:M2_triv`),
  clique_K:A1_triv `-1.159e-6`, VQ:A1_triv `-5.47582e-5`; eq A749 1.6e-22,
  ineq `7.299e-8` (a0>=0 etc). longF1 old-22 min `-1.50346e-5`,
  clique_K:A1_triv `-1.262e-7`, VQ:A1_triv `-3.19283e-6`; eq `5.8297e-8`,
  ineq `2.000e-8` (b4>=0, b1>=0).
- `pod1 corrF1` (corrected full 4957 run, matches Pod-1 JSON exactly):
  eq `1.5407e-8` (`sum_row_24`), ineq `5.2868e-9` (b1/b4>=0 etc);
  old-22 min `-6.71888e-5` (`old:A1_triv`; 6 blocks < -1e-9, 5 < -1e-6),
  clique_K min `-1.725e-14`; VQ min `-2.778e-10` (`VQ:A1_std`).
- `w17 feas_p_1e-3` (best corrected point): eq `3.44e-20`, ineq `3.108e-9`
  (a1>=0, a4>=0); old-22 min `-2.64632e-7` (`old:A1_triv`; 5 blocks
  < -1e-9 including B2_triv -2.111e-7, E_triv -1.146e-7, B1_triv -6.65e-8,
  A2_triv -4.97e-8); VQ all >= -1.02e-14; clique_K min `-1.93e-10`.
- `w17 feas_p_cap` (`p≈1/49`): eq `3.2e-16`, ineq 0, old-22 min
  `-4.05397e-4` (`old:E_triv`; 14 blocks < -1e-9), clique_K min `-1.835e-5`,
  VQ min `-3.78068e-5`; 2 VQ blocks < -1e-6.
- `w17 maxp150`: eq `6.7e-16`, ineq `3.6245e-4` (`Np<=1` 3.62e-4, S<=p
  8.41e-6), old-22 min `-1.66395e-4`, VQ min `-1.82218e-4`; 15 old blocks
  < -1e-9.
- `w17 elastic_cap`: eq `7.3e-16`, ineq `5.624e-5` (a6>=0 etc), old-22 min
  `-1.85264e-4`, VQ min `-5.63966e-5`.
- `w17 elastic_1e-3`: eq `2.3e-16`, ineq `4.056e-5` (a9>=0 etc), old-22 min
  `-5.96363e-5`, VQ min `-1.25687e-4` (`VQ:A2_triv`).
- `w07 smoke_maxp` (6-iteration smoke, not converged): eq `3.5e-18` (reduced
  equalities exact by elimination), ineq `0.386153` (`Np<=1` 0.38615,
  S<=p 0.01772, a3>=0 1.79e-3, a8>=0 1.63e-3), old-22 min `-3.46548e-2`
  (`old:A1_triv`; 20 blocks < -1e-9), VQ min `-1.43592e-4`.
- No primal point was found in Pod-1 Round-2 outputs for `w07 homog` at audit
  time; its `homog_red_long_xy.npz` was absent (the `_BADZERO` receipt is a
  failed pre-correction attempt and is not audited as a valid point).
  `qd-p1-w08` CLARABEL run ended `NumericalError` with `x=0` and dual garbage;
  not a primal point.

## 4. Comparison to Pod-1 reported numbers

- Round-1 `scs_probe_x`: 22/22 block min eigenvalues match to `1.2e-18`;
  p, rawcheck eq_max, ineq violation, min PSD eigen match exactly; reported
  `K0_min_eig=-1.6186e-17` vs our reduced union `-2.531e-18` (both ~1e-17
  roundoff). `KV_min_eig` matches our VQ union minimum `-0.042622297526`
  (`-0.042622297477` in `vq_block_probe` differs at 5e-11 due to full-space
  reconstruction roundoff; `vq_blocks_at_scs` agrees to 4e-17).
- `scs_aug_x`: 22/22 blocks match to 0; p, ineq, min PSD match exactly;
  its `aug_eq_max=1.2393e-8` matches **A746**, not the 749 basis.
- `scs_vq_x`: 32/32 block values match `1.3e-21` (against the sign convention
  in which Pod-1 recorded `VQ` as `R x = K_V(x)`); p/ineq/min PSD match. But
  the model itself was the invalid +R solve.
- `homog_feas_z`: 22/22 unnormalized homogeneous block minima match to
  `8.6e-16`; p/t/ineq match.
- Round-2 corrected points: `pod1 corrF1` 32/32 block minima diff 0; `w17`
  feas_p_1e-3/p_cap/maxp150/elastic_* match to `<=4.9e-16`; `w07 smoke`
  p/ineq/min PSD match exactly.
- `long1`/`longF1`: only discrepancies are the VQ blocks, explained exactly by
  the `-max(K_V)` pre-erratum signature; old-22 blocks and p/ineq match.

## 5. Deliverables

- `README.md`, `submission.json`.
- `scripts/audit_residuals.py`, `scripts/audit_round2_points.py`.
- `outputs/residual_audit_table.json` (Round-1 + model consistency,
  per-block values, top violated constraints), `outputs/residual_audit_table.csv`.
- `outputs/round2_points_audit.json` (Round-2 points, per-block values,
  pre-erratum check), `outputs/round2_points_audit.csv`.
- `outputs/residual_audit_full.csv`, `outputs/residual_audit_full.json`
  (combined table).
- `outputs/model_consistency_audit.json`.
- logs in `logs/`.

**No overclaim:** these are numerical diagnostics of SCS points against an
inexactly solved SDP; none is an exact feasible point or a certificate. The
corrected VQ model remains open at m=11. `alpha*(C7⊠²) ∈ {10,11}` unchanged.
