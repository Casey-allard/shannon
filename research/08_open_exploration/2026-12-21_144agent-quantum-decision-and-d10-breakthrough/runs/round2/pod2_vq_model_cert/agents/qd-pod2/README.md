# qd-pod2 — Round-2 lead: independent V_Q model validation & m11 falsifier/support

**Task-42**, tree `tree-a7e8c2de89848c9d`; existing 24-agent roster
(`qd-pod2` + `qd-p2-w01..w23`; no new agents). Scope: `runs/round2/pod2_vq_model_cert/`.

## Outcome

- **Intended `K_V` is valid** for every true protocol: Gram matrix of
  `{H w}` and `{V_Q w}` in the `τ`-inner product (`V_Q=Σ_i B_i(Q0)`,
  `B_i(Q0)=Σ_{u∈Q0} A_i^u`, `Q0` a 2×2 clique). Independently proved and
  validated (18/18 / 28/28 / 14/14 exact and reduced checks; no validity or
  misindexing defect).
- **Critical sign erratum:** Pod 1's first Round-2 export stored the 13,552 VQ
  PSD rows as `+R_k` with `b=0` (`R_k x=svec(K_V(x))`), so conic slack
  `b−Ax=−svec(K_V)` enforced the invalid `K_V⪯0`; old 22 blocks correctly had
  `A=−R`. Confirmed independently (lead, qd-pod4, w23, w04, w05, w10, w12,
  w18, w21, w22). Pod 1 fixed export at 11:22/11:23: VQ tail `A=−R` exactly;
  rowmajor sha `51caee1a030490871b4ec1fd892a2e4b1ca75a5da9f2a5da871bfb83b199b2ad`.
  Round-1 `scs_vq_probe p≈1.6974e-4` and Pod1 `scs_long1/F1` were pre-errata and
  are withdrawn.
- **Corrected valid model is NOT shown infeasible at m=11.** Independent bounded
  SCS (diagnostic only):
  - lead full model 405 iters/240 s: `p=0.020408282198` ≈ `1/49` cap,
    `pres=9.72e-5`, `dres=1.07e-3`, eq max `1.65e-7`, ineq viol `5.83e-6`,
    min PSD eig `−1.18394e-4` (`old:E_triv`), VQ worst `−1.0555e-6`.
  - w11: `p_primal=0.02040984`, `p_dual=0.02040987`, min PSD `−9.24e-5`,
    VQ worst `−2.69e-10`; CLARABEL 4 attempts `NumericalError`.
  - w12: exclusion requires exact `D=0`; corrected `D≈+0.020414` vacuous.
  - w23: min-residual search keeps `p≈0.0204`, pushes VQ min eig to `≈−2.7e-10`,
    old-block floor `−8.35e-5`; cuts positive at corrected point.
  Pod 1 corrected `scs_corrF1` `p=0.02040740`, dual `+0.02040739`, min eig
  `−6.72e-5` agrees.
- **m=10 control passes** (w17 explicit exact symmetrized moment vector, all 32
  blocks PSD); exact protocols pass `K_V` (w08 14/14; w13 exact Q(zeta7) 28/28).
- **Current m=11 POVM candidates** (explicit matrices) automatically satisfy
  `K_V` (Gram) but all fail zero-product constraints; best PSD-projected polish
  w19 `1.2666899315e-6` (w02 d7/r49), still ~6 orders above `1e-12`; w21 census
  30 arrays, 0 `<1e-12`, 0 loose `accepted=true`.
- **No exact rational Farkas certificate; no m=11 code; no exact lift;
  `10 ≤ α*(C7⊠²) ≤ 11` unchanged.**

## Lead receipts

- `outputs/lead_scs_corrected.json`, `outputs/lead_scs_corrected_x.npz`,
  `outputs/lead_corrected_scs.log` — sign-corrected SCS diagnostic
  (`scripts/lead_corrected_scs.py`, auto-detects export sign; used corrected
  export as-is).
- `scripts/assemble_round2.py` → `POD_REPORT.json` / `POD_REPORT.md` and
  `POD_REPORT.json` (copied as `ROUND2_REPORT.json`; main report `ROUND2_REPORT.md`).
- `ROSTER.json` (headcount 24).

Pod-1 M3 (`Gram{Hw,B0w,VQw}`, 30,324 svec rows) was exported late in Round 2;
at corrected VQ SCS point it is violated up to `−2.48e-4` in 8/10 blocks. Pod 2
has not independently checked M3 yet — recommended Round-3 item.
