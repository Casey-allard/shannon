# lq-pod4-upper — Round 2 (R2-5) lead seat

Round-2 order R2-5 (`task-32`): continue the targeted minimal degree-4
2×2 clique-localizer CLARABEL solve or exact/interval dual certificate and the
Gap strip inequality. Work only under `runs/round2/pod4_upper_round2/`.

## Lead result (honest failure / partial)

- Rebuilt the minimal explicit **K lift** (`mode K`, `m=11`):
  **4,957 variables, 22 PSD blocks** with realified sizes
  `[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`
  (12 old blocks + 10 doubled K blocks), conic svec nonzeros **1,523,393**,
  build time 97.9 s under load.
- Launched direct CLARABEL (`max_p`, column scaling, default settings) on this
  instance. Under the heavily loaded host (~300–435 load average, 1 thread)
  the solve made no observable progress before the root Round-2 wrap-up stop
  order; it was cancelled. **No CLARABEL status, objective, residual or dual
  vector was captured; no certificate is claimed.**
- Workers' independent CLARABEL attempts in Round 2 (see half report) likewise
  returned `NumericalError` (mode X m=10/11 with huge negative min eigenvalues
  −26…−173, mode E m=11 NumericalError, phase-I p≈3e-9 with min eig −0.176) or
  `MaxTime` after 575 s with only 1 iteration and residuals `r_prim≈0.476`,
  `r_dual≈7.86`; no valid `npa_degree4` manifest or dual receipt exists.
- Therefore Round 2 does **not** change the bracket: `alpha*(C7⊠²) ∈ {10,11}`,
  no Gap strip-inequality proof, no exact counterexample.

## Files

- `scripts/solve_lead_K.py`, copied `scripts/direct_sdp.py`, `npa3_data.py`,
  `clique_data.py`, `d4_conditioning.py`
- `outputs/lead_K_m11_maxp_col.log` (build log + cancelled solve)
- `outputs/lead_K_m11_build.json`
- `submission.json`, `README.md`

Half report: `../../ROUPER_REPORT_R2.md` / `.json`.
