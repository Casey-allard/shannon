# Phase 59 / Pod S / worker `c7-s-w1` — n21 full-shear scan from n18 n9bestRphi² (checkpoint at wrap)

**Write scope:** only `runs/phase59/pod_s_spectral/w1_complete_n21/`. Prior dirs read-only; pinned compute; no git/installs/`__pycache__`/protected/other-pod writes.

## Bottom line (partial coverage at lead wrap)

Set up the **all117649** n21 rank-1 shear scan from n18 best n9bestRphi² with an optimized m≤3 φ evaluator and 8-way fork, low-D-first order, per-row JSONL checkpoints. At the wrap checkpoint the background scan had **evaluated and saved 3063 unique s** (exact count in `outputs/summary.json` / `02_partial_scan.json`); union with Phase53 broad scan 3354 rows is **6038 unique** (overlap 379); the job was stopped and all saved rows were aggregated. **Best in covered rows is the s=0 baseline**:
- s=[0,0,0,0,0,0], D=5043, **R_phi=1.011856245252067**, R2=.604154186391844, R_J=.486510357364016, R_full=−.013037673952462, E[a]=6.566823679618614, target=3.866956903557718, C_full=.021196499484249.
- Best R2 in covered rows: s=[0,0,0,1,4,5], D=5945, R_phi=1.098003548235195, R2=.539781145691350.
- **No covered shear beats s0, known n21 best `.998936099358`, n18 `.859365582278`, or n12 `.569253308209`; no R_phi≤0.**
- **Full117649 not completed**; new low-D-first coverage 3063 rows; union with Phase53 broad scan 3354 rows = **6038 unique** (overlap 379). No arbitrary completion claim.

## 1. What was run

- K18 block-diag n9bestRphi (K9 rows [[6,4,4,4,2,1,3,6,0],[6,6,1,4,2,2,0,3,4],[0,0,0,0,0,0,1,2,3]]); D18=1681; D9 syndromes map counts39–64; D21=1681+2 c(sA)c(sB).
- All117649 s=(sA,sB) candidates generated and sorted by D ascending (low-D first; s0 at D5043). Workers use factored D21 construction and vectorized prefix-DP stats.
- **Speed optimization:** φ on C∈[1/3,1] is attained by supports m≤3 (validated equal to Phase36 phi7 on 1001-point grid); `fast_stats_m3.py` uses only m=2,3 candidates (vs 27) for ~2–3× speedup. Full117649 would still require a long run under shared CPU load; scan stopped at lead wrap.
- Checkpoint outputs: `outputs/checkpoints/rows.jsonl` (one unique row per evaluated s, appended/flush), `outputs/checkpoints/checkpoint.json` (aggregate best/top30 at wrap). Final partial aggregate: `outputs/02_partial_scan.json`, `outputs/summary.json`.
- Timings: precompute map <0.1s; progress reached first checkpoint 2000 rows in ~30.9s under shared load; further rows saved until wrap. Exact evaluated count/seconds in `summary.json` (parse rows.jsonl; killed job did not write a final timing line). `outputs/full_scan.log` has progress/NEWBEST lines.

## 2. Best covered rows (from `02_partial_scan.json`)

| s | D | R_phi | R2 | R_J | R_full | E[a] | target | C_full |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **[0,0,0,0,0,0]** | 5043 | **1.011856245252067** | .604154186391844 | .486510357364016 | −.013037673952462 | 6.566823679618614 | 3.866956903557718 | .021196499484249 |
| [0,0,0,1,4,5] (best R2) | 5945 | 1.098003548235195 | **.539781145691350** | .402254925119 | −.175628283895 | 6.902660643227 | 4.064718733059 | .020463950579 |

Top30_Rphi, full rows and D range in `02_partial_scan.json`; best rows are s0 / near-baseline; no lower than s0 in covered low-D prefix.

## 3. Caveats / verification status

- **Coverage is partial** (exact count in summary): all covered rows unique; no duplicates/NaNs; checkpoint rows are consistent with prior Phase53 s0 values to float rounding (R_phi 1.011856245252067 vs Phase53 same; R2 .604154186391844).
- A complete117649 verification/minimum proof is **not** claimed; rows not evaluated remain unknown. `complete=false` in all outputs.
- No R_phi≤0 counterexample found in covered rows; no lower than known n21 best `.998936099358` or n18 `.859365582278` or n12 `.569253308209`.
- No finite-only `Theta(C7)` claim; corridor unchanged.

## Files/reproduce

- `scripts/01_full_scan.py` (full candidate order + checkpointed scan; uses `fast_stats_m3.py`), `scripts/fast_stats_m3.py` (m≤3 optimized vectorized stats).
- `outputs/checkpoints/rows.jsonl` (all evaluated rows), `outputs/checkpoints/checkpoint.json`, `outputs/02_partial_scan.json` (aggregate), `outputs/summary.json`, `outputs/full_scan.log`.
- `README.md`, `submission.md`, `submission.json`.

No files outside scope; no `__pycache__`.
