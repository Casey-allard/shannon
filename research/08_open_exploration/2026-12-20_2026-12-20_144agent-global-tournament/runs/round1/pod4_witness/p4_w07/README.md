# `p4_w07` — `d=6` Non-Function-Graph & Chiral-Coset Perturbation (`M=1,109`)

## Summary
Tested four CPU-only SA / min-conflict tabu perturbation regimes starting from the read-only Stage 22 pure function-graph record `research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt` (`|S|=1,109` in `C_7^{boxtimes 6}`, `N=117,649`, `deg=728`) in [script.py](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w07/script.py) (runtime `63.17s`, seed `20261220`, zero warnings under `python3 -B -W error`). Complete verified JSON output is in [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w07/output.json).

**Not an upper-bound candidate (`is_candidate: false`, `gate_passed: false`).** Closest exclusion-map context: Buckets `12` (additive energy), `18` (multi-mode Bohr dichotomy), and `22` (`B_0` leakage). Does not use any of the five auto-rejected families.

## What Is Verified (Exact Check of Saved Independent Sets)
All saved witnesses pass exact uniqueness, range `[0..6]^6`, and zero-conflict adjacency verification in `C_7^{boxtimes 6}`, plus FFT Parseval error `0.0` and `sum_{k>=1} Delta_k = vartheta(C_7)^6 - M` error `<= 1.03e-12`:

| Witness File | Regime / Tag | `|S|` | `max_fibers` | `ax5` dbl | `ax4` tri | `|S∩(-S)|` | `max_t |S∩(t-S)|` | `Δ_1` | `Δ_2` | `B_0` frac | `max|xhat|` | `E_add/rand` | `sym_diff` |
|---|---|---:|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| baseline (read-only) | `witness_wa_d6_func_1109.txt` | 1109 | `[2,2,2,2,3,1]` | 0 | 32 | 4 | 598 (`0.5392`) | 8.796 | 6.447 | 0.01447 | 0.5274 | 2.652 | 0 |
| [best_witness.txt](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w07/best_witness.txt) / [best_nonfunc_witness.txt](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w07/best_nonfunc_witness.txt) | `A_plateau_from1109_nonfunc` | 1109 | `[2,2,2,2,3,2]` | 11 | 32 | 2 | 598 (`0.5392`) | 6.301 | 7.185 | 0.01447 | 0.5292 | 2.676 | 578 |
| [best_chiral_witness.txt](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w07/best_chiral_witness.txt) | `A_nonfunc_trial0_ruin5` | 1109 | `[2,2,2,2,3,2]` | 10 | 32 | 0 | 590 (`0.5320`) | 7.237 | 4.526 | 0.01440 | 0.5274 | 2.668 | 508 |
| (in `output.json`) | `C_combined_nonfunc_chiral_t0` | 1109 | `[2,2,2,2,3,2]` | 11 | 32 | 0 | 566 (`0.5104`) | 7.544 | 5.153 | 0.01439 | 0.5291 | 2.646 | 586 |
| (in `output.json`) | `C_combined_nonfunc_chiral_t1` | 1109 | `[2,2,2,2,3,2]` | 12 | 32 | 0 | 580 (`0.5230`) | 8.122 | 4.480 | 0.01400 | 0.5275 | 2.655 | 596 |

*(Full exact `Delta_1..Delta_6`, `B_0`, `w_H`, and `b_Lov` breakdowns for every run are recorded in [output.json](file:///Users/casey.allard/Library/Mobile%20Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w07/output.json).)*

## What Is Only Numerical (Structural Findings)
1. **Pure function-graph constraint is completely soft at `M=1,109`:** Breaking `ax=5` (`max_fiber = 1 -> 2`) required only `2, 5, 10` surgical swaps (`sym_diff = 4, 10, 20` in `A_forced_dbl{2,5,10}_1109`), and plateau/combined SA reached `d5 = 10..12` at `M=1,109` while cutting Lovász weight-1 leakage `Δ_1` by `28.4%` (`8.796 -> 6.301`) and achieving strict origin chirality `|S ∩ (-S)| = 0`.
2. **The true rigid skeleton is the `chi*=(2,5,2,5,0,5)` coset wave + `t*=(0,4,0,4,5,4)` inversion center + `32` `ax=4` triples:** Across `sym_diff = 508..596`, every `M=1,109` perturbed code kept `F_7`-rank `6/6`, exact `t*=(0,4,0,4,5,4)` as the unique global `max_t |S∩(t-S)|` center, exact `32` `ax=4` triples, and moved at most `2` vertices across `chi*` cosets (baseline `[195,48,13,48,165,313,327]` vs `A_plateau` `[195,48,12,48,165,313,328]`).
3. **Breaking `t*` vs escaping to a random chiral basin:** Hard-forbidding `S ∩ (t* - S)` collapsed `M` to `934` (recovering to `1,016` on free release). Dropping the 3 sparse cosets `{1,2,3}` of `chi*` with `t_start=1.6` melted the code into a flat, nearly random globally chiral basin (`M=870`, `max_t |S∩(t-S)|=30` (`0.034`), `E_add/rand=1.193`, `sym_diff=1,835`).

## What Failed / Was Killed
- **Target `M >= 1,110` lift:** Not achieved. All 4 Regime D fixed-cardinality min-conflict tabu probes (`unconstrained`, `doubleton_kick`, `chiral_trimmed_kick`, `heavy_ruin_pad`, 6,000 iters each) stalled at `best_edges = 1`.
- **Origin-chirality-breaking as a basin escape:** Trivial (`|S ∩ (-S)| = 4 -> 0` at `M=1,109` without leaving the `t*` / `chi*` basin).
- **Nothing proved about `alpha(C_7^{boxtimes 6}) <= 1,109` or `Theta(C_7)`:** All results are finite-power numerical searches and exact verifications of the saved independent sets.

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod4_witness/p4_w07/script.py
```
