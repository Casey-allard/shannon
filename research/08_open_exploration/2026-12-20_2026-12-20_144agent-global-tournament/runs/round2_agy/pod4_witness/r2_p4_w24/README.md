# r2_p4_w24 — Audit of Round-1 `p4_w11` Unpersisted `d=7, M=3,565` Claim

## Verdict
**`REPRODUCED_AND_PERSISTED`** (`status = "computer-assisted (exact arithmetic)"`, `is_candidate = false`, `gate_passed = false`).

Round-1 `p4_w11` (`runs/round1/pod4_witness/p4_w11/script.py`, SHA-256 `f26b74c3d7e5aadc0d30412702e4be951bf65b41f975f656dcbdd1e4074bf664`) computed `lift_34` (`d=7, M=3,565`) only in memory as a bonus check and did not persist its coordinates to disk (only `witness_d8_12112.json` was saved). This audit reproduces the construction deterministically, persists its exact coordinates to [witness_d7_3565.json](witness_d7_3565.json), reloads the file from disk, and verifies it with three independent exact methods.

## Persisted Witness
- **File:** [witness_d7_3565.json](witness_d7_3565.json) (`58,010` bytes, canonically sorted by base-7 integer encoding)
- **SHA-256:** `f6fac6eddc69ff725fde6ec322f1dfcb84a163cefa5c639924fa36c9e1541693`
- **Dimension / Size / Rate:** `d = 7`, `M = 3,565` (`+1` over plain `33 × 108 = 3,564`), $M^{1/7} = 3.2168964119930124$ (gap `0.10077079540108347` below $\vartheta(C_7) = 3.317667207394096$)

## Exact Decomposition (Matches `p4_w11` Claim Exactly)
- **Source codes (read-only, independently re-verified):**
  - `d=3, M=33`: `research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt` (SHA-256 `efd82d50...`, `0` conflicts, `0/343` uncovered)
  - `d=4, M=108`: `research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json` (SHA-256 `491d27b8...`, `0` conflicts, `0/2,401` uncovered)
- **`d=3` Venn `O + H` `C_5`-homomorphism** (shifts `[0,0,0]`, `[3,4,5]`, `[1,5,1]`): union `61`, LP `33.5`, `|O_3| = 21` (`0` internal edges), `|H_3| = 25` (`28` edges), `0` cross-edges, `c5_weights = [11, 11, 1, 1, 1]`, $\alpha_{C_5} = 12$ (`21 + 12 = 33`).
- **`d=4` Venn `O + H` `C_5`-homomorphism** (`A4`, `(A4[:,[0,3,2,1]]+[0,4,0,3]) % 7`, `(A4+[1,1,0,5]) % 7`): union `245`, LP `108.5`, `|O_4| = 18` (`0` internal edges), `|H_4| = 181` (`358` edges), `0` cross-edges, `c5_weights = [83, 85, 7, 3, 3]`, $\alpha_{C_5} = 90$ (`18 + 90 = 108`).
- **Exact `C_5 ⊠ C_5` MWIS** (exhaustive enumeration over all `571` maximal independent sets): optimal value `1,081` (`+1` over `12 × 90 = 1,080`) at active pairs `[[0,0], [1,2], [2,4], [3,1], [4,3]]`.
- **Exact size identity:**
  $$21 \cdot 18 + 21 \cdot 90 + 12 \cdot 18 + 1{,}081 = 3{,}565.$$

## Separated Evidence Summary

### Computer-Assisted Exact Arithmetic
- **Verifier 1 (`2^7`-cube disjointness on $\mathbb{Z}_7^7$, reloaded from disk):** `456,320 / 456,320` unique cells stamped (`128 × 3,565`), `0` conflicts, `0` duplicates (`0.0289s`).
- **Verifier 2 (independent pairwise Lee distance, reloaded from disk):** `6,352,830` pairs checked, `0` conflicts, `0` duplicates (`0.2335s`).
- **Verifier 3 (pure-Python `3^7`-neighborhood hashset + exact coverage on $\mathbb{Z}_7^7$, reloaded from disk):** `0` conflicts, `0` duplicates (`1.1963s`), **`0 / 823,543` uncovered vertices — exact maximal independent set** (`0.1355s`).
- **Overlaps with existing codes:** `596` shared vertices with plain `33 × 108`, `18` with staged `d=7, M=3,670`, `20` with staged `d=7, M=3,686`.
- **1D slice counts:** min `419`, max `641`, ratio `1.529833` (positive on every coordinate slice).

### Numerical Diagnostics
- Float64 DFT on $\mathbb{Z}_7^7$: `max_{χ≠0} |x̂(χ)|/M = 0.713625`, canonical `b=1` max `0.118625` (`0` heavy `b=1` modes `> 0.5`, `b=1` non-DC Parseval share `0.000266`).

### Not Achieved / Not a Record / Excluded
- Not a `d=7` record: `-105` vs staged `M=3,670` (rate `3.230264`) and `-121` vs staged `M=3,686` (rate `3.232272`).
- Greedy extension from uncovered vertices was not needed (`0` uncovered vertices in $\mathbb{Z}_7^7$).
- Not a Gate v8 Species 1/2 candidate (`is_candidate = false`, `gate_passed = false`); closest diagnostic buckets: `18`, `19`.

## Reproduce
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_w24/script.py
```
Runtime: `1.972s`.
