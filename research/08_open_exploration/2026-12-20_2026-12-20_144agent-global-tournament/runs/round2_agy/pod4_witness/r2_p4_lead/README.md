# `r2_p4_lead` — Pod 4 Round-2 Lead Independent Verification & Synthesis

**Status:** `computer-assisted (exact arithmetic)` (`is_candidate: false`, `gate_passed: false`)  
**Pod summary:** [`../POD4_R2_SUMMARY.md`](../POD4_R2_SUMMARY.md)  
**Full witness catalog:** [`../witness_catalog_r2.json`](../witness_catalog_r2.json)  
**Full verification ledger:** [`output.json`](output.json)

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod4_witness/r2_p4_lead/script.py
```

Runtime: `36.635 s` (Python `3.15.0`, exit code `0`, zero warnings, zero `__pycache__` or compiled binaries).

## Summary by Epistemic Tier

- **Computer-assisted (exact arithmetic):**
  - `10/10` adversarial positive/negative self-tests passed.
  - `389/389` explicit witnesses verified with **two independent zero-shared-code exact methods** (Method A: Python big-int bitmasks; Method B: vectorized NumPy chunked all-pairs Lee distance / adjacency submatrix), `0` failures, `0` method disagreements, `305` unique canonical SHA-256 witnesses, `36/36` co-homomorphisms.
  - **New `d=6` record `M = 1,119`** (`rate = 3.222095050286`, `+1` over `stage25` `1,118`, `+10` over `stage22` `1,109`): `10/10` pairwise-distinct maximal sets (`6` from `r2_p4_w09`, `4` from `r2_p4_w10`, cross-worker `∩ ∈ [790, 862]`).
  - `d=7` max verified remains `M = 3,686` (`23` unique canonical maximal sets across `25` files); `d=8` max verified remains `M = 12,143` (`4` unique canonical maximal sets).
  - `p4_w09` `d=7 M=3,674` (`r2_p4_w23`, coords == decoded base-7 IDs, maximal) and `p4_w11` `d=7 M=3,565` (`r2_p4_w24`, maximal) both verified and persisted.
  - `G_27`: `SRG(27,10,1,5)`, `rank_Q(I_27 - A_{G_27}) = 7`, `72/72` sixers, `G_27 ⊠ Schlafli` diagonal `M=27`.
  - Gate v8 CE library: `r2_p4_w27` covers `22/26` expected graphs (`64/64` pass, `36/36` co-homs); `r2_p4_lead` verified `4/4` canonical supplements (`C_11=5, C5_sq=5, C7_sq=10, C7_x_Cbar7=7`) for `26/26` combined coverage.
  - Round-2 Exclusions 1–3 independently verified (`POD1C` exact `Q(rho)`: `1.0180261825888781 > 1`; `P_3^10` exact `Fraction`: `|Phi-1| = 8.010355185383964e-08 <= 3.24e-7`, width `1.17e-42`; Shearer `k < d` strictly `> vartheta(C_7)`, flagging literal `>= 3.419` fails on `d6_1109 k=5`, `d7_3670 k=5,6`, `d7_3686 k=6`, `d8_12143 k=6,7`).
- **Numerical:** Float64 6D FFT profiles on all 10 `M=1,119` sets + staged `d=6` baselines (`Parseval rel err <= 2.04e-16`), and 7D FFT spot checks on `staged_d7_3686` and 6 hero `M=3,686` witnesses (`Parseval rel err <= 1.24e-16`).
- **Killed / Not achieved:** No `d=7 M >= 3,687` or `d=8 M >= 12,144` witness produced (finite search negative only, not an upper-bound proof). No asymptotic `Theta(C_7)` upper bound claimed.
