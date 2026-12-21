# p6_w22 — Species 1 Audit Protocol: `d=4..7` Record-Code Compatibility

**Pod:** `pod6_redteam` | **Status:** `computer-assisted (exact arithmetic)` (audit tool, `is_candidate: false`)

## What Was Built

[script.py](script.py) is a standalone adversarial sanity checker (zero imports from candidate evaluators or other round-1 pods) that verifies any claimed finite-`d` upper bound, Species 2 functional tuple, Species 1 margin claim, or `P_d(rho)` / `Q_d(rho)` Booleanity bound against independently re-verified `C_7` record codes, `C_5` controls, `G_27` positive control, and continuous Lovász `vartheta` controls.

Run full self-audit (1.9953 s):
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```
Audit an external claim JSON (exits `0` if compatible, `2` if contradicted):
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --claim-json claim.json
```

## Exact Integer / Rational Verifications (`computer-assisted (exact arithmetic)`)

Every witness below passed **two independent exact-integer verifiers** (`python_exact_dense_grid_neighbor_scan` and `numpy_exact_uint8_pairwise`) with 0 bad coordinates, 0 duplicates, 0 conflicts, and exact unrestricted cube-packing `y_max = 1`, `sum(y) = sum(y^2) = 2^d * M`:

| ID | `d` | `M` | Tier | `M^(1/d)` | `floor(vartheta^d)` | `y_max` | `B_0` leak (float64 DFT) | SHA-256 prefix |
|---|---:|---:|---|---:|---:|---:|---:|---|
| `d1_M3_exact` | 1 | 3 | embedded | 3.0000000000000000 | 3 | 1 | (see `output.json`) | — |
| `d2_M10_exact` | 2 | 10 | embedded | 3.1622776601683793 | 11 | 1 | (see `output.json`) | — |
| `d3_M33_orbit0` | 3 | 33 | `c7_cube_33_orbits.txt` | 3.2075343299958265 | 36 | 1 | (see `output.json`) | — |
| `d4_M108_staged` | 4 | 108 | staged prompt | 3.2237097954706257 | 121 | 1 | `0.0724974287` | `491d27b89b605990` |
| `d5_M367_staged` | 5 | 367 | staged prompt | 3.2578659667835159 | 401 | 1 | `0.0605848506` | `ce245a1ebca732d2` |
| `d6_M1109_staged` | 6 | 1109 | staged prompt | 3.2172780132542078 | 1333 | 1 | `0.0443548670` | `19d5e13f704893c0` |
| `d6_M1118_repo_e3` | 6 | 1118 | repo record (§6 E3) | 3.2216149645731530 | 1333 | 1 | `0.0458955285` | `0bbc6ad02148589e` |
| `d7_M3670_staged` | 7 | 3670 | staged prompt | 3.2302639388852026 | 4424 | 1 | `0.0174948719` | `205476ce9aa28ec5` |
| `d7_M3686_staged` | 7 | 3686 | staged prompt | 3.2322720320894334 | 4424 | 1 | `0.0204606121` | `0ddd040020823bfe` |

- **Stronger `d=6` record note (§6 E3):** The staged prompt floor is `M(6) >= 1109`, while `d6_chiral_1118_champion.json` in the repo establishes `M(6) >= 1118`. Strict mode (`strict_repo_records: true`, default) enforces `1118`; staged-only mode enforces `1109` and emits a warning if `1109 <= U(6) < 1118`.
- **Product lifting:** All 10 cross-dimension inequalities (`108 >= 10^2, 3*33`; `367 >= 10*33, 3*108`; `1109 >= 33^2, 3*367`; `1118 > 1109`; `3686 >= 10*367, 33*108, 3*1118`) hold exactly.
- **`C_5` exact controls:** `M(C_5^1)=2`, `M(C_5^2)=5` (linear), `M(C_5^3)=10`, `M(C_5^4)=25` (nonlinear keyed-flat) all dual-verified with 0 conflicts and `y_max=1`.
- **Positive control (`G_27`):** Exact rational Gaussian elimination over `Q` confirms `rank(I - A(G_27)) = 7 < 9 = vartheta(G_27)`.
- **Exact `Fraction` arithmetic on claims:** Rejects 1-ULP rounding cheats (e.g., `phi_c7 = 3.25884`, `C7=3.317667207394095, Cbar7=2.109916264174742` whose product is strictly `< 7`).
- **Adversarial mutant suite:** `25/25` synthetic negative mutants and positive controls pass; `4/4` verifier self-mutation tests catch injected adjacent-edge and duplicate corruptions on `d=4 M=108`.

## Numerical Diagnostics (Explicitly NOT Exact Proofs)

- **CLARABEL Lovász SDP controls:** `C_5 = 2.2360679793` (`err=1.84e-9`), `C_7 = 3.3176672104` (`err=3.04e-9`), `Cbar_7 = 2.1099162676` (`err=3.41e-9`), `G_27 = 9.0000000924` (`err=9.24e-8`), `C_7 * Cbar_7 = 7.0000000177`.
- **Float64 `q^d`-point DFT `B_0` leakage:**
  - `C_5^2` (`M=5`) and `C_5^4` (`M=25`) have `B_0` leakage `8.46e-34` and `6.02e-34` (numerically on the `B_0=0` optimal face `P_d(sqrt(5))`).
  - `C_7^{4..7}` record codes have **nonzero** `B_0` leakage (`1.75%–7.25%` of non-principal Parseval mass). Therefore, they are **NOT** feasible in the `B_0=0` optimal-face polytope `P_d(rho)` — they directly refute only **unrestricted** `Q_d(rho) = {x >= 0, sum x = rho^d, y <= 1}` claims at `rho <= M_d^(1/d)` via `x = (rho^d / M_d) 1_I`.

## Audited Gaps in `checks/verify_candidate.py` v7

Read-only inspection confirms `verify_candidate.py` v7 enforces `C7 >= 3.258840066218353` and Species 1 margins `> (3/7)^d * (1 + 1e-9)` at `d=5,6,7`, but does **not** explicitly audit finite-`d` upper-bound tables `U(4..7)` against `108/367/1109/1118/3686`, `P_d(rho)`/`Q_d(rho)` Booleanity claims, or witness file SHA-256 integrity. This tool fills those gaps.

## What Was Killed / Not Claimed

- No new upper bound on `Theta(C_7)` is claimed (`is_candidate: false`).
- Closest closed buckets noted for audit taxonomy: `18, 20, 22, 25, 26, 27`.
- No protected files were modified and no other round-1 pod directories were read.
