# p6_w10 — Unified Calibration Compass Harness (`W32.3`, `C_5`, `G_27`, `G0`)

Single runnable red-team audit script wrapping [`scripts/calibration_suite.py`](../../../../../../../scripts/calibration_suite.py) and capturing all calibration checks in [`output.json`](output.json).

**Reproduce:**
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w10/script.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod6_redteam/p6_w10/output.json
```
Result: `status: "PASS"`, zero warnings under `-W error`, runtime `2.4209 s`.

---

## Non-Candidate & Closed-Bucket Disclosure
- `is_candidate: false`, `gate_passed: false` — this is a **calibration/audit harness**, not a new `Theta(C_7)` upper bound or Species 1/2 candidate.
- Closest closed buckets: **Bucket 2 / 16** (Haemers rank witness `I_27 - G_27` on `G_27` is deliberately reproduced as the positive control `7 < 9`) and **Bucket 3** (Lovász `vartheta` SDPs on all calibration graphs are deliberately solved as ground-truth anchors).

---

## 1. Exact / Computer-Assisted Checks (`exact arithmetic` / exact combinatorial verification)
- **Cubic-field `Z[rho]` `W32.3` window** (60-digit `decimal`, `rho = 2 cos(pi/7)`):
  - `rho = 1.80193773580483825247...`, minimal polynomial `rho^3 - rho^2 - 2 rho + 1` residual `2e-59`.
  - `vartheta(C_7) = 7 rho / (2 + rho) = 3.31766720739409539273...`
  - `vartheta(Cbar_7) = 1 + 2/rho = 5 + 2 rho - 2 rho^2 = 2.10991626417474238284...` (poly-minus-frac residual `3e-59`; product minus 7 residual `1.1e-58`).
  - Open-left `W32.3` window: `(2.109916264174742, 2.23606797749979]`, width `0.1261517133250473...`
  - Narrowed slices:
    - at `THETA_LOWER_LEAN = 3.258840066218353`: `[2.148003540450818, 2.236067977499790]`
    - at `THETA_LOWER_C23 = 3.2588407547461085`: `[2.148003086620708, 2.236067977499790]`
    - at `3.30`: `[2.121212121212121, 2.236067977499790]`
- **Gate v7 & `W32.3` co-homomorphisms verified on adjacency matrices:**
  - `P3 <= Kbar_2` `[0, 0, 1]`, `C4 <= Kbar_2` `[0, 0, 1, 1]`, `P6 <= Kbar_3` `[0, 0, 1, 1, 2, 2]`, `P6 <= C7` `[0, 0, 2, 2, 4, 4]`, `Cbar_7 <= C5` `[0, 2, 0, 2, 4, 1, 3]`, `C5 <= C7` `[0, 0, 2, 2, 4]`.
  - Exact brute-force independence numbers: `alpha(P3)=2`, `alpha(C4)=2`, `alpha(P6)=3`, `alpha(C5)=2`, `alpha(C7)=3`, `alpha(Cbar7)=2`, `alpha(C9)=4`, `alpha(Pet)=4`.
- **Haemers `G_27 = SRG(27, 10, 1, 5)` positive control:**
  - `A^2 = 5J + 5I - 4A` verified exactly; spectrum `10^1, 1^20, (-5)^6`; Hoffman ratio `vartheta(G_27) = 27*5/(10+5) = 9`, `vartheta(Gbar_27) = 3`.
  - Fitting matrix `B = I_27 - G_27` (`B_ii = 1`, `B_ij = 0` on all non-edges) has **exact `Q`-rank `7`** (Fraction Gaussian elimination) and exact `F_p`-rank `7` for `p in {2, 3, 5, 7, 11}`.
  - Strict gap verified: `7 < 9` (gap `2`, ratio `7/9 = 0.7777777778`).
  - Independent set of the 6 `a`-lines verified (`size = 6`, `0` conflicts).
- **`C_5^4` nonlinear keyed-flat control & `A38-2` `Gate G1` witness:**
  - `calibration_suite.c5_nonlinear_keyed_flat_4d()` verified exact size `25 = sqrt(5)^4`, `0` conflicts in `C_5^4`.
  - Proved **not** a coset of an `F_5`-subspace (`F_5` affine rank `3`, explicit closure failure `(1,2,1,0) + (1,2,1,0) = (2,4,2,0) not in S`), contrasted with linear `C_5^4` (coset = `True`, `F_5` affine rank `2`).
  - `A38-2` witness `T' = {(2, eps_2..eps_5) : eps_j in {1, 4}}` in `C_5^5`: `|T'| = 16`, `|T' union {0}| = 17`, `0` conflicts.
- **Exact `0`-conflict verification** of staged witnesses `witness_REPAIRED_d4_108_from107_108v.json` (`M=108`) and `witness_W55555_M367v.json` (`M=367`) and every generated random greedy MIS trial.

## 2. Numerical Results (Dual-Solver SDPs & `G0` Random-MIS Ensembles)
- **Dual-solver SDP cross-check (`CLARABEL` + `SCS`)** across 13 graphs:
  - `W32.3` / Gate v7 graphs (`C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7, P3, C4, P6, C9, Pet`): max `CLARABEL` abs error `4.16e-10` (`C7_x_Cbar7`), max `SCS` abs error `7.37e-10` (`C7_x_Cbar7`).
  - `G_27`: `CLARABEL = 9.000000000009234` (`err = 9.23e-12`), `SCS = 9.000000000000654` (`err = 6.54e-13`).
  - `Gbar_27`: `CLARABEL = 3.000000000013590` (`err = 1.36e-11`), `SCS = 3.0` (`err = 0.0`).
- **`G0` random-MIS null ensembles (`np.random.default_rng(20261220)`):**
  - `KL/d` = `KL(P_diff_nz || P_mm_nz) / d` (nats), `P_mm_nz` uniform on `Z_q^d \ {-1,0,1}^d`.
  - Lovász negative-eigenvalue shell `b = |{j : chi_j in {(q-1)/2, (q+1)/2}}|` (`{3,4}` for `C_7`, `{2,3}` for `C_5`), distinct from raw Hamming weight-1 (`coord_weight1_non_principal_mass_share`).

| Graph | Reference vs Null (`n_trials`) | `M` | `diff_supp` | `KL/d` (nats) | `E_add / M^3` | `max|F|/M` | `lovasz b=1` | `lovasz b=1..3` | `pm3 enrich` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `C_5^4` | Null (`30`) | `17.27 ± 0.78` | `0.4083` | `0.2433 ± 0.0247` | `0.1397` | `0.5991` | `0.4217` | `0.9228` | — |
| `C_5^4` | Nonlinear keyed-flat | `25` | `0.1912` | `0.4449` (`z=+8.17`) | `0.3600` | `1.0000` | `0.4667` | `1.0000` | — |
| `C_5^4` | Linear `{(u,2u,v,2v)}` | `25` | `0.0441` | `0.7802` (`z=+21.74`) | `1.0000` | `1.0000` | `0.3333` | `1.0000` | — |
| `C_7^4` | Null (`25`) | `80.28 ± 1.31` | `0.9270` | `0.0558 ± 0.0043` | `0.0601` | `0.3466` | `0.5364` | `0.8585` | `0.9447` |
| `C_7^4` | Staged `d=4` (`M=108`) | `108` | `0.5353` | `0.2794` (`z=+52.22`) | `0.2041` | `0.6824` | `0.6372` | `0.9251` | `0.8281` |
| `C_7^5` | Null (`15`) | `239.93 ± 4.08` | `0.9650` | `0.0333 ± 0.0013` | `0.0230` | `0.2321` | `0.4411` | `0.8624` | `1.0061` |
| `C_7^5` | Staged `d=5` (`M=367`) | `367` | `0.5357` | `0.2674` (`z=+183.03`) | `0.1343` | `0.6810` | `0.5327` | `0.9150` | `1.3565` |

## 3. What Was Killed / Negative Controls Verified
- `check_w32_window` correctly rejects:
  - Lovász `vartheta` (`beats_vartheta_c7 = false`, not in open-left `W32.3` window),
  - fractional clique cover / Haemers `H_f = (3.5, 7/3, 2.5)` (`beats_vartheta_c7 = false`),
  - independence number `alpha = (3, 2, 2)` (`c5_sound = false`, `product_ge_7 = false`),
  - illegal `(3.29, 2.10, sqrt(5))` (`product_ge_7 = false`),
  - illegal `(3.29, 2.25, sqrt(5))` (`cbar7_le_c5 = false`).
- `G0` null check confirms the `A38-3` lesson: random greedy MIS sits much closer to uniform `P_mm` (`KL/d = 0.0558, 0.0333`) than the high-rate structured codes (`KL/d = 0.2794, 0.2674`), and already puts `44–54%` of non-principal Fourier mass in the Lovász `b=1` shell (`{3,4}` coordinates).
- Note on staged `d=4, M=108` Fourier peak: `witness_REPAIRED_d4_108_from107_108v.json` gives `max|F|/M = 0.682408` and `b=1` share `0.637228` (slightly different from the `0.684613` / `0.634240` listed in `MASTER_OBSTRUCTION_MAP_2026-12-20.md` §6 E2, which was computed on another `M=108` witness/run).
