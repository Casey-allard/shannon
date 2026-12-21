# `r2_p3_w10` — `d=4` Full vs `(E^4)`-Only Terwilliger Block Ablation (Bucket 27 Check)

## Headline Verdict
- **Status:** `numerical` (Bucket 27 diagnostic ablation; `is_candidate: false`, **not** an asymptotic $\Theta(C_7)$ bound).
- **Exact `C_7^4` comparison ($\vartheta(C_7)^4 = 121.15219321$, `3,161` `G_4`-orbits, `19` Schur–Weyl blocks, `328,617` nnz, `CLARABEL` `status=optimal`):**
  - **`(E^4)`-only** (`k=0, lam=(4,), mu=()`, 1 block `31×31`): **`121.152194`** (ratio **`1.000000`**, drop `0.000000`).
  - **`FULL` 19-block $H_0$-reduced 3-point Terwilliger SDP:** **`119.536715`** (ratio **`0.986666`**, per-dim root **`3.306552`**, drop **`1.615478`**).
- **Bucket 27 finite-`d=4` erratum caught:** Bucket 27 reported $\vartheta_3(C_7^d)/\vartheta(C_7)^d$ as `0.9043 -> 0.9321 -> 0.9620 -> 1.0000`. On the true full 19-block `d=4` SDP, the ratio is **`0.986666` (`< 1.000000`)**, certifying $\alpha(C_7^{\boxtimes 4}) \le \lfloor 119.536715 \rfloor = 119$ (vs. $\lfloor \vartheta^4 \rfloor = 121$). This does **not** overturn Bucket 27's asymptotic fixed-level kill: $\vartheta_3(C_7^{\boxtimes d})/\vartheta(C_7)^d \ge 1 - (3/7)^d + \vartheta^{-d} \to 1$ (`0.974518` at `d=4`, vs. observed `0.986666`).
- **Which irrep blocks drive the drop below `1.000000` at `d=4`:** A **3-sector synergy** (`k=0` + `k=1` + `k=2`). Every individual sector pair with `k=0` stays strictly locked at `1.000000`:
  - `k=0` (all 5 $E^{\otimes 4}$ blocks): **`121.152193` (`1.000000`, `0.00%` of drop)**
  - `k<=1` (`E^4 + E^3 O`, 8 blocks): **`121.152193` (`1.000000`, `0.00%` of drop)**
  - `k=0 + k=2` (no `k=1`, 9 blocks): **`121.152193` (`1.000000`)**
  - `k=0 + k=3` (no `k=1,2`, 8 blocks): **`121.152193` (`1.000000`)**
  - `k=0 + k=4` (no `k=1,2,3`, 9 blocks): **`121.152193` (`1.000000`)**
  - **`k<=2` (adds 4 $E^{\otimes 2} O^{\otimes 2}$ blocks, 12 total):** **`119.934257` (`0.989947`, drop `1.217937`, `75.39%` of full drop)**
  - **`k<=3` (adds 3 $E O^{\otimes 3}$ blocks, 15 total):** **`119.560569` (`0.986863`, drop `1.591624`, `98.52%` of full drop)**
  - **`FULL` (adds 4 $O^{\otimes 4}$ blocks, 19 total):** **`119.536715` (`0.986666`, drop `1.615478`, `100.00%` of full drop)**

## Exact Separation of Claims
- **Proved / exact algebra:**
  - Group reduction $G_d = D_{2n}^d \rtimes S_d$, $H_0 = \mathbb{Z}_2^d \rtimes S_d$, $S = \{0\} \cup (\mathbb{Z}_n^d \setminus \{0,1,n-1\}^d)$ gives exact orbit counts `1+2+1=4` (`d=1`), `1+7+35=43` (`d=2`), `1+16+406=423` (`d=3`), `1+30+3130=3161` (`d=4`), and `dim` identities $\sum_\alpha \deg(\alpha) m_\alpha = |S|$ verified to `<= 4.4e-15` diag error and `<= 3.7e-14` symmetry error across all 19 `C_7^4` blocks (`terwilliger_sw.py`).
  - Connected-component sparse Young/Specht basis reduction cuts `C_7^4` constraint nonzeros from `32,441,319` to `328,617` (`98.7x` reduction) with identical eigenvalues.
  - Vertex-transitivity lower bound $(1 - (3/7)^4)\vartheta(C_7)^4 = 117.065010$ (`+1 = 118.065010`, ratio `0.974518`), matching Bucket 27 E1 verbatim.
- **Numerical (`CLARABEL`, `status=optimal`, all `min_dual_eig > 0`):**
  - `C_5` calibration (`script.py --mode fast`): `C_5^1 = 2.000000` (`gap=2.07e-10`), `C_5^2 = 5.000000` (`gap=9.62e-11`).
  - `C_7` across `d=1..4`:

| `d` | $\vartheta(C_7)^d$ | `k<=0` (`E^d`) | `k<=1` | `k<=2` | `k<=3` | `FULL` (`k<=d`) | `FULL` root | VT LB `+1` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | `3.317667` | `1.000000` | `0.904250` | — | — | `3.000000` (`0.904250`) | `3.000000` | `2.895810` (`0.872845`) |
| 2 | `11.006916` | `1.000000` | `0.950299` | `0.932183` | — | `10.260454` (`0.932183`) | `3.203194` | `9.985237` (`0.907179`) |
| 3 | `36.517283` | `1.000000` | `0.999337` | `0.963065` | `0.961942` | `35.127508` (`0.961942`) | `3.275034` | `34.642745` (`0.948667`) |
| 4 | `121.152193` | `1.000000` | `1.000000` | `0.989947` | `0.986863` | **`119.536715`** (`0.986666`) | **`3.306552`** | `118.065010` (`0.974518`) |

  - **`C_7^4` `CLARABEL` receipts** (`tol=1e-8`, `max_c_mult = 384`):
    - `E^4` only (1 blk): `val=121.152194`, `gap=2.39e-08`, `min_d=+2.72e-09`, `raw_eq=3.92e-07`, `rel_eq=1.02e-09`, `1.5s`.
    - `k=0` (5 blk): `val=121.152193`, `gap=2.79e-09`, `min_d=+1.12e-10`, `raw_eq=5.28e-08`, `rel_eq=1.38e-10`, `7.5s`.
    - `k<=1` (8 blk): `val=121.152193`, `gap=1.72e-09`, `min_d=+1.05e-09`, `raw_eq=2.83e-07`, `rel_eq=7.37e-10`, `102.7s`.
    - `k<=2` (12 blk): `val=119.934257`, `gap=2.50e-10`, `min_d=+1.31e-10`, `raw_eq=2.82e-07`, `rel_eq=7.34e-10`, `424.9s`.
    - `k<=3` (15 blk): `val=119.560569`, `gap=4.16e-10`, `min_d=+6.77e-10`, `raw_eq=8.61e-07`, `rel_eq=2.24e-09`, `300.4s`.
    - `FULL` (19 blk): `val=119.536715`, `gap=7.68e-10`, `min_d=+3.37e-10`, `raw_eq=1.02e-06`, `rel_eq=2.66e-09`, `1601.7s`.
    - Note: `raw_eq` is unnormalized `dual_stationarity_residual` across objective weights up to `384`; dividing by `max_c_mult = 384` gives `rel_eq <= 2.66e-09` on every solve.
  - **Lower-`d` single-block / LOO structure (`output.json`):**
    - `C_7^2`: `E^2 + (k=1, lam=(1,), mu=(1,))` alone drops to `10.654738` (`0.968004`, `47.2%` of drop). Removing either `k=0, lam=(2,)` or `k=1, lam=(1,), mu=(1,)` collapses back to `1.000000`.
    - `C_7^3`: **no** single `E^3 + block_i` drops below `1.000000`. Removing either `k=0, lam=(3,)` or `k=1, lam=(2,), mu=(1,)` collapses back to `1.000000`. Biggest non-collapsing LOO jumps: `k=0, lam=(2,1)` (`+1.124772`), `k=2, lam=(1,), mu=(2,)` (`+0.950973`), `k=1, lam=(1,1), mu=(1,)` (`+0.719156`).
- **Killed / excluded:** Bucket 27 fixed-level Terwilliger/Lasserre-$k$ remains **asymptotically closed** for $\Theta(C_7)$; `119.536715^(1/4) = 3.306552 > 3.30` and does not kill `rho=3.30` at `d=4`.

## Files & Reproduction
- `terwilliger_sw.py`: exact sparse Schur–Weyl $H_0$-reduction engine + `CLARABEL` dual-receipt builder.
- `script.py`: reproducible ablation driver (`--mode fast` verifies `C_5^1..2`, `C_7^1..3`, and `C_7^4` build + `E^4` + `k=0`; `--mode full-d4` reruns all `C_7^4` solves including `FULL` 19-block).
- `output.json`: machine-readable results (`k_cumulative_recorded`, `full_recorded`, `k0_plus_single_k_recorded` parsed verbatim from the live `CLARABEL` logs).
- `submission.json`: Round-2 submission record.
