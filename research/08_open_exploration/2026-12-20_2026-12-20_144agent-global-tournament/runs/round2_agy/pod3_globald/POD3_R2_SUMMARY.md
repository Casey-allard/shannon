# Pod 3 (`pod3_globald`) Round-2 AGY Lead Synthesis (`r2_p3_lead`)

**Date:** 2026-12-21  
**Auditor:** `r2_p3_lead`  
**Environment:** `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error` (`numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`, `scs 3.4.0`, `CUDA_VISIBLE_DEVICES=""`)  
**Corridor Impact:** **None.** `0` proof-verified candidates, `0` Gate v8 passes (`0/4` manifests pass), **no** all-$d$ $\Theta(C_7)$ upper bound, **no** move in the certified corridor.

---

## 1. Executive Verdict

All **27/27** Pod 3 workers (`r2_p3_w01`–`r2_p3_w27`) completed cleanly with **0** `submission.json` schema, status, file-existence, bucket-attestation, or gate-honesty issues, and **0** stray `__pycache__`/`.pyc`/compiled artifacts across `pod3_globald/`.

Status breakdown across the 27 workers:
- `computer-assisted (exact arithmetic)`: **6** (`w01`, `w02`, `w03`, `w04`, `w20`, `w22`)
- `numerical`: **17** (`w05`–`w19`, `w24`, `w25`)
- `killed`: **3** (`w21`, `w26`, `w27`)
- `refuted`: **1** (`w23`)
- `is_candidate: true`: **3** (`w19`, `w21`, `w27`); `gate_passed: true`: **0**; manifests audited under Gate v8: **4** (`w19`, `w20`, `w21`, `w27`).

### Three Major Verified Findings

1. **Exact `d=4` 3-Point Terwilliger SDP breaks the Bucket 25/26 degree-2 wall on $P_4(\vartheta)$, but saturates on $P_4(3.30)$:**
   - **On $P_4(\vartheta)$ ($\vartheta(C_7)^4 = 121.152193205292$):** direct `CLARABEL` (`r2_p3_w18`, `status='optimal'`/`Solved`, 19 $B_4$ blocks max `44×44`, `1,315` non-DC vars on $V_{\mathrm{eff}}=\{0\}\cup B_{\ge 1}$) strictly separates $\Phi_4(\vartheta), \Psi_4(\vartheta), E_{\mathrm{edge}}$ from Booleanity (`1, 1, 0`):
     - `cl=False` (`L(x_0), L(1-x_0)`): $\max \Phi_4(\vartheta) = \mathbf{0.9896307535}$, $\min E_{\mathrm{edge}} = \mathbf{0.0083390057}$ (`min_dual_eig >= +9.02e-14`, `max_eq_residual <= 2.66e-12`, `duality_gap <= 2.44e-10`).
     - `cl=True` (`L(x_0), L(1-y_0)`): $\max \Phi_4(\vartheta) = \mathbf{0.9418443019}$, $\min E_{\mathrm{edge}} = \mathbf{0.0422701089}$, $\max \Psi_4(\vartheta) = \mathbf{0.9848608633}$ (`min_dual_eig >= +1.80e-13`, `max_eq_residual <= 8.66e-12`, `duality_gap <= 2.95e-10`).
     - Independent `SCS` + projected weak-duality certificates (`r2_p3_w07`) **strictly bracket** all three `w18` optima: `M0+M1` $\le 0.9902856173$, `M0+M1+MQ` $\le 0.9432400860$, $\min E_{\mathrm{edge}} \ge 0.0416218523$.
     - Adding physical `t >= 0`, `Ma`, and active `clq3` (`r2_p3_w09`, **`SCS 3.4.0` numerical only — NOT `CLARABEL`-certified**) gives `0.97089773` (no-`clq3` round 0) and **`0.90881023`** (`dobj = 0.90857145`, `status='solved (inaccurate - reached max_iters)'`, `max_dual_residual = 8.90e-5`, `max_clq3_viol_present = 1.43e-3`).
   - **On $P_4(3.30)$ ($3.30^4 = 118.592100000000$):** **saturates at Booleanity `(Phi_4 = 1.0, E_edge = 0.0)`**:
     - `r2_p3_w18` `cl=True` (`CLARABEL`): $\min E_{\mathrm{edge}} = \mathbf{-2.046141\times 10^{-13}}$ (`optimal`/`Solved`, `min_dual_eig=+1.62e-14`, `max_eq_residual=4.04e-12`, `duality_gap=3.18e-11`); $\max \Phi_4(3.30) = \mathbf{0.999999999916686}$ (`AlmostSolved`, `min_dual_eig=+1.14e-10`, `max_eq_residual=1.43e-8`, `duality_gap=1.14e-7`).
     - `r2_p3_w09` full `T3+Ma+clq3` (`SCS 3.4.0`): `pobj = 1.0000007058`, `dobj = 1.0002003625` (`solved`, `max_dual_residual=9.53e-5`, `max_clq3_viol_present=1.74e-3`); phase transition occurs in $\rho \in (3.30, 3.31]$ (`rho=3.31` gives `0.975274` with active `clq3`, `0.999110` round 0).
     - `r2_p3_w08` / `w11`: convex mix $(3.30^4/\vartheta_3(C_7^4)) x^*$ achieves $\Phi_4(3.30) = 1.000000$; `B5_feas_330_3ptsum` (`SCS`) returns feasible (`dual=4.75e-11`).

2. **Bucket 27 finite-$d=4$ erratum caught & independently confirmed 4 ways (asymptotic kill intact):**
   - Bucket 27 informally printed $\vartheta_3(C_7^{\boxtimes d})/\vartheta(C_7)^d$ at $d=4$ as `1.0000`. The true full 19/38-block value is **$\vartheta_3(C_7^{\boxtimes 4}) \approx 119.5367$** (ratio **`0.986665..0.986666`**, 4th root **`3.306552`**, implying $\alpha(C_7^{\boxtimes 4}) \le 119$):
     - `r2_p3_w08` (NT-IPM-BLAS3, 38 blks): primal `119.53667986`, raw dual `119.53667901`, conservative padded dual UB `119.55573583` (`3.30655155/dim`).
     - `r2_p3_w17` (`CLARABEL` `AlmostSolved`, 19 $M_0$ + trivial $M_{\overline{0}}$ + lazy check `min_eig >= +9.14e-6` on all 18 remaining $M_{\overline{0}}$ blks): primal `119.53668231`, dual `119.53668293`, $\ell_1$-padded dual UB `119.53892850` (`gap=6.12e-7`, `scaled_gap=2.55e-10`, `min_dual_eig=+3.37e-14`, `eq_p=2.40e-9`, `eq_d_scaled=4.02e-8`, `3.30655156/dim`).
     - `r2_p3_w14` (`CLARABEL` `Solved`, 19 blks): primal `119.53670929`, dual `119.53670934` (`gap=4.49e-8`, `min_dual_eig=+6.30e-11`, `max_eq_residual=3.00e-12`, `stationarity_residual=6.42e-7`, `3.30655175/dim`).
     - `r2_p3_w10` (`CLARABEL` `optimal`, 19 blks): `119.536715` (`gap=7.68e-10`, `min_dual_eig=+3.37e-10`, `raw_eq=1.02e-6`, `rel_eq_div_384=2.66e-9`, `3.30655179/dim`).
     - `r2_p3_w19` (`CLARABEL` `AlmostSolved`, plain): `119.53809503` (`gap=2.61e-11`, `pres=2.32e-7`, `dres=4.58e-10`, `3.30656133/dim`).
     - `r2_p3_w11` (`SCS` `CPU_INDIRECT`, `inaccurate`): `119.939470` (plain), `119.643474` (`z>=0`).
   - All four high-precision IPM solves agree within `3.5e-5` (`~3e-7` relative). Driven by a 3-sector `k=0 + k=1 + k=2` synergy (`w10`: `k<=1` collapses to `121.152193`, `k<=2` hits `119.934257` = `75.39%` of drop, `k<=3` hits `119.560569` = `98.52%`). Still `+2.471673` above Bucket 27's floor $(1-(3/7)^4)\vartheta^4 = 117.06500968$ (deficit share `39.53%`), leaving Bucket 27's asymptotic fixed-level kill intact.

3. **All integer-$M$ 3-point/$S_3$-coupled Gibbs & entropy-defect duals fail Gate v8 (`w20`–`w27`):**
   - Repairing `p3_w23`'s irrational $|I|=\vartheta^d$ assumption (`w20`, `w22`, exact 100–140-digit interval arithmetic) certifies $M=\lceil\vartheta^d\rceil$ Lovász-infeasible and $M=\lfloor\vartheta^d\rfloor$ feasible with finite full-band KL.
   - **Null-separation failure:** raw/excess edge-shell KL stays strictly positive on tight $C_5@\sqrt{5}$ (`0.152622..0.033567` full band; `0.015421..0.005888` on $B_{\ge 1}$/Lovász-excess), failing Gate v8 `species1.c5_null_separation` (`w20`, `w21`, `w23`).
   - **Local-decay failure:** the only $C_5$-null-separated integer-$M$ increment ($\Delta_D$ from 1D non-edge Delsarte $r_I \ge 0$, `w23`, `w24`, `w27`) equals `(0.0, 0.0, 8.049543e-5, 1.802434e-4)` at $d=4..7$, far below $(3/7)^d = (0.033736, 0.014458, 0.006196, 0.002656)$ (and is `105.4x–412.0x` stronger on achievable perfect $C_6@3$).
   - **Exponential $S_3$ slack:** all tested 3-point/$S_3$ bispectrum/triangle envelopes (`w21`, `w23`, `w25`, `w27`) are slack on $q_2^*$ for $d \ge 3$ (e.g., `T_3` slack `7.56x–56.97x` on $C_7$, `w21` max ratio `0.1229 -> 0.0165` at $d=4..7$, `delta_3pt = 0.0`).
   - **Entropy-defect duals (`w26`):** all 5 integer-$M$ formulations (`A–E`) killed (below `(3/7)^d` or empty only via Galois rationality, which fails on irrational $p\in F_d$, fails $C_5$ at odd $d$, and decays to `3.0e-8` at $d=40$).

---

## 2. Independent Lead Re-Verification (`r2_p3_lead/audit_pod3.py`)

### A. Fresh Gate v8 Reruns (`2026-12-20-v8`, Python 3.15)
All 4 manifests rerun into `r2_p3_lead/gate_reruns/*_gate_result.json` match worker `gate_result.json` **4/4 identically**:

| Worker | Candidate ID | Checks Passed | `passed` | `failed_checks` | Solver Receipt Check | Match |
|---|---|---:|---|---|---|---:|
| `r2_p3_w19` | `R2-P3-W19-TERWILLIGER3-RLT2` | `25/28` | `False` | `species1.beats_local_decay.{d5,d6,d7}` | **PASS** (`CLARABEL`, `optimal`, `deig=+1.320e-12`, `eq=5.011e-9`, `gap=9.472e-12`) | Yes |
| `r2_p3_w20` | (exact DV repair, `is_candidate=false`) | `25/26` | `False` | `species1.c5_null_separation` | n/a (no `cvxpy`) | Yes |
| `r2_p3_w21` | `R2-P3-W21-S3-GIBBS-KL` | `25/26` | `False` | `species1.c5_null_separation` | n/a (no `cvxpy`) | Yes |
| `r2_p3_w27` | (null-sep $\Delta_D$ Delsarte+$S_3$) | `24/27` | `False` | `species1.beats_local_decay.{d5,d6,d7}` | n/a (cross-checks in `output.json`) | Yes |

### B. Full `CLARABEL` Dual-Eig Receipt Audit (`562` records across 15 workers)
Scanned every JSON (excluding `submission.json`, `manifest.json`, `gate_result.json`) against exact Gate v8 thresholds (`solver='CLARABEL'`, `status in {'optimal','solved'}`, finite `min_dual_eig >= -1e-9`, `0 <= max_eq_residual <= 1e-8`, `0 <= duality_gap <= 1e-7`):
- **Total `CLARABEL` receipt records:** `562`
- **Strict Gate-v8-threshold pass:** **`278`** (`w07`: `38/38`, `w15`: `2/2`, `w18`: `103/107`, `w14`: `60/84`, `w13`: `36/73`, `w05`: `15/25`, `w09`: `10/34`, `w11`: `6/15`, `w06`: `4/6`, `w08`: `4/5`)
- **Flagged records breakdown (categories overlap):**
  - `non_optimal` (`optimal_inaccurate` / `AlmostSolved` / `infeasible` / `numerical_error`): `118`
  - `min_dual_eig < -1e-9`: **`3`** — **all** in `r2_p3_w13` `AlmostSolved` `one_plus_theta_non0` entries (`-1.662e-9` in `d1234_theta_non_nbr0.json[2]` / `output.json` duplicate, `-1.717e-9` in `d123_exact_clarabel.json.one_plus_theta_non0[2]`)
  - `max_eq_residual > 1e-8`: `47` (includes unscaled raw stationarity vs `max_c_mult=384` in `w03`/`w08`/`w10` and `AlmostSolved` runs in `w05`/`w06`/`w13`/`w18`)
  - `duality_gap > 1e-7`: `73` (e.g., `w14` `d4_batch_{a,b}` `2.43e-7..8.51e-7`, `w18` `P4_3p30 max_Phi` `1.14e-7`, `w05`/`w09` `optimal_inaccurate` runs)
  - `missing/non-finite required fields`: `198` (includes `w16` custom-schema stress-test bank `150` entries, `w13`'s `17` pure-LP entries with `min_dual_eig: inf`, `w04`/`w11` LP baselines without PSD cones, `w27`'s `8` 1D convex cross-checks, `w19` offline `C7^4` summary).
- **Important solver-soundness finding (`r2_p3_w16`):** Confirmed `CLARABEL` falsely returns `Solved` on `8/16` (`eq=1`) and `11/16` (`eq=0`) strictly infeasible `d=2` and `4/6` `d=3` fixed-$c$ SDPs under `1e-3..1e-6` block scale disparity (`39` false-optimal counts across `d2_grid`).

### C. Independent Verification of `r2_p3_w12` Dual NPZ Certificates (`78/78` PSD Blocks PD)
Re-ran `r2_p3_w12/dual_verifier.py` (zero `cvxpy`/`clarabel`/`scs`/`scipy.optimize` imports) on the 4 full primal-dual bundles and checked raw Cholesky + `eigvalsh` on the dual-only `d=3` bundle:
- `c5_d4_fractional_phi4.npz` (`16` blks): **`verified=True`**, `gap=4.722e-9`, `min_eig=+7.724e-12`, `stat=2.052e-9`
- `c5_d4_vartheta3_size.npz` (`16` blks): **`verified=True`**, `gap=1.493e-9`, `min_eig=+2.379e-12`, `stat=4.245e-10`
- `c7_d2_theta3.npz` (`10` blks): **`verified=True`**, `gap=1.596e-11`, `min_eig=+1.577e-11`, `stat=1.876e-9`
- `c5_d4_boolean_phi4.npz` (`16` blks): `w12` internal `1e-8` gap flag (`verified=False`), **passes Gate v8 `<= 1e-7`** (`gap=5.072e-8`, `min_eig=+7.665e-11`, `stat=8.624e-9`)
- `c7_d3_theta3_duals.npz` (`20` blks, dual-only, no `F_i` stored): all `20/20` pass strict Cholesky, `min_eig=+8.803e-10`.

### D. Live Script Re-Execution
Re-executed fresh under Python 3.15 (`-B -W error`, `26s` total, exit 0):
- `r2_p3_w18/script.py` (default `C_5^1..2` + `C_7^1..3` direct `CLARABEL` + exact `d=1` polygons) — **exit 0**
- `r2_p3_w06/script.py` (all `C_5^4` `CLARABEL` calibrations + `PrimalInfeasible` control) — **exit 0**

---

## 3. Reconciliation of All `d=4` 3-Point Terwilliger Numbers

### A. Continuous Optimal Face $P_4(\vartheta)$ and $P_4(3.30)$

| Relaxation (strictly ordered weak → strong) | $\Phi_4(\vartheta)$ | $\min E_{\mathrm{edge}}(\vartheta)$ | $\Psi_4(\vartheta)$ | $\Phi_4(3.30)$ | Solver / Audit Tier |
|---|---:|---:|---:|---:|---|
| Bucket 25/26 deg-2 RLT-2+Shor+edge=0+subcube | `1.000000` | `0.000000` | `1.000000` | `1.000000` | Proved wall (`w04`, `w09`, `w19`) |
| `M0 + M1` / `cl=False` (`L(x_0), L(1-x_0)`) — `w18` | **`0.9896307535`** | **`0.0083390057`** | `0.9979988260`\* | — | **`CLARABEL` `optimal`** (`deig>=+9.02e-14`) |
| `M0 + M1` projected dual — `w07` | `<= 0.9902856173` | — | — | — | `SCS` + box penalty (brackets `w18`) |
| `M0 + M1 + MQ` / `cl=True` (`L(x_0), L(1-y_0)`) — `w18` | **`0.9418443019`** | **`0.0422701089`** | **`0.9848608633`** | **`0.9999999999`**† | **`CLARABEL` `optimal`** (`deig>=+1.80e-13`; `minE(3.30)=-2.05e-13` `optimal`) |
| `M0 + M1 + MQ` projected dual — `w07` | `<= 0.9432400860` | `>= 0.0416218523` | — | — | `SCS` + box penalty (brackets `w18`) |
| Full `T3` + `t>=0` (no `clq3`) — `w09` | `0.97089773` | — | — | `1.00002629` | `SCS 3.4.0` (numerical, non-certified) |
| Full `T3` + `t>=0` + `Ma` + active `clq3` — `w09` | **`0.90881023`** (`dobj=0.90857145`) | — | — | **`1.00000071`** (`dobj=1.00020036`) | `SCS 3.4.0` (`inaccurate` at $\vartheta$, `dres=8.9e-5..9.5e-5`, non-certified) |

*\*`Psi` at `max_Phi` for `cl=False`; †`P_4(3.30) cl=True max_Phi` returned `AlmostSolved` (`gap=1.14e-7`, `eq=1.43e-8`, `deig=+1.14e-10`), while `min_E_edge` returned `Solved`/`optimal` (`-2.046e-13`).*

### B. Exact `d=4` Boolean $\vartheta_3(C_7^{\boxtimes 4})$ (Bucket 27 Comparison)
- $\vartheta(C_7)^4 = 121.152193205292$; Bucket 27 floor $(1-(3/7)^4)\vartheta^4 = 117.065009677750$ (`+1 = 118.06500968`).
- Consensus across `w08` (`119.53667986`), `w17` (`119.53668231`), `w14` (`119.53670929`), `w10` (`119.536715`), `w19` (`119.53809503`): **$\vartheta_3(C_7^{\boxtimes 4}) \approx 119.5367$ (`0.986665..0.986666 × vartheta^4`, root `3.306552`, $\alpha(C_7^{\boxtimes 4}) \le 119$)**.

---

## 4. Complete 27-Worker Audit Table

| Worker | Subteam | Status | `cand` / `gate` | Key Verified Result |
|---|---|---|---|---|
| `r2_p3_w01` | `d4_terwilliger_symmetry` | exact arith | `F` / `F` | Exact $D_{14}^4\rtimes S_4$ / $B_4$ census: 35 vertex orbs, 18,543 ordered $\overline{N}(0)^2$, 3,634 $G_4$ triples, 3,161 $\vartheta_3$ vars, 19 blocks (max 58 on $\overline{N}(0)$). |
| `r2_p3_w02` | `terwilliger_schur_weyl_d4` | exact arith | `F` / `F` | Explicit $U\in O(2401)$, 19 irreps (max 60), orth err `4.22e-15`, gen leak `5.78e-16`, Terw leak `<=4.78e-14`. |
| `r2_p3_w03` | `d4_schur_weyl_decomposition` | exact arith | `F` / `F` | FS=`+1` exact tables for $C_7^4, C_5^4$; `C_5^4` `CLARABEL` `25.00000009` (`raw_eq=3.42e-8`). |
| `r2_p3_w04` | `d4_terwilliger_orbit_constraints` | exact arith | `F` / `F` | Exact $\mathbb{Q}(s)$ 35-orbit $P_4(\rho)$ encoding; dual HiGHS/CLARABEL LP confirms `z_0=1.0` wall (12 LP receipts, no PSD). |
| `r2_p3_w05` | `terwilliger_d3_benchmark` | numerical | `F` / `F` | `C_7^3` `theta_3=35.127321` (`optimal_inaccurate`); `P_3(vartheta)`: `0.878694`/`0.728919`; `P_3(3.30)`: `0.970100`/`0.880179` (`15/25` strict). |
| `r2_p3_w06` | `terwilliger_d4_calibration` | numerical | `F` / `F` | `C_5^4` `Phi_4=1.0`, `vartheta_3=25.0` (`4/6` strict; `PrimalInfeasible` + `M0bar` `AlmostSolved`), live re-verified. |
| `r2_p3_w07` | `terwilliger_d4_booleanity` | numerical | `F` / `F` | `38/38` strict `CLARABEL` (`d=1..3`, `C_5^{2..4}`); `d=4` `SCS` projected duals: `Phi_4<=0.990286` (`M0+M1`), `<=0.943240` (`+MQ`), `minE>=0.041622`. |
| `r2_p3_w08` | `terwilliger_sdp_d4` | numerical | `F` / `F` | NT-IPM-BLAS3 38-blk `theta_3(C_7^4)=119.536680` (UB `119.555736`); `Phi_4(3.30)` convex mix `=1.0`; `4/5` strict `CLARABEL`. |
| `r2_p3_w09` | `terwilliger_d4_phase_transition` | numerical | `F` / `F` | `d=1..3` `CLARABEL` (`10/34` strict); `d=4` `SCS` sweep `rho in [3.25884, vartheta]`: `3.30 -> 1.000001`, `3.31 -> 0.975274`, `vartheta -> 0.908810`. |
| `r2_p3_w10` | `terwilliger_block_ablation` | numerical | `F` / `F` | `C_7^4` `CLARABEL` ablation: `E^4/k<=1/k=0+k=j` stay `121.152193`; `k<=2=119.934257` (`75.4%`), `k<=3=119.560569` (`98.5%`), `FULL=119.536715` (`0.986666`). |
| `r2_p3_w11` | `d4_terwilliger_rlt2_combined_sdp` | numerical | `F` / `F` | `6/15` strict `CLARABEL` (`d=1..3`/2-pt); `d=4` `SCS`: `B1=119.939470`, `B2=119.643474`, `B5_feas_330=feasible` (`Phi_4(3.30)=1.0`). |
| `r2_p3_w12` | `d4_dual_certificate_verifier` | numerical | `F` / `F` | Zero-shared-solver dual verifier; `78/78` PSD blocks independently verified PD (`3/4` full pass `1e-8`, `boolean_phi4` passes `1e-7`, `20/20` `d=3` Chol OK). |
| `r2_p3_w13` | `d4_vs_d123_terwilliger_scaling` | numerical | `F` / `F` | `36/73` strict (`17` LP `min_dual_eig: inf`, `3` `AlmostSolved` `deig` `-1.66e-9/-1.72e-9`); `1+theta(N_non(0))=121.152205 > vartheta^4`. |
| `r2_p3_w14` | `terwilliger_bohr_bias` | numerical | `F` / `F` | `60/84` strict; `d=4` `CLARABEL` `base=119.536709` (`optimal`), axis Bohr drops to `91.3605` (`r=4,g=0.65`), `M108` modes only `119.4044` (`-0.11%`). |
| `r2_p3_w15` | `d4_terwilliger_moment_feasibility` | numerical | `F` / `F` | `2/2` strict `CLARABEL`; 10 real `d=4` codes: flat `M=95..103` interior (`rk=2320/2321`), `M108` `(0,0,0,3)=0` (`rk=2312/2321`). |
| `r2_p3_w16` | `d4_terwilliger_conditioning_audit` | numerical | `F` / `F` | Stress audit: `CLARABEL` false-`Solved` on `8/16` (`eq=1`), `11/16` (`eq=0`) `d=2` and `4/6` `d=3` infeasible SDPs (`39` false-optimal in `d2_grid`). |
| `r2_p3_w17` | `terwilliger_d4_primal_dual` | numerical | `F` / `F` | Independent `CLARABEL` `theta_3(C_7^4)=119.53668231` (UB `119.53892850`), all 18 lazy `M_0bar` blks `>=+9.14e-6`, `0.986665 × vartheta^4`. |
| `r2_p3_w18` | `optimal_face_terwilliger_d4` | numerical | `F` / `F` | `103/107` strict `CLARABEL`; **best certified `d=4` bounds:** `Phi_4(vartheta)<=0.9418443019`, `minE>=0.0422701089`, `Psi_4<=0.9848608633`; `P_4(3.30)` `minE=-2.05e-13`, `Phi_4=0.9999999999`; `d=1..3` live re-verified. |
| `r2_p3_w19` | `terwilliger_d4_gate_v8_packaging` | numerical | `T` / `F` | Gate v8 rerun `25/28` (**fails `beats_local_decay.{d5,d6,d7}`**); `solver_receipt` PASS; offline `C_7^4=119.53809503`. |
| `r2_p3_w20` | `integer_m_gibbs_kl_repair` | exact arith | `F` / `F` | 100-digit integer-$M$ DV repair; Gate v8 rerun `25/26` (**fails `c5_null_separation`**: `0.015421..0.005888`). |
| `r2_p3_w21` | `gibbs_kl_s3_bispectrum` | killed | `T` / `F` | Gate v8 rerun `25/26` (**fails `c5_null_separation`**); $S_3$ bispectrum slack at $d=4..7$ (`delta_3pt=0.0`). |
| `r2_p3_w22` | `decimal_interval_certifier` | exact arith | `F` / `F` | 140-digit directed-rounding certifier (width `<=7.26e-135`); eliminates `p3_w23` float64 gap; `C_5` still strictly positive. |
| `r2_p3_w23` | `gibbs_kl_null_subtraction` | refuted | `F` / `F` | Refutes deg-2/3 Gibbs KL `C_7-C_5` claim; `r_1D>=0` delta `<(3/7)^d` (`d=4..10`) & `105–412x` larger on $C_6@3$. |
| `r2_p3_w24` | `integer_m_gibbs_physical_x_nonneg` | numerical | `F` / `F` | Physical `a(v)>=0` delta `0, 0, 8.05e-5, 1.80e-4` (`d=4..7`, flips on $C_5$ at $d=15$); clique/subcube cuts slack. |
| `r2_p3_w25` | `integer_m_gibbs_residuals` | numerical | `F` / `F` | Real codes (`108,367,1109,1118,3670,3686`) beat 2-pt Gibbs KL `10.4x–75.4x` (`45.5x–217.4x` in $B_{\ge 1}$); $S_3$ slack `9.2x–919.4x`. |
| `r2_p3_w26` | `global_integer_m_entropy_defect_dual` | killed | `F` / `F` | All 5 integer-$M$ entropy-defect duals (`A–E`) killed; Galois LP empty for $M=\lceil\vartheta^d\rceil$ ($d=1..40$) but fails irrational/$C_5$/decay. |
| `r2_p3_w27` | `integer_m_gibbs_gate_v8` | killed | `T` / `F` | Gate v8 rerun `24/27` (`c5_null_separation=0.0` PASS, **fails `beats_local_decay.{d5,d6,d7}`**: `0, 0, 8.05e-5, 1.80e-4`). |

---

## 5. Honest Separation of Evidence & Open Gap
- **Exact/computer-assisted:** `B_4` orbit/Wedderburn identities (`w01`–`w04`), 100–140-digit integer-$M$ Donsker–Varadhan intervals (`w20`, `w22`), $M=\lceil\vartheta^d\rceil$ Lovász/Galois infeasibility (`w20`, `w21`, `w26`, `w27`).
- **Numerical (`CLARABEL`-audited):** `d=4` $P_4(\vartheta)$ strictly below 1 (`w18`), `P_4(3.30)` saturated at 1 (`w18`), $\vartheta_3(C_7^{\boxtimes 4})\approx 119.5367$ (`w10`, `w14`, `w17`, `w19`, plus `w08` NT-IPM), `78/78` `w12` dual blocks strictly PD.
- **Numerical (`SCS` non-certified):** `w09` active-`clq3` `Phi_4(vartheta)=0.908810` and `Phi_4(3.30)=1.000001`; `w11` `d=4` combined runs. (Exact `CLARABEL` verification of `w09`'s full `t>=0 + Ma + clq3` at `d=4` remains unrun.)
- **Killed/refuted:** Fixed-level $k=3$ Terwilliger remains asymptotically locked at $\vartheta(C_7)$ (Bucket 27); `P_4(3.30)` fails to break 1 at $k=3$; all integer-$M$ deg-2/3 Gibbs KL and entropy-defect formulations fail Gate v8.
- **No protected paths touched.** All audit outputs live in `r2_p3_lead/` plus this summary and `submission.json`.
