# Move 10 (`T2-C4-2`, Seam `S1`) — Global Multi-Seed `L_n*(s)` Crossing & `u_1+` Slope/Curvature Envelope (`d = 2..6`)

**Date:** 2026-12-23 · **Status:** closed (`PASS 82/82`, zero shared code)  
**Seam:** `S1` (upper `<`, zero-loss free-energy envelope)  
**Ground-truth corridor (unchanged):** `3.2588407547461085 <= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (Lean LB `3.258840066218353`; **both branches open**)

## 1. Question & Closed Assumption Broken
Fixes local-basin trapping uncovered by Convocation 4 in **both** Move 8a (`I_n`-only seeding missed `p_2^k` at `r = 1.04, 1.0812`) and Chair A1's quick `d=2` FW (`L_2(1.12) = 0.01804` vs Move 8a's `0.02256`; here **`0.0180101`**), by solving the **global multi-seed free-energy envelope**
$$L_n^*(r) := \frac{1}{n}\ln\!\big(\vartheta(C_7)^n\, m_n^*(u_1 r)\big), \qquad \Lambda_n^*(r) := \frac{s}{n\,m_n^*}\, p^T \frac{d W_s^{\otimes n}}{ds} p$$
with 100% pure-Kronecker matvecs (`d >= 4`, zero dense matrices `> 343 × 343`, `< 40 MB` RAM), MWU warmup, pairwise Frank-Wolfe, forward/backward `r`-continuation, exact Fekete tensor baselines, and active-set Barzilai-Borwein simplex polishing ([`polish_move10.py`](polish_move10.py)).

## 2. Exact `C_5` Calibration (`d = 2, 4`, incl. Nonlinear Keyed-Flat `I_25`)
Across all 7 matched ratios `r in {1.005, 1.01, 1.02, 1.04, 1.06, 1.081163, 1.12}` (`s_5 = u_1(C_5)*r`):
- **`C_5^2`:** worst `|L_2*| = 2.22e-16`, `|Lam_2*| = 0.00e+00`, `kkt = 0.00e+00` (`I5_pure`).
- **`C_5^4`:** worst `|L_4*| = 5.55e-17`, `|Lam_4*| = 0.00e+00`, `kkt = 0.00e+00` (`I25_kf_pure`).

## 3. Verified Global `L_n*(r)` & `Lam_n*(r)` Table (`C_7`, `d = 2..6`)

*(Independent zero-shared-code verifier [`checks/verify_move10.py`](checks/verify_move10.py): **`OVERALL: PASS | 82/82`**, `worst dm = 5.20e-18`, `dL = 1.58e-16`, `dlam = 1.94e-16`, `dkkt = 3.47e-18`, `d6_fd_err = 8.93e-11`, `Fekete worst slack = 1.887e-16`.)*

| `d` | `r` | `s` | `L_n*(r)` | `Lam_n*(r)` | `L_gas - L_ng` | `fek_slack` | `supp` | `kkt_full` | Winning Family |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `2` | `1.005` | `0.55773` | `0.0009543` | `0.18850` | `+0.000000` | n/a | `21` | `8.55e-12` | `bulk_rand` |
| `2` | `1.010` | `0.56051` | `0.0018744` | `0.18216` | `-0.000000` | n/a | `21` | `7.76e-12` | `bulk_rand` |
| `2` | `1.020` | `0.56606` | `0.0036091` | `0.17279` | `+0.000000` | n/a | `20` | `8.55e-12` | `bulk_rand` |
| `2` | `1.040` | `0.57716` | `0.0069050` | `0.16647` | `+0.000000` | n/a | `20` | `8.91e-12` | `I_n_gas` (same basin) |
| `2` | `1.060` | `0.58826` | `0.0100076` | `0.15907` | `-0.000000` | n/a | `20` | `8.70e-12` | `I_n_gas` (same basin) |
| `2` | `1.081163` | `0.60000` | `0.0130642` | `0.14990` | `+0.000000` | n/a | `20` | `8.94e-12` | `bulk_rand` (same basin) |
| `2` | `1.120` | `0.62155` | `0.0180101` | `0.13142` | `+0.000000` | n/a | `16` | `7.90e-12` | `bulk_rand` |
| `3` | `1.005` | `0.55773` | `0.0011385` | `0.22399` | `-0.000006` | n/a | `110` | `3.83e-09` | `I_n_gas` (`I33_o467`) |
| `3` | `1.010` | `0.56051` | `0.0022262` | `0.21497` | `-0.000017` | n/a | `103` | `2.64e-09` | `I_n_gas` (`I33_o467`) |
| `3` | `1.020` | `0.56606` | `0.0042798` | `0.20332` | `-0.000073` | n/a | `90` | `8.92e-10` | `I_n_gas` (`I33_o467`) |
| `3` | `1.040` | `0.57716` | `0.0080536` | `0.18513` | `-0.000233` | n/a | `84` | `1.21e-09` | `I_n_gas` (`I33_o467`) |
| `3` | `1.060` | `0.58826` | `0.0114175` | `0.16735` | `-0.000496` | n/a | `76` | `1.75e-09` | `I_n_gas` (`I33_o467`) |
| `3` | `1.081163` | `0.60000` | `0.0145076` | `0.14767` | `-0.000962` | n/a | `68` | `2.49e-09` | `I_n_gas` (`I33_o467`) |
| `3` | `1.120` | `0.62155` | `0.0193171` | `0.12260` | `-0.002047` | n/a | `59` | `9.86e-11` | `I_n_gas` (`I33_o467`) |
| `4` | `1.005..1.120` | all 7 | `= L_2*(r)` | `= Lam_2*(r)` | `+0.000370..+0.001565` | `<= 1.8e-16` | `256..441` | `<= 1.67e-12` | **`tensor` (`p2xp2_exact`)** |
| `5` | `1.005` | `0.55773` | `0.0010648` | `0.20979` | `+0.000674` | `9.3e-17` | `2310` | `3.49e-10` | **`tensor` (`p2xp3_exact`)** |
| `5` | `1.010` | `0.56051` | `0.0020855` | `0.20185` | `+0.001088` | `-3.8e-17` | `2163` | `2.41e-10` | **`tensor` (`p2xp3_exact`)** |
| `5` | `1.020` | `0.56606` | `0.0040115` | `0.19111` | `+0.001565` | `1.3e-16` | `1796` | `8.18e-11` | **`tensor` (`p2xp3_exact`)** |
| `5` | `1.040` | `0.57716` | `0.0075942` | `0.17767` | `+0.001331` | `-6.9e-17` | `1680` | `1.12e-10` | **`tensor` (`p2xp3_exact`)** |
| `5` | `1.060` | `0.58826` | `0.0108535` | `0.16404` | `+0.000136` | `1.5e-16` | `1520` | `1.62e-10` | **`tensor` (`p2xp3_exact`)** |
| **`5`** | **`1.081163`** | **`0.60000`** | **`0.0123663`** | **`0.05506`** | **`-0.001564`** | **`-1.6e-03`** | **`641`** | **`4.94e-08`** | **`I_n_gas` (`I367s_pure`)** |
| **`5`** | **`1.120`** | **`0.62155`** | **`0.0137893`** | **`0.02957`** | **`-0.005005`** | **`-5.0e-03`** | **`475`** | **`4.96e-08`** | **`I_n_gas` (`I367s_pure`)** |
| `6` | `1.005..1.081163` | first 6 | `= L_2*(r)` | `= Lam_2*(r)` | `+0.001307..+0.003052` | `<= 1.9e-16` | `8000..9261` | `<= 2.33e-13` | **`tensor` (`p2x3_exact`)** |
| **`6`** | **`1.120`** | **`0.62155`** | **`0.0159572`** | **`0.05156`** | **`-0.002053`** | **`-2.1e-03`** | **`1915`** | **`4.71e-07`** | **`I_n_gas` (`I1120_pure`)** |

## 4. Boundary-Gas Tightness Cross-Check (`I_367`, `I_1120`)
Independent `polish_kron_bb` runs on the pure `I_367` and `I_1120` gas branches confirmed both crossing brackets are sharp and unshifted:
- `d=5` (`I_367`): `r=1.04`: `L_gas=0.0088676` (`+0.0012734`), `r=1.06`: `0.0109642` (`+0.0001107`, `kkt=1.17e-7`), `r=1.081163`: `0.0123663` (`-0.0015640`, `kkt=9.86e-8`). Crossing: **`s_cross(5) in (0.58826, 0.60000)`** (`r in (1.06, 1.081163)`), `Lam` plunges `3.0×` (`0.16404 -> 0.05506`).
- `d=6` (`I_1120`): `r=1.04`: `0.0093348` (`+0.0024299`), `r=1.06`: `0.0114297` (`+0.0014221`), `r=1.081163`: `0.0133947` (`+0.0003305`, `kkt=1.31e-6`), `r=1.12`: `0.0159556` (`-0.0020545`, `kkt=7.86e-8`). Crossing: **`s_cross(6) in (0.60000, 0.62155)`** (`r in (1.081163, 1.12)`), `Lam` plunges `2.9×` (`0.14990 -> 0.05161`).

## 5. Honest Verdict & Next Steps
- **Automated decision:** **`INTERMEDIATE`** (`d456_nongas_wins_r_le_104 = True`, `d56_gas_wins_r_le_102 = False`, `d456_lam_ge_020_r_le_102 = False`).
- **Why `Lam >= 0.20` barely missed:** `Lam_2*(1.005..1.02) = 0.18850, 0.18216, 0.17279` (right below the `0.20` threshold, **not** decaying to `0`!), while `d=4` (`p_2^{*⊗2}`), `d=5` (`r <= 1.06`), and `d=6` (`r <= 1.081`) are **all** cleanly protected by the `p_2^*` bulk phase!
- **Physical picture (`numerical`, finite `d <= 6` — NOT an all-`n` proof of $\Theta(C_7) < \vartheta(C_7)$):** `I_367` crosses earlier than `I_1120` because `367^{1/5} = 3.25840` is much closer to $\vartheta$ than `1120^{1/6} = 3.22293`. The open asymptotic question is whether higher-rate codes (`C23 d=700`, `delta_tot = 0.01789`, right near `I_367`'s `0.01804`) push `s_cross(d)` down toward `u_1+` or stay bounded strictly above `u_1`.
- **Reproduce:**
  - `move10_multiseed_ln.py` (`90.02 s`, `0.26 MB` JSON) -> `polish_move10.py` (`3.94 s`) -> `checks/verify_move10.py` (`82/82 PASS`).
- **Next:** Move 11a (non-linear `minrk(Q_H)` over `F_2, F_3, F_7`, `< 45 s` local) and/or Move 11b (exact `S_n`-symmetrized `C_5[q]` fixed-type gap at `p*_Lov`). *(Optional `wick` follow-up: `d=7` `I_{3686}` crossing vs `p_2^2 ⊗ p_3`.)*
