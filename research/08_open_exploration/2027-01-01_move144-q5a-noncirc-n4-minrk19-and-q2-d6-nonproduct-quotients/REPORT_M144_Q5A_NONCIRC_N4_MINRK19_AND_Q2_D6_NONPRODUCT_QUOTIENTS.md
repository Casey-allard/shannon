# Move 144 Report — Non-Circulant `Q5a` (`n = 4, r = 19` on $\overline{C_7}^{*4}$ & `196`-v Blow-Up $\overline{C_7}^{*2}[\overline{K_4}]$) · `Q2` (`d = 6` Non-Translation Point-Group Quotients & 1D/2D Abelian Beatty-MIS)

_Verified 2027-01-01 UTC. All checks ran single-threaded on local macOS under `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` with `0` warnings, `0` `__pycache__`, empty `scratch/`, and `0%` `wick` CPU (`r4` protected)._

- **Certified corridor (UNCHANGED):** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (Lean 4: `3.258840066218353`; `d = 700` `C23`: `3.2588407547461085`). Both `<` and `=` remain **open**.
- **Verification artifacts:**
  - Track 1 (`279.51s PASS`, `0` warnings): [`check_track1_q5a_noncirc_n4_minrk19.py`](checks/check_track1_q5a_noncirc_n4_minrk19.py) · [`track1_results.json`](data/track1_results.json)
  - Track 2 (`197.87s PASS`, `0` warnings, `0` pairwise conflicts across all witnesses): [`d6_beatty_and_orbit_search.c`](checks/d6_beatty_and_orbit_search.c) · [`check_track2_q2_d6_nonproduct_quotients.py`](checks/check_track2_q2_d6_nonproduct_quotients.py) · [`track2_results.json`](data/track2_results.json)

---

## 1. Track 1 — `Q5a`: Non-Circulant `n = 4, r = 19` Kill-Test on $\overline{C_7}^{*4}$ & $\overline{C_7}^{*2}[\overline{K_4}]$

### 1.1 Theorem 144.1 (Exact Blow-Up Hierarchy & All-Field Bounds — Verified `0` Mismatches)

Extending Move 143 `Thm 143.1`, every sub-cube $H_{n,m} := \{0,1\}^{n-m} \times \mathbb{Z}_p^m \subset \overline{C_p}^{*n}$ induces the exact **lexicographic blow-up** $\overline{C_p}^{*m}[\overline{K_{2^{n-m}}}]$. Pair-by-pair verification (`0` mismatches across all checked pairs) establishes:

| Embedded subgraph | Ambient graph | Vertices | Pairs checked | Mismatches | All-field `minrk_F` lower bound |
| :--- | :--- | ---: | ---: | ---: | :--- |
| $H_{4,2} = \overline{C_7}^{*2}[\overline{K_4}]$ | $\overline{C_7}^{*4}$ | `196` | `19,110` | `0` | **`>= 19`** (via embedded $H_{4,1} = \overline{C_7}[\overline{K_8}]$) |
| $H_{4,1} = \overline{C_7}[\overline{K_8}]$ | $\overline{C_7}^{*4}$ | `56` | `1,540` | `0` | **`>= 19`** ($\lceil 8 \cdot 7/3 \rceil = 19$) |
| $C_5[\overline{K_8}]$ | $C_5^{*4}$ | `40` | `780` | `0` | **`>= 20`** ($8 \cdot 5/2 = 20$; explains Step 12's `21` floor!) |

**Exact consequences proved over every field $\mathbb{F}$:**
1. **Necessary condition for `Crack 2A` at `n = 4, r = 19`:** $\mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*4}) \le 19 \implies \mathrm{minrk}_{\mathbb{F}}(\overline{C_7}^{*2}[\overline{K_4}]) = 19$.
2. **Fractional block-minrank closure at `n = 2`:** $\mathcal{H}_f^{\mathbb{F}}(\overline{C_7}^{*2}) \ge 2 \cdot (7/3) = \mathbf{14/3 = 4.666667 > 4.451747 = \bar{\vartheta}_7^2}$ (tight boundary bounds `b = 1..4`: `5, 10, 14, 19`).
3. **Exact `C_5^{*4}` vs. `Cbar_7^{*4}` separation:** $C_5^{*4}$ cannot achieve rank `19` over *any* field (`>= 20`), whereas `Cbar_7^{*4}` leaves `r = 19 < 19.81805 = \bar{\vartheta}_7^4` open.

### 1.2 Part 1A — Calibrated Ridge-Regularized & Hard-Capped Block ALS (`G_27`, `C_5^{*2}[\overline{K_4}]`, `Cbar_7^{*2}[\overline{K_{3,4}}]`)

Starting the ridge schedule at `reg = 1e-1` (`(1e-1, 1e-2, 1e-4, 1e-7, 1e-10)`) cured the `max|M| = 50..99` cold-start border-rank valley on $\overline{C_7}^{*2}$ `r = 5`, sharply separating affine exact solutions (`max|M| = 1.00`) from `Thm A2` border-rank divergence:

| Graph (`N*b`v) | `r` | Field | Free best `max_err` | `||U||_F` | `max|M|` | Capped best `max_err` (`cap`, `max|M|`) | Role |
| :--- | ---: | :---: | ---: | ---: | ---: | :--- | :--- |
| `G_27` (`27`) | `7` | `R` | `0.0e+00` (`M=I-A`) | — | — | cold ALS: `1.000` (saddle) | Exact calib |
| `G_27` (`27`) | `6` | `R` | `1.000e+00` | — | `1.00` | — | Impossible calib |
| `Cbar_7^{*2}` (`49`) | `5` | `R` | **`2.704e-07`** | — | **`1.00`** | — | Feasible calib |
| `Cbar_7^{*2}` (`49`) | `4` | `R` | `4.765e-01` | — | **`374.05`** | `1.000e+00` (`cap`, `3.90`) | Border-rank trap |
| `C_5^{*2}[K_4]` (`100`) | `20` | `R` | **`9.921e-11`** | `10.04` | **`1.00`** | — | Exact calib |
| `C_5^{*2}[K_4]` (`100`) | `19` | `R` / `C` | `7.288e-01` / `7.691e-01` | `30.39` / `31.09` | **`197.32` / `129.25`** | `8.390e-01` (`1.00`) | Impossible trap |
| `Cbar_7^{*2}[K_3]` (`147`) | `13` | `R` / `C` | `6.614e-01` / `2.943e-02` | `41.65` / `63.04` | `129.27` / `99.62` | `4.257e-02` / `4.602e-01` (`16.0`) | Impossible ctrl |
| `Cbar_7^{*2}[K_3]` (`147`) | **`14`** | `R` / `C` | **`2.691e-02` / `3.387e-02`** | `49.84` / `39.83` | **`155.97` / `138.26`** | `4.792e-02` / `3.795e-02` (`16.0`, `110.6` / `73.4`) | **Live test** |
| `Cbar_7^{*2}[K_3]` (`147`) | `15` | `R` / `C` | **`1.996e-03` / `3.477e-03`** | `12.21` / `12.21` | **`1.00` / `1.00`** | `2.195e-03` / `2.250e-03` (`1.00`) | Feasible ctrl |
| `Cbar_7^{*2}[K_4]` (`196`) | `18` | `R` / `C` | `2.723e-02` / `1.952e-02` | `69.71` / `69.79` | `270.72` / `127.12` | `9.348e-01` / `7.328e-01` (`8.0`/`16.0`) | Impossible ctrl |
| `Cbar_7^{*2}[K_4]` (`196`) | **`19`** | `R` / `C` | **`3.174e-02` / `3.535e-02`** | `32.48` / `37.75` | **`50.05` / `156.54`** | `6.624e-02` / `3.728e-02` (`16.0`, `100.6` / `27.0`) | **Live `Crack 2A` test** |
| `Cbar_7^{*2}[K_4]` (`196`) | `20` | `R` / `C` | **`3.008e-03` / `2.015e-03`** | `14.09` / `14.09` | **`1.00` / `1.00`** | `3.202e-03` / `2.623e-03` (`1.00`) | Feasible ctrl |

*Honest scope:* Every live sub-`5b` run (`b=3, r=14` and `b=4, r=19`) behaves identically to its proved-impossible control (`r=13`, `r=18`) — diverging into border-rank (`max|M| = 27–157`, `err >= 2.69e-2`) — whereas `r = 5b` stays rigidly bounded (`max|M| = 1.00`, `err <= 3.5e-3`). This is strong negative evidence, **not** a proof of non-existence.

### 1.3 Parts 1B & 1C — Full `2,401`-v ALS, Block-Circulant $\mathbb{F}_{29}/\mathbb{F}_2$, & Small Quotients

- **Part 1B (Full `2,401`-v $\overline{C_7}^{*4}$, BLAS-batched `w_diag = 4.0`):** `r = 25` pullback verified exact (`2.500e-10`, `max|M| = 1.00`). Cold/warm ALS at `r = 18..21` (and cold capped `r = 25`) stalled at `0.166–0.551` (`max|M| = 0.93–0.98`; honest note: cold-start ALS on `2,401`v hits local minima even at feasible `r = 25`, so Part 1B cannot by itself exclude isolated `r = 19..24` witnesses).
- **Part 1C-1 (Block-circulant $\overline{C_7}^{*2}[\overline{K_4}]$):**
  - Over $\mathbb{F}_{29}$ ($\omega = 7$): `scalar m=19: 500/500` (uncoupled diagonal only), `scalar m=4: 0/100`, **`rank-1 x 19: 0/500`**, **`rank-(6x3 + 1x1): 0/200`**.
  - Over $\mathbb{F}_2$ (`1 + 16 F_8` channels): `e0`-feasible 6-channel scalar masks `8,004/8,008`, **`rank-1 (1 + 6x3 = 19): 0/500`**, **`pure-F8 rank-1 (6x3 = 18): 0/250`**.
- **Part 1C-2 (`242` valid small quotients $C_7^{\boxtimes 2} \to H_2$, `k = 6..14`, `CLARABEL` calibrated `theta(C_5) = sqrt(5)`):** Minimum **`theta(H_bar) == 5.00000`** (`k = 6..10` via `C_5` pullback splits; `k = 11..14`: `9.0, 10.0, 7.0, 7.0`). **`0` quotients beat `5.0`** (`0` hits `< 4.7`).

---

## 2. Track 2 — `Q2`: `d = 6` Non-Translation Point-Group Quotients & 1D/2D Abelian Beatty-MIS

### 2.1 Part 2A — Point-Group Calibration (`d = 4`) & Non-Translation `d = 6` Quotients (`117,649`v)

| `d` | Subgroup $G \le B_d$ | $|G|$ | Active orbits | `bls` / `milp` | `refilled` | Notes |
| :---: | :--- | ---: | ---: | :---: | ---: | :--- |
| `4` | `Z2_neg` | `2` | `1,161` | `96` (`kTimeLimit`) | `96` | `0.889 x 108` |
| `4` | `C4_rot` / `C8_negacyc` / `C4_x_neg` | `4, 8, 8` | `504, 273, 206` | `97` (`kTimeLimit`) | `97` | `0.898 x 108` |
| `4` | `D4_rot_rev` | `8` | `175` | **`93` (`kOptimal`)** | `93` | `0.861 x 108` |
| `4` | `D4_x_neg` / `Negacyc_rev` | `16` | `58, 72` | **`81` (`kOptimal`)** | `81` | `0.750 x 108` |
| `6` | **`C12_negacyc_aff`** | `12` | `9,401` | **`1,053`** / skipped | **`1,053`** | `0` trans periods; beats `C_7^6/H_7 = 1,050` (`M138`) |
| `6` | `C12_negacyc` | `12` | `9,401` | `1,052` / skipped | `1,052` | `0` trans periods |
| `6` | `B3_pair_twist` | `12` | `9,401` | `1,029` / skipped | `1,029` | pair rotation + swap + `-I` |
| `6` | `C6_x_neg` | `12` | `8,199` | `1,004` / skipped | `1,005` | |
| `6` | `D6_x_neg` | `24` | `1,658` | `910` / `849` (`TL`) | `923` | |
| `6` | `C12_negacyc_rev` | `24` | `1,796` | `897` / `861` (`TL`) | `897` | |
| `6` | `D6_alt_flip` | `48` | `495` | `837` / `789` (`TL`) | `837` | |

### 2.2 Part 2B — Calibrated 1D & 2D Non-Cyclic Abelian Beatty-MIS (`HiGHS` `threads=1`)

- **Calibrations (`0` conflicts):**
  - `d = 3`: geom `N = 39, q = 11` $\to$ `MIS = 30` (`kOptimal`).
  - `d = 4`: `(108, [1,3,10,30])` has `108` unique, `6` conflict edges $\to$ `MIS = 102` (`kOptimal`); geom `N = 124` (`31` edges).
  - `d = 5`: Polak–Schrijver `N = 382, [1,7,49,343,109]` zero-shift hits exact Move 131 baseline **`355`** (`refill = 357`, `kOptimal`).
- **Live `d = 6` sweep:**
  - **Exhaustive 1D geometric scan (`N ∈ [1150, 1550]`, `55.20s`):** `538,318` `(N, q)` screened, `304,466` exact-checked. Best deduplicated `HiGHS` MIS results: **`N = 1328`** (`481` edges $\to$ **`1,003`**, `kOptimal`), `N = 1334` (`493`/`498` edges $\to$ `997`, `kOptimal`), `N = 1268` (`317` edges $\to$ `951`, `kOptimal`), `N = 1212` (`909`), `N = 1204` (`903`).
  - **1D non-geometric SA (`10` moduli `1220..1520`):** `1,285–1,375` edges $\to$ `MIS = 708–764` (`refill = 810–837`).
  - **2D non-cyclic Abelian Beatty SA (`12` composite pairs `N_1 N_2 ∈ [1280, 1363]`):** `1,548–2,713` edges $\to$ `MIS = 630–722` (`refill = 760–845`; best **`13 × 103`**: `MIS = 722`, `refill = 845`).

### 2.3 Part 2C — Collective Unfrozen C99 BLS + `25` Targeted Cavity-MILPs & Move 142 Gap Anatomy

| Seed | `init_M` | C99 BLS (`steps`) | `CavMILP` (`25` calls) | `final_M` | Rate | `V_6` | `R2_mult_Ic` | `E_I` | `wt/d` | `ax_spans` (`max`) |
| :--- | ---: | :---: | :---: | ---: | :---: | :---: | :---: | :---: | :---: | :--- |
| `C12_negacyc_aff` | **`1,053`** | `1,056` (`8.12M`) | `+0` | `1,056` | `3.1911` | `0.26280` | `0.06610` | `1.941` | `0.7227` | `[34,26,26,23,36,22]` (`36`) |
| `1D_geom_N1328` | `1,003` | `1,037` (`4.73M`) | `+0` | `1,037` | `3.1815` | `0.28593` | `0.06724` | `2.040` | `0.7285` | `[35,32,10,46,31,10]` (`46`) |
| **`2D_13x103`** | `845` | **`1,076`** (`4.41M`) | `+0` | **`1,076`** | **`3.2011`** | **`0.23932`** | **`0.05774`** | **`1.907`** | **`0.7368`** | `[21,10,12,20,4,7]` (**`21`**) |

*(Baseline comparison: `d6_M1120` has `M = 1,120`, `V_6 = 0.191`, `wt/d = 0.740`, `ax0_span = 129`; `Ocean^6 = 1,196.46`, integer threshold `1,198`.)*

---

## 3. What Changes Next

- **Corridor unchanged:** `3.258858884021 < Theta(C_7) <= 3.3176672073940954` (no witness `> 1,120` saved).
- **On `Q5a` (`Crack 2A`):** `Thm 144.1` unconditionally closes fractional block-minrank of $\overline{C_7}^{*2}$ (`>= 14/3 > 4.4517`) and explains Step 12's `C_5^{*4}` floor (`>= 20`), while every non-circulant ALS, block-circulant $\mathbb{F}_{29}/\mathbb{F}_2$, and small-quotient probe at the necessary `196`-v subgraph $\overline{C_7}^{*2}[\overline{K_4}]$ failed to find `r = 19` (diverging into border-rank just like proved-impossible `r = 18`). **Still open (proof-level):** certifying `minrk_C(Cbar_7^{*2}[K_4]) >= 20` algebraically (affine/pole-excluding Nullstellensatz or exact char-2 vs. char-0 parity test `2 in I` on `196`v) would kill `r = 19` on $\overline{C_7}^{*4}$ without touching `2,401`v!
- **On `Q2` (`d = 6` beyond `1,120`):** Both non-translation negacyclic quotients (`C12_negacyc_aff = 1,053 -> 1,056`) and 1D geometric Beatty (`N = 1,328 -> 1,003 -> 1,037`) behave as rigid traps, whereas the **unpolarized 2D non-cyclic seed (`2D_13x103`, `max_span = 21`) jumped `+231` (`845 -> 1,076`)** in `12s` of neutral C99 BLS (`4.41M` steps), overtaking both rigid families with lower `V_6` (`0.239`), lower `R2_mult_Ic` (`0.058`), and higher `wt/d` (`0.737`). Longer multi-restart unpolarized 6D BLS + `2^6`-clique cavity-MILP trajectories (once `wick` releases CPU from `r4`) are now the clearest lower-bound test of whether an unpolarized basin overtakes `1,120` toward `1,198`.
