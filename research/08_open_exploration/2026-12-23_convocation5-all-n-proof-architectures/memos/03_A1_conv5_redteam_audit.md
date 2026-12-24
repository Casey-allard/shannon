# Chair A1 — Adversarial Red-Team Audit (Convocation 5)

**Campaign:** `research/08_open_exploration/2026-12-23_convocation5-all-n-proof-architectures/`  
**Chair:** 3 of 4 (Adversarial Mathematician — Red-Team Auditor)  
**Inputs audited:** `memos/01_T1_conv5_algebraic_proof_arch.md`, `memos/02_T2_conv5_analytic_proof_arch.md`, `Stage 41 M4_DENSEV_FMAX6_AND_U_DUAL.md`, `move10-s1-multiseed-ln-envelope/README.md`  
**Probe receipts:** `checks/a1_conv5_probes.py` (`0.186 s`, exit `0`, `-B -W error`, single-threaded, `N <= 343`) → `checks/a1_conv5_probes.json`, plus inline follow-up verification in T1's exact `Q_H` basis and normalized `gamma_k / (1 + B0_def)`.  
**Corridor (unchanged):** `3.258840066218353` [`proved (Lean)`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (log-gap `0.0178903522`).

---

## 1. Executive Verdict Table

| Item | Verdict | Primary Receipt / Reason |
|---|---|---|
| **T1 `rho*` erratum** (`0.606193906098`) | **`SURVIVES`** (`computer-assisted (exact)`) | Verified directly from `VBAR`, `F0`: corrects Stage 39's `0.6063103647`; `eta_max = 0.08285286280038359`. |
| **T2 Stage 41 Move 4 citation** (`M4_DENSEV_FMAX6_AND_U_DUAL.md`) | **`VERIFIED`** | `th_219` already pushed 2-block `vartheta` to `0.997838^6`, `vartheta'` to `0.978739^6`; `Thm M4-3` collapsed it at 3-block `[I_r \| M \| B_3]` to `0.6214 F_0^6` (`0.9238^6`). |
| **T2 Move 10 crossing bound** (`ln(s_cross/u_1) <= eps_n / lambda_0`) | **`VERIFIED`** | Matches `I_367` (`r <= 1.101..1.111`, obs. `(1.06, 1.0812)`) and `I_1120` (`r <= 1.167..1.183`, obs. `(1.0812, 1.12)`); fixed-`d=2` `p_2*` cannot defend a fixed `[s_1, s_2]` against `eps_n -> 0^+`. |
| **`T1 Arch 1` (`Open Lemma T4-DenseV`, 2-block `lam`-shift dual)** | **`WOUNDED`** | Arithmetic exact, but misses Stage 41 `th_219` + `Thm M4-3`. 2-block explosion is a bad-cut basis artifact; must re-aim to 3-block `[I_r \| M \| B_3]` / Edmonds re-pairing. Even if closed, bounds only `Theta_lin(C_7) < vartheta(C_7)` and `NL-1` (`eta < 0.082853`), not unrestricted `Theta(C_7)`. |
| **`T1 Arch 2` (`Q_H` `d=1` Schur core `W_41` bicliques)** | **`KILLED`** | Exact maximal compatible bicliques in T1's own basis `(d0+2d2, d1+4d2) mod 7`: **`25,723`** (`capped=False`) — **612×** Cycle 8's `42` and **51×** T1's own promote bar (`<= 500`). (`move9` basis gives `26,878`.) Also `Q_H`-only: 1-copy `minrk_F(Q_H) >= 6` leaves both `H_f^F(Q_H) in [4.5826, 6.125]` and `Theta(C_7)` untouched. |
| **`T2-C5-1` (`Lemma A33-1`, twisted-section `gamma_k` cap)** | **`KILLED`** | Literal `mean_gamma <= u_1 - c + O(eps)` is **refuted** on all 6 real codes `I_10..I_367` (`mean_gamma = 0.5648..0.5727 > u_1 = 0.554958`), `coh >= u_1`, and `\|y_k - x_{-k}\|` drops to `0.00378` on `I_367`. Normalized deficit `u_1 - mean_gamma/(1+B0_def)` tracks `0.40..0.45 × (1 - \|I_n\|/vartheta^n)` with zero independent decoherence gap. |
| **`T2-C5-2` (Zero-loss `q_stay` / isolated-core `C_n(s_0; tau)`)** | **`KILLED`** | Markov Lemma 2 `1 - (1 - e^{-eps*n})/(1 - tau) <= 0` is **mathematically vacuous** whenever `n*eps >= ln(1/tau)`: fails even at `I_367` (`n=5, tau=0.9`, **`-0.31945`**), `eps=0.01789` (`n=100, tau=0.5`, **`-0.66575`**), and `eps=1/sqrt(n)` (`n=25`, **`-0.98652`**). Requires `eps_n = O(1/n)`, not `o(1)`. |

**Score:** `0` clean `SURVIVES`, `1` `WOUNDED`, `3` `KILLED`.

---

## 2. Dual Prior-Art Lookups (`atlas_query.py` + `archive_search.py`)

| Target | `atlas_query.py --search` | `archive_search.py --all` | Broken Assumption / Collision |
|---|---|---|---|
| `T1 Arch 1` (`T4-DenseV`) | `"linear"` → Buckets **20, 26, 36, 39, 45, 47** (`0` seams) | `"T4-DenseV OR th_219 OR M4_DENSEV OR 0.606193"` → hits `STAGE41_REPORT.md`, `LEAD_READ_NOTES.md`, `r6_high_r2_primal_scout.py`, `00_ADVERSARIAL_DIRECTION_AUDIT_S40.md`, `00_HISTORY_CHECK_STAGE41.md` | **Direct collision:** Stage 41 Move 4 (`M4_DENSEV_FMAX6_AND_U_DUAL.md`) already constructed dense rank-1 shear `th_219` and proved the 2-block-vs-3-block cut collapse (`Thm M4-3`). |
| `T1 Arch 2` (`W_41` bicliques) | `"groebner"` → `0` buckets, `0` seams | `"W_41 OR Q_H biclique OR 216 zero"` → hits `01_T1`, `02_T2`, `BREAKTHROUGHS.md` (`p7_multilinear_biclique_separation`), `wc_c2_p7_seal_verify.py`, `p4_w3_phaseB_slack_spinor_h2.py` | No prior `Q_H` `d=1` Schur-biclique proof; killed independently by exact biclique count (`25,723`) and `Q_H`-only scope. |
| `T2-C5-1` (`Lemma A33-1`) | `"stability"` → `0` buckets, Seam **`S1`** | `"A33-1 OR twisted section OR gamma_k"` → hits `02_T2` + Stage 33 notes | Builds on Stage 33 twisted-section identity; fails as a uniform `u_1 - c` cap on real codes `I_10..I_367`. |
| `T2-C5-2` (`q_stay` core) | `"Markov"` → `0` buckets, `0` seams | `"q_stay OR isolated core OR Renyi2_D"` → no prior `q_stay` / isolated-core hits | Novel phrasing, killed immediately by the `n * eps_n` exponent in Markov's inequality. |

---

## 3. Exact Quantitative Receipts

### 3.1 Probe 1 — Constants & T1 `rho*` Erratum (`checks/a1_conv5_probes.json`)
- `VBAR = 2.1099162641747427`
- `F0 = 1.5724165284311618`
- `rho* = 0.6061939060977815` (confirms T1's fix over Stage 39's `0.6063103647`)
- `c_vt = 2.6061939060977815`, `c_C23 = 2.545208462188788`
- `eta_max = 0.08285286280038359`

**Why `T1 Arch 1` is `WOUNDED`, not `SURVIVES`:**  
Stage 41 Move 4 (`M4_DENSEV_FMAX6_AND_U_DUAL.md`) already built dense rank-1 shear `th_219` (`r=6`, `t_0=0`, `BUT=0` in all 4 views, `|Z|=12,950`, `3x[1,1,2]` weight-3 orbits), lifting the 2-block floor to:
- `vartheta' >= [13.286402, 13.324720] = [0.879026, 0.881561] F_0^6` (`0.978739^6`)
- `vartheta >= 14.919876 = 0.987097 F_0^6` (`0.997838^6`)

`Thm M4-3` then demonstrated that this 2-block explosion is a cut-choice artifact: on the 3-block `[I_r | M | B_3]` cut it collapses to `0.6214 F_0^6` (`0.9238^6`), and Edmonds re-pairing recovers `0.72823 F_0^6`. Attempting `Open Lemma T4-DenseV` on the 2-block cut attacks the wrong object.

### 3.2 Probe 2 — `T1 Arch 2`: `Q_H` `d=1` Schur Core `W_41` Bicliques (Both Bases)

| Coordinate Basis | `I_4` | `na_hist` | `|W|` | `zp` | `zp_na3` | `one_term` | Exact Max Compatible Bicliques | `capped` |
|---|---|---|---|---|---|---|---|---|
| **T1 basis** `(d0+2d2, d1+4d2) mod 7` (inline verify) | `[0, 2, 15, 28]` | `{0:4, 1:15, 2:17, 3:9, 4:0}` | `41` | `216` | `18` | `331` *(T1 wrote `322`)* | **`25,723`** | `False` |
| **`move9` basis** `(d1-2d0, d2-3d0) mod 7` (`a1_conv5_probes.json`) | `[0, 2, 14, 29]` | `{0:5, 1:12, 2:20, 3:8, 4:0}` | `40` | `236` | `26` | `332` | **`26,878`** | `False` |

- In T1's exact basis, `(1,6)` has all `6/6` nonzero multiples in `S_26` (`chi_bar <= 7`) and `I_4 = [0, 2, 15, 28]` is valid, matching T1's `|W_41| = 41`, `zp = 216`, `zp_na3 = 18` — but `one_term` is `331` (not `322`) and the exact maximal compatible biclique count is **`25,723`**, exceeding Cycle 8's `42` by **612×** and T1's own `<= 500` promotion gate by **51×**.
- Even if a certificate `[1]` existed, it establishes only 1-copy `minrk_F(Q_H) >= 6`, with zero leverage on `H_f^F(Q_H) in [4.5826, 6.125]` or `Theta(C_7)`.

### 3.3 Probe 3 — `T2-C5-1`: `Lemma A33-1` Twisted-Section `gamma_k(x)` & Normalized Gap

The exact on-face identity `Lambda_n(u_q^+) = (2/vbar_q)(u_q - mean_gamma)` holds to machine precision (`<= 2.4e-13`) on all 5 on-face distributions (`C_5` and `C_7`). On all 6 real champion codes (`d = 2..5`, `d4_M108.txt` and `d5_M367.txt` verified 0-conflict):

| Instance | `n` | `q` | `Lam` | `B0_def` | `mean_gamma` | `g / u_q` | `mean_gamma_abs` | `mean_coh` | `mean_marg` | `max|y_k-x_{-k}|` | `id_err` | `g/(1+B0)` | `(u_1 - g_n)/def_f` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C5_2_I5` | 2 | 5 | `0.0000` | `4.4e-16` | `0.61803` | `1.0000` | `1.00000` | `0.6180` | `3.6e-33` | `2.8e-17` | `9.9e-17` | `0.61803` | — |
| `C5_4_kf_I25` | 4 | 5 | `0.0000` | `2.2e-16` | `0.61803` | `1.0000` | `1.00000` | `0.6180` | `8.3e-33` | `3.5e-17` | `2.0e-16` | `0.61803` | — |
| `C7_1_p1` | 1 | 7 | `0.3275` | `-2.2e-16` | `0.20943` | `0.3774` | `0.20943` | `1.0000` | `0.2094` | `0.5424` | `1.1e-16` | `0.20943` | — |
| `C7_2_p2*` | 2 | 7 | `0.4815` | `4.6e-13` | `0.04698` | `0.0847` | `0.08981` | `0.5097` | `0.0111` | `0.7458` | `2.4e-13` | `0.04698` | — |
| `C7_3_n3base` *(linear crystal, NOT IS!)* | 3 | 7 | `0.2547` | `-5.6e-16` | `0.28621` | `0.5157` | `1.00000` | `0.2862` | `4.7e-32` | `4.9e-17` | `1.1e-16` | `0.28621` | — |
| **`I_10 (d=2)`** | 2 | 7 | `0.0000` | `0.1007` | **`0.56743`** | **`1.0225`** | `0.89082` | `0.6370` | `0.0505` | `5.94e-2` | `0.0118` | `0.51552` | `0.4311` |
| **`I_33_o467`** | 3 | 7 | `0.0000` | `0.1066` | **`0.56699`** | **`1.0217`** | `0.97267` | `0.5829` | `0.0112` | `2.40e-2` | `0.0114` | `0.51237` | `0.4421` |
| **`I_33_o503`** | 3 | 7 | `0.0000` | `0.1066` | **`0.57193`** | **`1.0306`** | `0.95417` | `0.5995` | `0.0096` | `3.60e-2` | `0.0161` | `0.51684` | `0.3957` |
| **`I_33_o928`** | 3 | 7 | `0.0000` | `0.1066` | **`0.56835`** | **`1.0241`** | `0.94633` | `0.6006` | `0.0067` | `3.60e-2` | `0.0127` | `0.51361` | `0.4293` |
| **`I_108 (d=4)`** | 4 | 7 | `0.0000` | `0.1218` | **`0.57270`** | **`1.0320`** | `0.99427` | `0.5762` | `0.0010` | `3.08e-2` | `0.0168` | `0.51053` | `0.4093` |
| **`I_367 (d=5)`** | 5 | 7 | `0.0000` | `0.0952` | **`0.56480`** | **`1.0177`** | `1.01247` | `0.5578` | `0.0005` | **`3.78e-3`** | `0.0093` | `0.51570` | `0.4516` |

**Three lethal defects in `T2-C5-1`:**
1. **Literal claim refuted:** Every real champion code `I_10..I_367` has `mean_gamma > u_1 = 0.5549581320873712` (`g/u_1 in [1.0177, 1.0320]`).
2. **Confounded sample:** `C7_3_n3base` is a linear crystal (not an IS), so its low `mean_gamma = 0.28621` / `mean_coh = 0.2862` misled T2's contrast against real codes. Meanwhile on real codes `I_10 -> I_367`, `max|y_k - x_{-k}|` collapses from `0.0594` to `0.00378`, and `mean_coh` drops smoothly toward `u_1 = 0.555` (`0.6370 -> 0.5578`).
3. **Circular normalization:** Because off-face `mean_gamma` scales with `1 + B0_def = vartheta^n / |I_n|`, dividing out `1 + B0_def` gives `u_1 - g_n` strictly proportional (`0.3957..0.4516 ×`) to `def_f = 1 - |I_n|/vartheta^n = 1 - e^{-n eps_n}`. That vanishes identically on `C_5` and approaches `1` for any fixed `eps_n > 0` — it merely restates the code deficit rather than supplying an independent phase-decoherence obstruction.

### 3.4 Probe 4 — `T2-C5-2`: Markov Vacuity in Zero-Loss `q_stay` / `C_n(s_0; tau)`

Lemma 2 asserts `p*(C_n(tau)) >= 1 - (1 - E[q_stay]) / (1 - tau)` with `E[q_stay] = e^{-n eps_n}`. This lower bound is `<= 0` whenever `n * eps_n >= ln(1/tau)`:

| Case | `eps` | `n` | `tau` | `E[q_stay]` | `Markov_LB` | Status |
|---|---:|---:|---:|---:|---:|---|
| `I_367 r=1.081 (t=0.5)` | `0.02830` | `5` | `0.5` | `0.86806` | `+0.73611` | Positive only because `n=5` |
| `I_367 r=1.081 (t=0.9)` | `0.02830` | `5` | `0.9` | `0.86806` | **`-0.31945`** | **VACUOUS at `n=5`** |
| `eps=0.01789, n=100 (t=0.5)` | `0.01789` | `100` | `0.5` | `0.16713` | **`-0.66575`** | **VACUOUS** |
| `eps=0.01789, n=700 (t=0.5)` | `0.01789` | `700` | `0.5` | `0.000004` | **`-0.99999`** | **VACUOUS** |
| `eps=1/sqrt(n), n=25 (t=0.5)` | `0.20000` | `25` | `0.5` | `0.00674` | **`-0.98652`** | **VACUOUS** |
| `eps=1/sqrt(n), n=100 (t=0.5)` | `0.10000` | `100` | `0.5` | `0.00005` | **`-0.99991`** | **VACUOUS** |
| `eps=0.5/n, n=100 (t=0.5)` | `0.00500` | `100` | `0.5` | `0.60653` | `+0.21306` | Requires `eps_n = O(1/n)`! |

Direct check on **`I_33_o467 (s = 0.60)`**: `E[q_stay] = 0.74048`, `p*(C(0.5)) = 0.80461`, **`p*(C(0.9)) = 0.35438`** (`Renyi2_D = 0.10015`).  
Control **`C_5^4` keyed-flat (`r = 1.081`)**: `E[q_stay] = 1.000000`, `p*(C(0.9)) = 1.000000`.  
The core theorem only has teeth if `eps_n = O(1/n)` (multiplicatively bounded gap `|I_n| >= c * vartheta^n`), which is far stronger than `Theta(C_7) = vartheta(C_7)` (`eps_n = o(1)`).

### 3.5 Note on `T2` Move 10 Crossing Bound
Using Move 10's `Lam_2*(1.005..1.02) = 0.18850, 0.18216, 0.17279`, the exact bound `ln(s_cross(n)/u_1) <= eps_n / lambda_0` yields:
- `I_367` (`eps_5 = 0.01819`): `r <= 1.101..1.111` (observed crossing in `(1.06, 1.0812)`).
- `I_1120` (`eps_6 = 0.02908`): `r <= 1.167..1.183` (observed crossing in `(1.0812, 1.12)`).

This confirms that any fixed-`d=2` envelope `p_2*` cannot block an `eps_n -> 0^+` sequence over a fixed `[s_1, s_2]`.

---

## 4. Open Unsealed Seam & Recommendation to Chair T4

1. **Unsealed (non-finite-`n`):** `F14-C1` (growing-degree tracial SOS `T_{d(n)}^{tr}` / `alpha_tr(C_7^{n_0}) >= vartheta^{n_0}`) remains honestly outside Buckets 16, 38, and 39 — it is not killed here, though it is not directly attackable by fixed-`n` computation.
2. **Stop spending cycles on:**
   - `T1 Arch 2` (`Q_H` `d=1` biclique Gröbner): `25,723` bicliques in T1's exact basis and `Q_H`-only scope.
   - `T2-C5-1` literal `mean_gamma <= u_1 - c` cap: refuted across `I_10..I_367`, and `g_n` tracks `1 - |I_n|/vartheta^n`.
   - `T2-C5-2` Markov isolated-core lemma: vacuous unless `eps_n = O(1/n)`.
3. **Only constructive salvage for Chair T4:**
   - **Re-aim `T1 Arch 1`** off the dead 2-block `T4-DenseV` cut (already breached by `th_219` in Stage 41 Move 4) onto the **3-block `[I_r | M | B_3]` / Edmonds basis-minimization** formulation from `Thm M4-3`. State honestly up front that closing it yields `Theta_lin(C_7) < vartheta(C_7)` + `NL-1` (`eta < 0.082853`), not unrestricted `Theta(C_7)`.
