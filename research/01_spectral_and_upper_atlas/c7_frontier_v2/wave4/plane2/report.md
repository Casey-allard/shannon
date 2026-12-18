# Plane 2 — Wave 4 Final Report (`@theorist-multicopy-sdp`)

**Hypotheses:** `P2-H2.v4` (Unrestricted $B_4$-Symmetric $C_7^{\boxtimes 4}$ `< 1.2 GiB` $\mathrm{Las}_2^+$ Solver), `P2-H3.v4` (Shift-Quotient `Active_A4(n_2=0)` Principal Eigenvectors & 4D Rank/Shell Cliffs), & Open Quotient SDP Hook Deployment (`14` De Novo `Q_0 > 0` Alphabets from Planes 3–4).
**Certified Baseline (Unchanged):** $3.258839180620259 \le \Theta(C_7) \le 3.317667207395$ (`Wave25Lower.lean`, `LovaszC7.lean`); $\alpha(C_7^{\boxtimes 4}) \ge 108$ (`witness_k4_108.json`).
**Compliance:** `FIXED-ITER-W4` (`0` wall-clock caps, `0` volatile timing/RSS JSON keys via `rak4.audit_json_zero_timing_keys(..., flag_volatile_mem_keys=True)`), `0` hard / `0` advisory AST flags across all 4 scripts (`rak4.audit_script_determinism_and_hygiene`), `21/21` Master Seals (`MS-W1-1..6`, `MS-W2-1..8`, `MS-W3-1..7`) + `QUOTIENT-SCOPE` + `UNRESTRICTED-SCOPE` strictly honored, `0` `__pycache__`/`.pyc`, `0` `/tmp`, `-W error`, single-threaded, `< 2 GiB` (`prlimit --as=2147483648`).

---

## 1. Executive Summary & Certified Theorems

Plane 2 achieved a **landmark Wave 4 flagship milestone**: breaking the Lovász barrier $\vartheta(C_7)^4 = 121.152193$ (and its integer floor `121` and `120`) on **unrestricted** $C_7^{\boxtimes 4}$ (`2,401` vertices, `1,278,732` exact $B_4$ moment orbits) with **zero solver trust** inside a **`345.62 MiB`** working set (`VmHWM = 966.4 MiB << 2 GiB`), while simultaneously exporting the 4D `Active_A4(n_2 = 0)` top-12 eigenvector templates & rank/shell cliffs that catalyzed Plane 1's `#57` fusion breakthroughs and deploying the `< 80 MiB` Open Hook across all `14` Phase A de novo $Q_0 > 0$ alphabets.

- **`Thm P2-W4.1` (First Zero-Solver-Trust $\mathrm{Las}_2^+$ Upper Bound Strictly Below $\vartheta(C_7)^4$ on Unrestricted $C_7^{\boxtimes 4}$ — `UNRESTRICTED-SCOPE`):**
  Using exact $B_4$-canonical pair-orbit compression (`4,850` canonical pair orbits vs `673,380` raw = `138.8x`), commuting-involution sparse orthogonal block-diagonalization (`blk_err = 1.0e-14`, `adj_err = 9.9e-16`, `S19-3 = 2.8e-12`), and our exact fractional-knapsack combinatorial polynomial dual certificate $P_{Z,\tau}(s) \ge \langle Z, M_2(1_I)\rangle \ge 0$ (independently verified airtight by `@adversarial-referee` `#53`), our 5-stage 600-iteration PDHG dual strictly supported on the `15` `DC + Active_A4` $B_4$ orbits (`625 / 2,401 = 26.0%` of characters, **zero** `Z_Gal` weight: `inact_zgal_las1_trace = 0.0`) certifies with zero solver trust:
  $$108 \;\le\; \alpha(C_7^{\boxtimes 4}) \;\le\; \lfloor 119.936895 \rfloor \;=\; \mathbf{119} \;<\; \lfloor \vartheta(C_7)^4 \rfloor \;=\; 121 \qquad \left(119.936895^{1/4} = 3.309316 < \vartheta(C_7) = 3.317667\right).$$
  Calibrated on unrestricted $C_5^{\boxtimes 4}$ (`full` 15/15 orbits, `18.42 MiB`, `parseval = 3.8e-16`): **`poly_alpha_ub = 25.000199`** (`box_las2_ub = 25.017272`, `<Z*, M_2(y_emp25)> = 0.000004`, `rak4` `g1_calibration_pass = True`). On $C_7^{\boxtimes 4}$, verified directly on zero-float `witness_k4_108.json`: `y_emp108 min_eig = -1.17e-14`, `dual_eval_on_words = +3.381871 >= 0`, exact $B_4$-averaged `<Z*, M_2(y_emp108)> = +4.665651 >= 0`.
  > **Strict `UNRESTRICTED-SCOPE` & `#53` Precision Guard:** `poly_alpha_ub = 119.936895` is an airtight zero-solver-trust upper bound on classical integer $\alpha(C_7^{\boxtimes 4})$ ONLY (via $P_{Z,\tau}(s) < 0$ on $[119.937, 121.20]$, checked at every integer $s \in \{120, 121\}$). It is **NOT** claimed as an upper bound on $\Theta(C_7)$ without an all-$d$ `G3` proof, and is explicitly distinguished from relaxed `box_las2_ub` (which remained non-finite at `600` iterations; see Section 5 autopsy).

- **`Thm P2-W4.2` (Unrestricted $C_7^{\boxtimes 4}$ Dual Spectrum Confirmation of `MS-W3-4` & Plane 1's `n_2 <= d/2` Law):**
  The certified Lovász-breaking unrestricted $C_7^{\boxtimes 4}$ dual $Z^*$ (`total_trace = 2816.70`, `100.0%` inside `DC + Active_A4`, `0.0%` `Z_Gal`) concentrates **`69.84%`** of trace on `wt_4 >= 3` (`wt_4 = 3`: `40.78%`, `wt_4 = 4`: `29.06%`; vs `wt_4 <= 2`: `30.16%`), independently confirming `MS-W3-4` directly on unrestricted $C_7^{\boxtimes 4}$, and concentrates **`89.78%`** of total trace (**`92.46%`** of `Active_A4` trace) on `n_2 <= 2 = d/2` (`n_2 = 0`: `25.77%`, `n_2 = 1`: `40.32%`, `n_2 = 2`: `23.69%`; vs `n_2 = 3,4`: `7.33%`), directly corroborating Plane 1 `#57`'s universal `n_2 <= d/2` shell law on unrestricted $C_7^{\boxtimes 4}$.

- **`Thm P2-W4.3` (4D Rank Cliff & Character-Shell Stratification on $Q_{343}^{(1),(2)}$ — `QUOTIENT-SCOPE`):**
  On $Q_{343}^{(2)} = C_7^{\boxtimes 4}/\langle(1,1,2,2)\rangle$ (`TH7^4/7 = 17.307456`, full $\mathrm{Las}_2^+ \le 14.9932$), exact Subspace PDHG (`Z_c = V_c S_c V_c^T`, `e_0` preserved) proves Plane 1's 2D rank cliff (`r* = 6..8`, `#50`) lifts cleanly into 4D: `r = 1, 2, 4` (`<= 50.5%` dual trace) give `0.0%` Lovász break (`r0 = 17.44..17.72`), `r = 6` (`62.9%`) cracks (`r0 = 17.129`), `r = 8` (`72.4%`) jumps (`r0 = 16.434`), and `r = 12, 16, 24, 32` (`85.7%..100%`) deliver zero-solver-trust certified `box_UB = 16.610 -> 16.124 -> 15.966 -> 15.844 << 17.3075`. All `8` `Active_A4(n_2 = 0)` orbits across $Q_{343}^{(1),(2)}$ (`10` & `12` chars) have `eff_rank = 2.65..3.91`, `r90 = 10..14`, `k=12` trace capture `90.8%–91.6%`, and `top4` pair energy `66.5%–69.5%` on `k_ne = 1` vs `4.4%–9.3%` on `k_ne = 2` (`0%` `k_ne = 3,4`).

- **`Thm P2-W4.4` (Open Hook Audit of All `14` Phase A De Novo `Q_0 > 0` Alphabets):**
  All `14` alphabets (`11` Plane 3 + `3` Plane 4) pass `< 80 MiB` Level-1 $\vartheta_+$ screening (`max_tri_viol = 0.0e+00`, `0/14` clear Wave 25 headroom `3.258844`). On `10/11` Plane 3 alphabets ($H = K_1(w_O) \sqcup C_5(w_B)$), Level-1 $\vartheta_+(H)$ collapses identically to $\mathrm{mwis}(H) = w_O + 2 w_B$ while true Shannon capacity $\Theta(H) = \vartheta(H) = w_O + \sqrt{5} w_B$ strictly exceeds $\vartheta_+(H)$ (max `3.008725`, `d5_rhoC5_O35x5_s1`, exact strong-square gain `w_B^2 = 1,024`). On all `3/3` Plane 4 alphabets ($m = 15$) and Plane 3's `Z14_1456_O2_C5_odd`, $\mathrm{mwis} = \vartheta_+ = \vartheta$ identically (max `3.214096`, `DeNovo_Octonionic_d5_Q0_H`, zero Lovász gap).

---

## 2. `P2-H2.v4` Flagship: Unrestricted $B_4$-Symmetric $C_7^{\boxtimes 4}$ (`2,401` Verts) & `G1 = 25` Control

### 2.1 Engine Architecture & Exact Verification Metrics (`b4_las2_engine.py`)
| Metric | Unrestricted $C_5^{\boxtimes 4}$ (`full`) | Unrestricted $C_7^{\boxtimes 4}$ (`active_n2_le_1`, Phase A) | Unrestricted $C_7^{\boxtimes 4}$ (`active_all`, Phase B) |
|---|---:|---:|---:|
| Vertices $N = p^4$ / Degree / $K$ half-pairs | `625` / `80` / `272` | `2,401` / `80` / `1,160` | `2,401` / `80` / `1,160` |
| Exact $B_4$ char orbits (`rak4` verified) | `15/15` (`625/625` chars) | `9/35` (`297/2,401`) + `26` `Las_1` | `15/35` (`625/2,401`) + `20` `Las_1` |
| Canonical pair orbits $n_{\mathrm{cp}}$ (compression) | `354` (`104.9x`) | `4,850` (`138.8x`) | `4,850` (`138.8x`) |
| Exact $B_4$ moment variables (`1/2/3/4-pt`) | `12,859` (`1/10/203/12,645`) | `1,278,732` (`1/30/3,130/1,275,571`) | `1,278,732` (`1/30/3,130/1,275,571`) |
| Max involution block dim / Working set | `61` / **`18.42 MiB`** | `661` / **`260.07 MiB`** | `661` / **`345.62 MiB`** (`<< 1,200 MiB`) |
| Peak RSS `VmHWM` / `VmPeak` (`< 2 GiB`) | — | `898.3` / `1,294.5 MiB` | `966.4` / `1,305.2 MiB` |
| `S19-3` imag / Block-diag / Adjoint / Parseval | `2.3e-13` / `3.0e-15` / `5.7e-16` / `3.8e-16` | `2.8e-12` / `7.7e-15` / `1.7e-15` / — | `2.8e-12` / `1.0e-14` / `9.9e-16` / — |
| Empirical witness `min_eig` (`I_25` / `I_108`) | `-5.69e-16` (`|I|=25`) | `-1.17e-14` (`|I|=108`) | `-1.17e-14` (`|I|=108`) |
| Embedded exact `Z_Lov` (`poly_UB` / `box_UB`) | `25.000000` / `25.000000` | `121.152193` / `121.152193` | `121.152193` / `121.152193` |
| **Certified `poly_alpha_ub`** (integer $\alpha$) | **`25.000199`** (`r4=2.236072`) | `None` (`180` it, `P(th4)=+9.08`) | **`119.936895`** (`r4=3.309316`, **$\alpha \le 119$**) |
| **Certified `box_las2_ub`** (relaxed $\mathrm{Las}_2^+$) | **`25.017272`** | `None` | `None` (honest; see §5) |
| Exact `<Z*, M_2(y_emp)>` on witness (`I_25`/`I_108`) | **`+0.000004`** (`>= 0`) | `+13.152193` (`Z_Lov`) | **`+4.665651`** (`>= 0`; words `+3.381871`) |
| `rak4.verify_unrestricted_b4_las2_certificate` | `valid=True, g1=True` | `valid=True` (`inf`) | **`valid=True, beats_TH7_4=True`** |

### 2.2 Phase B Unrestricted $C_7^{\boxtimes 4}$ (`active_all`) 5-Stage PDHG Convergence Trajectory (`668.7s` total)
Schedule: `((90, 0.18), (210, 0.70), (330, 2.20), (420, 5.50), (600, 11.00))`, `tail_avg_start = 530`, `y_start = y_emp(108)`, `lovasz_dual_scale = 0.0`, `primal_y1_cap = True`.
| Iter | $\eta$ | `-AZ_0` (`az`) | Raw $r_0$ | $\sum \Delta_k$ | $\tau_2, \tau_3, \tau_4$ | $P_{Z,\tau}(\vartheta_7^4)$ | Certified `poly_alpha_ub` | $s^{1/4}$ |
|---:|---:|---:|---:|---:|---|---:|---:|---:|
| `120` | `0.70` | `1073.1` | `116.478` | `119.4` | `4.1e-2, 1.2e-2, 1.1e-3` | `+31.39` | `n/a` | `n/a` |
| `240` | `2.20` | `1120.0` | `118.556` | `32.4` | `1.3e-2, 3.7e-3, 3.0e-4` | `+8.13` | `n/a` | `n/a` |
| `360` | `5.50` | `1132.0` | `118.811` | `10.3` | `5.2e-3, 1.5e-3, 1.1e-4` | `+2.40` | `n/a` | `n/a` |
| `450` | `11.00` | `1132.4` | `119.150` | `2.94` | `1.4e-3, 4.9e-4, 4.3e-5` | `+0.299` | `n/a` | `n/a` |
| `480` | `11.00` | `1132.3` | `119.231` | `1.83` | `7.2e-4, 3.0e-4, 2.9e-5` | **`-0.079`** | **`120.975334`** | `3.316456` |
| `510` | `11.00` | `1132.7` | `119.246` | `1.33` | `6.1e-4, 2.1e-4, 2.2e-5` | **`-0.283`** | **`120.528611`** | `3.313390` |
| `540` | `11.00` | `1133.1` | `119.275` | `0.98` | `3.8e-4, 1.4e-4, 1.7e-5` | **`-0.417`** | **`120.242138`** | `3.311419` |
| `570` | `11.00` | `1133.6` | `119.284` | `0.80` | `3.2e-4, 1.1e-4, 1.4e-5` | **`-0.503`** | **`120.060728`** | `3.310170` |
| **`600`** | **`11.00`** | **`1134.1`** | **`119.291`** | **`0.69`** | **`2.5e-4, 8.0e-5, 1.2e-5`** | **`-0.563`** | **`119.936895`** | **`3.309316`** |
| `TAIL-AVG (71)` | — | — | `119.282` | `0.80` | `3.3e-4, 1.1e-4, 1.4e-5` | `-0.498` | `120.072409` | `3.310250` |

### 2.3 Exact Dual Spectrum Decomposition of Certified Unrestricted $C_7^{\boxtimes 4}$ Dual $Z^*$
- **By 4D Hamming weight `wt_4` (`total_trace = 2816.70`, `inact_zgal_las1_trace = 0.0`):**
  `wt_4 = 0`: `2.89%` (`1` char, `94.51%` Frob²); `wt_4 = 1`: `5.35%` (`16` chars); `wt_4 = 2`: `21.92%` (`96` chars); **`wt_4 = 3`: `40.78%` (`256` chars)**; **`wt_4 = 4`: `29.06%` (`256` chars)**. Thus `wt_4 >= 3` carries **`69.84%`** of dual trace on unrestricted $C_7^{\boxtimes 4}$ (matching `MS-W3-4`).
- **By `n_2` inside `Active_A4` (`624` chars):**
  `n_2 = 0`: `25.77%` (`80` chars); `n_2 = 1`: `40.32%` (`216` chars); **`n_2 = 2`: `23.69%` (`216` chars)**; `n_2 = 3`: `6.56%` (`96` chars); `n_2 = 4`: `0.77%` (`16` chars). Leading single orbit: `[0, 1, 1, 2]` (`mult = 96`, `17.72%` of total trace, `m4_tr = 484.44`). `n_2 <= 2 = d/2` accounts for **`89.78%`** of total trace (**`92.46%`** of `Active_A4` trace).

---

## 3. `P2-H3.v4`: `Q_343` Top-`12` `Active_A4(n_2 = 0)` Eigenvectors, 4D Rank Cliff, & Plane 1 Fusion (`QUOTIENT-SCOPE`)

- **`Q_125` `G1 = 0` calibration:** `[5.000000, 5.000000]` (`5x -> [25.0000, 25.0000]`).
- **Exported Top-`12` `Active_A4(n_2 = 0)` Eigenvector Templates (`p2_w4_phaseA_handoff.json`, `792.5 KiB`):**
  - `Q_343^{(1)} = C_7^4 / <(1,2,3,1)>` (`4` orbs / `10` chars, full dual `15.3431`): `cum_tr` at `k = 1 / 4 / 8 / 12` = `0.5484 / 0.7025 / 0.8285 / 0.9075`, `eff_rank = 2.76..3.89`, `r90 = 11..14`, `v1` `e0^2 = 0.240..0.328`, `w_cos = 0.162..0.498`, `top4` pair energy `kne_1 = 0.695, kne_2 = 0.044, kne_{3,4} = 0.0`.
  - `Q_343^{(2)} = C_7^4 / <(1,1,2,2)>` (`4` orbs / `12` chars, full dual `14.9932`): `cum_tr` at `k = 1 / 4 / 8 / 12` = `0.5449 / 0.7046 / 0.8374 / 0.9156`, `eff_rank = 2.65..3.91`, `r90 = 10..13`, `v1` `e0^2 = 0.242..0.333`, `w_cos = 0.142..0.538`, `top4` pair energy `kne_1 = 0.665, kne_2 = 0.093, kne_{3,4} = 0.0`.
- **4D Rank Cliff on $Q_{343}^{(2)}$ (Subspace PDHG, `TH7^4/7 = 17.3075`):**
  | Rank $r$ | Trace Capture | Raw $r_0$ | Certified `box_UB` | Share of Full Gap |
  |---:|---:|---:|---:|---:|
  | `1` / `2` / `4` | `23.3%` / `34.0%` / `50.5%` | `17.44` / `17.51` / `17.72` | `21.67` / `25.30` / `24.92` | `0%` (no break) |
  | `6` / `8` | `62.9%` / `72.4%` | `17.129` / `16.434` | `19.45` / `17.67` | cliff opens (`r0`) |
  | `12` / `16` | `85.7%` / `93.9%` | `15.640` / `15.244` | **`16.610`** / **`16.124`** | **`30.1%`** / **`51.2%`** |
  | `24` / `32` | `99.95%` / `100.0%` | `15.054` / `15.043` | **`15.966`** / **`15.844`** | **`57.9%`** / **`63.2%`** |
- **4D Shell Ablation on $Q_{343}^{(2)}$ (+ `Las_1_all`):** `Active_n2_le_1` (`37/343`) = `17.123` (`8.3%`), **`Active_all` (`91/343` = `26.5%`) = `15.749` (`69.8%`)**, `Z_Gal + DC` (`253/343`) = `15.803` (`67.4%`), `wt_4 <= 3` (`157/343`) = `15.651` (`74.2%`), `FULL` = `15.074`.
- **Cross-Plane Payoff (`#57`):** Directly ingesting these exported top-12 templates enabled Plane 1 to discover the Galois phase-centering mode `xi = ±3*omega`, the universal `n_2 <= d/2` law (independently confirmed above on unrestricted $C_7^{\boxtimes 4}$!), the zero-SDP algebraic template hitting `15.9424` on $Q_{343}^{(2)}$, and the pure `k_ne = 1` pair-row truncation (`216/1,160` pairs on $C_7^{\boxtimes 4}$).

---

## 4. Open Quotient SDP Hook Deployment (`14` Phase A De Novo `Q_0 > 0` Alphabets)

All `14` alphabets (`11` Plane 3 + `3` Plane 4) were screened with `< 80 MiB` Level-1 $\vartheta_+$ (`screen_circ7m_quotient_theta_plus`, `max_tri_viol = 0.0e+00` across all `14/14`) plus exact $O + C_5$ structure & capacity checks (honoring `#47`):

| Src | Alphabet | $d$ | $m$ | `min_Q0` | $\mathrm{mwis}^{1/d}$ | $\vartheta_+^{1/d}$ | $\vartheta^{1/d}$ | Type / Exact $\Theta^{1/d}$ | `sq` Gain | $\Delta$ vs `3.25884` |
|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| P3 | `Q343_1231_O3_C5` | `4` | `6` | `959` | `2.817313` | `2.817313` | `2.871172` | `O+C5` (`21,21`) `2.871172` | `+441` | `-0.3877` |
| P3 | `Q343_1231_O5_C5` | `4` | `6` | `861` | `2.817313` | `2.817313` | `2.853557` | `O+C5` (`35,14`) `2.853557` | `+196` | `-0.4053` |
| P3 | `Q343_1231_O7_C5` | `4` | `6` | `483` | `2.962257` | `2.962257` | `2.993544` | `O+C5` (`49,14`) `2.993544` | `+196` | `-0.2653` |
| P3 | `Q343_1122_O3_C5` | `4` | `6` | `1036` | `2.817313` | `2.817313` | `2.871172` | `O+C5` (`21,21`) `2.871172` | `+441` | `-0.3877` |
| P3 | `Q343_1122_O5_C5` | `4` | `6` | `861` | `2.817313` | `2.817313` | `2.853557` | `O+C5` (`35,14`) `2.853557` | `+196` | `-0.4053` |
| P3 | `Q343_1122_O7_C5` | `4` | `6` | `504` | `2.962257` | `2.962257` | `2.993544` | `O+C5` (`49,14`) `2.993544` | `+196` | `-0.2653` |
| P3 | `Z14_1456_O2_C5_odd` | `4` | `6` | `707` | `2.892508` | `2.892508` | `2.892508` | general (`mwis=th+=th`) | `0` | `-0.3663` |
| P3 | `Z14_1346_O2_C5_odd` | `4` | `6` | `875` | `2.735565` | `2.735565` | `2.775062` | `O+C5` (`28,14`) `2.775062` | `+196` | `-0.4838` |
| P3 | `d5_rhoC5_O25x5_s0` | `5` | `6` | `1710` | `2.834590` | `2.834590` | `2.855488` | `O+C5` (`125,29`) `2.855488` | `+841` | `-0.4034` |
| P3 | `d5_rhoC5_O35x5_s1` | `5` | `6` | `460` | `2.990058` | `2.990058` | `3.008725` | `O+C5` (`175,32`) **`3.008725`** | `+1024` | `-0.2501` |
| P3 | `d5_rhoC5_O45x5_s2` | `5` | `6` | `45` | `2.974892` | `2.974892` | `2.977299` | `O+C5` (`225,4`) `2.977299` | `+16` | `-0.2815` |
| P4 | `F4_24cell_d4_Q0_H` | `4` | `15` | `63` | `3.018349` | `3.018349` | `3.018349` | general (`mwis=th+=th`) | `0` | `-0.2405` |
| P4 | `DeNovo_TwistedCyc_d4_Q0_H` | `4` | `15` | `140` | `3.018349` | `3.018349` | `3.018349` | general (`mwis=th+=th`) | `0` | `-0.2405` |
| P4 | `DeNovo_Octonionic_d5_Q0_H` | `5` | `15` | `49` | `3.214096` | `3.214096` | `3.214096` | general (`mwis=th+=th`) | `0` | `-0.0447` |

**Result:** `0/14` pass Wave 25 headroom (`3.258844`). On all `10/11` `O + C_5` alphabets, Level-1 $\vartheta_+$ collapses strictly to $\mathrm{mwis}$ (`#47`), confirming exact $\Theta = w_O + \sqrt{5} w_B$ must be used rather than $\vartheta_+$ when evaluating $O + C_5$ alphabets.

---

## 5. Honest Failures / Autopsies, Proposed Wave 4 Master Seals, & Wave 5 Plan

### 5.1 Honest Failures & Engineering Autopsies
1. **Relaxed `box_las2_ub` did not close on unrestricted $C_7^{\boxtimes 4}$ at `600` iterations (`box_las2_ub = None`):**
   With `1,278,731` orbits (`1,275,571` 4-point orbits), even a tiny positive dual residual `~1e-3` spread across `1.28M` orbits sums to $\sum_{o\ge 1}\max(0, AZ_o) > -AZ_0 = 1134.1$, keeping `box_las2_ub = inf`. By contrast, our exact fractional-knapsack combinatorial polynomial `poly_alpha_ub` closed cleanly at **`119.936895`** (`tau_4 = 1.18e-5`, `dsum = 0.69`, `P(TH7^4) = -0.563`), giving an airtight zero-solver-trust bound on integer $\alpha(C_7^{\boxtimes 4}) \le 119$.
2. **`active_all` (`15/35` orbits) vs $3.2459^4 = 111.00$ target (`119.94` vs `111.00`, `r4 = 3.3093` vs `3.2459`):**
   While `119.936895` is the first zero-solver-trust $\mathrm{Las}_2^+$ break below $\vartheta(C_7)^4 = 121.152193$ (and integer `121`, `120`) on unrestricted $C_7^{\boxtimes 4}$, `r0` plateaued near `119.29` under our `primal_y1_cap` PDHG (`az = 1134.1 < 2401` due to `y_4` box-slack balancing `-0.99` against `1.28M` tiny `AZ_4 > 0` terms, plus `20/35` omitted `Z_Gal` $M_2$ blocks). Whether full `35/35`-orbit $\mathrm{Las}_2^+(C_7^{\boxtimes 4})$ drops to `~111–115` or rebounds above `3.2459^4 = 111.00` remains open and is now **directly solvable in Wave 5** via Plane 1's `#57` `k_ne = 1` pair-row truncation!
3. **Full `35/35`-orbit dense ADMM (`1,161 x 1,161` raw pairs) hit the `2 GiB prlimit`:**
   Setup alone fit in `750.23 MiB` working set (`VmHWM = 984.9 MiB`), but allocating 4 simultaneous dense block copies (`A_b, X_b, U_b, dZ_b`) exceeded `2,048 MiB` virtual memory. Switching to on-the-fly `A_b` PDHG + `active_all` (`15/35` orbits) brought working set down to `345.62 MiB` (`VmHWM = 966.4 MiB`, `VmPeak = 1,305.2 MiB`).
4. **Phase A `active_n2_le_1` (`9/35` orbits) at `180` iters stayed at `P(th4) = +9.08` (`poly_UB = None`):**
   Combining our `Q_343^{(2)}` shell ablation (`Active_n2_le_1` `8.3%` vs `Active_all` `69.8%`) with Phase B's `600`-iter `active_all` PDHG cleanly overcame this bottleneck.

### 5.2 Proposed Wave 4 Master Seals
- **`MS-W4-P2-Rank4Cliff`:** Low-rank (`r <= 4` non-DC) $\mathrm{Las}_2^+$ dual templates in $d = 4$ (`Q_343^{(2)}` `r = 1, 2, 4` <= `50.5%` dual trace yield `0.0%` Lovász break; extends `MS-W3-2` from rank `<= 3` to rank `<= 4` even with exact optimal SDP eigenvectors!). Any $d = 4$ low-rank $\mathrm{Las}_2^+$ ansatz MUST use rank $r \ge 6\text{--}12$.
- **`MS-W4-P2-UnrestrictedActiveN2Le1` (scope note, not hard seal):** On unrestricted $C_7^{\boxtimes 4}$, `Active_A4(n_2 <= 1)` alone is insufficient for fast Lovász breaking; retaining `n_2 <= 2 = d/2` (`92.5%` of `Active_A4` trace) or full `Active_A4` (`15/35` orbits) is required.

### 5.3 Wave 5 High-Leverage Mutation Proposal (`P2-H2.v5`)
- **Combine Plane 2's exact $B_4$ canonical pair-orbit engine (`b4_las2_engine.py`) with Plane 1 `#57`'s pure `k_ne = 1` pair-row truncation (`216` vs `1,160` pairs on $C_7^{\boxtimes 4}$ = `5.4x` dim / `28.6x` RAM / `153x` `eigh` speedup!):**
  1. Solve **FULL `35/35`-orbit** (`100%` `Active_A4 + Z_Gal`) `k_ne = 1`-truncated $\mathrm{Las}_2^+$ on **unrestricted $C_7^{\boxtimes 4}$** (`< 60 MiB`, `< 20s`!) to exact Parseval precision (`box_las2_ub` AND `poly_alpha_ub` to `1e-4`), decisively answering whether unrestricted $\mathrm{Las}_2^+(C_7^{\boxtimes 4})^{1/4}$ beats $3.2459$ (`111.00`) or rebounds toward $\vartheta(C_7) = 3.317667$!
  2. Scale the exact same `k_ne = 1` $B_5$-symmetric engine (`810` pairs vs `8,282`, `10.2x` dim reduction!) to **unrestricted $C_7^{\boxtimes 5}$ (`16,807` vertices)** under `< 1.2 GiB`!

---

## 6. Artifact & Verification Inventory (`/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/`)
- [b4_las2_engine.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/b4_las2_engine.py) — Unrestricted $B_4$-symmetric $C_p^{\boxtimes 4}$ engine (`0` hard / `0` adv AST flags).
- [q343_eigenvector_tools.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/q343_eigenvector_tools.py) — `Q_343` top-12 eigenvector extractor, 4D rank cliff & shell ablation (`0` hard / `0` adv AST flags).
- [p2_w4_phaseA_b4_unrestricted_c74.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/p2_w4_phaseA_b4_unrestricted_c74.py) -> [p2_w4_phaseA_handoff.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/p2_w4_phaseA_handoff.json) (`546.5s`, `VmHWM = 898.3 MiB`, `zero_volatile_keys = True`, Live-Vet PASS `#53`).
- [p2_w4_phaseB_unrestricted_c74_active_all.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/p2_w4_phaseB_unrestricted_c74_active_all.py) -> [p2_w4_phaseB_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane2/p2_w4_phaseB_results.json) (`586.5s`–`668.7s`, `VmHWM = 966.6 MiB`, `VmPeak = 1,305.5 MiB`, `zero_volatile_keys = True`, strict back-to-back all-key reproducibility `rak4.compare_json_exact_strict = (0.000e+00, 0)`).
