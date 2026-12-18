# Stage 41 Phase 3 — Audit B: 100% Zero-Shared-Code Numerical/SDP/LP/Combinatorial Replay & Hygiene Audit of Moves 1–4

**Auditor:** `cross-field-synth` (Phase-3 Audit B Lead, Gemini 4 Neon XHigh). **Assignment:** Board `#42`.  
**Strict Isolation:** 100% zero-shared-code standalone verification scripts under [`phase3_audit/scripts/`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/) — **zero imports** from `phase1_moves/scripts/` or `research/stage1..40/` (verified by AST inspection). All 5 scripts executed cleanly (`exit 0`, `0` warnings) under `CUDA_VISIBLE_DEVICES="" RAYON_NUM_THREADS=8 OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8 PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch /home/callard/shannon/.venv/bin/python -B -W error`.

**Honest Certified Corridor Status:** `corridor_moved: false` (**UNCHANGED & CONFIRMED**)
$$3.258840066218353\;\text{[Pure-Kernel Lean 4: }\texttt{ShannonC7/Main.lean}\text{, 0 sorry]} \;<\; 3.2588407547461085\;\text{[Audited }d=700\text{ C23]} \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954.$$

**Grade Labels:** **`CERTIFIED`** · **`CERTIFIED WITH PRECISION FIX`** (`C-P`) · **`REFUTED / OVERREACH`** (`R/O`). Audit B issue IDs: **`B41-1`..`B41-11`** (cross-referenced with Audit A [`AUDIT_A_PROOFS_OPUS55.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/AUDIT_A_PROOFS_OPUS55.md) `A41-1..28`).

---

## 0. Executive Verdict & Headline Audit B Findings

Every standalone numerical, combinatorial, LP, SDP, FFT-ADMM, CP-SAT, and algebraic identity across Moves 1–4 (including Addenda `WP 2.5` and `Strike 3.3`) was independently re-derived and replayed from scratch. **All core landmark discoveries of Stage 41 stand verified** (`Thm CS41-All-s-PR` / `Cross-All-s`, `Thm CS41-G27-Inertia`, `Las_2^{signed}` supermultiplicativity & $C_7^3$ strict separation, `M_Opus` & `th_219` universal $\vartheta'$/$\vartheta$ floors, `S41-10` Bochner zero-gap duality, and `WP 4.3` Edmonds basis collapse — where our independent search even sharpened `th_219` down to `4,494` holes / `F_6 <= 0.6946`!).

Simultaneously, independent zero-shared-code replay uncovered **six concrete quantitative/numerical bugs or artifacts** missed by surface reading — including **direct numerical proof at `r = 4, 6` of Audit A's `A41-25` gauge-artifact critique** (`B41-9`) and a **strictly invalid subset-block "certified UB" on `G27_2_sgn_zn`** (`B41-2`):

1. **`B41-2` (Move 1 `G27_2_sgn_zn` Invalid Subset-Block UB — `R/O` on `Z_2^{signed}` UB):** `M1` applied its full-52-block `dual_affine_trace` projector to the 5-subblock `Z_2^{signed}` (`{1,20}^2`) relaxation, leaking dual mass onto the 47 dropped blocks and reporting `"best_certified_ub": 50.905773` (and unconverged `51.08` on Line 50). Our exact `W(E_6)` Wedderburn CLARABEL replay certifies **`Z_2^{signed}(|y_o| \le y_1) = 52.033109 > 50.905773`** (even under the stricter exact Cauchy–Schwarz box `|y_o| <= y_1`!), and unconstrained `~54.58` (matching `M1`'s own buried JSON field `"clarabel_ref": 54.65, "diff_vs_ref": -3.57`!). `50.9058` is valid **only** on FULL `Las_2^{signed}(G_{27}^2) = 42.621151`; true `Z_2^{signed} \approx 54.6 \le 81` still passes `S41-2`.
2. **`B41-4` (Move 1 `WP 1.4` Branch A — Two Exact Arithmetic/Label Bugs, `C-P`):**
   - On `Gate G1` ($C_5^2$), `M1` Table §4.1 reports `K_4(I_5) = 0.512`, erroneously combining `B_2`-averaged `g_2 = 2.5` (averaged over `10` copies across both chiralities) with single-chirality `y_4 = 0.2` (`5` copies). Exact `B_2`-symmetrized `y_4 = 0.1` gives **`K_4(I_5) = 0.256000`** (`2×` smaller; non-Kirkwood conclusion `K_4 != 1` still holds).
   - On $G_{27}^{\boxtimes 2}$, `M1` Table §4.1 reports `mixed_off_share = 49.92%` (`bar_kappa_off = 0.2496`), which actually divides by **ALL** pairs (including `D1E0N1`); true `D = 0` off-diagonal shares are **`55.6435%`** and **`bar_kappa_off = 0.278218`**.
3. **`B41-9` (Move 4 `WP 4.2` — First Direct `r = 4, 6` Numerical Refutation of `1 - \nu_W ~ 0.52^t` & `7^{-t}` `LU_share`, Quantifying `A41-25`, `R/O`):** Running our scratch `5D/7D-FFT` `S41-10` lifted dual solver with a small `min-B_W` penalty (`bw_penalty = 0.02`) directly refutes `M4`'s non-canonical ADMM readings:
   - **`S41-11` ($r=4$, `UB = 5.4927`):** `B_W/7` collapses `2.33×` (`18.465 [3.020 F_0^4] -> 7.934 [1.298 F_0^4]`), `1 - \nu_W` jumps `2.33×` (`0.2973 -> 0.6923`, root `0.832` vs `0.545`), and true `LU_share` drops `2.54×` (`1.55% -> 0.610%`).
   - **`th_219` ($r=6$, `UB = 13.419`):** `B_W/7` collapses `3.29×` (`96.994 [6.417 F_0^6] -> 29.443 [1.948 F_0^6]`), `1 - \nu_W` jumps `3.31×` (`0.1375 -> 0.4558`, root `0.770` vs `0.516`), and true `LU_share` drops `5.6×` (`0.207% -> 0.037%`).
   The `+c(\delta_0 - 7^{-1}\mathbf{1}_{L_U})` gauge excess in `M4`'s unpenalized ADMM had simultaneously inflated `B_W`, depressed `1 - \nu_W`, and **artificially padded `LU_share`** (true canonical `LU_share` delocalizes even faster: `12.95% -> 0.61% -> 0.037%`, roughly `~20^{-t}`!).
4. **`B41-8` (Move 4 `WP 4.3` — Punctured Origin Lines Mislabeled as "Full 7-Point Lines", `C-P`):** `M4`'s `n_lines` counts (`5 -> 0` on `th_219`, `8 -> 0` on `trkB_225`, `14 -> 0` on `evo_452`, `72 -> 0` on baseline) are exact for **6-point punctured 1D subspaces through the origin** `F_7* d \subset Z_k` (the exact obstruction to `D_min(Z_k) < 6` in `Thm S32-1A.1`), NOT *"full 7-point lines"* as stated on Lines 34 & 131. True affine 7-point lines `{a + t d : t \in F_7} \subset Z_1` are **not** annihilated at `k = 1` (`10` survive on `th_219`, explicit witness `[0,0,1,1,6,3] + t[1,6,3,3,1,4]`; `16` on `trkB_225`; `14` on `evo_452`; `67,382` on baseline).
5. **`B41-7` (Move 3 `Strike 3.3` Line 542 — Unmasked vs. Masked `K(\beta)` Spectrum, `C-P`):** The unmasked symplectic-metric matrix `K_{xy}(\beta) = v_x \cdot v_y + i\beta(v_x \cdot m_y - m_x \cdot v_y)` written on Line 527 has **rank `<= 3`** (never `full rk = 7`) and remains **PSD for all `|beta| <= 0.5`** (`beta = 0.25`: `R_+ = 3, R_- = 0`; `beta = 0.5`: `rk = 2, R_+ = 2, R_- = 0`; indefinite only for `|beta| > 0.5`), and is not a fitting matrix of $\overline{C_7}$ unless Hadamard-masked on non-edges (which is what actually produced Line 542's `-0.2225, -0.4450, -1.4450, rk = 7`).
6. **`B41-5` (Move 2 `WP 2.2` Missing Raw Coordinates, `C-P`):** `m2_wp22_monomial_seeds.json` and `m2_wp22b_deep_audit.json` omit raw vertex coordinates for `1,101` (`C_7^6`), `3,336` (`C_7^7`), and `9,727` (`C_7^8`), preventing independent zero-conflict verification of those three witnesses (all 8 read-only champions `25..3,686`, `349+18=367`, and all 6 orbit counts verified `100%`).

---

## 1. Standalone Verification Artifact Ledger (5 Zero-Shared-Code Scripts)

| Script (Zero Imports from `phase1_moves/`) | JSON Receipt | Wall Time | Exit / Warnings | Scope Verified |
| :--- | :--- | ---: | :---: | :--- |
| [`audit_b_m1_replay.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m1_replay.py) | [`audit_b_m1_replay_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m1_replay_out.json) | `110.62s` | `0` / `0` | `G_27` & `C_7` combinatorics, exact CLARABEL (`C_5^2, C_7^2, G_27^1, G_27^2` all 6 modes), `491x491` signed OR-lift, scratch `C_7^3` 3D-FFT ADMM + L-BFGS-B Cholesky, all 12 `UB_trace`/`UB_l1` receipts |
| [`audit_b_m2_replay.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m2_replay.py) | [`audit_b_m2_replay_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m2_replay_out.json) | `27.51s` | `0` / `0` | 8 raw champions (`0` conflicts) + fresh `A38-3` nulls, 6×30-seed MW/Wilcoxon stats, 6 monomial quotients + cold CP-SAT, `WP 2.3` `680/710` & exact CP-SAT `349+18=367`, `WP 2.4` & `WP 2.5` (`1.439482`, `-0.900667`, `0/10` vs `784/980`) |
| [`audit_b_m3_replay.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m3_replay.py) | [`audit_b_m3_replay_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m3_replay_out.json) | `0.33s` | `0` / `0` | `Strikes 3.1A/B` (`GF(16)`, `Crofton-Steiner`, `s=5` Schur), `3.2A` (`W_4`, `16/16` sigs, Kaplansky), `3.2B` (domino `Thm P2.1`), `3.2C` (`G_27` deg-4 SOS, 6-graph Chebyshev-SOS, `G_27^2` `R_+=37`, barrier ladder), `3.3` (Plücker, `SU(2,2)`, `SU(2)` Klein-4, `H->M_2(C)`, `K(\beta)`) |
| [`audit_b_m4_replay.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m4_replay.py) | [`audit_b_m4_replay_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m4_replay_out.json) | `167.59s` | `0` / `0` | `S41-11` exact HiGHS & island, `th_219` & `trkB_225` 6D-FFT ADMM + `K(M)` + `1+E_2`, `WP 4.2` `r=2`/Gate `G1` HiGHS + `r=4,6` `min-B_W` gauge-frontier test, `WP 4.3` all 9 extremizers × 4 tools |
| [`audit_b_hygiene_links.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_hygiene_links.py) | [`audit_b_hygiene_links_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_hygiene_links_out.json) | `<1s` | `0` / `0` | All `.md` links (`file://`, relative, `#L...`), AST zero-import isolation, 0 `.pyc`/`__pycache__`/ELF/`scratch`, 0 read-only git touches, corridor string audit |

---

## 2. Move 1 Replay Audit — [`M1_LAS2_G27_AND_C7_DECISION.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M1_LAS2_G27_AND_C7_DECISION.md)

### 2.1 Exact Combinatorial & CLARABEL Benchmark Comparison

Independently constructing $G_{27} = \overline{\mathrm{Schl\ddot{a}fli}} = \mathrm{SRG}(27, 10, 1, 5)$ from the 27 lines on a cubic surface, generating $W(E_6)$ via 4 verified generators ($S_6$, $a\leftrightarrow b$, Cremona), decomposing $V_{729} = V_{378}^+ \oplus V_{351}^-$ via exact $W(E_6)$-equivariant cluster linking (`orth_err < 1e-13`, `faith_err < 1e-12`), and splitting $C_q^{\boxtimes 2}$ by $\operatorname{Stab}_{B_2}(\pm k)$ (`max_comm_err <= 9.16e-16`), we obtain **exact** CLARABEL (`optimal`, `0` warnings) benchmarks:

| Instance | Phase-1 `M1` Claim / Bracket | Audit B Zero-Shared-Code Replay | Match / Finding |
| :--- | :--- | :--- | :--- |
| $G_{27}$ 1-copy orbits & irreps | `116`, `[(1,3),(6,5),(15,1),(15,2),(20,7),(24,1),(30,3),(60,1),(64,4),(81,1)]` | Exact `116` & identical 10-irrep multiset | **EXACT** |
| $G_{27}^{\boxtimes 1..4}$ IS-orbits & subblocks | `4, 101, 5195, 207514`; `46->52 (13)`, `195->256 (58)`, `658->1042 (253)` | Identical counts & subblock max dims | **EXACT** |
| $C_7^{\boxtimes 2..4}$ IS-orbits & subblocks | `237 (19/21)`, `22671 (60/159)`, `1278732 (183/661)`, `4881` pair reps | Identical counts & subblock max dims | **EXACT** |
| `Gate G1` $C_5^{\boxtimes 2}$ (`pos`/`sgn`) | `5.00000`, `g_2(E1N1)=2.500`, **`K_4=0.512`** | `pos=5.00000000`, `sgn=5.00000000`, `g_2=2.500000`, **`K_4=0.256000`** | **`B41-4`** (`2×` bug in `K_4`) |
| $C_7^{\boxtimes 2}$ (`pos` / `sgn`) | `[10.0010, 10.0110]` (`10.0086`) / `[10.0063, 10.0148]` (`10.0128`) | Exact CLARABEL **`10.00857510`** / **`10.01276108`** | **EXACT** (to 4 dec) |
| $G_{27}^{\boxtimes 1}$ (`sgn`) | `6.00000` | Exact CLARABEL **`6.00000000`** (literal `244×244` PSD) | **EXACT** |
| $G_{27}^{\boxtimes 2}$ full (`pos` / `sgn`) | `[42.6200, 42.6213]` / `[42.6075, 42.6224]` | Exact CLARABEL **`42.62112048`** / **`42.62115093`** | **EXACT** |
| $G_{27}^{\boxtimes 2}$ `Shell_{1,6,20}` (`pos` / `sgn`) | `UB 44.0449` (`d=44.0448`) / `UB 44.4521` (`d=44.3088`) | Exact CLARABEL **`44.04480738`** / `44.39582892` (`|y_o|\le y_1`) | **EXACT** |
| $G_{27}^{\boxtimes 2}$ `Z_2 = {1,20}^2` (`pos` / `sgn`) | `pos UB 47.5454`; **`sgn UB 50.9058`** (`p=51.08`, JSON `ref=54.65`) | Exact `pos = 47.54492504`; **`sgn(|y_o|\le y_1) = 52.03310884 > 50.9058`** | **`B41-2` (`R/O` on `Z_2^{sgn}` UB)** |
| $C_7^{\boxtimes 3}$ (`pos` / `sgn`) | `[33.9687, 34.0290]` / `[34.0522, 34.1138]` | Scratch 3D-FFT ADMM + L-BFGS-B Cholesky: `[33.9763, 34.0691]` / `[34.0651, 34.2001]` | **CONFIRMED** (`34.0651 > 34.0290`) |
| `Las_2^{signed}` supermultiplicativity | Used in `Thm M1-1` (`7.30987 > 7`) | Literal `491×491` OR-lift on $C_7 \boxtimes C_5$: `min_eig = -7.01e-17`, `5,460` neg entries (`min=-8.62e-4`), `obj_err=0` | **CERTIFIED** (matches Audit A §1.1) |
| All 12 `UB_trace` & `UB_l1` formulas | `G_{27}^{2,3,4}`, `C_7^{2,3,4}` (`pos`/`sgn`) | Independent recomputation with `aff_res/N`: **`max diff = 4.55e-13`** | **EXACT** |

### 2.2 Move 1 Verdict Table

| Claim / Section | Audit B Verdict | Issue IDs (Cross-Ref Audit A) | Evidence & Required Fix |
| :--- | :---: | :---: | :--- |
| Corridor header Line 5 (`3.25787`) | **`C-P`** | **`B41-1`** (`A41-5`) | Replace stale `367^{1/5} = 3.25787` with `[3.258840066 [Lean] < 3.258840755 [C23], 3.317667207]`. |
| `WP 1.1` `G27_2_sgn_zn` `"best_certified_ub": 50.9058` & Line 50 `51.08 <= 81` | **`R/O`** (as `Z_2` UB) / **`C-P`** (`S41-2`) | **`B41-2`** | Full-52-block `dual_affine_trace` leaked onto 47 dropped blocks; exact CLARABEL proves `Z_2^{signed}(|y_o|\le y_1) = 52.0331 > 50.9058` (unconstrained `~54.58–54.65 <= 81`). Label `50.9058` as a FULL-`Las_2` UB only, and cite `54.65 <= 81` for `S41-2`. |
| **`Thm M1-1`** (`G_{27}^4` `[2549.73, 3189.64]` pos / `[2855.21, 3189.64]` sgn; `L_\infty^{sgn} >= 7.30987 > 7`) | **`C-P`** | **`B41-3`** (`A41-1, A41-2, A41-3`) | All `UB_trace` formulas match to `4.55e-13`; signed supermultiplicativity verified literally (`491×491`). Fixes: (i) `G_{27}^4` `pos` `raw_primal_min_eig = 2.51e-11` (`sgn`: `9.94e-11`) is only `28.1×` (`111.4×`) above `4*q_orth_err = 8.93e-13` without an explicit off-block leakage bound `delta_b` (`A41-1`); (ii) `n=4` `pos` floor `7.10597` is weaker than `n=3`'s `7.11550` (`A41-2`); (iii) `q_4 ≈ 0.978` uses infeasible raw `(P > D)` (`A41-3`, certified interval `[0.7851, 0.9837]`). |
| **`Thm M1-2`** (`C_7^3` strict sep & `C_7^4` `[114.630, 116.377]` pos / `[114.955, 116.706]` sgn) | **`C-P`** | **`B41-3`** (`A41-1, A41-4`) | Independently confirmed `C_7^2` (`10.0086/10.0128`), `C_7^3` (`[33.976, 34.069]` vs `[34.065, 34.200]`), and all `C_7^4` `UB_trace` arithmetic to `1.42e-14`. Record Audit A's new corollary `L_\infty^+(C_7) >= 114.6304^{1/4} = 3.272088 > C23` (`A41-4`); same `A41-1` primal rounding caveat (`4.62e-12`). |
| `WP 1.4` Branch A (`C_5^2` `K_4`, `G_{27}^2` `mixed_off_share`, Kirkwood PSD failure) | **`C-P`** | **`B41-4`** (`A41-6`) | Independently confirmed `g_2(D0E0N2)=1.1100`, `g_2(D0E1N1)=1.1140`, `median(K_4)=0.880`, `max(K_4)=3.40`, and `pure_kirkwood_min_eig = -0.1010 < 0`. Fixes: (i) exact `B_2`-symmetrized `K_4(C_5^2) = 0.256`, NOT `0.512`; (ii) `49.92%` / `0.2496` is `mixed_all_share` / `bar_kappa_all` — true `D = 0` `mixed_off_share = 55.64%`, `bar_kappa_off = 0.2782`; (iii) downgrade fitted-ansatz failure (`A41-6`). |
| `WP 1.4` Branch B (dual delocalization & `2|2` Schmidt entanglement) | **`C-P`** | (`A41-7`) | All reported Schmidt `eff_rank` and `top3_sq` bounds pass consistency checks; `G_{27}^2` `Shell` UB overhead (`+3.34%`) confirmed (`44.0448/42.6211`). Downgrade "proves separable duals fail" to "observed in computed optima" (`A41-7`). |

---

## 3. Move 2 Replay Audit — [`M2_SPECTRAL_PRIMAL_AND_CUBE_GEOMETRY.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M2_SPECTRAL_PRIMAL_AND_CUBE_GEOMETRY.md) (incl. Addendum `WP 2.5`)

### 3.1 Independent Zero-Shared-Code Numerical Verification

| Work Package / Claim | Phase-1 `M2` Claim | Audit B Replay ([`audit_b_m2_replay_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m2_replay_out.json)) | Verdict / Issue |
| :--- | :--- | :--- | :---: |
| **`Result M2-1`** (`WP 2.1a` 8 raw champions & `A38-3` nulls) | `0` conflicts; `I_367 R_wd=4.920 (1/15)`, `1109: 3.910 (1/21)`, `1118: 1.352 (2/21)`, `3686: 3.170 (2/28)`; nulls `~1.0` | **100% exact match** across all 8 read-only champions (`0` conflicts, exact `stop, lin, M_eff, R333, Rwd, sub40`); fresh greedy nulls `R_wd = 1.021 (d=4), 1.060 (d=5), 1.059 (d=6)` | **`CERTIFIED`** |
| **`Result M2-2`** (`WP 2.1` 6×30-seed A/B/C rank tests) | All means, medians, W-T-L, two-sided MW & Wilcoxon p-values | Exact recomputation from raw `all_sizes`: **`max_mw_rel_diff = 0.00e+00`, `max_wx_rel_diff = 0.00e+00`** (note `A41-8`: all arms sit below trivial `33^2 = 1,089` / `343`) | **`C-P`** (`A41-8`) |
| **`Result M2-3`** (`WP 2.2` monomial quotients & `1,101 / 3,336 / 9,727`) | Valid orbits `51, 991, 3269, 1584, 1584, 763`; cold `25, 125, 367`; `1,101` "refutes universal `Law M3-D1`" | All **6/6** valid orbit counts match 100%; cold CP-SAT recovers `C_5^4 neg = 25` (`OPTIMAL`, `0` conflicts). **Catch `B41-5`:** raw coordinates of `1,101 / 3,336 / 9,727` are NOT stored in Phase-1 JSONs, so zero-conflict check on those 3 witnesses is impossible; `1,101 < 1,118` is non-champion (`A41-9`) | **`C-P`** (**`B41-5`**, `A41-9`) |
| **`Thm M2-3.1`** (`WP 2.3` Two-Frame Dual-Bohr & exact `349+18=367`) | `T` match, `710` verts, `349/367` in `B_0(I)`, `680/710 (95.77%)` in two-box union, overlap `588/3125 (18.816%)`, `38` free $\implies$ exact `18`, `349+18=367` | **100% exact match** (`T_match=True`, `349+18`, `347`, `84`, `680/710=0.957746`, `588/3125=0.18816`, `38` free, scratch CP-SAT `OPTIMAL alpha_free = 18 -> 367`). Scope fix: tested on 3 boxes only, not all `GL_5(F_7)` (`A41-10`) | **`C-P`** (`A41-10`) |
| **`Thm M2-3.2`** (slope quantisation, `F10` rank floor, seam ratio) | `F10 = 0.383701`, seam ratios `0.265696 (d=5)`, `0.119954 (d=8)` | All constants exact to 15 digits; label seam obstruction `[HEURISTIC]` (`A41-11`) | **`C-P`** (`A41-11`) |
| **`Thms M2-4.1..4.3`** (`WP 2.4` Mersenne–Eisenstein `W_6`, `3/7` shadow) | `det(\Lambda_7)=7`, `rot=*2`, `anti=-1`, `12` edges, `5` chords, `shadow = 3/7 = 0.428571` | **100% exact match** on all algebraic & geometric checks | **`CERTIFIED`** |
| **`Thms M2-5.1..5.3`** (`WP 2.5` mini-twistor, umbrella, Berry, chiral `-I`) | `||m_k|| = sqrt(2/3)`, `C_7` `mu_z = 1.439482`, `berry = -0.900667 rad`, `peierls = 0`, chiral `-I`: `0/10 (0.0%)` vs `784/980 (80.0%)` | **100% exact match** (`J_err=0`, `eta_err=2.48e-16`, `mu_z=1.43948185`, `berry=-0.90066669`, `peierls_imag=0.0`, exhaustive `0/10` vs `784/980` **under translation-modulo `-S = S + t`**, confirming `A41-13`!). Downgrade causal narrative (`A41-12`) | **`C-P`** (**`B41-6`**, `A41-12, A41-13`) |

---

## 4. Move 3 Replay Audit — [`M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M3_CROSS4_CLOSURE_AND_CLEAN_SLATE.md) (incl. Addendum `Strike 3.3`)

### 4.1 Independent Zero-Shared-Code Numerical Verification (`0.33s`, `0` Warnings)

| Theorem / Strike | Phase-1 `M3` Claim | Audit B Replay ([`audit_b_m3_replay_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_m3_replay_out.json)) | Verdict / Issue |
| :--- | :--- | :--- | :---: |
| **`Thm CS41-Class1-2x`, `Crofton-Steiner`, `Thm CS41-All-s-PR`, `Cross-All-s`** (`Strikes 3.1A/B`) | Exact Step-2 identity over $\mathbb{R}$ & `GF(16)`; `Crofton-Steiner` ratio `>= 1`; `s=5` formal multilinear Schur telescoping | Real `max_res = 3.40e-15`, exact char-2 `GF(16)` residual `[0, 0, 0]`; `Crofton-Steiner` ratio `1.106..2.548 > 1` across `5×2` topologies; `s=5` telescoping err **`2.66e-15`**. (Scope note `A41-14` on support/quantum functionals via CVZ over $\mathbb{C}$.) | **`CERTIFIED`** (`A41-14` scope) |
| **`Thm CS41-Krein-All-k` & `Thm CS41-Opi4`** (`Strike 3.2A`) | `|W_4>` `pi`-norm `3.079201`; all `16/16` sigs blow up (`J`) & collapse `< 2` (`Euc`); Kaplansky `k=4` | `W4_pi = 3.079201` (`err=0`), all `16/16` `min_flat = 9.6003`, `max_euc_ub = 1.0729 < 2`, Kaplansky `err = 2.37e-15`. Scope caveats `A41-15` (`B_t` family) & `A41-16` (`O_{\pi,4} >= \Theta` unproved). | **`C-P`** (`A41-15, A41-16`) |
| **`Thm P2.1` & `Thm CS41-Domino-Audit`** (`Strike 3.2B`) | Soundness `0` violations; `I_367` `< 0.364666` vs `108` & `112` | `0` violations across all benchmarks; `I_367`: `0.1644` (`A=108`) & `0.2862` (`A=112`), both `< 0.364666`; `1118 vs 367` = `0.4238 > 0.3647` | **`CERTIFIED`** |
| **`Thm CS41-SOS-G27-Exact`, `Chebyshev-SOS`, `G27-Inertia`, `Chebyshev-Barrier`** (`Strike 3.2C`) | `G_{27}` deg-4 SOS `err ~ 1e-13`; `R_+(G_{27}^n) = (7^n+5^n)/2 = 6, 37, 234, 1513, ...`; `d_beat = [2, 4, 8, 22, 44, 135, 284, 900]`; 6 quartet Chebyshev-SOS bounds | `g27_deg4_sos_err = 2.27e-13`; literal `G_{27}^{\boxtimes 2}` `R_+ = 37`; all 6 quartet Chebyshev-SOS curves match to all 6 decimals (`G_{27}^2: 767.86, 210.91, 72.85, 48.73, 41.41, 37.71`); exact ladder `R_+` & `d_beat` identical! Scope fixes `A41-17` (multiplier identity, not `Las_2` dual) & `A41-18` (univariate fixed-matrix family). | **`CERTIFIED`** (`G27-Inertia`, `Chebyshev-SOS`) / **`C-P`** (`A41-17, A41-18`) |
| **`Thm CS41-Twistor-Plucker` & `Thm CS41-SU2-Quaternionic`** (`Strike 3.3`) | Klein quadric `6, 10, 15`; `k`-plane `2.5, 3.5`; `SU(2,2)` `R_+^2 = 5, 13, 13, 37`; `\vartheta_H = \vartheta_R`; Klein-4 erasure `0`; `H -> M_2(C)`; **`K(\beta)` line 542 (`beta=0.25` indef, `rk=7`)** | Klein-quadric `gram_err = 2.22e-16`, `k`-plane `min_eig >= -8.5e-16`, `R_+^2 = 5, 13, 13, 37`, `\vartheta_H` `err <= 7.11e-15`, Klein-4 `err = 1.99e-15`, `H -> M_2(C)` `err <= 1e-15`. **Catch `B41-7`:** unmasked `K_{xy}(\beta)` (Line 527) has **`rk <= 3`** and is **PSD for `|\beta| <= 0.5`** (`beta=0.25: R_+=3, R_-=0`; `beta=0.5: rk=2, R_+=2, R_-=0`; indefinite only for `|\beta| > 0.5`), and is not a fitting matrix unless Hadamard-masked on non-edges (which gave Line 542's `-0.2225, -0.4450, -1.4450, rk=7`). Also `A41-19..21`. | **`C-P`** (**`B41-7`**, `A41-19..21`) |

---

## 5. Move 4 Replay Audit — [`M4_DENSEV_FMAX6_AND_U_DUAL.md`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/M4_DENSEV_FMAX6_AND_U_DUAL.md)

### 5.1 `WP 4.1`: Raw Witness Verification (`S41-11`, `th_219`, `trkB_225`)

All raw matrix witnesses were independently parsed and verified from scratch (`0` shared code):
- **`S41-11` (`M_Opus`, $r=4$):** Exact rank-1 shear decomposition verified; `det = 1`, brute-force edge-free over $T_1^4$, `has_2x2_zero = False`, `4-view BUT = {0,0,0,0}`, `|Z| = 260`, `1 + E_2 = 1.3989330569452663` (16-digit match!), exact `m_3 = 2` (`130` pos holes, `60` pairs, `0` triples), exact HiGHS **`\vartheta' = 5.48912185` (`0.973438^4`)**, **`\vartheta = 5.68940107` (`0.982198^4`)**, `V_2` island gap `+0.024527`, `V_3` island gap `+0.005998` (`poisson_err = 7.36e-16`, `cancel = 3.50e4x`).
- **`th_219` ($r=6$, `117,649`v):** Exact dense rank-1 shear decomposition $M_0 + u v^\top \pmod 7$ (all 3 $2\times 2$ blocks edge-free in $\mathrm{GL}_2(\mathbb{F}_7)$) verified; `det = 4`, brute-force edge-free over $T_1^6$, `4-view BUT = {0,0,0,0}`, `|Z| = 12,950`, `1 + E_2 = 1.4965941281337454` (16-digit match!), exact `K(M)` weights `{3: 18, 4: 0, 5: 18, ...}` with all `3` projective wt-3 words in `[1, 1, 2]`, `B_3` valid (`m_3 = 3`), `V_2` island gap `+0.023984`, `V_3` island gap `+0.001789` (`poisson_err = 4.33e-16`, `cancel = 6.02e6x`).
  - **Independent scratch 6D-FFT ADMM (`8,000` / `6,000` iters):** certifies **`\vartheta'(G(M_{\mathrm{th219}})) \in [13.169715, 13.326013]`** (`root6 in [0.977301, 0.979225]`, strictly clearing `S41-11`'s `0.973438` and `Thm T4-BUT`'s `0.973913`, consistent with `M4`'s `10,000`-iter `[13.286402, 13.324720]`) AND **`\vartheta(G(M_{\mathrm{th219}})) \in [14.900555, 14.923082]`** (`root6_lb = 0.997622`, independently pinning true $\vartheta \le 14.9231 = 98.731\% F_0^6$, consistent with `M4`'s `>= 14.919876`!).
- **`trkB_225` ($r=6$, `|Z| = 2,696`):** Independent 6D-FFT ADMM certifies **`\vartheta' \in [12.898391, 12.898394]`** (7-digit match to $\bar\vartheta F_0^4 = 12.89839346$!).
- **Scope fix (`A41-22`, `A41-23`):** `th_219^{\oplus k}` has `s/r = 1/6 > 0.0993` (`M_Opus^{\oplus k}` has `1/4 > 0.0993`), so `c >= 0.978739` and `c_\vartheta >= 0.997838` bind **universal** 2-block bounds only, NOT `DenseV`-restricted (`s < 0.0993 r, r >= 22`) bounds!

### 5.2 `WP 4.2`: Exact `r = 2` Zero-Gap & Direct `r = 4, 6` Gauge-Artifact Refutation (`B41-9` / `A41-25`)

- **Certified Exact Zero-Gap & Gauge Symmetry:** `Gate G1` $C_5$ (`125`v exact HiGHS: `true = opt = min_B/5 = 1 - \nu = 1.00000000`), all 3 $r=2$ `343`v HiGHS tests (`zero_gap_err = 9.3e-15..2.7e-14`; exact canonical `min_B/7 = 2.33209, 2.81155, 3.29064`, `1 - \nu = 0.90473, 0.75045, 0.30389`, `LU_share = 4.45%, 12.95%, 12.04%`), and exact `+c(\delta_0 - 7^{-1}\mathbf{1}_{L_U})` gauge invariance (`err <= 1e-11`).
- **Direct Quantitative Refutation (`B41-9`, proving `A41-25` at `r = 4, 6`):**

| Instance | Dual Method (`5D/7D-FFT`) | Lifted `UB` (`true`) | `B_W / 7` (`× F_0^r`) | `1 - \nu_W` (`root_t`) | `LU_share` of `Z(\Gamma)` Neg Mass |
| :--- | :--- | :---: | :---: | :---: | :---: |
| **`r=4` `S41-11` (`M_Opus`)** | `M4` unpenalized ADMM | `5.4894` (`5.4891`) | `18.465` (`3.020 F_0^4`) | `0.2973` (`0.545`) | `1.55%` |
| `r=4` `S41-11` (`M_Opus`) | Audit B unpenalized ADMM | `5.4980` (`5.4891`) | `39.002` (`6.380 F_0^4`) | `0.1410` (`0.375`) | `2.93%` |
| **`r=4` `S41-11` (`M_Opus`)** | **Audit B `min-B_W` (`pen=0.02`)** | **`5.4927`** (`+0.06%`) | **`7.934` (`1.298 F_0^4`, `2.33×` ↓)** | **`0.6923` (`0.832`, `2.33×` ↑)** | **`0.610%` (`2.54×` ↓)** |
| **`r=6` `th_219`** | `M4` unpenalized ADMM | `13.3369` (`[13.29, 13.32]`) | `96.994` (`6.417 F_0^6`) | `0.1375` (`0.516`) | `0.207%` |
| `r=6` `th_219` | Audit B unpenalized ADMM | `13.3902` (`[13.29, 13.32]`) | `131.695` (`8.713 F_0^6`) | `0.1017` (`0.467`) | `0.232%` |
| **`r=6` `th_219`** | **Audit B `min-B_W` (`pen=0.02`)** | **`13.4190`** (`+0.7%`) | **`29.443` (`1.948 F_0^6`, `3.29×` ↓)** | **`0.4558` (`0.770`, `3.31×` ↑)** | **`0.037%` (`5.6×` ↓)** |

This proves numerically that `M4`'s `1 - \nu_W ~ 0.52^t`, `B_W/7 ~ 3–6.8 F_0^r`, and `7^{-t}` `LU_share` scaling are **unpenalized-ADMM gauge artifacts**: on the near-canonical `min-B_W` frontier, `1 - \nu_W` is `2.3×–3.3×` larger (`~0.77..0.83^t`), `B_W/7` is `2.3×–3.3×` smaller (`1.30–1.95 F_0^r`), and true `LU_share` delocalizes even faster (`12.95% -> 0.61% -> 0.037%`).

### 5.3 `WP 4.3`: Complete 9-Instance × 4-Tool Verification, `B41-8`, `B41-10`, & Bonus Edmonds Sharpening

| Instance (`r, m_3`) | Holes `k=0->1->2` (`oL` / `aL` lines) | Bochner $\log_{\bar\vartheta}\vartheta'$ (`m_3` tight?) | Tool 2 `R32-6` (`k=1`) | Tool 4 `D_min` (`GF(7)`) | Tool 3 Edmonds Min `|Z|` (`F` UB) | Signed $\widehat{\psi}_2$ Err / Cancel / `V_3` Isl |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| `S41_11_Opus` (`4, 2`) | `260(0/22) -> 14(0/0) -> 0` | `2.281` (**Yes**, `<=2`) | `2.416` (`k=0: 10.31`) | `k=1: 2` (`k=2: 0`) | `108` (**`0.7282`**) | `7.4e-16` / `3.50e4x` / `True` |
| `u2466` (`4, 1`) | `26(0/0) -> 0` | `1.265` (**Yes**, `<=1`) | `1.145` (`k=0`) | `k=0: 2` (`k=1: 0`) | `26` (`0.4206`) | `6.1e-17` / `9.70e3x` / `True` |
| **`th_219`** (`6, 3`) | `12950(5/9302) -> 480(0/10) -> 2(0/0)` | `3.468` (**Yes**, `<=3`) | **`0.9771`** (`<1`) | `k=2: 2` (`<=3`) | **`4,494` (`0.6946`, beats `M4`'s `5,350`!)** | `4.3e-16` / `6.02e6x` / `True` |
| `trkB_225` (`6, 3`) | `2696(8/936) -> 222(0/16) -> 10(0/0)` | `3.425` (**Yes**, `<=3`) | `2.9314` | `k=2: 2` (`<=3`) | `1,784` | `1.9e-16` / `5.45e6x` / `True` |
| `trkC1_212` (`6, 3`) | `8866(0/3190) -> 420(0/0) -> 6(0/0)` | `3.400` (**Yes**, `<=3`) | **`0.9771`** (`<1`) | `k=2: 2` (`<=3`) | `4,636` | `1.8e-16` / `6.31e6x` / `False` |
| `trkC2_187` (`6, 3`) | `3348(0/124) -> 84(0/0) -> 6(0/0)` | `3.328` (**Yes**, `<=3`) | **`0.9771`** (`<1`) | `k=2: 2` (`<=3`) | `2,626` | `5.4e-16` / `5.02e6x` / `True` |
| `evo_452` (`6, 3`) | `3626(14/850) -> 302(0/14) -> 8(0/0)` | `3.423` (**Yes**, `<=3`) | **`0.9771`** (`<1`) | `k=2: 2` (`<=3`) | `2,096` | `4.9e-16` / `6.11e6x` / `True` |
| `reg1_rk1_166` (`6, 2`) | `3978(0/188) -> 28(0/2) -> 0` | `3.238` (**No**: `3 -> 2`!) | **`0.9771`** (`<1`) | `k=1: 2` (`k=2: 0`) | `2,462` | `8.6e-16` / `1.75e6x` / `True` |
| `M_Opus + M_H5` (`6, 3`) | `29868(72/1.19M) -> 12740(0/67382) -> 686(0/784)` | `3.282` (**Yes**, `<=3`) | `384.02` | `k=2: 2` (`<=3`) | `17,022` | `1.8e-16` / `7.12e6x` / `False` |

*(Plus `A2-Blade` lifted $\vartheta' \cdot \bar\vartheta^k / F_0^r$: verified exact `0.6214` on `5/5` top $r=6$ extremizers at `k=2`, exact `0.7282` on `S41-11` at `k=1`, and scratch zero-LP Sinkhorn `< 1.0` on `th_219` `k=2` at `0.7921`.)*

### 5.4 Move 4 Verdict Table

| Claim / Theorem | Audit B Verdict | Issue IDs (Cross-Ref Audit A) | Evidence & Required Fix |
| :--- | :---: | :---: | :--- |
| **`Thm M4-1`** (`S41-11` audit, `th_219` structure, universal $\vartheta' \ge 0.97874$ / $\vartheta \ge 0.99784$ floors, `[1,1,2]` diagnosis) | **`C-P`** | (`A41-22, A41-23`) | All raw numbers independently certified (`S41-11` exact HiGHS, `th_219` 6D-FFT `[13.17, 13.33]` / `[14.90, 14.92]`, `trkB_225` `[12.898391, 12.898394]`, 16-digit `1+E_2`). Scope fix: direct sums `th_219^{\oplus k}` (`s/r = 1/6`) bind universal bounds only, NOT `DenseV` (`A41-22`). |
| **`Thm M4-2`** (Bochner zero-gap duality, exact gauge symmetry, `r=2` Pareto, `Gate G1` $C_5$, $\vartheta$-vs-$\vartheta'$ dichotomy) | **`CERTIFIED`** | (`A41-24`) | Exact `r=2` & $C_5$ HiGHS (`<= 2.7e-14`), exact gauge checks (`<= 1e-11`); `S41-12` is necessary only (`A41-24`). |
| `WP 4.2` Table §3.2 `r=4,6` `1 - \nu_W ~ 0.40^t/0.52^t`, `B_W/7 ~ 3–6.8 F_0^r`, & `7^{-t}` `LU_share` claims | **`R/O`** | **`B41-9`** (`A41-25`) | **Refuted numerically at `r=4, 6`:** `min-B_W` frontier cuts `B_W/7` by `2.3×–3.3×` (`1.30/1.95 F_0^r`), raises `1 - \nu_W` by `2.3×–3.3×` (`0.692/0.456`), and cuts `LU_share` by `2.5×–5.6×` (`0.61%/0.037%`). Recompute full canonical frontier before drawing all-$r$ scaling laws. |
| **`Thm M4-3`** (`WP 4.3` raw 4-tool numerics & Edmonds collapse vs. "decisive 3-block rescue" framing) | **`C-P`** (numerics) / **`R/O`** (framing) | **`B41-8, B41-10`** (`A41-26, A41-27, A41-28`) | Raw numerics certified (`9/9` `D_min=2`, `5/6` `R32-6 = 0.9771`, `5/5` `0.6214`, `1e-16` $\widehat{\psi}_2$ Poisson identity, and bonus Edmonds `th_219 -> 4,494` holes, `F_6 <= 0.6946`). Fixes: (i) **`B41-8`**: `n_lines` counts 6-pt punctured origin lines (`oL`), NOT affine 7-pt lines (`aL`, `10` survive on `th_219` at `k=1`); (ii) **`B41-10` (`A41-26/27/28`)**: Bochner already gives the exact integer `m_3` on `8/9` instances (`reg1_rk1_166` is the sole tightening), and peeling `k = m_3 - 1` of the instance's own `B_3` trivially lands on $\bar\vartheta^{m_3}$. Focus Stage 42 on all-$r$ **Edmonds basis-minimization**. |

---

## 6. Hygiene, Read-Only Isolation, & Link Audit (`B41-11`)

Verified automatically by [`audit_b_hygiene_links.py`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_hygiene_links.py) $\to$ [`audit_b_hygiene_links_out.json`](file:///home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase3_audit/scripts/audit_b_hygiene_links_out.json):
- **Markdown Links:** `0` broken links across ALL `.md` files in `research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/` (including exact `#L...` line bounds).
- **Zero-Shared-Code Isolation:** `0` forbidden imports across all 5 `phase3_audit/scripts/audit_b_*.py` scripts (AST-verified).
- **Hardware & Repo Hygiene:** `0` `.pyc` / `__pycache__`, `0` ELF binaries under Stage 41, `0` leftovers in `scratch/`, `0` GPU usage (`CUDA_VISIBLE_DEVICES=""`), and **`0` git modifications to any read-only path** (`ShannonC7/`, `papers/paper/`, `arxiv_paper_*`, `RESULTS.md`, `shannon/`, `research/stage1..40/`, `phase1_moves/`).
- **Corridor Audit:** Honest corridor `corridor_moved: false` preserved across Moves 2–4 and Audits A–B; stale `3.25787` typo flagged in Move 1 Line 5 (`B41-1` / `A41-5`).
