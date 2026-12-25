# Convocation 13 — Chair A1 Memo (Adversarial Red-Team Audit)

_Campaign:_ `research/08_open_exploration/2026-12-25_convocation13-closing-open-lemma-t41-bin/`  
_Chair:_ **A1 — Adversarial Red-Team Auditor** · _Date:_ 2026-12-25 · _Anchor:_ `origin/main` `65c6a1a9b` (post-Move 52)  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$ (`u_1 = 0.55495813`, `log-gap = 0.01789035`).  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.  
_Scope:_ Only `checks/a1_conv13_probes.py`, `checks/a1_conv13_probes.json`, and this memo written. Zero other files modified. Zero quit talk.

---

## §1. Executive Audit Summary

**Standalone Verification Probe Receipt:**  
- Script: [`checks/a1_conv13_probes.py`](../checks/a1_conv13_probes.py) · Output: [`checks/a1_conv13_probes.json`](../checks/a1_conv13_probes.json)
- Run command: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error .../checks/a1_conv13_probes.py`
- Result: **exit `0`, zero warnings (`-W error`), pure Python stdlib, `AST nodes = 16,400`, `0` violations** (checked operators, names, attributes, AND string constants), runtime **`2.00 s`** (single-threaded CPU).

**Biggest Real Discoveries (Verified Exact from First Principles):**
1. **`T1-B` `H^\perp` binary fluid (`49v`, `7 C_7`'s, `2`-regular) completely overturns `m52a`'s global-argmin claims on `C_7^{3..6}` at `s_0 <= 0.580`:** exact formula $\Psi((H^\perp)^m; s_0^{3m})^{1/(3m)} = (49/(1+2s_0^3))^{1/3}$, $\bar\mu = 2s_0^3/(1+2s_0^3)$ (`formula_err = 0.0`), crossover vs `C23` at `s_* = 0.59241161` (`mu = 0.293693`). Strictly beats `m52a` on **all `18/18` `(n, k)` points** at `s_0 = 0.580` (eliminating `I_367+15`'s `mu = 0.0204` snap on `C_7^5 k=5` with `3.26347 > 3.26228`, `mu = 0.3832`, and beating `C_7^6 k=6` by `+0.01516`). Survived exhaustive `codim=1` scan on `C_7^{3..5}`, `40` coset-shift nonlinear perturbations, and `21`-seed 1-flip descent on `C_7^3(0.580)`. **Crucial quantifier check:** `H^\perp` is a **lower** bound on $\Theta^{\mathrm{bin}}(s_0)$, **not** an upper bound on $\Theta(C_7)$; `M-T4-1a-BIN` itself stays proved and valid.
2. **`T2-2` `r_1^{\otimes n}` adversarial counter-model + `T2-4` / `T2-SLICE-m` slice floors + `T1-E` `R_I` reduction + `M-T4-13B` adaptive path & `H_2` slice floor:** Collectively pin down why pure Parseval / hypercontractivity / product-or-non-product shift-only arguments hit a wall (binary integrality $\mathbf{1}_I \in \{0,1\}^{7^n}$ is mathematically indispensable), while cleanly killing `I_k \times \mathbb{Z}_7^{n-k}` and `q_1^{\otimes n}` and reducing $\Theta(C_7) < \vartheta(C_7)$ cleanly to proving $\mu_*^{\mathrm{bin}}(C_7; \varepsilon_0) \ge c > 0$ (or multi-vertex $s_0 > u_1$ rigidity).
3. **`T3` `17-B3` `S_x^{(2m)}` and bimodal-`D` kills:** Explicitly constructed `S_x^{(2m)}` (pairwise `dist_inf == 2` verified for `m = 1..4`, closed form for `m = 1..20`) kills every 1-point `T4-1-BIN` route (`1 - P_x(u_1) = u_1^{2m}/A_2`, `P_x(0.58) -> 1.086932`), and `P_J(s) = 1 + (s/s_0)^n` kills every non-telescoping single-shot `I + T` replacement.

**Biggest Real Bugs, Errata, & Kills Caught:**
1. **`PROOF_NOTE_BIN_T41.md` §3 L53 literal target is mathematically impossible (`KILLED`):** Verified verbatim; $\Psi(J; \gamma_k(s_0)) \le \vartheta_7^n$ holds unconditionally (`8/8` on `m52b_out.json`), so $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0))/|I_n|) \le \varepsilon_n \to 0$ for every $T \subseteq \{0,1\}^n$ and every $s_0 \ge u_1$.
2. **`m52b_binary_inflation_wick.py` L269 `is_b0` bug (`T2-1` confirmed verbatim):** L269 reads `if (xi != 0 && xi != 1 && xi != 6) is_b0 = 0;`, coding $S_1 = \{0,\pm 1\}^n$ instead of $B_0^{\mathrm{Lov}} = \{0,\pm 1,\pm 2\}^n$. Thus `m52b`'s `doth` is strictly positive $S_2$ (`72.7%–90.9%` of `E_{u_1}(B_0 \ {0})`), **not** "negative-sign mixed modes".
3. **`m52a` missed `KF_chiral × V_1` on `7/9` points of `C_5^5_KFchx2_defect` (`T3` confirmed):** Exact `0.04*(1+2s)/5` beats `m52a` on `s = 0.620..0.700` (`0.018400` vs `0.019055` at `s = 0.650`), shifting grid `s_c_bin: 0.700 -> 0.750` and `kappa_bin: 3.67324 -> 5.91395`.
4. **Canonical `I_10` non-uniqueness (`A1` catch reconciling `T3` vs `T4`):** `C_7^2` has **`3` distinct canonical orbits** of `I_10`! `orbit_0` (`m52b` DFS) reproduces `T4` (`T_odd = T_even = 1.011184 > T_all = 1.010908` at `k=2@0.58`, while `T_all = 1.033459` wins at `k=1`); `orbit_2` reproduces `T3` (`T_even = 1.035310 > T_all = 1.029180` at `k=1`, `1.015950 > 1.006629` at `k=2`); `orbit_1` has **non-parity** winner `{(0,0),(0,1)}` (`1.044620@k1, 1.022579@k2, 1.002004@k2,0.60`). Moreover, on **`C_7^{3..5}`**, `T_even` and `T_odd` **fail to beat `max(T_all, T_right)` everywhere tested at `s_0 = 0.580`** (`WOUNDED`!).
5. **`M-T4-13C` sub-cube carving `C_7^3` warning (`A1` live probe, `WOUNDED`):** On `C_7^2` (`orbit_0`, `S_40`), `1`-flip search beats `T4`'s `10.05941` via a **`1`-vertex halo `sz = 11`** (`s = 0.600: 10.32423`, `0.620: 10.28142`, `0.650: 10.21528`, `mu = 0.061..0.071`), not a bulk carved fluid; and on **`C_7^3` (`S_264 = I_33 + {0,1}^3`)**, carving beats `T_all` sharply (`1.01141` vs `0.97730` at `0.590`) **yet collapses to `I_33` (`gain = 1.00000`) at `s = 0.600` (`mu_R1k = 1.02444`) and stays strictly below `H^\perp` for all `s <= 0.590`!**
6. **Minor errata caught:** `T1-D.2` halo bound on `I_367` (`a_0 = 3`) is `440.07`, not `404.5` (`a_0 = 4` is `423.10`); `T3` `C_5` defect `n = 5` `B_half_defect_first` is `0.26492`, not `0.15219` (while `n = 11..420` match `T3` to 5 digits); `T3` summary sentence #3 wrote `382×7=2674` instead of `I_367×V_1=2569` (correct in `T3` §2.3); `T4` rounded `mu_2 R_1(0.62)^2` to `1.023` (exact `1.02400`).

**Verdict Tally (`K = 30`):**  
`SURVIVES (proved): 16` · `SURVIVES: 6` · `WOUNDED: 5` · `KILLED: 3` · **Sum: `16 + 6 + 5 + 3 = 30`.**

---

## §2. Complete Numbered Verdict Table (`#1..#30`)

| # | Source | Claim / Theorem / Erratum / Mechanism | Status | Audit Evidence & Key Caveat |
| :-: | :--- | :--- | :--- | :--- |
| 1 | `T1-B` | `H^\perp` binary fluid (`49v`, `7 C_7`, exact `(49/(1+2s_0^3))^{1/3}`, `s_* = 0.592412 > C23`) | `SURVIVES (proved)` | `formula_err = 0.0`; edges from `0` = `{(1,1,6),(6,6,1)}`; `mu(u_1) = 0.254749` (`2.0650×` flatter than `V^n`). **Lower bound on `Theta^{bin}`, NOT upper bound on `Theta(C_7)`.** |
| 2 | `T1-B` | `H^\perp × Z_7^r / (H^\perp)^2` overturns `m52a` on `C_7^{3..6}` at `s_0 = 0.580` (`18/18` pts) | `SURVIVES (proved)` | Beats `m52a` on all `18/18` `(n,k)` pts at `0.580` (eliminates `I_367+15` snap: `3.26347 > 3.26228`, `mu = 0.3832`; `C_7^6 k=6`: `+0.01516`). At `0.600`, `m52a` wins `C_7^{5,6}` (`0.600 > s_*`). |
| 3 | `T1-B` | `H^\perp` is exact `u_1`-tight in anisotropic `Cbar_7^3` | `SURVIVES (proved)` | `Psi = 9.392813 = vt(Cbar_7)^3`, `mu = 0.698583`. |
| 4 | `T1-C1` | Conjecture: linear `u_1`-tight `L <= F_7^n` has `bar_mu(u_1) >= 0.254749` | `SURVIVES` | Unproved conjecture. Survived exhaustive `codim=1` `n=3..5` (`8, 128, 1360` tight; mins `0.254749, 0.322574, 0.363269`), `40` coset-shifts & `21`-seed 1-flip on `C_7^3(0.580)`. Test `codim=2..4`, `n=4..10` on `wick`. |
| 5 | `T1-A` | Real-space `K_s` kernel identity & flat-spectrum damping autopsy of `I+{0,1}^n` | `SURVIVES (proved)` | `damp_ratio = [0.41543, 0.28883, 0.22027, 0.13546, 0.19709]` on `C_7^{2,3,4,5,8}`; `C_5` 1-axis exact `1.037855`. |
| 6 | `T1-A2` | Non-product parity shift `T_even/T_odd` `19.1957^k` `±3` Fourier boost as `C_7` gain engine | `WOUNDED` | `tan^2(3pi/7) = 19.195669` is exact, **but** beaten by `max(T_all, T_right)` on ALL tested `C_7^{3,4,5}` `(k, s_0=0.580)` points (`C_7^5 k=5: 0.96399 < 0.96438`). |
| 7 | `T1-C` | Discrete threshold KKT & strict separation gap `>= 1/Psi*` | `SURVIVES (proved)` | Exact 2-line `J \ {x}` / `J U {x}` proof; necessary condition only, does not close `T4-1-BIN` alone. |
| 8 | `T1-D.1/2` | `s_0/u_1` edge-amplification & `a_0`-truncated halo ceiling | `WOUNDED` | Inequalities valid, **but** arithmetic typo: `I_367` `a_0=3` bound is **`440.07`**, NOT `404.5` (`a_0=4` is `423.10`); `D.1` allows `P_bar = 0` when `eps_n n -> inf`. |
| 9 | `T1-D.3` | `S_\tau(I)` hole-independence ceiling | `SURVIVES` | Exact Markov + Lovász bound; properly self-disclosed as slack when `eps_n n -> inf` (random translate hits `S_\tau`). |
| 10 | `T1-E` | `mu_*^{bin}(C_7; eps_0) >= c > 0 => Theta(C_7) < vt_7` & rank-`M` Lovász isometry `R_I` | `SURVIVES (proved)` | 3-line reduction & `V_I^* V_I = P_I` exact; `T1-OSL-1/2` open; bare `Tr(R_{I+T}^2)` slack (`2.6541 <` random null `3.0635`). |
| 11 | `T2-1` | `m52b` L269 `is_b0` bug & true 6-class DFT split (`doth` is `S_2 > 0`, NOT negative mixed modes) | `SURVIVES (proved)` | Verified verbatim `m52b` L269; exact `< 1e-11` match to `m52b_out.json` on `C_7^{2..5}`; `S_2` share `72.7%->90.9%`, `\|dS2\|/dneg = 5.42->2.77`. |
| 12 | `T2-2` | `r_1^{\otimes n}` adversarial counter-model defeating ALL `T subset {0,1}^n` & `tau in Delta` at `s >= u_1^n` | `SURVIVES (proved)` | Exact `< 1e-12` for all `s in {u_1, 0.58, 0.65, 1.0}`, `dl in {0, 1}`; `H_2(q_1) = 1.01337 > ln(7/vt_7) = 0.74665`. |
| 13 | `T2-2` | Passive-shift monotonicity (`T_right` weakens as `s_0 > u_1`) & `T_{u_1}` BB failure | `SURVIVES (proved)` | `C_7^5 T_all` drops by `0.97738 ≈ e^{-0.023460}` per active coord; `1_{0,1}` BB ratio `1.4740 / 1.2367 = 1.1918 > 1` (`p = 1.4454`). |
| 14 | `T2-3 / T3-1` | Universal ceiling `Psi(J; gamma_k(s_0)) <= vt_7^n` (for all `J`, `s_0 >= u_1`, `k`) | `SURVIVES (proved)` | Entrywise `W_{s_0} >= W_{u_1}` + PSD `W_{u_1}`; verified `8/8` on `m52b_out.json`. |
| 15 | `T2-4 / SLICE-m` | Unconditional slice spectral floors (`0.09058` on `C_7`, kills `q_1^{\otimes n}`) | `SURVIVES (proved)` | Exact 1D `min = 0.09058` (`{0,2,4}`), `C_5 = 0.07639`, `m=1..3` RHS `[0.09575, 0.09148, 0.09632]`. Does NOT force joint `B_0^n \ {0}` mass (`T2-OPEN-1` open). |
| 16 | `T2-3 / T3-1` | `PROOF_NOTE_BIN_T41.md` §3 L53 literal target: `ln(Psi(I_n+T; gamma_k(s_0))/\|I_n\|)/n >= c > 0` | `KILLED` | Mathematically impossible for every `c > 0` by `#14` (bounded above by `eps_n -> 0`). |
| 17 | `T3-2` | Flat-spectrum non-product `I+T` ceiling (`W_s|_{\{0,1\}^n} > 0`) & real `C_7^{2..8}` `T_tot/DC_k > 1` | `SURVIVES (proved)` | All `C_7^{2..8}` `T_right` at `0.58^{n//2}` have `T_tot/DC_k in [1.00201, 1.04655] > 1`; `I_aneg/DC_k` tracks `-0.023738 * k`. |
| 18 | `T3` | `m52a` `C_5^5_KFchx2_defect` global-opt miss (`KF_chiral × V_1`, `7/9` pts) | `SURVIVES (proved)` | Direct check `1/psi(0.65) = 0.018400 < 0.019055`; beats `m52a` at `0.620..0.700`, ties at `0.750`; grid `kappa_bin: 3.67324 -> 5.91395`. |
| 19 | `T3 & T4` | `C_7^2 I_10` `T_even > T_all` (`T3`) and `T_odd > T_all` (`T4`) claims | `WOUNDED` | Both numbers match real orbits (`orbit_2` = `T3`, `orbit_0` = `T4`), **but** both missed that `C_7^2` has **`3` canonical `I_10` orbits**; `orbit_1` best is `{(0,0),(0,1)}`, NOT parity! |
| 20 | `T3` | `theta_V(s_0, eps_n)` explanation of `B_half = 0.1434/0.1445` & `C_5^{2k}×{0,2}^{m_n}` decay | `WOUNDED` | Law & `n=11..420` exact to 5 decimals; **two minor errors:** `n=5` `B_half_defect_first` is `0.26492` (not `0.15219`), and summary #3 wrote `382×7=2674` instead of `I_367×V_1=2569`. |
| 21 | `T3` | `17-B3` `S_x^{(2m)}` kill of all 1-point `T4-1-BIN` routes | `SURVIVES (proved)` | Explicit `dist_inf==2` verified `m=1..4`, closed form `m=1..20`: `P(1/2) < 5/6`, `1-P(u_1)=u_1^{2m}/A_2`, `P(A_2)^{1/2m} -> 2.246980`, `P(0.58) -> 1.086932`. |
| 22 | `T3` | Bimodal-`D` `P_J(s) = 1+(s/s_0)^n` kill of non-telescoping single-shot `I+T` replacements | `SURVIVES (proved)` | `bar_mu = 0.50` identically, yet actual rate = `0.00681` (`n=100`), `0.00139` (`n=500`) `<< 0.02159`. |
| 23 | `T1–T4` | Post-Move-51 `S4` verdict: zero active competitive `S4` target; 100% Move 53 to contradiction proof | `SURVIVES` | `Q_H` lifts `[3.17738, 3.20087, 3.12974, hypo 3.17652] << C23 = 3.25884`; narrow residuals noted, deferred. |
| 24 | `T4` | Self-Audits #2–#4 (`I_k×Z_7^{n-k}` counter-model, shrinking-window cancellation, 1-v insert-KKT collapse) | `SURVIVES` | Verified `I_2×Z_7^4 = 1211.52 > 1120` & `m52a C_7^6 k=4@0.60 = 1234.65 > 1188.75`. |
| 25 | `T4` | `M-T4-13A` (`F_I(z; u_1) <= 1`, `1-|I|/Psi >= sin^2(pi/7)(1-mu)`, BSG–PFR `NL-1/NL-2` split) | `SURVIVES` | Thms A1–A3 exact on all 6 test sets; `NL-1`/`NL-2` open; constant-`T` parity boost `WOUNDED` on `C_7^{3..5}`. |
| 26 | `T4` | `M-T4-13B` (adaptive stopping-time path + slice `H_2(p_j) >= ln vt_7`) | `SURVIVES (proved)` | Exact Danskin/concavity + `H_2` floor (`1.8326..1.9453 >= 1.1993` on `C_7^{2..5}`); kills `I_k×Z_7^{n-k}` (`mu=0.5260`) & defect dilution (`mu=0.5528`), **cannot** alone kill true `I_n` (`mu_j === 0`). |
| 27 | `T4` | `M-T4-13C` (sub-cube carving `J subset I_n+{0,1}^n` + FD susceptibility identity) | `WOUNDED` | Disjointness, `C_5` exact `1.00000`, `Cbar_7` `{0,1}` overlap domain boundary verified; **but** `C_7^2` (`orbit_0`) `s>=0.60` wins via `1`-vertex halo `sz=11` (`mu=0.061..0.071`), and `C_7^3 S_264` **collapses to `I_33` at `s=0.600` (`mu_R1k=1.0244`)** while staying `< H^\perp` for all `s<=0.590`. |
| 28 | `52-B` | Standalone bare `I + {0, 1}^n` (at `u_1` or product shifts at `s_0 > u_1`) closing `T4-1-BIN` | `KILLED` | Capped at `vt_7^n` at `u_1`, flat-spectrum `damp_ratio = 0.135..0.289`, loses at `s_0 > u_1`,universally defeated by `r_1^{\otimes n}`. |
| 29 | `52-A` | `m52a` global-argmin claims on `C_7^{3..6}@s_0<=0.580`, `C_5^5 kappa_bin=3.673`, & finite `B_half` separation | `KILLED` | Overturned `18/18` by `H^\perp` at `0.580`, `7/9` by `KF_chiral × V_1` on `C_5^5`, and `B_half` matches `theta_V` / `C_5^{2k}×{0,2}^{m_n}`. (`M-T4-1a-BIN` theorem itself stays `SURVIVES (proved)`!) |
| 30 | `T1–T4` | Consolidated Move 53 Zero-Matmul Suite (`M53-1..5`, `wick` 32c CPU, `AST = 0`) | `SURVIVES` | 100% contradiction proof, exact `7`-target calibration (`len(periods)==1` asserted on `KF_chiral` & `I_3^{ch}(f)`). |

**Status Tally Check:** `16` (`SURVIVES (proved)`) `+ 6` (`SURVIVES`) `+ 5` (`WOUNDED`) `+ 3` (`KILLED`) `= 30`. **Exact.**

---

## §3. Live Probe Receipts (Exact Values from `checks/a1_conv13_probes.json`)

### 3.1 Source-Code & `m52a` / `m52b` Audits
- **`m52b_binary_inflation_wick.py` L269 (verbatim):** `if (xi != 0 && xi != 1 && xi != 6) is_b0 = 0;`
- **`PROOF_NOTE_BIN_T41.md` §3 L53 (verbatim excerpt):** *"yields a **non-vanishing exponential inflation rate** $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0)) / |I_n|) \ge c > 0$"*
- **Exact `p = 1` period checks:** `KF_chiral` (`C_5^4`, `25v`): `periods = 1` · `I_3^{ch}(f)` (`C_5^6`, `125v`): `periods = 1` (all witnesses verified strongly independent).
- **`m52a` `C_5^5_KFchx2_defect` vs exact `KF_chiral × V_1` (`|J| = 125`, `m = 0.04(1+2s)/5`):** missed **`7/9`** grid points — `s=0.620: 0.017920 vs 0.018035`, `0.625: 0.018000 vs 0.018382`, `0.630: 0.018080 vs 0.018585`, `0.640: 0.018240 vs 0.018864`, `0.650: 0.018400 vs 0.019055`, `0.670: 0.018720 vs 0.019371`, `0.700: 0.019200 vs 0.019723`, tie at `0.750: 0.020000`, `1.000: m52a 0.020000 < 0.024000`. Direct `eval_subset_ws` check at `s = 0.650`: `1/psi = 0.018400` exact (`< 1e-12`). Exact grid `kappa_bin = (0.75 - u_1(C_5))/0.02231436 = 5.91395` (vs `m52a` `3.67324`).

### 3.2 `T1-B` `H^\perp` Binary Fluid & Nonlinear Stress Test
- **`H^\perp` edges from `(0,0,0)`:** `[[1, 1, 6], [6, 6, 1]]` (`49` vertices, `7 C_7`'s, `2`-regular, `formula_err = 0.0`).
- **Exact values:** `u_1: Psi = 36.517283, root = 3.317667, mu = 0.254749` (`V^n: 0.526048`, ratio `2.064962`) · `0.560: 3.309955 (0.259935)` · `0.570: 3.294461 (0.270279)` · `0.580: 35.246119, root = 3.278716 (0.280691)` · `0.600: 3.246517 (0.301676)` · `1.000: 16.333333, root = 2.537221 (0.666667)`.
- **Crossover vs `C23` (`3.2588407547461085`):** `s_* = 0.59241161`, `mu_* = 0.293693`.
- **Telescoping on `H^\perp` at `0.580`:** `LHS = 0.011810`, `RHS = 0.011741` (`99.41%` tight).
- **`H^\perp` on `Cbar_7^3`:** `Psi = 9.392813 == vt(Cbar_7)^3`, `mu = 0.698583`.
- **`H^\perp` vs `m52a` at `s_0 = 0.580` (`18/18` positive deltas):**
  - `C_7^3` (`k=1..3`): `+0.01030, +0.01616, +0.02668` (`k=3: 3.27872` vs `3.25204`).
  - `C_7^4` (`k=1..4`): `+0.00452, +0.00926, +0.01522, +0.01188` (`k=4: 3.26918` vs `3.25730`).
  - `C_7^5` (`k=1..5`): `+0.00178, +0.00434, +0.00840, +0.00442, +0.00120` (`k=5: 3.26347, mu=0.3832` vs `3.26228, sz=382, mu=0.0204`).
  - `C_7^6` (`k=1..6`): `+0.00133, +0.00336, +0.00699, +0.00988, +0.00923, +0.01516` (`k=6: 3.27872, psi=1242.2889, mu=0.2807` vs `3.26356, sz=2750, mu=0.1266`).
- **At `s_0 = 0.600` (`k=n`):** `C_7^3: +0.01959`, `C_7^4: +0.00629`, `C_7^5: -0.04064`, `C_7^6: -0.00493`.
- **Exhaustive `codim = 1` linear scan (`T1-C1`):** `C_7^3: 8 tight, min 0.25474932 ([1,2,3])` · `C_7^4: 128 tight, min 0.32257388 ([0,1,2,3])` · `C_7^5: 1360 tight, min 0.36326861 ([0,1,0,2,3])`.
- **Nonlinear `C_7^3` tests:** `40` random coset-shift perturbations → best `psi(0.58) = 35.246119`, best `u_1`-tight `mu = 0.25474932` (`sz = 49`). `21`-seed 1-flip descent at `0.580` → converged to exact `H^\perp` (`sz = 49, root = 3.27871574, mu = 0.28069146`).
- **`T1-A` / `D.2` / `E` constants:** `I_367` `k_c(0.580) = 3.87672`, `k_c(0.600) = 2.17531`; `halo_I367_a0_3 = 440.07`, `a0_4 = 423.10`; `Tr(R_{I+T}^2)`: `4*vt_7/5 = 2.6541`, `2+2u_1^2 = 2.6160`, `rand_null = 3.0635`.

### 3.3 `T2` 6-Class DFT, `r_1^{\otimes n}`, & Slice Floors (`< 1e-11` Match to `m52b_out.json`)
- **Constants:** `beta(0.580) = 0.02345996`, `beta(0.600) = 0.04180910`, `beta(1.000) = 0.35196403`, `tan^2(3pi/7) = 19.19566936`, `sin^2(pi/7) = 0.18825510`.
- **6-class DFT at `s_0 = 0.580, k = n//2, T_right`:**
  - `C_7^2`: `gain = 1.02735, T/DC = 1.04655, |dS2|/dneg = 5.4207, S2_share_u1 = 0.7270, q_B0n0 = 0.06746, E_u1_B0n0 = 0.09148, H2/n = 1.1894, slice_k = 1.6000, wt = [0.2286, 0.2476, 0.1313, 0.3926]`.
  - `C_7^3`: `gain = 1.04678, T/DC = 1.03262, |dS2|/dneg = 5.1501, S2_share_u1 = 0.8136, q_B0n0 = 0.06719, E_u1_B0n0 = 0.09632, H2/n = 1.1666, slice_k = 1.2424, wt = [0.1775, 0.2703, 0.2233, 0.3289]`.
  - `C_7^4`: `gain = 1.04309, T/DC = 1.02615, |dS2|/dneg = 3.2651, S2_share_u1 = 0.8226, q_B0n0 = 0.06617, E_u1_B0n0 = 0.10856, H2/n = 1.1797, slice_k = 1.1250, wt = [0.1607, 0.2769, 0.2556, 0.3069]`.
  - `C_7^5`: `gain = 1.04291, T/DC = 1.00201, |dS2|/dneg = 2.7675, S2_share_u1 = 0.9093, q_B0n0 = 0.05862, E_u1_B0n0 = 0.08693, H2/n = 1.1653, slice_k = 1.0229, wt = [0.1461, 0.2843, 0.2798, 0.2898]`.
  - `S_neg_even` is negligible (`M*E = 0.00000, 0.00000, 0.00009, 0.00009`).
- **`C_7^5` `T_all` DC-shift scaling (`k = 0..5 @ 0.580`):** `[1.08127, 1.05681, 1.03290, 1.00955, 0.98671, 0.96438]`, consecutive ratio **`0.97738`** (`±0.00001`). Unprinted `T_even@f58` confirmed: **`0.96399`** (`T_odd = 0.96399`, `T_all = 0.96438`, `T_wt2 = 0.96702`, `T_wt1 = 0.97379`).
- **`C_5` exact Fourier invariance (`I_5`, `p=1 KF_chiral`, `p=1 I_3^{ch}(f)`):** all have exact `avg_wt/n = [0.2, 0.4, 0.4]`, `avg_slice_k = 1.0`, `q_B0_non0 = 0.0`, while `H_2/n = 0.804719 -> 1.083404 -> 1.197142`.
- **`T2-2` / `T2-4`:** `r_1` exact identity `< 1e-12` at all `s, dl`; `H_2(q_1) = 1.01337 > 0.74665`; `BB`: `p = 1.4454, 1.4740 / 1.2367 = 1.1918 > 1`; 1D slice `C_7`: `{'[0]': 0.57143, '[0,2]': 0.25043, '[0,3]': 0.49215, '[0,2,4]': 0.09058}`; `C_5`: `{'[0]': 0.40000, '[0,2]': 0.07639}`; `T2-SLICE-m` RHS: `m1=0.09575, m2=0.09148, m3=0.09632`.

### 3.4 `T3` & `T4` Adversarial, Orbit, & Sub-Cube Carving Probes
- **`m52b` ceiling check:** `8/8` pass (`Psi(I+T; gamma_k(s_0)) <= vt_7^n`). `T_right T_tot/DC_k` on `C_7^{2..8}`: `[1.04655, 1.03262, 1.02615, 1.00201, 1.03300, 1.03481, 1.03565]`.
- **`C_7^2` canonical `I_10` orbits (`count = 3`, exhaustive `15` subsets `T subset {0,1}^2`):**
  - `orbit_0` (`m52b` DFS): `k1@0.58: all=1.033459 > even=1.031905 > odd=1.025281`; `k2@0.58: even=odd=1.011184 > all=1.010908`; `k2@0.60: best={00}` (`1.000000`).
  - `orbit_1`: `k1@0.58: {00,01}=1.044620 > all=1.040922`; `k2@0.58: {00,01}=1.022579 > all=1.018371`; `k2@0.60: {00,01}=1.002004 > 1.0`.
  - `orbit_2` (`T3` rep): `k1@0.58: even=1.035310 > all=1.029180`; `k2@0.58: even=1.015950 > all=1.006629`; `k2@0.60: best={00}` (`1.000000`).
- **Parity scaling on `C_7^{3..5}` at `s_0 = 0.580` (`T_all / T_right / T_even / T_odd`):**
  - `C_7^3 k=1`: `1.04970 / 1.04678 / 1.04692 / 1.04692` · `k=3`: `1.00356 / 1.00000 / 1.00307 / 1.00307`.
  - `C_7^4 k=2`: `1.04414 / 1.04309 / 1.04203 / 1.04368` · `k=4`: `0.99797 / 1.00000 / 0.99619 / 0.99802`.
  - `C_7^5 k=2`: `1.03290 / 1.04291 / 1.03235 / 1.03235` · `k=5`: `0.96438 / 1.00000 / 0.96399 / 0.96399`.
- **`C_5^{2k}×{0,2}^{m_n}` matched `s_0 = 0.645922` `B_half` (`code_first / defect_first`):** `n=5 (2,3): 0.16159 / 0.26492` · `n=11: 0.02992 / 0.11323` · `n=24: 0.01023 / 0.07103` · `n=57: 0.00504 / 0.04858` · `n=110: 0.00264 / 0.03622` · `n=420: 0.00068 / 0.01870`.
- **`17-B3` `S_x^{(2m)}`:** `m=1 (|S|=2): P(1/2)=0.75, 1-P(u_1)=0.137063, P(A_2)^{1/2}=2.701092, P(0.58)=0.916400` · `m=20 (|S|=21): P(1/2)=0.833333, 1-P(u_1)=0.000000 (exact u_1^{40}/A_2), P(A_2)^{1/40}=2.259413, P(0.58)=1.086932` (limit `1.086932`).
- **Bimodal-`D`:** `n=100: 0.006811`, `n=500: 0.001386` vs naive `0.021588`.
- **`S4` lifts:** `Q_H^2(21): 3.17738`, `Q_H×C_7^2(48): 3.20087`, `Q_H^3(84): 3.12974`, hypo `Q_H^3(96): 3.17652`.
- **`M-T4-13C` sub-cube carving (`C_7^2 orbit_0 S_40` vs `C_7^3 S_264`):**
  - `C_7^2 S_40`: `u_1: sz=27, psi=10.84998 (1.08500, mu=0.39992)` · `0.580: sz=25, psi=10.47997 (1.04800, mu=0.38629)` · `0.600: sz=11, psi=10.32423 (1.03242, mu=0.06143)` · `0.620: sz=11, psi=10.28142 (1.02814, mu=0.06533, mu_R1k=1.02400)` · `0.650: sz=11, psi=10.21528 (1.02153, mu=0.07134, mu_R1k=1.07959)` · `1.000: sz=10, psi=10.00000`.
  - `C_7^3 S_264`: `u_1: sz=195, psi=36.19726 (1.09689 > T_all 1.07354, < H^\perp 36.51728)` · `0.575: sz=154, psi=34.45619 (1.04413, mu_R1k=0.95617, < 35.50162)` · `0.580: sz=151, psi=34.14189 (1.03460 > T_all 1.00356, mu_R1k=0.96957, < 35.24612)` · `0.590: sz=142, psi=33.37663 (1.01141 > T_all 0.97730, mu_R1k=0.99676, < 34.73310)` · **`0.600: sz=33, psi=33.00000 (1.00000, mu_R1k=1.02444)`** · `0.620/0.650/1.000: sz=33, psi=33.00000`.
  - Controls: `C_5^2 I_5 S_20: gain=1.000000`, `p=1 KF_chiral S_400: gain=1.000000`, `C_5^3_def S_80@u_1: gain=1.115277 (sz=55, mu=0.442449)`. `Cbar_7 {0,1}` overlaps (`cbar7_01_overlaps = True`). `G_27` at `s=0.20`: `psi_V = 9.0, mu_V = 2/3, alpha = 6`.

---

## §4. Explicit Mandatory Overrides for Chair `A2`

Chair `A2` **MUST** enforce every item below verbatim in the reconciled Convocation 13 blueprint:

1. **Retire `PROOF_NOTE_BIN_T41.md` §3 L53's impossible target verbatim:** Never state $\frac{1}{n}\ln(\Psi(I_n + T; \gamma_k(s_0))/|I_n|) \ge c > 0$ as an open theorem target (`Psi <= vt_7^n` unconditionally kills it). State the non-circular contradiction target cleanly as proving $\bar\mu_{n,k}^{\mathrm{bin}}(s_0) \ge c > 0$ (or `>= c_0 - C eps_n`, or $\mu_*^{\mathrm{bin}}(C_7; \varepsilon_0) \ge c > 0$) on a positive fraction of `Argmin M_n^{bin}(\gamma_k(s_0))` with **true global `Argmin` telescoping** (not single-shot `I + T`, killed by bimodal-`D`!).
2. **Record the 2 verified Move 52 code/output errata prominently:**
   - `m52b` L269 `is_b0` checked `{0, 1, 6}` ($S_1$), NOT $B_0^{\mathrm{Lov}} = \{0, 1, 2, 5, 6\}$; `doth` is strictly positive $S_2$ (`72.7%–90.9%` of `E_{u_1}(B_0\0)`), never "negative-sign mixed modes".
   - `m52a` missed **`H^\perp × Z_7^r / (H^\perp)^2`** on `18/18` `(n, k)` points at `s_0 = 0.580` (overturning `I_367+15`'s `mu = 0.0204` snap on `C_7^5`) AND missed **`KF_chiral × V_1`** on `7/9` points of `C_5^5_KFchx2_defect` (shifting `s_c_bin: 0.700 -> 0.750`, `kappa_bin: 3.673 -> 5.914`). `M-T4-1a-BIN` remains **100% proved**, only `m52a`'s global-argmin claims & `B_half` separation claim are overturned.
3. **Enforce hard quantifier honesty on `H^\perp` and `M-T4-13B`:** `H^\perp` only lower-bounds $\Theta^{\mathrm{bin}}(s_0)$ (it does **not** prove $\Theta(C_7) < \vartheta(C_7)$); `M-T4-13B` only kills `I_k \times \mathbb{Z}_7^{n-k}` and defect dilution (it does **not** defeat a true $I_n$ where $\mu_j \equiv 0$). Do NOT claim `Open Lemma T4-1-BIN` is closed!
4. **Enforce the 4 minor errata corrections:** `T1-D.2` `I_367` `a_0=3` bound = `440.07` (not `404.5`); `T3` `C_5` defect `n=5` `B_half_defect_first` = `0.26492` (not `0.15219`); `I_367 × V_1` size = `2569` (not `2674`, which is `(I_367+15) × V_1`); `C_7^2` has **`3` canonical `I_10` orbits** (so never quote `T_even` or `T_odd` on `C_7^2` without specifying the orbit!).
5. **Enforce zero resurrection of §3 sealed items & full 7-target calibration:** Zero `17-B3` 1-point Galois norm, zero `m_n^{qc}`/`m_4^{qc}` (`52-C`), zero `S4-PIVOT-1/2`, zero standalone bare `I + {0, 1}^n`. Every Move 53 script must assert `len(periods) == 1` on `KF_chiral` and `I_3^{ch}(f)`, restrict `Cbar_7` carving away from `{0, 1}^n`, and verify `17-B3` `S_x^{(2m)}` immunity.
6. **Exact Move 53 Priority Order (100% contradiction proof, `wick` 32c CPU, `CUDA_VISIBLE_DEVICES=""`, strictly zero-matmul `AST = 0`):**
   - **P1 (`M53-1`, ~60–120s):** Seeded `M-T4-1a-BIN` re-benchmark (`H^\perp` + `KF_chiral × V_1` + `I_m × V^{n-m}` + 1-flip KKT descent) on `C_5^5`, `C_7^{3..6}` (`s_0 = 0.560..0.600`), **PLUS** exhaustive/guided GF(7) `codim = 1..4`, `n = 4..10` test of **`Conjecture T1-C1`** (`min mu(u_1) >= 0.254749`) and nonlinear `u_1`-face search in `C_7^{4..6}`.
   - **P2 (`M53-2`, ~60s):** Fixed 6-class radix-7 DFT of `I_n` (`C_7^{5..8}`) AND `J*` (`C_7^{5..7}`, `k = n-2..n`), matched-size random-set null for `I + {0,1}^n`, `L^2`-distance to `V_Q` (`M53-T2-C`), and `T1-C/D/E` (`P_x(u_1)`, `S_{0.5}(I)`, threshold-KKT escape from `I_n`).
   - **P3 (`M53-3`, ~3–10m):** Sparse `uint64`/1D-stencil sub-cube carving `J subset S_n = I_n + {0,1}^n` (`M-T4-13C`) on **`C_7^{5..8}`** at `s_0 in {0.575..0.620}`, checking **both** supercritical `mu_n R_1^k > 1.05` (with bulk `bar_mu >= 0.15`, filtering out `+O(1)` halos like `C_7^2 sz=11`!) **and** comparison vs `H^\perp × Z_7^r`! (Kill cleanly if `S_n` collapses to `I_n + O(1)`-halo past `mu_n R_1^k = 1.05`, matching `C_7^3 S_264` at `0.600`.)
   - **P4 (`M53-4`, ~30s):** Non-product `T subset {0,1}^n` (`uint64` ILS, Hamming/parity/code shifts, checking `T_tot/DC_k < 0.98` and `gain > 1`) + `D`-histogram unimodality/bimodality audit on `C_7^{5..8}` (`s_0 = 0.580`, `k = n//2, n`) to formally close or promote `T1-A2` / `M-T4-13A`.
   - **P5 (`M53-5`, ~60s):** Multi-vertex `17-B3`-immune `Cov(Y_Lov(x), Y_Lov(x'))` census across adjacent `x ~ x'` on `I_367..I_12143` vs matched random-MIS nulls and all 3 exact `C_5` controls.
   - *(Defer all `S4` equality work; only `Q_H` static open graph, growing-block substitution beyond `d=700`, and `alpha>=4`-constrained `p=1` foliations remain untested, none competitive for Move 53.)*
