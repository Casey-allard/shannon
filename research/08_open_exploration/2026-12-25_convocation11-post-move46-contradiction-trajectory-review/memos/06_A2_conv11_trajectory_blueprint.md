# Chair A2 — Reconciled Convocation 11 Final Audit & Moves 47–49 Build & Test Blueprint

_Convocation 11 · Chair **A2 — Chief Synthesis Architect** · Date: 2026-12-25 · Anchor: `origin/main` `43c46a775` (post-Move 46)_  
_Sources reconciled: [`00_BLACKBOARD_BRIEF.md`](00_BLACKBOARD_BRIEF.md) · [`01_T1`](01_T1_conv11_algebraic_audit.md) · [`02_T2`](02_T2_conv11_analytic_audit.md) · [`03_T3`](03_T3_conv11_equality_audit.md) · [`04_T4`](04_T4_conv11_provocateur_audit.md) · [`05_A1`](05_A1_conv11_redteam_audit.md) · [`checks/a1_conv11_probes.json`](../checks/a1_conv11_probes.json) (`0.0619 s`, AST `0` violations, pure Python stdlib zero-matmul)_  
_Scope: Read-only everywhere except this blueprint. `ShannonC7/`, `papers/`, `RESULTS.md`, `docs/OBSTRUCTION_MATRIX.json`, and all prior campaigns remain untouched._

---

## 1. Executive Answer to the User's Mandate ("Are we still on the right track?")

**Brutally honest verdict: Partially — Moves 41–46 produced strong falsifications, real exact structural facts, and reusable zero-matmul infrastructure, *but* the active search drifted into two dead/wrong-direction basins while overlooking stronger prior art and silently breaking its own nonlinear `C_5` stress tests.**

The certified corridor has not moved in Moves 41–46:
$$3.258840066218353\;(\text{Lean 4}) \;\le\; 3.2588407547461085\;(d=700\;\text{C23}) \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = 3.3176672073940954 \quad (\text{log-gap } = 0.0178903522).$$

### 1.1 What Genuinely Survived & Moved Forward (Moves 41–46 + Convocation 11)
1. **Clean mathematical kills (real progress — fewer false alleys):**
   - `T4-KILL-1` (`SURVIVES (proved)`): Uniform random flat subsets kill `Phi_Sh(eta > 0)` exponentially (`O(e^{-eta*n}/n)`), `psi_n(beta > 0)` at `O_beta(1/n)`, **and** cascade to kill `T2-1` (`Phi_{R_alpha}(eta > 0)` for all `alpha in (1, 2]`, including `G_27` at `eta=0.05`) and `M-T3-1` (`psi_k^{Q_H^+}(beta > 0)` via inherited `W_{Q_H} >= 0`).
   - Prior Move 41–45 kills confirmed exact: `Phi_R2(eta > 0)` (`M44-A`), `Phi_flat(eta > 0)` (`M44-A`), `RLT-3 + edge_zero A2` (`M41-B`), `Cay(S_7, S_{30})` `3.33%` shift-gap universality (`M41-C`), `Track M` multi-fiber (`M42-B`), `Karp M_1 = 2` (`w <= 2`, `M42-B`), `T4-2`/`T4-3A` (`M42-C`), and standalone `S_1/S_2` clique-sum fiber MILPs past `d=3` (`M45-B`, exact LP ceiling `(q/2)^{d-k} * alpha(C_q^k)`, **`max_abs_err = 1.705e-13`** across all 7 rows!).
2. **Real structural & calibration assets preserved:**
   - `Q_H^+` (`49v`, `deg=32`, `16` non-edges, `alpha=4`, `vt=vt'=5.216755`, `17 <= alpha^2 <= 21`, `B49` single-copy `= 4.000` with `chordal_decomposition_enable=False`) and exact corrected co-homomorphism chain $Q_H^+[\overline{K}_7] \le Q_H[\overline{K}_7] \le C_7^{\boxtimes 3}$ (one-way equality lever, `S4`).
   - Exact `H_0 = <(1,5,3)>` duality `H_0^\perp == H_3` (unique among the 8 `Q_deg=26` `bc = +-1` lines; among all 12 `bc = +-1` lines, `(1,6,6)` with `Q_deg=18` also lies in `H_3`). Exact `W_{Q_H}` Fourier support: **`17` active / `32` zero modes** on `Q_H` and `Q_H^+` (`5` active / `20` zero on `Q_{H_5}`).
   - Stage 29 `Thm S29-A1.2` prior art recovered (`track29a_receipts.json`: full real-reduced `Tracial-NPA_2` hits `C_7^2: 10.06304553 [UB 10.0670168]`, `Cbar_7^2: 4.05444347 [UB 4.0545145]`, `C_7^3 Tracial_NC: 35.24365683`, `Cbar_7^3: 8.98665912`), plus exact `alpha(Cbar_7^2) = 4`.
   - Exact `eta = 0` polytope facts: `Rader-7 ||p||_2^2 <= 7^{-2n/3}` has **no** sign bug on `P_n` (`7^{-2n/3} < vt_7^{-n}` for all `n=1..5`, saturated by `H_3` at `1/49 = 7^{-2}`), `H_3 t*=1.0`, and `T2-Ribet-1 A3` (`res/bnd <= 0.145813`).
   - Zero-matmul infrastructure: C99 Gelfand–Tsetlin+MGS `B_4` engine (`ortho = 6.11e-15`), `CLARABEL` fix `chordal_decomposition_enable=False`, `Rader-7` butterflies, and `a1_conv11_probes.py` (`AST 0` violations, `0.0619 s`).

### 1.2 Where the Trajectory Drifted Off Track
1. **Wrong-direction, 4-locked `H_9^4 / H_9^5 / H_12^3` finite-`k` polish trap (`M43-B, M44-C, M45-C, M46-B, M46-C`):**
   - Wrong co-homomorphism direction: $H_9 \le H_{12} \le C_7$ bounds $C_7$ only from *below*.
   - Schrijver $\vartheta'$ is **supermultiplicative** ($\Theta_{\mathrm{Sch}} = \sup_k \vartheta'(G^{\boxtimes k})^{1/k}$), so finite-$k$ dual bounds cannot upper-bound $\Theta_{\mathrm{Sch}}(H_9)$.
   - Total blindness on `C_7` (`B10`): $X_0(C_7) \ge 0 \implies \Theta_{\mathrm{Sch}}(C_7) \equiv \vartheta(C_7)$ identically for all $k \ge 1$.
   - Analytic ceiling $M_k(1/k) \ge J$ holds on both `H_9` (`min H_0[diag ∪ E] = +0.065580`) and `H_12` (`+0.011479`), locking $c_k \equiv c_1$; and empirical increments collapse $>55\%$ at $k=4$ (`dc_1_to_2 = 0.001436`, `dc_2_to_3 = 0.001368`, **`dc_3_to_4_raw = 0.000592`**, **`dc_3_to_4_cert = 0.000380`**; `H_12 k=2` drops `4.4x` faster than `H_9`: `c_2/(2c_1) = 0.884679` vs `0.973534`).
2. **False-theorem proxy in Branch A (`M44-A, M45-A, M46-A` + `T2-1` + `M-T3-1`):**
   - `T4-KILL-1` proved that the `s = u_1` threshold sits **exactly** on the random-set phase transition (`(1+2s)*vt_7/7 = 1.0`). Consequently, `Phi_Sh(eta > 0)`, `psi_n(beta > 0)`, `Phi_{R_alpha}(eta > 0)` (`T2-1`), and `psi_k^{Q_H^+}(beta > 0)` (`M-T3-1`) ALL collapse to `0` on uniform random binary subsets. `M46-A`'s `H_3 × H_3` phase-lock at `n <= 6` is a finite-`n` crossover illusion (`C(1) = 1.386294` crosses `H_3 = 0.098012` at `n = 14.144` [`n >= 15`] and crosses `C23 = 0.017890` at `n = 77.488` [`n >= 78`]).
3. **Weaker `B49` duplicated behind Stage 29 `Thm S29-A1.2`:**
   - Moves 42–43 re-polished 3-color synchronous `NPA-2` (`C_7^2: 10.4507`, `Cbar_7^2: 4.240064`), missing that Stage 29's full real-reduced `Tracial-NPA_2` (`S29-A1.2`) already beat it by `0.388` on `C_7^2` and `0.186` on `Cbar_7^2` (`track29a_receipts.json`).
4. **Systemic calibration bug across `M41B–M46A` & `LEAN4_SPECS.md §4`:**
   - Live forensic probe (`a1_conv11_probes.json`, `probe3_t3_c5_forensic`) proved `bug_C5_4_KF` / `bug_C5_4_KF_chiral` (`periods = 25`, `equals_linear_I5_pow = true`) and `bug_C5_6_I3f` (`periods = 125`, `equals_linear_I5_pow = true`) silently substituted **linear subgroups** isomorphic to `I_5^2` and `I_5^3`.
   - **T3 correction (per A1):** `m46a_legendre_fekete_d6_wick.py` (L274) did **not** drop `KF_chiral` — it retained the buggy linear-subgroup `KF_chiral` formula and dropped only `I_3(f)` (`bug_kf_chiral: true, bug_i3f: false`). `LEAN4_SPECS.md §4` has `bug_i3f: true`.
   - Verified zero-edge replacements: `T3_true_KF_chiral` (`25v`, `periods = 1`), `T3_true_I3f` (`125v`, `periods = 5`), `T3_true_I3f_chiral` (`125v`, `periods = 1`).
5. **Portfolio imbalance:** Moves 41–46 spent ~90% of effort on upper-branch proxies (`Phi_Sh/psi_n` + `H_9/H_12`) while the lone one-way equality lever (`S4`: `Q_H / Q_H^+`) sat untested on `core_NPA2`, `alpha((Q_H^+)^2)`, and `H`-coset structure.

### 1.3 Immediate RETIRE / HALT / ELEVATE Table

| Action | Item(s) | Exact Reason / Status |
| :--- | :--- | :--- |
| **RETIRE (killed — stays dead)** | `Phi_Sh(eta > 0)` (`M44-A`), `psi_n(beta > 0)` (`M45-A`, `M46-A`) | **`KILLED`** by `T4-KILL-1A/B` (`O(e^{-eta*n}/n)` and `O_beta(1/n)` collapse). Keep JSON receipts strictly as finite-`n` logs. |
| **RETIRE (killed — stays dead)** | `T2-1` (`Phi_{R_alpha}(eta > 0)`, `alpha in (1,2]`) | **`KILLED`** by `T4-KILL-1` cascade (`H_alpha(p_S) == ln M`, `err = 0.0` at `alpha=1.25..2.00`; own `G_27 eta=0.05` control collapses at `n >= 14`). |
| **RETIRE (killed — stays dead)** | `M-T3-1` (`psi_k^{Q_H^+}(beta > 0)`) | **`KILLED`** by `T4-KILL-1` cascade (`W_{Q_H} >= 0`, `0` on `16` non-edges & `6` added edges, `row_sum = 9.392812643580513 == 49/vt(Q_H^+)`, `err = 5.329e-15`). |
| **RETIRE (killed — prior)** | `Phi_R2(eta>0)`, `Phi_flat(eta>0)`, `RLT-3 A2`, `Cay(S_7, S_{30})`, `Track M`, `Karp M_1`, `T4-2/T4-3A`, `S_1/S_2` MILP (`d >= 4`) | Confirmed dead; `M45-B` LP ceiling exact `(q/2)^{d-k} * alpha(C_q^k)` (`max_abs_err = 1.705e-13`). |
| **RETIRE (wrong counts)** | `T3` `27/22` (`Q_H^+`) and `19/6` (`Q_{H_5}`) mode counts | **`KILLED`** by exact DFT of `W_{Q_H}` (`a1_conv11_probes.json`): true counts are **`17` active / `32` zero** (`Q_H/Q_H^+`) and **`5` active / `20` zero** (`Q_{H_5}`). |
| **HALT** | `H_9^4 / H_9^5 / H_12^3` Schrijver dual polish | 4-locked finite-`k` / wrong-direction trap (`dc_3_to_4` collapse `>55%`, `M_k(1/k)` ceiling, `B10`). Retain C99 GT+MGS engine only as reusable infra. |
| **HALT** | Duplicate weaker `B49` 3-color polishing on `C_7^2 / Cbar_7^2` | Strictly dominated by Stage 29 `Thm S29-A1.2` (`10.063046` vs `10.4507`, `4.054443` vs `4.240064`). |
| **ELEVATE (Move 47–49)** | `T4-KILL-1` receipt + true non-periodic `C_5` suite repair + `T4-C11-1` `<10 s` gate | Closes dead tracks, restores `assert len(periods) == 1` guard, fixes `LEAN4_SPECS.md §4` & flags `OBSTRUCTION_MATRIX.json` `S1` erratum. |
| **ELEVATE (Move 48)** | `T1-1` (Stage 29 full `Tracial-NPA_2` on `C_7^3, Cbar_7^3`), `T2-2` (`B49` Fourier split + `G_27 alpha_qc`), `M-T3-2 + T4-C11-2` (`(Q_H^+)^2` `core_NPA2` & `alpha` closure) | One-shot kill test for fixed-level `S2`; decides `B49`'s `B_0` vs `+-3` nature; elevates `S4` equality lab to `>= 40%` share. |
| **ELEVATE (Move 49)** | Random-set-immune Branch A **`s > u_1`** (`3*vt_7/7 = 1.421857`) + `H`-coset `graphop` census (+ optional `T1-2` diagnostic) | Only surviving non-false Branch A regime (`C_1 >= 0 / SP`, `stage28` Danskin path) + empirical test of `Q_H`-fiber convergence. |

---

## 2. Reconciled Red-Team Verdict Tally & Exact Numeric Errata (`A1` Enforcement)

Reconciling `05_A1_conv11_redteam_audit.md`'s 22-row verdict table directly (note: A1's header summary read `6 / 4 / 6 / 6`, whereas enumerating the 22 rows yields **6 `SURVIVES (proved)` · 7 `SURVIVES` · 5 `WOUNDED` · 4 `KILLED` = 22**):

- **`SURVIVES (proved)` (6):** `T4-KILL-1A`, `T4-KILL-1B`, `M45-B-LAW`, `H9-H12-TRAP`, `S29-PRIOR`, `C5-FORENSIC`.
- **`SURVIVES` (7):** `M44A-MISS`, `RADER7-SIGN`, `H0-PERP-H3`, `S1-EQUICONT`, `T2-2`, `M-T3-2`, `T4-C11-2`.
- **`WOUNDED` (5):** `C5-M46A-DROP`, `T2-1-SPIKE` (exact 2-level formula, but bypassed by flat binary random subsets), `T1-1` (valid one-shot kill test; fixed level supermultiplicative via `S29-A1.5`), `T1-2` (NOT `0` prior hits — overlaps `Bucket 12`, `S29-A3.1`, `stage33` `33-C3`; diagnostic only), `T4-C11-1` (NOT `0` prior hits — overlaps `F16-C1`; `<10 s` finite gate only).
- **`KILLED` (4):** `QH-B0-MODES` (`27/22` & `19/6`), `T2-1` (`Phi_{R_alpha}(eta > 0)`), `M-T3-1` (`psi_k^{Q_H^+}(beta > 0)`), `PHI-SH-PSI` (`Phi_Sh(eta > 0)`, `psi_n(beta > 0)`).

### Exact Numeric Corrections & Reconciliation Notes (from `a1_conv11_probes.json`, `0.0619 s`, AST `0` violations)

1. **`T1` `H_9^k` `c_k/(k c_1)` rounding drift fixed** (`vt_h9 = 3.3135386222446943`, `vtp_h9 = 3.308518518280454`, `c1_h9 = 0.0015161768675175649`):
   - `k=2 full`: **`0.973534`** (`T1` wrote `0.9736`); `dc_1_to_2_full = 0.00143592` (`dkgap = 0.00475457`).
   - `k=3 full`: **`0.949854`** (`T1` wrote `0.9500`); `dc_2_to_3_full = 0.00136834` (`dkgap = 0.00453097`).
   - `k=4 raw` (`M46-C`, `119.95956262499409`): **`0.809940`** (`T1` wrote `0.8104`); `dc_3_to_4_raw = 0.00059161` (`dkgap = 0.00196062`).
   - `k=4 cert` (`M45-C`, `119.98491546756077`): **`0.775095`** (`T1` wrote `0.7756`); `dc_3_to_4_cert = 0.00038028` (`dkgap = 0.00126124`).
   - `H_12` (`vt_h12 = 3.314723481367787`, `c1_h12 = 0.0011449641846511408`): `k=2` `c_2/(2c_1) = 0.884679`.
2. **`00_BLACKBOARD_BRIEF.md` vs `m41c` JSON:** Brief cited `H_9^3 odd_F1 = 3.308869` (Move 40C); `m41c_cayley_s7_and_h9_z2_out.json` gives **`3.308856562229065`** (`c_k/(k c_1) = 0.932614`).
3. **`T2` `M44-A` overshoot wording:** `C_7^4 eta=0.01`: `u_{H_3} x p_1(0.04)` gives `0.106663` vs `0.161691` (**`+51.59%` high**, i.e., `34.0%` below reported); `C_7^5 eta=0.01`: `u_{H_3} x p_2(0.02)` gives `eta=0.008000, delta=0.093248` vs `0.166606` (**`+78.67%` high**, i.e., `44.0%` below reported). *(Both superseded asymptotically by `T4-KILL-1A`.)*
4. **`T4-KILL-1` exact probe tolerances:**
   - `C_7 Phi_Sh(eta=0.01)`: `n=5: 0.599521`, `n=50: 0.018655`, `n=100: 0.004587`, `n=200: 0.000727`, `n=500: 1.352150e-5`, `n=1000: 4.540096e-8`, `n=2000: 1.030685e-12` (`C_5` matches identically to `1e-16`; `eta_exp < eta` strictly everywhere).
   - `T2-1 C_7 Phi_{R_alpha}(eta=0.002)`: `n=100: 0.017078`, `n=500: 0.000917`, `n=1000: 0.000145`, `n=2000: 9.242723e-6`.
   - `T2-1 G_27 Phi_{R_1.5}(eta=0.05)`: `W = I + 0.2 A`, `row_sum = 3.0 == 27/9`, `W_min_eig = 0.0`, `alpha=6` exact; `n=10: 0.093274`, `n=14: 0.049024`, `n=20: 0.022934`, `n=50: 0.001713`, `n=100: 6.760749e-5` (crossover `n >= 14`).
   - `C_7 psi_n(beta=1)`: `C(1) = 1.3862943611`, `n=4` MC `M=121` (`20` trials): `avg_E = 0.016374`, `best_E = 0.014807 < 0.016041 < 0.016519`, `best_psi4 = 0.291893`; `n=15: 0.092419 < H_3 = 0.098012`; `n=78: 0.017773 < C23 = 0.017890`; `n=500: 0.002773`. `H_alpha_flat_err_M121 = 0.0` for all `alpha in {1.25, 1.5, 1.75, 2.0}`.
   - `M-T3-1 Q_H^+ psi_k(beta=1)`: `W_{Q_H}` `min_entry = 0.0`, `0` nonzero on all `22` `Q_H` non-edges, `16` `Q_H^+` non-edges, and `6` added edges, `row_sum = 9.392812643580513 == 49/vt(Q_H^+)` (`err = 5.329e-15`); `k=1: 1.116535`, `k=5: 0.277204`, `k=10: 0.138629`, `k=20: 0.069315`, `k=50: 0.027726`.
5. **Minor repo notes to fix in Move 47A:**
   - **`S1` equicontinuity overstatement in `docs/OBSTRUCTION_MATRIX.json`:** `S1` claims true `H(p) - n ln vt(C_7) >= cn` on `P_n` unconditionally implies `Theta(C_7) < vt(C_7)`. That omits the order-of-limits gap (`lim_{beta->inf} lim_n psi_n(beta)` vs `lim_n lim_{beta->inf} psi_n(beta)`, i.e., uniform-in-`n` equicontinuity at `eta = 0^+`). **Recommend fixing `OBSTRUCTION_MATRIX.json` in Move 47A (NOT edited here!).**
   - **`Q_H0` orientation check:** `a1_conv11_probes.json` records `Q_H0_is_subgraph_of_Q_H0_plus: false` for `H_0 = <(1,5,3)>`, while `m41a_123_match_S_q: true` and `m41a_123_match_S_qp_non: true` for `M41-A`'s `H = <(1,2,3)>`. Verify exact vertex labeling / edge-inclusion orientation before running Move 48B/49A.
   - **`m43c_scorecard_out.json`:** fill or remove `m40b_c7_3_qh_lb: null`; note `d8_M12143.txt` holds `12,144` rows (`3.240001`).

---

## 3. Updated Closed-Bucket Escape Table (Surviving Mechanisms Only)

*Note: `T2-1`, `M-T3-1`, `Phi_Sh(eta > 0)`, and `psi_n(beta > 0)` are **excluded** because they are `KILLED` by `T4-KILL-1`.*

| Surviving Mechanism | Status | Closed Buckets / Prior Art | Exact Hidden Assumption Tested or Broken | All-`n` Bridge Status |
| :--- | :---: | :--- | :--- | :--- |
| **`T1-1`** Full real-reduced `Tracial-NPA_2` (`S29-A1.2`) on `C_7^3`, `Cbar_7^3` | **`WOUNDED`** (1-shot kill test) | `B27`, `B44`, `B49`, **`S29-A1.5`** | Replaces `M42-A/M43-B`'s weaker 3-color synchronous basis with full `P_x P_{x+d}` cyclic-commutator basis (`Im tau == 0`). Tests whether `r_{2->3}` beats `B27/B44` uncoupled rates (`3/7 = 0.4286`, `2/7 = 0.2857`). | **No fixed-`k` all-`n` upper bound** (`S29-A1.5` proves `boxtimes`-supermultiplicativity). Dual chiral-flux lift only if `r_{2->3}` clearly exceeds `3/7` or `2/7`. |
| **`T2-2`** Fourier-domain `B49` (`exp206/exp211`) `B_0`-vs-complement split + `G_27 alpha_qc` | **`SURVIVES`** | `B20–B22`, `B25–B26`, `B38`, `B39`, `B45`, `B49` | Replaces scalar `p in Delta` with synchronous `chi`-color PVM moments `tau(E_x E_y)`. Tests whether `B49`'s exact-`Q` dual mass lives inside `B_0` (Kronecker-liftable to `S1`) or off-`B_0` (`+-3` non-abelian modes). | Diagnostic separator: **Outcome A** (`B_0`-only) enables a Kronecker/Wedderburn lift inside `S1`; **Outcome B** isolates `S2` to off-`B_0` non-abelian modes. |
| **`M-T3-2 + T4-C11-2`** `(Q_H^+)^2` `core_NPA2` / `theta_3^{S_3}` + `alpha((Q_H^+)^2)` + `H`-coset `graphop` census | **`SURVIVES`** | `B44`, `B48`, `B49`, `S4`, `S5` | Escapes `B48` (which killed only `H_3 -> F_2(Q_H)` upper route) and breaks Moves 41–46's 90%-upper tunnel vision. Tests whether cutting `22 -> 16` non-edges boosts `r_{1->2}` above Move 9's `Q_H^2` (`0.601–0.664`). | **Equality one-way lever:** `Theta(Q_H^+) = vt(Q_H^+) => Theta(Q_H) = vt(Q_H) => Theta(C_7) = vt(C_7)`. Converse is false (`Theta(Q_H^+) < vt` does NOT bound `C_7`). |
| **`T4-C11-1`** `CG^1(QSTAB(C_7^2))` & localized `CG^1(TH(C_7^2))` (`<10 s` gate) | **`WOUNDED`** (`<10 s` gate only) | `B16`, `B27`, `B38`, `B39`, **`F16-C1`** | Tests integer rounding (non-conic, non-PM, non-rank, incomparable to fixed-`k` Lasserre/SA). **`F16-C1` warning:** `cg_r` is NOT `boxtimes`-submultiplicative (`cg_1(C_7^2) >= 10 > 9`). | **None yet.** Strictly requires a constant-factor lifting lemma beyond `O(1)` floor rounding (`P_5 ⊠ C_7: 9.953002 -> 9` saves only `O(1)`). |
| **`T1-2`** *(optional diagnostic)* Void-complement `W(y) = I - F(y)` & deg-4 `Gowers-U^3` commutator | **`WOUNDED`** (diagnostic only) | **`B12`**, `B27`, `B38`, `B39`, `B47`, **`S29-A3.1`**, **`33-C3`** | Breaks `S29-A1.5` factorization (`W_{12} = W_1 ox I + F_1 ox W_2`) and acts globally on `2^n`-cubes rather than `k=O(1)` vertices. | Diagnostic only: close `W(y)/U^3` if defect decays toward true `C_5^6 I_3^{ch}(f)` or vanishes on `P_4/P_5`. |
| **Branch A `s > u_1`** `C_1 >= 0` / `SP` (`stage28` Danskin path) | **`SURVIVES`** (active regime) | `B20–B22`, `B25–B26`, `B41–B42`, `B45`, `B51`, **`T4-KILL-1`** | Breaks `s = u_1` random-set phase transition (`(1+2s)*vt_7/7 = 1.0`). At `s > u_1` (e.g., `s = 1`: **`3*vt_7/7 = 1.421857`**), random sets suffer exponential energy blow-up! | **Non-circular target regime:** `C_1 >= 0` + `SP` on `s in (u_1, 0.60]` or Danskin integral `int_{u_1}^1 alpha^{-1} E[h/n] dalpha` directly avoids `T4-KILL-1`. |

---

## 4. 5-Graph Calibration Proof Table (Surviving Mechanisms Only)

Every calibration run from Move 47 onward **must** use the repaired nonlinear `C_5` loader with **`assert len(periods) == 1`** for `KF_chiral` and `I_3^{ch}(f)` (plus `I_3(f)` labeled explicitly `periods == 5`).

| Mechanism | 1. `C_5` (`vt = sqrt(5)`) | 2. TRUE `C_5^4 KF_chiral` (`25v`, `p=1`) | 3. TRUE `C_5^6 I_3(f)` (`p=5`) / `I_3^{ch}(f)` (`p=1`, `125v`) | 4. `W32.3` (`Delta_{C_5}`) & `H_8..H_12` | 5. Haemers `G_27` (`SRG(27,10,1,5)`, `alpha=6, Theta=7, vt=9`) |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`T1-1`** (`Tracial-NPA_2`, `S29-A1.2`) | `alpha_tr(C_5)=2` (`G1` 1-power); `C_5^2 = 5.000000` exact | `>= 25` (valid rank-1 commuting PVM) | `>= 125` (valid rank-1 commuting PVM) | Supermultiplicative (`<= vt`); `Cbar_7^2: 4.054443 [UB 4.054515]` (no `W32.3` violation) | Positive control: `<= 7 < 9` exact |
| **`T2-2`** (`B49` Fourier split + `G_27 alpha_qc`) | `alpha_qc(C_5)=2, C_5^2=5` exact | Classical PVM exists at `25` | Classical PVM exists at `125` | `Cbar_7^2 = [4.2400638, 4.2400639]` (`root=2.0591415 < vt`, `M43-B`) | **Missing gate to run in `47C`!** Test whether sync `alpha_qc(G_27) < 9` (`<= 7`?) |
| **`M-T3-2 + T4-C11-2`** (`(Q_H^+)^2` `core_NPA2` / `graphop`) | `Q_{H_5}^2`: `theta_3^{S_3} = 5.0` exact (`0` gap, `5` active / `20` zero modes) | Flat uniform `k <= 3` coset marginals (zero spurious signature) | Flat uniform `k <= 3` coset marginals (`I_3^{ch}(f)` `p=1` null) | `X_0(C_7)` factorization preserved; `H_8..H_12` irrelevant (wrong direction) | `6 <= theta_3^{S_3}(G_27) <= 7 < 9` |
| **`T4-C11-1`** (`cg_1^Q`, `<10 s` gate) | `cg_1^Q(C_5)=2`, `C_5^2=5` (must not fall `< 5`) | `>= 25` automatically (valid upper bound) | `>= 125` automatically (valid upper bound) | `cg_1^Q(Cbar_7)=2`; check `Cbar_7^2 >= 4` | Positive control: test whether `cg_1^Q(G_27) < 9` |
| **`s > u_1`** (`C_1 >= 0 / SP`, Branch A) | `s=1`: `3*sqrt(5)/5 = 1.3416 > 1`; `C_1` must remain valid (`>= 0`) | `KF_chiral` zero-conflict (`E_1 = 1/25`); kills periodic/linear assumptions | `I_3(f)` / `I_3^{ch}(f)` zero-conflict (`E_1 = 1/125`); tests nonlinear non-product robustness | Tested on `C_7` & `Delta_{C_5}` graphs only; `H_9/H_12` wrong-dir | Positive control: `Theta=7 < 9` (`s > 0.2` crushes random sets) |

*Note on `T4-KILL-1` vs calibration:* `T2-1`'s `G_27` positive control (`Phi_{R_1.5}(0.05)`) is **explicitly dead** (`n=14: 0.049024 -> n=100: 6.76e-5 -> 0`). Do **not** include `Phi_Sh`, `psi_n`, `Phi_{R_alpha}`, or `psi_k^{Q_H^+}` in any future calibration suite.

---

## 5. Updated Distance-to-Proof Scorecard (Honest Status)

| Track / Goal | Current Best Fact | Blocking Wall / Gap | Distance-to-Proof (Honest) | Priority Post-Conv 11 |
| :--- | :--- | :--- | :--- | :---: |
| **Branch A** (`Theta = vt => contradiction`) | `eta = 0` face facts (`Rader-7 ||p||_2^2 <= 7^{-2n/3}`, `H_3 t*=1.0`, `T2-Ribet-1 A3 <= 0.146`). `M44–46` `eta > 0` proxies (`Phi_Sh`, `psi_n`) **KILLED** (`T4-KILL-1`). | No equicontinuity bridge from `eta = 0` to `eta > 0`; no all-`n` inequality in `s > u_1` (`C_1/SP`, `stage28` Danskin) yet; `M41B–M46A` never ran true `p=1` `KF_chiral`/`I_3^{ch}(f)`. | **Far (pre-theorem).** Needs a random-set-immune `s > u_1` or hard-core `E_off = 0` all-`n` inequality. | **`30%`** (`s > u_1` + repair) |
| **Branch B** (`Theta < vt => contradiction` via `S2/S3/H_9`) | `Stage 29` `Tracial-NPA_2` (`C_7^2: 10.063`, `Cbar_7^2: 4.054`); `B49` (`C_7^2: 10.451`, `Cbar_7^2: 4.240`). `H_9^4` (`119.985` cert) / `H_12^2` (`10.965`) are **wrong-direction traps**. | `51` closed buckets (`B16+B38+B39+B27+S29-A1.5+ConicSubmultCollapse.lean`) seal every finite cone, positive-map family, rank, and fixed-level tracial hierarchy. `T1-1` (`d=3`) is untested; `T2-2` (`B_0` split) is untested. | **Far (no global `S3` candidate).** Move `48A` (`T1-1`) and `47C` (`T2-2`) decisively prune `S2` / `B49`. | **`30%`** (`T1-1`, `T2-2`, `47B` `<10s` gate) |
| **Equality / Compression (`S4`: `Q_H / Q_H^+`)** | `Q_H^+` (`32`-reg, `16` non-edges, `alpha=4, vt=5.216755`, `17 <= alpha^2 <= 21`), `Q_H^+[\overline{K}_7] <= Q_H[\overline{K}_7] <= C_7^3`, `H_0^\perp == H_3`, `17` active / `32` zero modes. `d=700 C23 = 3.2588407547461085` (gap `0.017890`). | `d = 5 -> 700` plateaued (`0.01819 -> 0.01789`). `Q_H^2 = 21` (eff. `d=6`, gap `0.04321`) & `(Q_H^+)^2` `core_NPA2` / exact `alpha` are untested. `M-T3-1` **KILLED**. | **Open (equal-priority parity!).** Only one-way equality lever in the repo; `50x`-compressed lab for `S4 × S5`. | **`40%`** (`M-T3-2 + T4-C11-2`, `49A`) |
| **Formal Verification (`ShannonC7/`, `LEAN4_SPECS.md`)** | `ShannonC7/` untouched (`74` files, `20,010` thms, `0 sorry`, LB `3.258840066218353`). `M43-C` drafted `9` specs (`LEAN4_SPECS.md`, `18/18` cross-checks). | **`LEAN4_SPECS.md §4` (`T3-STRESS`) contains the buggy linear-subgroup `I_3(f)` formula!** `§8` (`H_3 t*=1`) is `eta=0`-only; `§9` (`M_k(1/k)`) is a ceiling/no-go proof; `m43c_scorecard_out.json` has `m40b_c7_3_qh_lb: null`. | **Sound baseline, minor errata.** Fix `§4` wording in Move `47A`; do not spend Lean effort on `§3, §5–§7, §9` negative lemmas. | Hygiene (`47A`) |

---

## 6. Executable, Strictly Zero-Matmul Moves 47–49 Build & Test Plan

**Global Compute Law (EVERY script in Moves 47–49):**
- **Strict zero-matmul (`AST 0 violations`):** `uint8 Z/256Z` bitshifts + XOR + popcount + ternary LUTs + `Rader-7`/`Rader-5` butterflies (no `@`, `matmul`, `dot`, `vdot`, `inner`, `outer`, `einsum`, `tensordot`, `kron`, `svd`, `eig`, `eigh`, `eigvals`, `eigvalsh`, `dgemm`/`sgemm`/`cblas_`/`lapack`/`blas`).
- **Local macOS:** `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=""`, `PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`, zero multiprocessing, dense `N <= 500`.
- **Conic / MILP solvers:** **MUST** be tagged **`[EXT-CONIC]`**, run on `wick` (32c CPU, `/home/callard/shannon`, `.venv/bin/python`, `TMPDIR=/home/callard/shannon/scratch`) when heavy, and **ALWAYS** set **`chordal_decomposition_enable=False`** for `CLARABEL`.
- **Zero `H_9^4 / H_9^5 / H_12^3` dual polish.** Zero arbitrary limits, zero quit talk.

### Move 47 — Hygiene, Calibration Repair, Formal Kills & Fast Gates

| Sub-Move | Hardware & Tags | Exact Deliverable / Test | Pass / Advance Criterion | Kill / Failure-Mode Exit |
| :--- | :--- | :--- | :--- | :--- |
| **`47A`** Calibration Repair, Errata & `T4-KILL-1` Receipt | `local` · Pure zero-matmul (`AST 0`) | 1. Restore true aperiodic `KF_chiral` (`25v`, `p=1`), `I_3(f)` (`125v`, labeled `p=5`), and `I_3^{ch}(f)` (`125v`, `p=1`) in the shared calibration loader with mandatory **`assert len(periods) == 1`** guard (for chiral controls) & `0`-edge check.<br>2. Draft errata notes for `LEAN4_SPECS.md §4` (buggy `I_3(f)`), `docs/OBSTRUCTION_MATRIX.json` `S1` equicontinuity overstatement (do not edit yet until authorized in Move 47 commit), `m43c_scorecard_out.json` (`m40b_c7_3_qh_lb: null`), and `Q_H0` orientation check.<br>3. Emit standalone **`T4-KILL-1` closure receipt** formally retiring `Phi_Sh(eta>0)`, `psi_n(beta>0)`, `Phi_{R_alpha}(eta>0)` (`T2-1`), and `psi_k^{Q_H^+}(beta>0)` (`M-T3-1`). | All 3 true nonlinear `C_5` controls pass `0` edges & exact period counts (`1, 5, 1`); `T4-KILL-1` JSON receipt matches `a1_conv11_probes.json` to `< 1e-12` (`AST 0`). | Any period `!= 1` on chiral controls or edge `> 0` immediately aborts Move 47–49 downstream calibration until fixed. |
| **`47B`** `T4-C11-1` `<10 s` Finite Gate | `local` · `[EXT-CONIC]` (`HiGHS`, `<10 s`, zero-matmul model builder `AST 0`) | Compute **`cg_1^Q(C_7^2)`** and localized **`CG^1(TH(C_7^2))`** (`49` vars, orbit-symmetric valid cuts + `a in {0,1,2}^{49}` templates), plus **`C_5^2`** (non-overkill ctrl `= 5`), **`Cbar_7^2`** (`>= 4`), and **`G_27`** (positive ctrl vs `9.0`). | Advance to `C_7^3` lifting analysis **ONLY IF** `cg_1^Q(C_7^2) < 11.006916` (or `G_27` drops strictly `< 9.0`) **AND** an explicit constant-size cut beats `O(1)` floor rounding! | **Hard exit (closes `T4-C11-1`):** If `cg_1^Q(C_7^2) >= 11.006916` and no constant-size cut beats `TH(C_7^2)` multiplicatively, archive `F16-C1`/`T4-C11-1` cleanly in `<10 s` and drop. |
| **`47C`** `T2-2` `B49` Fourier Split + Missing `G_27` `alpha_qc` Gate | `local` (or `wick` if >500v) · Zero-matmul `Rader-7` (`AST 0`) + `[EXT-CONIC]` `CLARABEL` (`chordal_decomposition_enable=False`) | 1. Decompose exact-`Q` `exp206` (`C_7^2`) and `exp211` (`C_7^3`) duals `(Z_a, Y_1)` in the Rader-7 basis onto `B_0 = {0,+-1,+-2}^n` vs `Z_7^n \ B_0`. Test `B_0`-only restricted `B49` on `C_7^2` and `C_7^3`.<br>2. Run missing synchronous `chi(G_27)`-color **`alpha_qc(G_27)`** positive control (`27v`, `SRG(27,10,1,5)`). | **Outcome A (`B_0`-dominated):** `B_0`-only `B49` still certifies `C_7^2 = 10` / `C_7^3 <= 35` -> queue pure-`B_0` Kronecker lift hypothesis! Also confirm `alpha_qc(G_27) < 9.0`. | **Outcome B (off-`B_0`-dominated):** `B_0`-only collapses to `vt_7^d` -> record clean separation between `S1` and `B49`, redirecting `S2` exclusively to `+-3` non-abelian modes. If `alpha_qc(G_27) == 9.0`, flag `B49` blindness on `G_27`! |

### Move 48 — Stage 29 `d=3` Kill Test & `Q_H^+` Compression Lab (`wick` 32c CPU)

| Sub-Move | Hardware & Tags | Exact Deliverable / Test | Pass / Advance Criterion | Kill / Failure-Mode Exit |
| :--- | :--- | :--- | :--- | :--- |
| **`48A`** `T1-1` Stage 29 Full `Tracial-NPA_2` on `C_7^3` & `Cbar_7^3` | `wick` 32c CPU · Zero-matmul `B_3`-Wedderburn orbit folding (`AST 0`) + `[EXT-CONIC]` `CLARABEL` (`chordal_decomposition_enable=False`) / `SCS` + exact PSD dual projection | Build Stage 29 **`Thm S29-A1.2`** full real-reduced `P_x P_{x+d}` cyclic-commutator `Tracial-NPA_2` (NOT weaker `B49`!) for **`C_7^3`** (`343v`, `L=317`) and **`Cbar_7^3`** (`343v`). Measure exact `r_{2->3}` vs `B27/B44` uncoupled rates (`3/7 = 0.428571` on `C_7`, `2/7 = 0.285714` on `Cbar_7`). Validate on `C_5^2 = 5.0` and `G_27 <= 7.0`. | `r_{2->3}(C_7)` significantly `> 3/7` (or `r_{2->3}(Cbar_7)` significantly `> 0.45`) -> extract dual SOS weight on chiral knight flux (`C_4` commutator in `S29-A1.2`) for all-`d` lifting attempt. | **One-shot kill for fixed-level `S2`:** If `r_{2->3}(C_7) <= 3/7` **AND** `r_{2->3}(Cbar_7) <= 0.45`, formally close fixed-level `Tracial-NPA_k` / `S2` (leaving only growing-degree `k(d) -> inf` or `T1-2`/`S4`). |
| **`48B`** `M-T3-2 + T4-C11-2` `(Q_H^+)^2` & `Q_H^2` Compression Lab | `wick` 32c CPU · Zero-matmul orbit folding (`AST 0`) + `[EXT-CONIC]` `CLARABEL` (`chordal_decomposition_enable=False`) / `SCS` | First confirm `M41-A`'s `H = <(1,2,3)>` labeling (`Q_H <= Q_H^+`). Run symmetry-reduced **`core_NPA2` / `theta_3^{S_3}`** and **synchronous `B49`** on **`Q_H^2`** and **`(Q_H^+)^2`** (`2,401v`, `16` non-edges on `Q_H^+`), plus `Q_{H_5}^2` (`= 5.0` ctrl) and `G_27` ctrl. Check **`t`-coeffs** and deficit retention `r_{1->2}` vs Move 9's `Q_H^2` (`0.601–0.664`) and `C_7^3` (`0.414`). | `r_{1->2}(Q_H^+) > 0.80` (strong super-`Q_H` retention -> formulate `S5` non-edge density conjecture) **OR** `t`-coeffs stay `0` on `Q_H^2` (extract universal `Z_7^k` dual template!). | If `r_{1->2}(Q_H^+) <= 0.664` (no retention gain from adding the `6` edges), close the monotonicity lead on `Q_H^+` for `S5` and rely solely on `49A`'s exact `alpha` test. |

### Move 49 — `S4` Closure & Random-Set-Immune Branch A (`s > u_1`)

| Sub-Move | Hardware & Tags | Exact Deliverable / Test | Pass / Advance Criterion | Kill / Failure-Mode Exit |
| :--- | :--- | :--- | :--- | :--- |
| **`49A`** `S4` Exact `alpha((Q_H^+)^2)` + `Q_H^3` / `Q_H^+ x C_7^2` + `H`-Coset `graphop` Census | `wick` 32c CPU · Pure zero-matmul `uint64`-bitset BnB / C99 ILS (`AST 0`) + `[EXT-CONIC]` Phase-9 fiber MILP (`HiGHS`) | 1. Phase-9 row-fiber pattern MILP deciding **`alpha((Q_H^+)^2) in [17, 21]`** exact (replacing Move 41A's unstructured `662M`-node BnB).<br>2. Coset-structured search on **`Q_H^3`** (beyond `84`) and **`Q_H^+ x C_7^2`** (`Z_7^6`).<br>3. Zero-matmul `H`-coset `graphop`/action-convergence projection of `I_10..I_12143` (and `d=700 C23` slice) vs **true `C_5^6 I_3^{ch}(f)`** (`p=1`) and size-matched random-MIS null (`G0/A38-3`). | `alpha((Q_H^+)^2) = 21` exact (all `6` added edges are free on optimal square!) **OR** `Q_H^3 >= 96` (beats `sqrt(21) = 4.5826^3`) **OR** significant `H`-coset convergence signal separating `I_n` from random-MIS and calibrated `0` on `I_3^{ch}(f)`. | If `alpha((Q_H^+)^2) <= 20` **AND** `Q_H^3` stalls at `<= 84` **AND** `I_n` diverges from `H`-cosets relative to random-MIS, deprioritize `Q_H^+` coset-lifting as an equality path and pivot `S4` search away from `H`-fibered seeds. |
| **`49B`** Random-Set-Immune Branch A **`s > u_1`** (`C_1 / SP` + Danskin) *(+ optional `T1-2` diagnostic)* | `local` / `wick` · Pure zero-matmul (`AST 0`, `Rader-7` + `uint8 Z/256Z`) | 1. **Strictly `s > u_1`** (e.g., `s in (u_1, 0.60]` and `s = 1`, where `3*vt_7/7 = 1.421857` crushes random sets exponentially!): audit `C_1 >= 0` + `SP` (`stage28` Danskin path) on `I_1120, I_3686, I_12143`, KKT-adjacent branches, **true `KF_chiral` (`p=1`)**, **true `I_3^{ch}(f)` (`p=1`)**, and `G_27` (`s > 0.2`).<br>2. **Optional `T1-2` diagnostic** *(ONLY scoped explicitly against `Bucket 12`, `S29-A3.1`, `33-C3`!)*: exact `W(y) = I - F(y)` overlap + deg-4 `U^3` cube-commutator defect across `C_5^2, KF_chiral, I_3^{ch}(f), G_27` vs `I_10..I_12143` and `P_4/P_5`. | `C_1 / Theta > 1` survives `I_1120..I_12143`, true `p=1` `C_5` controls, and `G_27` (focusing proof work on a non-false, random-set-immune theorem!). For optional `T1-2`: defect remains bounded away from `0` vs `I_3^{ch}(f)` and `P_4/P_5`. | Any `C_1 < 0` kills `CJ-1` outright. If optional `T1-2` decays exponentially with `n` toward `I_3^{ch}(f)` or vanishes on `P_4/P_5`, close `S29-A3.1`/`33-C3`'s `W(y)/U^3` interface cleanly. |

---

## 7. Next Action Check

Execute **Move 47 (`47A` + `47B` + `47C`)** first on `local` (with `47C` escalating to `wick` only if needed). Every subsequent decision in Moves 48–49 is gated by its exact binary pass/kill criteria above — **zero further `H_9^4 / H_9^5 / H_12^3` dual polish, zero `Phi_Sh / psi_n / Phi_{R_alpha} / psi_k^{Q_H^+}` resurrection, zero uncalibrated `C_5` controls.**
