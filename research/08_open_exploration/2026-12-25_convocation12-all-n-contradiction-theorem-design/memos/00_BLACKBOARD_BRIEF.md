# Convocation 12 — Blackboard Brief: Designing the All-$n$ Proof-by-Contradiction Theorem (`Post-Move 49`)

_Date: 2026-12-25 · Anchor: `origin/main` `486daa4d8` (post-Move 49) · Scope: Design & adversarial stress-test ONLY — read-only everywhere outside your own memo file (and `checks/a1_conv12_probes.*` for Chair A1). NEVER touch `ShannonC7/`, `papers/`, `RESULTS.md`, `docs/OBSTRUCTION_MATRIX.json`, or prior campaigns._

## 1. Ground-Truth Corridor (Unchanged — Both `<` and `=` Remain Open)

$$\Theta(C_7) := \lim_{n \to \infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n \to \infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 lower bound:** `3.258840066218353` (`ShannonC7/Main.lean`, `74` files, `20,010` thms, `0 sorry`)
- **`d = 700` `C23` lower checkpoint:** `3.2588407547461085` (ext `3.258840854198368...`, not re-audited)
- **Lovász theta upper bound:** `3.3176672073940954` (`vt(Cbar_7) = 2.109916264437976...`, `F_0 = 1.5724165...`, `u_1 = 1/(2 cos(pi/7)) = 0.554958132`, log-gap `0.0178903522`)
- **Classical `alpha(C_7^d)`:** `d=1: 3 · 2: 10 · 3: 33 · 4: >=108 · 5: >=367 · 6: >=1,120 · 7: >=3,686 · 8: >=12,143 · 10: >=134,753`

## 2. Exact Verified Post-Move 49 Evidence (Moves 47–49 Complete)

1. **Move 47 (`47/47 PASS`, `f1654a7fb`, `AST=0`, `26,944` nodes):**
   - **`47A`:** Restored **true nonlinear `C_5` controls** with mandatory `assert len(periods) == 1` on chiral controls:
     - `KF_chiral` (`C_5^4`, `25v`): `0` edges, **`periods = 1`**, `Rader-5 u_1 = 5.69e-17`, `T2-Ribet-1 = 5.55e-17`.
     - `I_3(f)` (`C_5^6`, `125v`): `0` edges, **`periods = 5`**, `Rader-5 u_1 = 1.28e-16`, `T2-Ribet-1 = 1.11e-16`.
     - `I_3^{ch}(f)` (`C_5^6`, `125v`): `0` edges, **`periods = 1`**, `Rader-5 u_1 = 1.28e-16`, `T2-Ribet-1 = 8.33e-17`.
     - Formal `T4-KILL-1` closure receipt retiring `Phi_Sh(eta>0)`, `psi_n(beta>0)`, `Phi_{R_alpha}(eta>0)` (`T2-1`), and `psi_k^{Q_H^+}(beta>0)` (`M-T3-1`).
     - `OBSTRUCTION_MATRIX.json` `S1` updated (equicontinuity gap at $\eta=0^+$ + `T4-KILL-1`). Explicit `GL(2,7)` iso `[[0,2],[1,3]]` from `Q_{H_0}` (`H_0^\perp = H_3`) to `M41-A` `Q_H` (`<(1,2,3)>`), `17/32` DFT modes on `Q_H/Q_H^+` (`5/20` on `Q_{H_5}`).
   - **`47B` (`CLOSE_T4_C11_1`):** `0` non-`M45-B` localized orbit-averaged CG-1 cuts beat $\vartheta$ on `C_5^2`, `Cbar_7^2`, `C_7^2`, or `G_27` (`two_rows=10.5` is identically `M45-B` `(7/2)^{d-1} alpha(C_7)`).
   - **`47C` (`OUTCOME_B_OFF_B0_REQUIRED`):** Decomposed `exp206` (`C_7^2`) dual in 2D Rader-7 basis:
     - `Z_a` is `98.996%` trace / `99.994%` Frob in `B_0`; `Y_1` is `88.914%` `B_0×B_0`, **`10.318%` `B_0×comp`**, `0.752%` `comp×comp`.
     - Direct `B_0`-restricted `core_NPA2`: **`Za_B0` keeps `99.998%` (`C_7^2`) / `99.997%` (`C_7^3`) gap**, while **`Za_Y1_B0_both` collapses `100.0%` to $\vartheta^d$** (`C_7^2: 10.3013 -> 11.0069`, `C_7^3: 35.2434 -> 36.5175`).
     - **`G_27` positive control:** `signed_core = 7.0000076..7.0000105`, `b49 = 7.0000012..7.0000014` (`== 7 = Theta(G_27) < 9`).
     - Reconciled `C_7^3` `Tracial_NC` (`10.3013 -> 35.2434`, unscaled `mar >= -1e-7`) with Stage 29 `Thm S29-A1.3` (`10.3014 -> 35.2437`, `Class_M>=0 = 35.1273`), resolving Move 2's `35.5498` `1/N`-scaled tolerance drift.

2. **Move 48 (`63/63 PASS`, `3d3c9acdd`, `WICK_CLEAN`, `AST=0`, `19,606` nodes):**
   - **`48A` (`PARTIAL_D2_CERT_D3_WALL`):** Reproduced & C99-Jacobi certified Stage 29 `Thm S29-A1.2` `d=2`: `C_5^2 = 5.000000`, `Cbar_7^2 = 4.057223 [CERT 4.059249]`, `C_7^2 = 10.063780 [CERT 10.085219]`. Hit SCS solver wall on `Cbar_7^3` (`m=482,020, n=18,959, nnz=56,355,598, 20 blks, max_dim=220`, built in `2.61+7.11 s`): `MKL` swapped `21/23 GiB`; `CPU_INDIRECT` `iter 0 = 8.33 s` (`< 250` iters / `180 s`, `>= 0.68 s/iter`). Full `d=3` Stage 29 requires a custom 32c C99/OpenMP ADMM solver exploiting $B_3$ orbit symmetry.
   - **`48B` (`ADVANCE_S5_QHP_RETENTION`):** Adding the `6` antipodal edges from `Q_H` (`26`-reg, `22` non-edges) to `Q_H^+` (`32`-reg, `16` non-edges, same $\vartheta = 5.216755$) drops **both** `core_NPA2` and $\vartheta_3^{S_3}$ of the square from `Q_H^2 [22.8, 23.5]` (`r_{1->2} = 0.6403`, `k=21.0 >= 0` sanity pass) to **`[20.25, 20.5]`** (**`RIG_UB(20.5) = -1.196e-5 < 0`**, **`r_{1->2} = 1.0775 > 1.0`**!), rigorously proving $\alpha((Q_H^+)^2) \le \alpha_{qc}((Q_H^+)^2) \le \vartheta_3^{S_3}((Q_H^+)^2) \le 20 < 21 = \alpha(Q_H^2)$. *(Caveat: `1-pow 6blk` gave `Q_H = [3.99798, 3.99807]`, `Q_H^+ = [3.96983, 3.96992]`.)*

3. **Move 49 (`35/35 PASS`, `486daa4d8`, `WICK_CLEAN`, `AST=0`, `22,409` nodes):**
   - **`49A` (`DEP_QHP_COSET_LIFT_CHECK_GRAPHOP`, `429.51 s`):** `(Q_H^+)^2` bracket **`[17, 20]`** (`ILS = 17`, `HiGHS` MILP `n=1,312, 11,058` rows [`294` fiber + `10,764` prod cliques]: `LP_rel = 22.217391`, `240 s` `mip_ub = 22.0` + M48B `RIG_UB(20.5) < 0`); `Q_H^+ × C_7^2 = 43` (lift `301` in `C_7^5` vs `Q_H` `48/336`); `Q_H^3` (`117,649v`) stalled at `84` (vs `21^{3/2} = 96.23`). `H`-coset `graphop` census across `I_3..I_8`: `loc_sadd_cond` declines monotonically **`0.2763 -> 0.2677 -> 0.2684 -> 0.2530 -> 0.2452`** (below uniform `6/22 = 0.2727` and random-MIS nulls `0.2621–0.2650`); all `8` `Q_26` lines on `I_1120` stay nearly uniform (`ent_norm_mean in [0.99415, 0.99608]`).
   - **`49B` (`276.16 s`):**
     - **`C1_GE_0_SURVIVES_S_GT_U1`:** At strictly **$s > u_1$** (immune to `T4-KILL-1`: `s=0.60` random-set blowup `1.0427^n`, `s=1.0`: `1.4219^n`), `C_1 >= 0` and $\Delta_n(s) \le F_s(\Lambda_n(s))$ hold across **every** grid point on `C_5^{2,4,6}` (`m(u1+) = 5^{-n/2}, Delta = 0`), `G_27` (`min C_1 = 0`, Danskin `5.9179` vs `6`), and **`C_7^{1..6}`**:
       - `C_7^1`: `min C_1 = +3.3706e-2`, `s=0.60: C_1=+0.2108, Delta=0.3305, Lambda=0.2300`, Danskin `3.0087` vs `3.0000`
       - `C_7^2`: `min C_1 = +8.8254e-3`, `s=0.60: C_1=+0.2606, Delta=0.1815, Lambda=0.1499`, Danskin `3.1781` vs `3.1623`
       - `C_7^3`: `min C_1 = +2.5221e-3`, `s=0.60: C_1=+0.2570, Delta=0.1496, Lambda=0.1473`, Danskin `3.2056` vs `3.2075`
       - `C_7^4`: `min C_1 = +0.0000e+0`, `s=0.60: C_1=+0.5213, Delta=0.1815, Lambda=0.1499`, Danskin `3.1758` vs `3.2237`
       - `C_7^5`: `min C_1 = +0.0000e+0`, `s=0.60: C_1=+0.1973, Delta=0.0445, Lambda=0.0549`
       - `C_7^6`: `min C_1 = +0.0000e+0`, `s=0.60: C_1=+0.3954, Delta=0.0866, Lambda=0.0968`
       - **High-$d$ detachment:** `I_3686` (`d=7`) and `I_12143` (`d=8`) are both maximal (`kkt_gap = 0` at `s = 1.0`) with exact code-KKT detachment threshold **`s_c = 1.000000`** (`kkt@0.56 = 2.297e-4` and `7.074e-5`).
     - **`CLOSE_T1_2_WY_U3`:** Normalized Gowers-$U^3$ of $W(y) = I - F(y)$ **fails** to separate `C_7^{6..8}` (`|u3/l2| = 0.3923, 0.4167, 0.4364`) from non-uniform `P_4/P_5` `u_1`-face minimizers (`0.4359` exact / `0.4494` MC) or true $p=1$ `C_5^6 I_3^{ch}(f)` (`0.4721`).
     - **Sharp `W_B0_frac` separation:** Fourier energy of void complement $W(y) = 1 - F(y)$ in $B_0 \setminus \{0\}$ is `1.39e-32 .. 2.05e-32` on ALL `C_5` controls (`I_5, KF_ch, I_3, I_3^ch`), `2.22e-13 / 2.83e-11` on non-uniform `P_4 / P_5` `u_1`-face minimizers, vs **`0.2752 – 0.4838`** on real `C_7` codes (`I_10: 0.4838, I_33: 0.4003, I_367: 0.2752, I_1120: 0.3634`)!

## 3. Sealed / Retired List (Do NOT Re-Propose Without Explicitly Breaking the Named Assumption)

- **51 closed obstruction buckets** (`docs/OBSTRUCTION_MATRIX.json` via `scripts/atlas_query.py`).
- **`ConicSubmultCollapse.lean`** (all-power copositive cones collapse to $S_+ + N$).
- **`Thm S29-A1.5`** (fixed-level `Tracial-NPA_k` is $\boxtimes$-supermultiplicative).
- **`T4-KILL-1`** (`Phi_Sh(eta>0)`, `psi_n(beta>0)`, `Phi_{R_alpha}(eta>0)`, `psi_k^{Q_H^+}(beta>0)` all collapse to `0` on uniform random subsets at $s=u_1$).
- **`47B` (`T4-C11-1`/`F16-C1`)**, **`49B` (`CLOSE_T1_2_WY_U3`)**, **`H_9^4/H_9^5/H_12^3` Schrijver polish**, **`M45-B` fiber MILP past `d=3`**, **duplicate weaker `B49` on `C_7^2/Cbar_7^2`**, **`Phi_R2`/`Phi_flat`/`RLT-3 A2`/`Cay(S_7)`/`Track M`/`Karp M_1`**, and **`Q_H^+` coset-lifting** (deprioritized post-49A).

## 4. Central Mandate & 3 Sharp Questions

> **User Mandate:** Design the concrete **all-$n$ proof by contradiction** (Assume $\Theta(C_7) = \vartheta(C_7) \implies \text{False}$) using everything survived and learned through Move 49.

1. **Q1 (All-$n$ Contradiction Theorem):** Design concrete proof routes attacking:
   - **Route I (Strictly $s > u_1$):** By Danskin/R30-1, $\frac1n \ln\alpha_n = \ln\vartheta_7 - \int_{u_1}^1 \Lambda_n(s)\frac{ds}{s}$. Assuming $\Theta = \vartheta$ forces $\Lambda_n(s) \to 0$ and $\Delta_n(s) \le F_s(\Lambda_n(s)) \to 0$ a.e. on $(u_1, 1)$. How do we prove EITHER a direct uniform-in-$n$ interval floor $\Delta_n(s) \ge c > 0$ on $[s_1, s_2] \subset (u_1, 1)$, OR **`C_1 >= 0` for all $n$** + a single-point floor $\Delta_n(s_0) \ge c > 0$ at $s_0 > u_1$?
   - **Route II (Hard-Core Integrality + `W_B0_frac` + `Y_1 ±3`):** Combine binary support `p in {0, 1/|I_n|}`, `W_1`-orthogonality, vanishing `W_B0_frac -> 0` under $\Theta = \vartheta$, and `47C`'s `Y_1 ±3` off-`B_0` coupling into an all-$n$ contradiction (escaping `49B`'s `CLOSE_T1_2_WY_U3`!).
   - **Route III (Outside I–II):** Any genuinely new first-principles contradiction mechanism (e.g., spin-glass/cavity/Bethe-Kikuchi, Pirogov-Sinai/cluster expansion, slice-rank/polynomial method avoiding `B16`, reverse hypercontractivity/Brascamp-Lieb/SDPI at $s > u_1$).
   - *Mandatory:* State explicitly which closed buckets each proposal breaks AND why it does **not** over-kill true $p=1$ `C_5^4 KF_chiral` and `C_5^6 I_3^{ch}(f)`.
2. **Q2 (5-Graph Calibration & Move 50 Kill-Test):** Specify exact predictions on (1) `C_5`, (2) true $p=1$ `KF_chiral`, (3) true $p=1$ `I_3^{ch}(f)` / $p=5$ `I_3(f)`, (4) `W32.3`/`Cbar_7`, and (5) Haemers `G_27`, plus a crisp strictly zero-matmul computational test executable on `wick` 32c CPU in Move 50 (with binary pass/kill threshold).
3. **Q3 (Equality Counter-Hypothesis & `S4` Pivot):** Assuming $\Theta(C_7) = \vartheta(C_7)$ is TRUE, what is the sharpest concrete construction that defeats Route I ($\Delta_n(s) \to 0$ on $(u_1, 1)$) and Route II (`W_B0_frac -> 0` on binary hard-core independent sets)? Explain why `I_3686`/`I_12143` have `s_c = 1.0000`, and specify how `S4` should pivot away from $H$-fibered `Q_H^+` coset-lifting.

## 5. Rules for All Chairs
- Run **both** `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py` and `scripts/archive_search.py` BEFORE pitching mechanisms; record query receipts in your memo.
- Strictly zero-matmul (`AST 0`) for any code/probe; local macOS single-threaded `-B -W error`.
- Zero quit talk, zero arbitrary limits, zero defensiveness. Write **only** your own assigned memo file.
