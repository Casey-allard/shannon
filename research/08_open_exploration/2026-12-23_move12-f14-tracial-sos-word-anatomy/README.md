# Move 12 (`F14-C1 / F14-C2`) — Symmetry-Reduced Tracial SOS Word-Class Anatomy & Dual Commutator Decomposition

| Field | Value |
| :--- | :--- |
| Status | **closed — `OVERALL: PASS \| failed=[]` (`78/78` zero-shared-code checks, `9/9` exported dual SOS certs independently verified)** |
| Date | 2026-12-23 |
| Seam / Target | `F14-C1` (growing-degree tracial SOS `T_{d(n)}^{tr}`) & `F14-C2` (`alpha_fd` vs `alpha_tr`) — Convocation 5's **sole unsealed escape** for unrestricted $\Theta(C_7)$ outside Buckets 16 + 38 + 39 |
| Corridor Status | **Unchanged:** `3.258840066218353` (`proved (Lean)`) `<= 3.2588407547461085` (`C23 d=700`) `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` |
| Scripts | [`move12_tracial_sos_anatomy.py`](move12_tracial_sos_anatomy.py) · [`checks/verify_move12.py`](checks/verify_move12.py) · [`move12_tracial_sos_anatomy_out.json`](move12_tracial_sos_anatomy_out.json) (`5.07 MB`, `542.82 s` single-threaded) |

---

## 0. Prior-Art Erratum & Broken Closed Assumption

**Erratum on Convocation 5's originally sketched Move 12 (`r = 6` Edmonds + `m_3 = 4`):**
1. At `r = 6, m_3 = 4` (`[16, 10]_7`), the code rate is $7^{10/16} = 3.37463 > \vartheta(C_7) = 3.31767$, so `m_3 = 4` at `r = 6` is trivially impossible by Lovász's bound alone.
2. Adversarial Edmonds minimax at `r = 4, 6` was already run in Socratic Step 12 Track B (`exp5_fast_adversarial_r4_r6_and_bridges.py`) and extended to `Core-L1`/`Huber-L2`/`DenseV` up to `r = 8` in Socratic Steps 13–16.

**Pivot & broken assumption:** Move 12 pivots to **`F14-C1` / `F14-C2`**, breaking the prior assumption that fixed word length `d = 2` (`T_2^tr`) or frequency-space `DualNPA_2^tr` treats all degree-3 noncommutative words alike. Here we separate **palindromic** (`X_0 X_a X_0`), **3-independent-set** (`X_0 X_a X_b`, pairwise non-adjacent), and **closed-edge loop** (`X_0 X_a X_b`, `0 ~_E b`) words by exact `Stab_0(G)` orbits and extract exact dual tracial SOS trace-energy decompositions.

---

## 1. Main Results Table (`T_1^tr -> T_2^tr -> T_{2+orb}^tr -> Las_2 >= alpha`)

Solver routing (all single-threaded, `max_threads=1` on `CLARABEL`, `CUDA_VISIBLE_DEVICES=""`, `python -B -W error`):
- `n_vars <= 100`: `CLARABEL` primary + `SCS` cross-check (`diff <= 2.43e-3`, `<= 5.03e-6` outside `Cbar_7^2 Las_2`).
- `n_vars > 100`: `SCS(eps=1e-5, max_iters=8000, acceleration_lookback=20)` primary, independently certified by exact dual tracial SOS residuals (`gap <= 3.28e-4`, `min_eig >= -8.14e-14`, `max_err <= 1.14e-3`).

| Graph (`N, deg, alpha`) | Mode | `m` | `n_vars` | Solver | Value | `d_err` | Dual Trace Energy Share (`const_1` / `deg1` / `deg2` / **`len-3`**) |
| :--- | :--- | ---: | ---: | :--- | ---: | ---: | :--- |
| **`C_5`** (`5, 2, 2`) | `T1` | 1 | 2 | CL+SCS | `2.2360680` | `2.3e-8` | `30.9%` / `69.1%` / — / — |
| | `T2` / `T2_pal` / `T3_full` / `Las2` | 3–7 | 2–8 | CL+SCS | **`2.000000`** | `<=7.7e-7` | `T2_pal`: `33.3%` pal · `T3_full`: `28.0%` loop, `24.0%` pal |
| **`C_7`** (`7, 2, 3`) | `T1` | 1 | 3 | CL+SCS | `3.3176677` | `8.1e-7` | `32.2%` / `67.8%` / — / — |
| | `T2` / `T2_pal` / `T3_full` / `Las2` | 5–21 | 4–64 | CL+SCS | **`3.000000`** | `<=1.3e-5` | `T2_pal`: **`37.7%` pal** · `T3_full`: **`68.1%`** (`24.4%` 3IS, `26.4%` loop, `17.2%` pal) |
| **`Cbar_7`** (`7, 4, 2`) | `T1` | 1 | 2 | CL+SCS | `2.1099165` | `2.8e-7` | `23.2%` / `76.8%` / — / — |
| | `T2` / `T2_pal` / `T3_full` / `T4_full` / `Las2` | 3–15 | 2–15 | CL+SCS | **`2.000000`** | `<=3.4e-6` | `T2_pal`: **`32.1%` pal** · `T3_full`: `54.7%` · `T4_full`: `51.2%` len4 |
| **`C_5^2`** (`25, 8, 5`, **G1**) | `T1` / `T2` / `T2_pal` / `Las2` | 1–33 | 4–506 | CL+SCS | **`5.00000`** | `<=2.0e-4` | `T2_pal`: **`11.7%` pal** (`ratio = 1.25000`) |
| **`Cbar_7^2`** (`49, 24, 4`) | `T1` | 1 | 5 | CL+SCS | `4.4517500` | `2.2e-6` | `8.3%` / `91.7%` / — / — |
| | `T2` | 25 | 190 | SCS | **`4.055552`** | `7.4e-4` | `3.2%` / `38.0%` / `58.9%` / — (`ratio = 1.01389`, `tr=126.96`) |
| | `T2_pal_O0` / `O1` / `O01` | 29–33 | 281–423 | SCS | `4.05515–4.05552` | `<=1.1e-3` | **`0.17%` / `0.19%` / `0.35%` pal** |
| | `T2_3IS_orb0` / `top2` | 33–41 | 528–792 | SCS | `4.05548` / `4.05519` | `<=6.9e-4` | **`0.37%` / `2.17%` 3IS** |
| | `T2_loop_orb0` / `top2` | 29–33 | 266–359 | SCS | `4.05520` / `4.05510` | `<=6.3e-4` | **`0.24%` / `0.59%` loop** |
| | `Las2` (commutative) | 25 | 20 | CL+SCS | **`4.022228`** | `1.8e-3` | `0.5%` / `13.2%` / **`86.3%`** (`tr=830.81`, `6.5×` `T_2^tr`) |
| **`Q_H`** (`49, 26, 4`) | `T1` | 1 | 6 | CL+SCS | `5.2167549` | `1.2e-7` | `9.6%` / `90.4%` / — / — |
| | `T2` | 23 | 175 | SCS | **`4.000021`** | `1.3e-4` | `2.3%` / `17.1%` / **`80.6%`** (`tr=172.76`) |
| | `T2_pal_O34` / `3IS_orb0` / `loop_orb0` | 25–27 | 226–281 | SCS | `4.00001–4.00008` | `<=3.0e-4` | `0.00%` pal / `2.64%` 3IS / `0.93%` loop |
| | `Las2` (commutative) | 23 | 15 | CL+SCS | **`4.000001`** | `1.3e-5` | `1.8%` / `6.0%` / `92.2%` |
| **`C_7^2`** (`49, 8, 10`) | `T1` | 1 | 8 | CL+SCS | `11.006917` | `1.0e-6` | `18.4%` / `81.7%` / — / — |
| | `T2` | 41 | 1043 | SCS | **`10.063514`** | `3.6e-4` | `4.3%` / `19.7%` / `76.1%` / — (`ratio = 1.11817`, `tr=235.18`) |
| | `T2_pal_O0` / `3IS_orb0` / `loop_orb0` | 45 | 1414–1721 | SCS | `10.06361–10.06455` | `<=7.6e-4` | **`0.05%` pal / `0.01%` 3IS / `0.00%` loop** |
| | `Las2` (commutative) | 41 | 237 | SCS | **`10.014242`** | `5.0e-4` | `8.4%` / `29.5%` / `62.1%` (`tr=119.38`) |

## 2. Calibration Quartet Check

| Control | Result | Status |
| :--- | :--- | :--- |
| **`C_5^2` (Gate `G1`)** | `T1 = 5.000000`, `T2 = 4.999994`, `T2_pal = 5.000107`, `Las2 = 4.999999` (`ratio = 1.25000`) | **PASS** |
| **`G_24` (Non-classical quantum control)** | `24` rays in $\mathbb{R}^4$, `E=108`, `alpha = 5` (MILP) `< Las2 = 5.000008 < alpha_fd = alpha_tr = 6.000000 = vt` (`max_ortho = 2.5e-32`, `max_comm = 0.7071`, exact rank-16 PSD Gram `min_ev = 1.500` on `M_2` [`361`w] & `M_{2+pal}` [`697`w]) | **PASS** |
| **`C_7` & `Cbar_7`** | Both collapse cleanly to exact `alpha` (`3`, `2`) at `T_2^tr`, `T_{2+pal}`, `T_3_full`, and `Las_2` | **PASS** |
| **Dual SOS Certs (`checks/verify_move12.py`)** | `9/9` exported Hermitian PSD certificates independently verified (`herm = 0.0`, `min_eig >= -8.14e-14`, `max_err <= 7.35e-4` on SCS / `<= 6.69e-8` on CLARABEL) | **PASS (`78/78`)** |

## 3. Sharp Scientific Takeaways (`F14-C1` & `F14-C2`)

1. **Exact Gap Split on `Cbar_7^2` and `C_7^2`:**
   - **`Cbar_7^2` (`+0.0556`):** `+0.0222` (**40%**) is commutative degree-2 gap (`Las_2 - alpha`), and `+0.0333` (**60%**) is pure noncommutative commutator gap (`T_2^tr - Las_2`).
   - **`C_7^2` (`+0.0635`):** `+0.0142` (**22%**) is commutative degree-2 gap (`Las_2 - alpha`), and `+0.0493` (**78%**) is pure noncommutative commutator gap (`T_2^tr - Las_2`).
   - **`Q_H` (`+0.00002`):** **Zero** `T_2^tr` gap above `alpha = 4` (`vt = 5.2168 -> 4.00002`), placing `80.6%` of dual energy on `deg2_X0Xa`.
2. **Single-Orbit Degree-3 Words Are Nearly Silent on `Cbar_7^2` and `C_7^2`:**
   - On exact-face graphs (`C_7, Cbar_7, C_5^2`), `pal`/`3IS`/`loop` words absorb **`11.7%–68.1%`** of dual trace energy.
   - On `Cbar_7^2` and `C_7^2`, every single-`Stab_0`-orbit extension absorbs only **`0.00%–0.59%`** (except `Cbar_7^2 T2_3IS_top2` at **`2.17%`** — `6×` higher than `orb0`!) and moves the objective by `< 0.0005` (inside SCS noise).
   - **Implication for `F14-C1` / `F14-C2`:** Closing `Cbar_7^2` (`4.0556 -> 4`) or `C_7^2` (`10.0635 -> 10`) cannot be done by any single `Stab_0`-orbit of length-3 words (`pal`, `3IS`, or `loop`); it requires either **simultaneous multi-orbit coupled** length-3+ closures on remote `wick` (note `Cbar_7^2 T2_3IS_top2` was the first orbit pair to light up at `2.17%`!) — or a genuine `alpha_tr > alpha` separation (`F14-C2`).
3. **Diagnostic Check on `CLARABEL` NumericalError:**
   - `CLARABEL` (`v0.11.1`) failed on `Cbar_7^2 T2` (`m=25, n_vars=190`) in both real `2m×2m` and native complex Hermitian embeddings (even with `qdldl, max_threads=1`), while `SCS` solved cleanly with independently verified dual SOS certificates (`max_err <= 1.14e-3`).
4. **Honest Scope:** This campaign diagnoses the word-class anatomy of `T_2^tr -> T_{2+orb}^tr` on `N <= 49` graphs and moves **neither** side of the asymptotic $\Theta(C_7)$ corridor. Next `F14-C1`/`F14-C2` test belongs on remote `wick` (full multi-orbit `T_3^tr` on `Cbar_7^2` / `C_7^2`, checking whether the `2.17%` `3IS` channel grows or closes `4.0556 -> 4.0222` / `4.0000`).
