# Convocation 8 — Shared Blackboard Brief (Post-Moves 31–33 Ground Truth)

_Date: 2026-12-24 · Exact starting sheet for Chairs T1–T4, A1, and A2. Modeled on Convocation 7 (`2026-12-24_convocation7-post-move30-review-board-and-blackboard/`). Do NOT duplicate closed buckets (`1–51`), Convocation 5/6/7 killed items, or Move 31–33 dead ends without naming the exact broken assumption._

## 1. Certified Corridor (Unchanged — Both Branches Open)

$$\Theta(C_7) := \lim_{n\to\infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n\to\infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 pure-kernel LB:** `3.258840066218353` (`ShannonC7/Main.lean`, 74 files, 20,010 thms, `0 sorry`).
- **Audited `d=700` `C23` LB:** `3.2588407547461085` (local Cycle24A `3.2588407547489267`; external row-dependent report `3.258840854198368...`, not re-audited).
- **Lovász $\vartheta$ UB:** `3.3176672073940954` ($\overline\vartheta_7 := \vartheta(\overline{C_7}) = 2.109916264437976\dots$; $F_0 = \vartheta_7^2/7 = 1.5724165\dots$; $u_1 = \beta_0 = 0.554958132$). Log-gap: `0.0178903522`.
- **Key benchmarks:** Classical $\alpha(C_7^d)$: `d=1:3, 2:10, 3:33, 4:>=108, 5:>=367, 6:>=1120, 7:>=3686, 8:>=12143 (rate 3.239968), 10:>=134753`. Quantum (`B49`): $\alpha_q(C_7^2)=\alpha_{qc}(C_7^2)=10$, $\alpha_q(C_7^3)\le\alpha_{qc}(C_7^3)\le 35 < 36.5173$; `core_NPA2`: `C_7^2=10.302820, C_7^3=35.549779` (`r_{2->3}=0.4142`); unrestricted $\alpha^*(C_7^2)\in\{10,11\}$ open. Quotient `Q_H` (`49v`, $\vartheta=5.216755$, exact $\alpha(Q_H^2)=21$; **one-way only:** $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$). Pinch hierarchy: $H_8 \le H_9 \le H_{12b} \le H_{12} \le C_7$ (`3.301694, 3.313539, 3.314088, 3.314723`). `Track W`: $P^* = C_5[359,19,8,8,348] \le H_6[w] \le C_7^5$.

## 2. Convocation 7 Proved Theorems (`a716e7f37`)

- **`Prop T1-0 == Thm T4-B` (`proved`):** Universal collapse $\vartheta' = \vartheta'_{\mathrm{sand}} = \vartheta'_{\mathrm{hsand}} = \vartheta'_{\mathrm{absdom}}$ (`<= 5.28e-8` on 10 graphs); PSD order $-Z \preceq X \preceq Z \to \vartheta$ (`H_9 = 3.313539`).
- **`Thm BT-Parseval` (`proved`, `Theta_lin` scope):** For `BT` Toeplitz towers with normalization $W_Z(0) = F_0^r$, $E_+^* \ge (1 + \mathbb{E}[Y_-])^2 \ge 1$ (`err <= 5.94e-13`).
- **`Thm T3-1a` (`proved`):** For $D(S)$ support of a `u_1`-face linear code, $r^*(D(S)) \ge 3k - n$ (kills `|D|=2` `1.345445x`; threshold is $7^{-r/3}$).
- **`Thm T1-2b` (`proved`):** $\vartheta(C_7; r_7) = 2.9964728681$ excludes $X_0^{\otimes d}$ from `core_NPA2(C_7^d)` for all $d \ge 1$ (`err = 1.65e-9`).
- **`T2-1a` (`proved`):** Variance-defect & Chebyshev–Toeplitz lock tightened to $C_2 \le 3/2$: forces $\rho_j \le 1/\sqrt{2}$ as $E_{\mathrm{cond}} \to 1$ (`Z_5: 1.447214, Z_7: 1.473952`).
- **`T2-2a` (`proved` reduction):** Exact reversible PSD Markov self-coupling $S$ bridging $H(p)/n - \ln\vartheta \le h_2(\varepsilon) + \varepsilon\ln(2u_1)$ (`<= 7.99e-15`), so **`||p||_2^2 <= 7^{-2n/3} => mu/n >= 0.01947296` for ALL $n$**!
- *(Killed in Conv 7: **`T4-2`** parity-eliminated $Y_k^{\mathrm{odd}}$.)*

## 3. Verified Outcomes of Moves 31–33 (Post-Convocation 7)

- **Move 31 (`PASS 35/35`, `1fd1c7543`, [`README`](../2026-12-24_move31-rlt3-off0-keying-inv-caseb-and-t22-t21b/README.md)):**
  - **`31A` (`RLT-3 + off_0^{(j)} = 0` & `edge_zero`):** Exact same-coordinate conflict zeroing lifts `min_mu/n` by **`+27%..+59%`**: `C_7^2: F_0=0.824355 (mu=0.175645, +27.2%)`, `C_7^3: 0.889672 (psd: 0.889049, mu=0.110328/0.110951, +58.8%)`, **`C_7^4: F_0=0.987182 (rig<=0.987456, psd<=0.987000, mu=0.012818/0.013075, +49.3%)`**. `edge_zero` (`1 <= ||u||_0 <= n`) is **INFEASIBLE on `C_7^{2,3,4}`** (`highs-ipm` & `clarabel`; feasible on `C_5^2` and `C_7^1`). Yet fixed-degree `RLT-3` `max F_0` still climbs steeply `0.824 -> 0.889 -> 0.987` toward `1.0`.
  - **`31B` (Keying-invariant Case B across 9 pure-kernel independent sets):** **Major kill:** Gowers `R_{U^3} = ||1_I||_{U^3}^8/\delta^4` is **killed by `C_5^4` nonlinear keying** (`R_{U^3} = 0.104000`, `0.104^k -> 0` on tensor powers, just like `E_add/M^3 = 0.360000`!). **ONLY two keying-invariant Case B survivors:**
    1. **`max_{xi != 0} |phat(xi)|^2`**: `1.000000` on `C_5^2` & `C_5^4` keyed-flat vs **`0.5485, 0.4716, 0.4806, 0.4421, 0.4613`** exact FFT on `C_7^{2..6}` (MC LBs: `>=0.2347` `C_7^8`, `>=0.1318` `C_7^9`);
    2. **Max `1D` affine coset density**: `5/5 = 1.0000` on `C_5^2` & `C_5^4` keyed-flat vs **`4/7..5/7` (`0.5714..0.7143`)** across all `C_7^{2..9}`.
    - All Step-3 `(vt/q)^n`-corrected residuals `<= 8.67e-17` (`3.69e-18` on `C_7^6`).
  - **`31C` (`C_7^6`, `N = 117,649`, pure-FFT Dykstra PGA, `b0_err <= 1.39e-16`):** `min_mu/6 = 0.194034` (**`p_2*^3`**, zero entangled gain across `n = 1..6`!), `min_Hgap = 0.098012` (**`H_3^2`**), **`F_{u_1^2}` crossover: `H_3^2 = 0.622192 > p_2*^3 = 0.600814`** (starts at `n=5`: `H_3 ⊗ p_2* = 0.665593 > p_2*^2 ⊗ p_1 = 0.637836`). Exact Kronecker-multiplicative `M(p) = dim ker(I - S)`: `C_5^2: 5`, `p_1: 2`, `p_2*: 2`, `H_3: 7`. `T2-1b*` sweep `C_7^{4,5}`: `max_Gamma = 0.350260`.
- **Move 32 (`PASS 35/35`, `322dd701d`, [`README`](../2026-12-24_move32-s2-multicoord-localizer-v3-v4-and-qh2/README.md) — Seam `S2` DEPRIORITIZED):**
  - Exact **Parseval-isometry ADMM** (`P_orth` `(9514, 9040)`, `iso_err = 5.32e-15 / 2.32e-15`, `tr_scale = 120.0`) proved **$V_d(C_7)^{1/d}$ collapses super-exponentially to $\vartheta(C_7)$**:
    - `C_5^2`: `1+vt'(Nbar)=5.000000`, `V_2=[4.999988, 5.000024]`.
    - `C_7^2`: `1+vt'(Nbar)=10.633271`, `V_2=[10.614919, 10.614932]` (`rt=3.258055`, deficit `1.7968%`).
    - `C_7^3`: `1+vt'(Nbar)=36.347979`, `V_3=[36.321922, 36.321966]` (`rt=3.311741`, deficit `0.1786%`, `r_{2->3}=0.0994`).
    - **`C_7^4`**: `1+vt'(Nbar)=[120.930614, 121.152507]`; 4-point cert: `121.15050` **`certified_feasible`** (`rt>=3.317656`, deficit `<=0.00035%`, **`r_{3->4}<=0.00195`**), and `121.15218` (`= vartheta(C_7)^4`) `converged` (`-0.0013` = `9e-8` rel).
  - Controls: `G_27=7.0`, `Q_H^1=4.0` (`Q_H one-way`; `Q_H^2: m_nb=1,672, n_vorb=66`), non-VT `H_8, H_9, P29_12, P37_12 V_1 = 3.0`, `H_8^2 nbar=[10.532398, 10.605550]`, `H_9^2 nbar=[10.555435, 10.623692]`.
- **Move 33 (`PASS 42/42`, `83506f062`, [`README`](../2026-12-24_move33-h9pow4-schrijver-t31-defect-and-bt-toeplitz/README.md)):**
  - **`33A` (`H_9^{1..3}` exact `CLARABEL` + `H_9^4` partial):**
    - `k=1`: `schrijver=3.30851861`, `single_F1=odd_F1=3.30851854`, `k*gap=0.005020`.
    - `k=2`: `schrijver=10.94717486 (rt=3.308652)`, `single_F1=odd_F1=10.94749607 (3.308700)`, `k*gap=0.009774`.
    - `k=3`: `schrijver=36.22432206 (rt=3.308771)`, `single_F1=36.22715376 (3.308858)`, **`odd_F1=36.22713828 (3.308857) < single_F1`** (`134` vs `133` orbits), `k*gap=0.014302`.
    - `k=4` *(partial, 1200 iters C/OpenMP `TENSOR_ADMM`, `q_tensor_omp.so` `0.159s`/transform, `0.81 s/iter`)*: **`[119.840604, 194.772868]`** (`rt=[3.308651, 3.735787]`, `rp=4.4e-3, rd=2.0e-3`). Open for Anderson-accelerated / 2nd-order dual solver.
  - **`33B` (`T3-1` defect hunt, exact `(7^k-1)/2` antipodal pairs):** **ZERO violations of $7^{-r/3}$** across `D2` (`1.345445x`), `D3` (`0.977927x`), `[7,3]` (`0.844754`, `p_1`), **`[6,3]` (`1.000000` = exact `1/7`)**, `[5,3]` (`0.845921`, `p_2*`), `[10,4]` (`0.844754`, `0.23085101`), `[8,4]` (`None` full-rank hits in 256 SA restarts), and `5/5` `r3_structured`.
  - **`33C` (`BT` Toeplitz towers, `Theta_lin(C_7)` scope ONLY, `8/8` `rt_Dir < 1.0`):** `S41_11_ORIG_r4=[1.06046,1.06046] (0.01468, rt_Dir=0.98847)`, `T2_R2MIN_Bstar_r4=[1.12219,1.12219] (0.02882, 0.97990)`, `T3_R2MIN_Bstar_r6=[1.10657,1.11002] (0.01740, 0.98657)`, `T2_R3MIN_B3_r6=[1.13433,1.15599] (0.02416, 0.98236)`, `S41_11_ORIG_x2_r8=[1.09684,1.10521] (0.01250, 0.98908)`, `T4_R2MIN_Bstar_r8=[1.00891,1.11102] (0.01316, 0.99478)`, `T2_S41_B4_dense_r8=[0.94528,1.08881] (0.01064, 0.99963)`, **`T2_S41_B4_diag_r8=[0.97414,1.08072] (log/r=0.00970 < 0.01, rt_CS_p=0.99529, rt_Dir=0.99858, -0.0245 vs x2)`**.

## 4. Open Seams (`S1`–`S6`) & Explicit Dead-Paths List (Do NOT Rediscover)

- **Open Seams:** **`S1`** (**Active**, all-$n$ $u_1$-face `mu/n` / `||p||_2^2 <= 7^{-2n/3}` / `R_\varphi` / keying-inv Case B) · **`S2`** (**DEPRIORITIZED** after Move 32!) · **`S3`** (global non-PSD / non-positive-map / non-rank Vrana point escaping B16+B38+B39) · **`S4`** (`Q_H` one-way $\vartheta$-tightness, `H_9^4` Schrijver limit, non-periodic lower bounds beyond `C23 d=700`) · **`S5`** (coupled $\vartheta_3^{S_3}$ asymptotics & unrestricted $\alpha^*(C_7^2)\in\{10,11\}$) · **`S6`** (Track M proportional-rank $L_{u_1}^{\otimes(d-k)}\otimes Q_{C_7}^{\otimes k}$ & Track W $C_5[P^*] \le H_6[w] \le C_7^5$).
- **DO NOT RESURRECT:** Buckets `1–51`, `IDel_0..7` & `IDel_1..7^joint`, **`V_d(C_7)` coupled localizer**, **`core_NPA2`**, **fixed-degree `RLT-3`** (`0.824->0.889->0.987`), **additive energy `E_add` AND Gowers `R_{U^3}`** (both killed by `C_5^4` nonlinear keying!), **`vt'_sand/hsand/absdom == vt'`**, **`T4-2`**, **`PHASE 9` PZ**, **`DNN-2`**, `F_p`/division-ring/`II_1` Haemers `minrk`, PSD/positive-map/sub-super-PSD cones (B3,4,10,13,15,29,32,33,38,39), Galois/`A_2` (B9,22,50), `R_full, R_J, R_2`, Gibbs-CE, SDPI (B45).

## 5. Updated Four Post-Move-33 Paradoxes to Crack in Convocation 8

1. **Paradox 1 (`S1` + Repaired FLT `T4-1` + `T2-2a`):** How to prove `mu/n >= c > 0` or `||p||_2^2 <= 7^{-2n/3}` (which **immediately** closes $\Theta(C_7) < \vartheta(C_7)$ via `T2-2a`) or an FLT contradiction using **ONLY keying-invariant structures** (`max_{xi != 0} |phat(xi)|^2`, `1D` affine coset density, `edge_zero` infeasibility, Markov self-coupling `S`, `R_\varphi`) — without fixed-degree `RLT-3`, additive energy, or Gowers `U^3`?
2. **Paradox 2 (`H_9^k` Linear `k*gap` & `odd-F1` Separation vs `V_d(C_7)` Collapse + Seam `S3`):** Why does `H_9^k` resist collapse (`k*gap: 0.00502 -> 0.00977 -> 0.01430`, `odd-F1 < single-F1` at `k=3`) while `V_d(C_7)` collapsed at `r_{3->4} <= 0.00195`? Does $\lim_k \vartheta'(H_9^k)^{1/k} < \vartheta(H_9)$, how do we settle `H_9^4` (analytically or via Anderson/2nd-order dual), and can non-VT / `odd-F1` / infinite-dimensional / Track M (`S6`) mechanisms escape Buckets `16+38+39` (`S3`)?
3. **Paradox 3 (`T3-1` Rigid $7^{-r/3}$ Barrier & `BT` Toeplitz `log/r < 0.01` Asymptotics):** Why are there **ZERO** violations of $7^{-r/3}$ across both arbitrary $u_1$-face distributions (`C_7^{1..6}`) and exact antipodal-pair linear codes (`[6,3]=1/7`, `[7,3]&[10,4]=p_1`, `[5,3]=p_2*`), while `BT` Toeplitz towers push `log(E+*)/r` below `0.01` (`0.00970`)? Can `Thm T3-1a` be strengthened to an all-$n$ `||p||_2^2 <= 7^{-2n/3}` bound, does `log(E+*)/r -> 0` for `BT` towers, and what escapes `Theta_lin`?
4. **Paradox 4 (Under-Explored Seams `S6` Track M / Track W, `S4` Equality / `Q_H` / Beyond `C23`, `S5` Quantum Boundary):** Can Track M proportional-rank $L_{u_1}^{\otimes(d-k)} \otimes Q_{C_7}^{\otimes k}$ (directly coupling `S1` and `S6`), Track W $C_5[P^*] \le H_6[w] \le C_7^5$, `S5` coupled $\vartheta_3^{S_3}$ / $\alpha^*(C_7^2)\in\{10,11\}$, or a genuinely new constructive / equality mechanism (`S4`) crack the corridor?

## 6. Mandatory Protocol & Environment Notes for Every Chair

- Run **both** `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/atlas_query.py --search "<primitives>"` and `PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "<concepts>"` before proposing any mechanism.
- State in **one sentence** which closed Bucket(s) & hidden assumption(s) each proposal breaks.
- Tag exact scope (`Unrestricted Theta(C_7) < vartheta`, `Unrestricted Theta(C_7) = vartheta`, `Theta_lin(C_7) < vartheta`, `Q_H one-way`, `H_9/H_12 asymptotic`, or `Finite-power LB`).
- Provide **2 genuinely novel mechanisms** (`T*-1, T*-2`) with exact equations, calibration check (MUST include **`C_5^4` nonlinear keyed-flat** alongside `C_5^2 G1 / W32.3 / G_27`!), a **sharpest weakest-lemma falsifier** testable in `< 10 s` locally, and a future `wick` 32c CPU follow-up plan.
- **Write ONLY your assigned memo** (`memos/01_T1...` etc.). Do NOT edit `WORKING_STATE.md`, `PLAN.md`, `README.md`, or `campaigns.json`.
- **Local macOS environment:** `numpy`, `scipy`, `cvxpy`, `clarabel`, `scs` are installed. **`sympy` and `ortools` are NOT installed locally — do NOT import them.** Always run with:
  `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`
  Zero multiprocessing, dense `float64` `N <= 500`.
- **Standing `wick` compute rule:** For any heavy follow-up design, always use **all 32 CPU cores (`AMD Ryzen 9 9950X`, `CUDA_VISIBLE_DEVICES=""`)**, preferring **ternary bitshifts + XOR + popcount + `uint8` (`Z/256Z`) kernels** and **$O(N\log N)$ pure-FFT / Dykstra PGA** over dense float matmul.
