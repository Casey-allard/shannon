# Convocation 6 — Shared Blackboard Brief (Post-Move-18 Ground Truth)

_Date: 2026-12-24 · Exact starting sheet for Chairs T1–T4, A1, and A2. Do NOT duplicate closed buckets (`1–51`) or Convocation 5 killed items without naming the exact broken assumption._

## 1. Certified Corridor (Unchanged — Both Branches Open)

$$\Theta(C_7) := \lim_{n\to\infty} \alpha(C_7^{\boxtimes n})^{1/n} = \lim_{n\to\infty} M_{\max}\!\big((\mathbb{R}/3.5\mathbb{Z})^n\big)^{1/n}$$

- **Lean 4 pure-kernel LB:** `3.258840066218353` (`ShannonC7/Main.lean`, 74 files, 20,010 thms, `0 sorry`).
- **Audited `d=700` `C23` LB:** `3.2588407547461085` (local Cycle24A `3.2588407547489267`; external row-dependent report `3.258840854198368...`).
- **Lovász $\vartheta$ UB:** `3.3176672073940954` ($\overline\vartheta_7 := \vartheta(\overline{C_7}) = 2.109916264437976\dots$; $F_0 = \vartheta_7^2/7 = 1.5724165...$). Log-gap: `0.0178903522`.
- **Key benchmarks:** Classical $\alpha(C_7^d)$: `d=1:3, 2:10, 3:33, 4:>=108, 5:>=367, 6:>=1120, 7:>=3686, 8:>=12143, 10:>=134753`. Exact-$\mathbb{Q}$ synchronous quantum: $\alpha_q(C_7^2)=\alpha_{qc}(C_7^2)=10$, $\alpha_q(C_7^3)\le\alpha_{qc}(C_7^3)\le 35 < 36.5173$ (unrestricted $\alpha^*(C_7^2)\in\{10,11\}$ open). Quotient `Q_H` (49v, $\vartheta=5.216755$, exact $\alpha(Q_H^2)=21$; **one-way only:** $\Theta(Q_H)=\vartheta(Q_H)\implies\Theta(C_7)=\vartheta(C_7)$). `H_8 <= C_7` (`Paley(17)`): pinch `3.301694`. `Track W`: $P^* = C_5[359,19,8,8,348] \le H_6[w] \le C_7^5$ (equality $\implies \Theta(C_7)\ge 3.2589102 > \mathrm{C23}$; strict inequality seals $H_6$ and gives non-$\vartheta$ Vrana point on $C_5[q]$, NOT directly $\Theta(C_7)<\vartheta(C_7)$).

## 2. Verified Outcomes of Moves 12–18 (Post-Convocation 5)

- **Move 12 (`PASS 78/78`):** Tracial SOS word anatomy. `T_2^tr(Q_H)=4.00002=alpha`; `C_5^2=5.000`; `G_24` (`alpha=5 < Las2=5.000 < alpha_tr=6`). `Cbar_7^2`: `4.0556 = 4 + 0.0222(Las2) + 0.0333(NC)`. `C_7^2`: `10.0635 = 10 + 0.0142 + 0.0493`.
- **Move 13 (`PASS 8/8, 5/5, 7/7`):** Bit-sliced `C_7^5` (`7.9M` kicks) & `U_lowe_K6..K8` (`62.6M` kicks) hold at `367`. `Theta_lin` axioms: verified `A1, A2(1–2), A3, B2, G1`; refuted `A2(3)`.
- **Move 14 (`PASS 18/18` — Two Unconditional Theorems):**
  - **Thm 14-1 (Bucket 51 `IDel` SEALED):** $D_{\mathrm{int}}(7,n)^{1/n}\to\vartheta(C_7)$ (`n>=8`; `n=11`: rate `3.266376 > C23`) & `C_5` (`n>=13`).
  - **Thm 14-2 (`A-stab` PROVED):** $\sup_{U\text{ 2D}}\Phi_2(U,j) \le 0.544988 < 0.545 < \beta_0 = 0.554958132$ (`9,036` leaves, 60-digit `Decimal`).
- **Move 15 (`PASS 32/32`):** **Thm 15-1** exact all-$r$ Poisson/gap identity $\Phi(U,j) = \beta_0 - \frac{a_1}{2}\pi_1 - \frac{a_2}{2}\pi_2 - \frac{\bar\vartheta_7}{2}\Pr_{\mu_W}(x_j=\pm 1) \le \beta_0$; `wick` max dual `0.544578`, max ef `0.527268` (`H_5`). Route B: `phi*` LP & 1-shot `s`-tilts lose strictly to `q*`. `Cbar_7^2 | T2_3IS_8 = 4.03563` vs comm `Las3 = 4.00071`.
- **Move 16 (`PASS 19/19`):** **Thm 16-2** exact Positive-$L^2$ duality: $\vartheta'(G_S)\le\alpha_{\mathrm{tr}}(G_S)\le 1 + (F_0^r-1)/\sqrt{E_+^*(S)}$, $E_+^*(S):=\min_{\mu\in\mathcal{P}_{\mathrm{sym}}(Z)}\mathbb{E}_p[(Y_\mu)_+^2]$ (CS floor `(1+E_-)^2/Pr+` captures `80–96%`). On `Y8_neg` (`r=8, 5.76M`v): `E+*=2.24555`, `rt_CS=0.95229`, `rt_Dir=0.92547`. `Cbar_7^2`: `3IS_16=4.02657` (`d>=38`), `3IS_24=4.01798` (`d>=56`).
- **Move 17 (`PASS 13/13`):** **Thm 17-1** exact cube-syndrome collision identity $f_0^{(S)}(z)=\sum_{Px=z, x\in\{-1,0,1\}^{2r}}\beta_0^{\|x\|_0}$ (`t=0` excess `8.2–89.9x`, `t>=4` `<1x`). Exhaustive `r=2` census (`2,401 -> 1,000 ef -> 448 |Z|>0 -> 4 classes`): global min `E+*=1.170372` (`[[1,3],[2,2]]`), `M_H5` max `1.301127`. `Cbar_7^2 | T2_3IS_30 = 4.017111` (hard plateau `-0.00087` vs `24/30`, cert `const_M=4.017065`, **`d_min>=59`**, `dc` rises to `0.0085`) vs comm `Las3=4.000036`.
- **Move 18 (`PASS 38/38`):**
  - **Honest `zh_sub` audit:** Move 17's `100%` `zh_sub` exactness was **full-Core coverage** (`M_H5: 5/5`, `S41-11 ORIG: 65/71`, `S41-11 Edm: 79/79`), NOT sparsity; on `Y6_neg` (`r=6`), union is `958/1080` (`88.7%`) while `k<=8` sparse covers are infeasible (`k=16` gives `rt=1.264`).
  - **`core_type_L2` (`h(xi)=g(w_1,w_2)>=0`) `6/6` through `Y8_neg` (`r=8`):** `M_H5: 0.9626`, `S41-11 ORIG: 0.9995`, `S41-11 Edm: 0.9779`, `Y6_neg: 0.9906`, `th_219 Edm: 0.9999`, **`Y8_neg (13,640->82 types): 0.9936`**. All 4 monotone/exp 2–3p tilts collapse to `const` for `r>=4` because `g*` is **non-monotone** (zeroes small-`w_1`/high-`w_2`, spikes on rare even-`w_1` high-`w_2` like `(2,10),(2,8)` on `Y8_neg`).
  - **Exhaustive `r=3` census (`7^9 = 40,353,607 -> 12,799,392 ef -> 11,193,792 |Z|>0 -> 603 classes`):** min `E_2*=1.110302`, min **`E+*=1.108022`** (`[[1,0,6],[3,1,5],[3,2,1]]`, `n_Z=64, n_core=40, R2=0.7061`), max `E+*=3.779640`. **`core_type_L2` `< 1` on `603/603` (`100%`)**, worst `rt_CS=0.995682`.
  - **Quartic `T_4^tr` on `Cbar_7^2`:** `pal4 = (0,a,0,a)` (`0.01%–0.20%` trace) and `4IS = (0,a,b,c)` (`1.1%–2.1%` trace) are **INERT** (`T2_3IS_16_pal4=4.02738`, `d_min>=37`; `C_5^2=4.99990`; comm `Las3=4.00146`, `pal4=16.31%`).

## 3. Open Seams (`S1`–`S6`) & Already-Killed Items (Do NOT Rediscover)

- **6 Open Seams** (`python3 -B scripts/atlas_query.py --open-seams`): `S1` all-$n$ $u_1$-face entropy gap / surviving $R_\varphi$; `S2` asymptotic exact-$\mathbb{Q}$ 3-color tracial NPA-2 (`exp206`/`exp211`; note Move 2 `S2_COLLAPSE` `r_{2->3}=0.4142`); `S3` global non-PSD / non-positive-map / non-rank Vrana point escaping Buckets `16+38+39`; `S4` `Q_H` $\vartheta$-tightness & high-$d$ lower bounds; `S5` coupled $\vartheta_3^{S_3}$ asymptotics & unrestricted $\alpha^*(C_7^2)\in\{10,11\}$; `S6` Track M (`L_{u1}^{\otimes(d-k)}\otimes Q_{C7}^{\otimes k}`) & Track W (`C_5[P^*]`).
- **51 Closed Buckets + Conv 5 Kills:** `IDel` (B51), `F_p`/division-ring/`II_1` Haemers `minrk` (B2,16,46), PSD/positive-map/sub-super-PSD cones (B3,4,10,13,15,29,32,33,38,39), Galois norms / `A_2` (B9,22,50), `R_full, R_J, R_2`, Gibbs-CE, SDPI (B45), `T1 Arch 2` (`W_41` 25,723 bicliques), 2-block `T4-DenseV`/`th_219`, `T2-C5-1` literal `gamma_k`, `T2-C5-2` Markov core.

## 4. Three Diagnostic Paradoxes to Crack in Convocation 6

1. **Paradox 1 (Route B Scaling):** Does `min E_+*(M)` decay toward `1.0` (`1.1704` at `r=2` -> `1.1080` at `r=3` -> `1.0605` `S41-11 ORIG` at `r=4`), or grow exponentially (`1.30 -> 1.44 -> 1.66 -> 2.25`) after Edmonds/3-block re-pairing — and can Positive-$L^2$ / `core_type_L2` lift **beyond linear codes** to unrestricted `Theta(C_7)`?
2. **Paradox 2 (Non-monotone `g*(w_1, w_2)`):** Why does `core_type_L2` beat `1.0` on `603/603` at `r=3` and `6/6` through `Y8_neg` (`r=8`, `166x` compression) while EVERY monotone/exponential 2–3p tilt collapses to `const` for `r>=4`?
3. **Paradox 3 (`Cbar_7^2` `4.0171` & Unrestricted `Theta(C_7)`):** Why do tracial duals zero out `pal4` (`0.01%–0.20%`) and barely touch `4IS` (`1.1%–2.1%`) while `delta_comm` stays rigidly at `0.006–0.0085` — AND what genuinely NEW mechanism attacks **unrestricted $\Theta(C_7)$** (either `< \vartheta` or `= \vartheta`) outside Buckets `1–51`?

## 5. Mandatory Protocol for Every Chair

- Run **both** `scripts/atlas_query.py --search` and `scripts/archive_search.py` on every candidate name AND its mathematical primitives before finalizing.
- State in one sentence which closed Bucket(s) & assumption(s) each proposal breaks.
- Tag exact scope (`Unrestricted Theta(C_7) < vartheta`, `Unrestricted Theta(C_7) = vartheta`, `Theta_lin(C_7) < vartheta`, `Q_H one-way`, or `Finite-power LB`).
- Provide **2 genuinely novel mechanisms** with exact equations and a **sharpest weakest-lemma falsifier** testable in `< 10 s` locally.
- Local compute hygiene: `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1`, `/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`, zero multiprocessing, dense `<= 343x343`, `< 80 MB` RAM.
