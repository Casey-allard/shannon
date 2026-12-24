# Convocation 8 — Chair T3 (Constructive Combinatorics & Equality Theorist)

**Date:** 2026-12-24 · **Chair:** T3 (Post-Move-33 Paradoxes 3 & 4, `T3-1` Defect Barrier, `BT` Asymptotics, & Equality / Constructive Mechanisms)  
**Certified Corridor (Unchanged):** `3.258840066218353` [`Lean`] `<= 3.2588407547461085` [`C23`, `d=700`] `<= Theta(C_7) <= vartheta(C_7) = 3.3176672073940954` (log-gap `0.0178903522`). **Both `<` and `=` remain open.**

---

## 1. Exact Proved Results & Disproofs (Verified Locally, Single-Threaded `-B -W error`)

Every numerical receipt below was computed and verified in this session with `OMP_NUM_THREADS=1 ... CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error` (zero `sympy`/`ortools`, zero shared code with Move 33, zero workspace edits outside this memo).

### 1.1 `Disproof T3-1w` — Convocation 7's Abstract `r*(D)`-Only Lemma Is FALSE on Both `C_5` and `C_7`!

Convocation 7 `T3-1`'s weakest lemma (with A1's corrected Move 33B threshold $q^{-r/e}$, where $e = 2$ for $C_5$ and $e = 3$ for $C_7$) asserted that *for every abstract defect $D \subset \mathbb{F}_q^{d_0} \setminus \{0\}$ with $r^*(D) = r \ge 2$, $\max_{\hat f|_D = 0,\, f \in \Delta} \|f\|_2^2 \le q^{-r/e}$*.

**This abstract lemma is FALSE on BOTH calibration graphs `C_5` and `C_7`:**

| Graph ($q, e$) | Defect $D$ (antipodal pairs) | Exact $r^*(D)$ | Threshold $q^{-r/e}$ | Exact $\max_{\hat f|_D = 0} \|f\|_2^2$ | Ratio vs $q^{-r/e}$ | `b0_err` | Support & Exact Algebraic Form |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **`C_5` (`5, 2`)** | `C5_D3 = {(1,0),(0,1),(1,4)}` (`3` pairs) | **`2`** | `1/5 = 0.200000` | **`0.258359213500`** | **`1.291796×`** | `7.85e-17` | `4` pts: $\frac{5-\sqrt{5}}{10}$ on `(1,1),(2,4),(4,2)`, $\frac{3\sqrt{5}-5}{10}$ on `(4,4)`; $\|f\|_2^2 = \frac{8-3\sqrt{5}}{5}$ |
| **`C_7` (`7, 3`)** | **`D_hex = {(1,0),(2,0),(0,1),(0,2),(1,1),(2,2)}`** (`6` pairs) | **`3`** | `1/7 = 0.142857` | **`0.176108378528`** | **`1.232759×`** | `1.17e-15` | `8` pts (`supp = {(0,6),(1,0),(1,2),(2,3),(2,5),(3,1),(5,3),(5,4)}`, `H = 1.867588`) |
| **`C_7` (`7, 3`)** | `C7_rand6 = {(0,3),(2,6),(2,5),(0,1),(3,5),(2,1)}` (`6` pairs) | **`3`** | `1/7 = 0.142857` | **`0.155451654113`** | **`1.088162×`** | `4.44e-16` | `13` pts (`H = 2.031890`) |
| `C_7` (`7, 3`) | `D_3 = {(1,0),(0,1),(1,3)}` (`3` pairs, **exact Galois!**) | `2` | `0.273276` | `0.267243768254` | `0.977927×` | `6.21e-17` | `4` pts: $\frac{u_1^2, u_1, u_1, 1-u_1^2}{1+2u_1}$; $\|f\|_2^2 = \frac{1+2u_1^4}{(1+2u_1)^2}$ |
| `C_7` (`7, 3`) | `P_1` vertex `{(1,)}` (`1` pair, `r* = 1`) | `1` | `0.522758` | `0.367677784448` | `0.703342×` | `1.53e-16` | `3` pts (`(2,5,6)`): $\frac{1-2u_1^2, u_1+u_1^2, u_1+u_1^2}{1+2u_1}$ *(note: `1.345445×` was vs $7^{-2/3}$, NOT $7^{-1/3}$!)* |

*(Bonus algebraic identity discovered: **`D_3`'s optimal weights live identically in $\frac{1}{1+2u_1}\mathbb{Z}[u_1]$** — `(u_1^2, u_1, u_1, 1-u_1^2)/(1+2u_1)` on `(1,6), (2,2), (4,3), (6,6)`, verified to `6.21e-17` — and **`C5_D3`'s live in $\mathbb{Q}(\sqrt{5})$**, verified to `7.85e-17`!)*

*(Additional exact `P_2` & `F_7^3` baselines: on `C_5^2` full `P_2` (`|D|=4` pairs, `r*=2`), `max ||f||_2^2 = 0.200000 = 1.000000×`; on `C_7^2` full `P_2` (`|D|=12` pairs, `r*=4`), `max ||f||_2^2 = 0.061196529729 = 0.819453×` (`supp = 25`); on `F_7^3` 4-pair `r*=2` circuits `{e1,e2,e3,v4}`, only `(1,1,2)` (`0.237902 = 0.870557×`) and `(3,3,3)` (`0.267244 = 0.977927×`) avoid `r*=1`.)*

### 1.2 `Theorem T3-1b` (Complementary Covering Duality, `proved`) — Why `C5_D3` & `D_hex` Do NOT Break $\|p\|_2^2 \le q^{-(e-1)n/e}$

Let $q = 2e + 1$ be an odd prime (`C_5: (5,2)`, `C_7: (7,3)`). For any antipodal-pair set $D \subseteq \mathbb{P}^*(\mathbb{F}_q^k)$ (pairs $\pm v$), let $D^c$ be its complement and define the **complementary covering number**:
$$n^*(D) \;:=\; \min\Bigl\{n \ge 0 : \exists\, c_1, \dots, c_n \in \mathbb{F}_q^k \;\text{ s.t. }\; \forall v \in D^c,\; \exists j \in [n],\; |v \cdot c_j|_q = e\Bigr\}.$$
Then:
1. An $[n, k]$ linear code $S \le \mathbb{F}_q^n$ realizes $D(S) \subseteq D$ **if and only if** $n \ge n^*(D)$.
2. Taking the union of an $n^*(D)$-column cover of $D^c$ and an $r^*(D)$-column cover of $D$ covers all of $\mathbb{F}_q^k \setminus \{0\}$ in $n^*(D) + r^*(D)$ columns. By the Eisenstein $\mathfrak{p}$-adic Flat-Top Theorem (`2026-12-19` `Thm 4`),
   $$\mathbf{n^*(D) + r^*(D) \;\ge\; e \cdot k} \qquad \bigl(\text{strictly strengthening } r^*(D) \ge ek - n\bigr).$$
3. **Exact break criterion for $\|p_{S,f}\|_2^2 \le q^{-(e-1)n/e}$:** A defect $D$ breaks the $L^2$ threshold at length $n = n^*(D)$ **if and only if**
   $$\max_{\hat f|_D = 0,\, f \in \Delta(\mathbb{F}_q^k)} \|f\|_2^2 \;>\; q^{-(ek - n^*(D))/e} \;=\; q^{-r_{\mathrm{real}}(D)/e}, \qquad r_{\mathrm{real}}(D) := ek - n^*(D) \;\le\; r^*(D).$$

**Exact verification on BOTH counterexamples — both miss tight realizability by *exactly 1 pair*!**
- **`C5_D3` (`q=5, k=2`):** `|D^c| = 9`, max covered by `2` cols = **`8/9`**, so **`n^* = 3, r^* = 2, n^* + r^* = 5 > 4`**, giving $r_{\mathrm{real}} = 1$ (`0.258359 = 0.577709 × 5^{-1/2} < 1`).
- **`D_hex` (`q=7, k=2`):** `|D^c| = 18`, max covered by `3` cols = **`17/18`**, so **`n^* = 4, r^* = 3, n^* + r^* = 7 > 6`**, giving $r_{\mathrm{real}} = 2$ (`0.176108 = 0.644434 × 7^{-2/3} < 1`).
- **`C7_rand6` (`q=7, k=2`):** `|D^c| = 18`, max covered by `3` cols = **`17/18`**, so **`n^* = 4, r^* = 3, n^* + r^* = 7 > 6`**.
- *(Direct embedding check at `k = 3`: `C_5 [4,3]` SA covering `D^c(C5_D3)` stalled at `miss = 1/59`, and `C_7 [6,3]` SA covering `D^c(D_hex)` stalled at `miss = 1/165` — both missing by exactly `1` pair!)*

### 1.3 `Proposition T3-1c` — Exhaustive Realizable Defect Census on `[3, 2]_7`, `[4, 3]_5`, and `[3, 2]_5`

Up to $\mathrm{GL}(k, q)$, every rank-$k$ $[k+1, k]$ linear code has the exact form $[I_k \mid c]$. Exhaustive enumeration (`task-42`, `10.85 s`) gives:
- **ALL `23/23` distinct `[3, 2]` codes over $\mathbb{F}_7$ (`r = 3`, threshold `1/7`):** **ZERO violations!** Maximum is `1/7 = 0.1428571429` (`1.000000×`), attained by `11/23` codes (every code whose `D` contains a full 1D line $L = \{\pm v, \pm 2v, \pm 3v\}$).
- **ALL `57/57` distinct `[4, 3]` codes over $\mathbb{F}_5$ (`r = 2`, threshold `1/5`):** **ZERO violations!** Maximum is `1/5 = 0.2000000000` (`1.000000×`), attained by `35/57` codes.
- **ALL `10/10` distinct `[3, 2]` codes over $\mathbb{F}_5$ (`r = 1`, threshold `5^{-1/2}`):** **ZERO violations!** Maximum is `0.3527864045` (`0.788854×`), and `c = (1, 1)` realizes `C5_D3` (`0.2583592135 = 0.577709×`)!

*(Why `C_7 [3,2]` never broke `1/7`: `D_hex` is strictly blocked from `[3,2]` by $n^*(D_{\mathrm{hex}}) = 4$.)*

### 1.4 `Proposition BT-DirectSum-Gap` (`Theta_lin(C_7)` Scope Only — Paradox 3b Resolved!)

Move 33C found `T2_S41_B4_diag_r8` pushes `log(E_+*)/r` to **`0.00970 < 0.01`** (`E_+* <= 1.08072`, `-0.0245` below direct sum `S41_11_ORIG_x2_r8 = 1.10521`). **Exact `CLARABEL` (`1e-11`) replay on `R2_MIN` (`r=2`), its exact direct sum `R2_MIN_x2` (`r=4`), and `S41_11_ORIG` (`r=4`) reveals three critical structural facts:**

| Code (`r`) | `E_+*` | `log(E_+*)` | `log(E_+*)/r` | `rt_CS_primal` | `rt_Dir(h*)` | **Exact LP `rt_Dir*`** (`1 + E[h*]`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `R2_MIN` (`2`) | `1.170372` | `0.15732` | `0.07866` | `0.977215` | `0.961041` | **`0.923772` (`= \sqrt{\overline\vartheta_7^5/49}`, `2.109916`)** |
| `R2_MIN_x2` (`4`, direct sum) | `1.247371` | `0.22104` (`1.405×`) | **`0.05526`** | `0.977364` | `0.961041` | **`0.923772`** (`4.45175 = \overline\vartheta_7^2`) |
| `S41_11_ORIG` (`4`) | `1.060463` | `0.05870` | `0.01468` | `0.993896` | `0.988468` | **`0.980132`** (`5.64168`) |
| `S41_11_ORIG_x2` (`8`, Move 33C) | `1.10521` | `0.10004` (`1.704×`) | **`0.01250`** | `0.99394` | `0.98908` | *exact `0.980132` by mult.* |
| `T2_S41_B4_diag_r8` (`8`, Move 33C) | `<= 1.08072` | `<= 0.07763` | **`<= 0.00970`** | `0.99529` | `0.99858` | *open for `wick` LP!* |

1. **`log(E_+*)/r` drops strictly even on trivial direct sums** (`R2_MIN -> R2_MIN_x2`: `0.07866 -> 0.05526`; `S41 -> S41_x2`: `0.01468 -> 0.01250`)! The decay of `log(E_+*)/r` below `0.01` is **NOT** a proof that `Theta_lin -> vartheta` — it reflects `E_+*` growing sub-multiplicatively (`1.405×` and `1.704×` in $\log$ rather than `2×`).
2. **Exact optimal $\mu$ anatomy on `R2_MIN_x2` (`CLARABEL`):** **`97.49%`** of optimal $\mu$ mass sits on the **cross-set $(Z_1 \times Z_1^c) \cup (Z_1^c \times Z_1)$** (`0.48745` each, `126` pairs each), only `1.80%` on $Z_1^* \times Z_1^*$, and `0.71%` on axes. Three natural analytic ansätze **all fail** on direct sums:
   - `F`-tensor (`\prod (1 + Y_0/sc_0)`): blows up (`57.29 -> 879 -> 10809` on `R2_MIN`).
   - `CS`-opt symmetric elementary polynomial: blows up (`1.67 -> 3.26 -> 8.28` on `R2_MIN`).
   - Uniform `UNIF(Z \ {0})`: exact multiplicative base $\gamma = F_0^r S_{\mathrm{full}} / 7^{2r}$ satisfies $\gamma^{1/r} = \mathbf{1.3907}$ (`R2_MIN`), `1.3870` (`R3_MIN`), `1.4445` (`BT4*`), **`1.4873`** (`S41_11_ORIG`) $> 1$.
3. **Exact `rt_CS` vs LP-optimal `rt_Dir*` separation:** `rt_CS = ((1 + (F_0^r - 1)/\sqrt{E_+^*})/F_0^r)^{1/r} \to E_+^{*\,-1/(2r)}`, so sub-exponential `E_+*` kills `CS` (`rt_CS -> 1`). By contrast, the **true linear-program dual**
   $$\mathrm{rt}_{\mathrm{Dir}}^*(C_M) \;:=\; \min_{h \ge 0} \left(\frac{1 + \mathbb{E}_{\mathrm{core}}[h]}{F_0^r}\right)^{1/r} \quad\text{s.t.}\quad -\mathbb{E}_{\mathrm{core}}\!\bigl[h(u)\cos(2\pi u \cdot z/7)\bigr] \ge 1 \;\; \forall z \in Z \setminus \{0\}$$
   is **strictly multiplicative** on direct sums (`1 + E[h*] = \overline\vartheta_7` exact on `R2_MIN`, `\overline\vartheta_7^2` on `R2_MIN_x2`), **`0.980132` on `S41_11_ORIG`** (`1.7×` deeper below `1.0` than `rt_Dir(h*) = 0.988468`, and `3.3×` deeper than `rt_CS = 0.993896`), and does **NOT** rely on `E_+*`!
4. **What escapes `Theta_lin` without hitting `IDel_k^joint` collapse:** `Theta_lin` assumes a single linear subspace $C_M$ with a global zero-set $Z$. Nonlinear keyed-flat coset codes (like `C_5^4` keyed-flat: `(a, 2a, b, 2b + phi(a))` with even nonlinear $\phi(a) \in \{0, 3, 2\}$) shatter linear subspace structure AND kill `E_add` / `R_{U^3}` while preserving `max_{xi!=0} |phat|^2 = 1` and `1D` affine coset density `1`. Escaping `Theta_lin` therefore requires **keying-invariant `S1` bounds** (`max |phat|^2`, `1D` affine coset density, `edge_zero` infeasibility, `T2-2a`) or **`S6` Track M**, NOT `Z`-set Fourier duality.

### 1.5 Exact `Q_H` Structural Invariants Verified Locally (`S4`)

Constructing $Q_H = C_7^{\boxtimes 3} / H$ ($H = \langle(1,2,3)\rangle$) explicitly as $\mathrm{Cay}(\mathbb{F}_7^2, S)$ (`|S| = 26, |S^c| = 22`):
- **`omega(Q_H) = alpha(Q_Hbar) = 8`** exact (`chi_f(Q_Hbar) = 49/8 = 6.125`), **`alpha(Q_H) = omega(Q_Hbar) = 4`** exact (`60` size-4 IS containing `0`, `0` size-5 IS), `11` distinct eigenvalues (`min = -6.405813, max = 26`), `Hoffman = 9.686066 >> vt(Q_H) = 5.216755`.
- Every nonzero generator $s \in S^c$ yields an explicit **7-cycle** $(0, s, 2s, \dots, 6s)$ in $\overline{Q_H}$ (since $7s \equiv 0 \pmod 7$), proving $\alpha(C_7; \overline{Q_H}) = 7$ exact.
- Greedy `I_30` in $C_7^3$ projected mod $\langle(1,2,3)\rangle$ spreads across `26` cosets (`[2,2,2,2,1^22]`, `170` edges in `Q_H`); best over 10 orientations of $H$ (`(1,4,2)`) compresses to `20` cosets (`[4, 2^7, 1^{12}]`), showing optimal `C_7^3` codes are genuinely **multi-coset, non-`Q_H`-independent**.

---

## 2. Prior-Art Query Receipts (Mandatory Dual Lookup Run Before Finalizing)

| Exact Query | Diagnostic Result |
|---|---|
| `atlas_query.py --open-seams` | `S1`–`S6` confirmed (`S2` deprioritized post-Move 32; `S1, S3, S4, S5, S6` active). |
| `atlas_query.py --search "quotient"` / `"substitution"` | Bucket `48` (`H3 -> Q_H` kill) + `S4` (`Q_H` one-way, row-dependent beyond `d=700`). |
| `archive_search.py "D_hex" "n*(D)" "complementary covering" "BT-DirectSum"` | `8` hits (`Stage22C2`, `P18-2`, `CATALYST_DIMENSION`, `fi4-prover`); **zero** prior hits on `D_hex`, `C5_D3`, `n*(D) + r*(D) >= ek`, or `BT-DirectSum` cross-set `Z_1 × Z_1^c`. |
| `archive_search.py "direct sum" "S41_11_ORIG" "E_+*" "var"` | `8` hits (`Move 33C`, `Conv 7 BT-Parseval`); **zero** prior hits on exact `rt_Dir*(LP)` multiplicativity or `97.49%` `(Z_1 × Z_1^c)` concentration. |
| `archive_search.py "H_9[w]" "H_9bar" "M_k(H_9)" "Q_H^2" "21"` | Confirmed Conv 7 `T3-2` was **wounded** by A1 (`05_A1_conv7_redteam_audit.md`) — **NOT re-proposed here!** |
| `archive_search.py "transversal" "keyed" "Q_H" "fiber"` | `8` hits (`Move 9`, `Conv 2 T1-C2-L`, `Conv 4`); **zero** prior hits on compatible-shift Cayley graph $\overline{\Gamma_T}$ or $\alpha(G; \overline{\Gamma_T})$. |

---

## 3. Proposal `T3-1` — Dual-Space $n^*(D)$-Tight Defect-Code Hunting (`n^*(D) + r^*(D) = ek`) & Direct `rt_Dir*(LP)` `BT` Check

- **Scope Tag:** **`Unrestricted Theta(C_7) < vartheta`** (adversarial counterexample hunt against `||p||_2^2 <= 7^{-2n/3}`, paired with a `Theta_lin(C_7) < vartheta` sub-track on `rt_Dir*(LP)`).
- **Broken Closed Bucket(s) & Assumption(s) (1 sentence):** This escapes `2026-12-19` `Thm 4` (flat-top), `Thm 6` (Galois symmetry), `Move 26B` (PSD Fejér), `Move 24B` (`IDel_k^joint`), AND Convocation 7 `T3-1`'s flawed abstract `r*(D)`-only filter (`Disproof T3-1w`!) by optimizing **jointly** over non-line defects $D$ and their exact **complementary covering number** $n^*(D)$ at the Eisenstein-tight boundary $n^*(D) + r^*(D) = ek$.

### 3.1 Exact Construction & Equations

Given $D \subset \mathbb{P}^*(\mathbb{F}_7^k)$ (antipodal pairs $\pm v$), define the **exact break margin**:
$$\Delta_{\mathrm{break}}(D) \;:=\; \log_7\!\left(\max_{\hat f|_D = 0,\, f \in \Delta(\mathbb{F}_7^k)} \|f\|_2^2\right) \;+\; \frac{3k - n^*(D)}{3}.$$
- By `Thm T3-1b`, a defect-modulated linear code $p_{S,f} \in \mathcal{P}_{n^*(D)}(C_7^{\boxtimes n^*(D)})$ **unconditionally violates** `||p||_2^2 <= 7^{-2n/3}` **if and only if** $\Delta_{\mathrm{break}}(D) > 0$.
- **Why search $D$-space directly instead of blind code-space SA (Move 33B)?** Move 33B minimized $|D(S)|$, which biases toward *low-defect* codes (like `D_3`, `|D|=3`, `0.9779×`), **completely missing** higher-cardinality non-line defects like **`D_hex` (`|D|=6`, `1.2328×` vs `7^{-r*/3}`!)** where non-symmetric Fourier cancellation boosts $\|f\|_2^2$ sharply above $7^{-r^*/3}$!
- **Exact `T3-1` target classes:**
  1. Non-line defects $D \subset \mathbb{P}^*(\mathbb{F}_7^k)$ with `n^*(D) = 3k - r_{\mathrm{real}}` at `(n, k) = (6, 3), (7, 3), (8, 4), (9, 4), (10, 4)` (especially `D` containing a `D_hex`-type 6-pair planar core extended to $k = 3, 4$ with mixed $z \neq 0$ columns — breaking direct-sum padding!).
  2. **Simultaneous `BT` sub-track (`Theta_lin` scope):** Evaluate exact **`rt_Dir*(LP)`** (NOT `E_+*`!) on `T2_S41_B4_diag_r8`, `T2_S41_B4_dense_r8`, `T4_R2MIN_Bstar_r8`, and `S41`-Toeplitz towers at `r = 6, 8` to test whether `rt_Dir*(LP)` stays bounded strictly below `1.0` (`<= 0.9801`?) even as `log(E_+*)/r < 0.01`.

### 3.2 Calibration Check (MANDATORY Quartet + `C_5^4` Keyed-Flat)

| Target | Result Under `T3-1` |
| :--- | :--- |
| **`C_5^2 G1`** | `[2, 1]` $D = \emptyset$, `(n^*, r^*) = (2, 0)`? Wait: $B_0(C_5^2)$ has `n^* = 2, r^* = 2, sum = 4 = 2k`, exact $\Delta_{\mathrm{break}} = 0.000000$ (`1.000000×`). |
| **`C_5^4` nonlinear keyed-flat** | `size = 25 = 5^2`, `||p||_2^2 = 1/25 = 5^{-2}` (**exact $\Delta_{\mathrm{break}} = 0.000000$** — NOT over-killed!). `C5_D3` caught cleanly by `Thm T3-1b` (`n^* = 3, r^* = 2, sum = 5 > 4`, $\Delta_{\mathrm{break}} < 0$). |
| **`W32.3` / `G_27`** | Scope is a counterexample hunt inside $\mathcal{P}_n$ (does NOT assert a graph-invariant UB $\Phi(C_7) < \vartheta(C_7)$); `W32.3` and `G_27` (`Theta <= 7 < 9`) are untouched. |
| **`[3,2]_7` / `[4,3]_5`** | Exhaustive `23/23` and `57/57` censuses give exact $\max \Delta_{\mathrm{break}} = 0.000000$ (`1.000000×`). |

### 3.3 Sharpest Weakest-Lemma Falsifier (`< 10 s` Local) + `wick` 32c Plan

- **Weakest lemma:** *For every $q \in \{5, 7\}$ and every subset $D \subseteq \mathbb{P}^*(\mathbb{F}_q^k)$, $\Delta_{\mathrm{break}}(D) \le 0$* (i.e., `n^*(D) = ek - r_{\mathrm{real}}` forces $\max_{\hat f|_D = 0} \|f\|_2^2 \le q^{-r_{\mathrm{real}}/e}$).
- **Local `< 10 s` falsifier:**
  1. Exhaustively test `C_5 [5, 3]` (`r_{\mathrm{real}} = 1`) and `C_5 [6, 4]` (`r_{\mathrm{real}} = 2`, using `[I_4 | c_1, c_2]`!) for **any** non-line $D(S)$ with $\max \|f\|_2^2 > 5^{-r_{\mathrm{real}}/2}$ (`C_5` sanity: **if `C_5` itself produces $\Delta_{\mathrm{break}} > 0$ at `[6, 4]`, then `||p||_2^2 <= q^{-(e-1)n/e}` is false even on `C_5`, proving `S1` must restrict to `mu`-minimizers rather than all of $\mathcal{P}_n$!**).
  2. Test `C_7` non-line `[6, 3]` codes of the form `[I_3 | c_1, c_2, c_3]` with **no** full 1D line in $D(S)$ (`D` size `6..12` pairs) — win if **any** achieves `||f||_2^2 > 1/7 = 0.142857`.
  3. Solve exact `rt_Dir*(LP)` via dual `max_{mu >= 0} sum mu s.t. -C mu <= 1` on `BT6_r3min_sp_8` (`r = 6`) — win (for `Theta_lin`) if `rt_Dir* <= 0.980`, kill (for `rt_Dir*` floor) if `rt_Dir*` climbs monotonically above `0.988` toward `1.0`.
- **`wick` 32c + `uint8 Z/256Z` plan:** Pack `F_7^3` (`171` pairs = `3 × uint64`) and `F_7^4` (`1,200` pairs = `19 × uint64`) kill tables into cache-resident bitsets across all 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`). Run **two-objective SA** directly optimizing `n_miss(D^c)` and LP-estimated `||f||_2^2` (instead of raw `|D|`) on `[6,3], [7,3], [8,4], [9,4], [10,4]` over $\mathbb{F}_7$ and `[6,4], [8,5]` over $\mathbb{F}_5$, plus pure-FFT primal-dual Frank-Wolfe for **`rt_Dir*(LP)`** on all `r = 8` Move 33C towers (`T2_S41_B4_diag_r8`, `T2_S41_B4_dense_r8`). **A single realizable $\Delta_{\mathrm{break}} > 0$ on `C_7` permanently refutes `||p||_2^2 <= 7^{-2n/3}` on $\mathcal{P}_n$; a single $\Delta_{\mathrm{break}} > 0$ on `C_5` proves `T2-2a`'s hypothesis cannot hold globally on $\mathcal{P}_n(C_5)$!**

---

## 4. Proposal `T3-2` — Compatible-Shift Keyed Blowup $\alpha(G \boxtimes H) \ge |T| \cdot \alpha(G;\, \overline{\Gamma_T})$ & Multi-Fiber `Q_H` Lifting

- **Scope Tag:** **`Unrestricted Theta(C_7) = vartheta` / `Asymptotic LB > C23` (with `Q_H one-way` link)** — strictly generalizes `C_5^4` nonlinear keyed-flat and `Q_H` quotient lifts without duplicating Conv 6 `T3-1/T3-2` or Conv 7 `T3-2` (`H_9[w]`/`M_k(H_9)`).
- **Broken Closed Bucket(s) & Assumption(s) (1 sentence):** This escapes `NonPerronBarrier.lean` (single nonnegative Perron transfer matrix), `Move 21C`'s Poisson-packing collapse (`D -> 1.0 < 1.011972`), and standard linear-quotient `Q_H` lifting (`7^k |B|`, capped at `28 < 33` and `1,029 < 1,120`) by allowing a **non-independent** base $U \subseteq V(G)$ whose adjacent vertices are separated by a **nonlinear homomorphism $\phi : G[U] \to \overline{\Gamma_T}$** into the compatible-translate Cayley graph of a template $T \subseteq \mathbb{F}_7^{d_2}$.

### 4.1 Exact Construction & Equations

For any finite Cayley graph $H = \mathrm{Cay}(A, S_H)$ (`A = \mathbb{F}_7^{d_2}`, closed ball $B_H = S_H \cup \{0\}$) and any independent set $T \subseteq A$ of $H$, define the **compatible-shift graph**:
$$\overline{\Gamma_T}(H) \;:=\; \mathrm{Cay}\Bigl(A,\; A \setminus \bigl((T - T) + B_H\bigr)\Bigr)$$
(two shifts $\delta, \delta' \in A$ are adjacent in $\overline{\Gamma_T}(H)$ iff the translates $T + \delta$ and $T + \delta'$ are **disjoint and completely non-adjacent** in $H$). For any graph $G$, define the **induced-homomorphism independence number**:
$$\alpha\bigl(G;\; F\bigr) \;:=\; \max\bigl\{|U| : U \subseteq V(G),\;\exists\,\text{homomorphism }\phi : G[U] \to F\bigr\}.$$

**Theorem T3-2a (Compatible-Shift Keyed Blowup, `proved`).** For **every** graph $G$, every abelian Cayley graph $H$, and every independent set $T \in \mathcal{I}(H)$:
$$\alpha(G \boxtimes H) \;\ge\; |T| \cdot \alpha\bigl(G;\; \overline{\Gamma_T}(H)\bigr),$$
realized explicitly by the **keyed set** $I(U, T, \phi) := \{(u,\, v + \phi(u)) : u \in U,\; v \in T\}$. *(Proof: for distinct $(u, v+\phi(u)), (u', v'+\phi(u'))$: if $u = u'$, then $v \neq v'$ are non-adjacent in $H$ by translation invariance; if $u \neq u'$ and $u \not\sim_G u'$, they are non-adjacent in $G \boxtimes H$; if $u \sim_G u'$, then $\phi(u) \sim_{\overline{\Gamma_T}} \phi(u')$, so $T + \phi(u)$ and $T + \phi(u')$ have no edge or overlap in $H$. $\square$)*

**Immediate Asymptotic Consequence (`S4` + `Q_H`):** Setting $G = C_7^{\boxtimes d}$, $H = C_7^{\boxtimes d_2}$, and taking $T \in \mathcal{I}(C_7^{\boxtimes d_2})$ gives the **exact asymptotic lower bound**:
$$\Theta(C_7) \;\ge\; \Bigl(|T| \cdot \alpha\bigl(C_7^{\boxtimes d};\; \overline{\Gamma_T}(C_7^{\boxtimes d_2})\bigr)\Bigr)^{1/(d + d_2)} \quad\text{and}\quad \Theta_{\mathrm{hom}}\bigl(C_7;\; \overline{\Gamma_T}\bigr) \;\le\; \Theta(C_7).$$
In particular, the exact **`Q_H` quotient** arises as the special case $d_2 = 3, T = H_3 = \langle(1,2,3)\rangle$ (`|T| = 7`), where **$\overline{\Gamma_{H_3}}(C_7^{\boxtimes 3}) \cong \overline{Q_H}$** (`49` verts, $\omega(\overline{Q_H}) = 4$, $\alpha(\overline{Q_H}) = 8$, $\chi_f(\overline{Q_H}) = 6.125$)!

**Multi-Template / Asymmetric Extension (linking `C_5^4` keyed-flat + `Track W`):** Replace constant $T$ by a **finite template library** $\mathcal{T} = \{T_1, \dots, T_m\} \subseteq \mathcal{I}(H)$ with vertex weights $w(i) = |T_i|$, forming the **weighted compatibility graph** $\overline{\Gamma_{\mathcal{T}}}(H)$ on $\{(i, \delta) : i \in [m], \delta \in A\}$ with edge $(i,\delta) \sim (j,\delta') \iff (T_i + \delta) \cap N_H[T_j + \delta'] = \emptyset$. Then:
$$\alpha(G \boxtimes H) \;\ge\; \max_{\phi : G[U] \to \overline{\Gamma_{\mathcal{T}}}(H)} \sum_{u \in U} w\bigl(\phi_1(u)\bigr)!$$
When $m = 1, U = I_5, \phi(u) \in \mathbb{F}_5^2$ nonlinear, this **is** `C_5^4` nonlinear keyed-flat (`25 = (\sqrt{5})^4`); when $G = C_7^d$ and $\mathcal{T}$ consists of **partial sub-cosets / `Track W` `C_5[w]` fibers** (e.g. sizes `{1, 2, 3, ..., 7}` in $C_7^3$ or `C_7^5`), **every `u` can trade fiber weight `|T_i|` for extra compatible neighbors!** (Notice `I_10` in $C_7^2$ is literally a size-`7` subset $U = V(C_7)$ using template library $\mathcal{T} = \{\text{size } 1, \text{size } 2\}$: `3*2 + 4*1 = 10` — **NOT** achievable by a single template `T`!)

### 4.2 Calibration Check (MANDATORY Quartet + `C_5^4` Keyed-Flat)

| Target | Exact Check Under `T3-2` |
| :--- | :--- |
| **`C_5^2 G1`** | $G = C_5, H = C_5, T = \{0\}$: $\overline{\Gamma_{\{0\}}} = C_5$, $\alpha(C_5; C_5) = 5 \implies \mathbf{5 = \alpha(C_5^2)}$ exact! |
| **`C_5^4` nonlinear keyed-flat** | Exact special case of `T3-2a`: $G = C_5^2, H = C_5^2, T = I_5, U = I_5$, nonlinear $\phi(a, 2a) = (0, \phi_0(a))$ (`size = 25 = (\sqrt{5})^4` exact!). |
| **`Q_H` (`S4`, `one-way`)** | Exact special case $d_2 = 3, T = H_3 \implies \overline{\Gamma_{H_3}} = \overline{Q_H}$ (`49v`, $\alpha(C_7; \overline{Q_H}) = 7$ exact via `7s = 0` Cayley 7-cycles). |
| **`W32.3` / `G_27` / `C23`** | Pure constructive lower-bound family (always $\le \Theta(G \boxtimes H) \le \vartheta(G)\vartheta(H)$); sound on `G_27` (`<= 7 < 9`) and `W32.3`. Target to beat: `C23 = 3.2588407547461085` (equivalently `4.944147` in `Q_H` units). |

### 4.3 Sharpest Weakest-Lemma Falsifier (`< 10 s` Local) + `wick` 32c Plan

- **Weakest lemma:** *Does a small multi-template library $\mathcal{T} = \{T_1, \dots, T_m\}$ (e.g., all orbits of size `<= 7` independent sets in $C_7^2$ or $H_3$-punctured sub-cosets of size `5, 6, 7` in $C_7^3$) achieve **strictly higher** weighted induced homomorphism number $\sum_{u \in U} w(\phi_1(u))$ on $G = C_7^2$ (`d_1 + d_2 = 4, 5`) or **strictly higher** asymptotic rate via `T`-periodic shifts on $Q_H^{\boxtimes k}$ (`k = 2, 3`) than single-template `Q_H` (`28 / 1,029`) and `C_7^{d_1+d_2}` benchmarks (`108 / 367`)?*
- **Local `< 10 s` falsifier:**
  1. On `G = C_7, H = C_7^2` (`343` verts): take `T_3 = {(0,0),(0,2),(0,4)}` (`|T_3|=3`, `28` compatible shifts in $\mathbb{F}_7^2$ — **verified locally!**). Compute exact `omega(Gamma_{T_3}_bar)` and check whether $\mathcal{T} = \{T_3, \text{size-}4, \text{size-}5, \text{size-}6\}$ yields a weighted 7-cycle in $\overline{\Gamma_{\mathcal{T}}}(C_7^2)$ beating `33` (`C_7^3`) — Wait: `I_33` on `C_7^3` has fiber sum `33` over `7` verts (`5+5+5+5+5+4+4` or `6+5+...`)! Extracting `I_33`'s exact 7-fiber template library $\mathcal{T}_{33}$ tests immediately whether $\mathcal{T}_{33}$ transfers to a **larger** `G = C_7^2` (`49v`) weighted homomorphism exceeding `367` (`C_7^5`)!
  2. **Clean kill** for `T`-fixed `Q_H` homomorphism (`T = H_3`): if `alpha(C_7^2; Q_H_bar) <= 15` (`7 * 15 = 105 < 108`), then constant-fiber `Q_H`-keying cannot beat `I_108` at `d = 5` and must move immediately to multi-template $\mathcal{T}$ (sizes `{4, 5, 6, 7}`) or higher `d_2 = 5` (`C_7^5` templates).
- **`wick` 32c + `uint8 Z/256Z` plan:** Encode `C_7^3` (`343v`), `C_7^5` (`16,807v`), and `Q_H^{\boxtimes 2}` (`2,401v`) / `Q_H^{\boxtimes 3}` (`117,649v`, pure `Z_7^6` Cayley `uint8` shift table + `XOR/POPCOUNT` bitsets) across all 32 CPU cores (`CUDA_VISIBLE_DEVICES=""`). Search: (1) **weighted** `C_7^2 \to \overline{\Gamma_{\mathcal{T}}}(C_7^3)` (`d = 5`, benchmark `>= 368`) and `C_7^3 \to \overline{\Gamma_{\mathcal{T}}}(C_7^3)` (`d = 6`, benchmark `>= 1,198`); (2) exact **row-dependent** switching matrices extracted from `d = 5..6` multi-template libraries $\mathcal{T}$ (generalizing `C23 d = 700` into certified JSR lower bounds); and (3) `alpha(Q_H^{\boxtimes 3})` (`117,649v`, benchmark `>= 121` to pass `C23` threshold `4.944147`).

---

## 5. Summary Matrix (Zero Hard-Ban Violations, Zero Finite-Power Trophy Drift)

| ID | Scope Tag | Core Finding / Mechanism | Broken Wall(s) / Assumption(s) | `< 10 s` Falsifier |
| :--- | :--- | :--- | :--- | :--- |
| **`Disproof T3-1w`** | `Unrestricted` (`P_n` lemma audit) | **Kills Conv 7 `T3-1`'s abstract `r*(D)`-only lemma** on BOTH `C_5` (`C5_D3`: `1.291796×`) & `C_7` (`D_hex`: `1.232759×`, `C7_rand6`: `1.088162×`); exact `Q(u_1)` weights for `D_3` | Abstract `r*(D)` ignores `comp(D)` covering cost | *Verified locally to `<= 1.17e-15`.* |
| **`Thm T3-1b` + `Prop T3-1c`** | `Unrestricted` (`proved` + exhaustive) | `n*(D) + r*(D) >= ek`; exact break criterion $\Delta_{\mathrm{break}}(D) > 0$. Both `C5_D3` (`8/9`) and `D_hex` (`17/18`) miss by `1` pair. All `23/23` `[3,2]_7`, `57/57` `[4,3]_5`, `10/10` `[3,2]_5` satisfy $\Delta_{\mathrm{break}} \le 0$. | Replaces weak `r*(D) >= ek-n` with exact realizability duality | *Verified locally (`task-42`, `10.85 s`).* |
| **`Prop BT-DirectSum-Gap`** | `Theta_lin(C_7) < vartheta` | `log(E_+*)/r` shrinks even on **trivial direct sums** (`R2_MIN: 0.0787->0.0553`, `S41: 0.0147->0.0125`); `97.49%` of optimal `mu` sits on `Z_1 × Z_1^c ∪ Z_1^c × Z_1`; `UNIF(Z\{0})` blows up (`\gamma^{1/r} = 1.39..1.49`). **Exact multiplicative LP `rt_Dir*` = `0.923772` (`R2_MIN`), `0.980132` (`S41`)** — beats `rt_CS` by `3.3×`! | Separates `CS` decay (`E_+* -> 1`) from true `Theta_lin` LP gap; identifies `C_5^4` nonlinear keying as `Theta_lin` escape | Run exact `rt_Dir*(LP)` on `BT6_r3min_sp_8` & Move 33C `r=8` towers (`< 0.980` vs `-> 1.0`). |
| **`T3-1`** | `Unrestricted Theta(C_7) < vartheta` | Dual-space **`n*(D)`-tight defect hunting** maximizing $\Delta_{\mathrm{break}}(D)$ directly (plus `C_5 [6,4]` sanity test & `rt_Dir*(LP)` `BT` sub-track) | `Thm 4` (flat-top), `Thm 6` (Galois), `Move 26B` (Fejér), Move 33B's `min |D|` bias | `C_5 [6,4]` (`r_{\mathrm{real}}=2`) and `C_7 [6,3]` non-line `[I_3|c1,c2,c3]` ($\Delta_{\mathrm{break}} > 0$?). |
| **`T3-2`** | `Unrestricted Theta = vartheta` / `LB > C23` (`Q_H one-way`) | **Compatible-shift keyed blowup** $\alpha(G \boxtimes H) \ge |T| \cdot \alpha(G; \overline{\Gamma_T}(H))$ & multi-template $\mathcal{T}$ extension (unifies `C_5^4` nonlinear keyed-flat, `Q_H` where $\overline{\Gamma_{H_3}} = \overline{Q_H}$, and `I_10` / `Track W` fiber trading) | `NonPerronBarrier.lean`, `Move 21C` Poisson collapse, rigid single-fiber `Q_H` lifting (`28 / 1,029`) | Extract `I_33` 7-fiber library $\mathcal{T}_{33}$ on $C_7^2$ (`>= 368`?) and test `alpha(C_7^2; Q_Hbar)` (`>= 16`?). |
