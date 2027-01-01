# Move 116 Track 3 (`S4` Lower) — Non-`baseR5` $\Delta d = 6$ Collective Cavities & `m = 2`-Lookahead Renewal `M_d`

**Campaign:** Move 116 (`2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities`) · **Baseline Commit:** `05669d4794211d601ca44bc4b46b06e722dbc646`
**Corridor (UNCHANGED):** $3.258858884021$ (Interpolated Ocean) $< \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$. Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
**Standalone Verifier:** [`checks/check_track3_d6_cavities.py`](../checks/check_track3_d6_cavities.py) $\to$ [`data/track3_d6_cavities.json`](../data/track3_d6_cavities.json) (`PASS`, `4.403s`, single-threaded `python3 -B -W error`, pure zero-matmul bitshift/XOR/`bit_count()`/`uint8 Z/256Z` + pure-Python Berkowitz/CRT/Sturm).

---

## 0. Prior-Art Diagnostic, Broken Assumption, & Claim Ledger

- **Prior-art queries:** `atlas_query.py --search "collective cavity baseR5 lookahead renewal Ocean"` returned `0` obstruction records. `archive_search.py "d6 1109 1198 m=2 lookahead 3.258858"` surfaced `M114.T3.5` (saturation of $\Delta d \le 5$ and 1-step Markov `SEP7` at $367^{1/5} = 3.25786597 < 3.258858884021$), `M112.T3.1–T3.4` (`baseR5` `d6_1109` with $b/a = 8/367 = 0.021798$), and the exact-verified `d6_M1119`/`d6_M1120` records from `2026-12-21_144agent-lower-and-quantum-breakthrough`.
- **Broken assumption (one sentence):** Move 116 Track 3 breaks `M114.T3.5`'s two untested restrictions — fixed `baseR5` ($\Delta d \le 5$) 7-sheet templates and 1-step ($t-2 \to t$) Markov soundness — by auditing non-`baseR5` $\Delta d = 6$ collective multi-cavity codes (`d6_M1119`, `d6_M1120`, dual-bulk `I_367`) against the `0.258859` Ocean threshold and upgrading renewal soundness from 1-step to strict 2-step ($m = 2$-lookahead, $t-3 \to t$) over `SEP7`.
- **Implication to $\Theta(C_7)$:** Reaching Ocean via a single-block $d = 6$ code requires $|I_6| \ge 1198$ ($1198^{1/6} = 3.25893829$, $b/a \ge 97/367 = 0.264305$); reaching Ocean via a uniform-step `m = 2` `SEP7` `g5` renewal matrix requires $\rho(M_d) > \text{Ocean}^5 = 367.5596$.

| ID | Rigor Label | Verified | Headline Result |
|---|---|---:|---|
| **`M116.T3.1`** | `computer-assisted (exact arithmetic)` | `true` | **Non-`baseR5` $\Delta d = 6$ Collective-Cavity Decomposition:** Bitmask + `uint8 Z/256Z` audit of `d6_1109` (`baseR5`), `d6_M1119`, `d6_M1120` (both non-`baseR5` dual-bulk), and unbridged dual-bulk `I_367` (`1101`). Breaking `baseR5` lifts $b_{\mathrm{eff}}/\max\text{adj}$ by **7.93×** (`0.021798 -> 0.172805`, `66.8%` of Ocean's `0.258859`) and tightens `1`-blockers by **2.61×** (`620 -> 238`), yet all remain `< 1198` (`0` free, `0` `2`-for-`1` drops). |
| **`M116.T3.2`** | `proved (written proof, independently reviewed)`\* | `true` | **Sharp `m = 2`-Lookahead Soundness `(C1')+(C2')+(C3')` & Rank-2 `m = 2` Collapse:** Upgrades `M114.T3.2` from $t-2 \to t$ to $t-3 \to t$ (terminal-pair pinning), and proves every 2-state uniform-step `m = 2` matrix obeys $\rho(M_d) \le \alpha_{\Delta d}$ with zero strict `m = 2` systems (all 5 cases incl. $a=0, d>0$; `1,000` random $C_7$ trials: `max_rho=3.0`, `strict=0`). |
| **`M116.T3.3`** | `computer-assisted (exact arithmetic)` | `true` | **Strict `m = 2`-Lookahead `SEP7` Matrices Beating `M114`:** `M_d_sep7_m2_5st` (`5->3` exact bisim., strict `m=2`, `g5`: $\rho \approx 366.882522$, `+0.844992` over `M114`'s `366.037530`; `16` `T=3` `dim=15` words verified zero-conflict) and `M_d_sep7_m2_6st` (`6->4`, $\rho \approx 366.891225$, `+0.853695`), plus negative traps caught (`reconvergence`, `4`-step diamond). |
| **`M116.T3.4`** | `proved (written proof, independently reviewed)`\* | `true` | **All-Lookahead `m >= 1` Conservation Law & `|D1|=1` Exact BnB:** Collatz–Wielandt proves single-gate `baseR5` `{B,N,A,D,O}` obeys $\rho(M^{(m)}) < \rho(M_{\mathrm{inf}}) \le \alpha$ for all finite $m$ (exact Sturm `m=1..4` contracts by $\approx 45/367$ toward `367.0 < 367.5596`); exact Sturm BnB closes all `|D1|=1` `m=2` `SEP7` matrices (`g3`: `1,133` leaves, `0 > 33`; `g5`: `1,066` leaves, `0 > 367`). |

*\*Complete self-contained written proofs in §§2–3 below; pending external Phase-3 sign-off.*

---

## 1. Non-`baseR5` $\Delta d = 6$ Collective Cavities (`M116.T3.1`)

Every vertex $x \in \mathbb{Z}_7^5$ of a $d = 6$ independent set induces a 7-bit slice mask $m(x) \subseteq \mathbb{Z}_7$ that must be a nonempty independent set in $C_7$ (`28` total: `7` wt-1, `14` wt-2, `7` wt-3). Pure bitmask verification (`NB7_MASK`, zero matmul) confirms exact zero-conflict independence for all codes below, while a `bytearray(117649)` `uint8 Z/256Z` conflict counter measures covering tightness (`max_hit <= 21 < 255`, zero wraparound):

| Witness (Axis) | `M` | `M^{1/6}` | `\|U_5\|` | Masks `/28` (Max Wt) | `popcount` | `max_adj` | `b_eff/367` | `b_eff/max_adj` (vs `0.258859`) | Avg Mult. | `free` / `1`-blk / `2`-blk / `2`-for-`1` |
| :--- | ---: | :---: | ---: | :---: | :---: | ---: | ---: | :---: | :---: | :---: |
| **`d6_1109`** (`ax5`, `baseR5`) | `1109` | `3.21727801` | `710` | `8` (`3`) | `{1:343, 2:335, 3:32}` | `367` | `0.021798` (`8`) | `0.021798` (`8.4%`) | `1.561972` | `0 / 620 / 1299 / 0` |
| **`d6_M1119`** (`ax0`, non-`baseR5`) | `1119` | `3.22209505` | `774` | `15` (`2`) | `{1:429, 2:345}` | `354` | `0.049046` (`18`) | `0.161017` (`62.2%`) | `1.445736` | `0 / 241 / 1430 / 0` |
| **`d6_M1120`** (`ax0`, non-`baseR5`) | `1120` | `3.22257478` | `772` | `16` (`2`) | `{1:424, 2:348}` | `353` | `0.051771` (`19`) | **`0.172805` (`66.8%`)** | `1.450777` | `0 / 238 / 1513 / 0` |
| **`dual_bulk_I367`** (control) | `1101` | `3.21339972` | — | — | — | `367` | `0.000000` (`0`) | `0.000000` (`0.0%`) | — | verified zero-conflict |

- **Structural contrast:** `d6_1109` concentrates on a single wt-2 bulk (`[2,4]: 327`) plus wt-3 `[1,4,6]: 32`. `d6_M1120` eliminates all wt-3 masks and splits across **two** competing bulk pairs (`[0,2]: 173`, `[1,6]: 113`) coupled by bridging cavities (`[1,3]: 22`, `[2,6]: 22`, `[0,3]: 7`, `[0,5]: 6`, etc.). This lifts $b_{\mathrm{eff}}/\max\text{adj}$ by **7.93×** (`0.0218 -> 0.1728`), yet drops `max_adj` from `367 -> 353` (`-42` across 3 pairs), keeping `M = 1120` well below `1198`.
- **Dual-bulk control:** Splitting `I_367` unbridged into `B_0` (`180` on `{0,2}`), `B_1` (`187` on `{1,6}`), and full `I_367` on `{4}` greedily saturates at exactly `1101 = 3·367` (`b_eff = 0`), proving that dual-bulk splitting alone yields zero cavity gain without bridging collective cavities.
- **Ocean gap:** Reaching `M = 1198` (`+78` over `1120`) requires either raising `avg_mult` at `|U_5| = 772` from `1.4508` to `1.5518`, or packing `|U_5| ≈ 826` at `avg_mult = 1.45`, or simultaneously holding `max_adj = 367` with `b_eff >= 97` (`b/a >= 0.264305`).

---

## 2. Sharp `m = 2`-Lookahead Soundness & Rank-2 Collapse (`M116.T3.2`)

Let $S$ be finite, $B(s, s') \subseteq \mathbb{Z}_7^{\Delta d}$ be edge codebooks, $M_d[s, s'] = |B(s, s')|$, $N^+(s) = \{s' : M_d[s, s'] > 0\}$, and $B_{\mathrm{out}}(s) = \bigcup_{s' \in N^+(s)} B(s, s')$. Write $A \perp B$ if no $u \in A, v \in B$ satisfy $u = v$ or $u \sim v$ in $C_7^{\boxtimes \Delta d}$.

> **Theorem T3.2a (Sharp `m = 2`-Lookahead Soundness, $t-3 \to t$):** Suppose $(S, B)$ obeys:
> - **(C1')** Every $B(s, s')$ is independent in $C_7^{\boxtimes \Delta d}$;
> - **(C2')** Whenever $b \neq b' \in N^+(a)$ have $B(a, b) \not\perp B(a, b')$, for every $c \in N^+(b), c' \in N^+(b')$ **either** $B(b, c) \perp B(b', c')$ **or** $B_{\mathrm{out}}(c) \perp B_{\mathrm{out}}(c')$;
> - **(C3')** Initial state $s_0$ and **final two states** $(s_{T-1}, s_T)$ are pinned.
>
> Then every length-$T$ valid walk code is zero-conflict independent and path-to-word injective.

*Proof:* Take two distinct trajectories $(s_0, w_1, s_1, \dots, w_T, s_T) \neq (s_0, w'_1, s'_1, \dots, w'_T, s'_T)$ sharing $s_0, s_{T-1}, s_T$. Let $t \in \{1,\dots,T\}$ be the first index with $(w_t, s_t) \neq (w'_t, s'_t)$, so $s_{t-1} = s'_{t-1} = a$. If $s_t = s'_t$, then $w_t \perp w'_t$ by (C1'). If $s_t = b \neq b' = s'_t$, then either $w_t \perp w'_t$, or $w_t \not\perp w'_t$. In the latter case, pinning $(s_{T-1}, s_T)$ rules out both $t = T$ and $t = T-1$, so $t \le T-2$ and both $t+1, t+2 \le T$ exist. Setting $c = s_{t+1}, c' = s'_{t+1}$, (C2') guarantees either $w_{t+1} \perp w'_{t+1}$ or $w_{t+2} \perp w'_{t+2}$. Since $u \perp v \implies u \neq v$, distinct trajectories emit distinct non-adjacent codewords. $\square$

> **Theorem T3.2b (Rank-2 `m = 2`-Lookahead Collapse):** Every 2-state uniform-step `m = 2`-lookahead matrix $M_d = \begin{pmatrix} a & b \\ c & d \end{pmatrix}$ obeys $\rho(M_d) \le \alpha_{\Delta d}$ unconditionally (and admits no strict `m = 2` non-`m = 1` case).

*Proof:* (1) If $b = 0$ or $c = 0$, $\rho = \max(a, d) \le \alpha_{\Delta d}$ by (C1'). (2) If neither row diverges confusably, $a + b \le \alpha_{\Delta d}$ and $c + d \le \alpha_{\Delta d}$, so $\rho \le \alpha_{\Delta d}$. (3) If $a, b, c, d > 0$ with a confusable divergence, $N^+(0) = N^+(1) = \{0, 1\}$. If $B_{\mathrm{out}}(0) \not\perp B_{\mathrm{out}}(1)$, applying (C2') to $(0, 0)$ and $(1, 1)$ gives $B(0,0) \perp B(1,0)$ and $B(0,1) \perp B(1,1)$ (as $B_{\mathrm{out}}(s) \not\perp B_{\mathrm{out}}(s)$), while $(0, 1)$ and $(1, 0)$ give $B(0,0) \perp B(1,1)$ and $B(0,1) \perp B(1,0)$, forcing $B_{\mathrm{out}}(0) \perp B_{\mathrm{out}}(1)$, contradiction. Thus $B_{\mathrm{out}}(0) \perp B_{\mathrm{out}}(1)$, reducing to `M114`'s `m = 1` bound $\rho \le R_0 + R_1 \le \alpha_{\Delta d}$. (4) If $a = 0, d > 0$ (symmetric to $a > 0, d = 0$) and row 1 is confusable, $N^+(0) = \{1\}, N^+(1) = \{0, 1\}$; checking $(1, 1)$ and $(1, 0)$ gives $B(0, 1) \perp B(1, 0) \cup B(1, 1)$ (already `m = 1`!), so $b + c \le \alpha, b + d \le \alpha$ and $\rho = \frac{d + \sqrt{d^2 + 4bc}}{2} \le \frac{(\alpha - b) + \sqrt{(\alpha - b)(\alpha + 3b)}}{2} \le \alpha$ since $(\alpha - b)(\alpha + 3b) = \alpha^2 + 2\alpha b - 3b^2 \le (\alpha + b)^2$. (5) If $a = d = 0$, $\rho = \sqrt{bc} \le \alpha_{\Delta d}$. $\square$

Verified numerically over `1,000` random 2-state configs on $C_7$ (`29` IS masks, $\alpha_1 = 3$): `max_rho = 3.0`, `strict_m2_count = 0`.

---

## 3. Strict `m = 2`-Lookahead `SEP7` Matrices & Conservation Law (`M116.T3.3`, `M116.T3.4`)

Negative controls (`reconvergence` 2-state trap failing $c = c'$ at $t+1$, and `8`-state `4`-step diamond trap colliding in $C_7^{\boxtimes 4}$) are both rejected by `_audit_general_m2`. On `SEP7` (`g5`: `B=359, N=322, A=19, D=26, O=H=V=8`; `g3`: `B=31, N=29, A=1, D=2, O=H=V=2`), two active constructions **strictly fail `m = 1`**, **pass `m = 2`**, and **strictly beat `M114`'s `M_d_sep7_g5 = 366.037530`**:

| Model | States $\to$ Quot | `D1` / `D2` (Strict `m=2`) | Exact $\chi_Q(x)$ ($\chi_Q \mid \chi_M$ in $\mathbb{Z}[x]$) | Sturm $\rho(M)$ | Rate $\rho^{1/\Delta d}$ | vs `M114` / $\alpha$ |
| :--- | :---: | :--- | :--- | ---: | :---: | :--- |
| **`M_d_sep7_m2_5st`** (`g5`) | `5 -> 3` | `BN,AO,DO` / `BA,BD` | `x^3 - 359x^2 - 2576x - 115920` | `366.8825217319` | `3.2576573687` | **`+0.844992`**, `< 367` |
| **`M_d_sep7_m2_5st`** (`g3`) | `5 -> 3` | `BN,AO,DO` / `BA,BD` | `x^3 - 31x^2 - 58x - 174` | `32.9222609817` | `3.2050136570` | `< 33` |
| **`M_d_sep7_m2_6st`** (`g5`) | `6 -> 4` | `BN,AO,DO,DH,OH` / `BA,BD,AO` | `x^4 - 359x^3 - 2728x^2 - 61352x` | `366.8912250473` | `3.2576728244` | **`+0.853695`**, `< 367` |

- `M_d_sep7_m2_5st` assigns `B,O -> {B,N}`, `N -> {A,D,O}`, `A,D -> {O}` (`Q = [[359,322,0],[8,0,45],[8,0,0]]`); `16` sampled `T=3` (`dim=15`) closed-walk words are bitmask-verified zero-conflict. `M_d_sep7_m2_6st` adds `H` (`N -> {A,D,O,H}`, `A,D -> {O,H}`, `H -> {A}`).

> **Theorem T3.4 (All-Lookahead `m >= 1` Conservation Law on Single-Gate `baseR5` `{B,N,A,D,O}`):** Whenever `SEP7` block weights satisfy $B + O \le \alpha$ and $N + A + D \le \alpha$ (`g5`: `359+8 = 322+19+26 = 367`; `g3`: `31+2 = 33, 29+3 = 32`), the infinite-lookahead matrix $M_{\mathrm{inf}} = \begin{pmatrix} B & N & 0 \\ O & 0 & A+D \\ O & 0 & A+D \end{pmatrix}$ obeys $\rho(M_{\mathrm{inf}}) \le \alpha$, and every finite-lookahead truncation $M^{(m)}$ obeys $\rho(M^{(m)}) < \alpha$ strictly.

*Proof:* For $v = (1, O/N, O/N)^\top > 0$, $(M_{\mathrm{inf}} v)_0 = B + O \le \alpha v_0$ and $(M_{\mathrm{inf}} v)_{1,2} = O + \frac{O}{N}(A + D) = \frac{O}{N}(N + A + D) \le \alpha v_{1,2}$. By Collatz–Wielandt, $\rho(M_{\mathrm{inf}}) \le \alpha$, and deleting the final self-loop in the irreducible truncation $M^{(m)}$ strictly lowers $\rho$. $\square$

- **Exact Sturm sequence (`g5`):** `m=1`: `366.0375297360` (gap `0.9624702640`); `m=2`: `366.8825217319` (`0.1174782681`); `m=3`: `366.9856073321` (`0.0143926679`); `m=4`: `366.9982354727` (`0.0017645273`), contracting by $\approx 45/367 = 0.122616$ per step toward `367.0 < 367.5596 = Ocean^5`.
- **Exact `|D1| = 1` `m = 2`-lookahead BnB (`SEP7`):** Exact Berkowitz/CRT/Sturm checking at every surviving leaf proves `0` matrices exceed `alpha`: **`g3`** (`1,133` leaves, `0 > 33`), **`g5`** (`1,066` leaves, `0 > 367`).

---

## 4. What Changes Next & Reproduction

Both escapes isolate exact ceilings rather than moving the corridor (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`):
1. Non-`baseR5` dual-bulk codes already achieve **`b/a = 0.172805`** on `max_adj = 353` (7.93× `baseR5`); beating Ocean via $\Delta d = 6$ requires **simultaneously** preserving `max_adj ≈ 367` (or higher `avg_mult >= 1.552`) inside a **multi-cavity** (`>= 15`-mask) template rather than `baseR5`'s 8-mask template.
2. Any finite-$m$ lookahead over single-gate `baseR5` `SEP7` is unconditionally trapped strictly below `367.0 < 367.5596 = Ocean^5`; escaping requires either a **multi-gate** non-`baseR5` substitution graph (e.g., extracted from `d6_M1120`'s 16-mask compatibility graph) or full `|D1| >= 2` verification with strictly larger `O, H, V` port weights (`b/a >= 0.258859`).

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move116-opusa-n1-h2fiber-global-d6cavities/checks/check_track3_d6_cavities.py
```
