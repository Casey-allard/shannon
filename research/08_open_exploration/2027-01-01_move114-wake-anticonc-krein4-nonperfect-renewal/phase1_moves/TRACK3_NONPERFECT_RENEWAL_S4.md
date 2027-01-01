# Move 114 Track 3 (`S4` Lower) — Non-Perfect $k \ge 3$-Level Base Unions + Rank-$\ge 2$ Multi-State Renewal `M_d` & Demand-Scoped Bisimulation

**Campaign:** Move 114 (`2027-01-01_move114-wake-anticonc-krein4-nonperfect-renewal`) · **Baseline Commit:** `788a7a9cab02e480f1a69e13ec8349a13cbedc59`
**Corridor (UNCHANGED):** $3.258858884021$ (Move 101 Interpolated Ocean, `computer-assisted (exact arithmetic)`) $< \Theta(C_7) \le \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} = 3.3176672073940954$ (`proved (Lean)`). Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.
**Standalone Verifier:** [`checks/check_track3_nonperfect_renewal.py`](../checks/check_track3_nonperfect_renewal.py) $\to$ [`data/track3_nonperfect_renewal.json`](../data/track3_nonperfect_renewal.json) (`PASS`, single-threaded `python3 -B -W error`, dense `float64` cap `N <= 500`, zero `multiprocessing`/`sympy`/`ortools`).

---

## 0. Prior-Art Lookup, Broken Assumptions, Implication, & `agy` Council Log

### 0.1 Prior-Art Diagnostic (`atlas_query.py` & `archive_search.py`)
- **`atlas_query.py --open-seams` & `--search` (`"non-perfect base union multi-state renewal Markov bisimulation"`):** Audited `S4` (packing / lower bound, `B48`/`B56`/`B57`/`B105`/`B131`/`B185`) and confirmed `0` prior obstruction records for non-perfect $k \ge 3$ base unions combined with demand-scoped bisimulated Markov renewal matrices.
- **`archive_search.py` (`"Perfect-Graph Collapse renewal matrix Ocean"`, `"bisimulation Perron renewal Markov"`, `"baseR5 F-LB0 F-LB2 field_fluid_pos1"`):** Retrieved `ShannonC7/NonPerronBarrier.lean`, Move 113 `M113.T3.2` (`Perfect-Graph Collapse` & 1D-interface dilution `+8.00% -> +0.0475%`), Move 112 `M112.T3.4` (`baseR5` / `G_v` saturation), Move 100 `G126.md` (requiring explicit compatible codes per state for matrix recurrences), Move 5 (`JSR` switching on $H \boxtimes \overline{H} \boxtimes C_7$), and Seminar 3 `Theorem F-LB0` ($\vartheta(\Gamma_7, w_5) < 367.85 \implies 3.25937$).
- **Closed Buckets & Hidden Assumptions Broken (One Sentence):**
  Move 114 Track 3 breaks **`M113.T3.2` (`Perfect-Graph Collapse` on 2-level unions $U_1 \sqcup U_2$)** and **`NonPerronBarrier.lean` / `M112.T3.4` (1D $\mathbb{Z}_7$-interface dilution)** by constructing explicitly non-perfect $k \ge 3$-level base unions ($C_7^3..C_7^6$, induced $C_7$ & $C_5$ odd holes) together with rank-$\ge 2$ multi-state boundary-switching renewal matrices `M_d` ($c_{11} > 0$) reduced via exact demand-scoped bisimulation ($M_d P = P M_{\mathrm{quot}}$), pruned by exact primal seam-witness BnB, and audited for 1-step Markov ($t-2 \to t$) soundness and exact Berkowitz+CRT+Sturm Perron roots.

### 0.2 Implication Challenge to $\Theta(C_7)$
- **Quantifiers & Exact Rate After All Costs:**
  - *Positive branch:* Any 1-step Markov-sound (`(C1)+(C2)+(C3)`) multi-state renewal matrix $M_d$ of uniform coordinate step $\Delta d$ (or variable-step transfer matrix $M_d(z)$ at $z = R^{-\Delta d_u}$) with a strongly connected component / pinned closed-walk rate $\rho(M_d)^{1/\Delta d} > 3.258858884021$ certifies $\Theta(C_7) \ge \rho(M_d)^{1/\Delta d} > \text{Ocean}$ unconditionally (with zero amortized overhead as walk length $T \to \infty$).
  - *Obstruction branch:* Proving the Rank-2 Uniform-Step Collapse Theorem ($\rho(M_d) \le \alpha_{\Delta d}$ for all 2-state 1-step Markov $M_d$), certifying via exact BnB that 1-step Markov `SEP7` (`g5` and `g3`) saturates at $367^{1/5} = 3.257866$ and $33^{1/3} = 3.207534$, and verifying that $\Delta d \in \{2, 3, 5\}$ delayed-separation chains saturate below Ocean (`3.217827`, `3.217278`, `3.258021 < 3.258858884021`) leaves the certified corridor unchanged (`3.258858884021 < Theta(C_7) <= 3.3176672073940954`) and isolates the exact escape requirements ($\Delta d \ge 6$ collective cavities $b/a \ge 0.258859$ or $m \ge 2$ lookahead / non-`baseR5` variable-step renewal).

### 0.3 Cross-Family `agy` Council Log (Separate From Mathematical Evidence)
- **Tool Execution Log:**
  - Round 1 (`gemini-4-neon-medium` $\times$ `claude-opus-5-5-medium`, `--no-server --disable-slash-commands --mode plan --print-timeout 180s` in isolated `mktemp -d` dirs, cleaned immediately): both timed out at `180s` (`EXIT_CODE=3`, `print_timeout`).
  - Round 2 (`gemini-4-neon-low` $\times$ `claude-opus-5-5-low`, `--no-server --disable-slash-commands --mode plan --print-timeout 180s` in isolated `mktemp -d` dirs, cleaned immediately): **`gemini-4-neon-low` completed (`EXIT_CODE=0`, 1m11s)** and **`claude-opus-5-5-low` completed (`EXIT_CODE=0`, 1m07s)**.
- **Key Cross-Family Synthesis Adopted & Independently Proved:**
  1. Both models independently identified the exact 1-step Markov soundness condition `(C1)+(C2)+(C3)` (and Opus formulated the general $S \times S$ pair-graph diamond-free characterization alongside concrete 2-state and 3-step diamond non-Markov traps).
  2. Gemini proved the **Rank-2 Uniform-Step Collapse Theorem** ($\rho(M_d) \le \alpha_{\Delta d}$ for all 2-state uniform-step 1-step Markov matrices, with or without $c_{11} > 0$), motivating our $N \ge 3$-state ($\mathbb{Z}_7^2$ 50-state bisimulated to $3 \times 3$ and $4 \times 4$ quotients) constructions that strictly beat $\alpha_2 = 10$.
  3. Both stressed that $\alpha_{\mathrm{clique}}^*(G[U]) > \alpha(G[U])$ only breaks Perfect-Graph Collapse usefully when $\alpha_{\mathrm{clique}}^*(G[U]) > \alpha_{d_0}$ and $G[U] \boxtimes C_7^{\boxtimes d_0}$ exceeds $\alpha_{d_0}^2$.

### 0.4 Claim Ledger

| ID | Rigor Label | Verified | Headline Result |
|---|---|---:|---|
| **`M114.T3.1`** | `computer-assisted (exact arithmetic)` | `true` | **Non-Perfect $k \ge 3$-Level Base Unions ($C_7^3..C_7^6$) & Fiber Packings:** Explicit $k \ge 3$-level base unions on $C_7^2..C_7^6$ (`|U| <= 323`, `cliques <= 500`) exhibiting induced $C_7$ and $C_5$ odd holes, strict $\alpha_{\mathrm{clique}}^*(G[U]) > \alpha(G[U])$ (`34>33`, `33.5>33`, `108.5>108`, `109.5>107`, `97.5>97`), and realized fiber packings $> \alpha_{d_0}^2$ (`108>100`, `1090>1089`, `1109>1089`, `134753>134689`). |
| **`M114.T3.2`** | `proved (written proof, independently reviewed)` | `true` | **Sharp 1-Step Markov Soundness (`(C1)+(C2)+(C3)`) & Rank-2 Uniform-Step Collapse Theorem:** Proves `(C1)+(C2)+(C3)` inductively guarantees all-length independence in $C_7^{\boxtimes T\Delta d}$ and path-to-word injectivity, and proves every 2-state uniform-step 1-step Markov matrix satisfies $\rho(M_d) \le \alpha_{\Delta d}$ unconditionally (with or without $c_{11} > 0$). |
| **`M114.T3.3`** | `computer-assisted (exact arithmetic)` | `true` | **Rank-$\ge 2$ Multi-State `M_d` ($c_{11} > 0$), Demand-Scoped Bisimulation, Exact Primal Seam-Witness BnB, & Berkowitz+CRT+Sturm:** `M_d_Z7sq_bisim` (`50x50 -> 3x3` rank-3, $\rho \in [10.010970]$ $> 10$, rate `3.164012`), `M_d_Z7sq_singleloop` (`50x50 -> 4x4` rank-3, $\rho \approx 10.354410 > 10$, rate `3.217827`), `M_d_sep7_g5` (`4x4 -> 3x3` rank-3, $c_{00}=359$, $\rho \approx 366.037530$), variable-step `d6_1109` (`3.217278`), and exact `SEP7` BnB (`g5`: `367.0`; `g3`: `33.0`). |
| **`M114.T3.4`** | `computer-assisted (exact arithmetic)` | `true` | **Mandatory 1-Step Markov ($t-2 \to t$) Audit & Negative Controls:** Explicitly catches and rejects 2-state reconvergence trap (`T=5` collision) and 3-step diamond trap (`T=3` collision), while verifying `(C1)+(C2)` across all 2-step triples (`1186`, `1177`, `3`) and closed walks $T = 2..6$ (`98`, `20`, `9624` decoded words) on positive constructions. |
| **`M114.T3.5`** | `proved (written proof, independently reviewed)` | `true` | **Exact Saturation Obstruction vs Ocean (`3.258858884021`):** Combines Rank-2 Uniform-Step Collapse, proved `< Ocean` caps ($\alpha_4 = 108$, $\alpha_{\Delta d}^{1/\Delta d} \le 367^{1/5} = 3.25786597$ for $\Delta d \le 5$, `SEP7` `g5 x g5` lower witness $134753^{1/10} = 3.25802074$; unrestricted $\alpha(C_7^{\boxtimes 6,8,10})$ vs `1198, 12722, 135101` remain open), exact BnB `SEP7` 1-step ceiling $367^{1/5} = 3.257866$, and `F-LB0` ($< 3.25937$) to explain saturation below Ocean and specify exact escape conditions. |

---

## 1. Non-Perfect $k \ge 3$-Level Base Unions ($C_7^3, C_7^4, C_7^5, C_7^6$) (`M114.T3.1`)

To break `M113.T3.2` (`Perfect-Graph Collapse`, which caps all 2-level unions $U_1 \sqcup U_2$ and perfect $G[U]$ at $\alpha_{d_0}^2$), we construct explicit $k \ge 3$-level independent-set unions $U = \bigsqcup_{r=1}^k U_r$ across $C_7^2..C_7^6$, exhibit induced odd holes ($C_7$ and $C_5$, verified edge-for-edge), and solve the exact maximal-clique fractional LP (`linprog` `highs`) vs exact integer `milp` (`N <= 500`, `cliques <= 500`):

| Union ID | Dim | Levels $k$ | $\|U\|$ | Max Cliques | Induced Odd Hole | $\alpha_{\mathrm{clique}}^*(G[U])$ | $\alpha(G[U])$ | Strict Gap |
|---|---:|---:|---:|---:|---|---:|---:|---:|
| **`C7_2_I10_3shift`** | $2$ | $3$ (`10+10+7`) | `27` | `28` | $C_7$ | `10.5` | `10` | `+0.5` |
| **`C7_3_I33_3shift`** | $3$ | $3$ (`33+33+28`) | `94` | `122` | $C_7$ | `34.0` | `33` | `+1.0` |
| **`C7_3_C5_hole`** | $3$ | $3$ (`2+2+1`) | `5` | `5` | $C_5$ (`[(0,0,1),...,(1,0,0)]`) | `2.5` | `2` | `+0.5` |
| **`C7_3_U_g3`** | $3$ | $4$ (`33+32+1+1`) | `67` | `81` | $C_7$ | `33.5` | `33` | `+0.5` |
| **`C7_4_I108_3shift`** | $4$ | $3$ (`108+108+107`) | `323` | `500` | $C_7$ | `108.5` | `108` | `+0.5` |
| **`C7_5_I367_sub3shift`** | $5$ | $3$ (`107+107+105`) | `319` | `487` | $C_7$ | `109.5` | `107` | `+2.5` |
| **`C7_6_1109_sub3shift`** | $6$ | $3$ (`69+69+69`) | `207` | `194` | $C_7$ | `97.5` | `97` | `+0.5` |
| **`C7_d_C5_hole` ($d=4..6$)** | $4..6$ | $3$ (`2+2+1`) | `5` | `5` | $C_5$ (padded by $0^{d-3}$) | `2.5` | `2` | `+0.5` |

### Fiber Packing Tests Against $\alpha_{d_0}^2$
1. **Realized Escapes Above $\alpha_{d_0}^2$:**
   - $d_0 = 2$: `I_108` over $\mathbb{Z}_7^2$ (`49` vertices, `6` greedy IS levels) gives $\sum |W(u)| = \mathbf{108} > 100 = \alpha_2^2$.
   - $d_0 = 3$: `U_g3` (`67` vertices, $k=4$ IS levels, $\alpha_{\mathrm{clique}}^* = 33.5 > 33$) realizes **`g3 x g3 = 1,090 > 1,089 = \alpha_3^2`**; full $C_7^3$ base (`343` vertices, `15` greedy IS levels) realizes **`d6_1109 = 1,109 > 1,089`**.
   - $d_0 = 5$: `U_g5` (`710` vertices, $k \ge 3$ levels) realizes **`g5 x g5 = 134,753 > 134,689 = \alpha_5^2`**.
2. **Sharp Obstruction:** Although $\alpha_{\mathrm{clique}}^*(G[U]) > \alpha_{d_0}$ is necessary to exceed $\alpha_{d_0}^2$ via a base $U$, the clique LP is loose on odd holes; the exact fixed-base ceiling is $|P| \le \alpha(G[U] \boxtimes C_7^{\boxtimes d_0}) \le \vartheta(G[U]) \cdot \vartheta_7^{d_0}$ (and for `SEP7`-restricted fibers, $\vartheta(\Gamma_7, w_{d_0})$).

---

## 2. Sharp 1-Step Markov Soundness (`(C1)+(C2)+(C3)`) & Rank-2 Collapse (`M114.T3.2`)

Let $S$ be a finite state set and $B(s, s') \subseteq \mathbb{Z}_7^{\Delta d}$ be the block codebook emitted on transition $s \to s'$, with $M_d[s, s'] = |B(s, s')|$ and $B_{\mathrm{out}}(s) := \bigcup_{s' \in S} B(s, s')$. Write $u \simeq v$ if $u = v$ or $u \sim v$ in $C_7^{\boxtimes \Delta d}$, and $A \perp B$ if no $u \in A, v \in B$ satisfy $u \simeq v$.

> **Theorem T3.2a (Sharp 1-Step Markov Soundness & Path-to-Word Injectivity):**  
> Suppose $(S, B)$ satisfies:
> - **(C1)** Every $B(s, s')$ is an independent set in $C_7^{\boxtimes \Delta d}$;
> - **(C2)** For every $a \in S$ and every $b \neq b'$ with $M_d[a, b] > 0$ and $M_d[a, b'] > 0$, if $B(a, b)$ and $B(a, b')$ are confusable ($\exists u \in B(a,b), v \in B(a,b')$ with $u \simeq v$), then $B_{\mathrm{out}}(b) \perp B_{\mathrm{out}}(b')$;
> - **(C3)** Initial and terminal states $s_0, s_T$ are pinned (e.g. closed walks $s_0 = s_T$).
>
> Then for all $T \ge 1$, the length-$T$ closed-walk code $\mathcal{C}_T \subseteq C_7^{\boxtimes T\Delta d}$ is zero-conflict independent of exact cardinality $(M_d^T)_{s_0, s_0}$ (zero distinct state-paths emit the same word sequence).

*Proof:* Take two distinct valid state-word trajectories $(s_0, w_1, s_1, \dots, w_T, s_T) \neq (s_0, w'_1, s'_1, \dots, w'_T, s'_T)$ with $s_T = s'_T$. Let $t \in \{1,\dots,T\}$ be the first index where $(w_t, s_t) \neq (w'_t, s'_t)$, so $s_{t-1} = s'_{t-1} = a$.
- If $s_t = s'_t$, then $w_t \neq w'_t \in B(a, s_t)$, so $w_t \perp w'_t$ by (C1).
- If $s_t \neq s'_t$, then either $w_t \perp w'_t$ at block $t$, or $w_t \simeq w'_t$. In the latter case $t < T$ (since $s_T = s'_T$), and (C2) forces $w_{t+1} \in B_{\mathrm{out}}(s_t) \perp B_{\mathrm{out}}(s'_t) \ni w'_{t+1}$, separating $(w, w')$ at block $t+1$ (in particular $w_{t+1} \neq w'_{t+1}$, establishing injectivity). $\square$

> **Theorem T3.2b (Rank-2 Uniform-Step Collapse):**  
> Every 2-state uniform-step ($\Delta d$) 1-step Markov matrix $M_d = \begin{pmatrix} a & b \\ c & d \end{pmatrix}$ satisfying `(C1)+(C2)` obeys $\rho(M_d) \le \alpha_{\Delta d}$ unconditionally (whether $c_{11} = 0$ or $c_{11} > 0$).

*Proof:* If $M_d$ is reducible, $\rho(M_d) = \max(a, d) \le \alpha_{\Delta d}$ by (C1). Otherwise $b, c > 0$. If neither row has a confusable divergence, then $B(1,1) \sqcup B(1,2)$ and $B(2,1) \sqcup B(2,2)$ are independent in $C_7^{\boxtimes \Delta d}$, so $a+b \le \alpha_{\Delta d}$ and $c+d \le \alpha_{\Delta d}$, giving $\rho(M_d) \le \alpha_{\Delta d}$. If at least one row has a confusable divergence, (C2) forces $B_{\mathrm{out}}(1) \perp B_{\mathrm{out}}(2)$, whence $B(1, j) \sqcup B(2, k) \in \mathcal{I}(C_7^{\boxtimes \Delta d})$ for all $j, k \in \{1, 2\}$. With $R_1 = \max(a, b)$ and $R_2 = \max(c, d)$, we have $R_1 + R_2 \le \alpha_{\Delta d}$ and entrywise $M_d \le \begin{pmatrix} R_1 & R_1 \\ R_2 & R_2 \end{pmatrix}$, so Perron–Frobenius monotonicity yields $\rho(M_d) \le R_1 + R_2 \le \alpha_{\Delta d}$. $\square$

---

## 3. Rank-$\ge 2$ Multi-State `M_d`, Bisimulation, BnB, & Exact Spectral Certificates (`M114.T3.3`, `M114.T3.4`)

### 3.1 Self-Contained Exact Berkowitz + CRT + Rational Sturm Kernel
Our standalone kernel (`check_track3_nonperfect_renewal.py`) uses centered-residue `int32` (`p_i < 2000`, `int64` accumulators) division-free Berkowitz + Garner CRT with Vieta/Gershgorin bound $B_{\mathrm{coeff}} = \max_k \binom{N}{k} R^k$, extending core triple `{13, 29, 43}` (`M = 16,211`) deterministically whenever $2 B_{\mathrm{coeff}} \ge 16,211$, verifying **full-polynomial holdout** across all $N+1$ coefficients mod $p_{\mathrm{holdout}} = 1999$ and $\operatorname{Tr}(A) = -c_{N-1}$, and bracketing roots via square-free primitive rational Sturm sequences to `< 1e-12`:
- `C_5`: primes `[13, 29, 43]`, largest root $\in [1.99999999999994, 2]$; `C_7`: `[1.99999999999996, 2.00000000000003]`.
- `Clebsch SRG(16,5,0,2)`: primes `[13..41]` (`9` primes), largest root $\in [4.99999999999994, 5]$.
- `G_27`: primes `[13..83]` (`18` primes), largest root $\in [9.99999999999996, 10.000000000000055]$, and exact $\mathbb{Z}[x]$ division by $(x-1)^{20}$ certifies Haemers rank $27 - 20 = 7$.

### 3.2 Constructed Rank-$\ge 2$ Boundary-Switching Matrices `M_d` ($c_{11} > 0$) & Equitable Bisimulation
Bypassing Theorem T3.2b requires $\ge 3$ states (so $\mathbb{Z}_7^2$ / `SEP7` boundary states). We build, bisimulate, and certify:

| Construction | $\Delta d$ | States $\to$ Quot | Quot Rank | $c_{\mathrm{diag}} > 0$ | Exact $\chi_{M_{\mathrm{quot}}}(x)$ (divides $\chi_{M_d}$ in $\mathbb{Z}[x]$) | Sturm $\rho(M_d)$ Bracket | Rate $\rho^{1/\Delta d}$ | vs $\alpha_{\Delta d}^{1/\Delta d}$ / Ocean |
|---|---:|---|---:|---:|---|---:|---:|---|
| **`M_d_Z7sq_bisim`** | `2` | `50 -> 3` | `3` | `c_{11}=1` (`10` loops) | `x^3 - x^2 - 98x + 78` (`4` primes) | `10.010969829135` | `3.1640116670` | **`> alpha_2^{1/2}` (`3.162278`)**, `< Ocean` |
| **`M_d_Z7sq_singleloop`** | `2` | `50 -> 4` | `3` | `c_{11}=1` (`1` loop) | `x^4 - x^3 - 107x^2 + 105x` (`6` primes) | `10.354409828929` | `3.2178268799` | **`> alpha_2^{1/2}` (`3.162278`)**, `< Ocean` |
| **`M_d_sep7_g5`** | `5` | `4 -> 3` | `3` | `c_{00}=359` | `x^3 - 367x^2 + 296x + 20608` (`7` primes) | `366.0375297360` | `3.2561553981` | `< 367^{1/5}` (`3.257866`), `< Ocean` |
| **`M_d_var_d6_1109`** | `2, 4` | `50` (`Z_7^2 x Z_7^4`) | `—` | variable step | `x^6 - 1109 = 0` (`1 - 1109 z^6 = 0`) | `R = 3.2172780133` | `3.2172780133` | `> alpha_3^{1/3}`, `< Ocean` |

- **Equitable-Partition & Future-Conflict Interface Verification:** In every uniform-step model above, $M_d P = P M_{\mathrm{quot}}$ holds over $\mathbb{Z}$ identically, $\chi_{M_{\mathrm{quot}}}(x) \mid \chi_{M_d}(x)$ holds exactly in $\mathbb{Z}[x]$, and all states inside each equivalence class share identical future-conflict transition interfaces (`(START, 49)`, `(LOOP_SIZE3, 1, 2)`, `(NOLOOP_SIZE2, 0, 2)`, etc.).

### 3.3 Mandatory 1-Step Markov ($t-2 \to t$) Audit & Negative Controls (`M114.T3.4`)
- **Negative Non-Markov Controls (Caught & Rejected):**
  1. *2-State $\Delta d = 1$ Reconvergence Trap:* `B(0,0)={0}, B(0,1)={1}, B(1,0)={2}, B(1,1)={3}` passes (C1) and reconvergence pairs `{0} \perp {2}, {1} \perp {3}`, but fails (C2) at `(0,0,1)` and `(1,0,1)`, yielding explicit $T=5$ colliding words `[0,1,2,1,2]` $\sim$ `[1,2,1,2,1]`.
  2. *3-Step $\Delta d = 1$ Diamond Trap:* `0->1:{0}, 0->2:{1}, 1->3:{2}, 2->4:{3}, 3->5:{4}, 4->5:{5}` passes all single-path local windows, yet fails (C2) at `(0,1,2)`, yielding explicit $T=3$ colliding words `[0,2,4]` $\sim$ `[1,3,5]`.
- **Positive Constructions Verified:** `M_d_Z7sq_bisim` (`1,186` triples, `0` failures, `98` $T=2$, `20` $T=3$, `9,624` $T=4$ closed walks + sampled $T=5, 6$), `M_d_Z7sq_singleloop` (`1,177` triples, `0` failures), and `M_d_sep7_g5` (`3` triples, `0` failures, closed walks $T=2..4$) all pass `verify_cycle_product_is_sparse`.

### 3.4 Exact Primal Seam-Witness BnB Pruning & Saturation Obstruction (`M114.T3.5`)
- **Exact `SEP7` Primal Seam-Witness BnB:** Branching across all $2^{10} = 1,024$ non-edge seam switches of `SEP7` (`2,047` nodes, exact leaf backtracking with row-sum and spectral-radius pruning) proves:
  - `g5` ($\Delta d = 5$): global 1-step Markov maximum $\rho_{\max} = \mathbf{367.0}$ (`8.32s`), i.e., $367^{1/5} = 3.25786597 < 3.258858884021$.
  - `g3` ($\Delta d = 3$): global 1-step Markov maximum $\rho_{\max} = \mathbf{33.0}$ (`28.72s`), i.e., $33^{1/3} = 3.20753433 < 3.258858884021$.
- **Why Multi-State `M_d` at $\Delta d \le 5$ Saturates Below Ocean:**
  1. Any 2-state uniform-step 1-step Markov `M_d` collapses to $\le \alpha_{\Delta d}$ (`Thm T3.2b`).
  2. Over $\Delta d \le 5$, the proved `< Ocean` ceilings on 2-block / single-block templates are $\alpha_4 = 108$ (`3.223710`), $\alpha_{\Delta d}^{1/\Delta d} \le 367^{1/5} = 3.25786597$, and `SEP7` 2-block `g5 x g5` (which gives a lower bound `134,753` on $\alpha(C_7^{\boxtimes 10})$ at rate $134753^{1/10} = 3.25802074 < \text{Ocean}$), while unrestricted $\alpha(C_7^{\boxtimes 6}), \alpha(C_7^{\boxtimes 8}), \alpha(C_7^{\boxtimes 10})$ remain open (Ocean targets `1198, 12722, 135101`).
  3. Over `SEP7` (`baseR5`), exact BnB seals 1-step Markov at $367^{1/5} = 3.25786597$, while general substitutions are sealed by `Theorem F-LB0` ($< 367.85^{1/5} = 3.25937$, with `Wave25Lower` at `3.258839 < Ocean`).
  4. **Exact Constructive Escape:** Beating Ocean via a renewal matrix `M_d` requires either $\Delta d \ge 6$ collective multi-site cavity blocks ($b/a \ge 0.258859$, $\ge 1198$ at $d=6$) combined with non-perfect $k \ge 3$ base unions, or $m \ge 2$ lookahead / non-`baseR5` variable-step renewal systems escaping the `SEP7` 2-block and `F-LB0` ceilings.

---

## 4. Full A3 Calibration Gauntlet

All §2.6 and §4.3 controls pass under single-threaded `python3 -B -W error`: `calibration_suite.py --selftest` (`PASS`), $\overline{K_1}..\overline{K_6}$, $C_5 = \sqrt{5}$, $C_5^{\boxtimes 2} = 5$, $C_5^4$ nonlinear keyed-flat (`25`), `C5_tree5/7/9` (`50/250/1250`), $d=20$ $C_5$ `RADIUS` tree ($\mu = 32505856/9765625$), $P_6 = 3$, $H_8$ (`3.30169438`), $G_{27}$ (`rk(I-G27)=7`, $\vartheta=9$), `P_13`/`P_17`, `C_9^{\boxtimes 3}` (`I_64=64`, `psi(0)=1`), `W32.3`, `I_108` (`108`), `d6_1109` (`1109`), and `C_5^{\boxtimes 2}` tower (`51 -> 521`).

---

## 5. Reproduction

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error research/08_open_exploration/2027-01-01_move114-wake-anticonc-krein4-nonperfect-renewal/checks/check_track3_nonperfect_renewal.py
```
