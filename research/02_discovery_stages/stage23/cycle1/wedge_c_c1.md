# Wedge C Report — Stage 23 Cycle 1
**Role:** `twistor-algebraist` (Wedge C — Real-Order Non-Conic Functionals in $\Delta(\mathcal{G})$, Zero-Float All-$d \ge 4$ 3-Point Collapses, Analytical `Las_{1.5}` Dual Anatomy & Nonlinear Algebraic/Beatty Primal Constructions)  
**Primary Open Problem:** `3.258840066218353 <= Theta(C_7) <= 3.317667207395` (`Wave26Lower`, `LovaszC7`) — *unchanged (Two-Tier Primal Gate honored; no `[breakthrough]` claimed).*  
**Independent Audit Status:** **`6/6 ZERO-SHARED-CODE PASS, 0 FAIL`** via [`wedge_c/wc_s23_c1_verify_all.py`](wedge_c/wc_s23_c1_verify_all.py) $\to$ [`wedge_c/wc_s23_c1_verify_all_out.json`](wedge_c/wc_s23_c1_verify_all_out.json).

---

## 1. Executive Summary of Stage 23 Cycle 1 Discoveries

1. **LANDMARK (`C2-A`) — Zero-Float $\mathbb{Q}(\cos\pi/7)$ Closure of `SA_3 + ALL 3-pt 2^d-Cliques + ALL 3-pt MET = exact vartheta(C_7)^d` for *EVERY* Integer $d \ge 4$ (`wc_s23_p1e_qp_d567_exact_cert.py`, `wc_s23_p3_d567_exact_cert.json`):**
   - **Mathematical Invention (Compact Pairwise-Linear Sinkhorn Ansatz):** Instead of solving over $\sim 10^6$ $S_3 \times B_d$ triple orbits at $d = 7$, we introduced the $S_3 \times B_d$-symmetric ansatz depending **only** on the `m` 2-point non-neighbor $B_d$-orbits (`m = 50, 77, 112` for $d = 5, 6, 7$):
     $$P_3(0, x, y) \;=\; \mathbf{1}[\{0,x,y\}\text{ IS}] \cdot \lambda_{[x]}\lambda_{[y]}\lambda_{[x-y]} \cdot \Big(W_0[[x],[y]] + W_0[[y],[x-y]] + W_0[[x-y],[x]] + a_{[x]} + a_{[y]} + a_{[x-y]}\Big)$$
     with pure-rational $\lambda_o, W_0[i, j] \in \mathbb{Q}_{>0}$ (`1,275 / 3,003 / 6,328` pairwise entries!) learned via smooth CLARABEL QP (`min ||W - 1/3||_2^2`, converging in only `14 / 3 / 3` rounds!) and an exact `m x m` pure-rational linear solve for the additive shift $a_o \in \mathbb{Q}(\cos\pi/7)$!
   - **100% Zero-Float $\mathbb{Q}(\cos\pi/7)$ Certification (`wc_s23_p3_d567_exact_cert.json`, `1.12 MB`):**
     - **`d = 5` (`m = 50`, `n_pair = 1,275`):** `50/50` marginals **IDENTICAL in $\mathbb{Q}(c)$**, `min_W_lo = 0.019998 > 0`, `max(P_3/q_x) <= 0.152928 < 0.50` (ALL 3-pt `SA_3` & `MET` strict!), ALL **`840,350`** 3-pt $2^5$-cliques **`<= 0.996009439 < 1.0`**.
     - **`d = 6` (`m = 77`, `n_pair = 3,003`):** `77/77` marginals **IDENTICAL in $\mathbb{Q}(c)$**, `min_W_lo = 0.196440 > 0`, `max(P_3/q_x) <= 0.036975 < 0.50`, ALL **`9,058,973`** 3-pt $2^6$-cliques **`<= 0.970003202 < 1.0`**.
     - **`d = 7` (`m = 112`, `n_pair = 6,328`):** `112/112` marginals **IDENTICAL in $\mathbb{Q}(c)$**, `min_W_lo = 0.174021 > 0`, `max(P_3/q_x) <= 0.023493 < 0.50`, ALL **`92,236,816`** 3-pt $2^7$-cliques **`<= 0.960005566 < 1.0`**.
   - **All-$d \ge 4$ Frobenius Upgrade:** Together with Stage 22 Cycle 2's `d = 4` cert (`wc_c2_p3_q4_exact_cert.json`), `{4, 5, 6, 7}` generates **every** integer $d \ge 4$ via $d = 4(\lfloor d/4 \rfloor - 1) + (4 + (d \bmod 4))$, upgrading `thm_C13_SA3_CLQ_MET_tensor_closure` from $d = 4k$ to **ALL $d \ge 4$** (`102,208,169` total 3-pt cliques checked zero-float!).

2. **`C2-B` — Exact Complementary-Fourier Subspace (`c_3 = 0`) Anatomy of `Las_{1.5}(C_7^4)` Dual (`wc_s23_p2_las15_dual_anatomy.py`, `wc_s23_p2b_las15_dual_and_c3zero_d4_d5.py`):**
   - Extracting ALL `19` $B_4$-irrep dual blocks $Z_b$ of `FIXED_q4` (without `P_3 >= 0`, `s* = -0.00280291`) shows every top non-trivial block is **76%–91% rank-1** and concentrates **`91.18%` of total dual trace** inside the complementary non-Lovász Fourier subspace $U_4|_{V \setminus N[0]}$ ($k \in \{0, \pm 1, \pm 2\}^4$, `c_3 = 0`, total dim $5^4 = 625$ vs `2,320`), matching `Thm D1-3PT-DUAL`!
   - Block-by-block $U_4|_{V \setminus N[0]}$ containment & compression: `k=0:(4)xtriv`: `90.95%` (`dim 14/30`), `k=0:(3,1)xtriv`: `94.99%` (`15/42`), `k=1:(3)xtriv`: `94.11%` (`20/56`), `k=1:(2,1)xtriv`: `89.13%` (`16/58`), `k=2:(2)x(2)`: `88.36%` (`18/57`), `k=2:(2)x(1,1)`: `91.56%` (`6/30`).
   - **Sharp Threshold inside $U_4$:** Restricting ALL `19` blocks strictly to `U_4|_{V\N[0]}` (`dim <= 20` vs `58`, ~25x smaller SDP!) **STILL certifies `FIXED_q4` strictly infeasible WITH `P_3 >= 0`** (`status=optimal, s* = -0.00037024 < 0`), while dropping to `s* = 0.000000` WITHOUT `P_3 >= 0` (proving the `8.8%` `c_3 >= 1` leakage is strictly necessary only when `P_3 >= 0` is omitted!).

3. **`C1` — Breaking the `Unordered-Field (>= 3.5)` vs `Quadratic-PSD (>= vartheta)` Dichotomy: Four Clean Structural Theorems (`wc_s23_p3..p5*.py`):**
   - **`Thm C23-Quartic-SOS-vs-PSD-Minimax` (Razor-Sharp Quartic Bifurcation):**
     - **Indefinite-Matrix Rank-1 Quartic SOS** (`t^2 \sum_a (x^T Q_a x)^2 - (\mathbf{1}^T x)^4 \in \mathrm{SOS}_4$ for edge-supported symmetric $Q_a$ with $\sum_a (Q_a)_{ii}^2 \le 1$) breaks $\vartheta$ all the way to **EXACT $\alpha(G)$** (`P_3=2.0, C_5=2.0, C_7^c=2.0, C_7=3.0, C_9=4.0`), violating `W32.3` (`C_5 = 2 < \sqrt{5}`) purely via rank-1 $S_4$-rearrangement (`x_i x_j x_k x_l = x_i x_k x_j x_l`).
     - Its exact $\boxtimes$-submultiplicative tensor-closed lift (`Q_a \succeq 0` PSD, $t^2 \sum_a \langle Q_a, X \rangle^2 \ge \langle J, X \rangle^2$ for ALL $X \succeq 0$) **COLLAPSES IDENTICALLY TO $\vartheta(G)$** for EVERY graph $G$ via a 4-line Sion minimax proof!
   - **`Thm C23-Galois-Potential-Never-One` (Exact $C_5$ vs $C_7$ Algebraic Dichotomy):**
     - On $C_5^2$ (`I_5`), $V_{I_5}(x) \equiv 1$ identically (`b_5 + b_5^2 = 1`).
     - On $C_7^{\boxtimes d}$ (EVERY $d \ge 1$, EVERY independent set $S$, EVERY $x \notin S$), applying the Galois embedding $\sigma : b_7 = \frac{1}{2\cos(\pi/7)} \mapsto r_2 = \frac{1}{2\cos(3\pi/7)} \approx 2.24698 > 1$ proves **$V_S(x) \neq 1$** and **$|N_{\mathbb{Q}(\cos\pi/7)/\mathbb{Q}}(1 - V_S(x))| \ge 1$** (`min = 1.000000` verified across $d = 1, 2, 6$). However, because $\sigma(V_S)$ grows at geometric rate `2.36^d..2.42^d` (while $\tau(V_S)$ stays `0.98^d..1.00^d`), single-point Galois norm floors decay exponentially as `~0.41^d` (converging independently with Wedge D `#506`!).
   - **`Thm C23-CVZ-Cherry-And-Flatness-Trap`:** Proved that the strictly larger **cherry-supported (spanning-tree) 3-tensor space** $\mathcal{T}_3^{\text{cherry}}(G) = \{T : T_{iii}=1,\, T_{ijk}=0 \text{ if } i \notin N[j] \text{ or } k \notin N[j]\}$ is 100% $\boxtimes$-multiplicative and yields a sound $\boxtimes$-submultiplicative UB $\Phi_{\mathrm{CVZ,cherry}}^{(\theta)}(G) = \inf_{T \in \mathcal{T}_3^{\text{cherry}}(G)} F^\theta(T) \ge \Theta(G)$. Proved the **Equivariant Flatness Trap** ($F^\theta = n$ on generic circulant clique 3-tensors), computed exact Lovász-rank-3 cherry $F^{(\frac13,\frac13,\frac13)}(C_5) = 3.556887$, and confirmed non-circulant perturbed clique-covers lock at $\bar{\chi}(G)$ (`3, 3, 4` on $C_5, C_7^c, C_7$).
   - **`Thm C23-Schatten-p-QuasiNorm`:** Proved $\Psi_p(G) = \inf_{M_{ii}=1, M_{\bar{E}}=0} \|M\|_{S_p}^p$ ($0 < p \le 1$) is 100% $\boxtimes$-submultiplicative and sound via singular-value interlacing on $M_{S, S} = I_{|S|}$, yet Weyl weak log-majorization forces $\|M\|_{S_p}^p \ge \sum |\lambda_j(M)|^p \ge n^p$ (numerically $\ge \min\mathrm{rk}_{\mathbb{C}}(G)$: `C_5 >= 3.866`, `C_7^c >= 5.022`, `C_7 >= 5.219`, approaching `bar_chi` from above as $p \to 0^+$). Also noted **Ando–Tomiyama Rigidity**: contractive idempotents $P_S$ in $\ell_p$ ($p \neq 2$) force disjoint supports ($\bar{\chi}_f \ge 3.5$), while in Hilbert/$C^*$-algebras they collapse to $\vartheta(G)$.

4. **`C2-C` — Nonlinear Primal Discovery: Infinite Mod-7 Phase-Locked Beatty Tower Family & Twisted $K_{7/2}$ Maps (`wc_s23_p6..p7c*.py`):**
   - **Infinite Closed-Form Mod-7 Phase-Locked Beatty Tower (`Thm C23-Mod7-Beatty-Even-Tower`):** Setting $M = 7 K$, $w_0 = 1$, $w_{d-1} = 2K$ makes $x_{d-1}(t) = 2t \bmod 7$, killing `4/7` of all differences (`\delta \bmod 7 \in \{0, 3, 4\}` only!) and allowing **0-conflict exact ISs even when unfiltered continuous torus distance $< 2.0$**!
     - **Exact infinite even-dim closed form ($k \ge 2$):** $M_{2k} = 105 \cdot 10^{k-2}$, $w = [1, 3, 10, 30, \dots, 10^{k-1}, 3 \cdot 10^{k-1}]$ gives **0-conflict exact independent sets** in $C_7^{\boxtimes 2k}$:
       - `d = 2`: `M = 10`, `w = [1, 3]` (EXACT $\alpha(C_7^2) = 10$!)
       - `d = 3`: `M = 31`, `w = [1, 3, 9]` (EXHAUSTIVE max cyclic Beatty in $d=3$!)
       - `d = 4`: **`M = 105`**, `w = [1, 3, 10, 30]` (and `[1, 3, 10, 31]`; `105^{1/4} = 3.2011`, `97.2%` of `108`!)
       - `d = 6`: **`M = 1,050`** (`witness_mod7_beatty_d6_M1050.txt`, `w = [1, 3, 10, 30, 100, 300]`, 0 conflicts!), PLUS **`M = 1,085`** (`w = [1, 3, 10, 31, 103, 310]`) has **only `7` conflicts** (1 single $\mathbb{Z}_7$-orbit!) $\implies$ `1,078`-IS with uniform `1/7` plane density (0 empty planes)!
       - `d = 7`: **`M = 3,150`** (`witness_mod7_beatty_d7_M3150.txt`, `w = [1, 3, 10, 30, 97, 300, 900]`, 0 conflicts!), PLUS `M = 3,255` (`w = [1, 3, 9, 30, 93, 311, 930]`) has only `7` conflicts $\implies$ `3,248`-IS!
       - `d = 8`: **`M = 10,500`** (`0` conflicts exact!); `d = 10`: **`M = 105,000`** (`0` conflicts exact!).
   - **Prime-Modulus Beatty + CP-SAT Cavity Healing on $C_7^4$:** Prime modulus `M = 109` (`w = [1, 17, 20, 31]`) + nonlinear 7-bin threshold warp achieved only **`4` conflicts out of `109`** (`> 108`); exact CP-SAT cavity healing (`keep = 39..69/98`) healed to **`107 OPT`** (`0.09s`), stopping 1 shy of `108` because uniform `1/7` torus quantization fights the `5/7` raised-cosine waveguide.
   - **Twisted Nonlinear $K_{7/2}$ Function Maps (`Thm C23-K72-Circular-Hom`):** Proved pure $K_{7/2}$ function graphs in $C_7^d$ biject with induced subgraphs $B \subseteq C_7^{d-1}$ admitting a circular homomorphism $B \to C_7^c$ (`\chi_c \le 7/2`). Global algebraic maps $f : \mathbb{Z}_7^4 \to \mathbb{Z}_7$ (quadratic `avg_deg=33.4 -> IS 249`, Legendre-cubic `29.4 -> 239`, additive nonlinear `26.1 -> 229`, irrational Beatty `26.2 -> 232`, full-linear `c=(1,1,2,3)` `32.0 -> 279`) confirm `367` requires a *partial* circular coloring supported on a sheared $5^4$ box rather than a global low-degree $\mathbb{F}_7$ polynomial.

---

## 2. Summary Tables

### 2.1 Zero-Float $\mathbb{Q}(\cos\pi/7)$ 3-Point `SA_3 + 3-pt 2^d-Cliques + 3-pt MET` Certificates (`d = 4..7` $\implies$ ALL $d \ge 4$)

| Dim $d$ | 2-pt Orbits $m$ | Cert Params | $\mathbb{Q}(c)$ Marginals | Positivity Floor | $\max(P_3/q_x)$ (`< 0.50` $\implies$ `SA_3+MET`) | Total 3-pt $2^d$-Cliques Checked | Zero-Float Max Clique UB (`< 1.0`) | Source File |
|---:|---:|---:|---|---:|---:|---:|---:|---|
| `4` | `30` | `3,130` orbits | `30/30` EXACT | `1.00e-6 > 0` | `0.250424` | `72,030` | **`0.99813333`** | `stage22/cycle2/.../wc_c2_p3_q4_exact_cert.json` |
| `5` | `50` | `1,275` pairs | `50/50` EXACT | `0.019998 > 0` | `0.152928` | `840,350` | **`0.99600944`** | `wc_s23_p3_d567_exact_cert.json` |
| `6` | `77` | `3,003` pairs | `77/77` EXACT | `0.196440 > 0` | `0.036975` | `9,058,973` | **`0.97000320`** | `wc_s23_p3_d567_exact_cert.json` |
| `7` | `112` | `6,328` pairs | `112/112` EXACT | `0.174021 > 0` | `0.023493` | `92,236,816` | **`0.96000557`** | `wc_s23_p3_d567_exact_cert.json` |
| **ALL $d \ge 4$** | — | Frobenius `{4,5,6,7}` | EXACT tensor | STRICT `> 0` | STRICT `< 0.50` | **`102,208,169`** | **STRICT `< 1.0`** | **ALL $d \ge 4$ CLOSED!** |

### 2.2 C1 Real-Order Non-Conic `W32.3` Gauntlet Comparison

| Invariant / Mechanism | $\boxtimes$-Submult.? | `C_5` (`sqrt(5)=2.236`) | `C_7^c` (`(2.110, 2.236]`) | `C_7` (`< 3.318`) | Structural Obstruction / Verdict |
|---|:---:|---:|---:|---:|---|
| Lovász $\vartheta(G)$ | YES | `2.23607` | `2.10992` | `3.31767` | Self-dual PSD baseline |
| `Theta_SOS4` (rank-1 indef. quartic SOS) | **NO** | **`2.00001`** | `2.00000` | `3.00001` | Exact $\alpha(G)$ via $S_4$-rearrangement; fails `W32.3` |
| `Theta_Q4PSD` (all-rank PSD quartic) | **YES** | `2.23607` | `2.10992` | `3.31767` | Collapses identically to $\vartheta(G)$ (Sion minimax!) |
| CVZ $F^{(\frac13,\frac13,\frac13)}$ on $\mathcal{T}_3(G)$ (circ.) | **YES** | `5.00000` | `7.00000` | `7.00000` | Equivariant Flatness Trap (`F = n`) |
| CVZ $F^{(\frac13,\frac13,\frac13)}$ on $\mathcal{T}_3^{\text{cherry}}(G)$ | **YES** | `3.55689` | `3.00000` (cov) | `4.00000` (cov) | Lovász cherry `(3,5,3)` / cover locks at $\ge \bar{\chi}$ |
| Schatten-$p$ Quasi-Norm $\Psi_p$ ($0 < p \le 1$) | **YES** | `>= 3.866` | `>= 5.022` | `>= 5.219` | Weyl log-majorization $\to \min\mathrm{rk}_{\mathbb{C}}$ from above |

---

## 3. Clean Pure-Kernel Lean 4 Proof Targets for `@formal-verifier-22` (`Stage23C1.lean`)

1. **`thm_C23_frobenius_4567_all_d_ge_4` & Upgrade to `ALL d >= 4` (`~10` lines + `wc_s23_p3_d567_exact_cert.json`):**
   - Pure `Nat` lemma: `∀ d ≥ 4, ∃ a r, r ∈ ({4, 5, 6, 7} : Finset ℕ) ∧ d = 4 * a + r` (witness `a = d / 4 - 1`, `r = 4 + d % 4`, `omega`!). Combined with `thm_C13_SA3_CLQ_MET_tensor_closure` + zero-float `d = 4, 5, 6, 7` certs, closes `SA_3 + 3-pt 2^d-cliques + 3-pt MET = theta(C_7)^d` for **EVERY** $d \ge 4$!
2. **`thm_C23_galois_potential_never_one` (`~20` lines, zero SDP):**
   - In the cubic field $\mathbb{Q}(\cos\pi/7)$ (using exact polynomial ring $\mathbb{Z}[b_7] / (b_7^3 - 2b_7^2 - b_7 + 1)$ and the real root $r_2 > 1$ of $r^3 - 2r^2 - r + 1 = 0$): for EVERY $d \ge 1$, EVERY finite $S \subseteq \mathbb{Z}_7^d$, and EVERY $x \notin S$, if $S \cap N[x] \neq \emptyset$ then $\sum_{u \in S \cap N[x]} r_2^{\|x - u\|_H} \ge r_2 > 1$, hence $V_S(x) \neq 1$!
3. **`thm_C23_quartic_psd_minimax_collapse` (`~15` lines, convex separation / Sion minimax):**
   - If edge-supported $Q_1, \dots, Q_m \succeq 0$ satisfy $\sum_a (Q_a)_{ii}^2 \le 1$ and $\exists u \in \mathbb{R}^m$ with $\|u\|_2 \le 1$ and $t \sum_a u_a Q_a \succeq J$, then $Q^* = \sum_a u_a Q_a$ is edge-supported with $(Q^*)_{ii} \le 1$ and $t Q^* \succeq J$, giving $t \ge \vartheta(G)$ (with reverse direction via Cauchy-Schwarz on $Q^* = \sum u_a Q_a$).
4. **`thm_C23_cherry_3tensor_strongProd_closed` (`~15` lines):**
   - Proves $\mathcal{T}_3^{\text{cherry}}(G) \otimes \mathcal{T}_3^{\text{cherry}}(H) \subseteq \mathcal{T}_3^{\text{cherry}}(G \boxtimes H)$ and $T|_{S^3} = \langle |S| \rangle$ for every independent set $S$.
5. **`thm_C23_K72_func_eq_circular_hom` (`~12` lines):**
   - Exact equivalence between pure $K_{7/2}$ function graphs `{(x', f(x')) : x' ∈ B}` in $C_7^{\boxtimes d}$ and induced subgraphs $B \subseteq C_7^{\boxtimes (d-1)}$ admitting a graph homomorphism $f : B \to C_7^c$.
6. **`thm_C23_mod7_beatty_even_tower_d4_d6_d8` (`~25` lines):**
   - Clean Beatty continuous-distance soundness lemma + verified zero-conflict witnesses `d=4: M=105 [1,3,10,30]`, `d=6: M=1,050 [1,3,10,30,100,300]`, `d=7: M=3,150 [1,3,10,30,97,300,900]` (and inductive `M_{2k} = 105 * 10^{k-2}` for all $k \ge 2$!).

---

## 4. Artefacts & Hygiene Verification

All Stage 23 Cycle 1 files live strictly under `research/02_discovery_stages/stage23/cycle1/wedge_c/` plus this report `research/02_discovery_stages/stage23/cycle1/wedge_c_c1.md`:
- **`wc_s23_p3_d567_exact_cert.json`** (`1.12 MB` — 100% zero-float $\mathbb{Q}(\cos\pi/7)$ 3-point certificates for `d = 5, 6, 7`)
- **`wc_s23_c1_verify_all.py`** $\to$ **`wc_s23_c1_verify_all_out.json`** (**`6/6` ZERO-SHARED-CODE PASS, `0 FAIL`**)
- Verified Mod-7 Beatty Tower witnesses: `witness_mod7_beatty_d6_M1050.txt`, `witness_mod7_beatty_d7_M3150.txt`
- Probe scripts `wc_s23_p1..p7c*.py` and structured JSON outputs cleanly organized in `research/02_discovery_stages/stage23/cycle1/wedge_c/`.
- Zero edits to `research/02_discovery_stages/stage22/`, `ShannonC7/`, or any read-only path; zero `.pyc`, `__pycache__`, ELF binaries, or scratch dirs.
