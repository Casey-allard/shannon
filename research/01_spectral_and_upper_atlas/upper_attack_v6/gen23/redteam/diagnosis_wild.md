# Gen 23 Phase A Surgical Audit — Track Wild (`#395`)

**Audit Script:** [`audit_gen23_wild_a.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/redteam/audit_gen23_wild_a.py) (`0.01s`, `1T`, `prlimit --as=2147483648`, `-B -u -W error`, exit `0`, zero warnings, zero imports from `gen23/wild/`).

## Verdict: **CORE MATHEMATICS PASS (3/3 Theorems Verified); 1 Tiny Asymptotic-Factor Polish (`W23-1`) + 1 Critical `G3` Addendum for `Thm W31.3(b)`**

---

## 1. Independent Verification Summary

1. **`Thm W31.1(a)–(c)` (Directed Sperner, All-$\alpha$ Augustin–Sibson–Arimoto–Blahut, & Universal Non-Shannon Seal) — PASS:**
   - **(a) Directed Sperner ($\Sigma(D) \ge 4.0$):** Every proper supergraph $D \supsetneq \overline{C_7}_{\mathrm{sym}}$ contains `0 -> 1` WLOG, inducing `K_4 \ {1->0}` on `{0, 1, 3, 5}`; balanced `{0,1}`-count codes are 100% valid $D$-Sperner codes (verified `|C_4| = 48` on $D_1$) with rate `4.0 > 3.5 > TH7`.
   - **(b) All-$\alpha$ Multi-Letter Channel Seal ($\exp(C_\alpha(W_n))^{1/n} \ge 3.5$):** Power-mean inequality on uniform $U_{7^n}$ with $|S_y| \le \omega(C_7^{\boxtimes n}) = 2^n$ is 100% airtight for ALL $\alpha \in (0, \infty]$ (verified on random non-product $n=2$ channel for $\alpha \in [0.01, 50]$ and $\alpha = \infty$: `4.3205 >= 3.5`).
   - **(c) Universal Non-Shannon Seal ($\overline{\Gamma_n^{\mathrm{lin}}} \subseteq \overline{\Gamma_n^*}$):** Convex time-sharing $h_{\mathrm{comb}} = (1-t) h_{\mathrm{MDS}[4,2]} + t h_{\mathrm{MDS}[4,3]}$ (`t = 4 log_7 TH7 - 2`) equals $\min(|S|\log 7, 4\log\vartheta_7)$ identically and lies in $\overline{\Gamma_4^{\mathrm{lin}}} \subseteq \overline{\Gamma_4^*}$ while satisfying all finite-$n$ fiber caps.

2. **`Thm W31.2(a)–(c)` (3-Point Poisson Kernel $\Phi_3$, $1.184^n$ Linear-Code Gap, & Quartic Census) — PASS:**
   - **(a)** Independently verified exact 3-point Poisson identity on a **non-dual-edge-free** linear code `W_2 = span((1,1,0,0), (0,1,1,2))` in $\mathbb{F}_7^4$ where $|W_2 \cap \{0,\pm 1\}^4 \setminus \{0\}| = 2 > 0$: `LHS = 1 + 30 + 3*2 = 37 == RHS = 37.00000000` (exact via $\mathbb{F}_7^\times$-scaling invariance of $W_r$ equating $\mathcal{A}\cap\mathcal{B}$, $\mathcal{A}\cap\mathcal{C}$, $\mathcal{B}\cap\mathcal{C}$!).
   - **(b)** Colliding `W30.5(b)`'s $A(W_r) \ge 2r$ with Active-Mode Conservation proves $\vartheta(C_7)^n - |C_n| \ge 2r|C_n|\ell_3^n$ unconditionally for every edge-free linear code ($r \ge 1$, base $\vartheta_7\ell_3 = 1.184062 > 1$).
   - **(c)** Independently verified exact 1D quartic counts `c4_A = 93, c4_AB = 91`.

3. **`Thm W31.3(a)–(b)` (3-Tensor `G3` Support Classification) — PASS + Crucial `n=3` Addendum:**
   - **(a)** Confirmed weak `210`-free (`C_7`) / `90`-free (`C_5`) 3-tensor support FAILS `G3` at $n = 2$ on `{(0,0),(1,2),(2,4)}` ($C_5^{\boxtimes 2}$) and `{(0,0),(1,3),(3,1)}` ($C_7^{\boxtimes 2}$).
   - **(b)** Confirmed BOTH strict clique $\mathcal{K}_3$ (`42` free on $C_7$, `30` free on $C_5$) AND **FIXED** spanning-tree $\mathcal{T}_3$ (`i \simeq j` and `j \simeq k`, `56` free on $C_7$, `40` free on $C_5$) satisfy exact tensor closure $\mathcal{S}(G \boxtimes H) = \mathcal{S}(G) \otimes \mathcal{S}(H)$ for **ALL $n \ge 1$**.
   - **CRITICAL `G3` ADDENDUM (Do NOT Symmetrize $\mathcal{T}_3$!):** While **fixed**-tree $\mathcal{T}_3$ (`56` free on $C_7$) is `G3`-closed for all $n$, the **symmetrized** spanning-tree support (any triple inducing a connected subgraph, $\ge 2$ edges: `84` free on $C_7$, `60` free on $C_5$) **FAILS `G3` at $n = 3$** via the explicit independent triple `{(0,2,1), (1,0,2), (2,1,0)}` in BOTH $C_5^{\boxtimes 3}$ and $C_7^{\boxtimes 3}$ (every coordinate projection `(0,1,2), (2,0,1), (1,2,0)` has 2 edges `0~1~2`!). Make sure `W23-P2` / Phase D keeps $\mathcal{T}_3$ strictly fixed-tree (`i \simeq j \simeq k`)!

---

## 2. Tiny Polish for Phase D (`W23-1`)
- **`gen23_wild_report.md` L12 (`Thm W31.1(a)`):** Fixed-$k$ ($k = \lfloor n/4\rfloor$) multinomial code size $\binom{n}{k,k,n-2k} 2^{n-2k}$ has exact Stirling scaling $\frac{2\sqrt{2}}{\pi}\cdot\frac{4^n}{n} = \mathbf{\Theta(4^n / n)}$ (two linear constraints `#_0=k, #_1=k`), NOT $\Theta(4^n / \sqrt{n})$ (summing over all $k$, i.e. just `#_0(w) = #_1(w)`, gives $\Theta(4^n / \sqrt{n})$). Zero impact on $\Sigma(D) \ge 4.0$.
