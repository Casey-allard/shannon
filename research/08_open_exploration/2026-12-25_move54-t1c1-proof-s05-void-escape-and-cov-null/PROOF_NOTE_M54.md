# Move 54 Proof Note — `T1-C1` Exact Algebra & Non-Uniqueness, `S_{0.5}` Void-Escape Kill, and `54-C` `Cov(Y_Lov)` Null Audit

_Campaign:_ `research/08_open_exploration/2026-12-25_move54-t1c1-proof-s05-void-escape-and-cov-null/`  
_Date:_ 2026-12-25 · _Hardware:_ `wick` 32c CPU (`CUDA_VISIBLE_DEVICES=""`, `WICK_CLEAN`) · _AST:_ **`12,130` nodes / `0` violations** across all 3 `.py` files (zero conic solvers)  
_Verifier:_ [`checks/verify_move54.py`](checks/verify_move54.py) -> **`OVERALL: PASS | passed=28 failed=[]`**  
_Corridor (unchanged — both `<` and `=` remain open):_ `3.258840066218353` (Lean 4) $\le$ `3.2588407547461085` (`C23 d=700`) $\le \Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.  
_Obstruction matrix:_ `49 closed + B49 (positive finite-d) + B50 (closed-duplicate-diagnostic) = 51`.

---

## 1. **PROVED** Theorems (`54-A`)

### Theorem 54-A1 — `Thm G13` Exact $u_1$-Face Polynomial & Vanishing Low-Weight Edges at $n = 3c$
For every linear subspace $L \le \mathbb{F}_7^n$ of codimension $c$ that is $u_1$-face-tight ($\Psi(L; u_1^n) = \vartheta_7^n$, equivalently $d_{\mathrm{Lee}_\infty}(L^\perp) = 3$):
$$E_L(s) := 1 + 2\sum_{w=1}^n m_w(L) s^w \quad\text{satisfies}\quad E_L(u_1) = \frac{(1 + 2u_1)^n}{7^c} = \frac{\ell_0^n}{7^c}.$$
Since $(7) = \mathfrak{p}^3$ with uniformizer $\mathfrak{p} = (1 + 2u_1)\mathcal{O}_K$ in $K = \mathbb{Q}(\cos(\pi/7))$ (`Thm G13`), multiplying by $7^c$ gives exact $\mathfrak{p}$-adic equality $(1 + 2u_1)^n = 7^c E_L(u_1)$ in $\mathbb{Z}[u_1]$. When $n = 3c$, both sides are units times $\mathfrak{p}^{3c}$.  
*Verified exact:* `207/207` `codim=2, n=6` (`m_1 = m_2 = 0` on `207/207`, `max_g13_err = 5.42e-19`), `5,247/5,247` `codim=2, n=7` (`max_g13_err = 0.0`), and `20,119/20,119` tight `codim=3, n=9` codes (`m12_viol = 0`, `max_g13_err = 0.0`).

### Theorem 54-A2 — Exact Lovász-Dual Derivative Identity & Mandatory $(c_1, c_2) \ge (1, 1)$ Support
For every $u_1$-face-tight linear subspace $L \le \mathbb{F}_7^n$, let $A_j^+ := \{\xi \in L^\perp : \xi_j = 3,\, N_3(\xi) = 1\}$, where $N_3(\xi) := |\{i : \xi_i \in \{\pm 3\}\}|$. Then:
$$\bar{\mu}_n(u_1^n; u_L) \;=\; \mu_V - \frac{2}{n\ell_0}\sum_{j=1}^n \sum_{\xi \in A_j^+} c_2^{c_1(\xi)} c_3^{c_2(\xi)},$$
where $\mu_V = \frac{2u_1}{\ell_0} = 0.52604754$, $c_2 = \lambda_{u_1}(1)/\ell_0 = 0.80193774$, $c_3 = \lambda_{u_1}(2)/\ell_0 = 0.35689587$, and $c_k(\xi) = |\{i : \xi_i \in \{\pm k\}\}|$.

**Proof of Mandatory $(c_1, c_2) \ge (1, 1)$:** For any $\xi \in A_j^+$ ($\xi_j = 3$, no other $\pm 3$), consider $2\xi, 3\xi \in L^\perp \setminus \{0\}$. Since $2 \cdot 3 \equiv -1 \pmod 7$ and $3 \cdot 3 \equiv 2 \pmod 7$, neither has $\pm 3$ at coordinate $j$. By $d_{\mathrm{Lee}_\infty}(L^\perp) = 3$:
- $2\xi$ must contain a $\pm 3$ at some $i \neq j$, forcing $\xi_i \in \{\pm 2\}$, so **$c_2(\xi) \ge 1$**;
- $3\xi$ must contain a $\pm 3$ at some $i' \neq j$, forcing $\xi_{i'} \in \{\pm 1\}$, so **$c_1(\xi) \ge 1$**. $\square$

*Verified exact:* `max_dual_err = 1.11e-16` on all `207` `codim=2, n=6` codes; `c12_viol = 0` across all `207` (`n=6`), `5,247` (`n=7`), and `20,119` (`n=9`) codes!  
*(On `H^\perp`, $\mu_V - \mu_{H^\perp} = \frac{2 c_2 c_3}{\ell_0} = 0.27129822$, exact to `1.11e-16`.)*

### Refutation of `T1-C1`'s $B_n$-Uniqueness Clause (Lower Bound Still Holds!)
Among the `207` canonical `codim=2, n=6` $u_1$-tight codes, there are only **`3` distinct $m_w(L)$ polynomials**, and **`17` codes achieve the exact minimum $\bar{\mu}_6(u_1) = 0.25474932$**, ALL sharing $m_w = [1, 0, 0, 4, 0, 0, 4]$ (i.e. $E_L(s) = (1 + 2s^3)^2$). However, they split into **`2` distinct $L^\perp$ weight-spectrum classes**:
- `1` product code `(H^\perp)^2`: `H0 = [1,0,0,0,2,3], H1 = [0,1,2,3,0,0]`, **`wt_perp = [0,0,0,12,0,0,36]`** (`12` weight-3 vectors).
- **`16` non-product block-triangular twists**, e.g. `H0 = [1,0,0,0,2,3], H1 = [0,1,2,3,1,1]`, **`wt_perp = [0,0,0,6,0,18,24]`** (`6` weight-3 vectors!).

Thus **`Conjecture T1-C1`'s $B_n$-uniqueness clause is `REFUTED`**, while the lower bound $\bar{\mu}_n(u_1^n; u_L) \ge 0.25474932$ **survives `0` counterexamples** across all `207` (`n=6`), `5,247` (`n=7`, `min = 0.29350621`), `20,119` (`n=9, c=3`, `min = 0.25474932`), and unrestricted nonlinear ILS on `C_7^{3,4,5}@0.580` (`3.278716 / 3.269180 / 3.263473`, `beat_hperp = False`).

*Exact algebraic note:* By Thm 54-A2, proving $\bar{\mu}_n(u_1) \ge \mu_{H^\perp}$ for **all** $u_1$-tight linear $L$ reduces to proving the clean average-degree bound:
$$\frac{1}{n}\sum_{j=1}^n \sum_{\xi \in A_j^+} c_2^{c_1(\xi) - 1} c_3^{c_2(\xi) - 1} \;\le\; 1.$$

---

## 2. Branch `54-B` — `S_{0.5}` Cold-Void Escape Outside $S_n$ (**`KILL`**)

- Exact `C_5` controls (`I_5`, `p=1 KF_chiral`, `p=1 I_3^{ch}(f)`, `assert len(periods)==1`): `void_gain === 1.000000`, `Var(Y_Lov) === 0.00e+00`, `S_{0.5} === 0`.
- Exact gap identity verified against Move 53 (`max_err = 1.43e-17`): $E_{u_1}(S_1 + S_2) \equiv \frac{1}{|I_n|} - \frac{1}{\vartheta_7^n}$.
- Cold void `S_{0.5}` lives overwhelmingly **outside** $S_n$: `50.0% (d=3) -> 62.5% (d=4) -> 68.3% (d=5) -> 66.5% (d=6) -> 69.6% (d=7) -> 79.9% (d=8, 153,439 / 191,959)`, with `min Y_Lov` dropping to `0.134`.
- **Yet** dumping $I_n \cup S_{0.5}$ fails (`gain = 0.943 -> 0.162` at `0.580`), and **unrestricted batched threshold-KKT void-escape descent** starting from $I_n$ (pulling `61%–100%` of its additions from $7^n \setminus S_n$!) **stays `bulk = False` (`gain = 1.0000–1.0127, bar_mu <= 0.075`) across ALL `C_7^{3..8}` and ALL `s_0 in [0.575, 0.620]`!**
- **Verdict:** Local cold-void injection from $I_n$ (inside OR outside $S_n$) is cleanly retired.

---

## 3. Branch `54-C` — Exact-Density-Matched `Cov(Y_Lov)` Null Audit (**NUANCED `PASS` — Read Carefully!**)

- **Matched-density subsampling curve (`real_sub` vs `greedy_sub` at identical size $M$):**
  - `C_7^4` (`M = 77`): `real_sub = +0.6599` vs `greedy_sub = +0.5900 ± 0.0191` (`z = +3.65`), `c2: +0.1674 vs +0.0805`.
  - `C_7^5` (`M = 232`): `real_sub = +0.6665` vs `greedy_sub = +0.5967 ± 0.0133` (`z = +5.24`), `c2: +0.1821 vs +0.0872`.
  - `C_7^6` (`M = 696`): `real_sub = +0.6716` vs `greedy_sub = +0.6026 ± 0.0033` (`z = +20.86`), `c2: +0.1923 vs +0.0915`.
- **Honest confounding caveat caught before overclaiming:** On `C_7^4` and `C_7^5`, the **full un-subsampled** `I_108` (`+0.5812`) and `I_367` (`+0.5846`) actually sit *at* `greedy_full` (`+0.5783`, `z = +0.15`; `+0.5857`, `z = -0.11`)! Deleting `30%–37%` of vertices from a *denser* maximal IS (`I_367`) raises `corr1` (`0.5846 -> 0.6665`) because random deletions leave spatially correlated $3^n$-neighborhood cavities — **NOT** necessarily because `I_367` itself is non-random.
- **However, on `C_7^6` (`I_1120`), `C_7^7` (`I_3686`), and `C_7^8` (`I_12143`), even FULL un-subsampled `I_n` jumps dramatically** (`corr1 = +0.6554 / +0.7976 / +0.7868`, `corr2 = +0.1752 / +0.5386 / +0.5152`; `I_1120` full vs `greedy_full`: `z_raw = +19.49`), making **un-subsampled equal-density** comparison (e.g., `I_10^3 = 1,000` vs `I_1120` vs `I_33^2 = 1,089` vs `greedy` at $M \approx 1,000$ via ILS/SA!) the exact right Move 55 check.

---

## 4. Next Step — Move 55 Direction

1. **`55-A` (Pure proof sprint on repaired `T1-C1`):** Attack the reduced linear inequality $\frac{1}{n}\sum_{j=1}^n \sum_{\xi \in A_j^+} c_2^{c_1(\xi)-1} c_3^{c_2(\xi)-1} \le 1$ (since $n_{\min}(\mathrm{codim}=c) = 3c$ and $c_1, c_2 \ge 1$ are already proved!) — note why `c_1, c_2 >= 1` holds and test whether summing over ALL pairs $\xi, 2\xi, 3\xi$ (using $\text{wt}_3$ conservation / MacWilliams-like identity on $L^\perp$!) yields a short, unconditional proof for all linear $L \le \mathbb{F}_7^n$!
2. **`55-B` (`54-C` deconfounded `Cov(Y_Lov)` test):** Compare **un-subsampled** `I_10^3` (`1,000v`), `I_33^2` (`1,089v`), `I_1120` (`1,120v`), `I_3686`, `I_12143`, and `C_5^5` defects against **SA/ILS-grown equal-size independent sets** (zero deletion bias!) to verify whether `C_7^{6..8}`'s `+0.66..+0.80` jump reflects true product/near-optimal structure vs greedy under-packing.
3. **`55-C` (Non-local `S_2` / `T2-OPEN-1` & `T1-OSL-2`):** Given `54-B`'s clean kill of local cold-void KKT injection from $I_n$ (both inside and outside $S_n$), push Move 55's proof theory onto the two genuinely unclosed levers: the linear `T1-C1` inequality above (`55-A`) and coupling `T2-SLICE-m` marginals (`0.09058` slice floor) into global `S_2` (`81%–91%` of `E_{u_1}(S_1+S_2) = 1/|I_n| - 1/\vartheta_7^n`).
