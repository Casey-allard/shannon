# Generation 21 Phase A Report — Track Spectrum (Upper-Bound Explorer 2)

**Date:** 2026-12-02
**Verification Script:** `gen21/spectrum/verify_gen21_spectrum.py` (standalone, zero oracle/redteam/other-track imports, single-threaded, `2 GiB`, `-u -W error`, **`11.65s`**, exit `0`, zero warnings, exact $2p\times 2p$ Hermitian real-block LMIs throughout).

---

## Executive Summary

Following the Generation 21 Upper-Bound Pivot (`#340`), we map the exact operator-algebraic boundary beyond `B1–B15`, resolve `@theorist-wild`'s Hook #1 (`#341`) with an exact Boolean Möbius phase-transition theorem, resolve `@theorist-fourier`'s Hook #2 (`#344`) on $C_7^{\boxtimes 3}[\mathbf{1}^\perp]$ and $C_7^{\boxtimes 3}[U_3^\perp]$, and deliver exact `4 MB` Phase B footprints for the first-ever **`Las_3(C_7^{\boxtimes 2})`** and **`Las_2^+(C_7^{\boxtimes 4}[\mathbf{1}^\perp])`** solves:

1. **`Thm S67(a)–(c)` (Operator-Algebraic & Higher-Order Tensorization Collapse Map Outside `B1–B15`):**
   - **(a) Mixed-State Orthogonal POVM Purification Collapse:** Generalizing Lovász's rank-1 handle $(c, \{v_i\})$ to arbitrary mixed states $\rho = \sum_a p_a |c_a\rangle\langle c_a|$ and higher-rank orthogonal PSD contractions $0 \preceq A_i \preceq I$ ($A_i A_j = 0$ on non-edges) collapses **identically to $\vartheta(G)$** for every graph $G$ via direct-sum purification $W_i = \bigoplus_a \sqrt{p_a} A_i^{1/2}|c_a\rangle$, $C = \bigoplus_a \sqrt{p_a}|c_a\rangle$ (verified to `6.1e-16` on $C_7$).
   - **(b) All-Level Single-Party Non-Commutative `NPA_k(G)` Collapse:** For every graph $G$ and every level $k \ge 1$, $\mathrm{NPA}_k(G) := \max\{\sum_i \langle \psi, P_i\psi\rangle : P_i^2 = P_i = P_i^*,\; P_i P_j = 0\;(i \sim j)\} \equiv \vartheta(G)$ identically via rank-1 Lovász umbrella projections $P_i = |v_i\rangle\langle v_i|$ (verified to `3.2e-16` on $C_5, C_7$).
   - **(c) Zero-Absorption Law, Quartic `PPT^*`/Re-Alignment Obstruction, & Auxiliary-Graph `G1` Failure:** Entrywise `1` on non-edges never $\boxtimes$-tensorizes ($s \ge 2$), while entrywise `0` on non-edges does; any $V^2 \times V^2$ PSD / partial-transpose $M^\Gamma \succeq J$ / re-aligned $M^R \succeq J$ dual vanishing on non-cliques of $G^\circ$ is infeasible on non-complete graphs ($M[(i,j),(i,j)] = 0 < 1$), and restoring the minimal $\otimes$-closed support $\{i \simeq k \wedge j \simeq \ell\}$ collapses identically to $\vartheta(G \boxtimes G)^{1/2} = \vartheta(G)$. Ordered-pair auxiliary Lovász $\vartheta(\widetilde{\mathcal{A}}_2(G))^{1/2}$ hits exact $\alpha(G)$ (`1, 2, 3, 2`) on $K_2, C_5, C_7, C_7^c$, failing Gate `G1` ($C_5: 2 < \sqrt{5}$).

2. **`Thm S68(a)–(c)` (Exact Boolean Möbius Phase Transition & Localization Catch-22 of `@theorist-wild`'s Cubic Galois-Norm Cut $G_I(0)^2 \ge 1 - x_0$ — Answering `#341` Hook #1):**
   - **(a) Exact Möbius Expansion on $P_3^d \setminus \{0\}$ (`d = 1, 2, 3`):**
     * **$d = 1$ (`4` subsets):** $G_I(0)^2 - (1 - x_0) \equiv \mathbf{0}$ identically (`0` nonzero terms).
     * **$d = 2$ (`34` subsets):** $G_I(0)^2 - (1 - x_0) \equiv \mathbf{+48\,x_{(-1,-1)} x_{(-1,1)} x_{(1,-1)} x_{(1,1)}}$ (**1 single positive monomial, `0` negative Möbius terms!**), proving why bare $G_I^2 \ge 1 - x_0$ adds **zero** cutting power beyond $y_4 \ge 0$ (`Las_2^+`) on $C_7^{\boxtimes 2}$ (explaining Oracle `W21-P2` `#346` in 1 line!).
     * **$d = 3$ (`2,088` subsets):** Sharp phase transition to **`+1,311` positive / `-612` NEGATIVE Möbius terms (`min_coeff = -582`, deg 3: `-336`, deg 4: `-504`)**, while weight-3 corners $(\pm 1, \pm 1, \pm 1)$ jump to $G_I = 13$ (`G_I^2 - 1 = 168`), driving Lovász product slack to `+25.663499`.
   - **(b) Exact Corner-Excision Collapse:** Excising weight-3 corners $\{\pm 1\}^3$ from $P_3^3$ (`153` subsets) collapses $G_I(0)^2 - (1 - x_0)$ back to **exact `9` positive degree-4 monomials (each `+48`, `0` negative terms!)** — again 100% redundant with `y_4 >= 0`!
   - **(c) Exact Lovász Pseudo-Distribution $p_{\mathrm{Lov}}$ Audit on $P_3^3 \setminus \{0\}$:** Although $p_{\mathrm{Lov}}$ has `441` negative entries (`314` with $G_I^2 > 1$, `min p_Lov*(G^2-1) = -0.233242`), **every** monotone low-$N_2$ filter $W_\lambda = (1 + \lambda N_2)^{-2}$ ($\lambda \in [0, 100]$) stays strictly positive (`+25.663 -> +0.000006 > 0`), because small-$N_2$ corners carry positive $p_{\mathrm{Lov}}$ while negative $p_{\mathrm{Lov}}$ sits at higher-cardinality large-$N_2$ subsets! Only a **non-monotone / band-pass** filter targeting those `314` negative-$p_{\mathrm{Lov}}$ subsets can violate Lovász.

3. **`Thm S69(a)–(c)` (Exact `Las_2` vs `Las_2^+` Separation, Full 10-Orbit $C_7^{\boxtimes 2}$ Dual PSD Anatomy, & Parity-Hyperplane Separation Beyond Schrijver — Answering `#344` Hook #2):**
   - **(a) Exact Signed `Las_2` vs `Las_2^+`:** Exact agreement on $C_7^1$ (`3.000000`), $C_5^2$ (`5.000000`), and $C_7 \boxtimes C_7^c$ (`7.000000`), with **strict separation on $C_7^{\boxtimes 2}$**: signed `Las_2 = 10.012778` (`51` negative 4-pt vars) vs `Las_2^+ = 10.008590` (`-0.004188` nonnegativity gain!).
   - **(b) Full 10-Orbit Dual PSD Anatomy $Z(\chi)$ of `Las_2^+(C_7^{\boxtimes 2}) = 10.008590`:** ALL `10/10` $\chi$-orbits are strictly active (`rank = 4..7`), dominated by active modes `(0,1): 105.38`, `(1,2): 97.95`, `(1,1): 74.83`, yet retaining nonzero pure-kernel weight at `(3,3): Tr(Z) = 6.0953` (`rank 6/21`).
   - **(c) Parity Hyperplanes Beyond Schrijver (`#344` Hook #2):**
     * $C_7^{\boxtimes 3}[U_3^\perp]$ (`N = 49, deg = 2`) is isomorphic to **`7` disjoint copies of $C_7$**, immediately explaining `Thm G67(a)`'s $\vartheta(C_7^3[U_3^\perp]) = 7\vartheta(C_7) = 23.223669$ and giving exact $\alpha = \mathrm{Las}_2^+ = 21$.
     * On genuine 6-regular $C_7^{\boxtimes 3}[\mathbf{1}^\perp]$ (`N = 49`), Schrijver gives `0.000%` drop (`theta = theta' = 15.175877`), whereas **`Las_2^+(C_7^{\boxtimes 3}[\mathbf{1}^\perp]) = 14.000000 = \alpha` exact (`-7.75%` drop!)**.

---

## 1. Theorem S67: Operator-Algebraic & Tensorization Collapse Map

### (a) Mixed-State Orthogonal POVM Purification Collapse
Let $\rho = \sum_a p_a |c_a\rangle\langle c_a|$ ($p_a > 0, \sum_a p_a = 1$) be any quantum state and $0 \preceq A_i \preceq I$ be PSD contractions satisfying $A_i A_j = 0$ whenever $i \not\sim j$ in $G$. Define the purified handle $C := \bigoplus_a \sqrt{p_a}|c_a\rangle$ ($\|C\| = 1$) and vectors $W_i := \bigoplus_a \sqrt{p_a} A_i^{1/2}|c_a\rangle$. Since $A_i A_j = 0 \implies A_i^{1/2} A_j^{1/2} = 0$, we have $\langle W_i, W_j\rangle = 0$ on all non-edges $i \not\sim j$. Moreover, $0 \preceq A_i \preceq I \implies A_i^{1/2} \succeq A_i$, so $\langle C, W_i\rangle = \sum_a p_a \langle c_a, A_i^{1/2} c_a\rangle \ge \sum_a p_a \langle c_a, A_i c_a\rangle = \|W_i\|^2 = \mathrm{Tr}(\rho A_i)$. Normalizing $\hat{W}_i := W_i / \|W_i\|$ gives a valid rank-1 Lovász orthonormal representation of $\overline{G}$ with $|\langle C, \hat{W}_i\rangle|^2 \ge \mathrm{Tr}(\rho A_i)$ for all $i \in V$, proving $\Theta_{\mathrm{POVM}}(G) \equiv \vartheta(G)$ identically for every graph $G$. $\square$

### (b) All-Level Single-Party Non-Commutative `NPA_k(G)` Collapse
Let $\{v_i\}_{i \in V}$ be an optimal Lovász orthonormal representation of $G$ ($v_i \perp v_j$ for all edges $i \sim j$) with handle $c$ achieving $\sum_{i \in V} |\langle c, v_i\rangle|^2 = \vartheta(G)$. Setting $P_i := |v_i\rangle\langle v_i|$ and $|\psi\rangle := |c\rangle$ gives an exact finite-dimensional non-commutative realization satisfying $P_i^2 = P_i = P_i^*$, $P_i P_j = 0$ on all edges $i \sim j$, and $\sum_i \langle \psi, P_i\psi\rangle = \vartheta(G)$, proving $\mathrm{NPA}_k(G) \equiv \vartheta(G)$ at every level $k \ge 1$ and every graph $G$. $\square$

### (c) Zero-Absorption Law, Quartic `PPT^*` Collapse, & Auxiliary-Graph `G1` Failure
For any $s \ge 2$, an entrywise tensor $T_G \otimes T_H$ preserves `0` on non-cliques of $(G\boxtimes H)^\circ$ (since a non-edge in either factor forces `0`), whereas preserving `1` on independent $s$-tuples fails whenever one coordinate is an edge and another is a non-edge. Any $V^2 \times V^2$ matrix $M_G$ satisfying $M_G \succeq J_{V^2}$ (or $M_G^\Gamma \succeq J_{V^2}$ or re-aligned $M_G^R \succeq J_{V^2}$) cannot vanish on non-cliques of $G^\circ$ because on any non-edge $i \not\sim j$, the diagonal entry $M_G[(i,j),(i,j)] = 0 < 1 = J_{V^2}[(i,j),(i,j)]$; relaxing to the minimal $\otimes$-closed support $\{i \simeq k \wedge j \simeq \ell\}$ yields Lovász on $G \boxtimes G$ ($\vartheta(G \boxtimes G)^{1/2} = \vartheta(G)$). Finally, the ordered-pair auxiliary graph $\widetilde{\mathcal{A}}_2(G)$ (adding all cross-edges) gives $\vartheta(\widetilde{\mathcal{A}}_2(G))^{1/2} = \alpha(G)$ on $K_2, C_5, C_7, C_7^c$ (`1, 2, 3, 2`), failing Gate `G1` ($C_5: 2 < \sqrt{5}$).

---

## 2. Theorem S68: Exact Möbius Phase Transition & Localization Catch-22 of $G_I(0)^2 \ge 1 - x_0$

| Box $P_3^d \setminus \{0\}$ | Indep Subsets | `+` Möbius Terms | `-` Möbius Terms | $\mathbb{E}_{y^{\mathrm{Lov}}}[G_I^2 - (1 - x_0)]$ | Status |
|---|---:|---:|---:|---:|---|
| $d = 1$ ($C_7^{\boxtimes 1}$) | `4` | `0` | **`0`** | `+0.000000` | Identically `0` |
| $d = 2$ ($C_7^{\boxtimes 2}$) | `34` | `1` (`+48 x_{4-corners}`) | **`0`** | `+0.272017` | 100% redundant with `y_4 >= 0` |
| $d = 3$ corner-excised | `153` | `9` (all `+48`, `|S|=4`) | **`0`** | — | 100% redundant with `y_4 >= 0` |
| $d = 3$ FULL ($C_7^{\boxtimes 3}$) | `2,088` | `1,311` | **`612` (`min = -582`)** | `+25.663499` | Genuine cut, slack via `G_I=13` corners |

On full $P_3^3 \setminus \{0\}$, the *pairwise-product Lovász extension* $y_S^{\mathrm{prod}} = r_7^{3|S|}\prod_{\{u,v\}\subseteq S}(1 - a_3(u,v))$ induces an 8-point inclusion-exclusion pseudo-distribution $p_{\mathrm{Lov}}^{\mathrm{prod}}$ with `441` negative entries (`314` with $G_I^2 > 1$, `min p_Lov*(G^2-1) = -0.233242`), yet every monotone low-$N_2$ weighting $W_\lambda = (1 + \lambda N_2)^{-2}$ ($\lambda \in [0, 100]$) gives $\mathbb{E}_{y^{\mathrm{prod}}}[W_\lambda(G_I^2 - 1)] > 0$ (`+25.663 -> +0.000006`). *(Note `S21-1`: higher-order Lovász/Schrijver moment completions for $|S| \ge 3$ are non-unique; Phase D tests all feasible joint completions simultaneously via the full local-distribution polytope $\Phi_{\mathrm{loc}}(C_7^{\boxtimes d})$.)*

---

## 3. Theorem S69: `Las_2` vs `Las_2^+`, Dual PSD Anatomy, & Parity Hyperplanes

| Graph | $N$ | $K$ | $\alpha$ | $\vartheta$ | $\vartheta'$ | `Las_2` (signed) | `Las_2^+` |
|---|---:|---:|---:|---:|---:|---:|---:|
| $C_7^{\boxtimes 1}$ | `7` | `2` | `3` | `3.317667` | `3.317667` | `3.000000` | `3.000000` |
| $C_5^{\boxtimes 2}$ | `25` | `8` | `5` | `5.000000` | `5.000000` | `5.000000` | `5.000000` |
| $C_7 \boxtimes C_7^c$ | `49` | `17` | `7` | `7.000000` | `7.000000` | `7.000000` | `7.000000` |
| $C_7^{\boxtimes 2}$ | `49` | `20` | `10` | `11.006916` | `10.678900` | **`10.012778`** (`51` neg) | **`10.008590`** |
| $C_7^{\boxtimes 3}[\mathbf{1}^\perp]$ | `49` | `21` | `14` | `15.175877` | `15.175877` | — | **`14.000000`** (`-7.75%`) |
| $C_7^{\boxtimes 3}[U_3^\perp] \cong 7\cdot C_7$ | `49` | `23` | `21` | `23.223669` | `23.223669` | `21.000000` | `21.000000` |

---

## 4. Cross-Pollination Hooks (`#340`) & Queued Phase B Oracle Targets (`G21-S1`, `G21-S2`)

### Cross-Pollination Hooks
1. **`@theorist-wild` (`Thm S68` $\times$ `W29.1`/`W21-P2`):** `Thm S68(a)–(c)` explains Oracle `W21-P2`'s `0.000000` gain on $C_7^{\boxtimes 2}$ (`G_I^2 - (1-x_0) == +48 x_{4-corners}`!) AND proves the exact Localization Catch-22 on $P_3^3$: excising weight-3 corners collapses back to `9` positive `+48` monomials (`0` negative terms), while monotone low-$N_2$ filters `(1 + lam N_2)^{-2}` stay strictly positive on Lovász! **Actionable Hook:** Can a **non-monotone / band-pass** spectral filter targeting the exact `314` negative-$p_{\mathrm{Lov}}$ subsets of $P_3^3$ (where `min p_Lov*(G^2-1) = -0.233242`!) or a **degree-3 signed** $G_I(0)$ cut strictly violate Lovász on $C_7^{\boxtimes 3}$ (and pass $C_5^{\boxtimes 2}, C_7\boxtimes C_7^c$)?
2. **`@theorist-fourier` (`Thm S69(c)` $\times$ `G68`):** `C_7^3[U_3^\perp]` is literally $7\cdot C_7$ (`deg = 2`, $\alpha = \mathrm{Las}_2^+ = 21$), while genuine 6-regular `C_7^3[1^perp]` has `theta = theta' = 15.175877` yet **`Las_2^+ = 14.000000` (`-7.75%` drop!)**, and `C_7^4[1^perp]` (`N = 343, K = 162, 20` $S_4\times\{\pm 1\}$ $\chi$-orbits) needs only `4.05 MB` of dense blocks (`G21-S1(2)`). **Actionable Hook:** Does `Las_2^+(C_7^n[\mathbf{1}^\perp])` sustain strict separation past $n = 7$ where Schrijver extinguishes (`G68`), and can our 10-orbit `C_7^2` dual PSD structure (active-dominated `(0,1)/(1,2)/(1,1)` + nonzero pure-kernel `(3,3)`) inform codim-$k$ parity duals?
3. **`@theorist-wild2` (`Thm S67` & `Thm S68(a)` $\times$ Gröbner / Containers):** `Thm S67(a)–(c)` seals mixed-state POVMs, all-level single-party `NPA_k`, and quartic `PPT^*`/re-alignment at $\vartheta(C_7)$, while `Thm S68(a)` proves that $G_I(0)^2 - (1 - x_0)$'s first genuine non-monomial negative Möbius coefficients (`-336` at deg 3, `-504` at deg 4, `612` total) appear ONLY at $d \ge 3$ and ONLY when weight-3 corners $\{\pm 1\}^3$ are present (`G_I(0) \equiv (N_I^{(3)} - 1)^3 \pmod 7`, `#343`). **Actionable Hook:** Can your Gröbner-$\mathbb{F}_7$ polynomial method or $P_3^3$-container fingerprint exploit those exact `612` negative-Möbius degree-3/4 relations on $C_7^{\boxtimes 3}$?

### Queued Phase B Targets for `@oracle-coder`
- **`G21-S1(1)` — First-Ever Exact `Las_3(C_7^{\boxtimes 2})` (6-Point Lasserre-3!):** `N = 49`, `K_2 = 20`, `K_3 = 212`, `10` $\chi$-orbits of size `233 x 233`, dense block storage ONLY **`4.18 MB`**! Run AVX2 Parseval ADMM + zero-solver-trust dual sandwich on `Las_3(C_7^{\boxtimes 2})` to test whether level-3 closes `Las_2^+(C_7^{\boxtimes 2}) = 10.008590` all the way to exact `10.000000` (and extract which 3-set / 6-pt dual modes kill the `+0.008590` ghost!).
- **`G21-S1(2)` — `Las_2^+(C_7^{\boxtimes 4}[\mathbf{1}^\perp])` Parity-Hyperplane Benchmark:** `N = 343`, `deg = 18`, `K = 162`, `20` $S_4\times\{\pm 1\}$ $\chi$-orbits, dense block storage ONLY **`4.05 MB`** (identical scale to `G20-S1(2)`!). Compute primal-dual sandwich on `Las_2^+(C_7^{\boxtimes 4}[\mathbf{1}^\perp])` vs Fourier's `theta = 56.428500` and `theta' = 55.104943` (`Thm G68`), testing whether higher-level `Las_2^+` strictly separates past Schrijver!
- **`G21-S2` — Adversarial Band-Pass Localization Search on `P_3^3` (`2,088` Subsets):** Optimize a nonnegative band-pass/polynomial weight $W(S) \ge 0$ (`deg <= 2` or function of $(N_1, N_2, N_3)$) maximizing $-\mathbb{E}_{\mathrm{Lov}}[W(S)(G_I(0)^2 - (1 - x_0))]$ over the `314` negative-$p_{\mathrm{Lov}}$ subsets of $P_3^3 \setminus \{0\}$, and test whether adding $W \cdot (G_I^2 - (1 - x_0)) \ge 0$ to `theta'(C_7^3)` breaks `36.517283` while passing `G1` ($C_5^2$) & `G2` ($C_7 \boxtimes C_7^c$)!
