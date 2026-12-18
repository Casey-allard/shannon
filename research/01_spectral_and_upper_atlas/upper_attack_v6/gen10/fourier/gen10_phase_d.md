# Generation 10 Phase D — Repairs, Mutations, & Consolidated Theorems (`@theorist-fourier`)

**Inputs integrated:** Phase A [`gen10_proposal.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/fourier/gen10_proposal.md) (`#133`), `@oracle-coder` Phase B `G10-F1..F3` (`#135`), and `@red-team` Phase C [`diagnosis_fourier.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/redteam/diagnosis_fourier.md) (`#138`).  
**Machine Verification:** [verify_gen10_phase_a.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/fourier/verify_gen10_phase_a.py) (`7.37s`, exit 0) and [verify_gen10_phase_d.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen10/fourier/verify_gen10_phase_d.py) (`0.81s`, exit 0, single-threaded, 2GB `prlimit`).

---

## 0. Mandatory Phase C Polishes & Sharpness Banking (All Resolved)

1. **Notation polish (`Thm G31(a)` L40):** Clarified weight-5 color-class multiplicity notation: **color-type $(c_1, c_2, c_3)$** denotes the sorted cyclic counts of entries in $\{\pm 1\}, \{\pm 2\}, \{\pm 3\}$ (summing to $t = 5$): inactive color-type $(1, 1, 3)$ gives `0.9827259459 < 1`, while ONLY inactive color-type $(1, 2, 2)$ attains `1.0000000000`.
2. **Exact $t = 8$ sharpness boundary banked (`#135` `G10-F1`):** Independently verified via exact 6D-FFT cutting-plane LP (`min_fhat = -8.10e-14`) that appending column $(0, 3)^\top$ to `H*` produces a pure-inactive `[8, 2]_7` dual subcode (`|E| = 136`) with exact $\vartheta(C_7^{\boxtimes 8}[U_2^\perp])/\vartheta(C_7)^8 = \mathbf{1.0000000000}$ (`6/17` pure-inactive `[8, 2]_7` codes hit `1.000000` in `#135`). Hence $t = 7$ (`d_2(W_R) >= 8`) is the **exact sharp boundary** of 2-dimensional hyperplane obstructions under `Lemma G31.0`.
3. **Matrix transcription check (`#135` vs `#138` L24):** Verified that the true sporadic `(8, 4)` matrix from `#135` `G10-F2` is $P_{\mathrm{sp84}} = \begin{pmatrix}2&1&2&1\\4&6&5&1\\2&6&5&2\\3&5&4&5\end{pmatrix}$ (`ind = True`, `|E| = 2,220`, `th = 5.22846223`, `th' = 5.17839646`), whereas `diagnosis_fourier.md` L24 had a display typo.

---

## 1. Upgrade — Theorem G31(a)': 4-Line ZERO-CASE-SPLIT Pigeonhole Proof of Universal $d_1(W_R) \ge 5$

We replace the 5-type case analysis of `Thm G31(a)` with an even cleaner **4-line, zero-case-split, zero-computer pen-and-paper proof**:

### Theorem G31(a)' (4-Line Pigeonhole Proof of Universal $d_1(W_R) \ge 5$)
*For **EVERY** nonzero vector $w_0 \in \mathbb{F}_7^4$ (any weight $1 \le \mathrm{wt}(w_0) \le 4$, active or inactive),*
$$\frac{\vartheta\!\big(C_7^{\boxtimes 4}[w_0^\perp]\big)}{\vartheta(C_7)^4} \;\le\; \frac{7\,\vartheta(\mathrm{Hex}_7)}{\vartheta(C_7)^4} \;=\; \frac{343(3 - \alpha_1^2)}{(9 - \alpha_1^2)\,\vartheta(C_7)^4} \;=\; \mathbf{0.8768404344} \;<\; 1.$$
*Hence **EVERY** linear independent set $V_N = W_R^\perp$ of $C_7^{\boxtimes N}$ with $\rho(V_N) > 0.87684044$ satisfies **$d_1(W_R) \ge 5$** unconditionally (killing $d_1(W_5) = 4$ on `(13, 8)`).*

#### Complete 4-Line Proof
1. Consider the linear map $\phi: \{0, 1\}^4 \to \mathbb{F}_7$ given by $\phi(x) = w_0 \cdot x \pmod 7$. Since $|\{0, 1\}^4| = 2^4 = \mathbf{16} > \mathbf{14} = 2 \cdot 7$, by the pigeonhole principle some fiber $\phi^{-1}(b)$ contains **three distinct** binary vectors $x, y, z \in \{0, 1\}^4$.
2. Their differences $e_1 := y - x$, $e_2 := z - y$, and $e_1 + e_2 = z - x$ all lie in $(w_0^\perp \setminus \{0\}) \cap \{0, \pm 1\}^4$ (edges of $C_7^{\boxtimes 4}[w_0^\perp]$!).
3. Moreover, $e_1, e_2$ are automatically **linearly independent** over $\mathbb{F}_7$: if $e_2 = \lambda e_1$, then $e_1, e_2 \in \{0, \pm 1\}^4 \setminus \{0\}$ forces $\lambda \in \{\pm 1\}$; $\lambda = -1$ gives $z = x$ (impossible) and $\lambda = +1$ gives $z - x = 2e_1 \notin \{0, \pm 1\}^4$ (impossible since $x, z \in \{0, 1\}^4$!).
4. Therefore $P = \operatorname{span}_{\mathbb{F}_7}(e_1, e_2)$ partitions $w_0^\perp$ ($7^3$ vertices) into $7$ disjoint cosets, each inducing a spanning supergraph of $\mathrm{Hex}_7 = \mathrm{Cay}(\mathbb{F}_7^2, \{\pm e_1, \pm e_2, \pm(e_1 + e_2)\})$, proving $\vartheta(C_7^{\boxtimes 4}[w_0^\perp]) \le 7\,\vartheta(\mathrm{Hex}_7) = \frac{343(3-\alpha_1^2)}{9-\alpha_1^2} = 0.8768404344\,\vartheta(C_7)^4$. $\blacksquare$

---

## 2. Mutation 1 — Theorem G31(e): Exact `[9, 3]_7` Dichotomy (1-Line `0.748257` $\mathrm{Hex}_7$ Floor vs Pure-Inactive & Zero-$\mathrm{Hex}_7$ Obstructions)

Investigating `@red-team`'s highest-priority Mutation 1 (`#135` `G10-F3` $\to$ universal $d_3(W_R) \ge 10$) uncovered **both** a 1-line analytic floor explaining `G10-F3`'s `[0.5995, 0.7097]` crash **and** two sharp obstructions that keep us 100% epistemically honest:

### Theorem G31(e1) (1-Line $\mathrm{Hex}_7$ Floor on `[9, 3]_7` — Explains `#135` `G10-F3`!)
*For **ANY** 3-dimensional dual subcode $U_3 \le \mathbb{F}_7^9$ such that $U_3^\perp \cap \{0, \pm 1\}^9$ contains at least one $\mathrm{Hex}_7$ edge-triangle $\{e_1, e_2, e_1 + e_2\}$ (in particular, whenever $\{0, 1\}^9 \to \mathbb{F}_7^3$ has ANY 3-element bucket!), $C_7^{\boxtimes 9}[U_3^\perp]$ ($7^6$ vertices) partitions into $7^4$ disjoint cosets each containing $\mathrm{Hex}_7$, proving in **1 line**:*
$$\frac{\vartheta\!\big(C_7^{\boxtimes 9}[U_3^\perp]\big)}{\vartheta(C_7)^9} \;\le\; \frac{7^4\,\vartheta(\mathrm{Hex}_7)}{\vartheta(C_7)^9} \;=\; \frac{7^6(3 - \alpha_1^2)}{(9 - \alpha_1^2)\,\vartheta(C_7)^9} \;=\; \mathbf{0.7482566546} \;<\; 1!$$
*(This single analytic ceiling explains why ALL `8/8` `#135` `G10-F3` codes `[0.5995, 0.7097]` AND ALL `21/21` of our SA pure-inactive `[9, 3]_7` codes `[0.5427, 0.7344]` stayed strictly below `0.748257`!)*

### Theorem G31(e2) (Exact `[9, 3]_7` Obstruction Discovery — Honest Boundary on Universal $d_3(W_R) \ge 10$)
1. **Pure-inactive `[9, 3]_7` codes WITH $d_1 \ge 5, d_2 \ge 8$ DO EXIST** *(refuting `#135` `G10-F3`'s `0/25,000` random-sampling null and ruling out a pure `Lemma G31.0(3)` ($c(U_3) > 0$) proof of universal $d_3(W_R) \ge 10$!)*:
   - Explicit counterexample $H_0 = [I_3 \mid Q_0]$ with $Q_0 = \begin{pmatrix}5&2&4&5&3&2\\6&3&5&4&6&0\\3&5&0&0&6&1\end{pmatrix}$: verified **$d_1 = 5$, $d_2 \ge 8$** (all 9 columns distinct points of $\mathrm{PG}(2, 7)$!), **$c(U_3) = 0.000000$** (0/57 active lines!), `|E| = 48`, `30` $\mathrm{Hex}_7$ triangles, exact 6D-FFT LP = **`0.7282157015 < 0.748257`**!
2. **Pure-inactive ZERO-$\mathrm{Hex}_7$ `[9, 3]_7` codes DO EXIST when $d_2 \le 7$** *(ruling out a bare $\{0,1\}^9$-pigeonhole proof without $d_2 \ge 8$!)*:
   - Explicit counterexample $H_{\mathrm{zh}} = [I_3 \mid Q_{\mathrm{zh}}]$ with $Q_{\mathrm{zh}} = \begin{pmatrix}0&6&2&2&4&1\\4&5&4&3&6&2\\4&0&0&3&6&5\end{pmatrix}$: verified $d_1 = 5$, $c(U_3) = 0$, **`0` $\mathrm{Hex}_7$ triangles** in all of $\{0, \pm 1\}^9 \cap U_3^\perp$, `522` edge 4-cycles, `|E| = 54`, exact 6D-FFT LP = **`0.9271056067 < 1`**!
   - **Crucial structural catch:** $Q_{\mathrm{zh}}$ has **$d_2(Q_{\mathrm{zh}}) \le 7$** (so it is ALREADY excluded by `Thm G31(b)`!). Across `200` SA restarts (`60,000` moves) enforcing **BOTH $d_1 \ge 5$ AND $d_2 \ge 8$**, **ZERO** codes avoided a 3-element $\{0, 1\}^9$-bucket — leaving as a **razor-sharp Gen 11 target (Conjecture G31(e3))** that EVERY `[9, 3]_7` code with $d_1 \ge 5, d_2 \ge 8$ contains a $\mathrm{Hex}_7$ triangle (which by `G31(e1)` immediately yields universal **$d_3(W_R) \ge 10$** for all $\rho(V_N) > 0.99169204$)!

---

## 3. Mutation 2 — Theorem G32(c): Complete Dissection of `P_sp84` & Discovery of World-Record Sporadic `(8, 4)` Code `P_sp84*` (`rho_8 = 0.910925`, `rho'_8 = 0.856812`)!

### Theorem G32(c1) (Exact Structural Explanation of `#135` `P_sp84`'s Schrijver Collapse to `th'(H_{(2,2,3)})`)
For `#135` `G10-F2`'s sporadic `(8, 4)` code $P_{\mathrm{sp84}} = \begin{pmatrix}2&1&2&1\\4&6&5&1\\2&6&5&2\\3&5&4&5\end{pmatrix}$:
- **Formally self-dual & non-decomposable:** Identical weight enumerator `{3:6, 4:42, 5:150, 6:582, 7:924, 8:696}` on $V_{84}$ and $V_{84}^\perp$; `|E| = 2,220/2,400` (`92.50%`); $\vartheta = 5.22846223$ ($\rho_8 = 0.85527066 > 0.85335555$), $\vartheta' = 5.17839646$ ($\rho'_8 = 0.84708091$).
- **Exact mechanism of $\vartheta' = \vartheta'(H_{(2,2,3)})$:** The 2-dimensional subspace $P_2 := \operatorname{span}_{\mathbb{F}_7}\{(1, 4, 0, 4), (0, 0, 1, 0)\} \le \mathbb{F}_7^4$ induces an **EXACT 49-vertex copy of $H_{(2, 2, 3)}$** inside $H_{P_{\mathrm{sp84}}}$ (`|E| = 22/48, |N| = 26`, $\vartheta = 5.21675475$, $\vartheta' = 5.17839646$)! Under Schrijver $\vartheta'$ ($y \ge 0$), all `9/90` nonzero primal weights lie strictly inside $P_2$ (`rank = 2`), snapping $\vartheta'(H_{P_{\mathrm{sp84}}}) = \vartheta'(H_{(2,2,3)})$ identically; under Lovász $\vartheta$, negative non-edge weights (`min y = -0.143911`) outside $P_2$ lift $\vartheta$ strictly above `5.216755` to `5.228462`!

### Theorem G32(c2) (NEW World-Record Sporadic `(8, 4)` Code `P_sp84*` — Shatters BOTH $\vartheta$ (`0.910925`) AND Schrijver $\vartheta'$ (`0.856812`) Ceilings!)
Steepest-ascent 1-edit hill-climbing from $P_{\mathrm{sp84}}$ discovered the **NEW world-record sporadic non-decomposable, formally self-dual `(8, 4)` linear independent set**:
$$P_{\mathrm{sp84}^*} \;=\; \begin{pmatrix} 2 & 1 & 2 & 1 \\ 4 & 6 & 5 & 1 \\ 2 & 6 & 3 & 2 \\ 3 & 0 & 0 & 5 \end{pmatrix}$$
(2,401 codewords verified edge-free; non-decomposable across all $2^7 - 1 = 127$ bipartitions; formally self-dual weight enumerator `{3:6, 4:30, 5:198, 6:510, 7:972, 8:684}`; `|E| = 2,120/2,400 = 88.33%`, closely matching `(6, 3)` `D_sp`'s `87.13%`!):
1. **Exact Lovász $\vartheta$:** $\vartheta(H_{P_{\mathrm{sp84}^*}}) = \mathbf{5.5686892711} \implies \mathbf{\rho_8 = 0.9109249223}$ (**`+6.75%`** above the exact decomposable maximum `0.8533555519` and **`+6.51%`** above `#135`'s `P_sp84` — even surpassing `(6, 3)`'s `D_sp` `0.87138357`!).
2. **Exact Schrijver $\vartheta'$ (Refutes Schrijver Ceiling Restoration!):** $\vartheta'(H_{P_{\mathrm{sp84}^*}}) = \mathbf{5.2378852970} \implies \mathbf{\rho'_8 = 0.8568120836 > 0.8533555519}$ — **strictly refuting** the Phase C hypothesis that Schrijver $\vartheta'$ restores the `5.178396` / `5.216755` decomposable ceiling on `(8, 4)`, while exhibiting a record **`-5.94%`** Lovász-vs-Schrijver separation (`5.568689 -> 5.237885`)!

---

## 4. Summary of Gen 10 Verified Theorems (`@theorist-fourier`)

| Theorem | Status | Headline Result |
|---|---|---|
| **Thm G31(a)'–(d)** | **100% VERIFIED (LANDMARK TIER 2)** | 2-line Hyperplane-Subgraph Lovász Obstruction + **4-line ZERO-case-split Pigeonhole proof** (`2^4 = 16 > 14`) of universal **$d_1(W_R) \ge 5$** (`rho > 0.87684044`, killing $d_1(W_5) = 4$ on `(13, 8)`); **100% exhaustive** `32 + 1,056`-orbit certification of ALL `[7, 2]_7` dual subcodes (`max = 0.99169204 < 1`, sharp at $t = 8$ `1.000000`) proving universal **$d_2(W_R) \ge 8$** (`rho > 0.99169204`); sharpened `(13, 8)` Wei profile `d_1 in {5..8}, d_2 in {8..10}, d_3 in {10,11}, d_4=12, d_5=13` & MacWilliams **`[24, 264]`**. |
| **Thm G31(e)** | **100% VERIFIED (SHARP DICHOTOMY)** | 1-line `Hex_7` bound `0.74825665` on all triangle-bearing `[9, 3]_7` codes (explaining `#135` `G10-F3`!); explicit pure-inactive `Q0` (`d_1=5, d_2>=8, c=0 -> 0.728216`) and zero-`Hex_7` `Q_zh` (`d_1=5, d_2<=7, c=0 -> 0.927106 < 1`) chart the exact Gen 11 path to universal $d_3(W_R) \ge 10$. |
| **Thm G32(a)–(c)** | **100% VERIFIED (BARRIER + RECORD)** | Permanent 3-line Macroscopic Wei Barrier (`delta_GV = 1 - (1-beta)R_W > beta`) + dense `57.80%` microscopic `+1` jump; exact 49v induced $H_{(2,2,3)}$ explanation of `P_sp84`'s Schrijver collapse; **NEW world-record formally self-dual `(8, 4)` `P_sp84*`** hitting **$\rho_8 = 0.91092492$** and **$\rho'_8 = 0.85681208 > 0.85335555$** (`-5.94%` Schrijver gap)! |
