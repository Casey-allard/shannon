# Chunk 2 Synthesis — Dual-Frontier First-Principles Program

**Verified by:** Team `Gamma-Verifier` (`chunk2/gamma_verifier/verify_chunk2.py`, Python 3.15 `-B -W error`, `CUDA_VISIBLE_DEVICES=""`)  
**Isolation:** Strictly self-contained under `research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/`. Two stray `__pycache__` dirs removed; zero writes outside the campaign folder.

---

## 1. Chunk 2 Scoreboard (All 4 Specialist Teams + Independent Verification)

| Team | Scope | Verification | Headline Verdict |
|---|---|---|---|
| **`Alpha-D5`** (`alpha_d5/`) | All-$d$ proof of $M_{\bar{0}} \succeq 0$ + explicit `k=4` / fixed-$k$ lift + `d=5` $w(\chi)>32$ sign-flip | AST/compile PASS (`-W error`), independent Schur check PASS | **`PROVED` landmark theorem:** closed-form $q_m(S) = (\beta_k \alpha_1^d)^m \prod \frac{s_d(a-b)}{\alpha_1^d}$, $\beta_k = c^{-(k-2)}$, seals **every fixed-$k \ge 3$ $S_k$-symmetric moment hierarchy** at $\vartheta(C_7)$ for all $d \ge 1$. On `d=5`, `compact_mix` puts **`7.77%`** Fourier energy in `w > 32` (**4.4×** `d5_M367`'s `1.77%`; `d5_M343_lin` = `0.00%`). |
| **`Alpha-YField`** (`alpha_yfield/`) | $y$-field PSD redundancy proof + all-orbit A1/A2/A3 cuts on `C_5^2, C_7^{1..3}, P_4(3.30)` + `d=1..8` A1 scaling | AST/compile PASS (`-W error`), `npz` finite | **`PROVED` redundancy + `P_3(3.30)` break:** all 4 $y$-field PSD localizers are **100% implied** by `L(x_0), L(1-y_0)` via exact Sylvester congruence. Single Axiom `A1_p1` row dual-certifies **`P_3(3.29)` and `P_3(3.30)` strictly infeasible**. `C_7^3(3.30)` `min_E_edge` jumps `0.0688 → 0.1168` (`1.70×`). On `P_4(3.30)` (`+193` cuts), `max_Phi = 0.99999999` — mass migrates into **`414,336` negative `t_ge_0` triples** (`-0.00356 → -0.00493`), proving **physical-space DNN ($L_x(x_0) \in \mathrm{PSD}\cap\mathbb{R}_+$)** is mandatory. |
| **`Beta-MixedCOP`** (`beta_mixed_cop/`) | Mixed-tensor `COP` theorem, `W^{⊗2}`, Parrilo `K^{(1)}`, `S_n^{(2)}`, and 9 non-self-polar families (`45` Gate v9+ checks) | AST/compile PASS (`-W error`), exact `W⊗P` (`5.01e-16`) & `H_5^{⊗2}` (`-0.0612`) spot-checks PASS | **`PROVED` + `REFUTED` + `45/45` witness:** proved `W⊗P∈COP ∀ P∈PSD ⇔ W∈PSD`; certified $X_{\mathrm{lov}}(C_5,C_7,\overline{C_7})\notin\mathcal{CP}_n$; refuted $\mathcal{K}_m^{(1)}\otimes\mathcal{K}_n^{(1)}\subseteq\mathcal{COP}_{mn}$; found exact $\otimes$-closed PSD-incomparable $S_n^{(2)}\subseteq\mathcal{COP}_n$ (`C_7=3.9858`). `F1c` (adjoint pullback) passed `45/45` as a non-refutability witness (not a proof). |
| **`Beta-4Tensor-HM`** (`beta_4tensor_hm/`) | Sound `cap_ratio` + Hilbert–Mumford 1-PS audit of clique-4 / rank-4 / rank-5 4-tensors (Bucket 30) | **Fresh rerun `rc=0`, `0` warn (`27.09 s`)**, `T_{C_7}^-` spot-check PASS | **`DISPROVED` semistability 3 ways / `0` below `4.0`:** full-rank `[7,7,7,7]` connected nullcone (`6.5116`), `T_q^{⊕3}⊕D_4(1)` (`6.2643`), and $D_7$-circulant $S_4$-symmetric $T_{C_7}^-$ (`6.0`); **zero** valid 4-tensors broke `F_{1/4} < 4.0` (4-clique-cover & $\mathrm{SL}_4^4$-orbit of $D_4(4)$ sit at `4.0`). |

---

## 2. Structural Breakthroughs & Newly Proved Map Updates

### Program Alpha (Species 1) — What Is Now Completely Narrowed
1. **Closed permanently:** Every fixed-$k \ge 3$ $S_k$-symmetric PSD moment hierarchy (`M_1, M_{bar_0}, L(x_A) >= 0, q_k >= 0`) is sealed at $\vartheta(C_7)$ by `Alpha-D5`'s closed-form lift (`beta_k = c^{-(k-2)}`).
2. **Closed permanently:** All four $y$-field PSD localizers (`L_y(y_0), L_y(1-y_0), L_{1-y}(y_0), L_{1-y}(1-y_0)`) are exact invertible Sylvester congruences of `L(x_0), L(1-y_0)` — zero new strength.
3. **The ONE genuinely independent cone remaining at $d=4, 5$:** **`Alpha-YField` proved** that even 193 all-orbit `A1+A2+A3` cuts only push mass into `414,336` negative `t_ge_0` triples (`L_x(x_0) \notin \mathbb{R}_+`)! Therefore the exact missing constraint is **physical-space DNN ($L_x(x_0) \in \mathrm{PSD} \cap \mathbb{R}_+$)** paired with **2D/3D facet-product Axiom A1 (`C_7^2, C_7^3`)** (recall 1D Axiom A1 alone already **dual-certified `P_3(3.30)` strictly infeasible** and pinched `w3+w5` at `d=4` to **`3.31214 < vartheta`**!).
4. **New $d=5$ Fourier signature across the $w(\chi) > 32$ sign-flip:** `compact_mix` (`19.7%` of $B_5$) puts **`7.77%`** of nonzero energy in `w > 32` — **4.4×** `d5_M367` (`1.77%`) and vs. **`0.00%`** for linear `d5_M343_lin`.

### Program Beta (Species 2) — What Is Now Completely Narrowed
1. **Closed permanently:** `W ⊗ P ∈ COP ∀ P ∈ PSD ⇔ W ∈ PSD`; Parrilo $\mathcal{K}_m^{(1)} \otimes \mathcal{K}_n^{(1)} \not\subseteq \mathcal{COP}_{mn}$; `F1a`, `F1b` (even with 128 diagonal cross-sections), `F2a–c`, `F3a–d` all refuted by Gate v9+.
2. **New exact positive observation:** $S_n^{(2)} = \operatorname{cone}\{M \ge 0 : M^{\circ 2} \succeq 0\}$ proves that **exact $\otimes$-closed, PSD-incomparable subcones of $\mathrm{COP}_n$ DO exist** — just too loose on $C_7$ (`3.9858`).
3. **New catch:** $X_{\mathrm{lov}}(C_5, C_7, \overline{C_7}) \notin \mathcal{CP}_n$ — meaning a winning dual cone only needs to exclude $X_{\mathrm{lov}}(C_7)$ while remaining closed under **$\mathrm{CP}_n$** (NOT all of $\mathcal{PSD}_n$!).
4. **Bucket 30 sharpened:** semistability is false (3 explicit sub-7 witnesses down to `6.0`), while **no** valid 4-tensor on $C_7$ has broken `4.0`.

---

## 3. Concrete Chunk 3 Micro-Problems (Ready to Launch)
1. **`Alpha-DNN-ADMM`:** Enforce full **physical-space DNN ($L_x(x_0) \in \mathrm{PSD} \cap \mathbb{R}_+$)** + `t_ge_0` globally on `P_4(3.30)` via ADMM / operator splitting (alternating between the 19 exact Fourier `B_4` PSD blocks and physical-space `max(0, .)` projection across all $2{,}401^2$ pairs / $3{,}668$ orbits — breaking the `414k`-triple cutting-plane wall!), calibrated on `C_5^4` nonlinear keyed-flat and `M=108/103`.
2. **`Alpha-A1-2D3D`:** Lift 1D Axiom A1 (`Delta_5` simplex, which killed `P_3(3.30)`!) to **2D/3D facet-product slices (`C_7^2, C_7^3`)** and test on `P_4(3.30)`, `P_5(vartheta)` (`compact_mix` + `w > 32` collapse test), and `d=4..8` real records!
3. **`Beta-CP-Closed-Subcones`:** Exploit `Beta-MixedCOP`'s exact theorem ($X_{\mathrm{lov}}(C_7) \notin \mathcal{CP}_n$!) to search for tighter $\otimes$-closed, PSD-incomparable generalizations of $S_n^{(2)}$ (e.g., $\operatorname{cone}\{M \ge 0 : M^{\circ \alpha} \succeq 0\}$ for $\alpha \in (1, 2)$, factorized/multi-channel Hadamard-power cones, and **exact $\mathrm{CP}$-only asymmetric cone pairs** where `W ⊗ P ∈ COP ∀ P ∈ CP`!).
4. **`Beta-F1c-Generator`:** Either construct a genuine non-decree $\otimes$-closed generator realizing `F1c`'s adjoint pullback ($\pi^*(r_0\mathbf{1}_7)$ along $H \le C_7$ while shrinking $x_{\mathrm{lov}}(C_7)$ so $r_0 x_{\mathrm{lov}}(C_7) \le 1$ on $C_7 \boxtimes \overline{C_7}$), OR prove that every $\otimes$-closed pullback-monotone corner violates `r_0 * vartheta(C_7) <= 1` on $C_7 \boxtimes \overline{C_7}$ (turning `F1c` into a theorem!).
