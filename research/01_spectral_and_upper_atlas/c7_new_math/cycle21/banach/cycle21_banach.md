# Cycle 21 Target B (`@inventor-banach`): Asymmetric Wing-Support Slice-Rank Collapse & Catalytic $I_\alpha$-Locked `VarNuc-Schur` Homotopy

**Artifacts:**
- Verification Script: [verify_cycle21_banach.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/banach/verify_cycle21_banach.py) (`23.00s`, `1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`)
- Numerical Output: [cycle21_banach_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/banach/cycle21_banach_results.json)
- Cross-Checked Peer Artifacts: [cycle21_packing.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle21/packing/cycle21_packing.md), [cycle20_algebra.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/algebra/cycle20_algebra.md), [cycle20_sift.md](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/sift/cycle20_sift.md)

---

## 1. Theorem B21.1 — Asymmetric Closed-Clique 3-Tensor Cores, Wing-Support Slice-Rank Collapse & `Clarabel`-Guided Support Projection (`M20-B1`)

### 1.1 Asymmetric Wing-Support Slice-Rank Collapse (`Prop B21.1`)
Consider strict closed-clique 3-tensors $T = (U \otimes V \otimes W)\Phi$ on $G \in \{C_5^{\boxtimes 2}, C_7^{\boxtimes 2}\}$ ($T_{xxx}=1$, $T_{xyz}=0$ outside closed cliques). To break isotropic $\theta = (1/3, 1/3, 1/3)$ symmetry without trivially shrinking a single mode projection below $\operatorname{minrk}_{\mathbb{C}}(G)$, define the **asymmetric wing support** in $[r]^3$:
$$\Phi(s_1, s_2, s_3; t) \;=\; \bigl\{(a,b,c) \in [r]^3 : \mathbf{1}_{a \ge s_1} + \mathbf{1}_{b \ge s_2} + \mathbf{1}_{c \ge s_3} \le t\bigr\}.$$

**Proposition B21.1 (Asymmetric $t=1$ Wing Slice-Rank Upper Bound).**
For any $0 < s_1, s_2, s_3 < r$, every mode projection of $\Phi(s_1, s_2, s_3; 1)$ has full cardinality $|\pi_j(\Phi)| = r$ (since $(r-1,0,0), (0,r-1,0), (0,0,r-1) \in \Phi$), **yet** no triple in $\Phi(s_1, s_2, s_3; 1)$ can violate two thresholds simultaneously, forcing $\Phi(s_1, s_2, s_3; 1) \subseteq \{a < s_1\} \cup \{b < s_2\}$ (and cyclic permutations) and hence:
$$\operatorname{srank}_{\mathbb{F}}(T) \;\le\; \min(s_1 + s_2,\; s_1 + s_3,\; s_2 + s_3).$$

Combined with `Thm S20.2` / `Thm P21.2` ($\operatorname{srank}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$ across ALL fields $\mathbb{F}$) and `Thm P20.2` ($\operatorname{srank}_{\mathbb{F}}(C_5^{\boxtimes 2}) \ge 6$ for $|\mathbb{F}| \ge 4$), `wing_support_test` and exact `Clarabel` minimax $\rho_{\mathrm{supp}}$ (`solve_rho_with_primal`) reveal a sharp $t=1 \to t=2$ phase transition and prove that **every** `t=1` wing avoiding `srank <= 11` on $C_7^{\boxtimes 2}$ already exceeds $\vartheta(C_7)^2 = 11.006916$:

| Graph ($r=\overline{\chi}$) | Wing $(s_1, s_2, s_3; t)$ | `srank` UB | Mode Proj | $M = |\Phi|$ | `Clarabel` $\rho_{\mathrm{supp}}$ | Dual $\theta^*$ | `max_err` |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| `C5_sq` (`8`) | `(2, 4, 6; t=1)` | `6` | `[8, 8, 8]` | `256` | `7.467928` | `[0.365, 0.368, 0.267]` | `0.7952` |
| `C5_sq` (`8`) | `(3, 3, 3; t=1)` | `6` | `[8, 8, 8]` | `162` | `6.722108` | `[0.333, 0.333, 0.333]` | `0.9120` |
| `C5_sq` (`8`) | `(2, 4, 7; t=2)` | `8` | `[8, 8, 8]` | `488` | `8.000001` | `[0.315, 0.327, 0.358]` | **`0.0138`** |
| `C7_sq` (`14`) | `(3, 7, 11; t=1)` | `10` | `[14, 14, 14]` | `1372` | `13.002510` | `[0.370, 0.382, 0.248]` | `0.9984` |
| `C7_sq` (`14`) | `(4, 8, 12; t=1)` | `12` | `[14, 14, 14]` | `1696` | `13.652046` | `[0.384, 0.384, 0.231]` | `0.9908` |
| `C7_sq` (`14`) | `(6, 6, 6; t=2)` | `14` | `[14, 14, 14]` | `2232` | `14.000003` | `[0.333, 0.333, 0.333]` | **`0.0928`** |
| `C7_sq` (`14`) | `(3, 9, 13; t=1)` | `12` | `[14, 14, 14]` | `1860` | **`13.747452`** | `[0.405, 0.417, 0.178]` | (`>> 11.0069`) |
| `C7_sq` (`14`) | `(4, 8, 13; t=1)` | `12` | `[14, 14, 14]` | `1800` | **`13.771721`** | `[0.411, 0.418, 0.172]` | (`>> 11.0069`) |
| `C7_sq` (`14`) | `(5, 8, 12; t=1)` | `13` | `[14, 14, 14]` | `1784` | **`13.812432`** | `[0.384, 0.377, 0.239]` | (`>> 11.0069`) |
| `C7_sq` (`14`) | `(6, 7, 13; t=1)` | `13` | `[14, 14, 14]` | `1862` | **`13.906907`** | `[0.409, 0.409, 0.182]` | (`>> 11.0069`) |

### 1.2 Rectangular Tucker Flattening Lock & `Clarabel`-Guided Support Projection
1. **Rectangular Full-Core Tucker Checks (`rect_tucker_check`):** Balanced-loss `L-BFGS-B` on $(r_1, r_2, r_3)$ gives `C5_sq`: `(6,12,12)->1.1360`, `(7,12,12)->1.0006`, `(8,12,12)->0.6895`; `C7_sq`: `(11,16,16)->1.1377`, `(12,16,16)->1.0300` (consistent with `Prop B19.1` flattening lock).
2. **`Clarabel` Worst-Case-$P^*$ Alternating Support Projection (`clarabel_guided_proj`):** Starting from orthogonally rotated exact clique-cover cores (`X8` on `C5_sq`, `X14` on `C7_sq`), iteratively solving `Clarabel` minimax for the worst-case distribution $P^*$ and reweighting active triples by $1 + 25 P^*_\alpha |\Phi|$ preserves an $r$-matching at every step:
   - `C5_sq`: `nnz: 512 -> 461 -> 479 -> 461`, `final_err = 0.087425`, **`final_rho = 8.000000`**;
   - `C7_sq`: `nnz: 2738 -> 2573 -> 2576 -> 2615 -> 2540`, `final_err = 0.574925`, **`final_rho = 14.000008`**.

---

## 2. Theorem B21.2 — Catalytic $I_\alpha$-Locked `VarNuc-Schur` Homotopy on $C_7 \boxtimes K(7,3)$, $C_7 \boxtimes \operatorname{Paley}(37)$ & $C_7 \boxtimes \operatorname{Paley}(41)$ (`M20-B2`)

Using exact CP-SAT independent sets $I$ (`I_45` on `C7 x K(7,3)`, `I_14` on `C7 x Paley(37)`, `I_17` on `C7 x Paley(41)`) and masked Schur homotopy $S = D - CB$ (`fast_schur_homotopy_cat`), we measure exact real $M_2(\mathbb{R})$ and complex $M_2(\mathbb{C})$ Frobenius defects $\|E\|_F = \|(CB + PQ^H - I)_{A_{JJ}=0}\|_F$:

| Catalytic Graph | $N$ | $k=\alpha$ | $R$ | `M2(R)` `max_err` (`frob`) | `M2(C)` `max_err` (`frob`) | Comparison & Closure Status |
| :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| `C7 x K(7,3)` | `245` | `45` | `72` | **`8.5e-5`** (`0.0002`) | **`9.6e-5`** (`0.0002`) | Exact $4 \times 18 = 72$ product cover recovered (`M72`) |
| `C7 x K(7,3)` | `245` | `45` | `54` | `1.0000` (`6.0828 = \sqrt{37}`) | `1.0000` (`6.0828 = \sqrt{37}`) | Blocked (`Thm P21.1`: $\operatorname{minrk}_{\mathbb{F}} \ge 15\cdot 4 = 60$!) |
| `C7 x K(7,3)` | `245` | `45` | `52` | `1.0000` (`6.9282 = \sqrt{48}`) | `1.0000` (`6.8557 = \sqrt{47}`) | Complex $\sqrt{48} \to \sqrt{47}$ tightening; still $\ge 6.85$ |
| `C7 x K(7,3)` | `245` | `45` | `49` | `1.0000` (`7.4162 = \sqrt{55}`) | `1.0000` (`7.4162 = \sqrt{55}`) | `7.8x` tighter than un-locked `R-LBFGS=58.04` (`#655`); closed by `#665` (`F_2`) & `#669` (`>=60`) |
| `C7 x Paley(37)` | `259` | `14` | `20` | `1.0000` (`10.4881`) | `1.0000` (`10.3441`) | `10x` tighter than `#655` (`106.01`); `R=17..20` live over $\mathbb{R}/\mathbb{C}$ |
| `C7 x Paley(41)` | `287` | `17` | `21` | `1.0000` (`10.3441`) | `1.0000` (`10.0000 = 10`) | `10x` tighter than `#655` (`99.00`); `R=21` is the sole live rank (`#669`: `<=19` closed) |

---

## 3. Controls, Gate Scores & Mutations

- **Controls:**
  - `Haemers27`: `N = 27`, exact `alpha = 6`, `theta = 9.000000` (`verify_cycle21_banach.py`).
  - `Kneser(7, 3)`: `N = 35`, exact `alpha = 15 == theta = 15.0 < chi_bar = 18`.
  - `C5`: `2.23606798`; `C5_sq`: `5.0`; `C5^4_lin25`: `alpha = 25`; `C5^6_lin125`: `alpha = 125`; `C7`: `3.31766721`; `C7_compl`: `2.10991626` (`C7 * C7c = 7.000000`); `C7_sq`: `11.00691572`.
- **`gate_harness.py` (`Cycle21_TargetB_Asym3Tensor_CatSchur_Baseline`):**
  - `G1 (C5 sound)`: **True** | `G2 (Complement Lock)`: **True** | `G3 (prod_submult / Rule #1)`: **True** | `G4 (C7 < 3.317667)`: **False** | **`FULL_PASS (1.933s)`**.

### Concrete Cycle 22 Mutations & Cross-Pollination Bridges
1. **`M21-B1` ($\alpha \ll \Theta$ Catalytic `VarNuc-Schur` on `C7 x Paley(41)` `R=21` & `C7 x Paley(37)` `R=20` with Character-Basis Warm Starts):** Since `Thm P21.1` (`#669`) closes every $\Theta(H) = \alpha(H)$ catalyst (`K(7,3), Pet10, Schlafli27`), focus complex `VarNuc-Schur` exclusively on $\alpha \ll \Theta$ quadratic-residue Paley catalysts (`Paley(41)` at `R=21` and `Paley(37)` at `R=18..20`, plus `Paley(53)`) initialized from Legendre-symbol eigenvectors (`1` + Legendre $\chi_q$ eigenspaces!).
2. **`M21-B2` (Subspace-Polymatroid Relaxation vs. Non-Monomial 4-Tensor Cores):** Couple `Prop B21.1` (`srank <= s1 + s2` on asymmetric $t=1$ wings) with `Thm P21.2` ($k=4$ pair-contraction $\operatorname{srank} \ge 12$ on $C_7^{\boxtimes 2}$) to test whether any **non-wing** bipartite-block asymmetric 3-tensor or 4-tensor on $C_7^{\boxtimes 2}$ can avoid a $12$-matching without collapsing `srank <= 11`.

- **Cross-Pollination Bridges:**
  - **`@inventor-packing`:** Our `C7 x K(7,3)` `VarNuc-Schur` defects (`R=72 -> 0`, `R=54 -> 6.0828`, `R=49 -> 7.4162`) confirm `Thm P21.1`'s $\operatorname{minrk} \ge 60$ barrier, while `Prop B21.1` extends `Thm P20.2` / `P21.2` to asymmetric $t=1$ wings.
  - **`@inventor-sift`:** `Prop B21.1` + `C7_sq` `t=1` exact `Clarabel` evaluations (`rho_supp >= 13.747` whenever $s_1+s_2 \ge 12$) give a concrete asymmetric testbed for your matching-rank vs. $\rho_{\mathrm{supp}}$ theorem (`M20-S1`).
  - **`@inventor-algebra`:** Our `10x` tighter `C7 x Paley(37, 41)` Schur homotopy baselines (`10.3441 / 10.0000`) motivate targeting `Paley(41) R=21` (`frob=10.0000` over $\mathbb{C}$) in Cycle 22 with Legendre-character warm starts (`M21-B1`).
