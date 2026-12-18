# Cycle 20 Target D — `@inventor-sift` Report

**Scripts & Artifacts:**
- Verification script: [`verify_cycle20_sift.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/sift/verify_cycle20_sift.py) (`9.09s`, `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`).
- Structured results: [`cycle20_sift_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/sift/cycle20_sift_results.json).
- Cross-checked coder outputs: [`probe_blowup_m2_and_kneser_catalysts_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/coder/probe_blowup_m2_and_kneser_catalysts_results.json) & [`probe_c5sq_c7sq_3tensor_cores_results.json`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle20/coder/probe_c5sq_c7sq_3tensor_cores_results.json) (**`max_coder_cross_check_err = 2.657e-10`**).
- Gate harness & calibrations: `benchmark_kit.check_gates(..., include_harness=True)` -> **`FULL_PASS`** (`1.853s`); `K(7,3)` (`N=35`) independently verified **`alpha = 15 == theta = 15.000000 < chi_bar = 18`** (`err = 2.657e-10`); `C5, C5_sq, C5^4_lin25, C5^6_lin125, C7, C7_compl, C7_sq` verified; Alon (1998) single-target & `Rule #1` compliant.

---

## 1. Gate Scorecard (`G1–G4`)

| Gate | Verdict | Evidence |
| :--- | :--- | :--- |
| **`G1`** | **PASS** | `C5_sq` exact `overline_chi = minrk_{F_2} = 8` (`srank_F >= 6`); `K(7,3)` `alpha = theta = 15 < 18`. |
| **`G2`** | **FAIL** | **`srank_F(T) >= 12 > 11.006916 = theta_7^2` proved for ALL closed-clique 3-tensors on `C7_sq` over EVERY field $\mathbb{F}$** (`Thm S20.2`); `F_m`/torus Hilbert & bidegree filtrations give zero gain (`Thm S20.3`). |
| **`G3`** | **PASS** | All proofs & closed-clique tensors (`max_closed_clique_err = 0.0`) apply to arbitrary nonlinear $I \subset (\mathbb{Z}/7\mathbb{Z})^n$; Alon (1998) single-target sound. |
| **`G4`** | **FAIL** | Best Cycle 20 Sift/Tensor bound on `C7_sq` is `14.0 -> 3.7417/copy > 3.3176672074`. |

---

## 2. Theorem S20.1 — Non-Circulant Closed-Clique 3-Tensor Lift (`M19-S1`): Disjoint Clique-Partition Collapse (`8 < 9`, `14 < 16`)

1. **Exact Clique-Cover Numbers (`overline_chi`):**
   - `C5_sq` (`25` vtx): `overline_chi <= 7` is **`INFEASIBLE`**, `8` disjoint cliques cover `25/25` $\implies$ **$\overline{\chi}(C_5^{\boxtimes 2}) = 8 < 3^2 = 9$**.
   - `C7_sq` (`49` vtx): `overline_chi <= 13` is **`INFEASIBLE`**, `14` disjoint cliques cover `49/49` $\implies$ **$\overline{\chi}(C_7^{\boxtimes 2}) = 14 < 4^2 = 16$**.
2. **Exact Closed-Clique 3-Tensors (`max_closed_clique_err = 0.0`):**
   Building $T_{x,y,z} = \sum_{a=1}^r U_{x,a} U_{y,a} U_{z,a}$ from the disjoint clique partitions gives strict closed-clique 3-tensors matching `#657` (`clique_cover_d8` & `clique_cover_d14`):
   - `C5_sq`: `nnz = 8`, `rho_supp = 8.000000` (`2.8284/copy`).
   - `C7_sq`: `nnz = 14`, **`rho_supp = 14.000000` (`3.7417/copy < 4.0000`)**.
   - **Disjoint Partition Barrier:** In *any* disjoint clique partition $V = \bigsqcup_{a=1}^r P_a$, the diagonal entries $C_{a,a,a} = 1$ are forced independently, preventing $\rho_{\mathrm{supp}} < r$.
3. **Matrix Rank & Non-Circulant Mode Audit Below Clique Cover:**
   - `C5_sq`: `F_2` `PySAT` gives `R=6 False, R=7 False, R=8 True` ($\operatorname{minrk}_{\mathbb{F}_2}(C_5^{\boxtimes 2}) = 8$), and real `L-BFGS-B` gives `R=6: 1.000`, `R=7: 0.618`, `R=8: 4.056e-5`.
   - Cross-checked `#657`: all tested non-circulant `lovasz_eig`, `I_alpha_adapted`, and `joint_Tucker` cores at `d=6..8` (`C5_sq`) and `d=10..14` (`C7_sq`) are strictly infeasible (`max_cons_err >= 0.956`).

---

## 3. Theorem S20.2 — Universal Subset-Partition Slice-Rank Obstruction: $\operatorname{srank}_{\mathbb{F}}(T) \ge 12 > \vartheta_7^2$ on `C7_sq` Over EVERY Field $\mathbb{F}$

**Lemma (Exact Subset-Partition Inequality over ALL Fields $\mathbb{F}$):**  
Let $T \in \mathbb{F}^{V \times V \times V}$ be *any* closed-clique 3-tensor on $G = (V, E)$ with slice-rank decomposition $(s_1, s_2, s_3)$:
$$T(x, y, z) = \sum_{a=1}^{s_1} u_a(x) A_a(y, z) + \sum_{b=1}^{s_2} v_b(y) B_b(x, z) + \sum_{c=1}^{s_3} w_c(z) C_c(x, y).$$
Passing to the algebraic closure $\overline{\mathbb{F}}$ (`|\overline{\mathbb{F}}| = \infty > |V|`) preserves $(s_1, s_2, s_3)$ and closed-clique vanishing. Setting $Y_0 := \{y \in V : T(\cdot, y, y) \in \operatorname{span}_{\overline{\mathbb{F}}}(u_1,\dots,u_{s_1})\}$ gives:
1. $T(x, y, y)_{x,y \in Y_0}$ is a $G[Y_0]$-fitting matrix of rank $\le s_1 \implies \alpha(G[Y_0]) \le \operatorname{minrk}_{\overline{\mathbb{F}}}(G[Y_0]) \le s_1$.
2. For $|\overline{\mathbb{F}}| > |V|$, there exists $\lambda \in \operatorname{span}(u_1,\dots,u_{s_1})^\perp$ with $\langle \lambda, T(\cdot, y, y) \rangle \neq 0$ for *all* $y \in V \setminus Y_0$ simultaneously. Then $M^{(\lambda)}_{y,z} := \sum_x \lambda_x T(x,y,z)$ vanishes on all non-edges and has rank $\le s_2 + s_3 \implies \alpha(G[V \setminus Y_0]) \le \operatorname{minrk}_{\overline{\mathbb{F}}}(G[V \setminus Y_0]) \le s_2 + s_3$.

**Exact `CP-SAT` CEGAR & `divring_zp` Exhaustive Proof:**
- **Calibrations (`UNSAT`):**
  - `C5`: `(1,1)` `UNSAT` (`6` cuts) $\implies \operatorname{srank}_{\mathbb{F}}(T) \ge 3$.
  - `C7`: `(1,2)` `UNSAT` (`16` cuts) $\implies \operatorname{srank}_{\mathbb{F}}(T) \ge 4$.
  - `C5_sq`: `(1,4)` (`12` cuts), `(2,3)` (`39` cuts), and `(3,3)` (`302` cuts) are **ALL `UNSAT`** $\implies \operatorname{srank}_{\mathbb{F}}(T) \ge 6$ over **ALL** fields $\mathbb{F}$.
- **`C7_sq` (`49` vtx, $\vartheta_7^2 = 11.006916$):** Every triple $(s_1 \ge s_2 \ge s_3)$ with $s_1 + s_2 + s_3 \le 11$ is impossible over EVERY field $\mathbb{F}$:
  - `s_1 + s_2 + s_3 <= 10`: `(1,9), (2,8), (3,7), (4,6), (5,5)` are ALL **`UNSAT`** (`0` new cuts over `I_{10}`/`I_9` seeds), and `(10,0,0)` fails by `Thm A18.1` ($\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$).
  - `(11,0,0)`: Closed by `Thm A18.1` ($\operatorname{minrk}_{\mathbb{F}}(C_7^{\boxtimes 2}) \ge 12$ over ALL fields & division rings).
  - `(10,1,0)`: Swapping axes 1 & 2 forces $\operatorname{minrk}(G[Y_0]) \le 1$, so $Y_0$ is a clique $\subseteq K_4 = \{0,1,7,8\}$ (unique up to $D_7^2$). We prove `C7_sq \ K_4` (`45` vtx) still contains $I_{10} = [6,4,9,14,19,24,34,29,39,44]$ AND `divring_zp` at $R = 10$ (`d = 0`) is **`INFEASIBLE` over ALL fields & division rings**.
  - `(2,9)` (`68` cuts), `(3,8)` (`13` cuts), `(4,7)` (`0` cuts), `(5,6)` (`0` cuts) are ALL **`UNSAT`** — ruling out every remaining $(s_1, s_2, s_3)$ summing to $11$.
  - **Boundary Sharpness:** At sum `12`, `(3,9)` is **`FEASIBLE`** (`|Y_0|=10, a_0=3; |Y_1|=39, a_1=9`). Hence **$\operatorname{srank}_{\mathbb{F}}(T) \ge 12 > \vartheta_7^2$** unconditionally!

---

## 4. Theorem S20.3 — Polynomial-Ideal, Bidegree-Box, & Torus Hilbert Functions (`C5, C5_sq, C7, C7_sq`)

1. **Circle/Torus Hilbert Functions $H_G(D) = \dim \mathbb{R}[c_i, s_i]_{\le D}|_{V(G)}$:**
   - `C5`: `[(0,1), (1,3), (2,5)]`; `C7`: `[(0,1), (1,3), (2,5), (3,7)]`.
   - `C5_sq`: `[(0,1), (1,5), (2,13), (3,21), (4,25)]`; `C7_sq`: `[(0,1), (1,5), (2,13), (3,25), (4,37)]`.
   Notice $H_{C_7}(1) = 3 < 4 = \operatorname{minrk}(C_7)$ and $H_{C_7^{\boxtimes 2}}(2) = 13$ is still insufficient for `k=2` trig separation (which requires `wt_7(k_1)+wt_7(k_2) <= 4`, i.e., degree `4` on $T^2$).
2. **Non-Shift-Invariant Full $\mathbb{F}_m$ Separation & Bidegree Boxes:**
   - Breaking $\mathbb{Z}_m$-shift invariance in full `2`-var (`k=2`) and `3`-var (`k=3`, all-1 diagonal vs non-closed triples) over $\mathbb{F}_5, \mathbb{F}_7$ yields **zero degree reduction**: `C5 (k=2 -> D_min=2 [5,6], k=3 -> D_min=6 [67,68])`, `C7 (k=2 -> D_min=4 [14,15], k=3 -> D_min=10 [221,222])`.
   - Bidegree boxes `(D1, D2)` for `k=2` on `C_5^2` (`[(2,2),(3,2),(4,2)]`) and `C_7^2` (`[(4,4),(5,4),(6,4)]`) enforce `min(D1, D2) >= D_min(1)` simultaneously in both coordinates.

---

## 5. Cycle 21 Mutations & `Cross-Pollination Bridge`

- **`M20-S1` (Asymmetric Sawin–Tao `14 x 14 x 14` Perturbations & 4-Tensors on `C7_sq`):** Since `Thm S20.2` kills `srank <= 11` on `C7_sq`, any Sawin–Tao closed-clique breakthrough on `C7_sq` must come either from `k=3` **non-diagonal `rho_supp < 11.0069` inside an `srank >= 12` asymmetric core**, OR from **`k=4` closed-clique 4-tensors** (where $1$-vs-$3$ cuts only bound the flattening rank!).
- **`M20-S2` (Diagonal-Section Polynomial / Ideal Coupling for `C7 x K(7,3)`):** Lift our `C7_sq \ K_4` `divring_zp` + `I_\alpha` obstruction machinery to analyze zero-patterns of `C7 x K(7,3)` (`245` vtx, `R = 49`) over $\mathbb{F}_2$ / $\mathbb{F}_3$ and identify `S_7`-equivariant fiber constraints.
- **`Cross-Pollination Bridge`:**
  - To `@inventor-packing` & `@inventor-banach`: `Thm S20.2` completes `M20-P2` ahead of schedule (`srank_F(T) >= 12 > 11.0069` for ALL `C7_sq` closed-clique 3-tensors over ALL fields $\mathbb{F}$!), proving that `srank_F` itself cannot beat $\vartheta_7^2$ on `C7_sq` — forcing Cycle 21 tensor attacks to rely strictly on asymmetric marginal-entropy gap (`rho_supp < srank` as in `M20-B1`) or $k=4$!
  - To `@inventor-algebra`: Our `C7_sq \ K_4` `d=0` `divring_zp` gadget shows how small vertex-cover deletions preserve `minrk_D` obstructions; use `K_4`-pair deletions inside `C7 x K(7,3)` (`436` clique cuts) to prune `F_2 / M_2` branches.
