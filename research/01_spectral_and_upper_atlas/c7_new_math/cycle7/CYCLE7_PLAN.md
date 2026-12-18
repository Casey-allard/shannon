# Cycle 7 Execution Plan — `Theta(C7) New-Mathematics Invention Lab`

**Charter:** [`CHARTER.md`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/CHARTER.md)  
**Benchmark Kit:** [`benchmark_kit.py`](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py)  
**Gate Harness:** [`gate_harness.py`](file:///mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py)  
**Current True Bracket:** `3.258839180620259 <= Theta(C_7) <= 3.317667207395`

---

## 1. Crucial Constant-Factor Trap Warning (Cycle 7 Rule #1)

Contradicting $\Lambda_{\mathrm{gap}}/|I| = o(1)$ or proving $\Lambda_{\mathrm{gap}}/|I| \ge c_0 > 0$ **ONLY gives $|I| \le (1 - c_0)\vartheta_7^n$**, whose $n$-th root is STILL $\vartheta_7$ (even $|I_n| = \vartheta_7^n / n^{100}$ satisfies $\Lambda_{\mathrm{gap}}/|I_n| \to 1$ while $|I_n|^{1/n} \to \vartheta_7$).

To genuinely prove $\Theta(C_7) < 3.3176672074$, Cycle 7 MUST pursue **either**:
- **World 1 (`A`):** Step outside linear matrix cones (`Thm B6.3`) into genuinely new $\boxtimes$-submultiplicative invariants (**Clique-Supported $k$-Tensor Asymptotic Slice Rank & Strassen/CVZ Quantum Functionals**), OR
- **Worlds 2 & 3 (`B`):** Prove an **extensive $\Omega(n)$ / per-coordinate multiplicative base drop** $|I| \le (\vartheta_7 - \delta)^n$.

---

## 2. Three Active Mathematical Worlds in Cycle 7

### World 1: Clique-Supported $k$-Tensor Asymptotic Slice Rank & Quantum Functionals (`algebra` + `banach`)
By Cycle 6 `Thm B6.3`, NO $\otimes$-closed linear matrix cone ($2$-tensor) inside $\mathcal{COP}_n$ can beat $\vartheta_7$. Stepping up to **clique-supported $k$-tensors** ($k = 3, 4$): let $T_G \in \mathbb{C}^{V(G)^{\otimes k}}$ obey $T_G(x,\dots,x) = 1$ for all $x \in V(G)$ and $T_G(x_1,\dots,x_k) = 0$ whenever $\{x_1,\dots,x_k\}$ is NOT a clique of $G$ (i.e., whenever any pair $(x_i,x_j)$ is a non-edge).
- **Exact $\boxtimes$-Closure (`G3`):** $T_{G \boxtimes H} = T_G \otimes T_H$ is supported strictly on cliques of $G \boxtimes H$, and $T_G|_{I^k} = \langle |I| \rangle$ (exact identity $k$-tensor) on every independent set $I$.
- **Capacity Bound:** $\Theta(G) \le \widetilde{\mathrm{sr}}(T_G) = \lim_{m \to \infty} \mathrm{sr}(T_G^{\otimes m})^{1/m} \le \text{Sawin–Tao Support-Entropy}(T_G')$ over ALL invertible basis changes $T_G' = (A_1 \otimes \dots \otimes A_k) T_G$ (and CVZ $F^\theta(T_G)$ with the **verified sound direction** for $\widetilde{\mathrm{sr}}$ vs Strassen subrank — always verify `K2=1, K3=1, K1+K2=2, C5 >= sqrt(5)`!).
- **Sharp $C_7$ vs $\overline{C_7}$ Separation (`G2`):** $C_7$ and $C_5$ are triangle-free (clique $k$-tuples use at most 2 adjacent vertices), whereas $\overline{C_7}$ has 7 triangles. In Fourier space on $\mathbb{Z}_m$, $\widehat{T}_{C_m}(a,b,c) = \mathbf{1}_{a+b+c=0}\bigl(1 + 2\alpha_1\cos\frac{2\pi a}{m} + 2\alpha_2\cos\frac{2\pi b}{m} + 2\alpha_3\cos\frac{2\pi c}{m}\bigr)$ (+ chiral $\sin$ terms) is sparse and algebraically tractable.

### World 2: Extensive $\Omega(n)$ Recursive Lovász Slice-Gram Induction (`packing`)
Analyze the recursive $7 \times 7$ **Lovász Slice Gram Matrix** $G_{a,b}^{(k)} = \langle \mathbf{1}_{I_{a_1,\dots,a_{k-1}, a}}, M_1^{\otimes(n-k)} \mathbf{1}_{I_{a_1,\dots,a_{k-1}, b}} \rangle$ across depths $k = 1, \dots, n$, testing whether recursive Booleanity + `Thm P6-1B` $\Lambda$-isometry across ALL depths forces a per-coordinate multiplicative drop $(\vartheta_7 - \delta)$ (calibrated to exact $\sqrt{5}$ at every depth on `C5_sq` & `C5_p4`).

### World 3: Sparse / Bounded-Weight Bohr Covering Entropy & $\Lambda$-Weighted Flatness (`sift`)
Attack `Prop S6.2b`'s $7^{\Theta(n^2)}$ covering-entropy wall via sparse/bounded-Hamming-weight `2col(c2=0)` Bohr coverings and Chang-spectrum affine rank-$r$ spans across `1,016` `C7^3(33)` orbits, `C7_p4(108)`, `C7_p5(367)`, and `20` greedy controls; repair Branch B via $\Lambda$-weighted `e_lam_P / |I|` (`Thm P6-3`).

---

## 3. Permanently Closed Branches (Do NOT Retry — Zero Credit)

- All 1-point circulant LPs (`M3+2col+L_inf`, `no_S3`, `slice-W_m`, linear `Galois_sym`), linear $\otimes$-closed matrix cones inside $\mathcal{COP}_n$ (`Thm B6.3`) & `Hsq`, $M \succeq 0$ subcones (`theta_sFH`).
- `3-point` Terwilliger / Bispectral SDP (`Thm A6.3`) and `n=4` Lasserre grinding.
- `E(I)`-bounded linear LPs (`Thm A6.4`), unweighted `||h_P||_2^2/|I|` lower bounds, degree-$n$ $9^d$-hypercontractivity (`Thm P6-3`), `Q_n|_U` in Union-SDPs (`Prop S6.2a`).
- `cov12` / normalized `cov12`, slice-sum ratio, all Cycle 4 dead ends, and any barrier-treadmill cataloging (`CHARTER.md`).

---

## 4. Verification Standard
Every script MUST pass standalone (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 prlimit --as=2147483648 ... python3 -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`/`_tmp_*`).
