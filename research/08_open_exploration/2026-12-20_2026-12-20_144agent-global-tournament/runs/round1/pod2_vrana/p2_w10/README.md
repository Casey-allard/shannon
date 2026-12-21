# p2_w10 — Non-Symmetric Degree-4 Factorized Gauge Corner (`pod2_vrana`)

**Verdict:** `killed` (`is_candidate = false`, `gate_passed = false`).  
**Closest closed buckets:** Bucket 6 (Higher-Degree Polynomial & Tensor Cones / `K_{4,SOS}`), Bucket 3 (Hilbert-Space / PSD / Lovász $\vartheta$), Bucket 10 (Schrijver $\vartheta'$ / Szegedy $\vartheta^+$).

---

## 1. What Is Proved (Written Proofs)

1. **Bipartition-preserving $J_4$ triviality (`H ∈ {{e}, S_2×S_2, B_2 = S_2 ≀ S_2}`):**  
   In `K_{4,SOS}` ($T = Q + c \mathbf{1}\mathbf{1}^T$ with $Q \succeq 0$ on $\mathbb{R}^{n^2}$, $T_{ii,ii}=1$, $\operatorname{Sym}_H(T)=0$ on non-cliques), for any non-edge $i \not\simeq j$, the $H$-orbit of $(i,j,i,j)$ stays strictly inside $\{ij, ji\} \times \{ij, ji\}$. Hence $\operatorname{Sym}_H(T)_{ijij} = 0$ forces $v^T Q v + c \cdot |\text{orb}| = 0$ (with $v = e_{ij}$ or $e_{ij}+e_{ji}$). Since $Q \succeq 0$, this forces **$c = 0$ identically ($\psi_4 = +\infty$)** on every non-complete graph. The same obstruction holds for the pure cross-slot subgroup `cross_V4 = <(1,3),(2,4)>`, which fixes $(i,j,i,j)$ pointwise.
2. **Exact diagonal-subspace collapse for ordered bipartite `D2` / `handle` (`H = {e}`):**  
   In `D2` mode ($T = Q + c\, q_0 q_0^T$, $q_0 = \operatorname{vec}(I_n)$) and `handle` mode ($\begin{pmatrix}t & q_0^T\\ q_0 & M\end{pmatrix}\succeq 0$), non-clique zeroing forces $T_{ij,ij} = 0$ on every non-edge $i \not\simeq j$, zeroing the entire row and column $(i,j)$ of $Q$. Only the diagonal block $B_{ik} = T_{ii,kk}$ survives with $B_{ii}=1$, $B_{ik}=0$ on non-edges, and $B \succeq c J_n$, so the optimal value is **identically Lovász $\vartheta(G)$** (Bucket 3).
3. **Bipartite bilinear $(x\otimes x)^T T (y\otimes y)$ triviality:**  
   Requiring $(x\otimes x)^T T (y\otimes y) \ge c (\mathbf{1}^T x)^2 (\mathbf{1}^T y)^2$ with $T_{ii,jj} = 0$ on non-edges fails immediately at $x = e_i, y = e_j$ ($i \not\sim j$), forcing $c \le 0$.
4. **Non-symmetric matrix norms without PSD:**  
   For any $M$ with unit diagonal, $\|M\|_* \ge \operatorname{Tr}(M) = \dim$ and $\|M\|_{\mathrm{op}} \ge \max_i |M_{ii}| = 1$, both achieved identically by $M = I$ (zero skew part).
5. **Skew-symmetric cross-term $A_G \otimes A_H$ obstruction on optimal $C_7$:**  
   At the optimal Lovász clique-supported matrix $B_{\mathrm{opt}} = I + c_{\mathrm{opt}} A_{C_7}$ ($c_{\mathrm{opt}} = \frac{1}{2\cos(\pi/7)}$), the zero eigenvalue sits at Fourier modes $k = 3, 4$ where $\sin(2\pi k/7) \neq 0$. Thus $B_{\mathrm{opt}} + i\alpha K$ violates PSD for every $\alpha \neq 0$, and the symmetric part $B_{\mathrm{opt}}^{\otimes 2} + \alpha^2 K^{\otimes 2}$ of the real product $(B_{\mathrm{opt}}+\alpha K)^{\otimes 2}$ has eigenvalue $-4\alpha^2 \sin^2(6\pi/7) < 0$ on the $(3,3)$ zero-eigenvector of $B_{\mathrm{opt}}^{\otimes 2}$.

---

## 2. Numerical Verification (`output.json`, `deep_audit_output.json`, `gate_result.json`)

All SDPs use exact $\mathbb{Z}_n$-shift Fourier block-diagonalization with full-matrix self-verification of PSD, normalization, and non-clique orbit residuals (Clarabel, SCS high-precision cross-check for `cross_V4` on $\overline{C_7}$).

### A. Subgroup Lattice Dichotomy Across $H \le S_4$

| Subgroup $H$ | Mode | $\overline{K}_2$ | $\overline{K}_3$ | $\overline{K}_4$ | $C_5$ | $C_7$ | $\overline{C_7}$ | Status |
|---|---|---|---|---|---|---|---|---|
| `e`, `S2xS2`, `B2`, `cross_V4` | `J4` | `c=0` | `c=0` | `c=0` | `c=0` | `c=0` | `c=0` | Trivial ($\psi_4=+\infty$) |
| `swap_23 = <(2,3)>` | `J4` | `2.000000` | `3.000000` | `4.000000` | `2.000001` | `3.000009` | `2.000002` | Fails Gates 1, 2, 3 |
| `S4` (Bucket 6) | `J4` | `2.000000` | `3.000000` | `4.000000` | `2.000041` | `3.002916` | `2.000045` | Fails Gates 1, 2, 3 |
| All 6 subgroups | `D2` | `2.000000` | `3.000000` | `4.000000` | `2.236068` | `3.317667` | `2.109916` | $= \vartheta(G)$ (Bucket 3) |
| All 6 subgroups | `handle` | `2.000000` | `3.000000` | `4.000000` | `2.236068` | `3.317667` | `2.109916` | $= \vartheta(G)$ (Bucket 3) |

- Note on `cross_V4` / $\overline{C_7}$: Clarabel initially returned `optimal_inaccurate` (`2.127648`, `min_eig=-2.85e-6`); high-precision SCS (`eps=1e-9, max_iters=50000`) and direct Lovász embedding (`sym_res=1.28e-19`, `min_eig=-5.42e-16`) confirmed exact equality to $\vartheta(\overline{C_7}) = 2.1099162641747404$ (`D2`) and `2.1099162641747577` (`handle`).
- Note on `S4` / `D2`: $T_{ij,ij} \le 0.128964$ is permitted on non-edges, which relaxes $B_{ij}=0$ to $B_{ij} \le 0$ (Szegedy's $\vartheta^+(G)$, Bucket 10), still equal to $\vartheta(G)$ on $C_5, C_7, \overline{C_7}$.

### B. Kronecker-Closure & Independent-Set Failure of Crossing Subgroups (`J4` Mode)

- **`swap_23`:**
  - $C_5^{\boxtimes 2}$ (`|I|=5`): `(T5⊗T5)(1_I) = 1,182,012.05` (expected `5.0`), max non-clique residual `29,544.67`.
  - $C_7^{\boxtimes 2}$ (`|I|=10`): `(T7⊗T7)(1_I) = 292,435.26` (expected `10.0`), max non-clique residual `3,341.64`.
  - $C_7 \boxtimes \overline{C_7}$ (`|I|=7`): `(T7⊗T7c)(1_I) = 423,768.45` (expected `7.0`), max non-clique residual `8,651.65`.
  - Fails Gates 1 (`5<=4.000`, `10<=9.000`, `7<=6.000`), 2 (`2.000001 < sqrt(5)`), and 3 (`C7*Cbar7 = 6.000025 < 7`).
- **`S4` (Bucket 6):**
  - $C_5^{\boxtimes 2}$ (`|I|=5`): `(T5⊗T5)(1_I) = 25,570,753.55` (expected `5.0`), max non-clique residual `423,646.09`.
  - $C_7^{\boxtimes 2}$ (`|I|=10`): `(T7⊗T7)(1_I) = 682.57` (expected `10.0`), max non-clique residual `7.27`.
  - $C_7 \boxtimes \overline{C_7}$ (`|I|=7`): `(T7⊗T7c)(1_I) = 10,079.59` (expected `7.0`), max non-clique residual `249.76`.
  - Direct $S_4$-symmetrized tensor product `S5⊗S5` (reproducing Bucket 6): `S5_min_eig = -3134.04`, `T5_entry_iijj_nonedge = -0.500049`, `T5_entry_ijij_nonedge = +793.35`, `min_real(S5⊗S5) = -2,813,421.01`.

### C. Additional Non-Symmetric Extensions Tested (All Killed)

- **Complex Hermitian (`Q = Q_r + i Q_i ⪰ 0`, `D2` mode):** Identical to $\vartheta(G)$ across `e, B2, swap_23, S4` (`C5=2.236068, C7=3.317667, Cbar7=2.109916`).
- **Cross-slot `(1,3)|(2,4)` mask (`M_{ij,ij}` NOT forced 0):**
  - `cross_all1_fixed`, `cross_all1_free_off`, `cross_all1_ppt`, `cross_all1_realign_psd`, `cross_diag_free_off`, `cross_all1_hermitian`: all collapse identically to $\vartheta(G)$ (`C5=2.236068, C7=3.317667, Cbar7=2.109916`).
  - `cross_all1_realign_only` (dropping main PSD $M \succeq 0$): explodes to `4811.38` ($C_5$), `6341.01` ($C_7$), `5617.73` ($\overline{C_7}$) with `min_eig(M) = -8.72e13`.
- **Non-symmetric operator/nuclear norms (no PSD):** `clique4_op = cross_clique_op = 1.000000`; `clique4_nuc = n`; `cross_clique_nuc = n^2` (all attained at $M = I$, zero skew).
- **Skew cross-term ($A_G \otimes A_H$):** `alpha_max_hermitian(C5) = 9.44e-17`, `alpha_max_hermitian(C7) = 0.0`.

### D. `verify_candidate.py` Executable Gate (`gate_result.json`)

Evaluated `p2_w10_bipartite_deg4_D2` (`H = {e}`, `D2` mode) on all 9 Species 2 keys in `12.70s` (exit code `2`):
- `Kbar_2 = 1.9999999995118602` (exact `2`; `-4.88e-10` Clarabel tolerance tripped `>= 2 - 1e-12`), `Kbar_3 = 3.00000001297513`, `Kbar_4 = 4.000000049497091`
- `C5 = 2.236068008894697`, `C5_sq = 5.000000011552307` (passes Gate 1 & Gate 2)
- `C7 = 3.3176672134679324`, `Cbar7 = 2.1099164241816575`, `C7_sq = 11.006915661783761`, `C7_x_Cbar7 = 7.000000179007801` (**fails Gate 3**: exact collapse to $\vartheta(C_7)$).

---

## 3. What Was Killed

Every non-symmetric / bipartite `(1,2)|(3,4)` and cross-slot `(1,3)|(2,4)` degree-4 tensor-factorization corner tested here is **killed**:
- Avoiding $S_4$ diagonal cancellation (`H ∈ {e, S2xS2, B2, cross_V4}`) locks `J4` at $c=0$ and collapses `D2`/`handle`/PPT/realignment/Hermitian variants back to Lovász $\vartheta$ (Bucket 3).
- Allowing minimal diagonal cancellation (`swap_23`) already breaks non-clique closure on $G \boxtimes H$ and fails Gates 1, 2, and 3 (Bucket 6).

---

## 4. Files Written

- `script.py` — Main $\mathbb{Z}_n$-Fourier-reduced SDP & Kronecker-closure test suite (Tests A–E).
- `output.json` — Full captured output from `script.py` (`49.123s`, zero warnings under `-W error`).
- `deep_audit.py` — High-precision `cross_V4` check, independent-set/non-clique-residual audit, and $S_4$-symmetrized `S5⊗S5` reproduction.
- `deep_audit_output.json` — Captured output from `deep_audit.py`.
- `evaluate.py` & `manifest.json` — Species 2 evaluator and manifest for `checks/verify_candidate.py`.
- `gate_result.json` — Executable gate output produced by `checks/verify_candidate.py`.
- `submission.json` — Structured submission record matching `SUBMISSION_TEMPLATE.json`.
- `README.md` — This summary.
