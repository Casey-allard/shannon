# p2_w01 — CB Schur-Product Dual Corner (Non-Symmetric)

**Pod:** `pod2_vrana` | **Status:** `killed` | **Candidate:** `false` | **Gate:** `false`  
**Closest Closed Buckets:** **3** (Hilbert-Space / PSD / Orthogonal Rep) and **4** (Banach-Space / Operator-Norm Extensions).  
**Prior Art Checked:** `cycle29/banach/cycle29_banach.md` (`Thm B29.1a`), `cycle29/coder/probe_clifford_phase_cvz_and_cbnorm.py`, `cycle30/banach/cycle30_banach.md` (`Thm B30.1a`).

## Attempted Escape from Buckets 3 & 4
1. **Break Bucket 3 (Hermitian/self-dual Hilbert symmetry):** replace Hermitian $M = J + X$ with complex non-Hermitian fitting matrices $A$ ($\operatorname{supp}(A) \subseteq \operatorname{diag} \cup E(G)$) and asymmetric PSD Schur-dilation factorizations $\begin{pmatrix} P & M \\ M^* & Q \end{pmatrix} \succeq 0$ with $P \ne Q$, $\operatorname{supp}(P), \operatorname{supp}(Q) \subseteq \operatorname{diag} \cup E(G)$, and diagonal *product* constraints $P_{ii} Q_{ii} \le b_i^{-2}$ (where swap-averaging $(P, Q, M) \leftrightarrow (Q, P, M^*)$ does not trivially preserve the diagonal bound by AM-GM).
2. **Break Bucket 4 ($\ell_p \to \ell_q$ multiplicativity failure):** replace $\|A\|_{\infty \to 1}$ with the tensor-submultiplicative Grothendieck-dual Schur norm $\gamma_2^*(M) = \min \{ \frac{1}{2}(\operatorname{Tr} D_u + \operatorname{Tr} D_v) : \begin{pmatrix} D_u & M \\ M^* & D_v \end{pmatrix} \succeq 0 \}$ (for which $\gamma_2^*(M_1 \otimes M_2) \le \gamma_2^*(M_1)\gamma_2^*(M_2)$).

## What Is Proved (`proved (written proof)`)
1. **Exact Triviality of $\gamma_2(A)$, $\gamma_2(J+X)$, and $\gamma_2^*(A)$:**
   - For $A_{ii} = 1, \operatorname{supp}(A) \subseteq \operatorname{diag} \cup E(G)$: $\gamma_2(A) \ge \max_i |A_{ii}| = 1$, attained at $A = I_n$.
   - For $M = J_n + X, \operatorname{supp}(X) \subseteq E(G)$: $\gamma_2(M) \ge 1$, attained at $X = 0$ ($J_n$).
   - For $A_{ii} = 1, \operatorname{supp}(A) \subseteq \operatorname{diag} \cup E(G)$: $\gamma_2^*(A) \ge \langle A, I_n \rangle = n$, attained at $A = I_n$.
2. **Exact Collapse of Asymmetric $(P, Q)$ Schur-Dilation Corner $C_{\mathrm{asym\text{-}PQ}}(G) = \operatorname{TH}(\overline{G})$:**
   For any $b \in \mathbb{R}_{>0}^n$ witnessed by $\begin{pmatrix} P & J+X \\ (J+X)^* & Q \end{pmatrix} \succeq 0$ with $P, Q$ supported on $\operatorname{diag} \cup E(G)$, $\operatorname{supp}(X) \subseteq E(G)$, and $P_{ii} Q_{ii} \le b_i^{-2}$, set $s_i = \sqrt{P_{ii}/Q_{ii}}$ so $P_{ii} \le b_i^{-1} s_i$ and $Q_{ii} \le b_i^{-1} s_i^{-1}$. For any feasible weighted-Lovász matrix $B^* = D_b^{1/2}\tilde{B}D_b^{1/2}$ ($\tilde{B} \succeq 0, \operatorname{Tr}\tilde{B} = 1, \tilde{B}|_E = 0$), the block PSD matrix
   $$\begin{pmatrix} U & -W \\ -W^* & V \end{pmatrix} = \begin{pmatrix} D_s^{-1/2} \\ -D_s^{1/2} \end{pmatrix} B^* \begin{pmatrix} D_s^{-1/2} & -D_s^{1/2} \end{pmatrix} \succeq 0$$
   vanishes on $E(G)$ in all three blocks and yields
   $$0 \le \sum_i B^*_{ii}(s_i^{-1} P_{ii} + s_i Q_{ii}) - 2\operatorname{Re}\langle B^*, J_n \rangle \le 2 - 2\langle \tilde{B}, D_b^{1/2} J_n D_b^{1/2}\rangle,$$
   forcing $b \in \operatorname{TH}(\overline{G})$. Diagonal similarity $D_s^{-1/2}(J+X)D_s^{1/2}$ is the special case $P = D_s, Q = D_s^{-1}$ and obeys the same bound.
3. **Exact Abelian Cayley DFT Collapse for $\gamma_2^*(J+X)/n$, $\|J+X\|_{\mathrm{op}}$, and $w(J+X)$:**
   By unitary translation invariance and convexity, averaging any complex non-Hermitian $X|_E$ over $\Gamma$ produces a normal $\Gamma$-invariant matrix whose skew-Hermitian part drops out under real symmetrization ($|\operatorname{Re}\hat{f}(\chi)| \le |\hat{f}(\chi)|$), reducing all three problems to the exact real symmetric circulant eigenvalue SOCP/LP.
4. **$\gamma_2(I + A_{\overline{G}}) = \frac{1}{n}\|I + A_{\overline{G}}\|_1$:** for any normal circulant $M = U\operatorname{diag}(\lambda)U^*$, $P = Q = U\operatorname{diag}(|\lambda|)U^*$ attains $\gamma_2(M) = \frac{1}{n}\sum_k |\lambda_k|$.

## Numerical Results (`numerical`, max full-SDP vs DFT error `3.72e-07`)
All 9 Species 2 keys evaluated in [output.json](output.json) (and gated via `checks/verify_candidate.py` in [gate_result.json](gate_result.json), runtime `15.44s`, zero warnings):

| Graph | $\gamma_2^*(J+X)/n = \|J+X\|_{\mathrm{op}}$ | $\vartheta(G)$ | $\gamma_2(I + A_{\overline{G}})$ | $\min\|(J+X)\circ\overline{(J+X)}\|_{\mathrm{op}}$ |
|---|---:|---:|---:|---:|
| `Kbar_2` | `2.000000` | `2.000000` | `1.000000` | `2.0` |
| `Kbar_3` | `3.000000` | `3.000000` | `1.000000` | `3.0` |
| `Kbar_4` | `4.000000` | `4.000000` | `1.000000` | `4.0` |
| `C5` | `2.236068` | `2.236068` | `1.494427` | `3.0` |
| `C7` | `3.317667` | `3.317667` | `1.712560` | `5.0` |
| `Cbar7` | `2.109916` | `2.109916` | `1.458250` | `3.0` |
| `C5_sq` | **`7.725425`** | `5.000000` | `2.751084` | `17.0` |
| `C7_sq` | **`19.647475`** | `11.006916` | `2.787541` | `41.0` |
| `C7_x_Cbar7` | **`19.647475`** | `7.000000` | `2.865181` | `35.0` |

- **Gate failures (`gate_result.json`, exit 2):**
  - `gate1.submultiplicative.C5_sq`: `7.725425 > 5.0` (excess `+2.725425`). Matches `cycle29` (`7.725425`) independently. At the Lovász optimum on `C5_sq`, `min_eig = -10.450850`; forcing `[-t, t]` pushes `||J+X||_op` to `7.725425`.
  - `gate1.submultiplicative.C7_sq`: `19.647475 > 11.006916` (excess `+8.640559`).
  - `gate1.submultiplicative.C7_x_Cbar7`: `19.647475 > 7.0` (excess `+12.647474`).
  - `gate3.C7_below_vartheta`: `3.3176672091 >= 3.3176672074` (margin `-1.71e-9`).
  - (`gate2.C5` differed from $\sqrt{5}$ by `-7.51e-10` solver tolerance; exact value is $\sqrt{5}$.)
- **Full unreduced SDP checks (`n <= 7`):**
  - `cb_diag_plus_E` = `1.000000`, `cb_J_plus_E` = `1.000000`, `cb_dual_diag_plus_E` = `n`.
  - `op_complex_skew_norm <= 3.17e-14` on all 6 graphs; `numerical_radius_nonherm` matches `vartheta` identically.
  - Asymmetric `(P, Q)` sweep over 4 diagonal weight vectors `s > 0`: min excess above `vartheta` is `+2.86e-8` (`C5`), `+9.43e-8` (`C7`), `+8.05e-8` (`Cbar7`); all non-uniform weights strictly exceed `vartheta`.
  - `diag_sim_op` sweep: min excess `+5.15e-9` (`C5`), `+6.98e-8` (`C7`), `+9.60e-7` (`Cbar7`).
- **Non-vertex-transitive controls:** on `K1_union_K2` ($\alpha = 2$), `gamma2_star_div_n = 1.942809 < 2.0` (invalid!), while `op_complex_nonherm = 2.000000`. On `P4`, both equal `2.000000`.
- **Calibration (`G_27`):** $\vartheta(G_{27}) = 9.000000$, Haemers rank `= 7`, so $\min\|J+X\|_{\mathrm{op}} \ge 9 > 7$.

## What Was Killed
Every tested completely-bounded Schur-multiplier dual corner over non-Hermitian $A$ with $\operatorname{supp}(A) \subseteq \operatorname{diag} \cup E(G)$ is killed: unconstrained $\gamma_2(A)$, $\gamma_2(J+X)$, and $\gamma_2^*(A)$ are trivial; asymmetric $(P, Q)$ Schur-dilation with $P_{ii} Q_{ii} \le b_i^{-2}$ collapses identically to $\operatorname{TH}(\overline{G})$; $\gamma_2(I+A_{\overline{G}})$ and $\|(J+X)\circ\overline{(J+X)}\|_{\mathrm{op}}$ fail Gate 1/2/complement duality; and $\gamma_2^*(J+X)/n = \|J+X\|_{\mathrm{op}}$ fails Gate 1 submultiplicativity on all three product graphs, fails validity on non-vertex-transitive `K1_union_K2`, and hits $\vartheta(C_7)$ at Gate 3.

## Reproducibility
```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod2_vrana/p2_w01
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error ../../../../../checks/verify_candidate.py --manifest manifest.json --json-out gate_result.json
```
