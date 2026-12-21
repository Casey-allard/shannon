# `r2_p1g2_w1` — Diagonal-$\Delta$ Asymmetric Hadamard-Power Cone (`K_1.40`)

**Pod:** `pod1_transplant` / **Subteam:** `g2_asymmetric_cones`  
**Status:** `refuted` (`is_candidate: false`, `gate_passed: false` — Gate v8: **50/56 pass, 6 fail**)  
**Environment:** Python 3.15 (`numpy 2.5.4`, `scipy 1.18.1`, `cvxpy 1.9.4`, `clarabel 0.11.1`), `CUDA_VISIBLE_DEVICES=""`  
**Exclusions respected:** Avoided Buckets 29–36, `Cbar_7 ⊔ K_1`, and `Paley(17)`. No protected paths or other pods read/touched.

## 1. Object Constructed

For $\alpha \in (1, 2)$ (evaluated at $\alpha = 1.40$), define
$$\mathcal{S}_\alpha(n) := \{ X \in \mathbb{S}_+^n \cap \mathbb{R}_+^{n \times n} : X^{\circ \alpha} \succeq 0 \}, \qquad \mathcal{K}_\alpha(n) := \operatorname{conv}(\mathcal{S}_\alpha(n)).$$
- **$\otimes$-closed:** $(X \otimes Y)^{\circ \alpha} = X^{\circ \alpha} \otimes Y^{\circ \alpha} \succeq 0$ preserves $\mathcal{S}_\alpha$ and hence its convex hull $\mathcal{K}_\alpha$.
- **Non-Hilbert, non-self-dual, non-submodular:** $\mathcal{CP}_n \subsetneq \mathcal{K}_\alpha(n) \subsetneq \mathcal{DNN}_n \subsetneq \mathcal{PSD}_n \subsetneq \mathcal{K}_\alpha^*(n)$, with $B_5^* \in \mathcal{S}_\alpha(5) \setminus \mathcal{CP}_5$ (since $\alpha(C_5)=2 < \sqrt{5}$).
- **Functional:** $\phi_\alpha(G) := \max\{\langle J, X\rangle : \operatorname{Tr}(X)=1,\; X_{ij}=0\;(ij\in E(G)),\; X \in \mathcal{K}_\alpha(n)\} = \min\{\lambda : \lambda I - M \in \mathcal{K}_\alpha^*(n),\; M_{ij}=1\;(i=j\text{ or }ij\notin E(G))\}$.
- **Compactness:** By Carathéodory's theorem on the compact trace-1 base $\mathcal{B}_\alpha = \{X \in \mathcal{S}_\alpha(n) : \operatorname{Tr}(X) = 1\}$, $\operatorname{conv}(\mathcal{B}_\alpha)$ is compact (no closure needed).

## 2. Proved Results (Written Proofs)

1. **Strict separation $\phi_\alpha(C_7) < \vartheta(C_7)$ for all $\alpha \in (1, 2)$:**
   - By complementary slackness against $D^* = \vartheta(C_n) I - M_n^*$, we verified $\dim(\ker D^*) = 3$ and $\operatorname{rank}(\text{edge-zero} + \text{trace}) = 6 = \dim(\operatorname{Sym}^2(\mathbb{R}^3))$ on $C_5, C_7, C_9, C_{13}$ (`min_sv` $= 0.2764, 0.1682, 0.1158, 0.0669$). Hence $B_n^*/n$ is the **unique** maximizer of $\operatorname{TH}(C_n)$.
   - Since every entry of $X \in \mathcal{S}_\alpha(n)$ is $\ge 0$, any convex combination $X = \sum_r \lambda_r X_r \in \operatorname{TH}(C_7) \cap \mathcal{K}_\alpha(7)$ achieving $\vartheta(C_7)$ forces every $X_r$ ($\lambda_r > 0$) to vanish on $E(C_7)$ and attain $\vartheta(C_7)$, hence $X_r = B_7^*/7 \in \mathcal{S}_\alpha(7)$ — contradiction since $\lambda_{\min}((B_7^*)^{\circ 1.40}) = -0.028204 < 0$ (mode $k = 2$).
2. **1-Line Complement-Duality Kill of Every $\mathcal{CP} \subseteq \mathcal{K} \subseteq \mathcal{PSD}$:**
   - Since $\mathcal{K} \subseteq \mathcal{PSD}$, $\phi_{\mathcal{K}}(\overline{C_7}) \le \vartheta(\overline{C_7}) = 7/\vartheta(C_7)$. Thus $\phi_{\mathcal{K}}(C_7) < \vartheta(C_7)$ forces $\phi_{\mathcal{K}}(C_7)\phi_{\mathcal{K}}(\overline{C_7}) < 7 = \alpha(C_7 \boxtimes \overline{C_7}) \le \phi_{\mathcal{K}}(C_7 \boxtimes \overline{C_7})$, violating submultiplicativity on $\Delta \subset C_7 \boxtimes \overline{C_7}$.
   - Equivalently, its anti-blocking polar $\operatorname{TH}_{1.40}(G)^\circ$ expands $C(C_7)$ past $\operatorname{TH}(\overline{C_7})$ while leaving $C(\overline{C_7}) = \operatorname{TH}(C_7)$, violating $\otimes$-closure on $\Delta$ by factor $7 / 6.965386 = 1.004969 > 1$.
3. **Odd-Polygon Non-Self-Dual Cone Split-Face Theorem ($P_m \subset \mathbb{R}^3$, $m \ge 4$):**
   - If $u \in P_m$, $v \in P_m^*$, $\langle u, v \rangle = 1$ and $I - u v^T \in \operatorname{Pos}(P_m)$, then for every extreme ray $w_k$ with $\langle v, w_k \rangle > 0$, both facet normals meeting at $w_k$ must vanish on $u$, forcing $u \in \mathbb{R}_+ w_k$. Hence $v$ vanishes on at least $m-1 \ge 3$ extreme rays of $P_m$, which span $\mathbb{R}^3$, forcing $v = 0$.

## 3. Exact & Verified Computational Findings (`script.py`, `output.json`)

| Graph | $n$ | $\vartheta(G)$ | $\operatorname{rk}(B^*)$ | $a_{\mathrm{crit}}$ | $\min_{\alpha\ge 1}\lambda_{\min}((B^*)^{\circ \alpha})$ | $\lambda_{\min}((B^*)^{\circ 1.40})$ | $\operatorname{rk}((B^*)^{\circ m})$, $m=1..4$ |
|---|---:|---:|---:|---:|---:|---:|---|
| $C_5$ | 5 | `2.23606798` | 3 | `None` | `+0.004801` | `+0.175093` | `[3, 5, 5, 5]` |
| $C_7$ | 7 | `3.31766721` | 3 | `1.99999990` (=2) | `-0.028483` | `-0.028204` | `[3, 5, 7, 7]` |
| $\overline{C_7}$ | 7 | `2.10991627` | 5 | `None` | `+0.005871` | `+0.209860` | — |
| $C_9$ | 9 | `4.36008957` | 3 | `2.99999219` (=3) | `-0.044709` | `-0.044606` | `[3, 5, 7, 9]` |
| $\overline{C_9}$ | 9 | `2.06417779` | 7 | `None` | `+0.006290` | `+0.223049` | — |
| $C_{11}$ | 11 | `5.38630291` | 3 | `3.99999949` (=4) | `-0.053103` | `-0.053007` | `[3, 5, 7, 9]` |
| $C_{13}$ | 13 | `6.40416857` | 3 | `4.99999750` (=5) | `-0.060532` | `-0.060407` | — |
| $\mathrm{Pet}$ | 10 | `4.00000001` | 5 | `None` | `+0.006908` | `+0.242142` | — |
| $\overline{\mathrm{Pet}}$ | 10 | `2.50000001` | 6 | `None` | `+0.006907` | `+0.242142` | — |

*(Conjecture supported numerically: $a_{\mathrm{crit}}(B_{2k+1}^*) = k - 1$ and $\operatorname{rk}((B_{2k+1}^*)^{\circ m}) = \min(2m+1, 2k+1)$ for all $k \ge 3$.)*

- **Exact $C_7$ $B_7^*$ parameters:** $a = 0.801937735805$, $b = 0.356895867892$; mode $k=2$ eigenvalue at $\alpha=1.40$ is `-0.028204127586`.
- **Non-convexity of raw $\mathcal{S}_{1.40}$:** `199/200` midpoints of random rank-1 nonnegative matrices fail PSD (`worst_min_eig = -0.001224`).
- **Non-circulant $C_7$ check (SLSQP, 4 starts):** `3.30126203` (`diag_std = 2.47e-6`), matching circulant `3.30126198`.
- **Odd-polygon cone LP check (`CLARABEL`):** `P_3` optimal (`true`), `P_5` infeasible (`false`), `P_7` infeasible (`false`).
- **Dual non-$\otimes$-closure witnesses:**
  - $\mathcal{DNN}^*$: $(P+N) \otimes (P+N)$ with $P = \sqrt{5}I - M_5^*$, $N = E_{01}+E_{10}$ gives $\min_{Z\in\mathcal{DNN},\,\operatorname{Tr}=1}\langle Z, S\rangle = -1.570005 < 0$.
  - $\mathcal{COP}$: Horn matrix $H_5 \otimes H_5$ on exact 5-sparse witness $x = \frac{1}{5}(e_2+e_9+e_{11}+e_{18}+e_{20})$ gives $x^T(H_5 \otimes H_5)x = -3/5$.

## 4. Gate v8 Result (`gate_result.json`, `evaluate.py`, `manifest.json`)

- **Gate version:** `2026-12-20-v8` (`exit_code: 2`, **`passed: false`**, **50/56 checks passed**).
- **Clean infrastructure passes:** `code_audit.not_hardcoded_table: true`, `solver.clarabel_certified_receipt: true` (`19/19` `CLARABEL` optimal, `min_dual_eig = -5.30e-10`, `max_eq_residual = 4.11e-9`, `duality_gap = 8.09e-9`), all 14 `gate0.known_lower_bound.*`, all 10 `gate0.monotonicity.*`, all 3 `gate1.validity.*`, `gate2.C5` (`2.236068 >= sqrt(5)`), `gate3.C7_below_vartheta` (`3.301262 < 3.317667`, margin `+0.016405`).
- **Exact 6 mathematical failures (killed):**
  1. `gate1.submultiplicative.C7_sq`: `11.006916 > 10.898331` (excess `+0.108585`; reported $\vartheta(C_7)^2$ upper bound for `C7_sq`).
  2. `gate1.submultiplicative.C9_sq`: `19.010381 > 18.835342` (excess `+0.175039`; reported $\vartheta(C_9)^2$ upper bound for `C9_sq`).
  3. `gate1.submultiplicative.C7_x_Cbar7`: `7.000000 > 6.965386` (excess **`+0.034614`** on $\Delta$).
  4. `gate3.Cbar7_above_vartheta`: `2.109916` (margin `-3.71e-11`, fails to exceed $\vartheta(\overline{C_7})$).
  5. `complement_duality.C7_Cbar7`: `6.965386 < 7` (deficit **`0.034614`**).
  6. `complement_duality.C9_Cbar9`: `8.958470 < 9` (deficit **`0.041530`**).

## 5. Files

- `manifest.json` — Gate v8 manifest (`R2-P1G2-W1-HADAMARD-ALPHA-140-CONE`).
- `evaluate.py` — Standalone Gate v8 Species 2 evaluator (`CLARABEL` + 2D-DFT LPs + SLSQP).
- `script.py` — Full proof verification, critical-exponent sweep, polygon LP, dual non-$\otimes$-closure checks, and Gate v8 invocation.
- `output.json` — Structured output from `script.py`.
- `gate_result.json` — Official Gate v8 JSON report (`50/56` pass, `6` fail).
- `submission.json` — Submission ledger entry matching `SUBMISSION_TEMPLATE.json`.
- `README.md` — This summary.
