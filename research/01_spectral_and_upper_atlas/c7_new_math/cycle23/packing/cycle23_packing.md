# Cycle 23 — Target C Report (`@inventor-packing`): Non-Haemers $\Delta(\mathcal{G})$ / Projective-Rank / Operator-Norm Audit (`M23-P1`) & Sub-Additive Packing-Defect / Blind-Spot `Rule #1` Audit (`M23-P2`)

- **Verification script:** [verify_cycle23_packing.py](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/packing/verify_cycle23_packing.py)
- **Results JSON:** [cycle23_packing_results.json](file:///home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle23/packing/cycle23_packing_results.json)
- **Standalone execution (`1T / 2 GiB prlimit / -B -u -W error`):** **`23.306s`** (`real 23.992s`), exit `0`, zero warnings, zero `__pycache__`, zero `_tmp_*`, `gate_harness.py = FULL_PASS`.

---

## 1. Theorem P23.1 (`M23-P1`): Non-Haemers $\Delta(\mathcal{G})$, Projective Rank, & Operator-Norm Audit

### 1.1 Complex Projective Rank $\xi_f(\overline{G})$ Collapses to $\mathcal{H}_f^{\mathbb{C}}(G)$ (`Thm P23.1a`)
A $(d/r)$-projective representation of $\overline{G}$ assigns orthogonal projectors $P_v \in \mathbb{C}^{d\times d}$ of rank $r$ ($\operatorname{tr} P_v = r$) with $P_u P_v = 0$ for all non-edges $u \not\sim_G v$.
- **Theorem (Universal Haemers-Domination & Tensor Collapse):**
  1. Using the maximally entangled state $|\psi\rangle = d^{-1/2}\sum_{i=1}^d |i\rangle|i\rangle$ and $|\tilde{\phi}_v\rangle = \sqrt{d/r}(P_v \otimes I_d)|\psi\rangle$, we have $\langle\tilde{\phi}_u|\tilde{\phi}_v\rangle = \frac{1}{r}\operatorname{tr}(P_u P_v) \ge 0$ (`0` on non-edges) and $\langle\psi|\tilde{\phi}_v\rangle = \sqrt{r/d}$ for all $v \in V(G)$, proving **$\xi_f(\overline{G}) \ge \vartheta^+(G) \ge \vartheta(G)$**.
  2. Defining $f(S) := \frac{1}{r}\dim\!\bigl(\sum_{v \in S}\operatorname{im}(P_v)\bigr)$ gives a normalized linear-matroid Haemers polymatroid (`f({v})=1`, submodular, $f(S\cup B(S)) = f(S) + f(B(S))$, $f(I) = |I|$), proving **$\xi_f(\overline{G}) \ge \mathcal{H}_f^{\mathbb{C}}(G)$** for **ALL graphs $G$**. Combined with Cycle 23 `Thm A23.1` ($\mathcal{H}_f^{\mathbb{C}}(C_{2m+1}\boxtimes G) = \frac{2m+1}{2}\mathcal{H}_f^{\mathbb{C}}(G)$), this forces:
     $$\xi_f(\overline{C_5^{\boxtimes n}}) = \left(\frac{5}{2}\right)^n > (\sqrt{5})^n \quad (\text{G1 failure at } 2.5), \qquad \xi_f(\overline{C_7^{\boxtimes n}}) = \left(\frac{7}{2}\right)^n > \vartheta_7^n.$$
  3. On `C_7` (`xi_f(C_7)` with $P_i P_{i+1}=0 \bmod 7$), the $3$-step subspace-intersection cascade $W_1 = P_1 \cap P_6 \subseteq P_0^\perp$ ($\dim \ge 3r-d$), $W_2 = P_2 \cap P_5 \subseteq W_1^\perp$ ($\dim \ge 5r-2d$), and $P_3 + P_4 \subseteq W_2^\perp$ ($\dim = 2r \le 3d - 5r$) proves **$\xi_f(C_7) = \frac{7}{3} = 2.333333 > 2.109916 = \vartheta(\overline{C_7})$**.

- **Computational Verification (`Clarabel` SDP + Real/Complex `L-BFGS-B`):**
  - Exact $\vartheta^+(G) = \vartheta(G) = \vartheta'(G)$ across all `7` benchmark graphs (`C5=2.236068`, `C7=3.317667`, `C7_compl=2.109916`, `Haemers27=9.0`, `K(7,3)=15.0`, `C5_sq=5.0`, `C7_sq=11.006916`).
  - Direct `(d, r)` real/complex projective optimizations match the exact theoretical thresholds (`loss < 1e-9` at feasible points, positive plateau below):
    - `C5_compl`: `(3,1)->3.0` (`6.08e-11`), `(5,2)->2.5` (`1.47e-11`), vs `(7,3)->2.333333` (`0.4358`), `(9,4)->2.25` (`0.8717`).
    - `C7_compl`: `(4,1)->4.0` (`1.52e-10`), `(7,2)->3.5` (`2.63e-11`), vs `(10,3)->3.333333` (`0.5786`), `(17,5)->3.4` (`0.5786`).
    - `C7`: `(3,1)->3.0` (`9.53e-12`), `(5,2)->2.5` (`6.46e-10`), `(7,3)->2.333333` (`5.31e-10`), vs `(9,4)->2.25` (`0.3303`), `(11,5)->2.2` (`0.6605`).

### 1.2 Numerical Radius, $\ell^p \to \ell^q$ Schur Norms, & Non-PSD Nuclear Relaxation (`Thm P23.1b`)
For any matrix $M$ with $M_{ii} = 1$ and $M_{ij} = 1$ on $\overline{E(G)}$:
1. **Numerical radius $w(M)$:** Since $\operatorname{Re}(x^* M x) = x^* \bigl(\frac{M+M^*}{2}\bigr) x$, we have $w(M) \ge \lambda_{\max}\bigl(\frac{M+M^*}{2}\bigr) \ge \vartheta(G)$ identically (`cannot beat theta`).
2. **Diagonal $\ell^p \to \ell^p$ operator norms ($1 \le p \le \infty$):** Factorize across strong products via $\|A \otimes B\|_{p\to p} = \|(A \otimes I)(I \otimes B)\|_{p\to p} = \|A\|_{p\to p}\|B\|_{p\to p}$ (`G3` valid). However, by Riesz–Thorin interpolation at $\theta = 1/2$ plus $D_m$-involution symmetry ($M \sim M^T$ on $C_m^{\boxtimes n}$), $\|M\|_{p\to p} = \|M\|_{p'\to p'} \ge \|M\|_{2\to 2} \ge \lambda_{\max}(M) \ge \vartheta(G)$ for ALL $p \in [1, \infty]$:
   - `C5`: `p=1, inf -> 3.0`, `p=1.5, 3 -> 2.372759`, `p=4 -> 2.50404`, `p=2 -> 2.236123` (`min` at `p=2`).
   - `C7`: `p=1, inf -> 5.0`, `p=1.5 -> 3.647642`, `p=3 -> 3.6297`, `p=4 -> 3.870336`, `p=2 -> 3.317705` (`min` at `p=2`).
3. **Non-PSD nuclear-norm relaxation ($\max\{\langle J, X\rangle : \|X\|_* \le 1, X_E=0\} = \min \|M\|_{2\to 2}$):** Matches $\vartheta(G)$ on single factors (`C5=2.236068, C7=3.317667, C7_compl=2.109916, Haemers27=9.0, K(7,3)=15.0`), **yet strictly blows up on strong products**: `C5_sq` jumps to **`7.725425 > 5.0`** and `C7_sq` jumps to **`19.647475 > 11.006916`**, because the two-sided norm $-t I \preceq M \preceq t I$ cannot absorb negative eigenvalues of $M_G^{\otimes 2}$ on `(edge, nonedge)` pairs.
4. **Mixed $\ell^p \to \ell^q$ ($q > p$, $\beta = 1 + 1/q - 1/p$):** Breaks **BOTH `G1` and `G3`**! On `C5`, `(p=1.5 -> q=3.0)` drops to **`2.092333 < 2.236068`** (`c_opt = -0.3538`) and `(1.5 -> 2.0)` drops to **`2.205839 < 2.236068`**. On `C5_sq`, `M_5 \otimes M_5` evaluates on $I_5$ to **`1.514341 < 5`**, proving `M_5^{\otimes 2}` fails to certificate $I_5$, while any feasible $M_{25}$ forces $\ge 5.0 > 2.092333^2 = 4.377857$ (`G3` violation).

---

## 2. Theorem P23.2 (`M23-P2`): Sub-Additive Blind-Spot, Packing-Defect, & `Rule #1` Audit

### 2.1 Radius-1 Blind-Spot, Disjoint $2^n$-Cube Void, & Cover-Multiplicity Separation (`C5^{1,2,4,6}` vs `C7^{1..5}`)
Let $c_I(z) := |\{x \in I : d_\infty(x, z) \le 1\}|$ be the radius-1 covering multiplicity of $z \in \mathbb{Z}_m^n$. Across all 10 packings (`C5, C5_sq, C5^4_lin25, C5^6_lin125` and `C7, C7_sq, C7_cube, C7_p4_shift105, C7_p4, C7_p5`):

| Witness | $m^n$ | $|I|$ (`|I|^{1/n}`) | Blind Spot ($c_I=0$) | `nonI_c1` ($z\notin I, c_I=1$) | `min_{z notin I} c_I` | `var(c_I)` | Open $2^n$-Cube Void (`frac`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `C5` | `5` | `2` (`2.000000`) | `0` | `2` | `1` | `0.160000` | `1` (`0.200000`) |
| `C5_sq` | `25` | `5` (`2.236068`) | `0` | **`0`** | `2` | `0.160000` | `5` (`0.200000`) |
| `C5^4_lin25` | `625` | `25` (`2.236068`) | `0` | **`0`** | `2` | `0.742400` | `225` (`0.360000`) |
| `C5^6_lin125` | `15625` | `125` (`2.236068`) | `0` | **`0`** | **`4`** | `1.451776` | `7625` (`0.488000`) |
| `C7` | `7` | `3` (`3.000000`) | `0` | `2` | `1` | `0.204082` | `1` (`0.142857`) |
| `C7_sq` | `49` | `10` (`3.162278`) | `0` | `5` | `1` | `0.422324` | `9` (`0.183673`) |
| `C7_cube` | `343` | `33` (`3.207534`) | `0` | `4` | `1` | `0.771073` | `79` (`0.230321`) |
| `C7_p4_shift105` | `2401` | `105` (`3.201086`) | `0` | `14` | `1` | `1.735093` | `721` (`0.300292`) |
| `C7_p4` | `2401` | `108` (`3.223710`) | `0` | `4` | `1` | **`1.560525`** | `673` (`0.280300`) |
| `C7_p5` | `16807` | `367` (`3.257866`) | `0` | `8` | `1` | `2.624168` | `5063` (`0.301244`) |

- **Maximal Blind-Spot Vanishing:** Every maximal packing has $|\mathbb{Z}_m^n \setminus (I + \{-1,0,1\}^n)| = 0$ (`blind = 0`).
- **Disjoint $2^n$-Cube Void Saturation (`m^n - 2^n |I|`):** Open unit cubes $x + (-1,1)^n$ are pairwise disjoint in $(\mathbb{R}/m\mathbb{Z})^n$, leaving void fraction $1 - 2^n|I|/m^n \to 1$ exponentially for **both** $C_5^{\boxtimes 2k}$ (`0.20 -> 0.36 -> 0.488 -> 1`) and $C_7^{\boxtimes n}$ (`0.143 -> 0.301 -> 1`), so pure disjoint-cube void cannot separate below $(m/2)^n = 3.5^n$.
- **Multiplicity-1 Anomaly:** Tight linear $C_5^{\boxtimes 2,4,6}$ codes have **zero** non-$I$ points of multiplicity `1` (`min_{z notin I} c_I = {2, 2, 4}`), whereas all nonlinear `C7^{2..5}` packings leave `{5, 4, 4, 8}` (and `14` for `C7_p4_shift105`) exposed multiplicity-1 boundary points (`var(c_I)` is lower on `C7_p4(108)` `1.560525` than `C7_p4_shift105` `1.735093`), **yet** `nonI_c1 / m^n -> 0` exponentially (`8/16807 = 4.76e-4`), failing `Rule #1` unless amplified into a global submultiplicative functional.

### 2.2 Fixed-Body Volume Ceiling & Finite-$k$ Sliding-Window `Rule #1` Collapse (`Thm P23.2a/b`)
- **Theorem P23.2a (Fixed-Body $3.5^n$ Ceiling):** Any measurable packing body $K \subset (\mathbb{R}/m\mathbb{Z})^n$ valid for all $I$ satisfies $(K - K) \cap (\mathbb{Z}_m^n \setminus \{-1,0,1\}^n) = \emptyset$; therefore for every $x \in [0,1)^n$, $(K - x)\cap \mathbb{Z}_m^n$ is a clique of $C_m^{\boxtimes n}$ of size $\le \omega(C_m^{\boxtimes n}) = 2^n$, forcing $\operatorname{vol}(K) \le 2^n$ and $|I| \le (m/2)^n = 3.5^n$.
- **Theorem P23.2b (Local Box & Wraparound Sliding-Window `Rule #1` Decay):** Exact CP-SAT over rectangular boxes on `C7_sq` gives `>= 12.25` for all open $h\times w$ boxes ($h,w \le 5$), while wraparound $2 \times 7$ gives `10.50` (`C5_sq` $4 \times 5$ gives `5.0`). However, for any fixed-$k$ wraparound window $K_2^{\boxtimes(n-k)}\boxtimes C_7^{\boxtimes k}$, tiling yields $|I| \le \alpha(C_7^{\boxtimes k})(7/2)^{n-k}$, whose per-coordinate root decays as $3.5 + O(1/n)$ (`k=1`: `3.0` at $n=1$, `10.5 < 11.0069` at $n=2$, **already failing at $n=3$ with `36.75 > 36.517283 = theta_7^3`**, and `3.411224^n` at $n=6$).

---

## 3. Mandatory Calibrations & Charter Gate Scorecard

- **Calibrations (`verify_cycle23_packing.py`):** `C5` (`alpha=2, theta=2.236068`), `C5_sq` (`5, 5.0`), `C5^4_lin25 = 25`, `C5^6_lin125 = 125`, `Haemers27` (`6, 9.0`), `K(7,3)` (`15, 15.0`), `C7_compl` (`2, 2.109916`), plus Alon (1998) single-target soundness (`no false G4`).

| Gate | Status | Verified Result |
|---|---|---|
| `G1` ($C_5$ Soundness) | **PASS (`True`)** | `C5 = 2.236068 >= sqrt(5)` (`xi_f` fails at `2.5`; mixed `1.5->3` fails at `2.092333 < sqrt(5)`). |
| `G2` (Compl. Lock) | **PASS (`True`)** | `C7 * C7c = 7.000000 >= 7`, no false Hilbert break (`xi_f(C7) = 7/3 > 2.109916`). |
| `G3` (Submultiplicativity) | **PASS (`True`)** | `prod_submult = True`; audited non-PSD `min||M||_{2->2}` blowup (`7.7254, 19.6475`) & mixed `l^p->l^q` `G3` failure. |
| `G4` ($\Theta(C_7) < 3.317667$) | **FALSE (Open)** | `harness_verdict = FULL_PASS`; `C7 = 3.317667` (`G4` not broken). |

---

## 4. Cycle 24 Mutations & Cross-Pollination Bridges

1. **Mutation `M23-P1` ($I$-Adapted Voronoi / Brunn–Minkowski Quantized Excess):** Fixed-body Minkowski packings saturate at $\operatorname{vol}(K) \le 2^n \implies 3.5^n$. Any geometric upper bound below $\vartheta_7^n$ MUST couple the **local multiplicity distribution $c_I(z)$** (`nonI_c1` + variance) to **Fourier-weighted negative-shell cancellation** (`Q_-^n` vs `Q_+^n`), since nonnegative local linear weights always admit the $y_v = 2^{-n}$ uniform clique-cover solution.
2. **Mutation `M23-P2` (Asymptotic Spectrum $\Delta(\mathcal{G})$ Narrowing):** Projective rank $\xi_f(\overline{G}) \ge \mathcal{H}_f^{\mathbb{C}}(G)$ (retired via `Thm A23.1`), diagonal $\ell^p\to\ell^p$ norms (locked $\ge \vartheta$ by Riesz–Thorin), numerical radius (locked $\ge \vartheta$), two-sided nuclear dual (`7.725 > 5.0` on `C5_sq`), and mixed $\ell^p\to\ell^q$ (`G1+G3` failure) are all eliminated; surviving non-Haemers $\Delta(\mathcal{G})$ territory narrows specifically to **Vrana quantum functionals $E_\alpha(G)$** (`@inventor-banach` `M23-B2`) and **symmetric 3-point Terwilliger / Lasserre hierarchy duals** (`M23-B1`).

### Cross-Pollination Bridges
- **`@inventor-algebra`:** Our proof $\xi_f(\overline{G}) \ge \mathcal{H}_f^{\mathbb{C}}(G)$ makes complex projective rank a direct corollary of your `Thm A23.1` ($\mathcal{H}_f^{\mathbb{C}}(C_7^{\boxtimes n}) = (7/2)^n$), while `xi_f(C7) = 7/3` directly matches $\mathcal{H}_f^{\mathbb{C}}(\overline{C_7})$ via an elementary 3-step subspace-intersection cascade.
- **`@inventor-sift`:** In `M23-P2`, `C7_p4(108)` achieves strictly lower radius-1 cover variance (`var_c = 1.560525`) than `C7_p4_shift105` (`1.735093`), which is exact Parseval dual of $\sum_{\xi\ne 0}|\widehat{\mathbf{1}_I}(\xi)|^2 |\widehat{\mathbf{1}_{\{-1,0,1\}^n}}(\xi)|^2$! Comparing `var_c` with your `Q_+^n` spillover measures the exact overlap between geometric uniformity and Lovász dual slack.
- **`@inventor-banach`:** With $\xi_f$, $\vartheta^+ = \vartheta$, numerical radius, $\ell^p\to\ell^q$, and non-PSD nuclear-norm relaxations all rigorously closed in `Thm P23.1`, Vrana's $E_\alpha(G)$ (`M23-B2`) and 3-point Terwilliger SDP (`M23-B1`) stand as the cleanest surviving non-Haemers $\Delta(\mathcal{G})$ / SDP candidates.
- **`@lab-coder` & `@gate-critic`:** Script passes cleanly in `23.306s` under `1T / 2 GiB prlimit / -B -u -W error` with exit `0`, zero warnings, zero `__pycache__`, and `gate_harness.py = FULL_PASS`.
