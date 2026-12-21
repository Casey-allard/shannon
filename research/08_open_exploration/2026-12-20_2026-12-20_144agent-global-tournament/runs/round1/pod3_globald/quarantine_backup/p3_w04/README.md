# `p3_w04` — Multi-Scale `b = 1, 2, 3, ..., d` Parseval-Migration Obstruction

**Pod:** `pod3_globald`  
**Status:** `killed` (as a $\Theta(C_7) < \vartheta(C_7)$ upper-bound obstruction; structural lower-bound theorems on $W_1, E_1, G_1$ are `proved (written proof)` and verified to machine precision across all $7^d$ coordinates)  
**Candidate for tournament gate:** `is_candidate: false`, `gate_passed: false`

## 1. Question Addressed
Address `exp111`'s observation that the `b=1` non-DC Parseval share $p_1(x)$ of staged $C_7^{\boxtimes d}$ record codes drops `63.7% -> 24.2%` (`d=4..7`; `19.7%` on `M=3670`) as mass migrates into `b=2, 3`. Construct a global multi-shell (`b=1, 2, ..., d`) spectral-migration invariant coupled with cross-shell convolution constraints on all $7^d$ coordinates, and test explicitly on all `stage22` staged records (`d=4..7`) and `C_5` controls vs $(3/7)^d$.

## 2. What Is Proved (Written Proof, Verified on All $q^d$ Coordinates)

For any odd cycle $C_q$ ($q \ge 5$), let $p = \frac{\vartheta(C_q)}{q} = \frac{\cos(\pi/q)}{1+\cos(\pi/q)}$, $e_{\text{Lov}} = \frac{1}{2\cos(\pi/q)}$, $K_1 = I + e_{\text{Lov}} A_{C_q}$, $O_q = \{\pm (q-1)/2\}$, and $b(\chi) = |\{j : \chi_j \in O_q\}|$. For any independent set $I \subseteq C_q^{\boxtimes d}$ of size $M = \rho^d$, let $a_\chi = |\hat{x}(\chi)|^2 / (q^d M)$, shell energy $E_s = \sum_{b(\chi)=s,\,\chi\ne 0} a_\chi$, and **DC-aligned shell weights**
$$w_s(\chi) = \prod_{j : \chi_j \notin O_q} \big(p \hat{K}_1(\chi_j)\big) \in (0, 1], \qquad W_s = \sum_{b(\chi)=s,\,\chi\ne 0} w_s(\chi) a_\chi \le E_s.$$

1. **Exact Multi-Shell Taylor Cascade (`T_m = 0`, $m = 0, \dots, d$):**  
   Since $\langle x, (I + e A_{C_q})^{\otimes d} x \rangle = M$ holds identically in $e \in \mathbb{R}$, expanding $p(1 + e c_k) = p\hat{K}_1(k) + z(e_{\text{Lov}} c_k)$ gives exact lower-triangular identities coupling shell $m$ to shells $0, \dots, m-1$ and DC:
   $$W_0 + \frac{M}{q^d} = p^d, \qquad (-1)^m W_m + \sum_{s=0}^{m-1} T_{m,s} + \binom{d}{m}(1-p)^m p^{d-m}\frac{M}{\vartheta(C_q)^d} = 0 \quad (m=1,\dots,d).$$
   Verified to `6.66e-16`–`2.01e-13` across all five `stage22` records (`d=4..7`) and all five `C_5` controls.

2. **Exact Closed-Form $W_1$ and $E_1$ Floors (Explaining `exp111`):**  
   With $\beta = \frac{-e_{\text{Lov}} c_{(q-3)/2}}{p \hat{K}_1((q-3)/2)}$ (`0.692021` for $C_7$):
   $$E_1 \ge W_1 \ge d \left[(1-p) p^{d-1} \left(\frac{\rho}{\vartheta(C_q)}\right)^d - \beta\left(p^d - \left(\frac{\rho}{q}\right)^d\right)\right].$$
   At $\rho = \vartheta(C_q)$, $W_0 = 0 \implies E_0 = 0$, so $W_1 = d(1-p)p^{d-1} = \operatorname{Bin}(d, 1-p; 1)$ **exactly**, and $E_1^{\text{share}} \ge \frac{d(1-p)p^{d-1}}{1-p^d}$ (`0.23593, 0.13597, 0.07635, 0.04196` at $d=4..7$, i.e. `6.99x, 9.40x, 12.32x, 15.80x` $(3/7)^d$).  
   **Why `p_1` drops `63.7% -> 24.2%`:** It is a universal tensoring/DC-alignment dilution (even tight `C_5^4` drops from `100%` to `33.33%` linear / `46.67%` nonlinear!). In `stage22` records, `W_1 / E_1` drops `0.3377 -> 0.1604` while `W_1 / Bin_1` stays locked at `0.89796–0.92896` (and `1.00000` on every tight `C_5` code).

3. **Exact Closed-Form $2^d$-Clique-Packing Shell-1 Floor $G_1^{\text{share}}$:**  
   For $y = \mathbf{1}_{\{0,1\}^d} * x \in \{0,1\}^{\mathbb{Z}_q^d}$ (and its hole complement $u = 1 - y$), setting $u_k = \cos^2(\pi k/q)$ gives
   $$\frac{4\cos^2(\pi k/q)}{p\hat{K}_1(k)} = \frac{4(1+\cos(\pi/q)) u_k}{2u_k - (1-\cos(\pi/q))} \ge 4 \qquad \forall k \in B_0^{(1)}$$
   with equality **uniquely at $k = 0$** (`4.00000 < 4.04892 < 4.35690` on $C_7$). Hence at $\rho = \vartheta(C_q)$:
   $$G_1^{\text{share}}(I) \ge \frac{d\cos^2\!\left(\frac{(q-1)\pi}{2q}\right)(1-p)}{p} \cdot \frac{(2p)^d}{1 - (2p)^d}$$
   giving `0.921235, 0.895957, 0.871166, 0.846859` at $d=4..7$ (and `0.573843` even at $d=20$, vs $(3/7)^d = 4.37 \times 10^{-8}$). On `C_5^4`, the exact floor is `0.839353` (linear: `0.888889`, nonlinear: `0.918361`).

## 3. What Is Only Numerical (Captured in `output.json`)
- Orbit-reduced HiGHS LP bounds at $\rho = \vartheta(C_7)$, $\rho = 3.258840066218353$, and staged $M^{1/d}$ (all agreeing with the closed-form $W_1, G_1$ bounds where $W_0$ is unconstrained).
- CLARABEL maximally flat spectrum (`min sum E_t^2 / count_t`) inside the `T_0..T_d + g-Parseval + |xhat|^2 <= M^2` polytope at $\rho = \vartheta(C_7)$:
  - `d=4`: `max_PR = 0.66613`, `min E_add/M^4 = 1.2215`, `max|xhat|/M = 0.15829`
  - `d=5`: `max_PR = 0.73867`, `min E_add/M^4 = 1.1342`, `max|xhat|/M = 0.09663`
  - `d=6`: `max_PR = 0.79867`, `min E_add/M^4 = 1.0810`, `max|xhat|/M = 0.05961`
  - `d=7`: `max_PR = 0.84767`, `min E_add/M^4 = 1.0491`, `max|xhat|/M = 0.03721`
- Cross-shell Boolean convolution tensors $C^x_{b_1,b_2,b_3}$ and $C^y_{b_1,b_2,b_3}$ (`bool_x_err`, `bool_y_err <= 3.33e-16`), phase coherences `coh(x,y)`, and $y$-shell shares (`py[1] = 0.5965..0.7041` across all five `stage22` records).

## 4. What Was Killed (And Why)
**Closest Buckets:** Bucket 9 (`N(e)^{\otimes d}` saddle), Bucket 12 (`L^4` additive energy), Bucket 18 (`exp111` multi-mode Bohr dichotomy), Bucket 21 (`exp120` $g$-Parseval water-filling), Bucket 22 (cubic $S_3$ / $B_0$ leakage).  
**Exact Kill:** This multi-shell + cross-shell convolution framework **breaks** Bucket 18's single-shell $b=1$ blindness and Bucket 21's missing $T_m$ identities (giving exact closed-form all-$7^d$-coordinate floors beating $(3/7)^d$), **but is killed as an obstruction to $\Theta(C_7) = \vartheta(C_7)$**:
1. Bisection LP gives `max_feasible_rho_C7 = 3.31766746 .. 3.31766721` ($\equiv \vartheta(C_7)$) for all `d=1..7`.
2. Coupling `T_1..T_d` with nonnegative edge energies $\epsilon_m \ge 0$ and `g`-Parseval leaves `max_Phi_d = 1.000000` (`min_E_K = 0.0`) for all `d=1..7`.
3. A maximally flat feasible spectrum achieves `max_PR = 0.84767`, `min E_add/M^4 = 1.0491`, `max|xhat|/M = 0.03721` at `d=7`.
4. All tight `C_5` controls satisfy the identical identities (`W_1/Bin_1 = 1.00000`), and cross-shell `y = g_d * x` $L^4$ Cauchy–Schwarz on $S_1$ is vacuous (`cs_s1_ratio_y = 4.18e-5` down to `5.66e-7` on `d=4..7`; `e_add_y_ratio = 1.0006..1.0041` vs upper bound `1.39..1.75`).

## 5. Files & Reproduction
- `script.py` — self-contained runner (verifies independence and $y \in \{0,1\}$ for all 10 codes, exact Taylor cascade, Boolean cross-shell tensors, HiGHS LPs, CLARABEL flatness QP, and kill checks).
- `output.json` — captured full JSON output.
- `submission.json` — tournament submission record.
- `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py` (~12 s).
