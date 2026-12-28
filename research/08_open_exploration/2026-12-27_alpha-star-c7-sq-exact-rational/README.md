# Exact Rational Certification of $\alpha^*(C_7 \boxtimes C_7) = 10$

| Field | Value |
| :--- | :--- |
| Status | **closed — CERTIFIED** (`alpha*(C_7^2) = 10` exact rational Farkas dual, zero floating-point verification) |
| Started / Certified | 2026-12-27 |
| Resolves | Seam `S5(b)` — unrestricted entanglement-assisted independence number $\alpha^*(C_7^2) \in \{10, 11\}$ |
| Builds on | [`2026-12-20_alpha-star-c7-sq-close`](../2026-12-20_alpha-star-c7-sq-close/README.md) (`npa2_sdp.py` warm-start only; zero shared code in verifier) |
| Certificate | [`results/alpha_star_c7sq_m11_rational_cert.json`](results/alpha_star_c7sq_m11_rational_cert.json) (`0.33 MB`) |
| Verifier | [`checks/verify_rational_cert.py`](checks/verify_rational_cert.py) (stdlib-only: `json`, `fractions`, `pathlib`, `sys`, `time`; **`1.60 s`**) |

## Theorem

**Theorem.** For the strong square $C_7 \boxtimes C_7$ ($49$ vertices, $\lfloor\vartheta(C_7^2)\rfloor = 11$), the unrestricted entanglement-assisted independence number satisfies
$$\alpha^*(C_7 \boxtimes C_7) = 10$$
over **all** finite-dimensional Hilbert spaces $d \ge 1$, **all** (possibly non-uniform) density matrices $\rho \succeq 0$ with $\operatorname{Tr}(\rho) = 1$, and **all** (possibly non-projective, non-commuting) POVMs $\{E_{i,u}\}_{u\in V}$, as well as all tracial $C^*$-algebras with $\tau(1) = 1$ and $\tau(\rho)>0$.

**Honest scope note:** This closes Seam `S5(b)`. Because $\alpha^*$ is supermultiplicative rather than submultiplicative, $\alpha^*(C_7^2) = 10$ does **not** by itself lower the asymptotic Shannon capacity upper bound $\Theta(C_7) \le \vartheta(C_7) = 3.3176672073940954$.

## Root Cause of the Earlier `m = 11` Ambiguity

In [`2026-12-20_alpha-star-c7-sq-close`](../2026-12-20_alpha-star-c7-sq-close/README.md), keeping $p = \tau(A_{i,u})$ free caused the infeasibility margin at $m = 11$ to scale as **$-0.6728\, p^3$** (with scalar inequalities, or **$-0.6136\, p^3$** with zero scalar inequalities). At $p = 0.001$ ($p^3 = 10^{-9}$) the negative eigenvalue shrank to $-1.53 \times 10^{-8}$; at $p = 0.0005$ ($p^3 = 1.25 \times 10^{-10}$) it shrank $8\times$ to $-1.92 \times 10^{-9}$, falling below SCS's `1e-8` tolerance and appearing as a "near-feasible pseudo-moment witness."

## Exact Homogeneous Congruence Rescaling & Dual Proof

Given any zero-error protocol of size $m = 11$ with operators $A_{i,u} \succeq 0$ ($\sum_u A_{i,u} = \rho$, $A_{i,u} A_{j,v} = 0$ for $i \neq j, u \simeq v$, $\operatorname{Tr}(\rho) = 1$):

1. **Symmetrize** over $S_{11} \times \mathrm{Aut}(C_7^2)$ (`order = 11! * 392`) via direct sum so $\tau(A_{i,u}) = p = \frac{1}{49 D} > 0$ and all degree-2 and degree-3 moments are invariant under $S_{11} \times \mathrm{Aut}(C_7^2)$ (`392` real parameters: `p`, `10` $a_d$, `10` $b_d$ with $3$ closed-orbit $b_d = 0$, and `371` real/imaginary degree-3 cyclic/ordered orbits).
2. **Homogeneously rescale** $\tilde{A}_{i,u} := A_{i,u} / p$, setting $\tilde{p} = 1$, $\tilde{M}_2 = M_2 / p^2$, $\tilde{T}_3 = T_3 / p^3$, and **dropping** `N p <= 1`, `S <= p`, and every scalar inequality (`a_d >= 0`, `b_d >= 0`, `a_d <= S`, `b_d <= S`).
3. **Unnormalized exact-integer PSD blocks** (zero square roots, zero floating-point bases):
   - $M_{2,50} \in \mathbb{R}^{50\times 50}$ on basis $\{1,\ \sum_{i=0}^{10} \tilde{A}_{i,u}\}_{u=0..48}$, so $M_{2,50} \succeq 0$.
   - $L_{99} \in \mathbb{C}^{99\times 99}$ on basis $\{1,\ \tilde{A}_{0,u},\ \sum_{i=1}^{10} \tilde{A}_{i,u}\}_{u=0..48}$, so $L_{99} \succeq 0$ (since $\tilde{A}_{0,0} \succeq 0$).
   - `24` exact integer sum-consistency rows $E_{\text{ind}} x = 0$ (`max|entry| = 8`), each explicitly specified and independently reconstructed from scratch by the verifier.
4. **Purely real rational Farkas contradiction:** Our certificate supplies two **purely real symmetric** rational matrices $Z_{M_2} \in \mathbb{Q}^{50\times 50}$, $Z_L \in \mathbb{Q}^{99\times 99}$ (`Z_L_im == 0` identically, using $\operatorname{Re}(L_{99}) \succeq 0$), a vector $\nu \in \mathbb{Q}^{24}$, and exact rational lower-triangular Cholesky witnesses $L_{M_2} \in \mathbb{Q}^{50\times 50}$, $L_L \in \mathbb{Q}^{99\times 99}$ such that:
   - $Z_{M_2} - L_{M_2} L_{M_2}^T$ is strictly diagonally dominant (`min_margin = 7.042e-6`, `min_ratio = 10,203.6x`) $\implies Z_{M_2} \succ 0$;
   - $Z_L - L_L L_L^T$ is strictly diagonally dominant (`min_margin = 3.880e-6`, `min_ratio = 4,556.2x`) $\implies Z_L \succ 0$;
   - Every coefficient of all `388` free non-$p$ parameters in $\langle Z_{M_2}, M_{2,50}\rangle + \langle Z_L, \operatorname{Re}(L_{99})\rangle + \nu^T (E_{\text{ind}} x)$ equals **`Fraction(0, 1)`** identically (`388/388`);
   - Evaluating at $\tilde{p} = 1$ yields
     $$0 \le \langle Z_{M_2}, M_{2,50}\rangle + \langle Z_L, \operatorname{Re}(L_{99})\rangle + \nu^T (E_{\text{ind}} x) = 0.15841775 - 0.35841281 = -0.19999506 < 0,$$
     a contradiction.

## Independent Verification & Calibration Audits

1. **Zero-shared-code stdlib-only exact verifier** ([`checks/verify_rational_cert.py`](checks/verify_rational_cert.py), `1.60 s`):
   - `[PASS]` Graph & orbit layout (`|V|=49, pair_orbs=10, n_vo=325, n_cy=109, npar=392`)
   - `[PASS]` Check 1: Exact symmetry of `Z_M2` (`50×50`) and Hermiticity of `Z_L` (`99×99`, `Z_L_im == 0`)
   - `[PASS]` Check 2: `Z_M2 >> 0` exact rational Gershgorin (`min_margin = 7.042e-06`, `min_ratio = 10203.6x`)
   - `[PASS]` Check 3: `Z_L >> 0` exact rational Gershgorin (`min_margin = 3.880e-06`, `min_ratio = 4556.2x`)
   - `[PASS]` Check 4: Exact zero stationarity `g[k] == 0/1` for **ALL `388/388`** free non-$p$ parameters
   - `[PASS]` Check 5: Exact rational `F = -0.199995060000 < 0` (`const = +0.15841775`, `g_p = -0.35841281`, `digits = 7/8`)

2. **Four independent calibration audits** ([`checks/audit_calibrations.py`](checks/audit_calibrations.py) → [`results/calibration_summary.json`](results/calibration_summary.json)):
   - **(i) Classical $m = 10$ Hales code at $p = 1$:** `S_tilde = 49.000000`, `max_E_sum = 2.27e-13`, `min_eig = -2.19e-14` (**PASS**).
   - **(ii) Non-uniform $\rho$ (`[0.0018, 0.1735, 0.8247]`), non-projective, non-commuting $d=3$ complex POVM ($m = 3$) at $p = 1$:** `||[A, rho]|| = 7.98e-2`, `max_imag_T3 = 3.51e-7`, `max_E_sum = 3.41e-13`, `min_eig = -1.34e-13` (**PASS**).
   - **(iii) Continuous $m$ scan (zero scalar inequalities, SCS `eps=1e-7`):** `m = 10.00, 10.30, 10.31` feasible (`optimal`, `>=` projective synchronous $k^*(C_7^2) = 10.30387$); `m = 10.50` (`-0.2491`), `10.75` (`-0.4731`), `11.00` (`-0.6136`) infeasible (`optimal`); `m = 10.40` was `optimal_inaccurate` (`+0.0134`, vs `-0.0717` with scalar inequalities kept).
   - **(iv) Unreduced $540 \times 540$ lift of the exact rational certificate:** `W_M2_min = -5.69e-19`, `W_L_min = -5.35e-18`, `max_rel_err = 6.09e-16` across 5 random vectors $x \in \ker(E_{\text{all}})$ up to $\|x\| = 1.88 \times 10^5$, matching `0.15841775 - 0.35841281 * p` identically.

## Reproduction

```bash
# Verify certificate from scratch (Python stdlib only, ~1.6 s)
PYTHONDONTWRITEBYTECODE=1 python3 -B research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/checks/verify_rational_cert.py

# Regenerate certificate from SCS warm-start (~12 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
PYTHONDONTWRITEBYTECODE=1 python3 -B research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/checks/generate_rational_cert.py

# Run 4 independent calibration & unreduced 540x540 lift audits (~110 s)
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 CUDA_VISIBLE_DEVICES="" \
PYTHONDONTWRITEBYTECODE=1 python3 -B research/08_open_exploration/2026-12-27_alpha-star-c7-sq-exact-rational/checks/audit_calibrations.py
```
