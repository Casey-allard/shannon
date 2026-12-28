# Move 95 — Numerical study of synchronous three-color tracial NPA-2 (B49 / S2)

_Date: 2026-12-27 · Verifier: [`checks/verify_move95.py`](checks/verify_move95.py) (`9.71s`, exit `0`, zero warnings under `-W error`)._

## Ground-Truth Corridor (Unchanged)

$$3.258840066218353\ (\text{Lean 4}) \;\le\; 3.2588407547461085\ (C_{23},\ d=700) \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = 3.3176672073940954$$

Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

---

## Summary of Results

**Audit correction, 2026-12-28. S2 remains open.** The exact finite synchronous certificates in [exp206 and exp211](../2026-12-21_quantum-alphaq-c7-exact-certs/README.md) stand separately. The [numerical script](checks/verify_move95.py) uses CLARABEL for threshold tests and floating-point eigenvalue checks with tolerances. HiGHS solves a different LP. These checks supply neither exact feasible points nor certified infeasibility duals.

Even taking the reported points as feasible, $7 < 505^{1/3} < 9$. The first inequality would exclude matching the Haemers ceiling of 7 with the supremum below. The second leaves room for a bound strictly below 9. A feasible relaxed point on the cube of the seven-cycle gives no classical code. The historical folder name reflects the original interpretation.

---

## Definitions and evidence

Let $k^*(G)$ denote the continuous supremum of $k \ge 2$ for which the synchronous 3-color tracial NPA-2 primal SDP (`block_a`, `block_b`, `B1..B4`, row-sum $R_T t = p$, $p \ge 0$, $\sum_{u \in W} p_u = 1/N$) is feasible on $G$. The script rescales the moments by $N$ so the weighted sum `p_counts @ p` equals one. Define $\Theta_{qc}^{(2)}(G) := \sup_{d \ge 1} k^*(G^{\boxtimes d})^{1/d}$.

### 95-1. Product closure remains a proof obligation

Tensoring genuine projective strategies does not establish closure of relaxed pseudo-moments for real $k$. The product example in the script checks total mass and one PSD block on one product with $k=7$ in each factor. A proof of $k^*(G\boxtimes H)\ge k^*(G)k^*(H)$ must preserve all the moment equations and every PSD block. Until then distinguish the defined supremum from a limit. A single feasible power bounds the supremum below by definition.

### 95-2. Numerical calibration on the Schläfli complement

The calibration uses $\Theta(G_{27})\le 7$ and $\vartheta(G_{27})=9$. All table entries labelled feasible or infeasible are numerical classifications.

| Power | Tested feasible $k$ | Tested infeasible $k$ | $k^{1/d}$ | Ratio $k / 9^d$ | Blocks / vars |
|---|---:|---:|---:|---:|---|
| $G_{27}^1$ | `7.000000` (analytic) | $>7$ | `7.000000` | `0.7778` | $n_p=1, n_t=1$ ($\lambda_{\min}(\overline{A}_{W_1})=-2$) |
| $G_{27}^2$ | `56.90` (`min_eig=+5.78e-14`) | `57.05` (`margin=-3.96e-06`) | `7.5432` | `0.7025` | $n_p=3, n_t=12$ (bisected `56.9660`) |
| $G_{27}^3$ | **`505.00`** (`min_eig=-2.31e-15`) | `506.00` (`margin=-1.41e-07`) | **`7.963374`** | `0.6927` | $n_p=6, n_t=84$ (bisected `505.2344`) |

The estimates concern the continuous relaxation only.

### 95-3. Cycle thresholds and Schur-product lift
**(a) Numerical threshold probes** (rescaled variables, $B_d$-irrep blocks, independent `np.linalg.eigvalsh` audit):

| Graph | Feasible $k$ (`min_eig`, `eq_err`) | Infeasible $k$ (`margin`) | $k^{1/d}$ | Deficit to $\vartheta^d$ |
|---|---|---|---|---:|
| $C_5^2$ | `4.9999` (`-1.66e-14`, `2.96e-13`) | — | `2.236046` ($\vartheta=\sqrt{5}$) | `0.00%` |
| $C_7^2$ | `10.30` (`-4.44e-16`, `1.33e-13`) | `10.32` (`-5.93e-05`) | `3.209361` (bisected `10.30387`) | `6.39%` |
| $C_7^3$ | **`35.24`** (`-6.66e-16`, `8.77e-14`) | `35.26` (`-1.87e-06`) | **`3.278526`** (bisected `35.24561`) | `3.48%` |

The estimates concern the continuous relaxation only.

**(b) Closed-form Schur-product lift.** Given a real symmetric translation-invariant feasible Lovász primal matrix $P$ on $C_7^{\boxtimes d}$ ($I_N + (\vartheta^d - 1)P \succeq 0$, $P \ge 0$, row sum $1$, support $W_d$, $\operatorname{tr}(P^3)>0$), define
$$\widetilde{P} = c\,(P \circ P^2), \qquad \widetilde{T} = c\,D_p P_{WW} D_p, \qquad c = \frac{N}{\operatorname{tr}(P^3)}.$$
This satisfies exact $S_3$-symmetry, exact row sums $R_T \tilde{t} = \tilde{p}$, exact support on independent triples, `block_a` bound $k_a = 1 + (\vartheta^d - 1)\operatorname{tr}(P^3)/\operatorname{tr}(P^2)$, and `B1` congruence bound $k_{B1} = 2 + (\vartheta^d - 1)\min_{u \in \mathrm{supp}(p)} (p * p)(u)/p(u)$.

Verified on full $m \times m$ matrices for $C_7^{1,2,3}$ (`row_err <= 5.6e-17`, `sum_err <= 4.4e-16`, `min_B2 >= -6.9e-18`, `min_B4 >= +0.080`):
- `C_7^1`: `k_feas = 3.0000` (`k_a_lb = 1.8937`, `k_B1_lb = 2.7138`, root `3.00000`)
- `C_7^2`: `k_feas = 8.1116` (`k_a_lb = 7.6829`, `k_B1_lb = 7.2490`, root `2.84808`)
- `C_7^3`: `k_feas = 23.3001` (`k_a_lb = 28.1479`, `k_B1_lb = 22.1427`, root `2.85618`)

Estimated via HiGHS LP on the flattest Lovász primal ($\min \max_u p_u$) for $C_7^{1..8}$:

| $d$ | $n_p$ | $m \max p_u$ | $k_a / \vartheta^d$ | $\min_u (p*p)/p$ | `b3_err` | `k_safe^(1/d)` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | `1.384` | `0.5708` | `0.3080` | `6.31e-01` | `0.00000` |
| 2 | 7 | `1.519` | `0.6980` | `0.5245` | `2.77e-01` | `1.79608` |
| 3 | 16 | `1.603` | `0.7689` | `0.5701` | `1.14e-01` | `2.58023` |
| 4 | 30 | `1.649` | `0.7978` | `0.5842` | `5.25e-02` | `2.83508` |
| 5 | 50 | `1.672` | `0.8247` | `0.5901` | `2.44e-02` | `2.95930` |
| 6 | 77 | `1.683` | `0.8663` | `0.5849` | `1.14e-02` | `3.02328` |
| 7 | 112 | `1.688` | `0.8903` | `0.5900` | `5.41e-03` | `3.07227` |
| 8 | 156 | `1.690` | `0.9271` | `0.5907` | `2.55e-03` | **`3.10447`** |

### What Remains Unproved (Honest Scope)
The Schur lift has full numerical block checks through dimension three. The higher-dimensional LP computes diagnostics. The proposed safe threshold still needs a proof for every block and a uniform estimate before any asymptotic inference.

---

## Companion Stage-2 Diagnostic Kills (Same Session, Zero Extra Campaign Folders)

| Front | Scope tested | Outcome |
|---|---|---|
| **`B46` `G_p(C_7)` sliver** ($0 < p < 0.1238182$) | Clique-partition seeded $d=2$ + complex $d=1$ + far-from-$I$ rank-4/rank-3 seeds up to scale `200` | Zero sub-$\vartheta$ or sub-$1$ top-$\lceil qd/2 \rceil$ singular-product witnesses: $C_7\ d=2 \ge 1.00000004$, $C_7\ d=1$ complex $\ge 1.00000326$, $C_5\ d=1$ complex $\ge 1.00000179$. *(Note: `c7-a-w4` Thm 2.5 has a reversed Hölder sign for $0 < p < 1$; the true AM-GM route uses $\prod_{i \le \lceil 7d/2 \rceil} \sigma_i(M) \ge 1 \implies G_p(C_7) \ge 3.5$.)* |
| **Cold-basin lower search** ($C_7^4 \ge 109$, $C_7^5 \ge 368$) | All 30 $B_4$-inequivalent order-14 shift+neg quotients of $C_7^4$ (box-clique MILP); $C_7^4$ order-4/8/16; $C_7^5$ order-98/20/14/10 (MILP + weighted bitmask tabu-MWIS) | $C_7^4$: best `105` (`24/30` proved exact, `6/30` at `98` at 2.5s cap), ord-16 `81` exact, ord-4/8 `93–96`, unstructured 2401v ILS `99`. $C_7^5$: ord-98 `<= 343` exact, ord-14 tabu-MWIS `<= 336`, ord-10 tabu-MWIS `<= 313`. |

---

## Reproduce

```bash
CUDA_VISIBLE_DEVICES="" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
research/08_open_exploration/2026-12-27_move95-b49-s2-supermultiplicativity-g27-refutation-and-schur-lift/checks/verify_move95.py
```
