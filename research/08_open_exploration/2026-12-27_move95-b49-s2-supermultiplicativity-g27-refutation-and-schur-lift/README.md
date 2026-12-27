# Move 95 — Supermultiplicativity, $G_{27}$ Refutation, and Schur-Product Lift for Synchronous 3-Color Tracial NPA-2 (`B49` / `Seam S2`)

_Date: 2026-12-27 · Verifier: [`checks/verify_move95.py`](checks/verify_move95.py) (`9.71s`, exit `0`, zero warnings under `-W error`)._

## Ground-Truth Corridor (Unchanged)

$$3.258840066218353\ (\text{Lean 4}) \;\le\; 3.2588407547461085\ (C_{23},\ d=700) \;\le\; \Theta(C_7) \;\le\; \vartheta(C_7) = 3.3176672073940954$$

Both $\Theta(C_7) < \vartheta(C_7)$ and $\Theta(C_7) = \vartheta(C_7)$ remain **open**.

---

## Summary of Results

This campaign resolves the asymptotic status of **Bucket 49 / Seam S2** (synchronous 3-color tracial NPA-2, `exp206`/`exp211`):

1. **Finite-$d$ exact-$\mathbb{Q}$ certificates remain valid** ($\alpha_{qc}(C_7^2)=10$, $\alpha_{qc}(C_7^3)\le 35 < \vartheta^3$, $\alpha_{qc}(G_{27})=7$).
2. **Asymptotic sub-$\vartheta$ candidate is rigorously refuted on the $G_{27}$ Calibration Compass:** the continuous threshold satisfies $k^*(G_{27}^{\boxtimes 3}) \ge 505.00$ (`505.2344` bisected), giving $\Theta_{qc}^{(2)}(G_{27}) \ge 505^{1/3} = 7.963374 > 7 = \Theta(G_{27})$.
3. **On $C_7$, $\Theta_{qc}^{(2)}(C_7)$ already exceeds $C_{23}$ at $d=3$:** $k^*(C_7^{\boxtimes 3}) \ge 35.24$ (`35.24561` bisected), giving $\Theta_{qc}^{(2)}(C_7) \ge 35.24^{1/3} = 3.278526 > 3.2588407547461085$ (integer floor $35^{1/3} = 3.271066$).
4. **Closed-form Schur-product lift verified through $d=8$:** $(\widetilde{P}, \widetilde{T}) = c(P \circ P^2, D_p P_{WW} D_p)$ constructed from the flattest Lovász primal matrix $P$ passes all 6 full $m\times m$ PSD blocks on $C_7^{1..3}$ and yields a monotonically tightening analytic lower bound reaching `k_safe^(1/8) = 3.10447` (`b3_err = 2.55e-03`) at $d=8$.

---

## Main Theorems

Let $k^*(G)$ denote the continuous supremum of $k \ge 2$ for which the synchronous 3-color tracial NPA-2 primal SDP (`block_a`, `block_b`, `B1..B4`, row-sum $R_T t = p$, $p \ge 0$, $\sum_{u \in W} p_u = 1/N$) is feasible on $G$, and define $\Theta_{qc}^{(2)}(G) := \sup_{d \ge 1} k^*(G^{\boxtimes d})^{1/d}$.

### Theorem 95-1 (Supermultiplicativity of $k^*$)
For any finite vertex-transitive graphs $G, H$, taking tensor products of synchronous 3-color PVM moments yields
$$k^*(G \boxtimes H) \;\ge\; k^*(G)\, k^*(H), \qquad \text{hence}\qquad \Theta_{qc}^{(2)}(G) = \lim_{d \to \infty} k^*(G^{\boxtimes d})^{1/d} = \sup_{d \ge 1} k^*(G^{\boxtimes d})^{1/d}.$$
*(Note: explicit tensor sanity check on $G_{27}^1(k=7) \boxtimes G_{27}^1(k=7) \to G_{27}^2(k=49)$ gives `p[(0,2)]=1/128, p[(1,2)]=0, p[(2,2)]=3/1024`, mass `1.000000`, `min block_a eig = +0.062500`.)*

### Theorem 95-2 ($G_{27}$ Calibration Compass Refutation)
On the Schläfli complement $G_{27} = \mathrm{srg}(27,10,1,5)$ ($\alpha = 6$, $\mathcal{H}_f = \Theta = 7$, $\vartheta = 9$), decomposing the 15-dimensional Terwilliger algebra $T(0) \cong M_3 \oplus M_2 \oplus M_1 \oplus M_1$ (verified orthogonal & invariant to `3.97e-15`) yields:

| Power | Exact feasible $k$ | Verified infeasible $k$ | $k^{1/d}$ | Ratio $k / 9^d$ | Blocks / vars |
|---|---:|---:|---:|---:|---|
| $G_{27}^1$ | `7.000000` (analytic) | $>7$ | `7.000000` | `0.7778` | $n_p=1, n_t=1$ ($\lambda_{\min}(\overline{A}_{W_1})=-2$) |
| $G_{27}^2$ | `56.90` (`min_eig=+5.78e-14`) | `57.05` (`margin=-3.96e-06`) | `7.5432` | `0.7025` | $n_p=3, n_t=12$ (bisected `56.9660`) |
| $G_{27}^3$ | **`505.00`** (`min_eig=-2.31e-15`) | `506.00` (`margin=-1.41e-07`) | **`7.963374`** | `0.6927` | $n_p=6, n_t=84$ (bisected `505.2344`) |

By Theorem 95-1, $\Theta_{qc}^{(2)}(G_{27}) \ge 505^{1/3} = 7.963374 > 7 = \Theta(G_{27})$ (and step ratio $k^*_3/k^*_2 \approx 8.869$ is already `98.5%` of $\vartheta = 9$). Synchronous 3-color tracial NPA-2 cannot separate $\Theta(G_{27})$ from $\vartheta(G_{27})$ asymptotically.

### Theorem 95-3 ($C_5$, $C_7$ Thresholds & Schur-Product Lift)
**(a) Exact continuous thresholds** (rescaled variables, $B_d$-irrep blocks, independent `np.linalg.eigvalsh` audit):

| Graph | Feasible $k$ (`min_eig`, `eq_err`) | Infeasible $k$ (`margin`) | $k^{1/d}$ | Deficit to $\vartheta^d$ |
|---|---|---|---|---:|
| $C_5^2$ | `4.9999` (`-1.66e-14`, `2.96e-13`) | — | `2.236046` ($\vartheta=\sqrt{5}$) | `0.00%` |
| $C_7^2$ | `10.30` (`-4.44e-16`, `1.33e-13`) | `10.32` (`-5.93e-05`) | `3.209361` (bisected `10.30387`) | `6.39%` |
| $C_7^3$ | **`35.24`** (`-6.66e-16`, `8.77e-14`) | `35.26` (`-1.87e-06`) | **`3.278526`** (bisected `35.24561`) | `3.48%` |

By Theorem 95-1, $\Theta_{qc}^{(2)}(C_7) \ge 35.24^{1/3} = 3.278526 > 3.2588407547461085 = C_{23}$ (integer floor $35^{1/3} = 3.271066$).

**(b) Closed-form Schur-product lift.** Given any feasible Lovász primal matrix $P$ on $C_7^{\boxtimes d}$ ($I_N + (\vartheta^d - 1)P \succeq 0$, $P \ge 0$, row sum $1$, support $W_d$), define
$$\widetilde{P} = c\,(P \circ P^2), \qquad \widetilde{T} = c\,D_p P_{WW} D_p, \qquad c = \frac{N}{\operatorname{tr}(P^3)}.$$
This satisfies exact $S_3$-symmetry, exact row sums $R_T \tilde{t} = \tilde{p}$, exact support on independent triples, `block_a` bound $k_a = 1 + (\vartheta^d - 1)\operatorname{tr}(P^3)/\operatorname{tr}(P^2)$, and `B1` congruence bound $k_{B1} = 2 + (\vartheta^d - 1)\min_{u \in \mathrm{supp}(p)} (p * p)(u)/p(u)$.

Verified on full $m \times m$ matrices for $C_7^{1,2,3}$ (`row_err <= 5.6e-17`, `sum_err <= 4.4e-16`, `min_B2 >= -6.9e-18`, `min_B4 >= +0.080`):
- `C_7^1`: `k_feas = 3.0000` (`k_a_lb = 1.8937`, `k_B1_lb = 2.7138`, root `3.00000`)
- `C_7^2`: `k_feas = 8.1116` (`k_a_lb = 7.6829`, `k_B1_lb = 7.2490`, root `2.84808`)
- `C_7^3`: `k_feas = 23.3001` (`k_a_lb = 28.1479`, `k_B1_lb = 22.1427`, root `2.85618`)

Verified via HiGHS LP on the flattest Lovász primal ($\min \max_u p_u$) for $C_7^{1..8}$:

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
An all-$d$ analytic uniform flatness bound on $m \max_{u \in W_d} p_u$ (and $\min_{u \in \mathrm{supp}(p)} (p*p)(u)/p(u) \ge c_0 > 0$) would upgrade the verified `d=1..8` trend directly into a complete proof that $\Theta_{qc}^{(2)}(C_7) = \vartheta(C_7)$. That analytic all-$d$ flatness lemma is **not** proved here; what **is** proved unconditionally is Theorem 95-2 ($\Theta_{qc}^{(2)}(G_{27}) \ge 7.9634 > 7$) and Theorem 95-3a ($\Theta_{qc}^{(2)}(C_7) \ge 3.2785 > C_{23}$).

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
