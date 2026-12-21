# `r2_p2_w03` — $C_5^2$ Unique Rank-3 $B_5^*$ Symmetry-Breaking Corner Test

**Verdict:** `killed` (`is_candidate: false`, `gate_passed: false`, closest Buckets `3, 10, 29, 37`).  
**Reproduce:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py` (all `CLARABEL` solves `status="optimal"`, primal–dual gaps `<= 1.6e-8`, zero warnings).

## Answer to Assignment
Imposing Bucket 29's complex $\mathbb{C}^{5\times 5}$ uniqueness of $B_5^*$ (and tightness on $C_5^2$) splits cleanly:
- **In primal matrix space** ($\|B\|_{S_1} \le 1$, $B|_E = 0$, with or without PSD relaxation $\lambda_{\min}(B) \ge -\varepsilon$ or entrywise nonnegativity $B \ge 0$): **zero valid asymmetric freedom** exists on $C_7 \boxtimes \overline{C_7}$ or $C_9 \boxtimes \overline{C_9}$ obeying Gate v8.
- **At the bare scalar/axiom level** (Gate v8 + $C_5 = \sqrt{5}$, $C_5^2 = 5$ + exact $C_5 \boxtimes H$ $\alpha$-pinches, without PSDness): **full asymmetric freedom** remains, consistent with Bucket 37 poset non-pinning.

---

## 1. Exact / Computer-Assisted Results (CLARABEL Optimal)

### A. Complex $\mathbb{C}^{n\times n}$ Uniqueness & First Odd-Cycle Breakdown at $\overline{C_9}$
| Graph | $n$ | $\vartheta(G)$ | `rk(B*)` | `Sym^2` nullity | `Lam^2` nullity | `min_eig(M*)` | `S_1`-dual | Unique over $\mathbb{C}^{n\times n}$? |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| $C_5$ | 5 | `2.23606798` | 3 | 1 | 0 | `-0.85410197` | `2.23606798` | **YES** |
| $C_7$ | 7 | `3.31766721` | 3 | 1 | 0 | `-2.29589694` | `3.31766721` | **YES** |
| $\overline{C_7}$ | 7 | `2.10991626` | 5 | 1 | 0 | `-1.77479066` | `2.10991626` | **YES** |
| $C_9$ | 9 | `4.36008958` | 3 | 1 | 0 | `-3.55437759` | `4.36008959` | **YES** |
| $\overline{C_9}$ | 9 | `2.06417777` | 7 | 1 | 0 | **`-2.72462220`** | **`2.15697317`** | **NO** (`gap = +0.09279540`) |
| $\overline{C_{11}}$ | 11 | `2.04221712` | 9 | 1 | 0 | `-3.68997702` | `2.16141944` | **NO** (`gap = +0.11920232`) |
| $\overline{C_{13}}$ | 13 | `2.02992783` | 11 | 1 | 0 | `-4.66460306` | `2.14028820` | **NO** (`gap = +0.11036037`) |
| $C_{13}$ | 13 | `6.40416856` | 3 | 1 | 0 | `-5.84031869` | `6.40416856` | **YES** |
| `Pet` | 10 | `4.00000000` | 5 | **5** | 0 | `-2.00000000` | `4.00000000` | NO (value frozen; face dim 5) |
| `Petbar` | 10 | `2.50000000` | 6 | 1 | 0 | `-1.25000000` | `2.50000000` | **YES** |

- **Gate v8 kill of `S_1`-dual at $\overline{C_9}$:** `S_1(Cbar_9) = 2.15697317 > 2.10991626 = S_1(Cbar_7)`, violating verified co-homomorphism monotonicity `Cbar_9 <= Cbar_7`.

### B. Product-Mask ($M_1^* \otimes M_2^*$) vs True Strong-Product ($M_{1\boxtimes 2}^*$) Dichotomy
| Product | $N$ | `M_top` mult (pred $n^2-3n+7$) | `missing` mult (pred $3n-7$) | `d=(0,0)` primal null (pred $n^2-6n+14$) | Full $\mathbb{C}$ null | Dual null | `S_1`-dual (pred $n^2(\cos\frac{\pi}{n}-\frac12)$) | Sum rules (pred $-n(n-2)$) | Product-mask `max\|other\|` | `M1*xM2*=1` on non-edges |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $C_5 \boxtimes C_5$ | 25 | `17` (`17`) | `8` (`8`) | `9` (`9`) | `97` (`88` non-TI) | `0` | `7.72542486` (`diff 5.7e-11`) | `-15.0, -15.0` (`-15`) | `1.90983006` (unique $/ \mathbb{C}$) | `52.94%` |
| $C_7 \boxtimes \overline{C_7}$ | 49 | `35` (`35`) | `14` (`14`) | `21` (`21`) | `557` (`536` non-TI) | `0` | `19.64747454` (`diff 1.5e-8`) | `-35.0, -35.0` (`-35`) | `5.88816477` (unique $/ \mathbb{C}$) | `42.86%` |
| $C_9 \boxtimes \overline{C_9}$ | 81 | `61` (`61`) | `20` (`20`) | `41` (`41`) | — | `0` | `35.61510228` (`diff 1.1e-9`) | `-63.0, -63.0` (`-63`) | **`11.87959688`** (not unique $/ \mathbb{C}$) | `34.43%` |
| $C_{11} \boxtimes \overline{C_{11}}$ | 121 | `95` (`95`) | `26` (`26`) | `69` (`69`) | — | `0` | `55.59864981` (`diff 2.6e-9`) | `-99.0, -99.0` (`-99`) | — | — |

- **$C_5^2$ independence-set separation:** There are exactly `10` size-5 independent sets $I \in \mathcal{I}_5(C_5^2)$ (`dim(span{B_I}) = 10`). Every $B_I$ has $\|P_{V_3\otimes V_3} v_I\|^2 = 1/5$ (pure DC only, orthogonal to the other 8 dims of $V_3\otimes V_3$), and `dist^2(B_5^* x B_5^*, conv{B_I}) = dist^2(B_5^* x B_5^*, aff{B_I}) = 0.16445825`.
- **Proved pure-DC orthogonality (all odd $n \ge 5$):** For $C_n \boxtimes \overline{C_n}$, $S_1 = \{0, \frac{n-1}{2}, \frac{n+1}{2}\}$ and $S_2 = \mathbb{Z}_n \setminus \{\frac{n-1}{2}, \frac{n+1}{2}\}$ satisfy $S_1 \cap (-S_2) = \{0\}$, so $\|P_{V_{S_1}\otimes V_{S_2}} v_{\Delta_n}\|^2 = 1/n$ identically (verified: `0.20000000`, `0.14285714`, `0.11111111`).

### C. $\varepsilon$-PSD Homotopy & Entrywise-Nonnegative Cone Kills
For $\phi_\varepsilon(G) = \max\{\langle J, B\rangle : B = B^T, \|B\|_{S_1} \le 1, B|_E = 0, \lambda_{\min}(B) \ge -\varepsilon\}$:
- **Exact dual slope at $\varepsilon = 0^+$ vs finite difference at $\varepsilon = 10^{-4}$:**
  - `C_5, C_7, Cbar_7, C_9`: **frozen at `0.0000`** (`#eigs < -theta = 0`).
  - `Cbar_9`: slope **`+1.3209`** (FD `1.3209`; 2 eigs `< -theta`; hits `2.15697317` at $\varepsilon = 0.1$, violating `Cbar_9 <= Cbar_7`).
  - `C_5 x C_5`: slope **`+21.803399`** (FD `21.8033`; 4 eigs `< -5`; breaks `C5_sq <= C5^2` for all $\varepsilon > 0$).
  - `C_7 x Cbar_7`: slope **`+115.179796`** (FD `115.1798`; 10 eigs `< -7`; breaks `C7_x_Cbar7 <= C7*Cbar7` for all $\varepsilon > 0$).
  - `C_9 x Cbar_9`: slope **`+320.920818`** (FD `320.9210`; 16 eigs `< -9`; breaks `C9_x_Cbar9 <= C9*Cbar9` for all $\varepsilon > 0$).
- **Entrywise nonnegative $B \ge 0, \|B\|_{S_1} \le 1$ (no PSD):** Still frozen at $\vartheta$ on $C_5, C_7, \overline{C_7}, C_9$, jumps to `2.15697317` on $\overline{C_9}$, and explodes to `7.72542486`, `19.64747456`, `35.61510229` on $C_5^2, C_7 \boxtimes \overline{C_7}, C_9 \boxtimes \overline{C_9}$.

### D. $n^{-\gamma}$ Frobenius-Scaled Primal Test (Anchored at $B_5^*$)
Setting $\gamma = -\log \|B_5^*\|_F / \log 5 = 0.3236821015$ (`||B_5^*||_F = 0.5939582515`):
- **Killed:** `Kbar_2 = 1.52620469 < 2` (fails Gate 1 validity), `C_7 = 2.96291074 < 3.25884007` (fails Gate 0 certified lower bound), `C_9 = 3.63816676 < sqrt(18)`.

### E. Bare Scalar Gate v8 + $B_5^*$ Tightness + $C_5 \boxtimes H$ Cross-Pinch Polytope
Exact `C_5 x H` independence numbers: `alpha(C5xC5)=5`, `alpha(C5xC7)=7` (`phi(C7)>=3.130495`), `alpha(C5xCbar7)=4` (`phi(Cbar7)>=1.788854`), `alpha(C5xC9)=9` (`phi(C9)>=4.024922`), `alpha(C5xCbar9)=4` (`phi(Cbar9)>=1.788854`).
Exact log-space LP intervals with `C5 = sqrt(5)` and `C5_sq = 5`:
- **Free $C_7$:** `C7 in [3.25884007, 3.31766721]`, `Cbar7 in [2.10991626, 2.23606798]`, `C7_x_Cbar7 in [7.0, 7.41852940]`, `C9 in [4.24264069, 4.5]`, `Cbar9 in [2.0, 2.23606798]`, `C9_x_Cbar9 in [9.0, 10.06230590]`.
- **Pinned $C_7 = 3.29$:** `Cbar7 in [2.12765957, 2.23606798]`, `C7_x_Cbar7 in [7.0, 7.35666365]`; $C_9 \boxtimes \overline{C_9}$ unchanged.
- **Pinned $C_7 = 3.25884007$:** `Cbar7 in [2.14800354, 2.23606798]`, `C7_x_Cbar7 in [7.0, 7.28698792]`; $C_9 \boxtimes \overline{C_9}$ unchanged.

## 2. Proved vs Exact vs Numerical vs Killed
- **Proved (written proof):** Pure-DC orthogonality $\|P_{V_{S_1}\otimes V_{S_2}} v_{\Delta_n}\|^2 = 1/n$ for all odd $n \ge 5$; $\varepsilon$-PSD dual slope bound $\sum_k \max(0, -(\vartheta + \lambda_k(M^*)))$ at $\varepsilon = 0^+$; exact `B^*` freezing whenever `Sym^2` nullity `= 1`, `Lam^2` nullity `= 0`, and $\max|\text{other eig}(M^*)| < \vartheta$.
- **Exact / computer-assisted (`CLARABEL` optimal):** Tables A–E above; all closed-form laws verified across $n = 5, 7, 9, 11$ (general all-$n$ proof of the sum rules and $M^*(C_n\boxtimes \overline{C_n})$ eigenvalues remains open as a minor observation).
- **Numerical only:** Exact equality between the $\varepsilon$-PSD finite-difference slope at $\varepsilon = 10^{-4}$ and the dual upper bound (matches to 4–6 significant figures).
- **Killed:** All tested matrix-level relaxations around $B_5^*$ uniqueness (`S_1`-dual, $\varepsilon$-PSD homotopy, entrywise-nonnegative $S_1$, $n^{-\gamma}$ Frobenius scaling).

## Files
- [script.py](script.py) — full reproducible suite (`CLARABEL`, Python 3.15 `-W error`).
- [output.json](output.json) — complete JSON output and solver receipts.
- [submission.json](submission.json) — structured submission record.
- [README.md](README.md) — this summary.
