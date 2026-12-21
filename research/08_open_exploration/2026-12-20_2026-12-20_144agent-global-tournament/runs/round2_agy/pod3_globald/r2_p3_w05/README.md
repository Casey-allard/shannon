# `r2_p3_w05` — Exact `H_0`-Reduced 3-Point Terwilliger SDP Benchmark (`d = 3`)

Finite-level validation benchmark (not a Species-1/2 candidate, no asymptotic $\Theta(C_7)$ claim) validating the full $H_0 = B_d = \{\pm 1\}^d \rtimes S_d$ Wedderburn/Schur–Weyl 3-point Terwilliger SDP pipeline in `CLARABEL` before scaling to `d = 4`.

Reproduce:
```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B script.py
```

---

## 1. Status Separation (Strict)

| Item | Status | Note |
|---|---|---|
| $B_d$ real orthogonal irreps ($d=1,2,3$), Wedderburn block-diagonalization, `M_p`/`M_m` equivariance, and `B_3`-averaged independent-set soundness | **exact (numerical check to `<= 1.4e-13`)** | `4x1D + 2x2D + 4x3D = 48` verified for hom, orthogonality, character IP, and full-vs-block eigenvalues (`2.84e-14` / `1.42e-13`). |
| Suite 1 `theta_3(G)` solves passing strict Gate v8 receipt (`C_5^1`, `C_7^1`, `C_7^2`, `C_7^3*` no-scalar) | **numerical (`CLARABEL optimal`, receipt pass)** | All have `min_dual_eig > 0`, `max_eq_residual <= 1.96e-9`, `duality_gap <= 1.12e-8`. |
| Suite 2 `Phi_d(rho)` solves passing strict Gate v8 receipt (`C_5^2 L0/L2`, `C_7^1 L0/L2`, `C_7^2 vartheta L0..L3`, `C_7^2 3.30 L0`, `C_7^3 vartheta L0`, `C_7^3 3.30 L0`) | **numerical (`CLARABEL optimal`, receipt pass)** | 15/24 total solves pass strict Gate v8 receipt (`optimal`, `min_dual_eig >= -1e-9`, `max_eq_residual <= 1e-8`, `duality_gap <= 1e-7`). |
| Suite 1/2 `AlmostSolved` solves (`C_5^2 theta_3`, `C_7^3 theta_3` w/ scalar ineqs, `C_7^2 3.30 L1..L3`, `C_7^3 vartheta L1/L2`, `C_7^3 3.30 L1/L2`) | **numerical (`CLARABEL optimal_inaccurate`)** | All 24/24 solves still have **`min_dual_eig >= +6.63e-13 > 0`**; observed `eq_res` `2.13e-10..3.68e-8` and `gap` `1.43e-9..3.23e-6`. |
| Any all-$d$ bound on $\Theta(C_7)$ or asymptotic $\Phi_d$ | **not claimed / none** | Finite $d \le 3$ benchmark only; fixed-level $\vartheta_k$ remains asymptotically closed (Bucket 27). |

---

## 2. Suite 1 — `theta_3(G)` Cross-Check vs. `exp130`

Boolean independent-set Terwilliger SDP ($x_v \in \{0,1\}$, edge zeros $x_u x_v = 0$):

| Graph | `n_vars` (`2pt + 3pt`) | Blocks (`max`) | `theta_3` | `gap` | `min_dual_eig` | `max_eq_res` | Time | Status / v8 Receipt |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `C_5^1` | `2` (`2+0`) | `3` | `2.000000001` | `5.20e-10` | `4.63e-10` | `5.05e-10` | `0.021s` | `optimal` / **PASS** |
| `C_5^2` | `9` (`4+5`) | `6` | `5.000000001` | `1.43e-09` | `1.46e-10` | `2.75e-08` | `0.035s` | `optimal_inaccurate` / FAIL |
| `C_7^1` | `4` (`3+1`) | `4` | `3.000000007` | `1.70e-09` | `1.04e-09` | `1.21e-09` | `0.005s` | `optimal` / **PASS** |
| `C_7^2` | `43` (`8+35`) | `12` | `10.259282914` | `1.12e-08` | `3.00e-10` | `2.65e-10` | `0.145s` | `optimal` / **PASS** |
| `C_7^3` (w/ scalar cuts) | `423` (`17+406`) | `30` | `35.127321012` | `6.06e-07` | `3.42e-09` | `6.78e-10` | `71.43s` | `optimal_inaccurate` / FAIL |
| `C_7^3*` (no scalar cuts) | `423` (`17+406`) | `30` | **`35.127307801`** | `1.96e-09` | `8.80e-10` | `1.96e-09` | `45.24s` | `optimal` / **PASS** |

- **Structural match to `exp130`:** Exact `423 = 17 + 406` variables, 10 $B_3$ Schur–Weyl blocks (`M^(+)`: `[17, 4, 9, 1, 18, 8, 27, 17, 22, 12]`; `M^(-)`: `[20, 4, 10, 1, 20, 8, 30, 18, 24, 12]`, max `30 x 30`).
- **Value comparison vs. `exp130` (`35.127881`):** `|diff| = 5.60e-4` (with scalar cuts) / `5.73e-4` (without scalar cuts). Our exact `CLARABEL`-certified value `35.127307801` is **strictly tighter** by `0.000573`. Both `M_p` and `M_m` reconstruction errors against an explicit $B_3$-averaged independent set (`M=27`) were verified at `<= 2.08e-17` and `<= 3.33e-16` respectively.
- **Boolean `d = 3` kill check:** `theta_3(C_7^3) = 35.127308 < 3.30^3 = 35.937000 < vartheta^3 = 36.517456` — excludes all Boolean independent sets of size `>= 3.30^3` at $d=3$.

---

## 3. Suite 2 — Continuous `Phi_d(rho)` on `P_d(rho)` (`H_0`-Reduced 3-Point Terwilliger SDP)

NO Boolean $x_v^2 = x_v$ and NO edge-zero $x_u x_v = 0$ assumptions are made.
Uses the **exact nullspace-free basis** $y = (x_0, \dots, x_{N-1})$ ($M^{(+)} = \mathbb{E}[x_0 xx^\top] \succeq 0$, $M^{(-)} = \mathbb{E}[(1-x_0)xx^\top] \succeq 0$), which eliminates the guaranteed $(-\sigma, 1, \dots, 1)$ zero eigenvalue from $\sum_v x_v = \sigma$. At $\rho = \vartheta$, $x$ is additionally projected onto $Z = \{0\} \cup B_0^c$ (`343 -> 219` at $d=3$).

- `L0`: Degree-2 RLT-2 + Shor/PSD + $B_0$/Lovász + deg-2 box + deg-2 clique RLT
- `L1`: `L0` + full $B_d$-reduced 3-pt PSD $M^{(\pm)} \succeq 0$ + deg-3 box + deg-3 norm + deg-3 $B_0$/Lovász
- `L2`: `L1` + deg-3 vertex $\times$ clique RLT ($x_0 x_v g_Q, (1-x_0)x_v g_Q, (1-x_0)(1-x_v) g_Q \ge 0$)
- `L3`: `L2` + deg-3 clique $\times$ clique RLT ($x_0 g_{Q_1} g_{Q_2}, (1-x_0) g_{Q_1} g_{Q_2} \ge 0$)

| Case | `L0` (RLT-2) | `L1` (3-pt PSD) | `L2` (+deg-3 `v×Q`) | `L3` (+deg-3 `Q×Q`) | FW LB ref |
|---|---:|---:|---:|---:|---:|
| `C_5^2 @ sqrt(5)` | `1.000000001` (PASS) | — | `1.000000000` (PASS) | — | `1.000000` |
| `C_7^1 @ vartheta` | `0.603875472` (PASS) | — | `0.544984164` (PASS) | — | `0.491760` |
| `C_7^2 @ vartheta` | `0.767705815` (PASS) | `0.748381128` (PASS) | `0.580255641` (PASS) | **`0.560537894`** (PASS) | `0.432757` |
| `C_7^2 @ 3.30` | `0.821282448` (PASS) | `0.818533144` (AS) | `0.703889025` (AS) | **`0.671736492`** (AS) | `0.575769` |
| **`C_7^3 @ vartheta`** | `0.978160620` (PASS) | `0.878693509` (AS, `gap=9.48e-8`) | **`0.728918635`** (AS, `eq=1.61e-9`) | — | `0.374261` |
| **`C_7^3 @ 3.30`** | `1.000000000` (PASS) | `0.970099579` (AS) | **`0.880179487`** (AS, `eq=3.68e-8`) | — | `0.546710` |

*(PASS = strict Gate v8 receipt pass; AS = `CLARABEL optimal_inaccurate` with `min_dual_eig >= +6.63e-13` and `eq_res <= 3.68e-8`.)*

Exact `C_7^3` solve sizes & timings:
- `C_7^3 @ vartheta L1`: `n_vars_orig=584`, `A_eq` raw `457` (rank `448`), nullspace-eliminated `n_vars=136`, `4212` ineqs, max block `18 x 18`, `40.18s`.
- `C_7^3 @ vartheta L2`: `n_vars=136`, `10174` ineqs, max block `18 x 18`, `52.73s`.
- `C_7^3 @ 3.30 L1`: sparse `n_vars=584`, `21` full-rank eqs, `3631` ineqs, max block `30 x 30`, `25.70s`.
- `C_7^3 @ 3.30 L2`: sparse `n_vars=584`, `21` full-rank eqs, `9593` ineqs, max block `30 x 30`, `19.35s`.

---

## 4. Key Pipeline Lessons Validated for `d = 4`

1. **Bug caught by `C_7^1` calibration:** Building triangle inequalities with a Python `dict` literal `{i_u: 1, i_v: 1, i_uv: 1, i_t: -1}` silently drops duplicate keys on isosceles triangles (where two of `{i_u, i_v, i_uv}` share a $B_d$-orbit), making `C_7^1 L1/L2` falsely infeasible. Always accumulate via a list of `(idx, coeff)` pairs (or `np.add.at`).
2. **Nullspace-free `y = x` basis:** Dropping the redundant leading `1` removes the exact nullspace vector $(-\sigma, 1, \dots, 1)$ from $M^{(\pm)}$ and eliminates all constant matrices ($C_p^{(0)} = C_m^{(0)} = 0$).
3. **`Z`-subspace projection at $\rho = \vartheta$:** Projecting $V$ onto $Z = \{0\} \cup B_0^c$ shrinks `343 -> 219` at $d=3$ (`2401 -> 1777` at $d=4$) and eliminates the zero eigenvalues on $B_0 \setminus \{0\}$.
4. **Redundant `deg-2 B_0` rows:** At `d=3, vartheta`, `A_eq` has `457` rows with exact rank `448` (the 9 `deg-2 B_0\{0}` rows follow from summing `deg-3 B_0\{0}` + $\sum_v T = \sigma m_2$). Remove them before solving.
5. **Sparse vs. nullspace elimination:** For `exact_theta_face=True` (high eq-rank fraction), SVD nullspace elimination (`584 -> 136`) drops `eq_res` to `<= 1.61e-9`; for `rho < vartheta` (low eq-rank fraction, `21/584`), keep sparse `w = z / c` with unit row-norm normalization (`19.3s` vs dense fill-in).
6. **Where the tightening comes from:** `L2` (degree-3 vertex $\times$ clique RLT) delivers the bulk of the drop — `0.8787 -> 0.7289` on `Phi_3(vartheta)` and `0.9701 -> 0.8802` on `Phi_3(3.30)` (breaking RLT-2's `1.000000` saturation!).

## 5. Files
- `script.py` — standalone exact `B_d` Wedderburn-reduced 3-point Terwilliger SDP suite (`CLARABEL` + independent dual reconstruction).
- `output.json` — full JSON output with all 24 solves and verbatim `solver_receipt` objects.
- `submission.json` — tournament submission record (`is_candidate: false`, `status: "numerical"`).
- `README.md` — this summary.
