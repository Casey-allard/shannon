# p1_ag_w2 — Stepanov–Alon Combinatorial Nullstellensatz & Hilbert-Function Transplant

**Status:** `killed` (exact arithmetic + written proofs; not a $\Theta(C_7) < \vartheta(C_7)$ candidate)  
**Files:** [script.py](script.py), [output.json](output.json), [submission.json](submission.json)  
**Runtime:** `107.9228s` under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`

## 1. Executive Summary

We transplanted Stepanov's Hasse-derivative auxiliary-polynomial method (with multiplicities $s \ge 1$), Alon's Combinatorial Nullstellensatz (CNS) divisibility/degree bounds, and hard-core / Stanley–Reisner Hilbert-function dimension bounds to $C_5$, $C_7$, and $\overline{C_7}$ for $d = 1..5$ and $d \to \infty$, directly targeting **Bucket 11** (CLP degree-10 slice rank on $\mathbb{F}_7^d$) and **Bucket 8** (char-$p$ $P_3$ slice rank).

- **Assumption explicitly broken (Bucket 11):** Replaced naive $s=1$ non-clique total-degree slice rank ($D=10$) by (i) pure independent-non-diagonal vanishing ($126$ forbidden triples instead of $294$), (ii) Hasse-derivative multiplicity $s = 2, 3, 4$ in the divided-power jet ring $\mathbb{F}_p[x]/\langle (x^p - x)^s \rangle$, and (iii) exact quotient Hilbert-function dimensions.
- **Assumption explicitly broken (Bucket 8):** Extended char-$p$ $P_3$ vanishing from $s=1$ flattening rank to $s = 1, 2, 3$ Hasse-derivative polynomial vanishing over $\mathbb{F}_p$ and characteristic $0$.
- **Verdict (`killed`):** While breaking Bucket 11's naive constraints genuinely cuts $D$ from `10` to `6` (`6.903171 / 7.000000 -> 6.156205`) and cuts trivariate $D/s$ from `6.0` ($s=1$) to `4.0` ($s=2, 4$) over $\mathbb{F}_7$, **every** resulting upper-bound functional fails to beat $\mathcal{H}_f(C_7) = 3.5 > \vartheta(C_7) = 3.317667$.

## 2. What Was Verified by Exact Arithmetic (`output.json`)

### A. Bucket 11 & Bucket 8 Trivariate Reconciliation ($d = 1$)
Triple counts (`experiment1_trivariate_counts`):
- $C_5$ (`125` total): `5` diag, `30` ind-nondiag, `45` $P_3$-valid, `80` non-$P_3$.
- $C_7$ (`343` total): `7` diag, `126` ind-nondiag, `63` $P_3$-valid, `280` non-$P_3$.
- $\overline{C_7}$ (`343` total): `7` diag, `42` ind-nondiag, `175` $P_3$-valid, `168` non-$P_3$.

Exact minimum total degree $D$ and Tao slice-rank rate $\Gamma_p(D/3)$ (`experiment2c` & `experiment2d`):

| Graph / Field | Mode | $s=1$ `min_D` | $s=1$ $\Gamma_p(D/3)$ | $s=2$ `min_D` ($D/s$) | $s=3$ `min_D` ($D/s$) |
|---|---|---:|---:|---:|---:|
| $C_5 / \mathbb{F}_5$ | `independent_nondiag` | `2` | `3.033946` | `4` (`2.0`) | `6` (`2.0`) |
| $C_5 / \mathbb{F}_5$ | `non_p3` | `4` | `4.461578` | `8` (`4.0`) | `12` (`4.0`) |
| $C_7 / \mathbb{F}_7$ | `independent_nondiag` | `6` | **`6.156205`** | **`8` (`4.0`)** | `14` (`4.6667`) |
| $C_7 / \mathbb{F}_7$ | `non_p3` (Bucket 8) | `8` | `6.903171` | `14` (`7.0`) | `20` (`6.6667`) |
| $\overline{C_7} / \mathbb{F}_7$ | `independent_nondiag` | `2` | `3.064802` | `4` (`2.0`) | `6` (`2.0`) |
| $\overline{C_7} / \mathbb{F}_7$ | `non_p3` | `4` | `4.800575` | `8` (`4.0`) | `12` (`4.0`) |

- **Bucket 11 exact reconciliation (inline verification against `script.py`):** Requiring vanishing on all `294` non-clique triples over $\mathbb{F}_7$ is infeasible for $D \le 9$ and first feasible at $D = 10$ (both full 3-var and circulant `h(x-z, y-z)`), matching `exp100` (`D=10`). Note that $\Gamma_7(10/3) = 6.903171$ while the naive midpoint-capped slice-rank ceiling at $10/3 > 3$ is `7.000000`.
- **Hilbert-function dimensions on $C_7 / \mathbb{F}_7$ ($s=1$):**
  - `independent_nondiag`: $\dim(\mathcal{P}_D \cap I^{(1)}) = 0$ ($D \le 4$), `13` ($D=6$), `50` ($D=8$), `75` ($D=9$), `103` ($D=10$).
  - `non_p3`: `0` ($D \le 6$), `1` ($D=8$), `4` ($D=9$), `10` ($D=10$).
- **Why trivariate Stepanov multiplicity still loses (killed):** For $C_7 / \mathbb{F}_7$ `independent_nondiag`, $s=2$ gives an exact 24-term degree-8 polynomial $h(u, v)$ (verified to vanish to order 2 on all 18 forbidden pairs with $h(0,0)=1$ and $\deg_u = \deg_v = 8$). At $m=2, s=4$ (`experiment2e`), `min_D = 16` ($D/(3s) = 1.3333$, down from $2.0$ at $s=1$). However, the coordinate degree cap expands to $ps - 1 = 27$ while any $2 \times 2 \times 2$ diagonal 3-tensor has slice rank $R_0(2) \le 2$, giving $\Gamma_{28}(16/3)/2 = 7.846773 > 6.156205$ (strictly worse than $s=1$, and far above $\vartheta(C_7)$).

### B. Bivariate Stepanov–Hermite Hasse-Derivative Verification (`experiment2a`, `experiment2b`, `experiment4`)
- Every tested non-convolutional bivariate Stepanov matrix $M_{(x,a),(y,b)}$ over $\mathbb{F}_p$ ($C_5$: $s=1..3$; $C_7$: $s=1..2$; $\overline{C_7}$: $s=1..2$) satisfies `Thm G37(a)`: $\operatorname{rank}_{\mathbb{F}_p}(M)/\bar{R}_0 \ge \mathcal{H}_f^{\mathbb{F}_p}(G)$ ($C_5$: `3.0, 5.0, 4.0 >= 2.5`; $C_7$: `5.0, 7.0 >= 3.5`; $\overline{C_7}$: `3.0, 5.0 >= 7/3`).
- In characteristic $0$, circulant Hermite interpolation $Q(u)$ vanishing to order $2m-1$ on non-edge differences $F$ has exact minimum degree $|F|(2m-1) + m - 1$ for full-rank $m$ anti-diagonal jet (`deg_full_over_m`: `C_7` `4.0, 6.0, 6.67, 7.0`), with product upper bound $(D+1)/m \to 2|F|+1 = 5$ ($C_5$), $9$ ($C_7$), $5$ ($\overline{C_7}$).
- Over $\mathbb{F}_p$, Lucas's theorem zeroes binomial entries and forces extra degree at $m \ge 3$ (`C_5` $m=3$: `10 -> 12`; `C_7` $m=4$: `28 -> 31`; $\overline{C_7}$ $m=3,4$: `10 -> 12`, `14 -> 17`).
- Sharp `Thm G37(b)` lower bound on ANY bivariate multiplicity-CLP polynomial at $\alpha = m/d = 2/3$: $D/d \ge 6.926895$ ($C_7$), $4.676558$ ($C_5$), $4.302211$ ($\overline{C_7}$).

### C. Exact $d = 2$ CNS Divisibility (No Subadditivity, `experiment3`)
For $Q(u_1, u_2) \in \mathbb{F}_p[u_1, u_2]$ with $Q(0,0)=1$ and $Q=0$ on all non-edge differences $\mathbb{F}_p^2 \setminus N[0]^2$:
- $C_5$ ($16$ non-edges): `D2(2) = 4 = 2 * D2(1)`
- $C_7$ ($40$ non-edges): `D2(2) = 8 = 2 * D2(1)`
- $\overline{C_7}$ ($24$ non-edges): `D2(2) = 4 = 2 * D2(1)`

**Written proof (3 lines):** For each coordinate $j$ and each $c \in F$, $Q$ vanishes on the entire hyperplane $\{u_j = c\}$ in $\mathbb{F}_p^d$. By polynomial division modulo $(u_k^p - u_k)$ ($k \ne j$), $(u_j - c)$ divides $Q$. Since the linear factors $(u_j - c)$ are pairwise coprime, $\prod_{j=1}^d \prod_{c \in F} (u_j - c)$ divides $Q$, forcing $D_2(d) \ge |F| d$.

### D. Exact Hilbert Functions ($d = 1..5$) & Real-Code $\mathbb{F}_p$-Degrees (`experiment5`, `experiment6`)
- **Stanley–Reisner $h$-vectors ($d=1$):** $C_5$: `[1, 3, 1]`; $C_7$: `[1, 4, 3, -1]` (negative entry reflects non-Cohen–Macaulayness); $\overline{C_7}$: `[1, 5, 1]`.
- **Exact $C_5^{\boxtimes 2}$ independence polynomial:** `[1, 25, 200, 600, 575, 10]`.
- **Finite-$d$ CLP 2-var $s=1$ roots ($d=1..5$):**
  - $C_7$: `6.0000 -> 5.4772 -> 5.5178 -> 5.5518 -> 5.5875` (asymptotic `6.156205`; vs $\mathcal{H}_f = 3.5$, $\vartheta = 3.317667$).
  - $C_5$: `4.0000 -> 3.4641 -> 3.4200 -> 3.4398 -> 3.4574` (asymptotic `3.834437`; vs $\mathcal{H}_f = 2.5$, $\sqrt{5} = 2.236068$).
  - $\overline{C_7}$: `4.0000 -> 3.4641 -> 3.4200 -> 3.4398 -> 3.4713` (asymptotic `3.965093`; vs $\mathcal{H}_f = 2.3333$, $\vartheta = 2.109916$).
- **Exact $\mathbb{F}_p$-degrees of $\mathbf{1}_I$ and cube-smoothed $F_I = \mathbf{1}_I * \mathbf{1}_{\{0,1\}^d}$:**
  - $C_5$ optimal linear (`d=2, M=5`) & nonlinear keyed-flat (`d=4, M=25`): $\deg(\mathbf{1}_I) = 4d - 1$ (`7/8`, `15/16`) because $|I| \equiv 0 \pmod 5$ cancels the top monomial $\prod x_j^4$; $\deg(F_I) = 4d$ (`8/8`, `16/16`).
  - $C_7$ (`d=1, M=3`; `d=2, M=10`; staged `d=4, M=108`): both $\mathbf{1}_I$ and $F_I$ achieve full degree `6d` (`6/6`, `12/12`, `24/24`) because $M \equiv 3 \not\equiv 0 \pmod 7$ and $2^d M \not\equiv 0 \pmod 7$. On staged `M=108`, $\mathbf{1}_I$ has `2015/2401` and $F_I$ has `2047/2401` nonzero monomials.

## 3. What Was Proved, What Is Exact Arithmetic, and What Was Killed
- **Proved (written proof):** Exact $d$-dimensional CNS divisibility $D_2(d) = |F|d$ for non-edge difference polynomials on $\mathbb{F}_p^d$; `Thm G37(a)–(b)` reference lock ($\ge \mathcal{H}_f^{\mathbb{F}}(G)^d$ for all non-adaptive bivariate multiplicity-CLP).
- **Computer-assisted (exact arithmetic):** All trivariate degree thresholds, Hilbert-function dimensions, bivariate Stepanov/Hermite ranks, $d=2$ divisibility checks, $C_5^{\boxtimes 2}$ independence polynomial, and $\mathbb{F}_p$-degrees of real codes including `M=108`.
- **Killed:** Stepanov bivariate multiplicity-CLP, Stepanov trivariate multiplicity-$m$ slice rank (both independent and $P_3$ supports), Alon CNS top-degree checks on $\mathbf{1}_I$ and $F_I$, and low-degree hard-core / Stanley–Reisner Hilbert-function dimension counts all fail to beat $\vartheta(C_7) = 3.317667$ (bivariate rank forms are locked at $\ge 3.5$).

## 4. Prior-Art & Scope Note
- Reconciles directly with `Thm G37` (Gen 13), `Thm S43` (Gen 14), `exp89` (Bucket 8), and `exp100` (Bucket 11).
- No protected files were modified; no other `runs/round1/` pod outputs were read; no git commands were run.
