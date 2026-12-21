# qd-p4-w10 — Schrijver `theta'` on `C7^{⊠3}` (343 vertices), symmetry-reduced SDP

**Agent:** `qd-p4-w10` (worker, Pod 4 `B-Schrijver-theta-prime`)
**Assignment:** compute Schrijver `theta'(C7^⊠3)` via a 343×343 SDP exploiting
translation symmetry `Z7^3` (Fourier block diagonalisation) and
`S3`/reflection reduction; compare with `theta(C7)^3`, `alpha(C7^3)=33`,
Bucket-27 `theta_3(C7^3)=35.127881`, and check for a submultiplicative gap.

## Verdict in one line

**`theta'(C7^⊠3) = theta(C7^⊠3) = theta(C7)^3 = 36.51728326918374` exactly
(in `Q(rho)`, `rho=2cos(pi/7)`), with no submultiplicative gap; the
entrywise-nonnegativity constraints of Schrijver `theta'` are non-binding at the
optimum. No improvement over Lovász theta and no corridor move.**

> Arithmetic note: the brief quotes `theta(C7)^3 = 36.517666...`. That number is
> wrong: `theta(C7) = 3.3176672073940954`, so `theta(C7)^3 =
> 36.517283269183725...` (and `36.517666^(1/3) = 3.3176788`, not `theta(C7)`).
> All comparisons below use the correct value `36.51728326918374`.

## Reduction (exact, no loss)

`C7^⊠d` is a Cayley graph on `Z7^d` with connection set `{0,±1}^d \ {0}`
(26 edge differences at `d=3`). Averaging a feasible theta/theta' matrix over
the automorphism group `D7 wr Sd` is lossless for `theta` (convexity) and for
`theta'` (permutation averaging preserves entrywise nonnegativity). After
translation averaging `X` is determined by `f: Z7^d -> R`, `X_{uv}=f(v-u)`.
The stabiliser of `0` is the signed-permutation group `B_d = (Z2)^d ⋊ S_d`;
`B_d`-orbits on differences are multisets of size `d` from `{0,1,2,3}`:
`K = 4, 10, 20` for `d=1,2,3`. Thus `X = Σ_{o=1..K} g_o E_o` has only `K=20`
real variables at `d=3`.

The Fourier transform on `Z7^d` diagonalises `X`:
`X` has 343 eigenvalues `lambda(chi) = Σ_j M[chi,j] g_j`, constant on the 20
character orbits with multiplicities `|O_i| =`
`[1,6,6,6,12,24,24,12,24,12,8,24,24,24,48,24,8,24,24,8]` (sum 343).
PSD is therefore exactly the 20 scalar Fourier blocks `(M g)_i >= 0`, imposed
in CVXPY as the diagonal PSD block constraint `diag(M g) >> 0`; the edge-zero
constraints are `g_e = 0` for the 3 edge orbits `(0,0,1),(0,1,1),(1,1,1)`
(26 edges), trace is `g_0 = 1/343`, objective `<J,X> = 343 Σ_o |O_o| g_o`.
Schrijver `theta'` adds `g_o >= 0` for all `o` (equivalent to `X >= 0`
entrywise by `B_d` invariance).

## Results

| quantity | value | source |
|:---|:---|:---|
| `theta(C7)` | `3.3176672073940954` | closed form `7cos(pi/7)/(1+cos(pi/7))`; exact `-1+6rho-2rho^2` in `Q(rho)` |
| `theta(C7)^2` | `11.006915699018139` | closed form; exact certificate `Q(rho)` |
| `theta(C7)^3` | `36.51728326918374` | closed form; exact certificate `Q(rho)` |
| `theta(C7^3)` CLARABEL block SDP | `36.517283269436` | `outputs/main_results.json` |
| `theta(C7^3)` HiGHS reduced LP | `36.517283269184` | `outputs/main_results.json` |
| `theta(C7^3)` translation-only 343-var LP | `36.517283269184` | `outputs/main_results.json` |
| **`theta'(C7^3)` CLARABEL block SDP** | **`36.517283270290`** | `outputs/main_results.json` |
| `theta'(C7^3)` HiGHS reduced LP | `36.517283269184` | `outputs/main_results.json` |
| `theta'(C7^3)` exact (certificate) | `36.517283269183736` | `outputs/exact_certificate.json` |
| `theta'(C7) * theta'(C7^2)` exact | `theta * theta^2 = theta^3` | exact certificate (`d=1,2,3`) |
| `theta'(C7^3)` cube root | `3.317667207394...` | exact |
| `alpha(C7^3)` | `33` | prior fact |
| Bucket-27 `theta_3(C7^3)` | `35.127881` | prior map (not recomputed) |
| `theta'(C7^3) - theta(C7)^3` | `0` exact; `+1.1e-9` CLARABEL tolerance | — |
| `theta_3(C7^3)/theta'(C7^3)` | `0.9619522` | — |
| `theta'(C7^3)/alpha(C7^3)` | `1.1065843` | — |
| `floor(theta'(C7^3))` | `36` | — |

### Nonnegativity-constraint effect (exact check)

* The **unconstrained** theta LP has an optimal vertex with negative orbit
  values (`min g = -5.6909e-4` at `d=3`, HiGHS), so the unconstrained optimum is
  not automatically feasible for `theta'`.
* Nevertheless, a **strictly nonnegative optimal solution exists**:
  `g_prod(o) = prod_i g1(t_i)` where `g1 = (1/7, 0, a, b)` is the exact
  `C7` theta optimum, `a=0.114562533686...`, `b=0.050985123985...`
  (exact elements of `Q(rho)`). This is the product matrix
  `X_th(C7)^{⊗3}`. It is entrywise nonnegative, `B3`-invariant, has
  `M_3 g_prod >= 0` (4 strictly positive Fourier orbits, 16 exactly zero) and
  objective exactly `theta^3`. Its zero orbit values are the 10 orbits with a
  coordinate `±1` (3 edge + 7 non-edge).
* The exact dual certificate for plain theta (16 active Fourier multipliers,
  4 equality multipliers, all nonnegativity multipliers equal to **0**) has
  exact primal-dual equality. Hence adding `X >= 0` entrywise cannot lower the
  optimum: exact `theta'(C7^3) = theta(C7^3) = theta^3`.

### Residual / eigenvalue receipts (d=3, CLARABEL block SDP)

| check | `theta` | `theta'` |
|:---|---:|---:|
| primal objective | 36.51728326943629 | 36.51728327029048 |
| dual upper bound `nu/343` | 36.51728326936376 | 36.51728327022759 |
| relative duality gap | 1.99e-12 | 1.72e-12 |
| KKT stationarity `max|resid|` | 4.25e-10 | 8.73e-10 |
| `min eig(X)` (dense 343×343) | -2.73e-13 | -1.38e-13 |
| `min entry(X)` | -4.49e-15 | +8.83e-15 |
| `min` Fourier block | -2.73e-13 | -1.38e-13 |
| `min` dual block multiplier `d_i` | +2.52e-10 | +1.91e-10 |
| `min` nonneg multiplier `kappa_i` | 0 (absent) | +1.93e-09 |
| trace residual | 2.02e-11 | 1.20e-10 |
| edge residual `max|g_e|` | 8.35e-15 | 9.91e-14 |
| DFT off-diagonal `max|D_ij|` | 1.77e-16 | 6.31e-17 |
| FFT vs `M g` | 5.25e-17 | 5.71e-17 |
| dense `eigvalsh` vs expanded blocks | 1.11e-16 | 8.15e-17 |

`D = F X F^*` uses the explicit 343×343 complex DFT matrix; it is diagonal to
`~1e-16`, confirming the block diagonalisation numerically on top of the
order-16 algebra in `Q(rho)`.

### Exact `Q(rho)` certificate (`exact_algebraic_certificate.py`)

`K = Q(rho)`, `rho=2cos(pi/7)`, `rho^3-rho^2-2rho+1=0`; signs are decided by
rigorous `Fraction` isolating intervals (no float decisions). For `d=1,2,3`:

* `theta = 7rho/(2+rho) = -1 + 6rho - 2rho^2` exactly; `a,b > 0`; all `C7`
  Fourier components `>=0` with `fhat(1)=fhat(2)=0`.
* `g_prod` has exact objective `theta^d`, `M_d g_prod >= 0`, edges `=0`,
  trace `=1/7^d`, entrywise `>=0`.
* Exact dual KKT system solved over `K`: all `K` stationarity equations are
  **exactly zero** residuals, all `lambda_i >= 0` exactly, and
  `nu_trace/7^d = C·g_prod = theta^d` exactly (`d=1`: 2 active Fourier
  multipliers; `d=2`: 7; `d=3`: 16). Nonnegativity multipliers are all zero.

## Multiplicativity / asymptotic scope (honest)

`theta'` is not assumed multiplicative in general. Here the finite-`d`
equalities follow from two elementary facts and an explicit feasible point:

1. `theta' <= theta` and Lovász multiplicativity
   `theta(C7^⊠n) = theta(C7)^n` (confirmed directly at `n=3`: 36.517283269...).
2. If `X_th(C7)` is an entrywise-nonnegative optimal theta matrix for `C7`
   (true; exact above), then `X_th(C7)^{⊗n}` is PSD, trace 1, entrywise
   nonnegative and vanishes on all strong-product edges, so it is feasible for
   `theta'(C7^⊠n)` with objective `theta(C7)^n`.

Therefore `theta(C7)^n >= theta'(C7^⊠n) >= theta'(C7)^n = theta(C7)^n` for
**every** `n`, i.e. `theta'(C7^⊠n) = theta(C7)^n` for all `n` and
`lim_n theta'(C7^⊠n)^{1/n} = theta(C7) = 3.3176672073940954`.
This is a finite-`d` ceiling (floor 36 at `d=3`) and, stronger, an exact
all-`n` equality on the C7 power family. It does **not** beat the certified
corridor: `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954` is unchanged.
The Bucket-27 fixed-level Terwilliger bound `theta_3(C7^3)=35.127881` remains
strictly stronger than `theta'(C7^3)` at `d=3` (about 3.8% below).

## Closed buckets screened

* **Bucket 10** (Schrijver `theta'`, Szegedy `theta^+`, DNN/PPT): closed only
  `C7`, `C7bar`, `C7^⊠2` (`theta'=theta`, optimal `X_th` has min entry 0). The
  `C7^⊠3` `theta'` value was explicitly open in the brief; now computed and
  closed: equal to `theta^3`, no gap.
* **Bucket 27** (fixed-level Terwilliger `theta_3`): asymptotic closure; gives
  `theta_3(C7^3)=35.127881` but is a different (fixed-level) hierarchy. Our
  full Schrijver `theta'` at `d=3` is 36.517283... and does not improve it.
* **Buckets 20, 25, 26** (degree-2/Shor/RLT, degree-4 frame superoperator,
  2-point LP cuts): demonstrated insufficiency at `d>=3/4`; `theta'` is a
  single-matrix SDP, not those moment hierarchies.
* **Buckets 2, 16** (fractional Haemers / slice rank): `3.5 > theta(C7)`,
  unrelated to this SDP frontier.
* No mechanism closed by Buckets 1–37 is reopened; the question whether the
  entrywise-nonnegativity constraints activate at `d=3` was the genuinely open
  Schrijver-`theta'` sub-item.

## Files and reproduction

```bash
cd .../agents/qd-p4-w10
CUDA_VISIBLE_DEVICES="" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error solve_theta_prime_c7cube.py
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  exact_algebraic_certificate.py
```

* `solve_theta_prime_c7cube.py` — construction, HiGHS LP, translation-only
  343-variable LP cross-check, CVXPY/CLARABEL Fourier-block SDP for `theta` and
  `theta'` at `d=1,2,3`, dense 343×343 `eigvalsh` + explicit complex DFT
  diagonalisation, dual KKT residual checks, ratio summary.
* `exact_algebraic_certificate.py` — independent exact `Q(rho)` arithmetic,
  exact `C7` optimum, exact tensor-cube primal, exact dual KKT certification,
  exact `theta^d` identities.
* `outputs/main_results.json`, `outputs/main_run.log`,
  `outputs/exact_certificate.json`, `outputs/exact_run.log`,
  `outputs/X_theta_d3.npy`, `outputs/X_theta_prime_d3.npy`,
  `outputs/g_theta_d3.npy`, `outputs/g_theta_prime_d3.npy`.
* `submission.json` — machine-readable claims, numbers, calibration, evidence.

## Limitations

* CLARABEL values are numerical (`~1e-9` absolute, `~1e-12` relative); the
  exact equality is established separately in `Q(rho)` (`d=1,2,3`) and by the
  tensor-product/weak-duality argument for all `n`.
* `theta_3(C7^3)=35.127881` and `alpha(C7^3)=33` are prior-state facts, not
  recomputed here.
* Only Schrijver `theta'` (single matrix, entrywise nonnegative primal) is
  tested; no claim is made about higher Lasserre/Schrijver levels or about
  general graphs (where `theta'` multiplicativity is not assumed).
* The brief's `36.517666...` is corrected to `36.5172832691837...`.
