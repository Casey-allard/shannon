# Pod 1f lead (`pod1-limits`) — exact spectral-limit obstructions on $C_7^{\boxtimes d}$

## What is proved (computer-assisted, exact arithmetic in $\mathbb{Z}[\rho]$, $\rho=2\cos(\pi/7)$)

The script `script.py` enumerates the **entire adjacency spectrum** of
$G_d=C_7^{\boxtimes d}$ exactly for $d=1,\dots,8$:
$$\lambda(k)=\prod_{j=1}^{d}(1+\mu_{k_j})-1,\qquad
1+\mu\in\{3,\ \rho^2-1,\ -\rho^2+\rho+2,\ 1-\rho\},$$
with multiplicities, and asserts the exact trace identities
$\operatorname{tr}A_d=0$, $\operatorname{tr}A_d^2=7^d(3^d-1)$.

1. **Spectrum / spectral radius.** $\lambda_{\max}=3^d-1$ (regular degree),
   $\lambda_{\min}$ is exact, and the largest non-Perron modulus is
   $(\rho^2-1)3^{d-1}-1$, so the relative second eigenvalue of
   $A_d/\deg$ is $\rho^2-1/3\approx0.74899$ for all $d$ (a constant,
   non-vanishing relative gap).
2. **Empirical spectral measure collapses to $\delta_0$.** For the
   normalized adjacency $A_d/\deg$ the exact fraction of eigenvalues with
   $|\lambda|/\deg>1/2$ is `5/7, 9/49, 0.05539, 0.01374, 0.003034,
   0.000620, 0.000120, 2.238e-5` at $d=1..8$. For every $d\ge3$ it is
   strictly below $(3/7)^d$ and tends to 0; the exact binomial-tail bound
   proves the general $d\to\infty$ statement. Hence the **spectral-measure
   graph limit is the trivial measure $\delta_0$**.
3. **Dense and sparse limits are trivial.** Edge density is
   $(3^d-1)/7^d\to0$, so the dense (graphon) limit is the zero graphon;
   the degree $3^d-1\to\infty$, so there is no finite-degree
   Benjamini–Schramm (local weak) limit. Both standard spectral limit
   operations lose the independent-set structure of $C_7^{\boxtimes d}$.
4. **Hoffman ratio bound is not a multiplicative spectral point.** At $d=1$
   the Hoffman bound equals $\vartheta(C_7)=7\rho/(2+\rho)=3.317667207394\ldots$.
   For $d\ge2$ it exceeds $\vartheta^d$: the ratio
   `bound/θ^d` is `1.329, 2.256, 4.373, 8.956, 18.705, 39.331, 82.891`
   at $d=2..8$, i.e. grows like $\approx0.21(7/\vartheta)^d$ (rate $7$),
   whereas the Lovász point has rate $\vartheta$. So the naive
   flat/"mean-width" spectral law on the tensor power diverges from the
   true $\vartheta^d$.
5. **The Hilbert-space (flat) Lovász point is exact on all $d$.**
   $M_7=I+A(C_7)/\rho\succeq0$ has exact eigenvalues
   $\{7/\vartheta,\ 1.692021,\ 0.753020,\ 0\}$ and its $d$-fold tensor
   power certifies $\vartheta(C_7^{\boxtimes d})=\vartheta(C_7)^d$ exactly.
   Also $\vartheta(C_7)\vartheta(\overline{C_7})=7$ exactly in
   $\mathbb{Z}[\rho]$ ($\vartheta(\overline{C_7})=1+2/\rho=1+\sec(\pi/7)$).
6. **Complement squeeze** (map §4) is reproduced exactly: for
   $\phi(C_7)=3.29$ (resp. $3.258840066218353$), complement duality forces
   $\phi(\overline{C_7})\ge2.12766$ (resp. $2.14800$), i.e. an excess of
   $+0.01774$ (resp. $+0.03809$) over $\vartheta(\overline{C_7})$.

## What is numerical / kills

- `killed_families` in `output.json`:
  - uniform downward shift $\vartheta-\varepsilon$: fails
    $\phi(\overline{K_m})\ge m$ for every $\varepsilon>0$;
  - interpolation $\vartheta^{1-t}\mathcal{H}_f^t$ (grid $t\in[-4,4]$):
    $t>0$ raises $C_7$ above $\vartheta$, $t<0$ lowers $\overline{C_7}$
    below $\vartheta(\overline{C_7})$; no $t$ passes. Recorded as
    numerical gate-failure evidence.
- No new asymmetric spectral point and **no candidate** is proposed by the
  lead: the exact results above are an obstruction/kill of flat spectral
  limit operations, not a $\Theta(C_7)$ bound.

## C5 calibration

The same Hoffman-ratio obstruction holds on $C_5$: at $d=1$ the Hoffman bound
equals $\sqrt5=\vartheta(C_5)$, and for $d=2..6$ the ratio
`hoffman5/theta5^d` is `1.315, 2.253, 4.526, 9.740, 21.495 > 1`. So this
kill is calibration-consistent: it does not falsely separate $C_5$; it kills
the spectral-limit family on both $C_5$ and $C_7$.

## Prior art (diagnostic)

- `research/08_open_exploration/2026-12-18_pan-math-synthesis/wave1/LEDGER.md`
  **F24-C2** already records that the graphons of $C_7^{\boxtimes n}$ go to the
  empty graphon (edge density $(3/7)^n-(1/7)^n\to0$) and that only
  rate-valued flag limits keep $\Theta$. Our contribution is therefore an
  exact-arithmetic **diagnosis/kill record** (full spectrum, normalized
  spectral measure $\delta_0$, non-multiplicative Hoffman ratio), not a claim
  that the dense graphon collapse is new.
- Archive searches `Hoffman bound strong product`, `Hoffman ratio
  interpolation`, `spectral measure strong power`, `density of states graph
  tensor power` found no prior exact strong-power spectral enumeration or
  spectral-measure collapse statement.

## Closed-bucket relation

Closest closures: Bucket 3 (Hilbert/PSD spectral points), Bucket 13
(Schatten/$\ell_p$ pinching), Bucket 17/18 (Bohr/flat-spectrum dichotomy),
Bucket 27 (fixed-level conditioning). This work does **not** break a closed
assumption; it records *why* the standard spectral-limit observables
(empirical spectral measure, Hoffman ratio, dense/sparse limits) are flat
or divergent, so any success must go through a non-spectral Inverse
Theorem (map §5 Target (a)) or the Vrana dual-corner construction
(map §5 Target (b)).

## Files

- `script.py` — runnable; `python3 -B -W error script.py > output.json`
- `output.json` — exact captured output
- `err.log` — empty stderr capture
- `submission.json` — machine-readable submission
- `README.md` — this file
