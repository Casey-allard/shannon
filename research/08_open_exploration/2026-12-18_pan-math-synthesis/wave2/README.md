# Wave 2 — backward correction of the weighted-inertia lead

**Date:** 2026-12-18.  **Status:** closed correction pass.  This is the backward pass
promised by the wave-1 revision queue; it changes no corridor bound.  The raw wave-1
agent messages remain untouched; the correction is recorded in
[`CORRECTION_F04.md`](CORRECTION_F04.md) and the main campaign README points here.

## 0. Verdict in one screen

- **Wave-1's top "finite decider" F04-C1 is invalid.**  The inertia bound is only
  **supermultiplicative**, not submultiplicative.  A finite `nu_2` is a lower bound on
  the asymptotic rate `kappa=liminf nu_n^{1/n}` (which equals the supremum if the bound
  is supermultiplicative), **not** an upper bound.  A single level cannot decide
  `Theta(C7)<theta`.
- The correct known bracket is **`10 <= nu_2(C7^2) <= 12`** (`nu_2=n_{>=0}(C7^2)`),
  not `11<=nu_2<=12`.  The lower bound 10 is `alpha(C7^2)=10` (record) and
  `alpha<=n_{>=0}`; the upper bound 12 is an exact witness (below).
- After this correction the wave-1 portfolio has **no finite decider**.  The only new
  formal object remaining is the X12 four-point/flag cone cluster, whose n=2
  type-constant version is numerically theta-tight; it is a test object, not a route.
- No corridor movement; no new theorem about Theta(C7).

## 1. The corrected statements (precise)

For a graph G, let

```
n_{>=0}(G) = min{ #{i: lambda_i(W) >= 0} :
                 W real symmetric, W_vv=0, W_uv=0 for uv not in E(G) }.
nu_n = n_{>=0}(C7^{boxtimes n}).
```

`alpha(G) <= n_{>=0}(G)` (Cvetkovic inertia bound; an independent set spans a
zero-diagonal block `W[S]=0`, so Cauchy interlacing gives |S| nonnegative eigenvalues).
Hence `Theta(G) <= kappa(G) := liminf_n nu_n(G)^{1/n}`.

The **inertia bound is supermultiplicative** (Gao–Gribling–Li, arXiv:2107.02567:
"Although the inertia bound is only supermultiplicative ..."), i.e. the product
inequality goes `n_{>=0}(G boxtimes H) >= n_{>=0}(G) n_{>=0}(H)` for the minimum
parameter.  A direct consequence-check: for C5 the card's own exact calibration is
`nu_1=2`, `nu_2=5`, so `nu_2 > nu_1^2=4`; the bound cannot be submultiplicative.
Therefore `kappa = sup_n nu_n^{1/n} >= sqrt(nu_2)` and a finite level gives only a
**lower** bound on `kappa`.  The wave-1 sentence "nu_2=11 gives kappa<=sqrt(11)<theta"
(and its companion "nu_2=12 gives kappa<=sqrt(12)<7/2") is invalid.

What would actually prove `Theta<theta` via this family is an **n-uniform upper bound**
`nu_n(C7) <= C (theta-eps)^n` for all n (or a genuinely submultiplicative comparison).
No such bound is known here.

## 2. Exact n=2 certificate (upper bound nu_2 <= 12)

The translation-invariant fitting matrix of C7^2 with symbol parameters
`(a,b,c,d)=(-3,5,-4,-4)`, i.e. `W[(i,j),(i+a,j+b)]` equal to
`a,b,c,d` for differences `±(1,0), ±(0,1), ±(1,1), ±(1,-1)` respectively and zero
elsewhere, gives a W with **exactly 12 nonnegative eigenvalues**.

- `checks/inertia_witness_exact.py` builds the integer matrix W, forms its integer
  characteristic polynomial, factors it over QQ and applies Sturm root counts to
  `(0,infinity)` and `(1,infinity)`.
- Result `checks/results/inertia_witness_exact.json`: charpoly degree 49,
  `num_factors=6`, `distinct_positive_roots_W=4`, `multiplicity_positive_roots_W=12`,
  `multiplicity_roots_M_ge_1=12`, endpoints `cp(0) != 0`, `cp(1) != 0`,
  `exact_certificate_ok=true`.
- This is an exact arithmetic (computer-assisted) certificate that `nu_2 <= 12`.
  A numerical eigen-decomposition agrees: 12 eigenvalues >=1, the 12th is 10.7899 and
  the 13th is 0.972853 (so the count is robust, with gap 0.027147 to 1 in M).

The lower bound `nu_2 >= alpha(C7^2)=10` is the exact recorded value `alpha(C7^2)=10`
plus the inertia bound.  Hence `10 <= nu_2 <= 12`.

## 3. Numerical search for 10 or 11

`checks/inertia_search.py` minimizes the k-th largest eigenvalue of W(x) over the 196
edge weights (L-BFGS-B, analytic eigenvector gradient, 150 random starts per k, run with
single-threaded BLAS) for k=10,11,12.  A negative lambda_k would exhibit a matrix with at
most k-1 nonnegative eigenvalues.  Results (`checks/results/inertia_search.json`):

| k | best lambda_k | # nonnegative at best | negative found? |
| ---: | ---: | ---: | :--- |
| 10 | 0.00165073452 | 23 | no |
| 11 | 0.00152636933 | 21 | no |
| 12 | 0.00094197419 | 21 | no |

This is **numerical evidence only** (not a certificate) that `nu_2=12` is the optimum
and that neither 10 nor 11 is achievable.  We do not claim a proof of `nu_2=12`; the
exact bracket remains `[10,12]`.  The optimization stalls at positive values close to
zero, consistent with a barrier but not proving one.

**Consequence if `nu_2=12` is confirmed:** supermultiplicativity gives
`kappa >= sqrt(12) = 3.4641 > theta = 3.3177`.  The asymptotic weighted-inertia bound
would then be above theta and could not prove `Theta<theta` at all.  The inertia route is
therefore only possibly relevant if `nu_2<=11`; the numerical evidence and the exact
witness point the other way.  (This is conditional on the unproved lower bound
`nu_2>=12`; it is not a theorem yet.)

## 4. Status table

| Claim | Status | Evidence | Independent check |
| :--- | :--- | :--- | :--- |
| inertia bound is supermultiplicative, so finite nu_2 is not an upper bound on kappa | proved (published literature theorem; quote in Gao–Gribling–Li arXiv:2107.02567) | §1; C5 `nu_1=2, nu_2=5 > 4` sanity check | independent check: the C5 inequality is arithmetic; the literature theorem is cited, not reproved here |
| `nu_2(C7^2) <= 12` (witness has exactly 12 nonnegative eigenvalues) | computer-assisted (exact arithmetic) | integer charpoly + Sturm, `checks/results/inertia_witness_exact.json` | exact Sturm count; numerical eig agrees with gap .02715 |
| `10 <= nu_2(C7^2)` | computer-assisted (record exact `alpha(C7^2)=10` + inertia bound) | record + `alpha<=n_{>=0}` | not replayed here |
| numerical evidence for `nu_2=12` (no k=10,11 negative found) | numerical (L-BFGS-B multistart) | `checks/results/inertia_search.json` | no independent replay |
| wave-1 "F04-C1 finite decider" | **refuted** | §1 and `CORRECTION_F04.md` | C5 counter-check; supermultiplicativity citation |
| no finite decider remains in the wave-1 portfolio; X12 is the only new formal object | synthesis assessment, not a theorem | wave-1 ledger + correction | — |

## 5. Files

- `CORRECTION_F04.md` — detailed correction of the wave-1 claim.
- `checks/inertia_witness_exact.py` and `results/inertia_witness_exact.json` — exact
  charpoly/Sturm certificate of the 12-eigenvalue witness (run on wick; needs sympy).
- `checks/inertia_search.py` and `results/inertia_search.json` — numerical multistart
  search for 10/11; run locally with numpy+scipy.
- The wave-1 primary messages remain in `wave1/`.

## 6. Next target (lead decision)

The correction removes the only "finite decider".  The next mathematical probe should be
the only new formal object left: the **X12 repaired four-point/flag cone** cluster.  Its
first test (n=2 type-constant feasibility) is already numerically theta-tight, so a
productive next step is an **exact re-certification** of that n=2 point and then, only
if it survives the exact check, the n=3 feasibility test.  This is a diagnostic object,
not a promised route; the corridor remains unchanged.  No new solver job is left running.
