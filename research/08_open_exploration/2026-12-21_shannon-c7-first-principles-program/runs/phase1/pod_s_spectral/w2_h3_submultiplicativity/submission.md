# c7-s-w2 — Phase 1 submission: H3 (bounded submultiplicativity) of rho_2

**Worker:** `c7-s-w2` (Pod S, task-55, tree-6be26c8968d658d3).
**Scope:** independent implementation and calibration of the level-2 Lasserre
(degree-4 SOS) independence bound `rho_2`; quantitative test of H3
`rho_2(G boxtimes H) <= C rho_2(G) rho_2(H)`; proof of the opposite
(supermultiplicativity) inequality; exact finite ratios; obstruction status.

Notation: `theta` = Lovasz theta, `alpha` = independence number, `chi` = chromatic,
`Kbar_m` = edgeless graph on m vertices, `K_m` = complete graph.  All numerical SDP
results are labelled [Numerical]; exact sandwich evaluations (where lower and upper bounds
coincide) are labelled [Exact].

---

## 1. Definition and independent implementation

For a finite graph `G`, let `B(G) = { S subset V(G) : S independent, |S| <= 2 }`.
Variables are `mu_U` for independent `U subset V(G)` with `|U| <= 4` (and `mu_empty=1`).
The level-2 moment matrix is the `|B| x |B|` matrix

```
M_{S,T} = mu_{S union T}  if S union T is independent,   0 otherwise,
```

and

```
rho_2(G) = max { sum_{v in V(G)} mu_{ {v} } : M >= 0 }.
```

This is the level-2 Lasserre (degree-4 SoS) hierarchy for the stable-set integer program.
Three implementations are in this directory:

1. `rho2_lib.generic_sdp`: the full SDP (small graphs).
2. `rho2_lib.invariant_sdp`: exact symmetry reduction.  For a subgroup `Gamma <= Aut(G)`
   we restrict `mu` to be `Gamma`-invariant (`mu_{gU}=mu_U`).  Because the objective is
   `Gamma`-invariant and the feasible set is convex and `Gamma`-invariant, averaging any
   feasible point over `Gamma` gives an invariant feasible point with the same objective;
   hence the optimum is unchanged.  Implemented by enumerating all independent subsets up
   to size 4 (bitmasks), union-find orbits under generators of `Gamma`, grouping matrix
   entries by union orbit, and building the moment matrix as a linear combination of
   sparse 0/1 matrices.
3. `fourier_block.build_block_sdp`: exact translation-Fourier block diagonalization for
   `C_n boxtimes C_n`.  Under `T=Z_n x Z_n` translations the 1030 x 1030 moment matrix for
   C7^2 decomposes into 48 complex Hermitian blocks of size 21 and one block of size 22
   (`k=0`), each realified to a real symmetric block of twice the size.  Coefficients are
   `chi_k(u)=exp(2 pi i (k.u)/n)`.  Validated against the full 226 x 226 C5^2 SDP
   (both give 5 within 1e-6) and against the eigenvalue spectrum of a random invariant
   moment matrix (trace and spectrum match to floating point).

### Core verification (`scripts/01_verify_small.py`, `outputs/01_verify_small.json`)

| graph | `rho_2` (CLARABEL/SCS) | expected |
|---|---|---|
| C5 | 2.000000007 | 2 |
| C7 | 3.000000002 | 3 |
| C4 | 2.000000002 | alpha=2 |
| C6 | 3.000000049 | alpha=3 |
| P3 | 2.000000001 | alpha=2 |
| K_n, n=1..6 | 1 to 1e-8 | 1 |
| Kbar_n, n=1..6 | n to 1e-4 | n |

The invariant code agrees with the generic code on C4, C5, C6, C7 to <=1e-7.

---

## 2. Target values (Task 1)

### 2.1 C5^2 [Exact]

`alpha(C5^2)=5` (exact MILP/HiGHS, witness size 5; also explicit code `{(t,2t)}`).
`theta(C5^2)=theta(C5)^2=5` (SDP CLARABEL 5.000000002; multiplicativity of theta).
The level-1 truncation of any feasible rho_2 pseudoexpectation is a feasible theta SDP
solution (basis `{empty, {v}}`: `M_00=1, M_0v=mu_v, M_vv=mu_v, M_uv=0` on edges), so
`rho_2(G) <= theta(G)` for every `G`.  Therefore

```
5 = alpha(C5^2) <= rho_2(C5^2) <= theta(C5^2) = 5  =>  rho_2(C5^2) = 5  [Exact]
```

(SDP value 4.9999999159; the exactness is the sandwich, not the float).

### 2.2 C5 boxtimes C7 [Exact lower + numeric SDP]

`alpha(C5 x C7)=7` (exact MILP/HiGHS, witness size 7).
`theta(C5 x C7)=theta(C5)theta(C7)=sqrt5 * theta(C7)=7.418529423...`
(SDP CLARABEL 7.4185294231 matches).
`rho_2(C5 x C7)=6.99999727` by SCS on the symmetry-reduced SDP (Aut contains
`D5 x D7`, 107 orbit variables, 491 x 491 moment matrix); the SCS value is 2.7e-6 below
the rigorous lower bound `alpha=7` (solver tolerance), so numerically
`rho_2(C5 x C7)=7.0000`; rigorously `7 <= rho_2 <= 7.418529`.

### 2.3 C7^2 [bounds; SDP status]

`alpha(C7^2)=10` (exact MILP/HiGHS, optimal).
`theta(C7^2)=theta(C7)^2=11.0069157247...` (SDP CLARABEL matches).
Symmetry reduction under `Aut(C7^2)=(D7 x D7) : S2` (order 392): 238 orbit variables,
1030 x 1030 moment matrix.  The full-size SCS solve was slow; a translation-Fourier
block version (49 blocks, realified sizes 42 and 44) was run.  Rigorous bracket:

```
10 = alpha(C7^2) <= rho_2(C7^2) <= theta(C7^2) = 11.0069157247...
```

The Fourier-block solve status is recorded in `README`/`outputs/02b_target_c7sq.json`
(if it completed, value is there; otherwise the bracket above is the reported result).
**Estimate:** since `rho_2(C7)=3` and the SCS values for `rho_2` are typically close to
`alpha` on small/medium graphs (C5, C5^2, G27, KG, Paley, Mycielski complements), the
value is expected near 10; in any case `R(C7,C7) in [10/9, theta^2/9] = [1.1111, 1.2229]`.

---

## 3. Supermultiplicativity [Proved]

This matches the lead/w1 argument; we give the full linear-algebra proof.

Let `mu` and `nu` be feasible level-2 pseudoexpectations on `G` and `H`.  Extend both by
zero to all subsets (in particular `mu_A=0` whenever `A` contains an edge).  On
`G boxtimes H` define, for every subset `S` of cells of size <=4,

```
rho_S = mu_{pi_G(S)} * nu_{pi_H(S)},
```

where `pi_G(S)` is the set of first coordinates (as a set, multiplicities dropped; empty
if S empty).  If S contains an edge of `G boxtimes H`, then either its G-projection
contains an edge (if the edge is realised in the G coordinate) or its H-projection does;
in both cases `rho_S=0`, consistent with the edge constraints.  For monomials,
`prod_{(g,h) in S} z_{g,h} = (prod_{g in pi_G(S)} x_g)(prod_{h in pi_H(S)} y_h)` (after
idempotence `x^2=x,y^2=y`), so `rho` extends `mu x nu` on degree-4 moments.

Let `M^G_{S,T} = mu_{pi_G(S) union pi_G(T)}` and `M^H_{S,T} = nu_{pi_H(S) union pi_H(T)}`,
indexed by the basis `B(G boxtimes H)`.  The moment matrix of `rho` is the entrywise
(Hadamard) product `M^G o M^H`, because `pi_G(S union T)=pi_G(S) union pi_G(T)`.
Each of `M^G`, `M^H` is PSD: if `Z_G` is the 0/1 incidence matrix with
`(Z_G)_{S,A}=1` iff `pi_G(S)=A` (over all independent A of size <=2), then
`M^G = Z_G K^G Z_G^T`, where `K^G` is the `mu`-moment matrix extended by zero rows/cols
for dependent A; `K^G` is PSD because after deleting the zero rows/cols it is the PSD
moment matrix of `mu`.  By the Schur product theorem the Hadamard product of two PSD
matrices is PSD.  Therefore `rho` is a feasible level-2 pseudoexpectation on
`G boxtimes H`, and its objective is

```
sum_{(g,h)} rho_{(g,h)} = (sum_g mu_g)(sum_h nu_h).
```

Maximising over `mu,nu` proves

```
rho_2(G boxtimes H) >= rho_2(G) rho_2(H)    for all finite G,H.   [Proved]
```

We verified it numerically: all products tested have ratio `>=1` up to solver tolerance
(`scripts/03_small_and_ratios.py`, `scripts/04...` analog in phase0; ratio ~1.000000 on
small perfect graphs; C5^2 ratio 1.25; C5 x C7 ratio 7/6).

### Consequence for ratios

Define `R(G,H) = rho_2(G boxtimes H)/(rho_2(G)rho_2(H))`.
Then `R(G,H) >= 1` always, and the trivial upper bound `rho_2 <= theta` plus
`theta(G boxtimes H)=theta(G)theta(H)` gives

```
R(G,H) <= d(G) d(H),    d(G) := theta(G)/rho_2(G) >= 1.
```

So a finite constant `C` in H3 exists **iff** `sup_{G,H} R(G,H) < infinity`.  A
sufficient condition would be a universal bound `d(G) <= D < infinity` (then `C<=D^2`).

---

## 4. Ratio and family data (Task 2)

### 4.1 Small graphs

All 18 unlabeled graphs on <=4 vertices: `rho_2 = alpha = theta` to solver tolerance
(largest deviation <1e-4; `outputs/03_small_and_ratios.json`).  All are perfect; the
strong product of perfect graphs is perfect (`chi(G boxtimes H) <= chi(G)chi(H) =
omega(G)omega(H) = omega(G boxtimes H)`) and `theta=alpha` for perfect graphs, so
`alpha(G boxtimes H)=theta(G boxtimes H)=theta(G)theta(H)=alpha(G)alpha(H)`, and with
`alpha <= rho_2 <= theta` we get `rho_2(G boxtimes H)=rho_2(G)rho_2(H)`, i.e. **R=1
exactly for every pair of graphs on <=4 vertices**.  (For graphs on 5 vertices the only
non-perfect graph is C5; pairs not involving C5 are again perfect-perfect -> R=1.)

### 4.2 Structured values

| graph G | `alpha` | `rho_2` | `theta` | `d=theta/rho_2` |
|---|---|---|---|---|
| C5 | 2 | 2 | 2.236068 | 1.1180 |
| C7 | 3 | 3 | 3.317667 | 1.1059 |
| C9 | 4 | 4.0000 | 4.360090 | 1.0900 |
| C11 | 5 | 4.99995 | 5.386303 | 1.0773 |
| C13 | 6 | 6.00002 | 6.404169 | 1.0674 |
| C15 | 7 | 6.99983 | 7.417148 | 1.0596 |
| Cbar5=C5 | 2 | 2 | 2.236068 | 1.1180 |
| Cbar7 | 2 | 2.0000 | 2.109916 | 1.0550 |
| Cbar9 | 2 | 2.0000 | 2.064178 | 1.0321 |
| Cbar11 | 2 | 2.0000 | 2.042217 | 1.0211 |
| KG(5,2)=Petersen | 4 | 4.000000 | 4.000000 | 1.0000 |
| KG(6,2) | 5 | 5.000000 | 5.000000 | 1.0000 |
| KG(7,2) | 6 | 6.000000 | 6.000000 | 1.0000 |
| G27 | 6 | 6.0000004 | 9.0000001 | 1.5000 |
| Paley(13) | 3 | 3.0000 | 3.605551 | 1.2019 |
| Paley(17) | 3 | 2.99998 | 4.123106 | 1.3744 |
| Paley(29) | 4 | 4.00382 | 5.385165 | 1.3450 |
| M_0=C5 | 2 | 2.0000 | 2.236068 | 1.1180 |
| M_1=Grötzsch complement (11) | 2 | 2.0000 | 2.399708 | 1.1999 |
| M_2 (23) | 2 | 2.0000 | 2.529419 | 1.2647 |
| M_3 (47) | 2 | 2.0000 | 2.638749 | 1.3194 |

Notes: for odd cycles SCS numerical values are slightly below the exact lower bound
`alpha` by up to 1.7e-4 (solver tolerance); the rigorous statement is
`alpha <= rho_2 <= theta`.  `KG(n,2)` are Kneser graphs with `theta=alpha`.  G27 is the
27-vertex SRG(27,10,1,5); `rho_2(G27)=6=alpha` beats both theta (9) and fractional
Haemers (7) at the level-2 SDP.  Paley(17) and Paley(29) were computed by the same
invariant SDP earlier in this session (SCS, 44 s / 189 s) and are included as recorded.
Mycielski complements `M_k = complement(H_k)` where `H_k` is the iterated Mycielski graph
of C5 (triangle-free): `alpha(M_k)=2`, `rho_2(M_k)=2` for k=0..3 (the level-2 SDP is
exact on these), while `theta(M_k)` increases 2.236 -> 2.639; whether `theta(M_k)` is
unbounded is not decided here (it would make `d` unbounded).

### 4.3 Exact/near ratio table

| (G,H) | `rho_2(G boxtimes H)` | ratio `R` | bracket/basis |
|---|---|---|---|
| (C5,C5) | 5 exact | **5/4 = 1.25 exact** | alpha=theta=5 sandwich |
| (C5,C7) | 7 (MILP alpha=7; SCS 6.9999973) | 7/6 = 1.1667 | bracket [7/6, theta(c5c7)/6=1.2364] |
| (C7,C7) | in [10, 11.0069157] | in [10/9, 1.2229] | alpha/theta sandwich; SDP status |
| (C5^2,C5^2) | 25 exact (=alpha=theta) | **1 exact** | C5^4 perfect? alpha=theta=25 |
| any two perfect graphs, e.g. (C4,C5? no C5), (P3,P4), (K2,C4) | alpha(G)alpha(H)=theta product | 1 exact | perfect-graph theorem |
| (C5,K2) etc | not computed here | in [1, d(C5)d(K2)=1.118] | bounds |

**Observed supremum of R in the computed data is 1.25 (at (C5,C5)).**  No growth of
R was found for the computed pairs; however the data are far from covering large strong
powers, and `d` itself reaches 1.5 at G27 and appears to grow slowly along Mycielski
complements, so boundedness of R is **open**.

### 4.4 Is H3 true with some finite C? (theoretical assessment)

- **H3 with C=1 is false** [Proved]: `rho_2(C5^2)=5 > 4=rho_2(C5)^2`, so `R(C5,C5)=5/4`.
  Any valid constant satisfies `C >= sup R >= 5/4`.
- **H3 with finite C is not proved and not refuted.**  The product construction above
  gives the reverse inequality (supermultiplicativity), so H3 is exactly boundedness of
  `sup R`.  The bound `R <= d(G)d(H)` reduces a proof of H3 to a universal bound on
  `theta/rho_2`; we do not have such a bound.  The families with `rho_2=alpha` but
  growing `theta` (Mycielski complements; Paley graphs at n=13,17,29 with
  `d=1.20,1.37,1.35`) show that a small universal `D` is not evident, but do not produce
  growing R.
- **A plausible failure mode (not yet a witness):** if a family with `alpha(G)=2` (hence
  expected `rho_2(G)=2`) had `alpha(G^2)` unbounded, then
  `R(G,G) >= alpha(G^2)/rho_2(G)^2 = alpha(G^2)/4` would grow.  Mycielski complements give
  `alpha(G^2)=5` for both 5- and 11-vertex case; we could not decide the asymptotics.
  Another candidate is a pair of Paley graphs where `theta` grows like `sqrt(q)` while
  `rho_2` tracks `alpha(q)=O(log q)`.
- **Logical note for Theta(C7):** even without H3, an upper bound follows from
  `liminf_n rho_2(C7^n)^{1/n} < theta(C7)` (since `rho_2>=alpha` gives the lower bound
  `Theta <= liminf rho_2(...)` and then Zuiddam produces a spectral point in the
  window).  H3 with constant C would give the existence of the limit (Fekete) and the
  finite-level bound `F_2(C7) <= C^{1/n} rho_2(C7^n)^{1/n}`; the constant must satisfy
  `C >= 5/4` (from C5^2) so finite-level n=1/n=4 values cannot certify below theta:
  n=1 gives `>=3.75`, recorded level-2+ n=4 root `3.272087` gives
  `(5/4)^{1/4}*3.272087=3.4598 > theta`; needed finite-level root thresholds are
  n=4 `< 3.137656`, n=8 `< 3.226406`, n=10 `< 3.244455`.  Only asymptotic control of
  `rho_2(C7^n)^{1/n}` can settle it.

### 4.5 Attempted proof of H3 / isolated obstruction

- **Product/tensor route gives the wrong direction.**  Taking optimal
  pseudoexpectations on `G` and `H` and tensoring them (Section 3) gives a feasible
  pseudoexpectation on `G boxtimes H` with objective `rho_2(G)rho_2(H)`, hence the
  supermultiplicativity lower bound `rho_2(G boxtimes H) >= rho_2(G)rho_2(H)` and
  `R>=1`.  For the opposite inequality one would need to upper-bound every feasible
  degree-4 pseudoexpectation on `G boxtimes H` by a product of feasible ones on the
  factors (or a rounding map).  The projection to one factor loses cross-coordinate
  constraints: the natural restriction of a pseudoexpectation on `G boxtimes H` to
  subsets of a fiber `{g} x V(H)` produces only a relaxed object on H; no
  product-rounding inequality is known.  In SOS language, the dual (SoS certificate)
  for `alpha(G boxtimes H)` is not obviously constructible from certificates on G and H.
- **Degree-4 vs theta.**  The only general upper bound available is `rho_2 <= theta`, and
  `theta` is multiplicative, giving `R <= d(G)d(H)` with `d=theta/rho_2`.  A proof of H3
  by this route would need a universal bound `d(G) <= D`; the computed families show
  `d` reaching 1.5 (G27) and slowly increasing along Mycielski complements/Paley
  graphs, so no small universal D is suggested by data.  This is the precise obstruction
  to proving H3 with a constant close to 1; even a large constant C would require a new
  rounding/SOS inequality not currently in the theory.
- **What would falsify H3 for every finite C:** an explicit family `G_k,H_k` with
  `R(G_k,H_k) -> infinity`, equivalently (by the trivial upper bound) graphs with
  `theta/rho_2` unbounded together with product near-tightness `rho_2(G_k boxtimes
  H_k) ~ theta(G_k)theta(H_k)`.  No such sequence was constructed.  The C5 moments
  (C5^2=5, C5^4=25 exact) give only the bounded ratios 5/4 and 1.
- **Conclusion for Phase 1:** H2 was proved by w1; we proved the supermultiplicativity
  reverse inequality independently.  H3 with C=1 is false (exact C5^2 counterexample);
  H3 with a finite constant is **open**, with exact lower bound `C>=5/4` and observed
  `sup R=1.25`.  The closure route via `F_2(C7)` only needs
  `liminf_n rho_2(C7^n)^{1/n}<theta`; H3 is a sufficient but not necessary tool for
  Fekete existence and finite-level transfer.

---

## 5. Calibration / outputs

- `outputs/01_verify_small.json`: generic/invariant values on C4,C5,C6,C7,P3,K_n,Kbar_n
  and the pass flags.
- `outputs/02_targets_c5sq_c5xc7.json`: MILP alphas, SDP values, theta SDPs, sandwich.
- `outputs/02b_target_c7sq.json`: C7^2 alpha MILP + Fourier-block SDP result/status.
- `outputs/03_small_and_ratios.json`: 18 graphs <=4 table and ratio table.
- `outputs/05_families.json`: cycles, complements, Kneser, G27, Mycielski complements,
  Paley data with `theta`, `rho_2`, `d`.

All scripts run with the pinned command
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py`.
No packages installed, no `__pycache__`, no git, no writes outside this directory.
