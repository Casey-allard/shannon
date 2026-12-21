# c7-l-w1 — Recursive row-dependent substitution algebra (Pod L)

**Objective.** Decide whether the row-dependent substitution mechanism of
Abdul-Hadi (Sections 2–5) can be iterated into an all-`n` family whose rate
approaches `theta(C7)`, or whether it has a strict rate ceiling. Everything
below is read-only analysis of the extracted text `scratch/rowdep.txt`; the
ancillary certificate files were not supplied, so reported integers
`J_k, Q_k, J'_k, Q'_k` are used as **external data**, not independently
re-certified.

**Ground facts.** `theta = 7cos(pi/7)/(1+cos(pi/7)) = 3.317667207394096`;
reported code `M^{1/700} = rM = 3.258840854198368`; certified corridor
`3.2588407547461085 <= Theta <= theta`.

## 1. The mechanism as an operator on separation profiles

A **profile** at length `L` is `P=(S, s, _|_)`: finite block names `S`, sizes
`s:S->N+`, and a symmetric certified-separation relation `_|_` on `S`
(`B _|_ C` means no `x in B`, `y in C` have all coordinate differences in
`{0,±1}`, including equality). A **row** over `P` of arity `k` is
`r=(i_1,...,i_k) in S^k`; its product set has size `prod_j s(i_j)`. For a
union of rows `R`, independence follows from the same two elementary facts
as Lemma 2.1 of the paper:

* `W(R) = sum_{r in R} prod_j s(r_j)` (equation (2)); and
* two distinct rows are separated iff some coordinate pair is certified
  separated; if every pair of rows is separated in some coordinate and each
  block is a code, the union is a code.

**Substitution operator `T`.** Given a profile `P` and a finite row set `R`
with a pairwise-separation certificate, `T(P,R)` returns the profile whose
types are unions of rows (weights are the above polynomials) at length
`L' = k L` (or `sum_j L_j` if row positions have different lengths). This
is exactly formula (2) plus Lemma 2.1 and the recursive separation test of
Lemma 4.1: (i) seed neighbourhood tests and empty-set separation; (ii) the
four directed comparisons `U_k _|_ I_k, I'_k, E_k`, `U'_k _|_ I'_k, E_k`,
`R_k _|_ E_k` (Lemma 3.2) and "outside separates from ordinary `N`";
(iii) aligned-block pairwise separation of unions. **Lemma 5.1** is the local
exchange identity inside one level: partitioning a row's complement by the
first failed condition gives the change in `J_k` as
`(|R| - |D0|) * prod_{i != j} |G_i|`; it is a conditional row replacement,
not a new type of recursion.

## 2. Closure/min-cut optimization and the exact price `lambda`

Sections 5.1–5.3 choose, at every occurrence `v`, one of three option levels:
0 = `(I_k,U_k)`, 1 = `(I'_k,U'_k)` (primed code), 2 = `(E_k,R_k)` (the
canonical parity pair of `X^k`, sizes (5)). The separation array in Section
5.2 is exactly: **outside level `a` separates from inside level `b` iff
`a <= b`.** Hence every implication arc `u -> v` (outside occurrence to
inside occurrence, from the unique-separating-block descent of Section 5.1)
imposes `level(u) <= level(v)`. Maximizing the linearized size change over
such isotonic labellings is the maximum-weight closure problem; by
Picard–Queyranne it equals `(sum positive weights) - (min s-t cut)`. The
paper solves one cut per level increment (Sections 5.2–5.3). We verified the
closure/min-cut equivalence on 40 random small instances by brute force and
Edmonds–Karp + checked the gain identity (7) exactly
(`outputs/mincut_closure.txt`).

**Price derivation.** Let `a = dM/dI` (inside contexts, `= y`, the sum of
`c_v` over inside occurrences) and `b = dM/dU` (outside contexts `= x`).
For an alternative `(J',Q')` put `dJ=J'-J`, `dQ=Q'-Q` (with `dJ<0<dQ`).
Then

    dM = a*dJ + (b-a)*dQ = (b-a) * (dQ + lambda*dJ),   lambda := a/(b-a) = y/(x-y).

Equivalently the group change (7) is `x*dQ + y*(dJ-dQ) = (x-y)*dQ + y*dJ`.
For one alternative the **break-even price** is
`lambda_alt = dQ/(-dJ) = (|R_k|-Q_k)/(J_k-367^k)` for the `(E_k,R_k)` switch;
the exchange is profitable iff `lambda_place < lambda_alt`, i.e.
`x/y > 1 + 1/lambda_alt`.

Exact checks from the reported numbers:

| k | switch `lambda_k=(|R_k|-Q_k)/(J_k-367^k)` | paper | primed `lambda'=-dQ/dJ` | profitable at `lambda*=15.575061` |
|---|---|---|---|---|
| 3 | 18.874600933 | 18.874601 | 22.937500 | switch yes, prime yes |
| 4 | 15.878019254 | 15.878019 | 18.939556729 | switch yes, prime yes |
| 5 | 13.653242003 | 13.653242 | 15.938197408 | switch no, prime yes |
| 6 | 11.988526214 | 11.988526 | 13.636883972 | no, no |

The paper's placement price `lambda*=15.575061` is the value at which its
width-5 repeat (`dJ=+786432`, `dQ=-10813440`, cost/gain `=55/4=13.75`) has
positive first-order change: `dQ + lambda* dJ = 1,435,286.372352 > 0`.
The switch prices reproduce the paper's four printed values to `5e-7`.

## 3. Ordinary (seed) algebra and the transfer-operator view

For ordinary tuples, Lemma 2.2 gives exactly
`|N| = |E_k| = (367^k+277^k)/2`, `|A|+|D| = |R_k| = (367^k-277^k)/2`.
The 7-letter binary table is the quadratic map `F` with
`N' = N1N2+U1U2`, `U' = U1N2+N1U2` (`U=A+D`), `A'=D'=N U` after one step,
`H'=V'=N(H+V)`, `O'=2NO`,
`B' = B1B2 + H1D2+V1A2+D1V2+A1H2` (balanced/flip-symmetric case).
Writing normalized sizes as `x/367^k`, all letters except `B` stay
`O(1) * 367^k`; `B` obeys `c_{k1+k2} = c_{k1}c_{k2} + D`, with
`D <= 4/45` for all trees, and `D -> 4/45` for balanced doubling. Hence
`B` is **super-367^k**:

* balanced doubling: `c_{t+1}=c_t^2+4/45` asymptotically, giving
  `rate_B = exp((ln367 + 0.0011686799)/5) = 3.2586275362831`;
* universal monotone bound `c_{t+1} <= c_t^2+4/45`, `c_0=359/367`:
  `rate_B <= 3.292350390535855 < theta`;
* exact componentwise DP over all ordinary tuples (seed + flip, widths
  `5k, k<=35`): max block rate `<= 3.2613769998951416` (attained upper bound
  at `k=35`, letter B). `N,A,D,O,H,V` rates equal `367^{1/5}=3.257865966784`.

**Transfer operator.** For a typed substitution grammar
`R_a subset A^k`, `F_a(x)=sum_r prod_j x_{r_j}`, `L_t=k^t L0`, the rate map
is `u_a^(t+1) = (1/(kL_t)) log sum_r exp(L_t sum_j u^(t)_{r_j})`; the
nonlinear Perron (spectral) radius `rho(F)=lim_t ||F^t(x)||^{1/k^t}` gives
rate `rho(F)^{1/L0}`. The naive max-plus iteration is NOT valid here
(non-primitive: B,N have self-sustaining rows and freeze at seed log-sizes);
the exact integer iteration confirms `B` dominates at rate
`3.258627536` (`outputs/tropical_perron.txt`, `outputs/ordinary_B_rate.txt`).

## 4. Row-budget theorem and rigorous ceilings (the main result)

**Lemma (row budget).** Let `C` be a union of at most `N` product rows of
total length `L`, all block sizes `<= rho_0^{len}` (i.e. every block rate
`<= rho_0`). Then `|C| <= N rho_0^L`, so `|C|^{1/L} <= rho_0 N^{1/L}`.
Consequently, for a degree-`k` self-similar grammar with at most `M` rows per
level and base length `L0`:

    R_{t+1} <= R_t * M^{1/(k^{t+1} L0)}  =>  limsup R_t <= R_0 * M^{1/(L0 (k-1))}.

**Single-level ceiling for the paper layout (`L=700`, `N=22001`).**
`mu = ln(22001)/700 = 0.014284061694`; `N^{1/700}=1.014386566383`.
The threshold block rate for reaching `theta` at this layout is
`rho_theta = theta e^{-mu} = 3.270614297688`.

* using the largest reported side code (`J_9`, rate `rho_side=3.258588288071`):
  `rate <= rho_side N^{1/700} = 3.305468184792 < theta` (gap `0.012199`);
* using the rigorous ordinary-tuple DP bound for widths `<=175`
  (`3.261376999895`): `rate <= 3.308297016604 < theta` (gap `0.009370`);
* even a generous block rate `rho_theta` is the exact finite check needed
  for arbitrary mixed token entries: it suffices to certify all top-level
  tokens of the 264-node grammar have rate `<= 3.270614297688`. Both
  certified block families lie below this threshold; the mixed-token
  verification itself needs the ancillary `nodes/representations` table
  (not supplied) — this is a finite, checkable gap, not a conceptual one.

**Iterated scaled layout (a self-similar tower).** Scaling the 10-position
layout from base length `L0=5` to `L=700` uses `k=140` base blocks per
output row (`700=140*5`). With at most `N=22001` rows per level:

* from the seed rate `R0=367^{1/5}=3.257865966784`:
  `limsup R_t <= R0 * 22001^{1/695} = 3.305075093874 < theta`;
* from the paper's actual level-1 rate `rM=3.258840854198`:
  `limsup R_t <= rM * 22001^{1/97300} = 3.259175759779 < theta`.

So **no fixed-layout substitution tower (22001 rows per level, 140x length
scale) reaches theta**; the row-multiplicity gain at scale `t` is diluted by
`1/140^t` in the exponent.

**Row-multiplicity price needed to reach theta.** Required log budget from
the seed is `ln(theta/R0)=0.018189518`; the paper's level contributes
`mu=0.014284062`, and the infinite fixed-M tail only
`ln(N)/97300=0.000102763`; total `0.014386825`, shortfall `0.003802693`.
Equivalent row thresholds: `N >= (theta/rho_side)^700 = 289954` (single
level, 13.2x actual), `N >= (theta/R0)^695 = 309191` (iterated from seed),
or `N >= exp(1740.73)` at every level after the paper code — impossible for
a fixed finite grammar. A positive result therefore needs a self-similar
tower whose total row-budget
`sum_t ln(M_t)/L_{t+1} >= ln(theta/R_base)=0.0178903`, i.e. an **exponential
number of pairwise-separated rows** per level (`>= exp(0.01789 L)`), which is
precisely a strong-power independent-set construction of rate near `theta`
— circular. This is the precise missing lemma / obstruction.

## 5. Evidence (all runnable, standard library, `python3 -B -W error`)

* `scripts/algebra_check.py` -> `outputs/algebra_check.txt` — parity sizes,
  ordinary algebra k=1..16, price table, ceiling numbers.
* `scripts/mincut_closure.py` -> `outputs/mincut_closure.txt` — 40/40
  brute-force vs max-flow closure checks; identity (7); exact lambda values.
* `scripts/rate_ceiling.py` -> `outputs/rate_ceiling.txt` — all budget /
  ceiling / threshold numbers quoted above.
* `scripts/ordinary_B_rate.py` -> `outputs/ordinary_B_rate.txt` — balanced
  B recurrence, limit `3.2586275362831`, universal bound `3.2923503905359`.
* `scripts/ordinary_width_bound.py` -> `outputs/ordinary_width_bound.txt` —
  exact DP upper bound `3.2613769998951` for widths `k<=35`.
* `scripts/tropical_perron.py` -> `outputs/tropical_perron.txt` — transfer
  map / nonlinear Perron vs naive max-plus diagnostic.
* `scripts/explore_basic.py` — initial numeric exploration.

## 6. Status

**No positive all-n rate result; a rigorous strict rate ceiling is proved
for the fixed-row-budget / fixed-layout iteration classes above, plus exact
price algebra and exact small-k checks.** The finite `J_k,Q_k` numbers and
the separation certificate are external (not re-verified here). The one
outstanding finite verification for the strongest single-level statement is
the mixed-token block-rate DP against `rho_theta=3.270614297688` (needs the
ancillary node/representation tables). The conceptual blocker for any
positive recursion is the row-budget inequality: exponential row growth is
necessary and is equivalent to a Shannon-capacity-strength independent set.
