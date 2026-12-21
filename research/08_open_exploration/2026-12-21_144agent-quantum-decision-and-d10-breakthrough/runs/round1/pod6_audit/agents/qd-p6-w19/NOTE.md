# From a Float CLARABEL Dual to an Exact Rational Farkas / PSD Certificate

**Technical design note and executable toy prototype**

- Campaign: `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
- Pod 6 (independent adversarial auditor), worker `qd-p6-w19`
- Round 1, write scope: `runs/round1/pod6_audit/agents/qd-p6-w19/` only
- Status: **design + validated toy prototype**; **no NPA degree-4 m=11
  certificate is claimed here**. All exact checks are over
  `fractions.Fraction`; numpy eigenvalues appear only as diagnostics.

Deliverables in this directory:

| file | purpose |
|---|---|
| `NOTE.md` | this design note |
| `rational_farkas_proto.py` | exact rational LDL^T verifier, certificate model, symmetry-reduced toy, interval alternative, CLARABEL toy solves, deterministic `--selftest`, `--demo`, `--verify` |
| `test_rational_farkas_proto.py` | thin pytest-compatible/standalone wrapper around `--selftest` |
| `captured/demo_output.txt` | full captured stdout of the toy demo |
| `captured/demo_summary.json` | structured demo results |
| `captured/toy_full_certificate.json` | self-contained exact Farkas certificate (3x3 toy) |
| `captured/toy_reduced_certificate.json` | symmetry-reduced exact Farkas certificate (R 2x2 + a 1x1) |
| `captured/toy_strictified_certificate.json` | exact certificate obtained by strictification + fixed-denominator rounding |
| `captured/toy_tampered_certificate.json` | intentionally broken certificate, rejected by verifier |
| `captured/selftest_output.txt` | 33/33 exact self-tests |
| `captured/verify_*.txt` | verifier CLI outputs on the four JSON certificates |
| `submission.json` | evidence contract, hashes, honest status |

Reproduce (pinned interpreter, no bytecode, no GPU):

```bash
cd runs/round1/pod6_audit/agents/qd-p6-w19
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  rational_farkas_proto.py --selftest
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  rational_farkas_proto.py --demo --outdir captured
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  rational_farkas_proto.py --verify captured/toy_full_certificate.json
```

Environment used: Python 3.15.0, numpy 2.5.4, cvxpy 1.9.4, clarabel 0.11.1.
`sympy` is not installed and is not used.

---

## 1. Executive summary

1. A CLARABEL/CVXPY float dual is a **search heuristic**, never a proof. The
   proof object is a tuple of exact rational multipliers `(y, z)` (or a
   rational PSD factor `S = L D L^T`) together with exact rational primal data
   `(A, b, C)` and an exact identity.
2. The clean certificate semantics for a block-PSD primal SDP

   \[
   \max_X \langle C, X\rangle \quad\text{s.t.}\quad
   \langle A_i,X\rangle=b_i,\quad \langle B_j,X\rangle\le c_j,\quad X_k\succeq0
   \]

   is: rational `y` (free), rational `z >= 0`, exact blocks
   \[
   S_k=\sum_i y_i A_i[k]+\sum_j z_j B_j[k]-C[k]\succeq0,
   \qquad
   \beta=\sum_i y_i b_i+\sum_j z_j c_j .
   \]
   Weak duality gives `max <C,X> <= beta`. If `C=0` and `beta<0`, the primal
   is infeasible (Farkas). If a threshold `tau` is given and `beta<tau`, the
   primal optimum is strictly below `tau`. Adding the row `-<C,X> <= -tau`
   with multiplier 1 turns the objective gap into a literal Farkas
   contradiction with `beta' = beta - tau < 0`.
3. Positivity of every rational `S_k` is decided exactly by rational
   diagonal-pivot `LDL^T`: all pivots `>= 0`, and any zero pivot must have a
   zero remaining row/column. This yields a checkable factor
   `S_k = L_k D_k L_k^T` with `D_k` diagonal and non-negative rational
   entries. No float eigenvalue, tolerance, or square root is involved.
4. The hard part is not the final check but **finding a rational dual point on
   the PSD side**. Optimal duals are usually boundary points with zero
   eigenvalues. Rounding their coordinates independently can break the exact
   nullspace and produce tiny negative eigenvalues, so a rounded point can be
   rejected even at very large denominator; conversely a coarser denominator
   may happen to land inside the PSD cone (we observe non-monotonicity in the
   toy). Two robust cures are implemented and demonstrated:
   - **strictification**: solve an auxiliary max-margin SDP (maximise `mu`
     subject to `S - mu I >= 0`, `z>=0`, `beta <= -gamma`). If `mu>0`, a
     rounding-error bound gives a denominator scale that provably remains
     PSD; the exact checker still decides;
   - **rational face reconstruction**: identify the active rational nullspace
     of the singular slack and solve the resulting linear conditions
     `S(y,z) v = 0` over Q. Any rational feasible dual point with `beta<0`
     (or `beta<tau`) works; it need not be the solver's exact optimum.
5. Symmetry reduction must be exact and reversible. We demonstrate a rational
   reduction of the 3x3 toy under swapping coordinates 1 and 2 into a 2x2
   block `R` and a 1x1 antisymmetric block `a`, with explicit rational primal
   and dual reconstruction maps, exact `beta` identity, exact slack identity,
   and SHA-256 hashes of both the full and reduced data. The antisymmetric
   block is essential: dropping it changes the maximum from `1` to unbounded.
6. Interval arithmetic with exact rational endpoints is a rigorous alternative
   when a strict positive margin is available. It certifies the strictified
   toy for entry radii `<= 1/10000` but cannot certify the singular face
   certificate at any nonzero radius, illustrating its main limitation:
   intervals prove strict positivity, not singular PSD membership.

---

## 2. Mathematical setup, signs, and duality

### 2.1 Primal and dual

Let `X = (X_1,...,X_K)` be a tuple of real symmetric matrices, `X_k` of size
`n_k`. Inner products are `tr(A X)`. The primal problem is

\[
\begin{aligned}
\max_{X}\quad & \langle C, X\rangle \\
\text{s.t.}\quad & \langle A_i, X\rangle = b_i &&(i\in I_{\rm eq}),\\
& \langle B_j, X\rangle \le c_j &&(j\in I_{\rm in}),\\
& X_k \succeq 0 &&(k=1,\dots,K).
\end{aligned}
\tag{P}
\]

The dual variables are `y_i` free, `z_j >= 0`. Define the exact slack blocks
and dual objective

\[
S_k(y,z) = \sum_{i\in I_{\rm eq}} y_i A_i[k]
          + \sum_{j\in I_{\rm in}} z_j B_j[k] - C[k],
\qquad
\beta(y,z) = \sum_{i\in I_{\rm eq}} y_i b_i
             + \sum_{j\in I_{\rm in}} z_j c_j.
\tag{D}
\]

**Weak duality.** For any primal-feasible `X` and any `y` free, `z>=0` with
`S_k(y,z) >= 0` for all `k`,

\[
\begin{aligned}
\langle C,X\rangle
&= \sum_i y_i \langle A_i,X\rangle
 + \sum_j z_j \langle B_j,X\rangle
 - \sum_k \langle S_k,X_k\rangle \\
&\le \sum_i y_i b_i + \sum_j z_j c_j - 0
 = \beta(y,z).
\end{aligned}
\tag{WD}
\]

Because `X_k >= 0`, `S_k >= 0` gives `tr(S_k X_k) >= 0`; because `z_j >=0`
and `B_j(X) <= c_j`, `z_j B_j(X) <= z_j c_j`. The primal could also have
`C=0` (pure feasibility).

### 2.2 Two certificate modes

- **Farkas infeasibility certificate.** `C=0`, `S_k>=0`, `z>=0`, and
  `beta<0`. Then (WD) says `0 <= beta < 0`, a contradiction. Exact rational
  negativity is enough; no quantitative lower bound on `|beta|` is needed,
  though a larger exact margin is more resistant to accidental scaling
  errors and gives a cleaner human-readable witness.
- **Strict dual objective gap.** `S_k>=0`, `z>=0`, and `beta < tau` for an
  exact rational threshold `tau`. Then every feasible primal point has
  objective `< tau`. For NPA m=11 exclusion at level 4, `tau=11` and the
  rational gap `tau-beta > 0` is the exact analogue of the legacy verifier's
  `margin >= 1e-6` check, except it is now a rational inequality checked by
  exact subtraction rather than a float tolerance.
- **Equivalence of the two modes.** Testing feasibility of (P) together with
  the additional inequality `-<C,X> <= -tau` gives a Farkas certificate
  `(y, z, z_new=1)` with
  `beta_new = beta - tau < 0` and the same slack blocks `S_k` (the new
  inequality contributes `1*(-C[k])`, which is already the `-C[k]` in `S`).
  This is exactly how Toy A is converted from a dual bound `max M12 <= 1` to
  a Farkas contradiction for the threshold `M12 >= 101/100`.

### 2.3 What maps to the m=11 NPA problem

For Pod 1's NPA degree-4 model, the variables are entries of a moment matrix
and localizer blocks, all PSD; the equations include the normalization
`M[1,1]=1`, moment/localizer consistency rows, clique localizer rows, and the
sum-rule rows. There are two legitimate certificate targets:

1. **Direct feasibility of m=11.** Let (P) be the affine PSD slice for the
   symmetry-reduced m=11 feasibility system (`C=0`). A rational Farkas point
   with `S_k>=0`, `z>=0`, `beta<0` proves the slice is empty. (If inequalities
   are used, `z>=0` is required; if represented as two-sided equalities,
   handle both directions with free multipliers, or use inequality rows and
   the sign checker.)
2. **Relaxation upper bound `theta_4 < 11`.** Maximize the NPA objective
   (typically the sum of probabilities / the Lovasz-type functional whose
   every m=11 POVM makes it `>= 11` or whose optimum is `alpha*_4`). A
   rational dual bound `beta < 11` gives an exact positive gap `11-beta`.
   The semantics theorem ("every m=11 POVM is feasible with objective >= 11")
   must be part of the claim, not just the algebra.

The exact certificate is independent of how the solver reached it. CLARABEL
returns approximate primal and dual vertices; Pod 1/Pod 6 must **recompute**
`S_k` and `beta` from exact rational data and exact rational `(y,z)`.

### 2.4 Solver sign conventions and extraction pitfalls

- With CVXPY `cp.Maximize(<C,X>)`, `constraint.dual_value` for an equality
  constraint was verified on the toy to be `y` in the sense above: in Toy A
  the equality duals for `M11=1`, `M22=1` are `+1/2`, giving
  `S = +1/2 E11 + 1/2 E22 - E12^sym`, which is PSD. For `cp.Minimize`, the
  sign convention may differ; never assume, always check (WD) symbolically
  and numerically before trusting a sign.
- CVXPY's PSD constraint `M >> 0` returns a matrix dual whose value is the
  slack `S` itself in the toy (not a separate `y` vector). For inequalities
  `expr <= rhs`, the CVXPY dual variable is `z>=0` and contributes
  `z*(expr-rhs)` to the dual slack only if the sign convention is checked.
- CVXPY's canonicalization of a symmetric variable stores only the upper
  triangle internally, with `sqrt(2)` scaling for off-diagonal entries in
  its internal SDP cone. Extracting `dual_value` back into a full symmetric
  matrix is safe, but reconstructing from raw internal cone vectors is not
  unless the `sqrt(2)` convention is undone. For the rational certificate
  always rebuild full symmetric matrices and exact `S_k` from `(y,z)` and
  the exact problem data.
- CLARABEL internal data may be scaled/unscaled. `prob.value` and solver
  dual objective are floats in the solver's scaled problem; the exact
  `beta` must be computed from the rational `(y,z)` and rational `(b,c)`.
- Never trust `status` alone. Check `optimal`/`almost optimal`, but treat any
  non-decisive status as a failure to locate a certificate, not as a claim.
  Record solver name, version, tolerances, iteration count, raw float duals,
  and file/JSON hashes for provenance.

---

## 3. Pipeline: float dual -> exact rational certificate

### Step 0. Export exact problem data and hash it

Generate `A_i[k]`, `B_j[k]`, `C[k]`, `b_i`, `c_j` as integers or rationals
(`Fraction`/`(num,den)`), not as float64. All zeros, all blocks (including
blocks that are identically zero), and all rows (including zero rows and
redundant rows) must be present for the reconstruction/hash contract. The
legacy Pod-4 blockers (552 missing zero rows, 23 redundant inequalities,
749,500 vs 269,877 true nnz) are exactly the kind of bookkeeping error that
an exact full-system hash + reconstruction map exposes. Canonicalize the
sparse representation (sorted `(row,col,num,den)` tuples, sorted row ids) and
store both the full and reduced hashes (Section 6).

### Step 1. Solve with CLARABEL and extract a float dual

Use high-accuracy tolerances (the prototype uses
`tol_gap_abs=tol_gap_rel=tol_feas=1e-12`, `max_iter=500`; the toy converges in
7--8 iterations at <1 ms). Extract the equality duals `y_float`, inequality
duals `z_float`, and, for diagnostics, the solver's PSD dual slack blocks
`S_float`. Also extract primal values and residuals. Do **not** copy
`prob.value` into the certificate. Record all raw floats (e.g. exact
`float.hex()` or decimal repr) in provenance.

### Step 2. Exact dyadic check of the raw float dual

Every finite float64 is an exact binary rational. Convert the raw
`y_float,z_float` to `Fraction(float(v))`, rebuild `S_k` exactly from the
rational problem data, and run exact LDL^T. If it passes and `beta` has the
right strict sign, **that is already a valid rational certificate**; no
further rationalization is needed. In practice interior-point duals often
have tiny negative eigenvalues of order `1e-9` to `1e-12` (or satisfy the
PSD cone only up to solver tolerance), and this direct check fails. If it
fails, do not "fix" it by adding a float tolerance: either rationalize to a
genuinely PSD rational point or use the interval route (Section 7).

### Step 3. Rationalization / repair methods

#### 3.1 Fixed-denominator rounding (with a rigorous error bound when strictly feasible)

For a chosen positive integer `D`,

\[
\tilde y_i = \operatorname{round}(D\,y_i^{\rm float})/D,\qquad
\tilde z_j = \operatorname{round}(D\,z_j^{\rm float})/D,
\]

where rounding is done on the exact binary rational (not in float). If the
float point is strictly feasible with `S_float >= mu I` (`mu>0`) and
`beta_float <= -gamma` (`gamma>0`), then a sufficient condition for the
rounded point to remain PSD and Farkas-negative is

\[
\sum_i |\delta_i|\,\|A_i[k]\|_2
 + \sum_j |\eta_j|\,\|B_j[k]\|_2 < \mu
\quad\text{for all }k,
\qquad
\sum_i |\delta_i|\,|b_i|+\sum_j|\eta_j|\,|c_j| < \gamma,
\tag{RB}
\]

where `|\delta_i| <= 1/(2D)`, `|\eta_j| <= 1/(2D)`. Equivalently a safe
denominator is roughly
`D >= (sum ||A_i[k]|| + sum ||B_j[k]||) / (2 mu)` (and similarly for the
objective margin), using spectral/Frobenius norms of exact data. The
inequality (RB) is only a guide for choosing `D`; the **exact** LDL^T and
exact `beta` check are still mandatory and are what make the certificate a
proof. The computed `mu` from numpy is not itself rigorous; a certified
lower bound can be extracted from exact pivots after the check, or via
interval arithmetic on a selected candidate.

**Toy observation: non-monotonicity and fragility.** For the optimal
(singular) dual of Toy B, the solver output has coordinates with nontrivial
height. Fixed rounding at `D=10, 100, 1000` fails exact PSD; `D=10000` and
`D=100000` happen to fall on the PSD side and pass; `D=1000000` fails again
with a negative pivot. `limit_denominator(1000)` returns
`y=(114/433, -85/193, -85/193, 163/885, 163/885)`, `z=319/866`, which is
rejected by exact LDL^T. This is not a contradiction: exact PSD is a closed
set, and independent coordinate rounding perturbs the rank-1 slack in
arbitrary directions; whether the rounded point lands inside or outside the
PSD cone is not monotone in `D`. **Never** accept a certificate based on the
size of `D`, an estimate of rounding error, or a float eigenvalue.

#### 3.2 Continued fractions / `limit_denominator`

For each float coordinate, `Fraction(float).limit_denominator(Qmax)` recovers
a small-height rational if one lies within `1/(2 q^2)`. This works well for
simple vertices (Toy A recovers `0,0,0,1/2,1/2` from ~`1e-13` floats), but
fails when the optimal dual has high-height coordinates or when the
solver picks a different optimal face point. It is a heuristic front-end:
always run exact LDL^T and `beta` checks afterwards. In the real NPA model,
a dual optimal face may have dimension >1, and different solver points can
have very different rational heights; absence of a small-height point is not
evidence of infeasibility.

#### 3.3 Strictification (interior max-margin dual)

Optimal dual SDP solutions often lie on the boundary of the PSD cone, where
rounding is most fragile. Solve an auxiliary SDP:

\[
\max_{y,z,\mu}\ \mu
\quad\text{s.t.}\quad
S_k(y,z)-\mu I_{n_k}\succeq0\ \forall k,\quad
z\ge0,\quad
\beta(y,z)\le -\gamma
\tag{SM}
\]

for a chosen exact rational `gamma>0` (for a dual-bound target, replace
`beta <= -gamma` with `beta <= tau - gamma`; for feasibility `tau=0`). The
normalization can be `trace(S_1)+...+trace(S_K)+sum z_j = 1` or another
positive linear normalization, because the strict feasibility property is
scale-invariant. If the solver returns `mu>0` with a decisive status, use
(RB) to pick `D`, round, and run the exact verifier. If `mu<=0`, the
Farkas/dual face may consist only of boundary points (or the problem may
have no strict certificate); fall back to face reconstruction or report the
numerical search as inconclusive.

In Toy B, strictification with `gamma=1/1000` returns
`mu = 0.0008900719241305513`,
`beta = -0.0009999999993936526`, and dual coordinates
`y00=0.2634655442239318, y01=-0.4392362240057645, y02=-0.4392362240057715,
y11=0.1845786499064529, y22=0.18457864990645867, z=0.36737715596315673`.
Fixed rounding at `D=100` fails exact PSD (negative pivot), while `D=1000`
passes with exact pivots `263/1000`, `1899/1052000`, `37/21100` and exact
`beta = -23/100000 < 0`. The first-success denominator was `D=1000`.

#### 3.4 Exact rational face reconstruction

When the slack `S` is singular, identify its active face and impose rational
linear conditions. At an optimal dual point with a rational nullspace basis
`v_1,...,v_r`, impose

\[
S_k(y,z) v_\ell = 0 \quad\text{for all relevant blocks }k,\ell,
\]

plus any active inequality equalities `z_j=0` for inactive inequalities, and
one exact normalization (e.g. `beta = -1` or a fixed coordinate / trace
condition). Solve this linear system **over Q** for `(y,z)` and then run exact
LDL^T. The nullspace can be guessed from rounded float eigenvectors and then
*verified exactly*: if the resulting exact `S` is PSD and the exact `beta`
has the right sign, the guess was successful regardless of how it was found.
If the system is inconsistent or the exact PSD check fails, try another
rational basis or another active-face stratum.

In Toy B the exact face certificate is

\[
y=(36/25,\,-12/5,\,-12/5,\,1,\,1),\qquad z=2,
\]
\[
S=\begin{pmatrix}36/25&-6/5&-6/5\\-6/5&1&1\\-6/5&1&1\end{pmatrix}
=\begin{pmatrix}6/5\\-1\\-1\end{pmatrix}\begin{pmatrix}6/5&-1&-1\end{pmatrix}
\succeq0,
\qquad
\beta=-1/50<0.
\]

The rank-1 slack has rational nullspace basis `(5,6,0)` and `(5,0,6)`;
`S v = 0` exactly. Its exact LDL^T pivots are `36/25, 0, 0` (rank 1,
nullity 2), accepted by `ldl_psd_exact`. Note that the *normalized* optimal
Farkas SDP returned a slightly different rank-1 ray with float optimum
`-0.00368004227950731`, which rationalizes poorly; a suboptimal rational
ray with `beta=-1/50` (or its normalized version) is a perfectly valid exact
proof. This is an important lesson for NPA: **do not insist that the
rational certificate be the solver's exact optimum; any exact feasible dual
with the required strict gap is sufficient.**

#### 3.5 Scaling and canonicalization of `(y,z,S)`

Homogeneity: if `(y,z,S,beta)` satisfies the certificate conditions, then so
does `(lambda y, lambda z, lambda S, lambda beta)` for any rational
`lambda>0`. The prototype uses positive scaling in self-tests and checks
that `beta` scales exactly. Rules:

- Scale `y,z,S,beta` **together**; never rescale `S` alone without changing
  `y,z` accordingly.
- To clear denominators, choose `lambda = lcm(denominators)` (or a smaller
  rational common multiplier) and divide out the gcd of all numerators to
  get a canonical primitive integer tuple; keep the scale factor in
  provenance. Canonicaling is optional for validity but helps hashing and
  diffing.
- **Row scaling**: if constraint row `i` is multiplied by `alpha_i>0`
  (`A_i <- A_i/alpha_i`, `b_i <- b_i/alpha_i`), the dual multiplier scales
  as `y_i <- alpha_i*y_i`; inequality rows with positive `alpha_j` scale
  `z_j` likewise. Document row scaling in the generator; do not apply it
  silently inside the verifier.
- **Block congruence**: if a PSD block is transformed by an invertible
  rational change of basis `X_full = R X_red R^T`, then the dual slack
  transforms contravariantly as `S_red = R^T S_full R`; multiplying a block
  by a positive rational changes `S_k` by the same factor while leaving
  `y,z` alone only if the corresponding `A_i[k],C[k]` were scaled by that
  factor in the exact model. All such factors belong in the exact
  reconstruction map and hashes.
- Negative scaling `lambda<0` changes the sign of `beta` and `S`; it
  reverses the inequality and is never allowed.

#### 3.6 Algorithm sketch and fallback order

```
exact_data = load_rational_spec()           # A,b,C,z-sign conventions, all blocks/rows
hash_full = sha256(canonical(exact_data))
float_dual = clarabel_solve(exact_data)     # record version/settings/status/raw duals
if status not decisive: STOP (no certificate)
# 1. exact dyadic check of raw floats
if exact_certify(float_dual): emit rational certificate
# 2. heuristic small-height limit_denominator (verify!)
if exact_certify(limit_denominator(float_dual)): emit
# 3. strictification SDP -> margins -> denominator D -> round -> exact check
strict = solve_max_margin_sdp(...)
for D from margin_guided_bound upward:
    if exact_certify(round(strict.dual, D)): emit
# 4. rational face reconstruction on active/nullspace stratum
guess rational nullspace from float eigenvectors/constraints
solve linear system over Q for y,z, verify exact PSD and gap
# 5. interval arithmetic on a strict candidate (if applicable)
# 6. otherwise report OPEN / numerical-only, never a certificate
```

---

## 4. Exact positivity of a rational PSD matrix

### 4.1 Complete exact LDL^T test (implemented)

For a symmetric rational matrix `S` of size `n`, perform diagonal-pivot LDL^T
on exact `Fraction` entries:

```
A = copy(S), L = identity(n), D = []
for k = 0..n-1:
    piv = A[k,k]
    if piv < 0: return NOT_PSD("negative pivot", index k)
    if piv == 0:
        if exists j>k with A[k,j] != 0:
            return NOT_PSD("zero diagonal with nonzero off-diagonal")
        D.append(0); continue
    D.append(piv)
    for i>k: L[i,k] = A[i,k] / piv
    for i>k, j>k: A[i,j] -= L[i,k] * A[k,j]
    for i>k: A[i,k] = A[k,i] = 0
return PSD with factor S = L D L^T, D = diag(D)
```

**Correctness.** At step `k`, `A` is the Schur complement after eliminating the
first `k` pivots. For a PSD matrix all Schur complements are PSD, so no
negative diagonal pivots can occur and a zero diagonal forces the whole
remaining row/column to be zero (otherwise the 2x2 principal submatrix
`[[0,a],[a,b]]` has determinant `-a^2<0`, contradicting PSD). Conversely, if
every pivot is positive, the final factor gives `S=L D L^T` with `D>=0` and
`L` invertible, hence `S>=0`. If a zero pivot occurs, the absence of off-
diagonal entries in its remaining row plus induction makes the trailing block
zero and `S=L D L^T` with a zero diagonal entry; this is PSD. The prototype
independently reconstructs `L D L^T` from the stored factor and compares it
to `S` entry-by-entry (`verify_factor=True`).

**Cost and bit complexity.** `O(n^3)` rational operations; denominators can
grow substantially (fraction-free/Bareiss elimination or modular arithmetic
is advisable for large NPA blocks). The certificate can store either the
original rational `S` and let the verifier factor it, or a precomputed
rational `(L,D)` factor; a Lean checker can verify `S = L D L^T` and
`D>=0` directly using ring normalization / rational arithmetic. For block
matrices, run the test independently on each block `S_k`; a zero block is
trivially PSD.

**Example (Toy B face certificate).** `S` as above gives pivots
`[36/25, 0, 0]`: at `k=1`, the diagonal is `0` and the remaining off-diagonal
is `0`; rank 1, nullity 2. This would fail a naive "all pivots > 0" PD test,
which is why the verifier must allow zero pivots with vanishing rows.

**Example (indefinite rejection).** Tampering Toy B's `z` from `2` to `1`
gives exact pivots `[36/25, 0]` then a zero diagonal with nonzero off-diagonal
`-1/2`: rejected as a non-PSD 2x2 principal minor. A float eigenvalue of
`-1e-8` or a legacy tolerance `-1e-7` is not needed to see this; the
rational obstruction is exact.

### 4.2 Alternatives and their tradeoffs

- **Sylvester criterion (leading principal minors > 0)** decides positive
  definiteness only, not semidefiniteness. For PSD one needs all principal
  minors `>=0`, exponential (2^n) and therefore unsuitable beyond tiny n.
  Leading minors alone are not sufficient for PSD (e.g. `diag(0,1)` has
  leading minors `0,0`).
- **Explicit factorization `S=B^T B` with rational `B`** is not always
  possible because of square roots; the rational analogue is
  `S=L D L^T` with `D` diagonal rational non-negative, or equivalently
  `S = sum_i d_i v_i v_i^T` with rational vectors `v_i` and rational
  `d_i>=0`. The LDL^T output gives exactly this (columns of `L` times
  `sqrt(d_i)` avoided by keeping `d_i` as a coefficient).
- **Rational principal minors / determinant identities** can be used for
  small matrices or as a redundant cross-check (e.g. check all 2x2 minors non-
  negative, or `det(S)=0` for rank-deficient blocks), but the LDL^T
  factorization is the practical complete decision procedure.
- **Certified numerical eigenvalues** (interval or exact algebraic) are not
  needed when all data are rational; rational LDL^T is exact and simpler.
  If the matrix entries are algebraic/cyclotomic (e.g. Q(zeta_7)), do exact
  arithmetic in that number field with a sign oracle (rational embedding or
  exact real-algebraic comparison), or use rational intervals (Section 7).

### 4.3 What rounding breaks

- **Symmetry**: always rebuild a full symmetric matrix from the exact
  multipliers and problem data; check `S[i,j]==S[j,i]` exactly. Store only
  upper-triangle data in the certificate and expand deterministically, or
  store all entries and verify symmetry.
- **Tiny negative eigenvalues**: if `S` is mathematically rank-deficient,
  independent rounding can create negative eigenvalues of size
  `O(||A||/D)`. A negative eigenvalue, however small, makes the exact
  certificate invalid. The legacy `psd_min_eigenvalues >= -1e-7` check is a
  numerical diagnostic, not a proof.
- **Adding `delta I` as a "PSD repair"**: this changes `S` unless `delta I`
  is in the image of the dual constraint map (i.e. comes from a valid
  adjustment of `y,z` with a corresponding valid change of `beta`). If you
  add `delta I` to each block without accounting for it, the identity
  `S=A^*y+B^*z-C` is broken and weak duality no longer applies.
- **Off-diagonal vectorization factors**: CVXPY/Clarabel PSD cones use
  scaled upper-triangle coordinates; converting back incorrectly can put a
  factor of 2 or sqrt(2) on off-diagonals, which changes PSD and `beta`.

---

## 5. Exact Farkas identity and objective gap

### 5.1 The exact identity

The certificate consists of rational `(y,z)` (strings `p/q` or integer
numerator/positive denominator) and either exact blocks `S_k` recomputed by
the verifier from the exact problem data, or an explicit factor
`S_k = L_k D_k L_k^T`. The verifier computes:

1. `S_k = sum_i y_i A_i[k] + sum_j z_j B_j[k] - C[k]` in exact arithmetic;
2. `S_k = L_k D_k L_k^T`, `D_k` diagonal with entries `>=0`, `L_k` unit lower
   triangular with rational entries (or runs `ldl_psd_exact(S_k)`);
3. `z_j >= 0` for every inequality;
4. `beta = sum_i y_i b_i + sum_j z_j c_j`;
5. for Farkas: `beta < 0` (exact numerator `<0`); for dual bound:
   `beta < tau` and `gap = tau - beta > 0`.

All five are decidable by rational arithmetic; no floats or tolerances are
used. The contradiction is (WD):

\[
0 = \langle C,X\rangle - \langle C,X\rangle
\le \beta - \sum_k \langle S_k,X_k\rangle < 0
\]

(for `C=0`, beta<0), or `objective <= beta < tau`.

### 5.2 Exact objective gap and normalization

- For the NPA upper certificate, `tau = 11` (rational). The exact gap is
  `11 - beta`, a positive rational. Report it both as `gap_num/gap_den` and
  as a decimal string with enough digits for human comparison; do not
  compare via float. If the problem uses a different threshold or scaling,
  put the exact threshold in the certificate and in `threshold_spec`.
- The absolute margin depends on scaling of the primal problem. To compare
  certificates / report robustness, also report a scale-invariant quantity,
  e.g. `(-beta)/||(y,z)||_1`, or normalize `(y,z)` by a positive rational so
  that `trace(S_1)+...+trace(S_K)+sum z_j = 1` (or another positive linear
  functional). Scaling cannot turn a non-certificate into a certificate, but
  it makes margins interpretable. If normalized, include the normalization
  identity and exact scale factor in the certificate so the verifier can
  cross-check both normalized and primitive forms.
- For direct feasibility (Farkas), `beta<0` is the exact condition; a
  normalized margin `(-beta)/(sum |y_i||b_i|+...)` or `(-beta)/(trace S + sum z)`
  is optional diagnostic. Never accept `beta=0` as a contradiction; the
  self-test includes a boundary `beta=0` rejection.
- The threshold semantic must be spelled out: for m=11, verifying
  `beta < 11` only excludes m=11 if one has separately proved that every
  m=11 POVM yields an objective `>= 11` (or that the m=11 feasibility
  system is the one encoded). The verifier should check the exact
  definition/claim metadata, not just algebra.

### 5.3 Toy A and Toy B exact outcomes

- Toy A (max `M12` over `M00=M11=M22=1, M01=M02=3/5`, `M>=0`): CLARABEL
  primal optimum `0.999999999999796`, dual y `(3.6e-13, -2.9e-13, -3.0e-13,
  0.499999999999883, 0.499999999999884)`. `limit_denominator(1000)` gives
  `y=(0,0,0,1/2,1/2)`. Exact `S = 1/2(E11+E22) - E12^sym` has pivots
  `[0, 1/2, 0]`, rank 1, and exact `beta=1`. With threshold `101/100`, exact
  gap is `1/100`; converting to Farkas adds `-M12 <= -101/100`, `z=1`, exact
  `beta=-1/100<0`.
- Toy B (feasibility with `M12 <= -29/100`, equivalent reduced inequality
  `w-2a <= -29/25`): normalized Farkas SDP returns optimum `-0.00368004...`
  with singular float slack eigenvalues `(1.6e-14, 2.9e-14, 0.6316)`. Exact
  face certificate gives `beta=-1/50 <0`, margin `1/50`.
- Strictified Toy B gives the exact rounded certificate at `D=1000` with
  `beta=-23/100000<0`.

---

## 6. Symmetry reduction and reconstruction to the full system

### 6.1 What must be true

For full block variables `X_k` and a finite symmetry group `G` acting by
orthogonal (or general invertible rational) transformations on each block,
suppose the feasible set and objective are `G`-invariant. Then one may reduce
variables to `G`-invariant coordinates / isotypic blocks. The certificate
package must include:

1. **Exact symmetry-adapted bases and maps** (rational matrices). For each
   reduced block `r`, a primal lifting map `X_full = sum_r B_r X_r B_r^T`
   (or affine linear map), and a projection `X_r = R_r^T X_full R_r` (when
   bases are non-orthonormal, use the Gram inverse `(R_r^T R_r)^{-1}` or
   store explicit `B_r, R_r` satisfying `R_r^T B_{r'} = delta_{rr'} I`, etc.).
   Every coefficient must be rational; avoid irrational Fourier/cyclotomic
   basis vectors unless working in an exact algebraic number field.
2. **Reduced exact data**: `A_red`, `B_red`, `C_red`, `b_red`, `c_red`
   obtained by applying the maps to the full data, or stored along with an
   exact check that pulling back a reduced primal solution gives a full
   primal solution and vice versa.
3. **All isotypic blocks**, including multiplicity blocks for higher-
   dimensional irreps and the antisymmetric / sign blocks for 1D characters.
   Missing blocks change the SDP optimum (Toy example: dropping the 1x1
   antisymmetric block `a` removes the upper bound `M12<=1`, and the reduced
   max becomes unbounded).
4. **Dual lifting**: if `y_red,z_red` is a dual certificate for the reduced
   SDP, map it to full multipliers `y_full,z_full` and prove sequentially:
   - `S_full` constructed from `y_full,z_full` equals the lifted reduced
     slack (in an exact congruence decomposition);
   - `S_full` is PSD iff all reduced slack blocks are PSD (for invariant block
     diagonalization);
   - `beta_full = beta_red` exactly (or `beta_full = beta_red` plus a known
     rational constant for affine/objective offsets).
5. **Hashes of the full unreduced system**, so the verifier can detect a
   mismatch between the reduced toy/certificate and the actual NPA data:
   hash the canonical sparse coefficient list, RHS, variable ordering, block
   shapes, symmetry maps and basis data. Store both full and reduced hashes
   in the certificate. A hash mismatch is a rejection even if the reduced
   algebra passes.

### 6.2 Toy symmetry reduction (explicit)

Toy B's full 3x3 invariant matrix has the form
`M=[[u,b,b],[b,c,d],[b,d,c]]`. Under swap `1<->2`, use the rational
(non-orthonormal) basis

\[
B=\begin{pmatrix}1&0\\0&1\\0&1\end{pmatrix},\qquad
R=B^T M B=\begin{pmatrix}u&v\\v&w\end{pmatrix},\qquad
a=c-d=\frac{M_{11}+M_{22}}2-M_{12},
\]

so `v=2b=M01+M02`, `w=2c+2d=M11+M22+2M12`. The reduced blocks are
`R (2x2)` and `a (1x1)`, both PSD. The exact primal reconstruction is

\[
M=C_{\rm sym} R C_{\rm sym}^T+\frac a2\,g g^T,\quad
C_{\rm sym}=\begin{pmatrix}1&0\\0&1/2\\0&1/2\end{pmatrix},\quad
g=(0,1,-1)^T,
\]

equivalently `M00=u, M01=M02=v/2, M11=M22=w/4+a/2, M12=w/4-a/2`.
The reduced constraints are `u=1`, `v=6/5`, `w+2a=4`, `w-2a <= -29/25`.
They are equivalent to the full constraints on the invariant subspace:
`4 M11 = w+2a`, `4 M12 = w-2a`, `M00=u`, `M01+M02=v`.

Reduced exact certificate:
`y_red=(36/25, -12/5, 1/2)` for `(u,v,w+2a)` and
`z_red=w_minus_2a_le=1/2`. Slack blocks are
`S_R=[[36/25,-6/5],[-6/5,1]] = (1/25)(6,-5)^T(6,-5)` (PSD rank 1), and
`S_a=2*(1/2)-2*(1/2)=0` (zero PSD block), with
`beta_red = 36/25 - (12/5)(6/5) + (1/2)*4 + (1/2)*(-29/25) = -1/50`.

Exact dual lifting map (derived from
`S_full = B S_R B^T + (S_a/2) g g^T`):

```
y_full = {M00: y_u, M01: y_v, M02: y_v, M11: 2*y_w, M22: 2*y_w}
z_full = {M12_le: 4*z}
```

For the toy certificate this gives exactly
`y_full=(36/25,-12/5,-12/5,1,1)`, `z_full=2`, `S_full = B S_R B^T` (because
`S_a=0`), `beta_full=-1/50=beta_red`. The prototype verifies with exact
rational probes that:

- `project_primal_full(lift_primal_reduced(u,v,w,a)) = (u,v,w,a)`;
- `M = Q blockdiag(R,a/2) Q^T` with `Q=[e0,(0,1/2,1/2),(0,1,-1)]`, so
  `M>=0 <=> R>=0 and a>=0`;
- the full and reduced constraint functionals agree under the maps;
- the generic dual-lift slack and `beta` identities hold (not only for the
  certificate values);
- spec hashes are stable and distinct:
  - full spec SHA-256: `608f551c973b270ed378aaaef26358011c7ec54728d500237ac7ef9c7e1421ad`
  - reduced spec SHA-256: `8d1df5a6100303be09369e01a6f1a7a2bc351b1cd19e994a358abce25176ec4b`
  - primal lift map SHA-256: `7f842ae40ada7fdd92a6420b084866aba49cc963c9aabebb147e3d4db38bad32`
  - dual lift map SHA-256: `3437a4ab02889b3630d0b13d296216ae84a675fba0449546d939f64579737c5e`

### 6.3 NPA-specific reconstruction advice

For the real `Aut(C7^⊠2)=D7 wr S2` (order 392) and `S11` measurement
permutation quotient:

- Prefer **rational orbit-sum bases** (or integer symmetry-adapted bases)
  for the trivial/sign sectors and rational bases for higher-dimensional
  irreps (pairing conjugate sectors over Q). Real Fourier bases with
  `cos(2πk/7)`, `sin(2πk/7)` are irrational algebraic numbers; if used, the
  certificate arithmetic must be in Q(zeta_7) or an exact real-algebraic
  field, not float. A rational projection `p_G = (1/|G|) sum_g rho(g)` is
  rational and safe; a single orbit-sum basis is non-orthonormal so Gram
  factors/multiplicities must be carried.
- Check every block: moment block, all localizer blocks, clique `2x2`
  localizer master block, and any block that is identically zero. Preserve
  zero rows and redundant rows in the full hash; a missing zero row with
  nonzero RHS is an immediate trivial Farkas certificate (`S=0`), while a
  zero row with zero RHS is a redundant equality that still belongs to the
  reconstruction data.
- For the dual lift, compute the exact row-aggregation matrix between full
  and reduced constraints and its transpose action on multipliers; never
  simply copy a reduced multiplier onto one representative row without
  checking weights (orbit sizes, multiplicities, normalization conventions).
  The toy illustrates that reduced `y_w=1/2` maps to full `y11=y22=1` and
  `z_full=4 z_red=2`.
- Validate the reduced model by exact rank checks and by random rational
  probes: for a reduced primal point, lift and evaluate every full row;
  for a reduced dual point, lift slack and compare to the congruence lift;
  check `beta_full=beta_red`. Do not rely on a numerical solver residual to
  validate the reduction.
- Hash manifest: full exact data hash, reduced exact data hash, basis/map
  hashes, symmetry group generator/order, variable ordering, and the
  certificate hash. The verifier should recompute the full-system rows from
  the maps (or at least verify the stored maps against the full hash), not
  trust a claimed reduced certificate in isolation.

### 6.4 Symmetry-reduction pitfalls

- Missing an isotypic block (see toy) can turn a finite bound into an
  unbounded direction or a false infeasibility.
- Non-orthonormal bases introduce Gram factors (the toy's `B^T M B` has
  factor 2 in the `(1,2)` entry); using the same factor in the dual or
  primal inconsistently breaks `beta` or PSD.
- Restricting to invariant *variables* without restricting the dual/slack
  correctly can lose or fake PSD directions. The exact statement is a
  congruence/block-diagonalization of the full matrix under the group
  representation, not just "set symmetric entries equal".
- Complex Hermitian POVM blocks (Pod 2) need complex rational or exact
  cyclotomic arithmetic; a real symmetric LDL^T checker cannot be applied
  entrywise to a complex Hermitian matrix. Use Hermitian LDL^T in the
  number field or convert to a real symmetric block form with exact
  algebraicity, and check Hermiticity exactly.

---

## 7. Interval-arithmetic certification alternative

### 7.1 Rational-endpoint intervals

If a strict margin exists, interval arithmetic can certify positivity without
rounding to a single rational point. The prototype implements closed
rational intervals `[lo,hi]` with exact `Fraction` endpoints; since endpoint
arithmetic is exact, there is no floating-point rounding error (only
overestimation from interval dependency and input uncertainty). For each
coordinate, convert a float dual and a chosen uncertainty radius `eps` to
`Ival.center(Fraction(float), eps)`; compute interval slacks and interval
`beta` using interval operations; run **interval LDL^T**:

- at each step, the pivot is an interval `[p_lo,p_hi]`;
- require `p_lo > 0`; otherwise the method cannot certify PD;
- divide and Schur-update intervals outward (min/max of endpoint products,
  division only when the denominator interval excludes 0).

If every pivot interval has strictly positive lower endpoint, then for every
symmetric matrix with entries in the input boxes the exact LDL^T pivots stay
positive; hence every matrix in the box is positive definite. For the
objective, require `beta_hi < 0` (Farkas) or `beta_hi < tau_lo` (dual bound).
This is a rigorous certificate for a **box of matrices**, hence for any
selection, including the true rational matrix represented by the solver
data if the data's rounding/uncertainty is enclosed.

### 7.2 Toy experiment

For the strictified Toy B dual (`mu ≈ 8.9007e-4`, `beta ≈ -1.0e-3`):

| coordinate radius | interval PD cert | `beta` interval (rounded for display) |
|---:|:---:|---|
| `1/100` | no | about `[-0.0459, +0.0439]`, straddles 0 |
| `1/1000` | no | about `[-0.00549, +0.00349]`, straddles 0 |
| `1/10000` | **yes** | about `[-0.001449, -0.000551]`, entirely negative |
| `1/100000` | **yes** | entirely negative |
| `1/1000000` | **yes** | entirely negative |

For the singular exact face certificate (`S` rank 1 with a 2-dimensional
nullspace), even entry radius `1e-6` fails interval LDL^T: the second pivot
interval contains 0 (and negative values), so strict PD cannot be certified.
This is fundamental: interval LDL^T proves positive definiteness, whereas
optimal SDP duals are typically positive semidefinite with exact zero
eigenvalues. The exact rational LDL^T route handles zero pivots with a
vanishing remaining row and accepts the singular factor.

### 7.3 When to use intervals vs. exact rationals

- For rational problem data and a rational candidate `(y,z)`, exact rational
  LDL^T is strictly stronger, simpler, and gives a checkable algebraic
  factor; prefer it. Interpreting raw float duals as exact dyadic rationals
  and running the exact check is the minimal first step.
- Intervals are useful when: (a) the candidate is given by floats plus a
  rigorous rounding-error/uncertainty bound and one wants to certify it
  without canonicalizing to huge rationals; (b) data/certificates live in
  algebraic or transcendental fields; (c) one wants a quick rigorous
  positive-definiteness check of a strictly feasible dual. They still
  require a strict margin and careful outward rounding (use `Fraction`
  endpoints or a directed-rounding interval library; numpy floats are not
  intervals).
- For singular boundary certificates, use exact rational/algebraic LDL^T or
  a factorization plus exact nullspace certificate. Combining interval
  arithmetic on the nondegenerate subspace with exact algebra on the
  nullspace is possible but more complex than rationalizing the face.

---

## 8. Common pitfalls and adversarial checklist

### 8.1 Arithmetic and sign pitfalls

1. **Tolerance abuse.** Accepting `lambda_min(S) >= -1e-7` is not a proof.
   An indefinite matrix with eigenvalue `-1e-9` is not PSD. Scaling `S` does
   not change inertia; it only changes the magnitude of the reported
   eigenvalue. The legacy `npa_degree4` verifier's tolerances are screening
   diagnostics; a rational certificate must pass exact inequalities.
2. **Sign convention.** Verify `S = A^*y + B^*z - C` and `beta = y.b + z.c`
   on a tiny case before using solver duals. For maximization vs
   minimization, CVXPY's `dual_value` sign can flip. Check that `S>=0` and
   weak duality hold numerically on the toy; for inequalities verify
   `z>=0` and the direction `B(X)<=c`.
3. **Using solver objective instead of exact `beta`.** `prob.value` and
   solver-reported dual objectives include scaling and residuals. Recompute
   `beta` exactly from rational `(y,z)` and rational `(b,c)`.
4. **Rounding `y` but keeping old `S`.** Recompute `S` from rounded `(y,z)`
   and exact data. Rounding `S` independently from `y,z` breaks
   `S=A^*y+B^*z-C`; a PSD `S` that is not the image of `(y,z)` proves
   nothing.
5. **Scaling only `S` or only `y,z`.** Must scale the whole cert homogeneously.
   Negative scaling reverses inequalities.
6. **Symmetry/off-diagonal storage.** Ensure `S` is exactly symmetric; handle
   CVXPY/Clarabel triangular-cone scaling factors (sqrt2/2) correctly.
7. **Zero/negative pivots.** A zero diagonal with a nonzero off-diagonal is
   an immediate exact non-PSD obstruction; do not skip such rows. A zero
   diagonal with zero remaining row/column is allowed and corresponds to a
   zero eigenvalue.
8. **Negative or zero `z`.** Inequality multipliers must satisfy `z>=0`
   exactly. `z=0` is allowed only if the corresponding inequality is not
   needed; `z<0` invalidates the certificate.
9. **`beta=0` is not Farkas.** Strict sign required: `beta<0` for Farkas or
   `beta<tau` for a gap. A boundary `beta=tau` gives no exclusion.
10. **Rounding non-monotonicity.** Coarser denominators can pass and finer
    ones can fail (observed in Toy B). Never infer validity from `D`, from
    "more digits", or from a float eigenvalue estimate. Exact check every
    candidate.
11. **Assuming an optimum rationalizes.** SDP optima can be algebraic
    irrationals or high-height rationals; `limit_denominator` may fail. Any
    rational feasible dual with the required strict gap suffices; use
    strictification or face reconstruction, or report no rational
    certificate found.
12. **Forgetting to compare the exact gap/threshold.** For an upper bound
    claim, verify `beta < 11` exactly and record the exact positive gap;
    also verify the semantic reduction from the claim to the SDP. For
    Farkas, verify `beta<0` and the exact contradiction algebra.
13. **Huge denominators / runtime.** Fraction-free or modular arithmetic may
    be needed for large NPA blocks. Do not silently truncate rationals or
    switch to float because denominators grew. Use structural zeros and
    sparse representation; factor/inspect blocks separately.
14. **Missing zero rows / redundant rows.** Preserve all rows in the full
    hash and reconstruction. A missing zero row with nonzero RHS is an
    immediate trivial infeasibility; a missing zero row with zero RHS is
    harmless algebraically but breaks provenance/reconstruction. The prior
    NPA blockers (552 missing zero rows, 23 redundant inequalities) show this
    is a real failure mode.
15. **Solver status and provenance.** Record CLARABEL version, tolerances,
    status, iterations, raw float duals, and hashes. Do not present
    `almost optimal`, `max iterations`, or `infeasible` with garbage duals as
    a certificate. Check `S>=0` and the dual identity before trusting the
    solver's status.
16. **Tampered/inconsistent certificate files.** The verifier must recompute
    from the exact data and check all hashes. The prototype's tampered
    fixture changes `z:2->1` and forges `exact_result.ok=true`; the verifier
    rejects both the exact PSD test and the artifact hash.

### 8.2 Symmetry/reconstruction pitfalls

17. **Dropping an isotypic block** (toy: removing `a` makes the reduced
    problem unbounded). Include all sectors, multiplicities, and zero blocks.
18. **Non-orthonormal basis factors.** Track Gram matrices and multiplicities
    in both primal and dual maps; verify the generic identities with rational
    probes, not just the certificate point.
19. **Row aggregation weights.** When reduced constraints are sums/select
    orbits of full rows, dual multipliers scale by those weights; verify
    `beta_full=beta_red` exactly and `S_full=lift(S_red)` exactly.
20. **Irrational symmetry bases.** Real Fourier/cyclotomic bases are not
    rational; use rational orbit-sum/basis data or exact Q(zeta_7)
    arithmetic. Do not round cos/sin values into rationals and claim a
    rational certificate.
21. **Hash only reduced data.** Hash the **full unreduced** system and the
    reconstruction maps; otherwise a mismatch between the reduced toy/model
    and the actual NPA system is undetectable.

### 8.3 Interval pitfalls

22. **Intervals cannot certify zero eigenvalues.** Strict pivot lower bounds
    fail on exact PSD boundary points; use exact LDL^T/factor for singular
    slacks.
23. **Outward rounding and dependency.** Use exact rational endpoints or
    directed rounding; interval overestimation can hide a small positive
    margin. Check `beta` interval strictly below 0/threshold; a wide interval
    containing 0 is inconclusive, not a pass.
24. **Float eigenvalues as intervals.** Numpy `eigvalsh` returns approximate
    numbers without rigorous error bounds; do not wrap them as if they were
    certified. Use interval LDL^T on rigorous entry enclosures, or exact
    algebra.

### 8.4 Interface and integration recommendations

- Keep the legacy float `npa_degree4` receipt as a **solver/run diagnostic**
  (status, primal/dual agreement, residual bounds, non-degenerate model
  checks). Do not describe it as a proof. Add a separate rational certificate
  path, e.g. `manifest_kind: "rational_farkas_v1"` handled by
  `checks/verify_rational_farkas.py`, with fields:
  - `claim_id`, `claim_type`, `semantics` (`farkas_infeasibility` or
    `dual_upper_bound`), `exact_threshold` (if any);
  - `primal_data`: canonical full exact sparse matrices/RHS or path + SHA-256,
    block shapes/ordering, definitions of inner product/vectorization;
  - `reduced_data` + `symmetry`: group id/order, basis maps, row aggregation,
    primal/dual lift matrices, hashes;
  - `certificate`: exact rational `y`, `z` (strings `p/q`), optional exact
    PSD factors `L,D` per block, optional slack blocks;
  - `exact_checks`: expected `beta`, margin/gap, pivot lists/ranks; verifier
    must recompute them independently;
  - `provenance`: CLARABEL version/settings/status/iterations, raw float dual
    values, rationalization method, denominator/face data; never trusted for
    validity, only for audit.
- The shared verifier must be standalone and deterministic, sharing no code
  with the Solver/Producer scripts; it should reject floats in exact fields,
  enforce canonical parsing (positive denominators, reduced fractions,
  reject bools), check hashes, and report a machine-readable pass/fail per
  check. For Lean kernel certification, export the rational `L,D` factors and
  the exact `(y,z)`/data so the kernel checks `S=L D L^T` and `D>=0`
  directly.
- For Pod 1: run this pipeline first on the **unreduced** or reliably
  reconstructed model on a small/medium test system (e.g. a reduced m=10
  control or a toy sub-block) to validate signs, hashes and symmetry maps;
  then move to the symmetry-reduced m=11 model. If CLARABEL gives only
  singular boundary duals and strictification has `mu<=0`, perform rational
  face reconstruction; if every rational attempt fails exact checks, report
  the exact status honestly (numerical candidate only, open) and never label
  a tolerance-passing float as a certificate.

---

## 9. Prototype results summary

`--selftest`: **33/33 PASS** (exact LDL edge cases, Toy A/B certificates,
scaling, zero/boundary multipliers, rounding at D=100 fail vs D=1000 pass,
symmetry-lift identities, hash stability, interval pass/fail, certificate
round-trip, four kinds of tampering).

`--demo`: all 10 summary checks PASS:

| check | result |
|---|---|
| Toy A exact primal dual bound | `beta=1`, exact gap to `101/100` = `1/100` |
| Toy A Farkas threshold | `beta=-1/100<0`, rank-1 PSD slack |
| Toy B optimal singular rounding fragile | `limit_denominator(1000)` rejected; fixed-D mixed pass/fail |
| Toy B exact face certificate | `y=(36/25,-12/5,-12/5,1,1)`, `z=2`, `beta=-1/50`, pivots `[36/25,0,0]` |
| Toy B strictified rounding | `D=1000`, `beta=-23/100000<0`, exact pivots `[263/1000,1899/1052000,37/21100]` |
| symmetry reduction + lift | reduced/full `beta=-1/50`; all map identities exact; hashes stable |
| certificate round-trip full/reduced/strictified | all verify `ok=true` via `--verify` |
| tampered certificate | `z:2->1` rejected: zero-diagonal/nonzero-offdiag exact PSD obstruction + hash mismatch |

Verify CLI outputs (`captured/verify_*.txt`): full, reduced and strictified
certificates exit 0; tampered certificate exits 1 with exact PSD failure.

Exact hashes of the two toy specs and reconstruction maps are listed in
Section 6.2 and reproduced in `captured/demo_summary.json`.

---

## 10. Honest status and next steps

- This worker's deliverable is the **design note + toy prototype + exact
  verifier core**. It does **not** produce or claim an NPA degree-4 m=11
  infeasibility certificate, nor any new bound on `alpha*(C7⊠2)` or
  `Theta(C7)`.
- The prototype is ready to be lifted by Pod 6/Pod 1 to the actual
  symmetry-reduced NPA system: replace the dense toy spec with sparse exact
  rational NPA blocks, plug in the real full/reduced reconstruction maps,
  run the same exact LDL^T / `beta` / hash verifier, and add the rational
  manifest front-end in `checks/verify_rational_farkas.py` (owned by Pod 6,
  not edited by this worker).
- If CLARABEL on the full NPA model yields singular duals with tiny negative
  float eigenvalues, do not accept float receipts: follow the strictification
  and rational face reconstruction branches; the toy demonstrates both the
  fragility of naive rounding and concrete exact successes.
