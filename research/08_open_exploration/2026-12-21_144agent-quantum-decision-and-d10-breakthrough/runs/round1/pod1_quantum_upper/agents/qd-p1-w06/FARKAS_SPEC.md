# `FARKAS_SPEC.md` — direct m=11 feasibility / homogeneous Farkas SDP

**Agent:** `qd-p1-w06` (Pod 1, quantum upper `alpha*(C7⊠²) <= 10`).
**Tree / task:** `tree-a7e8c2de89848c9d` / `task-35`.
**Status of this deliverable:** formulation + exact/float small-dimension test harness +
interface for the reduced-matrix workers. **No `alpha*(C7⊠²) <= 10` claim, no
m=11 exclusion certificate, no solver run on the full 4,957-variable model.**

---

## 1. Reduced affine SDP and the homogenized cone

Let `x ∈ R^n` be the reduced (symmetry-invariant) real variable vector of a
degree-4 clique-localizer / moment relaxation for `m` messages on `C7⊠²`.
In the notation of the assignment, the reduced affine system is

```
E x = f                                     (m_e equality rows)
G x >= h                                    (m_i inequality rows)
B_k(x) := B_{k,0} + Σ_{i=1}^n x_i B_{k,i} >= 0,   k = 1..K   (PSD blocks)
c^T x = p                                   (site-probability functional)
```

with symmetric real matrices `B_{k,i}` of order `d_k`.  For the existing
`m=11` K-lift export (`w06`): `n = 4957`, `m_e = 53`, `m_i = 44`,
`K = 22` realified PSD blocks of orders
`[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48]`,
`E = 0` (`f=0`), and `c = e_p` with `p` the first variable
(`p = τ(A_i^u)`, the single-site effect moment).  The exported files store
the **raw affine** system (constant `B_{M2_triv}` top-left entry `1` and
inequality `Np <= 1`); subsection 2 explains why its naive feasibility
version is vacuous.

### 1.1 Homogenization (`τ = τ(1)` as a variable)

Introduce `τ ∈ R` (the normalization `τ(1)`) and let `ξ = (x, τ) ∈ R^{n+1}`.
Replace every constant by `τ × const`:

```
E x - f τ = 0                               (homogenized equalities)
G x - h τ >= 0                              (homogenized inequalities)
τ B_{k,0} + Σ_i x_i B_{k,i} >= 0            (homogeneous PSD blocks)
c^T x = 1                                   (gauge / normalization row)
```

The **homogeneous cone** is

```
C := { (x,τ) ∈ R^{n+1} :
       E x - f τ = 0,  G x - h τ >= 0,
       τ B_{k,0} + Σ_i x_i B_{k,i} >= 0  for all k }.
```

All constraints defining `C` are linear in `(x,τ)` with right-hand side `0`
and cones `{0}`, `R_+`, `S_+`; hence `C` is a closed convex cone.  For the
K-lift, the only nonzero constant is `B_{M2_triv,0}[0,0] = 1` (homogenized to
`τ`); `Np <= 1` is `τ - 49 p >= 0` (homogenized from `1 - 49p >= 0`); all
other blocks/rows are already homogeneous.

The **direct m=11 feasibility problem** is

```
(𝒫_direct)   C ∩ { c^T x = 1 } = ∅ ?        (exclusion)
```

or equivalently, in the standard conic form used by CLARABEL,

```
A z + s = b,   s ∈ K = {0}^{m_e+1} × R_+^{m_i} × S_+^{d_1} × ... × S_+^{d_K},
```

where `z=(x,τ)`, `A,b` are built by
`scripts/farkas_formulation.py::AffineSDP.direct_conic()`:

* zero rows: `[E, -f]` (equality residuals) followed by the normalization row
  `[c, 0]`; `b` has a single nonzero entry `b_norm = 1`;
* nonnegative rows: `[-G, h]`, so the slack `s = b - A z = G x - h τ >= 0`;
* PSD rows: `[-svec(B_{k,i}) columns, -svec(B_{k,0})]`, so the slack is
  `τ svec(B_{k,0}) + Σ_i x_i svec(B_{k,i})`.

Here `svec` is the upper-triangle row-major `√2`-scaled convention
(`svec(M)^T svec(N) = Tr(MN)`), matching the prior `w06` export and
CLARABEL's `PSDTriangleConeT(d)`.

### 1.2 Why the raw affine feasibility system is vacuous

For the raw affine system

```
E x = f,   G x >= h,   B_k(x) >= 0
```

the exported K-lift has `x = 0` **feasible**: `E·0 = 0 = f`;
`G·0 - h = -h >= 0` (the exported `b` has values `0` or `1`, so `h=-b ≤ 0`);
and `B_k(0) = B_{k,0} >= 0` (the only nonzero constant is the `M2_triv`
top-left `τ(1)=1`, a rank-one PSD block, all other blocks are zero at `x=0`).
This is checked by `outputs/asbuilt_m11_check.json`
(`x_zero_feasible=true`, residuals `0`).

Consequences:

1. **A raw Farkas certificate cannot exist.**  If `x=0` is feasible then for
   every dual `Y ∈ K^*` with `A^T Y = 0`, weak duality gives
   `b^T Y = <Y, s(x=0)> >= 0`.  So `b^T Y < 0` is impossible.  The raw
   feasibility problem is always feasible and excludes nothing.
2. **`max p` never proves exclusion by itself.**  The raw max-p SDP has
   optimum `p* >= 0` (attained at `x=0`).  Its dual objective `D` is an upper
   bound on `p` with `D >= 0` for every dual feasible point (since `p*=0` in
   the exclusion case).  In the prior manifest schema, `11 - D >= 1e-6` is
   bookkeeping and is not a proof of anything.
3. **Naive `p=1` in the raw variables is unsound.**  With `τ(1)=1` fixed,
   the exported inequality `Np <= 1` is `1 - 49p >= 0`, so `p <= 1/49`.
   Setting `p=1` contradicts this single inequality (slack `-48`), producing
   a fake exclusion for every model.  Homogenization must keep `τ` free.

`scripts/validate_asbuilt_m11.py` records all of these checks.

---

## 2. Exact m=11 ↔ `α*(C7⊠²) <= 10` reduction (no max-p)

Every genuine `m=11` quantum protocol (auxiliary Hilbert dimension `d >= 1`,
POVM effects `A_i^u >= 0`, `Σ_u A_i^u = H`, `Tr H = 1`, cross-message
zero-product relations on confusable vertices) yields a symmetry-averaged
reduced moment vector `x_prot` satisfying the raw affine K-lift constraints
and

```
p_prot = c^T x_prot = τ(A_i^u) = 1 / (49 d) > 0.
```

Soundness of the K-lift (all 53 equalities, 44 inequalities and 22 PSD blocks
are necessary consequences of the protocol) is the prior Round-2 validity
audit (`ROUPER_REPORT_R2.md` §3.1, w09 README §(a), w01/w03/w06 structure
checks); in particular `V_Q ⪯ H`, `τ(HX)=τ(X)`, and `L_{R_Q}` are **not**
used.

**Lemma (scaling equivalence).**  For the homogenized cone `C` and
`c = e_p`:

```
there exists (x,τ) ∈ C with c^T x > 0
   ⇔  there exists (x,τ) ∈ C with c^T x = 1.
```

*Proof.*  `C` is a cone.  If `(x,τ) ∈ C` and `p = c^Tx > 0`, then
`(x/p, τ/p) ∈ C` and `c^T(x/p) = 1`.  Conversely a point with `c^Tx=1` has
`p=1>0`.  Moreover, if `x` is raw-feasible with `p>0`, then
`(x/p, 1/p) ∈ C` because every constraint is homogeneous; and from a point
`(x,τ) ∈ C` with `c^Tx=1`, the exported `Np <= 1` homogenized row
`τ - 49p >= 0` gives `τ >= 49 > 0`, and `x/τ` is raw-feasible with
`p = 1/τ > 0`.  QED.

**Theorem (direct exclusion).**  If `C ∩ {c^T x = 1} = ∅`, then no `m=11`
protocol exists and `α*(C7⊠²) ≤ 10`.  Conversely any genuine `m=11` protocol
gives a point of `C ∩ {c^T x = 1}` (its `p>0` raw moment vector scaled by
`1/p`), so a verified emptiness is exactly an m=11 exclusion.

`α*(C7⊠²) ≥ α(C7⊠²) = 10` is the known classical lower bound, hence a
verified exclusion gives `α*(C7⊠²) = 10` (the open alternative was 11).

**Scope caveat.**  This implication is only as strong as the validity of the
reduced K-lift constraints.  The lifted model is a partial degree-4
clique-localizer relaxation, not the full degree-4 NPA moment matrix; it is
sound (valid constraints only), so any exclusion derived from it is sound.
A feasible point of the relaxation does not give a protocol.

---

## 3. Homogeneous Farkas dual

Work in the standard conic form `A z + s = b`, `s ∈ K` (with
`z=(x,τ)` for `(𝒫_direct)`).  The dual cone is
`K^* = R^{m_e+1} × R_+^{m_i} × S_+^{d_1} × ... × S_+^{d_K}`.

### 3.1 Alternative

Exactly one of the following holds (the forward direction is unconditional;
the converse needs the usual closed-image / Slater-type qualification):

* **(P)** there exists `z ∈ R^{n+1}` with `A z + s = b`, `s ∈ K`;
* **(D)** there exists `Y ∈ K^*` with `A^T Y = 0` and `b^T Y < 0`.

**(D) ⇒ not (P):** if `z` satisfies (P), then
`0 <= <Y, s> = <Y, b - A z> = b^T Y - <A^T Y, z> = b^T Y`,
contradicting `b^T Y < 0`.  No strict-feasibility assumption is needed for
this direction.

Write the certificate as `Y = (y_E, y_N, λ, Z_1,...,Z_K)` where
`y_E ∈ R^{m_e}` is the equality multiplier, `y_N ∈ R` the normalization
multiplier (last zero-cone row), `λ ∈ R_+^{m_i}`, and
`Z_k ∈ S_+^{d_k}`.  The two stationarity equations are (in
`Ex=f, Gx>=h, B_k(x)>=0` notation):

```
for each variable i:
   (E^T y_E)_i + y_N c_i - (G^T λ)_i - Σ_k Tr(Z_k B_{k,i}) = 0

τ-row:
   - f^T y_E + h^T λ - Σ_k Tr(Z_k B_{k,0}) = 0

margin:   b^T Y = y_N < 0.
```

Equivalently, in the literal "A_eq, A_ineq, B_k" convention of the
assignment: include the normalization row `c^T x - 1 = 0` among the
equalities and the homogenizing variable `τ`; then `Y ⪰ 0` means
`λ >= 0, Z_k >= 0`, `A^*(Y)=0` is the stationarity system above, and
`<b,Y> < 0` is `y_N < 0` (the sign convention is `s=b-Az`; in the
`F(z)∈K` convention the sign of `y_E` flips and the margin condition reads
`-b^TY < 0`, i.e. `y_N > 0`).  The **code uses `s=b-Az` and checks
`A^TY=0, y_N<0`**.

**Strictness.**  The certificate must be **strict**: `y_N < 0` (equivalently
`b^T Y < 0`).  Any rational negative margin rescales to `y_N = -1`; no
quantitative minimum size is required mathematically.  A non-strict ray with
`y_N = 0` proves nothing (see T5 in `outputs/selftest.json`: the homogenized
toy is infeasible but only has `y_N=0` rays because the images of the PSD
cones are not closed; CLARABEL returns `NumericalError`).

### 3.2 Exact rational verification conditions

For a production certificate (Pod 5/6 rational Farkas verifier) over `Q`:

1. all reduced matrices `E,f,G,h,B_{k,i},c` rational (integer numerator /
   positive denominator; if obtained from floats, rationalize with an
   interval/error bound for the original data);
2. `λ_i >= 0` exactly, each `Z_k` symmetric PSD exactly (exact rational
   `LDL^T` / Cholesky factorization; no float eigenvalue test);
3. stationarity equations above vanish **exactly** (rational arithmetic);
4. `y_N < 0` exactly, normalized to `y_N = -1`;
5. standalone deterministic replay and a map from reduced certificate back
   to the full degree-4 matrices with hashes (per `CERTIFICATE_FORMAT.md`).

For the svec-coordinate CLARABEL dual, `Z_kk = z_kk` and
`Z_kl = z_kl / √2` (`k≠l`), so exact arithmetic lives in `Q(√2)` (as in prior
w04 `exact_certificate.py`); alternatively rationalize the full symmetric
`Z_k` matrices directly and verify with the trace-inner-product formulas
above (no `√2`), which is what `scripts/farkas_formulation.py` does for small
exact instances.

### 3.3 Mapping to the original max-p dual (no max-p in the proof)

The raw max-c dual is `(y_E, λ, Z)` with

```
E^T y_E - G^T λ - Σ_k Tr(Z_k B_{k,i}) = c_i for all i,
D := f^T y_E - h^T λ + Σ_k Tr(Z_k B_{k,0}) >= 0   (upper bound on c^T x).
```

A strict direct certificate with `y_N < 0` maps, with `ν = -y_N > 0`, to

```
y_E^o = y_E / ν,    λ^o = λ / ν,    Z_k^o = Z_k / ν,
```

which satisfies raw max-c stationarity and has `D = 0` **exactly** (the
τ-stationarity equation is precisely `D=0`).  Conversely, a raw max-c dual
with `D=0` gives the direct certificate with `y_N=-1`.  The positive-margin
"dual objective" of the direct Farkas alternative is the normalization
multiplier `-y_N=1`; in the raw max-p language the dual objective is exactly
`D=0` (weak duality forces `D>=0` because `x=0` is raw-feasible).  Thus a
valid direct certificate is *not* a `D>0` bound, and the schema's
`threshold=11` margin `11-D` is irrelevant — the proof is `C∩{p=1}=∅`.

### 3.4 Slater / strict feasibility assumptions

* **Sufficiency:** a verified strict Farkas certificate gives
  `C∩{c^Tx=1}=∅` and hence `α*(C7⊠²)≤10` without any Slater assumption.
* **If the direct problem is feasible** (`C∩{c^Tx=1}≠∅`, as appears to be the
  case for the K-lift here), then no strict Farkas certificate exists:
  weak duality at that point gives `b^T Y = <Y,s(ξ)> >= 0` for every
  `Y∈K^*` with `A^TY=0`.  In particular Slater/strict feasibility for the
  direct problem is a sufficient condition for the "no exclusion" branch.
* **Necessity/converse (infeasible ⇒ certificate)** requires a constraint
  qualification such as closedness of `{A z : z∈R^{m}} + K` (equivalently
  `L^*K^*` closed) or a Slater point for the homogeneous system.  If the
  linear image is not closed, the problem can be infeasible while only
  non-strict rays (`b^TY=0`) exist; one then needs facial reduction (remove
  structurally zero PSD rows/columns) or another exact argument.  This is
  why the implementation must verify a strict certificate, not infer
  exclusion from an unverified solver message.
* **Raw p-max Slater:** strict feasibility of the raw system
  (`B_k(x) ≻ 0` for all k, strict inequalities, `E x=f`) plus `p>0` would make
  the direct problem feasible (scale to `p=1`) and rule out a certificate.
  The as-built K-lift has 21 homogeneous blocks with `B_{k,0}=0`, so it is
  far from strictly feasible; strong duality for the raw p-max SDP may fail
  even when `p*=0`.

---

## 4. Application to the as-built `w06` m=11 K-lift (honest status)

`outputs/asbuilt_m11_check.json` (read-only load of the prior export,
SHA-256 recorded) reports:

* raw `A` shape `19593 × 4957`; 22 blocks, `psd_dims` as in §1;
  `m_e=53` equalities (rank 27), `m_i=44` inequalities (rank 21);
* direct homogeneous system `(𝒫_direct)` shape `19594 × 4958`:
  `z=(x,τ)`, `m_e+1=54` zero rows (53 equalities + normalization `p=1`),
  44 nonnegative rows, 22 homogeneous PSD blocks; `b` has its single `1` on
  the normalization row;
* `x=0` is raw-feasible with zero residuals (`E·0=0`, `-h>=0`, PSD block
  min eig `0`); hence the raw-system Farkas is vacuous;
* setting `p=1` in the raw variables gives slack `-48` on `Np<=1`
  (`49p<=1`), the naive trap; homogenization with free `τ` is necessary and
  enforced by the module;
* **the lead-provided SCS diagnostics** on the K-lift reach `p ~ 0.0204`
  (tightened 746-equality model `p ~ 0.020408 ≈ 1/49`), so
  `C ∩ {p=1}` **appears feasible for this model**.  Consequently no Farkas
  exclusion certificate exists for this model (`m=11` is not excluded by it),
  and no certificate or `α*≤10` claim is made.  This is the honest context
  from the lead; this worker did not run CLARABEL/SCS on the full model.

A positive feasible `C∩{p=1}` point means the relaxation is too weak; the
same direct formulation can be fed the tightened/reduced matrices from
`w07/w08/w17` to attempt a genuine Farkas exclusion.

---

## 5. Interface for `w07`, `w08`, `w17` (feeding reduced matrices)

All of the following live in `scripts/farkas_formulation.py` (import it by
adding `scripts/` to `sys.path`).

### 5.1 Preferred Python interface (full symmetric block matrices)

```python
from farkas_formulation import (
    psd_block_from_full, build_direct_from_affine, AffineSDP, PSDBlockFloat,
)

# Variables x in R^n.  A_eq x = b_eq, A_ineq x >= b_ineq,
# B_k(x) = B0_k + sum_i x_i B[i]_k >= 0, and c^T x = 1 (c=e_p for p=tau(A_i^u)).
blocks = [
    psd_block_from_full("label_k", B0_k, [B1_k, ..., Bn_k]),  # dense d x d arrays
    ...
]
sdp, conic = build_direct_from_affine(
    n, A_eq, b_eq, A_ineq, b_ineq, blocks, c,
    meta={"source": "...", "m": 11, "hashes": {...}},
)
# conic: standard form A z + s = b, z=(x,tau), m0=len(b_eq)+1, m1=len(b_ineq),
#        psd_slices list of {start,count,d,label}.
rec = conic.solve_clarabel(tol=1e-8, max_iter=300, time_limit=None)
if rec["status"].startswith("PrimalInfeasible"):
    z = rec["z"]; chk = conic.check_dual_float(z)
    parts = conic.split_dual(z)
    # parts["y_E"], parts["y_N"], parts["lam"], parts["psd"][k]["Z"] (full symmetric)
```

For sparse/large reduced matrices, bypass the full-matrix helper and build
`PSDBlockFloat(label, d, svec0, svec_coeff)` directly, where
`svec(B(x)) = svec0 + svec_coeff @ x` (`svec_coeff` shape `d(d+1)/2 × n`,
`scipy.sparse`).  Then instantiate
`AffineSDP(n, E, f, G, h, psd_blocks, c, meta=...)` and call
`.direct_conic()`.  `A_eq=[]`/`b_eq=[]` etc. are allowed.

### 5.2 Literal `A_eq, A_ineq, B_k` sign conventions

* Equalities are `A_eq x = b_eq` (the module's `E=A_eq`, `f=b_eq`).
* Inequalities are `A_ineq x >= b_ineq` (the module's `G=A_ineq`, `h=b_ineq`).
* `B_k(x)` has constant `B_{k,0}` and linear coefficients `B_{k,i}`.
  If a worker stores `svec(B_k(x)) = svec0 + S_k x`, use
  `PSDBlockFloat(label, d, svec0, S_k)`.
* Normalization: `c^T x = 1`.  For the K-lift, `c = e_p` (p index 0).
  Because a genuine protocol has `p=1/(49d)>0`, the gauge `p=1` is WLOG on
  the cone; do **not** fix `p=1` in the raw (non-homogenized) system.
* The loader `load_w06_export(dir)` converts the prior `w06` export:
  `E = -A_eq_export, f=b_eq_export`, `G = -A_ineq_export, h=-b_ineq_export`,
  `svec0 = b_psd_rows`, `svec_coeff = -A_psd_rows`.

### 5.3 Solver/verification return fields

`ConicProblem.check_dual_float(z)` returns
`stationarity_max_abs`, `bTy`, `strict_margin`, `lambda_min`, `psd_min_eig`,
`psd_blocks`, `float_verdict`, `tolerance`.
`ConicProblem.split_dual(z)` returns `zero`, `lam`, `psd` (with `Z` full
symmetric via `unvec_svec`), and for direct problems `y_E` (length `m_e`) and
`y_N = zero[m_e]` (`b^TY`).  A strict certificate requires `y_N < 0`
(CLARABEL typically returns `b^TY ≈ -1` for infeasible problems).

### 5.4 Exact rational check for small reduced instances

For the final rational package, build `ExactReducedSDP(n,E,f,G,h,blocks,c)`
with `Fraction`/integer matrices (or convert the worker's rationalized
reduced matrices), then:

```python
cert = check_exact_direct_farkas(prob, y_E, y_N, lam, Zs)  # exact Fractions
# verifies: lam>=0, Z_k exact PSD (Fraction LDL^T), stationarity_x=0,
#           stationarity_tau=0, margin y_N < 0; verdict True only if all pass.
mp = direct_to_maxp_dual(prob, y_E, y_N, lam, Zs)  # D_exact == 0, maxp stationarity == c
```

This is the exact object that should be handed to Pod 5/6's rational Farkas
verifier together with hashes of the reduced matrices and the reconstruction
map to the full `4957`-variable / 22-block model.  The full rational
verification of the 4,957-variable instance is Pod 5/6's scale; this worker's
`ExactReducedSDP` is exercised on the synthetic small instances below.

### 5.5 Required metadata for any hand-off

Please include in `meta` / a sibling JSON: `m`, variable count and ordering
(including which index is `p`), block labels/dims, hashes of matrices, source
export/model, `A_ineq` sign convention (`>=`), normalization vector `c`, and
the reconstruction map to the full degree-4 variables.  Matrices should be
rational or rationalized with interval bounds if exact certification is
intended.

---

## 6. Self-tests (`outputs/selftest.json`)

`scripts/run_selftests.py` runs 7 fast synthetic tests (all exact checks over
`Fraction`; CLARABEL used only as a numerical cross-check):

| test | content | result |
|---|---|---|
| T1 | feasible moment-like raw SDP + homogenized direct feasible point; CLARABEL `Solved`, recover raw point `x/tau` | pass |
| T2 | pure PSD infeasible `[[1,x],[x,-1]]`; exact Farkas `Z=diag(0,1)`, margin `-1`; CLARABEL `PrimalInfeasible`, `b^Tz≈-1` | pass |
| T3 | mixed equality+inequality+PSD infeasible; exact dual uses all three multipliers, margin `-1/5` | pass |
| T4 | homogenized m-like toy with `p<=0` and strict direct Farkas `y_E=1,y_N=-1,λ=1,Z=0`; exact direct↔max-p mapping `D=0`; CLARABEL `PrimalInfeasible`; symbolic slack identity `<Y,s(ξ)>=y_N` | pass |
| T5 | degenerate case: raw `x=0` feasible, direct `p=1` infeasible, but only non-strict ray `y_N=0`; CLARABEL `NumericalError`; demonstrates why strictness/Slater matters | pass |
| T6 | literal affine-interface builder `build_direct_from_affine` shape/sign check | pass |
| T7 | rejection controls: negative `λ`, positive margin rejected | pass |

Run command (pinned Python / env):

```bash
cd research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/runs/round1/pod1_quantum_upper/agents/qd-p1-w06
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/run_selftests.py
```

As-built structural validation:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/validate_asbuilt_m11.py
```

---

## 7. Limits of this deliverable

* No `alpha*(C7⊠²) <= 10` proof; no Farkas certificate for the K-lift; the
  lead-provided SCS diagnostics indicate the direct `p=1` slice is feasible
  for the current model, so no exclusion exists for it.
* No full-size rational certificate is produced or verified here.
* The exact harness is small-dimension; production rationalization/
  interval arithmetic and full-scale PSD Cholesky verification belong to
  Pod 5/6.  The interface and exact algebraic identities are the contribution.
* `selftest.json` records CLARABEL statuses as numerical evidence only; only
  exact `Fraction` verdicts are treated as proofs in the selftests.
