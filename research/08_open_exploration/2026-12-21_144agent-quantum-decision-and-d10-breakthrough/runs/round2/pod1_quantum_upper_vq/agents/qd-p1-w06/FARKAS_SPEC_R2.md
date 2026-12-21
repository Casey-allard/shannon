# `FARKAS_SPEC_R2.md` — exact Farkas formulation and Pod-6 `rational_farkas`
# encoding for the V_Q-strengthened degree-4 model

**Agent:** `qd-p1-w06` (Pod 1 Round 2, task-41, tree `tree-a7e8c2de89848c9d`).
**Status:** exact formulation + reference encoder + exact Fraction self-tests
accepted by `checks/verify_rational_farkas.py` **v1.1.0**. **No certificate
exists for the actual VQ model and none is claimed**; the corrected VQ model
appears feasible near `p ~ 1/49` (SCS diagnostics only).

## 1. VQ model and corrected-sign conventions

Full reduced model (`VQ_MODEL_INTERFACE.md`, corrected -R export of
2026-12-21T16:23:35Z; manifest
`model/VQ_MODEL_SHA256.json` sha256
`ab7f1a54f797dcd96af02f43ed2bf7fe09cd1e85b15e454edf5022014ebe7b8a`):

```
x in R^4957 = (old 392, X 20, E 1463, T 3082)
E x = 0                       (749 independent exact equality rows)
A_ineq x + s = b_ineq, s >= 0 (44 rows; b_ineq[1] = 1 encodes 49 p <= 1)
B_k(x) = S0_k + sum_i x_i S_{k,i} >= 0,   k = 0..31
p = c^T x = x_0 = tau(A_i^u),  c = e_0
```

32 blocks in `VQ_psd_labels.json` order, realified dims
`[42,20,12,6,24,12,24,12,48,24,50,49,84,40,24,12,48,24,48,24,96,48,84,40,24,12,48,24,48,24,96,48]`,
total PSD svec rows 33,048. `S0_k` is nonzero only at
`old:M2_triv` entry `(0,0) = 1`. The corrected export stores PSD rows `A=-R`
so the conic slack is `b-Ax = +svec(B_k(x))`; the initial +R sign was
withdrawn. Exact rational coefficient data is exported by `qd-p1-w03` in
`model/VQ_exact_rational_*` (Gaussian-integer isotypic basis; reduced z model
4208 variables with coefficient numerators over denominator 8). Floats must
not enter a rational certificate: the float w06/D4 basis contains
`sqrt(2), sqrt(10)` factors, so exact rational blocks (or their rational
congruence) are mandatory.

## 2. Direct m=11 exclusion / homogeneous cone

Introduce `t = tau(1)` and variables `xi = (x,t)`:

```
C_VQ = { (x,t): E x = 0,  b_ineq t - A_ineq x >= 0,
                 t S0_k + sum_i x_i S_{k,i} >= 0  for all k }.
```

`C_VQ` is a closed convex cone. An `m=11` quantum protocol gives a feasible
symmetry-averaged moment vector with `p = 1/(49 d) > 0`; any `C_VQ` point with
`p>0` scales by `1/p` to one with `p=1`, and `p=1` forces `t >= 49 > 0` from
`b_ineq[1] t - (A_ineq x)_1 = t - 49 p >= 0`. Hence

```
m=11 excluded  <=>  C_VQ ∩ { x_0 = 1 } = ∅  =>  alpha*(C7⊠2) <= 10,
```

and with the classical lower bound `alpha*(C7⊠2) >= 10`, equality 10.
No max-p objective is used. The raw `t=1` affine system has `x=0` feasible
(`E0=0`, slack `b_ineq>=0`, `S0>=0`), so a Farkas certificate for the raw
unnormalized system cannot exist.

**(Raw max-p dual relation.)** A raw dual point `(y,λ,Y)` with
`Aeq^T y + Aineq^T λ - sum_k <Y_k,S_{k,i}>_F = c_i = 0` and
`D = y^T b_eq + λ^T b_ineq + sum_k <Y_k,S0_k>_F < 0` would be a Farkas
certificate for the raw *unnormalized* system, which is impossible because
x=0 is feasible (indeed `b_ineq>=0`, `S0>=0` and `λ,Y>=0` force `D>=0`).
The correct exclusion is the **normalized homogenized** Farkas condition
below, with the `y_N c` term (equivalently `y_N` on normalization `p=1`).

## 3. Exact Farkas certificate

Write the homogenized primal in standard conic form `A z + s = b`,
`z = (x,t)`, `s in K` (PSD + nonnegative slacks). A strict Farkas witness is
`(y_E, lambda, Y_k, y_N)` with `lambda >= 0`, `Y_k >= 0`, `y_N < 0`:

```
for every i:  (E^T y_E)_i + (Aineq^T lambda)_i + y_N c_i
                - sum_k <Y_k, S_{k,i}>_F = 0
tau row:      - y_E^T b_eq - lambda^T b_ineq
                - sum_k <Y_k, S0_k>_F = 0
objective:    y_N < 0  (scale to y_N = -1)
```

(Here `b_eq=f=0`; `<.,.>_F` is the full Frobenius inner product, i.e.
`diag Y_kk S_kk + 2 sum_{a<b} Y_ab S_ab`.) Equivalently, setting `y_N=-1`:
the x-stationarity RHS is `c = e_0` and the tau row RHS is `0`. Dividing by
`-y_N>0` gives the raw max-p dual with objective `D=0` exactly (the tau row
is `D=0`). Sufficiency is unconditional: if a feasible protocol existed, its
normalized point would satisfy `0 <= <witness, slack> = y_N < 0`, a
contradiction. A non-strict ray `y_N=0` proves nothing; strict `y_N<0` is
required. For the converse (infeasible ⇒ strict witness) a closed-image /
Slater qualification or facial reduction is needed; here only a verified
witness would be used, so no converse is assumed. The present VQ model
apparently has feasible `C_VQ ∩ {x_0=1}`, so by weak duality no strict
witness exists for it.

## 4. Pod-6 `rational_farkas` encodings (two equivalent orientations)

Pod-6 verifier: `checks/verify_rational_farkas.py` v1.1.0 (sparse-aware).
System format: PSD block variables `X_b`, free scalars `z_v`, equations
`sum_b <C_{b,k},X_b> + sum_v F_{v,k} z_v = rhs_k`.

### (B) Dual-feasibility / stationarity form — practical for the full model

This is the orientation recommended by `qd-p1-w10` and made practical by
v1.1.0 sparse coefficients.

* PSD blocks: `Y_<label>` (32 blocks, sizes `d_k`), then `lambda_000`..`lambda_043`
  (44 1x1 blocks).
* Free variables: `y_eq_000`..`y_eq_748` (749 equality multipliers), sparse
  coefficient encoding `{"name": "y_eq_000", "sparse": [[row, rational], ...]}`.
* Equations `L = n+1 = 4958`: rows `0..n-1` are x-stationarity, row `n` is
  tau stationarity:

```
row i (0<=i<n):
  sum_k <-S_{k,i}, Y_k>_F + sum_l Aineq[l,i] lambda_l
    + sum_r E[r,i] y_eq_r = c_i                 (c_0=1, c_i=0 for i>0)
row n:
  sum_k <-S0_k, Y_k>_F - sum_l b_ineq[l] lambda_l
    - sum_r b_eq[r] y_eq_r = 0
```

* Certificate: `claim_type="feasibility_certificate"`,
  `certificate.kind="feasibility_primal"`, `certificate.blocks` = Y_k and
  lambda_j matrices, `certificate.free_values` = y_eq. `reconstruction.map` =
  `L` empty rows, `reduced_y=[]` (v1.1.0 accepts `R=0` for feasibility-only
  manifests).
* This is exactly the strict Farkas witness with `y_N=-1` substituted.
  `checks/verify_rational_farkas.py` acceptance means all PSD blocks and all
  stationarity equations hold exactly; Pod-6 then binds the system hashes to
  the exact C7⊠² model.

**Ordinary raw-D/unnormalized trap (must not be used).** Dropping the `c_i`
RHS and requiring a negative `D` on the tau row (`-D = rhs_norm > 0`) is
*not* equivalent: because `b_ineq >= 0`, `S0 >= 0`, `lambda >= 0`, `Y >= 0`,
such a D is always `>= 0`, so the system has no feasible point and can never
accept a genuine exclusion certificate. Any packaged system with `rhs_i=0`
for all stationarity rows and `rhs_norm>0` in the last row must be corrected
to the normalized equations above (see `outputs/ALIGNMENT_NOTE_w10.md`).

### (A) Homogenized primal feasibility / native exclusion form

* PSD blocks: `S_<label>` (32 PSD slack variables), then
  `ineq_slack_<l>` (44 1x1 slacks). Free variables: `x:<name>` for the n
  moment variables plus `tau`.
* Row order (w13 §5.2): PSD block entries (upper triangle row-major; 33,048),
  then 749 equalities, 44 inequalities, then normalization;
  `L = 33048+749+44+1 = 342`? No: `33842`.
  * PSD entry `(k,a,b)`: `<C_{ab}, S_k> - sum_i S_{k,i}[ab] x_i - S0_k[ab] t = 0`,
    where `C_aa=e_ae_a^T`, `C_ab=(e_ae_b^T+e_be_a^T)/2` (`a<b`).
  * equality r: `E_r x - b_eq,r t = 0`;
  * inequality l: `ineq_slack_l + Aineq_l x - b_ineq,l t = 0`;
  * normalization: `c^T x = 1` (`rhs=1`; all other rhs 0).
* Certificate: `claim_type="exclusion_certificate"`,
  `certificate.kind="infeasibility_farkas"`. From `(Y,lambda,y_eq,y_N=-1)`:
  `y_{k,aa}=Y_k[a,a]`, `y_{k,ab}=2Y_k[a,b]` (`a<b`), `y_eq`, `lambda`,
  `y_norm=y_N`; `reconstruction` map rows `[[y_k]]`, `reduced_y=[1]`.
  Pod-6 computes `S_b=sum y_k C_{b,k}=Y_k` PSD and `obj=y_N<0`.
* For the full VQ model this orientation has ~2.6M mostly empty coefficient
  slots and larger JSON; the dual-feasibility orientation (B) is the
  production form. Orientation (A) is verified in selftests and is the
  literal exclusion-certificate semantics.

## 5. Selftests (`outputs/selftest.json`, fast, all pass)

Synthetic exact rational VQ-like model: n=2 `x=(p,q)`, equality `p-t=0`,
inequalities `q>=t`, `p>=0` (export `Aineq=[[0,-1],[-1,0]]`,
`b_ineq=[-1,0]`), blocks `B1=2x2` with `B_p=[[1,0],[0,0]]`,
`B_q=[[0,1],[1,0]]`, `B2=3x3` zero; `c=e_p`. Exact Farkas witness:
`Y1=[[1/5,-3/5],[-3/5,2]] PSD`, `Y2=diag(0,0,1)`, `lambda=[6/5,0]`,
`y_eq=[6/5]`, `y_N=-1`; independent Fraction stationarity checks are 0.
Results:

| test | result |
|---|---|
| exact Farkas stationarity (x and tau), `y_N=-1` | pass |
| dual-feasibility Pod-6 manifest (`feasibility_primal`) | `ok=true`, `accepted=true`, 0 failed checks |
| primal-infeasibility Pod-6 manifest (`infeasibility_farkas`) | `ok=true`, `accepted=true`, 0 failed checks |
| non-PSD `Y` negative control | rejected (`accepted=false`) |
| non-stationary `y_eq` negative control | rejected |
| positive `y_N` in manifest builder | raises ValueError |
| JSON model round-trip / system hash equality | pass |
| `--hash-system` CLI agrees with local canonical hashes | pass |

Fixture bundles and raw verifier reports:
`outputs/selftest_vq_like/{dual_toy,primal_toy,bad_psd,bad_yeq}.*`.

## 6. Honest status of the actual VQ model

* **No exact Farkas certificate exists yet**; no Pod-6 accepted exclusion
  manifest for the actual model exists.
* Corrected-sign SCS diagnostics (lead/w17, iter 250 after the -R erratum)
  still reach `p ~ 0.0204`, consistent with `C_VQ ∩ {p=1}` being feasible
  (near the degree-3 `1/49 = 0.020408...` value). The earlier `p=1.70e-4`
  VQ lead was from the invalid +R export and is withdrawn. Hence no strict
  Farkas witness exists for this model and none is claimed.
* Exact rational blocks are now available from `qd-p1-w03`
  (`model/VQ_exact_rational_*`); `qd-p1-w10` owns final packaging. Our
  generator consumes exact rational model JSON and emits both orientation
  systems/manifests; it does not fabricate a certificate.
* `alpha*(C7⊠²) in {10,11}` remains open; no corridor move.

## 7. Files

* `scripts/farkas_encoding_vq.py` — exact rational model, dual/primal Pod-6
  system builders, manifest builder from `(Y, lambda, y_eq)`, canonical
  hashes, bundle writer, verifier CLI runner.
* `scripts/run_selftests_vq.py` — fast exact selftest harness (ran, pass).
* `outputs/selftest.json`, `outputs/selftest_vq_like/**` — evidence.
* `outputs/ALIGNMENT_NOTE_w10.md` — disk coordination note on the w10
  normalization discrepancy.
* `README.md`, `submission.json`, this spec.
