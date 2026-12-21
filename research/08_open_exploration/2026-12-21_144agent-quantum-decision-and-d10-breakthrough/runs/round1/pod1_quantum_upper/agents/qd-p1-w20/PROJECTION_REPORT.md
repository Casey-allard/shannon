# PROJECTION_REPORT — C7 projection-operator theorem (qd-p1-w20)

**Task.** Pod 1 Gap Lemma sub-track, projection-operator theorem. For orthogonal
projections `P_0,...,P_6` on `C^d` with cyclic `P_b P_{b+1}=0` (indices mod 7),
decide:
(A) rank bound `sum_b rank P_b <= 3d`;
(B) operator bound `sum_b P_b <= 3I` (conjectured from the d=4 equality
`[1,2,2,2,1,2,2]` with `sum P_b = 3I`).

**Bottom line.**

| Statement | Status |
| :--- | :--- |
| `sum_b rank P_b <= 3d` for all `d >= 1` | **PROVED** (inertia bound; also gives `alpha_p(C7)=3` exactly) |
| Equality `sum_b rank P_b = 3d` attained for every `d` | **PROVED** (classical independent set direct-summed; prior d=4 pattern is another equality point) |
| `sum_b P_b <= 3 I` for `d >= 4` | **FALSE** — explicit **exact rational** counterexample in `d=7` (`max eigenvalue = 22/7 > 3`) |
| `d=3` | operator bound also **FALSE** (algebraic cyclotomic witness with `lambda_max = theta(C7) = 3.317667... > 3`; see remark) |
| Rank bound alone `=>` strip inequality via uniform `H` | **TRUE for the projection subfamily only** (7 messages, one projection per column); full multi-message `R_i^b` subspace lemma and non-uniform `H` remain **OPEN** |
| Projection subfamily reducible to general PSD effects | **No reduction proved**; projections are a proper subfamily, general strip inequality remains open |

No claim on `alpha*(C7^2) in {10,11}` is made. This note neither proves nor
refutes the Gap Lemma.

Files: `scripts/projection_theorem.py`, `outputs/projection_theorem.json`,
`README.md`, `submission.json`.

Environment used:
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/projection_theorem.py`
(runs in ~0.2 s; exact `Fraction`/int arithmetic for the certificates, numpy only
for an independent float cross-check; no `__pycache__`/`.pyc`).

---

## 1. Rank bound: proved for all d >= 1 (closes the d >= 4 case)

### 1.1 The theorem used (projective packing / inertia bound)

For a graph `G=(V,E)` a *projective packing* assigns orthogonal projections
`P_v` on `C^d` to vertices with `P_u P_v = 0` whenever `uv in E`; its value is
`(1/d) sum_v rank P_v`, and `alpha_p(G)` is the supremum of values over all
`d`. Wocjan–Elphick, *An inertial upper bound for the quantum independence
number of a graph*, arXiv:1808.10820, Theorem 2, prove for every Hermitian
weighted adjacency matrix `W` of `G` (zero diagonal, support on `E`):

```
alpha_p(G) <= n0(W) + min{ n+(W), n-(W) }.
```

The proof is short and self-contained: the vectors `e_v ⊗ psi_{v,k}`
(orthonormal eigenbasis `{psi_{v,k}}` of `ran P_v`) span a subspace of
`C^{|V|} ⊗ C^d` of dimension `sum_v rank P_v` that is **totally isotropic**
for the Hermitian form `W ⊗ I_d`, because the `e_v⊗psi` are mutually
orthogonal and `(W⊗I)(e_u⊗psi_{u,k})=(W e_u)⊗psi_{u,k}` pairs with
`e_v⊗psi_{v,l}` to `W_{uv}<psi_{u,k},psi_{v,l}>`, which vanishes for `u=v`
(`W_{vv}=0`), for adjacent `uv` (range orthogonality), and for non-adjacent
`uv` (`W_{uv}=0`). The maximal totally isotropic dimension of a Hermitian form
with inertia `(n+,n0,n-)` is `n0 + min(n+,n-)` (Sylvester normal form).

### 1.2 Exact inertia of `C7`

Take `W = adjacency(C7)`. Its characteristic polynomial is
`(x-2)(x^3+x^2-2x-1)^2` (verified exactly by comparing `det(xI-A)` with the
polynomial at `x=0..7` over `Fraction`). For `f(x)=x^3+x^2-2x-1`:

```
f(-2)=-1, f(-1)=+1, f(0)=-1, f(1)=-1, f(2)=+7
```

so `f` has one root in `(-2,-1)`, one in `(-1,0)`, one in `(1,2)`; being
cubic these are all roots: two negative and one positive. Together with the
simple root `x=2 > 0`, the exact inertia is

```
(n+, n0, n-) = (3, 0, 4).
```

Hence `alpha_p(C7) <= 3`, i.e. for every `d >= 1` and all orthogonal
projections with `P_b P_{b+1}=0`:

```
sum_{b=0}^{6} rank(P_b) <= 3 d.
```

Because `rank P_b = Tr P_b`, this is exactly the trace strip inequality
`(1/d) sum_b Tr P_b <= 3` for the projection subfamily.

### 1.3 Sharpness

`alpha_p(C7) = 3` is attained at `d=1` by the classical independent set
`P_0=P_2=P_4=1`, `P_1=P_3=P_5=P_6=0` (`sum rank = 3 = 3d`). Direct-summing `d`
copies gives `sum rank = 3d` and `sum P_b = 3I_d` in every dimension `d`.
(The prior explicit `d=4` pattern `[1,2,2,2,1,2,2]` with `sum P_b=3I` is
another equality point.) So both `3d` and the rank theorem's constant are
sharp. The earlier positive orthogonality-defect floor (~0.3466) in
Riemannian searches is consistent: excess patterns cannot exist, and the
inertia proof explains it without nonconvex search.

---

## 2. Operator bound `sum_b P_b <= 3I` is FALSE (rational counterexample, d=7)

Let `U` be the cyclic right shift on `Q^7`, `(Ux)_k = x_{(k-1) mod 7}`, and

```
w = (4, 15, -5, 15, 0, 5, 10).
```

Then:

* `Q(w) := sum_k w_k w_{k-1} = 4*10 + 15*4 + (-5)*15 + 15*(-5) + 0*15 + 5*0 + 10*5 = 0`
  (i.e. `w^T U w = 0`);
* `sum_k w_k = 44`, `||w||^2 = 616`;
* `P = |w><w| / 616`, `P_b = U^b P U^{-b}` for `b = 0..6`.

Exact certificate (`Fraction` arithmetic in `scripts/projection_theorem.py`,
all checks `true`):

1. each `P_b` is Hermitian and `P_b^2 = P_b` (rank 1, `Tr P_b = 1`);
2. `P_b P_{b+1} = <w,Uw>/616 * U^b |w><w| U^{-(b+1)} = 0` for all `b` mod 7,
   since `w^T U w = 0`;
3. `sum rank P_b = 7 <= 3*7 = 21` (rank bound holds — no contradiction);
4. for `e = (1,...,1)/sqrt(7)`:
   `<e, (sum_b P_b) e> = (sum_k w_k)^2 / ||w||^2 = 44^2/616 = 22/7 > 3`.

Therefore `sum_b P_b` is **not** `<= 3 I_7`. (Float cross-check: largest
eigenvalue `3.1428571428571423 = 22/7`.) The same `P_b` show the conjecture
`sum_b P_b <= 3I` is false for every `d >= 4` after direct sum with zero
projections.

The counterexample has a transparent mechanism: the cyclic shift averages
`P` over its orbit, so `sum_b P_b` commutes with `U`; its eigenvalue on the
trivial Fourier mode is the squared correlation `(sum w)^2/||w||^2`. The
constraint `w^T U w=0` (adjacent orthogonality) does not prevent this
correlation from exceeding 3. Trace of `sum_b P_b` stays `7`, far below `3d`.

**Remark (d=3, algebraic, `theta(C7)` eigenvalue).** A minimal-dimension
counterexample exists over `Q(zeta_7, sqrt(2c))`, `c = cos(pi/7)`:
`U = diag(1, zeta^3, zeta^4)` on `C^3` and `w = (sqrt(2c), 1, 1)` (so
`w^* w = 2(1+c)`, `w^* U w = 2c + zeta^3 + zeta^4 = 0`), `P_b = U^b |w><w|U^{-b}/||w||^2`.
In the `U` eigenbasis `sum_b P_b = diag(7c/(1+c), 7/(2(1+c)), 7/(2(1+c)))`,
whose top eigenvalue is exactly the Lovasz theta
`theta(C7) = 7c/(1+c) = 3.317667207... > 3` (exact since
`pi/7 < pi/6 => c > sqrt(3)/2 > 3/4`). This shows the operator bound fails
already in `d=3`; the `d=7` rational witness above is the primary exact
certificate and responds directly to `d >= 4`.

---

## 3. Does the rank bound imply the strip inequality via uniform H?

The prior R2-B reduction (w07, read-only) is exact: for uniform `H = I_d/d`
(`Tr H = 1`), fixed strip row-pair `a`, column effects
`S_i^b = A_i^{(a,b)} + A_i^{(a+1,b)} >= 0`, ranges `R_i^b = ran S_i^b`,
`V_i = sum_b R_i^b`, one has `0 <= B_i := sum_b S_i^b <= H = I_d/d`, hence
`Tr B_i <= rank(B_i)/d <= dim(V_i)/d`, and therefore

```
Tr V_{P_a} = sum_i Tr B_i <= (1/d) sum_i dim V_i.
```

* **Projection subfamily (7 messages, one projection `P_b` per column `b`):**
  here `R_i^b = 0` unless `i=b`, `V_b = ran P_b`, `sum_i dim V_i = sum_b rank P_b`.
  The rank theorem of §1 gives `sum_b dim V_b <= 3d`, hence
  `Tr V_{P_a} <= 3`. So the rank bound **does** imply the strip inequality for
  this uniform-H projection ansatz (the "one-message-per-column projection
  probe" of Round 1).
* **General multi-message family (`m=11`, arbitrary column ranges `R_i^b`):**
  the sufficient lemma `sum_i dim V_i <= 3d` is **not** implied by the cyclic
  7-tuple rank bound: there `i` ranges over the 11 protocol messages and each
  `V_i` may span several columns with only cross-message/adjacent-column
  orthogonality. The inertia argument applies to one subspace per vertex of
  `C7`, not to this larger configuration. Status: **open** (no proof, no
  counterexample found here).
* **Non-uniform `H`:** the inequality `Tr B_i <= dim(V_i)/d` uses the uniform
  eigenvalue cap `1/d` and fails for non-uniform `H`; the rank bound alone
  does not prove the strip inequality there. Status: **open**.
* **Projection subfamily vs general PSD effects:** projections are a proper
  subfamily of the general strip effects `X_i^b >= 0` with `sum_b X_i^b <= I`
  and `X_i^b X_j^{b'} = 0` (`i != j`, `|b-b'|_7 <= 1`). The general effects are
  not projections; no dilation/reduction to the projection theorem is proved
  here, and the projection rank theorem must not be quoted as a proof of the
  general strip inequality or of `alpha*(C7^2) <= 10`. (Conversely the
  operator-level failure in §2 only refutes the stronger conjecture
  `sum_b P_b <= 3I`; it does not affect the rank/trace statement.)

---

## 4. What changed relative to prior state

* Prior (R2, w08/w10): rank bound proved only `d<=3`, open for `d>=4`;
  operator bound `sum P_b<=3I` observed at the `d=4` equality point and
  conjectured. **This report proves the rank bound for all `d` (inertia
  theorem applied to `C7`) and disproves `sum P_b<=3I` with an exact rational
  `d=7` counterexample.**
* The `d=4` equality family is not evidence for the operator inequality: the
  operator inequality fails whenever the averaged projection has spectral
  weight `>3/7` on one Fourier mode, which the `d=7` rational witness realizes
  (`22/7 > 3`); the rank/trace inequality remains true and sharp.

## 5. Evidence ledger

| Claim | Evidence |
| :--- | :--- |
| `charpoly(C7)=(x-2)(x^3+x^2-2x-1)^2`; inertia `(3,0,4)` | exact `Fraction` det vs polynomial at `x=0..7`; rational sign changes |
| `alpha_p(C7) <= 3`, so `sum rank P_b <= 3d` for all `d` | inertia bound theorem + inertia `(3,0,4)` |
| equality `sum rank = 3d` all `d` | `d=1` independent-set solution direct-summed; verified `d=1..8` |
| `sum P_b <= 3I` false, `d=7` rational | `w=(4,15,-5,15,0,5,10)`, `Q(w)=0`, exact idempotence/orthogonality, `<e,Se>=22/7>3` |
| uniform-H projection subfamily `Tr V_P <=3` | R2-B + rank theorem |
| general multi-message subspace lemma / non-uniform H / PSD reduction | open; no claim |
