# Independent POVM search for an m=11 entanglement-assisted code on C7^2

Author: povm-searcher. Team task: `task-9` (timeline tree `tree-b790fff5a1364df6`).
Artifacts: `checks/povm_search.py`, `results/povm_search.json` (this note is the only other write).

**Bottom line.** No m=11 entanglement-assisted zero-error code on C7^2 was found by the
CPU numerical search in local dimensions 3–6. The smallest orthogonality residual reached
was `Fo = 0.312592` (warm-started r=4); feasibility requires `Fo = 0`. This is **negative
numerical evidence only, not a certified exclusion**: the search is a nonconvex local
optimization over a restricted parametrisation and a finite number of restarts. The
Lovasz theta bound (`floor(theta)=11`) and the known classical value (`alpha=10`) leave
m=11 logically open; the arXiv:1810.00744/Cubitt operator definition is the one used.

## 1. Exact operator condition (arbitrary shared pure state, general POVMs)

Let the shared state be pure, `|psi>_{AB}`, with Schmidt rank r and Schmidt representation

```
|psi> = sum_{k=1}^r sqrt(lambda_k) |k>_A |k>_B,   lambda_k > 0,  sum_k lambda_k = 1.
```

Write `rho = diag(lambda_1,...,lambda_r)` on the common support (identified via the Schmidt
bases). Let Alice, for message `i in [m]`, use a POVM `{A_i^u}_{u in V(G)}` on the support
(`A_i^u >= 0`, `sum_u A_i^u = I_r`); components outside the support are irrelevant and can
be compressed away. Bob's unnormalised residual states are

```
beta_i^u = Tr_A[ (A_i^u (x) I_B) |psi><psi| ],
```

whose matrix elements in the Schmidt-aligned basis are
`(beta_i^u)_{ab} = sqrt(lambda_a lambda_b) (A_i^u)_{ba}`. Hence, as an equality of
operators on the support,

```
beta_i^u = rho^{1/2} (A_i^u)^T rho^{1/2}.
```

Let `G=C7^2` be the confusability graph: distinct vertices are confusable iff adjacent,
and a vertex is confusable with itself. The Cubitt–Leung–Matthews–Winter zero-error
condition (equivalently the entanglement-assisted homomorphism definition of
Li–Zuiddam, arXiv:1810.00744) is

```
beta_i^u beta_j^v = 0     for all i != j and all confusable (u,v)  [u = v or {u,v} in E(G)].   (Z)
```

Since `rho` is positive definite on its r-dimensional support, (Z) is equivalent to

```
(A_i^u)^T rho (A_j^v)^T = 0     <=>     A_j^v rho A_i^u = 0
```

after transposing; because this holds for every ordered pair `i != j`, we may swap the
message labels and write the convenient symmetric form
`A_i^u rho A_j^v = 0` for all `i != j` (and likewise
`Tr[rho A_i^u rho A_j^v]=0`). The trace equivalence uses positivity: for PSD X,Y,
Tr(XY)=0 implies XY=0. The transpose is essential in the displayed derivation; the frame
search itself works directly with `beta`, so it is unaffected.
In the maximally entangled case `rho = I_d/d` (and only then, in general),

```
(Z)  <=>  A_i^u A_j^v = 0  <=>  Tr(A_i^u A_j^v)=0.
```

If `A_i^u` are also projections this is the projective/quantum-homomorphism setting
(`K_m ->_q overline{G}`); the corresponding quantum independence number is
`alpha_q(C7^2)=10` (Mančinska–Roberson; Hales's classical construction gives the matching
lower bound 10). Thus an m=11 code would have to be genuinely noncommuting, and must use non-projective
POVMs and/or a non-uniform reduced state (non-maximally-entangled shared state).

### 1.1 Careful reading of the brief's "receiver POVM elements E_g"

The task brief mentions "receiver POVM elements `E_g` attached to vertices `g`; for
nonadjacent distinct `g,h` they must be orthogonal on the support of the reduced state".
That is not the α* feasibility condition, and the orientation is the opposite of the
confusability convention. The exact α* condition has **two indices** — message `i` and
vertex `u` — and orthogonality is imposed **across different messages** and for
**confusable** vertices (`u=v` or `u~v` in G), namely (Z)/(Z'). There is no orthogonality
requirement between two outcomes of the same message in a general POVM.

If instead one imposes an orthogonality condition on a *single* POVM `{E_g}` on Bob's
space, the correct arbitrary-state ("on the support of the reduced state") version for a
pure purification `|psi>` with Bob marginal `rho_B` is

```
(I (x) E_g)|psi>  perp  (I (x) E_h)|psi>
<=> <psi|(I (x) E_h E_g)|psi> = 0
<=> Tr(rho_B E_h E_g) = 0.                                                                  (P)
```

The *stronger on-support operator orthogonality* condition `E_h rho_B E_g = 0` implies (P),
but is not equivalent to it: for `rho_B=|+><+|`, `E_h=|0><0|`, `E_g=|1><1|` on `C^2`,
(P) holds (`E_hE_g=0`) while `E_h rho_B E_g=(1/2)|0><1| != 0`. For maximally entangled
`rho_B=I/d`, (P) becomes `Tr(E_h E_g)=0` (and `E_h E_g=0`), i.e. the familiar
`tr(E_g E_h)=0` statement. But a single vertex-indexed POVM with only (P) does not encode
m messages; it belongs to the state-weighted orthogonal-packing / `beta*`-type relaxation
studied in the Mergen preview, not to the exact α* problem. In particular `beta* !=
alpha*`; nothing in this note computes `beta*` or conflates it with α*.

### 1.2 Exact reductions for the search

1. **Rank-one WLOG.** If `{beta_i^u}` is feasible, decompose each PSD `beta_i^u` into
   rank-one PSD summands. Every summand has range inside `range(beta_i^u)`, so
   cross-products of summands from different messages at confusable vertices remain
   zero, and the sums over u still equal `rho` for every message. Hence feasibility is
   unchanged if each `beta_i^u` is rank one (or zero):
   `beta_i^u = w_i^u (w_i^u)^*`, `w_i^u in C^r`. The condition becomes
   `(w_i^u)^* w_j^v = 0` for `i != j`, `u` confusable `v`, and
   `sum_u w_i^u (w_i^u)^* = rho` for every i.
2. **Frame form.** Let `W_i` be the 49 x r matrix with rows `(w_i^u)^*`; then
   `W_i^* W_i = rho` for all i and `M o (W_i W_j^*) = 0` for all i != j, where M is the 0/1
   mask of the 441 ordered confusable pairs (49 vertices x closed neighborhood of size 9).
   In the frame-exact parametrisation `W_i = Q_i diag(lam)` with `Q_i^* Q_i = I_r` and
   `rho = diag(lam^2)` (after diagonalising rho by a common unitary), feasibility is
   `Fo = 0` for `Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2`.
3. **Rank-one + Schmidt-basis POVM form.** `A_i^u = rho^{-1/2} beta_i^u rho^{-1/2}`;
   for rank-one beta this is a rank-one POVM on the support:
   `A_i^u = |rho^{-1/2} w_i^u><rho^{-1/2} w_i^u|`. Condition (Z') reads
   `A_i^u rho A_j^v = 0`; in terms of the unit vectors `v_i^u = rho^{-1/2} w_i^u`,
   `sum_u |v_i^u><v_i^u| = I_r` and `v_i^{u*} rho v_j^v = 0` (rho-orthogonality) for
   i != j and confusable u,v.

## 2. Certified facts (independent of the hidden theorem)

From `checks/povm_search.py` (HiGHS MILP + Clarabel SDP, both run CPU-only):

| Quantity | Value | Status |
| :--- | :--- | :--- |
| `alpha(C7^2)` | 10 | exact integer optimum (MILP), plus explicit independent set |
| `theta(C7^2)` | 11.0069157247... (closed form `(7cos(pi/7)/(1+cos(pi/7)))^2` = 11.0069156990...) | SDP optimal (Clarabel) |
| `floor(theta)` | 11 | - |
| `alpha_q(C7^2)` | 10 | known literature (Mančinska–Roberson; Hales), not re-proved here |

Consequences:

* `10 <= alpha*(C7^2) <= 11` by the classical 10-code and Beigi's theta bound
  (also cited in the prior campaign summary). Theta alone cannot decide m=11.
* Maximally entangled + projective strategies cannot reach 11 (known `alpha_q=10`).
  A hypothetical m=11 code must be genuinely noncommuting, and must use non-projective
  POVMs and/or a non-maximally-entangled state (non-uniform rho). This is why the task's
  non-maximal/general-POVM regime is the right place to look.
* **Commuting/basis-diagonal strategies are certified impossible for m=11** (any
  dimension): suppose all `beta_i^u` are diagonal in one common orthonormal basis
  `{|a>}` and `rho_{aa}>0` on a support coordinate a. For each message i,
  `0 < rho_{aa} = sum_u (beta_i^u)_{aa}` gives a vertex `u_i(a)` with
  `(beta_i^u)_{aa}>0`. If `u_i(a)` and `u_j(a)` were confusable for i != j, then
  `(beta_i^u beta_j^v)_{aa} = (beta_i^u)_{aa}(beta_j^v)_{aa}>0`, contradicting (Z).
  Hence `{u_i(a)}` is an independent set of C7^2, so m <= alpha(C7^2) = 10. This covers
  classical codes, basis-state weighted (non-uniform rho) constructions, and any
  commuting POVM family. (Noncommuting beta's are essential for any m=11 witness.)
* Sanity check: explicit full-rank feasible **m=10** strategies exist in every r=2,...,6:
  with a maximum independent set I={I_0,...,I_9}, message i places `orthonormal basis`
  vectors of C^r on vertices `I_{(i+j) mod 10}`, j=0..r-1, with weight 1/sqrt(r). Shared
  vertices are used by messages with different basis labels, and all other vertex pairs
  are nonconfusable. The script verifies `Fo=0`, `frame error=0` for r=2..6. This shows
  the search objective and parametrisation can represent exact feasible points and
  that m=10 is feasible in the same rank.

## 3. Numerical search and observed objective values

Method (details and code in `checks/povm_search.py`):
frame-exact rank-one parametrisation `W_i = Q_i diag(lam)`, `Q_i^*Q_i=I_r`,
`sum_a lam_a^2=1`; objective `Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2`; Adam
(beta1=0.9, beta2=0.999, lr=0.01, 700 steps per restart, deterministic seeds
20261220+1000 r+s), SVD-polar retraction on each Stiefel factor, positive-sphere
projection for lam. Initial `Q_i`: Haar-like complex Gaussian polar-orthonormalised;
initial lam uniform. One warm-start per r=3,4 begins from the feasible m=10 frame plus
a random 11th orthonormal frame.

Results written to `results/povm_search.json`:

| r | seed/start | initial Fo | best Fo | best lam (approx) |
| :-: | :--- | :-: | :-: | :--- |
| 3 | 20264220 | 6.7526 | 0.866553 | .603,.565,.563 |
| 3 | 20264221 | 6.7769 | 0.845639 | .581,.571,.580 |
| 4 | 20265220 | 5.0371 | 0.689984 | .503,.498,.498,.501 |
| 4 | 20265221 | 5.0626 | 0.500676 | .457,.456,.539,.541 |
| 5 | 20266220 | 4.0475 | 0.483379 | .438,.431,.434,.503,.426 |
| 5 | 20266221 | 4.0406 | 0.484115 | .455,.451,.448,.439,.442 |
| 6 | 20267220 | 3.3641 | 0.395799 | .404,.403,.411,.417,.407,.407 |
| 6 | 20267221 | 3.3708 | 0.398986 | .416,.414,.412,.397,.420,.391 |
| 3 | warm m10+random 11th | — | 0.444830 | — |
| 4 | warm m10+random 11th | — | 0.312592 | — |

Smallest Fo found: **0.312592** (warm-start r=4). No restart approached zero
(`Fo=0` exactly would be a witness; values are O(0.3–0.9)). The json records the full
per-run dictionary including recomputed Fo and orthogonality error. The script exited
normally under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`
(total runtime ~18 s on the CPU host).

Additional exploratory (not committed, not in JSON) checks, for context only:
a free-frame penalised-Adam variant (`F = Fo + F_frame`) reached `Fo~0.15–0.33` but with
`F_frame~1.3–1.4` (not feasible); duplicating a message of a feasible m=10 code is an
exact symmetry stationary point (Fo=2/3) and symmetry-broken restarts fall to
Fo~0.44. These behaved like local minima, not witnesses.

## 4. What this does and does not establish

* **Does:** gives the exact operator constraints for arbitrary shared pure states with
  general POVMs in Schmidt-basis form; certifies that commuting strategies (any
  dimension) cannot reach m=11; certifies the classical/theta baseline
  `alpha(C7^2)=10`, `theta=11.0069...` and explicit full-rank m=10 witnesses for
  r=2..6; documents a reproducible local search in d=3..6 whose smallest orthogonality
  residual is ~0.313 and which found no witness.
* **Does not:** prove that no m=11 code exists, in d=3..6 or in other dimensions. The
  search is nonconvex, local, finite-step, and only explores r=3..6 (no d=1,2; no claim
  about larger supports). Nonzero `Fo` at local minima is not a lower bound on the
  global minimum. No dual/SDP/exact certificate was derived here.
* **Consistency:** the absence of numerical signals is consistent with (but does not
  independently prove) the preprint's claimed `alpha*(C7^2) <= 10` (equivalently
  `alpha*(C7^2)=10`). The claim itself requires the separate proof audit (tasks on the
  operator inequalities and odd-cycle criterion); our independent numerics neither
  confirm nor refute that proof.

If an m=11 witness exists it must be genuinely noncommuting and must use non-projective
POVMs and/or a non-uniform reduced support; a future search could try larger local
dimensions, better global optimisation, or direct construction from a KS-type frame
arrangement on C7^2.
