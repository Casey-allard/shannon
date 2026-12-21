# Gap strip inequality `Tr V_{P_a} <= 3` — final report (`qd-p1-w18`)

**Agent:** `qd-pod1/qd-p1-w18` (Pod 1 Gap Lemma sub-track, Round 1)
**Tree / task:** `tree-a7e8c2de89848c9d` / shared `task-35`
**Write scope:** `runs/round1/pod1_quantum_upper/agents/qd-p1-w18/` only
**Status:** general noncommuting strip inequality for `d >= 4` remains
**OPEN** (no proof, no counterexample). New rigorous reductions and a
literature-based proof of the all-`d` **projection / orthogonal-decomposition**
subcase are below.

---

## 0. Bottom line (honest)

For a general (possibly noncommuting) quantum protocol on `C7 ⊠^2` with local
dimension `d` and any row-pair `P_a = {a,a+1} × Z7`:

* the exact identity `S_a = 7 - 2 Tr V_{P_a}` and `D = sum_a S_a = 49 - 4m
  ≡ 1 (mod 4)` is re-derived and machine-checked (`outputs/strip_identities.json`);
* **NEW (range reduction, all `d`, all `H`):** the strip inequality follows
  from the operator weight bound
  `sum_i Tr(H P_{V_i}) <= 3 Tr H` over ranges `R_i^b = ran C_i^b`; in the
  uniform case `H = I_d/d` it follows from the subspace-dimension lemma
  `sum_i dim(V_i) <= 3d` (the w07 R2-B sufficient lemma);
* **NEW (all-`d` projection theorem, proved via published results):**
  the projective packing number of `C7` is `alpha_p(C7) = 3` (Gribling–de Laat–
  Laurent, arXiv:1708.09696, using PSSTW16; independently confirmed by the
  tracial inertia bound `alpha_p(C7) <= alpha_tr(C7) <= n(A(C7)) = 3`,
  arXiv:2107.02567). This proves the w10 projection-rank conjecture
  `sum_b rank P_b <= 3d` for **all `d >= 1`**, removing the earlier `d <= 3`
  restriction, and extends to per-message *mutually orthogonal* piece
  decompositions (in particular uniform-`H` projection-valued protocols);
* **NEW (direct-sum reduction, partial bound):** the subspace lemma is
  equivalent to a direct-sum subspace arrangement problem, for which we prove
  only the pairwise bound `sum_i dim V_i <= (7/2)d` (recovers the trivial
  trace bound). The step from `7/2 d` to `3d` is not proved;
* commuting/diagonal protocols remain proved (`Tr V_{P_a} <= 3`, prior
  w07 R2-A/w08); general noncommuting PSD effects are open;
* numerical search over strip-local PSD effects/ranges found **no**
  counterexample; one captured targeted run (d=3, m=4, rank-1 pieces per
  message, prescribed rank sum 12) recorded 18 zero-penalty profiles and every
  one had actual `sum_i dim V_i <= 9 = 3d` (the optimizer collapsed
  same-message directions). No explicit `>3d` matrices exist in outputs;
  the run was interrupted by the harness restart at `t=95/120`, so it is
  partial and cannot prove nonexistence.

No `alpha*(C7²) <= 10` claim is made in this seat.

---

## 1. Definitions re-derived from prior reports

Read-only sources used: campaign `COMMON_BRIEF.md`, `TARGETS.md`,
`PRIOR_STATE.md`, `CERTIFICATE_FORMAT.md`, `checks/README.md`;
`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
(background screened); prior campaign
`2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/`
(`ROUPER_REPORT_R2.md` §4; agents `lq-p4u-w07`, `lq-p4u-w08`, `lq-p4u-w10`),
and round-1 `pod4_quantum_alpha/upper/agents/lq-p4u-w07` etc. (read-only).

### Protocol on `C7 ⊠^2`

Vertices `u = (r,c) ∈ Z_7²`; `u ≃ v` when both cyclic coordinate distances
are `<= 1` (same vertex or adjacent/confusable in the strong square).

* `H ∈ M_d(C)`, `H >= 0`, `Tr H = 1`;
* messages `i = 1..m`; effects `A_i^u >= 0` for all `u ∈ Z_7²`;
* `sum_{u ∈ Z_7²} A_i^u = H` for every `i`;
* `A_i^u A_j^v = 0` whenever `i != j` and `u ≃ v`.

### Squares, cliques, strips

* `Q_{a,b} = {a,a+1} × {b,b+1}` (a 2×2 maximal clique), `a,b ∈ Z_7`.
* `V_Q = sum_i sum_{u ∈ Q} A_i^u`,
  `d(Q) = Tr(H - V_Q) = 1 - Tr V_Q`.
* Row-pair strip `P_a = {a,a+1} × Z_7`,
  `V_{P_a} = sum_i sum_{u ∈ P_a} A_i^u`.
* `S_a = sum_{b ∈ Z_7} d(Q_{a,b})`, `D = sum_a S_a`.

### Exact identities (proved and machine-checked)

Each vertex of `C7²` lies in exactly 4 squares; each square belongs to exactly
one row-pair `P_a`; each row-pair contains 7 squares; each vertex of the strip
`P_a` lies in exactly 2 of the strip's 7 squares.

Therefore as operators
\[
  \sum_{b\in Z_7} V_{Q_{a,b}} = 2 V_{P_a}
\]
(each vertex of `P_a` counted exactly twice). Taking traces, using `Tr H=1`:
\[
  S_a = \sum_b \bigl(1 - \operatorname{Tr}V_{Q_{a,b}}\bigr)
      = 7 - 2\operatorname{Tr}V_{P_a}.
\]
Hence
\[
  \operatorname{Tr}V_{P_a} \le 3 \iff S_a \ge 1 .
\]
Summing over row-pairs `P_a` (each square counted exactly once) and using that
every vertex lies in 4 squares:
\[
  \sum_{Q} \operatorname{Tr} V_Q
    = \sum_i \sum_{Q} \sum_{u\in Q} \operatorname{Tr}A_i^u
    = 4 \sum_i \sum_u \operatorname{Tr}A_i^u
    = 4\sum_i \operatorname{Tr} H = 4m,
\]
so
\[
  D = \sum_a S_a = 49 - 4m \equiv 1 \pmod 4.
\]
Consequently `S_a >= 1` for all `a` implies `D >= 7`, hence `D >= 9`
(since `D ≡ 1 mod 4`), hence `m <= 10`. At `m=11`,
`sum_a Tr V_{P_a} = 2m = 22`, so the average strip mass is `22/7 > 3`: a single
violated strip suffices.

Machine check: `scripts/finalize_outputs.py` enumerates all 49 squares and 49
vertices, checks all incidence counts, `D ≡ 1 mod 4`, and the table
`m=0..12`; results in `outputs/strip_identities.json`.

---

## 2. Strip-local reformulation (equivalent local statement)

Fix a row-pair `P_a`. Define for each message `i` and column `b`:
\[
  C_i^b := A_i^{(a,b)} + A_i^{(a+1,b)} \;\ge 0 .
\]
Then:

1. `sum_b C_i^b <= sum_{u ∈ Z7²} A_i^u = H`.
2. `C_i^b C_j^{b'} = 0` for all `i != j` and cyclic `|b-b'| <= 1`:
   every vertex in column `b` of `P_a` is confusable with every vertex in
   column `b'` of `P_a` when `|b-b'|_cyc <= 1`. (With PSD sums, the
   orthogonality of the sums is equivalent to pairwise orthogonality of the
   two-row pieces.)
3. `Tr V_{P_a} = sum_{i,b} Tr C_i^b`.

Conversely any family `C_i^b >= 0` satisfying (1),(2) is realized as a
strip-local configuration by placing `A_i^{(a,b)} = A_i^{(a+1,b)} = C_i^b/2`
on the two rows of the strip (geometry outside the strip is irrelevant to
these constraints). Thus the strip inequality is equivalent to the
**strip-local inequality (SL)**:

> **SL.** For all `d >= 1`, all `H >= 0` with `Tr H = 1`, all finite message
> sets, and all `C_i^b >= 0` (`i` message, `b ∈ Z_7`) with
> `sum_b C_i^b <= H` and `C_i^b C_j^{b'} = 0` for `i != j`, `|b-b'|_cyc <= 1`,
> one has `sum_{i,b} Tr C_i^b <= 3`.

(The converse only gives a strip-local configuration, not automatically a
full 49-site protocol; a counterexample to SL would refute this sufficient
local inequality and the prior reduction route, not necessarily give a full
protocol. No such counterexample was found.)

A weaker but useful version: one may restrict to `H = I_d/d` and
`sum_b C_i^b = H` (then `(d C_i^b)_b` are POVMs for each message).

---

## 3. New Lemma A (range reduction; proved for all `d`, all `H`)

**Lemma A.** Let `H >= 0`, `Tr H = 1`, and let `C_i^b >= 0` satisfy the SL
constraints. Put
\[
  R_i^b := \operatorname{ran} C_i^b \le C^d,\qquad
  V_i := \sum_{b\in Z_7} R_i^b,\qquad
  P_{V_i} := \text{orthogonal projection onto } V_i .
\]
Then
\[
  \sum_{i,b} \operatorname{Tr} C_i^b
  \;\le\; \sum_i \operatorname{Tr}\!\bigl(H P_{V_i}\bigr)
  \;\le\; \sum_i \operatorname{Tr} P_{V_i} = \sum_i \dim V_i .
\]
In particular, for uniform `H = I_d/d`,
\[
  \sum_{i,b} \operatorname{Tr} C_i^b \;\le\; \frac1d\sum_i \dim V_i .
\]

**Proof.** `C_i^b` is supported on `R_i^b ⊆ V_i`, so
`M_i := sum_b C_i^b` satisfies `M_i = P_{V_i} M_i P_{V_i}`. The SL constraint
`M_i <= H` gives, on `ran P_{V_i}`,
`M_i = P_{V_i} M_i P_{V_i} <= P_{V_i} H P_{V_i}`. Hence
`Tr M_i <= Tr(P_{V_i} H P_{V_i}) = Tr(H P_{V_i})`. Summing over `i` gives the
first inequality. The second is `P_{V_i} <= I` and `H >= 0` (or
`Tr(HP) <= Tr P`), and the last is `Tr P_{V_i} = dim V_i`. For
`H = I_d/d`, `Tr(H P_{V_i}) = dim V_i/d`. ∎

**Consequence (sufficient statements).**

* **Weighted subspace inequality (WSSI):** for all `H >= 0`, `Tr H=1`, and all
  ranges `R_i^b <= C^d` with `R_i^b ⟂ R_j^{b'}` for `i != j`,
  `|b-b'|_cyc <= 1`,
  \[
    \sum_i \operatorname{Tr}(H P_{V_i}) \le 3 \operatorname{Tr} H,
    \qquad V_i = \sum_b R_i^b .
  \]
  WSSI implies SL (hence the strip inequality) for all `H`.
* **Subspace dimension lemma (SDL):** for all `d` and all such ranges,
  \[
    \sum_i \dim V_i \le 3d .
  \]
  SDL implies SL for uniform `H = I_d/d` (the w07 R2-B sufficient lemma).
  Here `V_i = sum_b R_i^b` is the span of the message's column ranges over
  all seven columns.

Note Lemma A is an inequality; equality need not hold for nonorthogonal
pieces. For example a single message with two nonorthogonal lines
`R^0, R^1 ⊂ C²` has `dim V_i = 2` but the one-message SDP value
`max Tr(C^0+C^1)` subject to `C^b` supported on `R^b`, `C^0+C^1 <= I`
is strictly below 2 (the dual is `min{Tr Y : Y >= P_{R^b}}`; for lines at 45°
it is `4-2√2 ≈ 1.172`). This is exactly the extra slack that makes the
general PSD problem weaker than the naive dimension count.

---

## 4. New Lemma B (direct-sum form and the `7/2 d` bound)

**Lemma B.** SDL is equivalent to the following direct-sum problem:

> For subspaces `S_i^b <= C^d` with
> (a) `S_i^b ⟂ S_j^{b'}` for `i != j`, `|b-b'|_cyc <= 1`, and
> (b) for each fixed `i`, the sum `sum_b S_i^b` is direct,
> one has `sum_{i,b} dim S_i^b <= 3d`.

**Proof of equivalence.**
(⇒) Given `S_i^b` satisfying (a),(b), set `R_i^b = S_i^b`; then
`V_i = sum_b S_i^b` and, by (b),
`dim V_i = sum_b dim S_i^b`. Apply SDL.
(⇐) Given `R_i^b` satisfying (a), choose for each `i` subspaces
`S_i^b ⊆ R_i^b` such that `⊕_b S_i^b = V_i = sum_b R_i^b` (extend a basis
adapted to the spanning family `{R_i^b}_b`; possible by the standard
matroid/basis selection argument). Then `dim V_i = sum_b dim S_i^b` and the
`S_i^b` still satisfy (a). Apply the direct-sum statement. ∎

**Partial bound (proved).** Assume the direct-sum setup and define
\[
  T_b := \bigoplus_i S_i^b \quad(\text{orthogonal direct sum: }S_i^b \perp S_j^b
  \text{ for } i\ne j \text{ by (a) with } b=b').
\]
Then:

1. `dim T_b = sum_i dim S_i^b <= d`.
2. `T_b ∩ T_{b+1} = 0`. Indeed, let `x = sum_i x_i = sum_j y_j` with
   `x_i ∈ S_i^b`, `y_j ∈ S_j^{b+1}`. For `i != j`, `S_i^b ⟂ S_j^{b+1}` by
   (a); for `i = j` there is no constraint. Pairing with `x_k` gives
   `||x_k||² = <x_k, x> = sum_j <x_k, y_j> = <x_k, y_k>` (the `j != k` terms
   vanish). Similarly `||y_k||² = <x_k, y_k>`. Hence
   `||x_k|| = ||y_k||` and Cauchy–Schwarz equality gives `x_k = y_k`. By (b)
   (directness) `S_k^b ∩ S_k^{b+1} = 0`, so `x_k = y_k = 0` for all `k` and
   `x = 0`.
3. Consequently
   `dim T_b + dim T_{b+1} = dim(T_b + T_{b+1}) <= d` for every `b`.
   Summing over the 7 cyclic edges:
   `2 sum_b dim T_b <= 7d`, i.e.
   \[
     \sum_i \dim V_i = \sum_b \dim T_b \le \frac{7}{2}d .
   \]

This is only the trace/edge bound `3.5 d` (already available from
`P_b + P_{b+1} <= I` in the projection language); it does **not** reach `3d`.
The missing input must use more than pairwise nonintersection of `T_b` and
the internal direct-sum structure of the pieces. Note that pairwise
nontrivial-intersection alone cannot be enough: in `C²` seven distinct lines
have consecutive intersections `0` and dimension sum `7 > 6 = 3d`, so the
message-decomposition constraints in (a)/(b) are essential.

---

## 5. Proved all-`d` subcase: projection packings and orthogonal decompositions

### 5.1 The projection theorem `sum_b rank P_b <= 3d` for all `d` (w10 conjecture)

Let `P_0,...,P_6` be orthogonal projections on `C^d` with
`P_b P_{b+1} = 0` (cyclic). Equivalently choose subspaces `W_b = ran P_b`
with `W_b ⟂ W_{b+1}`. Put `r_b = rank P_b`. The projective packing number of a
graph `G` is
\[
  \alpha_p(G)
   = \sup_{d,\;X_i \text{ projectors on } C^d}
     \frac1d \sum_{i\in V(G)} \operatorname{rank} X_i,
   \qquad X_i X_j = 0\ \text{ for } ij \in E(G)
\]
(Roberson; see Gribling–de Laat–Laurent, *Bounds on entanglement dimensions
and quantum graph parameters via noncommutative polynomial optimization*,
arXiv:1708.09696, eq. (ap)). The following chain is proved there:

* `alpha_p(G) = xi_stab^*(G) <= xi_stab^infty(G)`;
* for vertex-transitive `G`, `xi_stab^infty(G) xi_col^infty(G) = |V(G)|`
  (Lemma `lemtransitive`, proved from the tracial definitions);
* for the odd cycle `C_{2n+1}`, `xi_col^infty(C_{2n+1}) = xi_tr(C_{2n+1})
  = (2n+1)/n` (PSSTW16, Theorem 7.4, quoted in arXiv:1708.09696; for `n=3`,
  `xi_col^infty(C7)=7/3`).

Hence `xi_stab^infty(C7) = 7/(7/3) = 3`, so
\[
  \alpha_p(C7) \le 3.
\]
The reverse inequality is the classical independent set `W_0=W_2=W_4=C`,
others `0` (or `alpha(C7)=3`), so
\[
  \boxed{\alpha_p(C7)=3.}
\]
In particular for every `d >= 1` and every cyclic family of projections with
`P_b P_{b+1}=0`,
\[
  \sum_{b\in Z_7} \operatorname{rank} P_b \le 3d .
\]
This proves the claim recorded as open for `d >= 4` in w10 R2
(`projection_rank.json` had only exact `d <= 3` plus numerics).

### 5.2 Independent confirmation via the tracial inertia bound

The tracial packing number `alpha_tr(G)` is the supremum of
`sum_{g} tau(E_g)` over a C*-algebra with tracial state `tau` and projections
`E_g` with `E_g E_{g'} = 0` on edges (Definition in *Tracial Haemers bound*,
arXiv:2107.02567). It satisfies `alpha_p(G) <= alpha_tr(G)`, and for any
weighted adjacency matrix `A` of `G`,
\[
  \alpha_tr(G) \le n(A) := \min\{\operatorname{Tr}E_+,\operatorname{Tr}E_-\}
  + \operatorname{Tr}E_0,
\]
the inertia bound (`n(A)` is the maximum dimension of an `A`-totally
isotropic subspace). For the unweighted adjacency matrix `A(C7)`, the
eigenvalues are `2 cos(2 pi k /7)`, `k=0..6`. Since
`2 cos(2π/7) > 0`, `2 cos(4π/7) < 0`, `2 cos(6π/7) < 0`, the inertia is
`(n_+, n_0, n_-) = (3, 0, 4)`. Hence
\[
  \alpha_p(C7) \le \alpha_tr(C7) \le n(A(C7)) = \min(3,4) = 3.
\]
Combine with `alpha_p(C7) >= alpha(C7)=3` to get `alpha_p(C7)=3` again.
`scripts/finalize_outputs.py` checks the eigenvalue signs/inertia numerically
(margins `> 0.4`) and records them in `outputs/strip_identities.json`.

### 5.3 Extension: per-message orthogonal piece decompositions

Let there be messages `i` and subspaces `R_i^b <= C^d` with cross-message
orthogonality `R_i^b ⟂ R_j^{b'}` (`i != j`, `|b-b'|_cyc <= 1`) **and**
within-message orthogonality `R_i^b ⟂ R_i^{b'}` for all `b != b'`.
Set `T_b := sum_i R_i^b` (orthogonal direct sum because same-column
cross-message orthogonality holds). For any `x ∈ T_b`, `y ∈ T_{b+1}`,
writing `x = sum_i x_i`, `y = sum_j y_j`, all pairings vanish: `i != j` by
cross-message adjacent orthogonality, `i = j` by within-message orthogonality.
Thus `T_b ⟂ T_{b+1}` cyclic. By Section 5.1,
\[
  \sum_i \dim V_i = \sum_b \dim T_b
  = \sum_{i,b} \dim R_i^b \le 3d,
  \qquad V_i = \sum_b R_i^b .
\]
By Lemma A, for `H = I_d/d`, any strip-local PSD family whose per-message
ranges are mutually orthogonal obeys `sum Tr C_i^b <= 3`. This covers:

* all uniform-`H` PVM/orthogonal-decomposition protocols (quantum independent
  sets in the sense of Ellis–Filmus–Friedgut arXiv:2609.28404 / the
  `xi_stab` literature). Namely, if `H=I_d/d` and each `C_i^b` is a
  projection with `sum_b C_i^b = H = I_d/d`, then the rescaled projections
  `P_i^b := d C_i^b` form an orthogonal decomposition of `I_d` for every
  message `i`, hence the per-message ranges are mutually orthogonal. Lemma A
  and the present bound give
  `Tr V_{P_a} = sum_{i,b} Tr C_i^b = (1/d) sum_{i,b} rank P_i^b <= 3`;
  since the sum equals `m` (each message contributes `Tr I_d / d = 1`), this
  yields `m <= 3`, the prior `alpha_q(C7)=3` subcase;
* any strip-local family with mutually orthogonal within-message ranges.

### 5.4 Commuting / diagonal protocols (prior + short re-proof)

If `H` and all `C_i^b` commute (in particular all `A_i^u` commute), diagonalize
`H = sum_s lambda_s |e_s><e_s|`, `lambda_s >= 0`, `sum_s lambda_s=1`, and put
`c_i^b(s) = <e_s, C_i^b e_s> >= 0`. For each `s`,
`sum_b c_i^b(s) <= lambda_s`, and for `i != j` with `|b-b'|_cyc <= 1`,
`c_i^b(s) c_j^{b'}(s)=0`. Positive-mass messages at coordinate `s` must use
pairwise distance-`>=2` column supports, hence at most `alpha(C7)=3` messages
are active at `s`; each contributes `<= lambda_s`. Summing over `s` gives
`sum_{i,b} Tr C_i^b <= 3 sum_s lambda_s = 3`. Thus commuting/diagonal protocols
obey the strip inequality for all `d`, `m` (this recovers w07 R2-A and w08
§2.1). The noncommuting case is the remaining gap.

### 5.5 Other elementary partial cases

* `m=1`: `sum_b Tr C_1^b = Tr M_1 <= Tr H=1 <= 3`.
* `m <= 3`: each message contributes at most `TrH=1` (summing `C_i^b<=H`),
  so total `<= m <=3`.
* Exact sharpness: `Tr V_P=3` is attained by the Round-1 `d=3`
  construction (`H=I_3/3`, dims `[2,1,2,1,1,1,1]`), and its projection
  analogue; any proof of the strip inequality cannot improve the constant.
* `alpha_p(C7)=3` sharpness for all `d` via `W_0=C^d, W_1=W_6=0,
  W_2=W_4=X, W_3=W_5=X^⊥` (`X` any subspace), giving
  `sum rank = d+0+a+(d-a)+a+(d-a)+0 = 3d`. The `d=4`, `X=span(e1,e2)` case
  is checked exactly in `outputs/strip_identities.json`.

---

## 6. Numerical search (negative, partial)

### 6.1 Method

`scripts/search_sdl.py` parameterizes ranges `R_i^b` by complex orthonormal
frames `U_{i,b} ∈ C^{d×k_{i,b}}` and minimizes the cross-message overlap
penalty
\[
  F = \sum_{\substack{i\ne j\\ |b-b'|_{\rm cyc}\le 1}}
      \| U_{i,b}^* U_{j,b'} \|_F^2
\]
on the product of complex Stiefel manifolds with Adam + QR retraction. At a
zero-penalty point (`F < 1e-9`) the actual span dimensions are estimated as
`rank(sum_b U_{i,b} U_{i,b}^*)`; a feasible point with
`sum_i dim V_i > 3d` would refute SDL (and, if realizable, the strip
inequality). `scripts/search_sdl_targeted.py` samples rank profiles with
per-message total dimension `<= d` and per-column total `<= d`.

### 6.2 Captured targeted run

Command (captured in `outputs/search_sdl_summary.json`):

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/search_sdl_targeted.py --seed 11 --steps 250 --n 120 \
  --d 3 --m 4 --style rank1_three \
  --out outputs/search_sdl_d3m4.json
```

The process was interrupted by the harness restart; it had reached
`[90/120]` (last FEASIBLE event `t=95`) and did not write its completion JSON.
The captured stdout is `outputs/search_sdl_d3m4.log`; the parsed summary is
`outputs/search_sdl_summary.json`.

* Profiles: `d=3`, `m=4`, each message prescribed 3 rank-1 column pieces,
  total prescribed rank per profile `12 > 3d=9`.
* Recorded FEASIBLE events (penalty `<1e-9`; observed penalties
  `1.13e-11` to `1.15e-10`): **18**.
* Actual span-dimension totals of the 18 feasible profiles ranged over
  `6..9`; **maximum = 9 = 3d**; **none** exceeded `3d`.
* The optimizer achieved zero overlap by collapsing same-message pieces to
  lower-dimensional spans (e.g. prescribed 12 but actual dims `[2,2,2,2]`
  total 8), which is consistent with SDL but shows the prescribed-rank
  objective is not direct-sum-saturating at these local minima.
* No explicit matrices with `sum_i dim V_i > 3d` were found, so there are no
  counterexample matrices in `outputs/`.

### 6.3 Earlier smoke run

`search_sdl.py --seed 1 --steps 15` over 108 profiles reported 0 feasible
candidates and `maxratio_feasible=0`; this was a short smoke test only and its
JSON was not saved (results not claimed as evidence).

### 6.4 Limits

The search is nonconvex and randomized; positive penalty of a local minimum is
not a proof of infeasibility, and zero penalty is only numerical feasibility
with tolerance `1e-9`. The interrupted run is not exhaustive. These results
are **negative numerical evidence**, not a proof of SDL or of the strip
inequality.

---

## 7. What is proved / what remains open

| Claim | Status | Evidence |
|---|---|---|
| `S_a = 7 - 2 Tr V_{P_a}`, `D = sum_a S_a = 49 - 4m ≡ 1 mod 4` | **proved & exact-checked** | §1; `outputs/strip_identities.json` |
| `S_a >= 1` all `a` ⇒ `D >= 9` ⇒ `m <= 10` | exact algebra | §1 |
| strip-local reformulation SL | proved equivalent (with scope caveat) | §2 |
| range reduction `sum Tr C <= sum Tr(H P_{V_i})` | **proved (new)** | Lemma A, §3 |
| WSSI / SDL imply strip (uniform or general `H`) | **proved conditional** | §3 |
| SDL = direct-sum subspace problem; `sum dim V_i <= 7d/2` | **proved** | Lemma B, §4 |
| SDL `sum_i dim V_i <= 3d` / WSSI | **open** | §4, §6 |
| `alpha_p(C7)=3`, hence projection `sum_b rank P_b <= 3d` for **all `d`** | **proved via literature** | §5.1–5.2; arXiv:1708.09696, 2107.02567 |
| per-message orthogonal decompositions / uniform-`H` PVMs obey `<=3` | **proved** | §5.3 |
| commuting/diagonal protocols obey `Tr V_P <= 3` for all `d` | **proved (prior + re-proof)** | §5.4 |
| general noncommuting PSD strip inequality `Tr V_{P_a} <= 3`, `d>=4` | **OPEN** | no proof; no counterexample |
| `m=11` protocol on `C7⊠2` / `alpha*(C7⊠2)<=10` | **open / not claimed** | — |

### Remaining proof targets / promising mechanisms

1. **Prove SDL** (`sum_i dim V_i <= 3d`) or **WSSI** directly. The direct-sum
   reduction shows one must go beyond pairwise dimension/nonintersection
   data (`§4`); a tracial/C*-algebra encoding of the message-column ranges
   into the tracial packing inequality of `C7` (for which the inertia bound
   gives 3) is the most promising route, but the naive `T_b = ⊕_i S_i^b`
   encoding loses the within-message structure.
2. **Prove SL for nonorthogonal ranges via a PSD/SOS dual certificate.**
   Lemma A loses slack for nonorthogonal pieces (e.g. single-message two-line
   value `< dim V`); a sum-of-squares / NPA certificate in the effects `C_i^b`
   could exploit the product constraints directly.
3. **Counterexample search** in the full PSD-effect setting (not just ranges)
   at larger `d` or with structured nonorthogonal per-message pieces; and
   continuation of the interrupted `d=3,m=4` scan plus `d=4,5` targeted
   profiles. Any explicit `C_i^b` with `sum Tr C_i^b > 3` would refute SL (and
   the strip-local route).
4. Verify any candidate with exact rational/algebraic arithmetic and
   `checks/verify_lower_and_quantum.py`/Pod-6 rational tools as appropriate.

---

## 8. Files and reproduction

All paths relative to this agent directory
`runs/round1/pod1_quantum_upper/agents/qd-p1-w18/`.

| File | Contents |
|---|---|
| `GAP_STRIP_REPORT.md` | this report |
| `README.md` | quick guide / bottom line / repro |
| `submission.json` | machine-readable ledger |
| `scripts/finalize_outputs.py` | exact incidence checks, inertia check, d=4 attainment, search-log parser (fast, deterministic) |
| `scripts/search_sdl.py` | Stiefel-penalty SDL range search (importable + CLI) |
| `scripts/search_sdl_targeted.py` | targeted rank-profile search (imports `search_sdl.run_profile`) |
| `outputs/strip_identities.json` | exact identity/incidence/inertia/attainment data |
| `outputs/search_sdl_summary.json` | parsed captured search log + honest status |
| `outputs/search_sdl_d3m4.log` | captured stdout of interrupted targeted search |

Fast deterministic reproduction:

```bash
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
scripts/finalize_outputs.py
```

No packages were installed; no git commands; no protected paths modified; no
`__pycache__`/`.pyc`/binary artifacts left behind. Downloaded source tarballs
used only to verify the quoted literature statements were deleted.

### Literature references checked

* S. Gribling, D. de Laat, M. Laurent, *Bounds on entanglement dimensions and
  quantum graph parameters via noncommutative polynomial optimization*,
  arXiv:1708.09696 (`alpha_p = xi_stab*`, transitivity Lemma, odd-cycle
  `xi_col^infty = 7/3`).
* *Tracial Haemers bound* paper, arXiv:2107.02567 (tracial packing number and
  inertia bound `alpha_tr(G) <= n(A)`).
* D. Ellis, Y. Filmus, E. Friedgut, *Chvátal's conjecture: a proof from The
  Book*, arXiv:2609.28404 (projection packing / quantum independence
  definitions; for context).
* Prior campaign read-only reports (`ROUPER_REPORT_R2.md`, `lq-p4u-w07`,
  `lq-p4u-w08`, `lq-p4u-w10`, Round-1 `lq-p4u-w07/08/10`) for definitions,
  identities, prior numerical bounds, and the commuting proof.
