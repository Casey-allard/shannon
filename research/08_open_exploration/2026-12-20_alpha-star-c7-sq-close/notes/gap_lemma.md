# Attack on the clique-defect Gap Lemma

Campaign: `research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close`
Task: task-14 (gap / proof-reconstructor), tree `tree-2741210b4d3f76c9`
Date: 2026-12-20
Files written by this task: only
`notes/gap_lemma.md`, `checks/gap_probe.py`, `results/gap_probe.json`.
The old campaign was not modified.

## 0. Bottom line

**Verdict: honest partial result, no closure of the global Gap Lemma, no
failure witness against the Gap Lemma itself.**

* Proved here (short, rigorous, finite-dimensional):
  * `d(Q)=Tr R_Q>=0` (re-confirmed with the support-projection proof);
  * **new local lemma** `psi(Q):=||H^{1/2}-V_Q^{1/2}||_2^2 <= d(Q)` for every
    `2×2` clique remainder, including indefinite non-uniform ones.  This is a
    PSD-only Powers–Størmer-type statement and holds because
    `V_Q^{1/2}=sum_i A_i(Q)^{1/2}` when `A_i(Q)` have orthogonal supports;
  * `Tr(R_Q)_+<=1`, `Tr(R_Q)_-<=1-d(Q)`, hence `||R_Q||_1<=2-d(Q)`.
* Rejected candidate (explicit numerical failure witness):
  `||R_Q||_1<=2d(Q)` is false for local clique configurations.  174 of 15000
  structured local samples violate it; the stored worst `rank1,d=2` example
  has `d=0.0028016`, `||R||_1=0.047535`, ratio `16.967` (full matrices in the
  JSON).
* The global **Gap Lemma** `sum_Q d(Q)>=9` for odd `n>=7` is equivalent to the
  claimed theorem and remains unproved here.  The scalar/fractional clique
  relaxation allows `m=12`, `D=1` at `n=7`, so it cannot prove the Gap Lemma.
* No clean operator proof for the uniform-`H` benchmark was found.  The
  reason is structural, not computational: with `H=I/d` and general POVMs,
  purification gives a maximally entangled state with *general* POVMs; the
  Naimark dilation enlarges Alice's side and destroys maximal entanglement.
  The projective special case is `alpha_q(C_n^2)=floor(n(n-1)/4)` (known:
  10 at `n=7`, 18 at `n=9`), but the POVM case is a POVM-amplification of the
  open conjecture `alpha_q=c_0^*`.  I did not find a way around that.
* The `n=5 defect 5` versus `n=7 min 9` contrast is explained arithmetically:
  the standard theta bound gives only `D>=5` for every odd `n>=5`; `D=5` is
  attained by the Hales independent set at `n=5`, while `n=7,9` have Hales
  defect `9` and the claim is that the theta-floor value `D=5` is never
  attained for `n>=7`.

`checks/gap_probe.py` was run CPU-only with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error`
and wrote `results/gap_probe.json` (exit 0).

---

## 1. Baseline reduction and the exact arithmetic

The baseline from the previous campaign's `notes/proof_reconstruction.md`:
for a finite-dimensional protocol in ensemble form
\[
\rho_i^u\succeq0,\quad \sum_{u\in V}\rho_i^u=H,\quad \operatorname{Tr}H=1,
\qquad \rho_i^u\rho_j^v=0\quad(i\ne j,\ u\simeq v),\tag{E}
\]
on `C_n^2` (`V=Z_n^2`), let `Q_{a,b}` be the `n^2` maximal `2×2` cliques and
\[
A_i(Q)=\sum_{u\in Q}\rho_i^u,\qquad
V_Q=\sum_{i=1}^m A_i(Q),\qquad
R_Q=H-V_Q,\qquad
d(Q)=\operatorname{Tr}R_Q=1-\operatorname{Tr}V_Q. \tag{1}
\]
Then:

1. `d(Q)>=0` and `sum_Q d(Q)=n^2-4m` (each vertex lies in exactly 4 squares).
2. Consequently, for odd `n`,
   \[
   D:=\sum_Q d(Q)=n^2-4m\ge9
   \iff m\le \frac{n^2-9}{4}. \tag{Gap}
   \]
3. The Lovász/Beigi bound `m<=theta(C_n)^2` gives, since
   `floor(theta(C_n)^2)=(n^2-5)/4` for odd `n>=5`,
   \[
   D=n^2-4m\ge n^2-4\lfloor\theta(C_n)^2\rfloor=5. \tag{2}
   \]
   Because `D≡n^2≡1 (mod 4)`, the only integer values below 9 are `D=1`
   and `D=5`; (2) excludes `D=1`.  So the entire claimed improvement is
   **"D=5 is impossible for n>=7"**.  At `n=5`, `D=5` is attained by the
   Hales independent set, and the proposed inequality `D>=9` is false
   (`(25-9)/4=4<5=alpha(C_5^2)`), which is exactly why the theorem has
   `n>=7`.

The probe verified all these values:

| n | theta(C_n)^2 | floor theta^2 = (n^2-5)/4 | claimed (n^2-9)/4 | D_theta-floor | Hales alpha(C_n^2) | D_Hales |
|--:|--:|--:|--:|--:|--:|--:|
| 5 | 5.000000 | 5 | 4 | 5 | 5 | 5 |
| 7 | 11.006916 | 11 | 10 | 5 | 10 | 9 |
| 9 | 19.010381 | 19 | 18 | 5 | 18 | 9 |
| 11 | 29.012259 | 29 | 28 | 5 | 27 | 13 |
| 13 | 41.013375 | 41 | 40 | 5 | 39 | 13 |

`hales_defect_audit` in the JSON also checks explicit independent sets for
`n=5,7,9,11` and counts empty squares: `5,9,9,13`.  For the classical protocol
`H=|0><0|`, `rho_i^{x_i}=H` on chosen independent vertices, each occupied
square has `V_Q=H` (`d=0`) and each empty square has `V_Q=0` (`d=1`), so
`D=n^2-4|S|`.

**What this does and does not say about `n=5` vs `n=7`.** It explains the
threshold arithmetically: `n=5` is the last odd cycle for which the theta
floor `(n^2-5)/4` equals the classical independence number.  For `n>=7`
the classical Hales bound already gives `D>=9` (equal to 9 only at `n=7,9`;
13 at `n=11`).  The Gap Lemma is exactly the statement that *quantum
POVM protocols cannot reach the theta floor either* for `n>=7`.  I did not
find a deeper geometric reason for the constant 9 beyond this matching of
`D_Hales(7)=D_Hales(9)=9`.

---

## 2. Proved local operator lemmas

All matrices below are finite-dimensional, PSD where stated, and
`0<=A_i<=H`, `A_iA_j=0` (`i!=j`) is the restriction of a protocol to one
`2×2` clique `Q`.  Put `B:=V_Q=sum_i A_i` and `R:=R_Q=H-B`.

### L0. Trace defect nonnegativity

`d(Q)=Tr(H-B)>=0`.

Proof: let `P_i` be the orthogonal projection onto `ran A_i`.  The `P_i` are
pairwise orthogonal, `ker H subset ker A_i` (from `0<=A_i<=H`), and for
`x=x_i+x_perp` with `x_i=P_ix`,
`<x,A_ix>=<x_i,A_ix_i><=<x_i,Hx_i>=<x,P_iHP_ix>`, so `A_i=P_iA_iP_i<=P_iHP_i`.
Then
\[
\sum_i\operatorname{Tr}A_i
\le\sum_i\operatorname{Tr}(P_iHP_i)
=\operatorname{Tr}\Big(\big(\sum_iP_i\big)H\Big)
\le\operatorname{Tr}H=1.
\]
This is the same proof as in the baseline note; the probe's 4000 uniform and
15000 non-uniform samples found no violation.

### L1. Powers–Størmer root distance is bounded by the trace defect (new)

**Lemma.** For every subset `Q` (in particular a `2×2` clique) and every
finite-dimensional protocol (E),
\[
\psi(Q):=\big\|H^{1/2}-V_Q^{1/2}\big\|_2^2\le d(Q)=\operatorname{Tr}(H-V_Q).
\tag{3}
\]
Equivalently `Tr(H^{1/2}V_Q^{1/2})>=Tr(V_Q)`, i.e.
`psi(Q)=TrH+TrV_Q-2Tr(H^{1/2}V_Q^{1/2})<=TrH-TrV_Q`.

Proof.  First, the `A_i` have pairwise orthogonal ranges, hence
`B=sum_iA_i` is block-diagonal with respect to that orthogonal
decomposition.  Therefore
\[
B^{1/2}=\sum_i A_i^{1/2}. \tag{4}
\]
Second, `0<=A_i<=H` and operator monotonicity of `x↦x^{1/2}` on `[0,infty)`
give `A_i^{1/2}<=H^{1/2}`.  Hence
\[
\operatorname{Tr}(H^{1/2}A_i^{1/2})-\operatorname{Tr}(A_i)
=\operatorname{Tr}\big((H^{1/2}-A_i^{1/2})A_i^{1/2}\big)\ge0, \tag{5}
\]
because both factors in the trace are PSD.  Summing (5) and using (4),
\[
\operatorname{Tr}(H^{1/2}V_Q^{1/2})
=\sum_i\operatorname{Tr}(H^{1/2}A_i^{1/2})
\ge\sum_i\operatorname{Tr}A_i
=\operatorname{Tr}V_Q.
\]
Then (3) follows by expanding the Hilbert–Schmidt square:
\[
\|H^{1/2}-V_Q^{1/2}\|_2^2
=\operatorname{Tr}H+\operatorname{Tr}V_Q-2\operatorname{Tr}(H^{1/2}V_Q^{1/2}).
\]
∎

Remarks.

* This is a *PSD-only* "Powers–Størmer-type" estimate: `H` and `V_Q` are PSD
  even when `R_Q=H-V_Q` is indefinite.  It does **not** use
  `|R_Q|<=...` or any invalid Loewner absolute-value step.
* For uniform `H=I/d` and projective POVMs one has `R_Q>=0` and actually
  `psi(Q)=d(Q)` (both sides are `(1/d)` times the rank of a complementary
  projection).
* Since `psi<=d` always, a global lower bound `sum_Q psi(Q)>=9` would imply
  the Gap Lemma.  This is a natural sufficient target; neither proof nor
  disproof was found (see §5).

### L2. Positive/negative parts of the remainder

Let `p_Q:=Tr(R_Q)_+`, `n_Q:=Tr(R_Q)_-`, so `d(Q)=p_Q-n_Q`,
`||R_Q||_1=p_Q+n_Q`.  Then
\[
p_Q\le1,\qquad n_Q\le\operatorname{Tr}V_Q=1-d(Q),\qquad
\|R_Q\|_1\le2-d(Q). \tag{6}
\]
Proof: for Hermitian `X`, `Tr(X_+)=max_{0<=P<=I}Tr(PX)`.  From `R_Q<=H`
one gets `Tr(P R_Q)<=Tr(PH)<=Tr(H)=1`; from `R_Q>=-V_Q` one gets
`Tr(P(-R_Q))<=Tr(P V_Q)<=TrV_Q`. ∎

Numerically, `p_Q<=1` held in all samples.  The tempting local inequality
`||R_Q||_1<=2d(Q)` (equivalently `p_Q<=3n_Q`) is **false**; see §4.

### L3. The uniform-`H` local picture

If `H=I/d`, put `P_i^u:=d\rho_i^u`.  These are POVM effects on `C^d`
(`P_i^u>=0`, `sum_uP_i^u=I`).  For a clique `Q` let
`E_i(Q):=sum_{u in Q}P_i^u=d A_i(Q)`.  Cross-message orthogonality at every
pair of vertices in the clique gives `E_i(Q)E_j(Q)=0` for `i!=j`, and
`0<=E_i(Q)<=I`.  Hence the `E_i(Q)` are pairwise orthogonal contractions and
`sum_iE_i(Q)<=I`, i.e.
\[
V_Q=\sum_iA_i(Q)=\tfrac1d\sum_iE_i(Q)\le\tfrac1d I=H,
\]
so `R_Q>=0`.  (This is special to scalar `H`: the conjugation by `H^{-1/2}`
in the general proof does not preserve orthogonality.)  Moreover
\[
\psi(Q)=||H^{1/2}-V_Q^{1/2}||_2^2=d(Q)
\quad\text{when the }E_i(Q)\text{ are orthogonal projections},
\]
because then `V_Q=(1/d)E_Q` for a projection `E_Q=sum_iE_i(Q)`; and in
general `psi(Q)<=d(Q)` by L1.

---

## 3. Uniform-`H` benchmark: what reduces to known `alpha_q`, and what does not

### 3.1 The maximally-entangled dictionary

For `H=I/d`, `|Phi>=d^{-1/2}\sum_k |k>\otimes|k>` is a purification and, for any `X` on Alice,
\[
\operatorname{Tr}_A[(X\otimes I)|\Phi\rangle\langle\Phi|(X^\dagger\otimes I)]
=\frac1d X^\dagger X. \tag{7}
\]
For a Hermitian PSD `E`, a direct effect `E` therefore gives `E^2/d`, whereas the square-root instrument `F=\sqrt E` gives `E/d`.  Thus an ensemble `{\rho_i^u}_u` summing to `I/d` is realized on `|Phi>` by the POVM effects `E_i^u=d\rho_i^u` (which sum to `I`) and their square-root instruments `F_i^u=\sqrt{E_i^u}`:
\[
\operatorname{Tr}_A[(F_i^u\otimes I)|\Phi\rangle\langle\Phi|(F_i^u\otimes I)]=\rho_i^u.
\]
Conversely a protocol with `|Phi>` and arbitrary Alice POVMs has `H=I/d`.  So the uniform-`H` value of `alpha*` equals the one-shot entanglement-assisted independence number restricted to the maximally entangled state with **general POVMs**; denote it temporarily `alpha^{me,POVM}(G)`.

`maximally_entangled_dictionary_check` now verifies both the direct `E` versus `E^2/d` identity and the square-root `\sqrt E` versus `E/d` identity (residuals `<1e-10`).  An earlier version compared the direct `E` with `E^T/d`; that identity was wrong and the stored check recorded `passed=0` (residual `0.133`).  It has been corrected; this error did not affect the Gap Lemma or its local proof.

### 3.2 Relation to `alpha_q` and why no clean reduction exists

`alpha_q(G)` is the value with `|Phi>` and *projective* measurements.  The
literature (Mancinska–Roberson 2016, §5) gives
`alpha_q(X)<=alpha*(X)` and equality iff the optimum is achieved by
projective measurements on the maximally entangled state; they explicitly
conjecture `alpha_q=c_0^*` (where `c_0^*=alpha*`).  For odd cycles,
`alpha_q(C_n^2)=floor(n(n-1)/4)` (the preview cites Roberson and
Mancinska–Roberson/Hales: `10` at `n=7`, `18` at `n=9`), so the projective
uniform-`H` Gap Lemma is true and known.  But the uniform-`H` general POVM
case is not reduced to it: Naimark dilation of Alice's POVM gives projectors
on a larger space `A'` with an isometry `S:A'->B`, `SS^\dagger=I_B`, and the
state becomes `(S\otimes I)|\Phi>`, which is maximally entangled only between
a `d`-dimensional subspace of `A'` and `B`, not on `A'\otimesB`.  The
compressed projectors `S P S^\dagger` on `B` need not be projectors.  So a
proof of the uniform-`H` Gap Lemma for general POVMs would settle a
POVM-amplification of the `alpha_q=c_0^*` conjecture on `C_n^2`; I found no
elementary operator reduction.

### 3.3 What is easy for uniform `H`

* **Commuting/diagonal protocols.**  If all `A_i^u` commute (diagonal in a
  basis `s`), then at every basis vector `s`, each message `i` has weights
  `lambda_i^u(s)=<s|A_i^u|s>`, `sum_u lambda=1`.  For `i!=j` and
  `u~=v`, `A_i^uA_j^v=0` makes their supports disjoint, so picking one support
  vertex per message gives an independent set of `C_n^2`; hence `m<=alpha(C_n^2)`.
  For `n=7` this is `m<=10` and `D>=9`.  The symmetric quantum POVM case is
  precisely where this classical support argument fails.
* **Scalar/fractional clique relaxation.**  If one keeps only
  `p_i^u>=0`, `sum_u p_i^u=1`, and `sum_i p_i(Q)<=1` for every `2×2` square
  `Q` (equivalently the trace constraints `d(Q)>=0`), then the uniform choice
  `p_i^u=1/n^2` gives `t_Q=4m/n^2`, feasible up to `m=n^2/4`.  At `n=7`,
  `m=12` is allowed by these linear constraints, with `D=1`; fractional
  `m=12.25` gives `D=0`.  Thus **no scalar-only proof of Gap exists**; any
  proof must use the noncommutative operator orthogonality.
* **Classical row-pair argument.**  Classically any two adjacent rows contain
  at most `(n-1)/2` independent vertices, so summing over the `n` pairs gives
  `alpha<=n(n-1)/4`.  The quantum analogue would be a strip-mass inequality
  `sum_i Tr(sum_{u in two adjacent rows} rho_i^u)<=(n-1)/2`.  I did not find
  a proof or a counterexample; it would imply the *stronger* Hales bound for
  all odd `n` (for `n=11`, `27` instead of the claimed `28`) and is not a
  consequence of L0–L2.  It is an open candidate, not a theorem.

---

## 4. Non-uniform-`H` probe (`d=2,3,4`)

### 4.1 Explicit indefinite clique remainder

\[
H=\begin{pmatrix}1/2&3/10\\3/10&1/2\end{pmatrix},\qquad
A_1=\frac8{25}\begin{pmatrix}1&0\\0&0\end{pmatrix},\qquad
A_2=\frac8{25}\begin{pmatrix}0&0\\0&1\end{pmatrix}.
\]
Checks in the script: `H,A_1,A_2>=0`, `H-A_1` and `H-A_2` have eigenvalues
`(0,0.68)`, `A_1A_2=0`.  With `B=A_1+A_2=(8/25)I`, `R=H-B` has eigenvalues
`(-0.12,+0.48)`, so `R` is indefinite while `d=TrR=0.36>0`.

Functionals on this example:

| functional | value |
| :--- | ---: |
| `d=TrR` | 0.36 |
| `Tr R_+` | 0.48 |
| `Tr R_-` | 0.12 |
| `||R||_1` | 0.60 |
| `psi=||H^{1/2}-B^{1/2}||_2^2` | 0.1221067231 |
| `Tr(H^{1/2}B^{1/2})` | 0.7589466384 |
| `TrB` | 0.64 |
| `h:=1-TrR_+` | 0.52 |
| `Tr(HB)` (overlap) | 0.32 |
| `Tr(B^2)` (overlap) | 0.2048 |

Here `psi<=d` (0.122<=0.36) and `||R||_1=0.60<=2-d=1.64`; also
`||R||_1=0.60<=2d=0.72` happens to hold for this particular example.  The
counterexample to the universal claim `||R||_1<=2d` is the smaller-`d` sample
in §4.2 below.

`h=1-TrR_+` is a natural reading of a "halved defect"/overlap quantity if
one uses `p_Q=TrR_Q^+`: indeed
\[
h_Q=\frac12\big(\operatorname{Tr}H+\operatorname{Tr}V_Q-\|R_Q\|_1\big)
=1-\operatorname{Tr}(R_Q)_+\in[0,1].
\]
On a classically occupied square (`V_Q=H`) `h=1`; on an empty square (`V_Q=0`)
`h=0`.  I cannot identify this with the preview's undefined "halved clique
defect", and no inequality involving it beyond L2 was proved.

### 4.2 Random local-clique probe (two families)

Both families produce genuine single-clique configurations
(`A_i>=0`, `A_i<=H`, `A_iA_j=0`):

* **rank1:** `H` random Wishart normalized; orthonormal frame `u_i`;
  `A_i=c_i u_iu_i^*` with `0<=c_i<=1/(u_i^T H^{-1}u_i)` (the maximum allowed
  by `A_i<=H`), chosen at the boundary 75% of the time.
* **block_schur:** random orthogonal block projections `P_i`; on each block
  `A_i=P_i S_i^{1/2}E_iS_i^{1/2}P_i` with `0<=E_i<=I` and `S_i` the Schur
  complement of `H` with respect to `ran P_i`; these are general
  pairwise-orthogonal `A_i<=H`, not only scalar blocks.

Samples: 2500 per family per `d in {2,3,4}` = **15000 total**.
Json validation: `invalid_sub_H=0`, `invalid_orth=0`; the maximum violation
of `A_i<=H` and of `A_iA_j=0` are within `1e-6`.

Summary of candidate tests:

| family,d | samples | min d | max p | psi>d | ||R||>2d | max ||R||/d | max psi/d | min p/n (n>0) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| rank1,2 | 2500 | 0.002802 | 0.999896 | 0 | 166 | 16.967 | 0.99984 | 1.1253 |
| rank1,3 | 2500 | 0.081052 | 0.999957 | 0 | 6 | 3.2379 | 0.99764 | 1.8937 |
| rank1,4 | 2500 | 0.295095 | 0.999969 | 0 | 0 | 1.5646 | 0.99719 | 4.5424 |
| block_schur,2 | 2500 | 0.003265 | 0.999881 | 0 | 2 | 2.3551 | 0.98548 | 2.4760 |
| block_schur,3 | 2500 | 0.038386 | 0.999471 | 0 | 0 | 1.4693 | 0.96624 | 5.2621 |
| block_schur,4 | 2500 | 0.107827 | 0.999573 | 0 | 0 | 1.3836 | 0.96843 | 6.2138 |

Findings:

1. `d>=0`, `psi<=d`, `psi<=||R||_1`, `p<=1`: no violations in 15000 samples.
   This is consistent with the proofs L0, L1, L2 and the standard
   Powers–Størmer inequality.
2. `||R||_1<=2d` is **false**; worst stored witness is `rank1,d=2`:
   `d=0.002801589`, `p=0.025168541`, `n=0.022366952`, `||R||=0.047535493`,
   ratio `16.96733`.  (The full `H,A_1,A_2` are in
   `results/gap_probe.json` under
   `nonuniform_probe.rows.rank1.2.worst_norm_ratio_sample`.)  So no uniform
   constant bound `||R_Q||_1<=C d(Q)` can be expected from local data; the
   negative part can be comparable to the positive part while `d` is tiny.
3. The minimum `p/n` is near 1 for `rank1,d=2` (1.125 in the stored run; an
   exploratory search with the same family found values as low as 1.027), and
   large for higher `d`/block_schur.  So "`p>=2n`" or "`p>=3n`" are not
   universal local inequalities either.
4. `psi/d` approaches 1 (from below) when the remainder is nearly PSD; this
   is expected since `psi<=d` and equality holds on projective uniform
   remainders.

None of these local facts proves the global Gap Lemma: a local sample is not
required to extend to a protocol on the whole `C_n^2`.

---

## 5. PSD-only lift attempts and the weakest remaining inequality

### 5.1 What the local PS estimate gives globally

Let `psi(Q)` be as in (3).  Summing L1 gives
\[
\sum_Q\psi(Q)\le D=n^2-4m. \tag{7}
\]
A lower bound on `sum_Q psi(Q)` is available from operator concavity of the
square root.  Since `sum_Q V_Q=4mH`,
\[
\frac1{n^2}\sum_Q V_Q^{1/2}
\le\Big(\frac1{n^2}\sum_Q V_Q\Big)^{1/2}
=\frac{2\sqrt m}{n}H^{1/2}.
\]
Taking `Tr(H^{1/2}·)` and using `TrH=1`:
\[
\sum_Q\operatorname{Tr}(H^{1/2}V_Q^{1/2})\le2n\sqrt m.
\]
Hence
\[
\sum_Q\psi(Q)
=n^2+4m-2\sum_Q\operatorname{Tr}(H^{1/2}V_Q^{1/2})
\ge(n-2\sqrt m)^2. \tag{8}
\]
Combining (7) and (8) gives `(n-2√m)^2 <= n^2-4m`, equivalently
`8m<=4n√m`, i.e. `m<=n^2/4` — exactly the trivial fractional bound, no
improvement.  Thus the PSD-only PS lift `psi<=d` plus concavity does not
reach the Gap Lemma.

### 5.2 Failure of natural strengthenings

* `||R_Q||_1<=2d(Q)`: **false** (witness above).  Consequently a bound of the
  form `D>=sum_Q||R_Q||_1/C` is not available for any constant `C` either
  (the ratio is unbounded in local samples).
* `p_Q>=c n_Q`: false for every `c>1` in local samples (ratios approach 1).
* `psi(Q)>=c d(Q)` with `c>0`: false (empty squares have `psi=d=1`, but
  near-PSD/varied cases have `psi/d` small; e.g. `rank1,d2` min gap
  `d-psi=0.00015`; a `psi>=c d` lower bound is not plausible).
* Uniform-`H` projective strip inequality: plausible but unproved; would give
  a stronger bound than claimed at `n=11`.

### 5.3 Weakest remaining inequality (isolated)

After L0–L2 the weakest single statement that would imply the theorem is
either of the following equivalent/stronger targets:

**(W1) Global Gap.** `D=sum_Q d(Q)>=9` for odd `n>=7`.

**(W2) Global root-distance lower bound (stronger than W1).**
`sum_Q psi(Q)>=9` for odd `n>=7`, for global protocols.  By L1 this implies
W1.  It is not implied by W1; its status is open.  It is attractive because
`psi` is a Hilbert–Schmidt distance and standard unitary Cauchy–Schwarz
estimates act on such sums.  I did not prove or disprove it.

No other inequality I could extract from the preview is precise enough to
test.  In particular the preview's undefined "trace-norm alternation
criterion" and "halved clique defect" are not available; `D=5` at `n=5`
shows any proof must use `n>=7`, not just the local clique constraints.

### 5.4 What would be a decisive next computation

* A symmetry-reduced NPA/SDP search for a uniform-`H` m=11 protocol (or a
  general-`H` one) would either find a counterexample (`D=5`) or give a
  certificate for `D>=9`; this campaign's other tasks are exploring this.
* A direct search for a *global* protocol with `D=5` at `n=7` should respect
  the exact orthogonality product conditions (not only trace conditions),
  because the scalar relaxation already allows `D=1`.

---

## 6. Equation/claim dependency ledger

| ID | Statement | Status here |
| :--- | :--- | :--- |
| R0 | `d(Q)>=0`; `D=n^2-4m`; `(Gap)` equivalent to claimed bound | proved/reverified |
| R1 | `theta` gives `D>=5`; `D=5` attained at `n=5` by Hales; Hales defects 9,9,13 at `n=7,9,11` | proved/arithmetic checked |
| L1 | `psi(Q)=||H^{1/2}-V_Q^{1/2}||_2^2<=d(Q)` | **proved here**; 15000 local samples pass |
| L2 | `p_Q<=1`, `n_Q<=1-d(Q)`, `||R_Q||_1<=2-d(Q)` | proved |
| R2 | `||R_Q||_1<=2d(Q)` | **false** (witness) |
| R3 | `p_Q>=2n_Q` / `p_Q>=3n_Q` | false in local samples |
| R4 | uniform-`H` general POVM reduces to `alpha_q` | false/not known; only projective case does |
| R5 | scalar/fractional clique relaxation proves Gap | false (allows m=12,D=1) |
| W1 | global `sum_Q d(Q)>=9` for odd `n>=7` | open/unproved; no counterexample |
| W2 | global `sum_Q psi(Q)>=9` | open/unproved; sufficient via L1 |
| W3 | row-pair/strip mass inequality for quantum protocols | unproved; would imply stronger classical-like bound |

---

## 7. Reproducibility pointer

Run:

```bash
cd research/08_open_exploration/2026-12-20_alpha-star-c7-sq-close
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error checks/gap_probe.py
```

The script writes only `results/gap_probe.json`.  It records:
`arithmetic`, `hales_defect`, `maximally_entangled_dictionary`,
`uniform_h_local`, `uniform_fractional_relaxation`,
`explicit_indefinite_example`, `nonuniform_probe` (per family/d, worst
counterexample matrices), and `ledger`.
Exit code was 0; `numpy` version and platform are recorded in the JSON.
