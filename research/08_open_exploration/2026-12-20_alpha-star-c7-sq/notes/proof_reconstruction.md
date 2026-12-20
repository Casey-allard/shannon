# Proof-reconstruction audit: the claimed proof of α*(C7²) = 10

Scope: task-6 / proof-reconstructor, tree `tree-b790fff5a1364df6`.
Date: 2026-12-20.
Only file written by this task: this note.

## 0. Bottom line and verdict

**Verdict: UNVERIFIABLE from the accessible record; the reconstruction does not close; not refuted.**

The publicly accessible manuscript is a 4-of-25-page preview
(`sources/paper_preview.pdf`, 5 PDF pages including the cover/end slip).
It contains the abstract, the introduction, the contribution list, and the
statements of the claimed consequences, but **no definitions of the intermediate
operators, no lemma/proof statements and no proof equations**; only the headline
bound formulas are displayed. In particular the
phrases "unitary Cauchy–Schwarz estimate", "Powers–Størmer inequality for
generically indefinite clique remainders", "Hamming-distance decomposition of
the Lovász Gram slack that retains within-clique cross terms", "halved clique
defect", and "odd-cycle trace-norm alternation criterion" occur only as
prose in the abstract/introduction. No public Lean file, TeX source, script,
review page, or code archive exists at the URLs checked; the supplied
`-review.html` URL is 404 and the website repository contains only the HTML
page and the preview PDF.

I reconstructed the standard definitions and the standard Lovász/Beigi bound
(§2–§3), proved the elementary operator and combinatorial bookkeeping around
the claim (§3.3–§3.4), and isolated the exact missing inequality. That missing
inequality is not a standard consequence of the Lovász theta bound or of the
usual Powers–Størmer/Hilbert–Schmidt estimates: the standard bound only gives
α*(C7²) ≤ ⌊θ(C7)²⌋ = 11, while the claim is the strict one-below-the-floor
bound α*(C7²) ≤ 10. The reconstruction therefore reduces the paper's Theorem
1(b) to a single sharp "clique-defect gap" lemma (§4.2), which is not
available in the preview or the literature I could access. I found no
counterexample to the claimed bound and no contradiction among the standard
pieces; the arithmetic consequences are consistent and sharp at n = 7, 9.

The author's page asserts "Verified Note Preprint", Lean-4 verification, and
AI referee rounds. Those are claims on the page; no machine-checkable artifact
is public, so they cannot be audited here. This note must not be cited as
verification of the theorem.

---

## 1. What the accessible record actually states

Files read:

- `sources/paper_page.html` (saved page);
- `sources/paper_preview.txt` / `sources/paper_preview.pdf`, 5 pages of which
  pages 1–4 are the paper's first four pages and page 5 is the end slip;
- the working page URL
  <https://www.gokhanmergen.com/agentic-information-theory/papers/entanglement-assisted-zero-error-odd-cycles.html>;
- the public website repository (only `entanglement-assisted-zero-error-odd-cycles.html`
  and a preview PDF exist; commit `730aad27…` first added the preview PDF).

Page metadata actually present on the page: "Verified Note Preprint",
"Verified as a note Dec 17, 2026", "3 review rounds", "Updated Dec 19, 2026".
The preview's last page says "This preview shows the first 4 of 25 pages of the
manuscript. The full manuscript is pending institutional review."

### 1.1 Claims literally stated in the preview

Under "arbitrary finite-dimensional shared states and general positive
operator-valued measures", the preview asserts:

1. (Theorem 1(a), named only) a "trace-norm alternation criterion" for
   entanglement-assisted zero-error codes on `C_n^{⊠k}` (`k ≥ 2`, odd `n ≥ 5`)
   and on asymmetric products `C_{m1} ⊠ C_{n1}`.
2. (Theorem 1(b)) the consequences
   \[
   \alpha^*(C_n^{\boxtimes 2}) \le \frac{n^2-9}{4}\quad(n\ \text{odd},\ n\ge 7),
   \]
   and hence
   \[
   \alpha^*(C_7^{\boxtimes 2})=10=\alpha(C_7^{\boxtimes 2})<11=\lfloor\vartheta(C_7)^2\rfloor,
   \]
   \[
   \alpha^*(C_9^{\boxtimes 2})=18=\alpha(C_9^{\boxtimes 2})<19=\lfloor\vartheta(C_9)^2\rfloor.
   \]
3. (Theorem 1(c)) a higher-power deficit
   \[
   \alpha^*(C_n^{\boxtimes k}) \le \vartheta(C_n)^k-\frac{6}{25}\frac{n^{k-2}}{2^k}
   \quad(k\ge3,\ \text{odd }n\ge6k),
   \]
   with an asymptotic version when `k/n → 0`.
4. (Theorem 1(d)) nine exact-rational exclusions on higher powers/asymmetric
   products; and the separate results on `α_*^frac`, `β_*`, clique-complement
   linear POVMs, disjoint-union superadditivity, etc.

The preview's only description of the proof mechanism is the naming of
ingredients quoted in §0. It contains no inequality, no dimension normalization,
no definition of `α_*^frac`, `β_*`, `α_q`, `α_p`, and no statement of the
"criterion" in Theorem 1(a). In particular the following symbols from the
lead's prompt—`R_B`, `d_B`, `B`, the `3×3`/`2×2` blocks, and the "halved
clique defect"—**do not occur anywhere in the preview**. Treating
`||R_B||_1 ≤ d_B ||B||_2` as a statement of the paper would be an invention.

### 1.2 What is not public

- no full 25-page manuscript, no TeX, no Lean sources, no verification script;
- the supplied `…-odd-cycles-review.html` URL is 404;
- the public GitHub Pages repository has only HTML + preview PDF;
- the author's public GitHub account exposes no other relevant repository;
- no arXiv record was found (search by title/author/phrases);
- the Internet Archive was unavailable on the check date; no earlier full PDF
  was found in the website repository's commit history;
- the abstract's "all numbered results kernel-verified in Lean 4" statement is
  not accompanied by any public artifact in this campaign's sources.

---

## 2. Definitions (standard literature; reconstructed)

These are not in the preview but are the standard definitions forced by the
sources it cites (Cubitt–Leung–Matthews–Winter; Piovesan–Scarpa–Schaffner;
Beigi; Duan–Severini–Winter; Roberson; Mančinska–Roberson).

### 2.1 Graph and strong square

For a finite simple graph `G=(V,E)`, write `u ≃ v` iff `u = v` or
`{u,v} ∈ E` (closed-neighbour/confusability relation). Define
`C_n` on `Z_n` by
`a ≃ b` iff `a-b ∈ {0,1,-1} (mod n)`.
The strong square `C_n ⊠ C_n` has vertex set `Z_n²` with
\[
(a,b)\simeq(a',b')\iff |a-a'|_n\le 1\ \text{and}\ |b-b'|_n\le 1,
\]
where `|·|_n` is cyclic distance. This is the graph on the toroidal `n×n`
board with king moves (closed neighbourhood is a `3×3` block). A maximal
clique is a `2×2` square
\[
Q_{a,b}=\{(a,b),(a+1,b),(a,b+1),(a+1,b+1)\},
\]
of size `4`; there are `n²` such cliques and every vertex lies in exactly four.

### 2.2 Entanglement-assisted independence number `α*(G)`

Two equivalent standard definitions.

**Operational form** (Cubitt et al.; Piovesan–Scarpa–Schaffner). An
`m`-message one-shot code consists of a shared state `ρ_AB` on a
finite-dimensional `H_A⊗H_B`, and for each message `i∈[m]` a POVM
`{P_x^i}_{x∈V}` on `A` such that for all `i≠j`, all `x,y∈V` with `x≃y`, and
all decoding POVMs `Q_k` (or equivalently zero-error distinguishability),
\[
\operatorname{Tr}_A\!\big[(P_x^i\otimes I)\rho_{AB}\big]\ \perp\
\operatorname{Tr}_A\!\big[(P_y^j\otimes I)\rho_{AB}\big].
\]
Here `⊥` means product of PSD operators is zero (equal to zero Hilbert–Schmidt
inner product). This is the definition used in the introduction's sentence
"with receiver marginal `H=tr_A(ρ_AB)` and the sender applies message-dependent
POVMs".

**Ensemble form** (the form used in this note). There exist a finite dimension
`d_B`, PSD operators `ρ_i^u ∈ M_{d_B}(C)` (`i∈[m]`, `u∈V`) and a PSD `H` with
`Tr H=1` such that
\[
\sum_{u\in V}\rho_i^u = H\quad\forall i,\qquad
\rho_i^u\rho_j^v=0\quad\text{whenever }i\ne j\text{ and }u\simeq v. \tag{E}
\]
Equivalence: given a protocol put `ρ_i^u=Tr_A[(P_u^i⊗I)ρ_AB]`; then
`Σ_uρ_i^u=Tr_Aρ_AB=:H` and the orthogonality is the zero-error condition.
Conversely, given (E), let `|ψ⟩` purify a state on `A⊗B` whose `B`-marginal
is `H`; the HJW theorem gives POVMs `{P_u^i}` on `A` with those subnormalized
marginals. This uses finite dimension only to have standard POVM/purification
theory; the definition is over finite-dimensional `B` by fiat.

`α*(G)` is the largest `m` admitting (E). `α(G) ≤ α*(G) ≤ θ(G)`; the lower
bound is by choosing `H=|0⟩⟨0|` and one ensemble supported on an independent
set. In particular `α*(C7²)≥10` and `α*(C9²)≥18` classically (Hales).

**Normalizations one may and may not make.**

- *Pure state*: WLOG the shared state is pure: purifying `ρ_AB` on an enlarged
  `A` leaves all `ρ_i^u` on `B` unchanged. This is standard and finite-dim.
- *Projective POVMs*: Naimark dilation says WLOG the Alice POVMs `{P_u^i}`
  are orthogonal projections on an enlarged `A`. **This does not make the
  Bob-side subnormalized states `ρ_i^u` orthogonal projectors**, and does not
  make `ρ_i^uρ_i^v=0` for `u≃v` within one message.
- *Maximally entangled*: **not allowed**. The definition quantifies over
  arbitrary finite-dimensional `ρ_AB`; the receiver marginal `H` is an
  arbitrary PSD state, not `I/d`. The case `H=I/d` is only one special case.
  Every proof step involving `H^{-1}` must be read on `supp H` (or via a
  limiting argument); rank-deficient `H` must be handled separately or by
  restricting to `supp H`.
- *Commutation*: nothing lets one assume `H` commutes with `ρ_i^u` or that
  the `A_i(Q)` below commute with `H`.

### 2.3 Lovász theta `θ(G)`

Use the primal form (as in Beigi; see also the preview's conventions)
\[
\theta(G)=\max\{\langle J,X\rangle:\ X\succeq0,\ \operatorname{Tr}X=1,\
X_{uv}=0\ \ \forall uv\in E(G)\}, \tag{θ-primal}
\]
where `J` is all-ones. Its dual is
\[
\theta(G)=\min\{\,t:\ tI-J+Y\succeq0,\ Y=Y^{\mathsf T},\ Y_{uv}=0
\ \text{for nonedges}\ \}.
\]
Equivalently `Y` is supported on edges (the diagonal part of `tI-J` absorbs
nonedge entries). For odd cycles one has the closed form
\[
\vartheta(C_n)=\frac{n\cos(\pi/n)}{1+\cos(\pi/n)},\qquad
\vartheta(C_n^{\boxtimes 2})=\vartheta(C_n)^2,
\]
and the standard Beigi/Duan–Severini–Winter bound `α*(G)≤θ(G)` (proved in
§3.1) gives only
\[
\alpha^*(C_7^{\boxtimes 2})\le 11.006915699018139\ldots,\qquad
\alpha^*(C_9^{\boxtimes 2})\le 19.010381158129878\ldots
\]
i.e. the integer bounds `≤11` and `≤19`.

The preview also asserts that Schrijver's `θ⁻` collapses to `θ(C_n)^k` on
odd-cycle powers because an optimal primal matrix for `C_n` is nonnegative;
I did not need or verify that claim here except that the scalar LP dual in
§3.4 is consistent with it.

### 2.4 The other named parameters

The preview names `α_q`, `α_p`, `β_*`, `α_*^frac`, `\bar χ_f` and lists the
hierarchy
\[
\alpha(G)\le\alpha_q(G)\le\alpha_p(G)\le\beta_*(G)\le\alpha_*^{\rm frac}(G)\le\vartheta(G),
\qquad
\alpha_q(G)\le\alpha_*(G)\le\alpha_*^{\rm frac}(G)\le\vartheta(G).
\]
It gives no definitions. They are **not needed** to state or test the main
upper bound `α*(C7²)≤10`; they appear only in the paper's other contributions
(and `β_*` is evaluated on *complements* of odd cycles, see the PDF: the
extracted text loses the overbars; e.g. `β_*(C̄_{2k+1})=2`). Any reconstruction
that assigns them a specific formula is guesswork unless clearly marked.

---

## 3. Rigorous standard background

### 3.1 Beigi's proof of `α*(G)≤θ(G)` (general `H`, general POVMs)

I recall the proof here because it is the only standard proof that reaches
the full generality claimed in the preview, and because it identifies exactly
where the standard method stops.

Take a protocol with pure shared state `|ψ⟩∈A⊗B`, write
`d=dim A=dim B` after padding, and Naimark-dilate the Alice POVMs to orthogonal
projectors `{P_x^i}` on `A` with `Σ_xP_x^i=I_A`. Put
\[
|\psi\rangle=(I\otimes S)|\Phi\rangle,\qquad
M=(S^\dagger S)^{\mathsf T},\qquad
\langle\!\langle A,B\rangle\!\rangle=\frac1d\operatorname{Tr}(A^\dagger BM),
\]
where `|Φ⟩` is maximally entangled and `Tr(S†S)=d`. For every edge `xx'` let
`{Q_j^{xx'}}` be Bob's decoding POVM on output `xx'` and set
`R_j^{xx'}=(S^\dagger Q_j^{xx'}S)^{\mathsf T}`. Zero error gives, for
`i≠j`,
\[
0=\langle\psi|P_x^i\otimes Q_j^{xx'}|\psi\rangle
  =\frac1d\operatorname{Tr}(P_x^iR_j^{xx'})
\quad\Longrightarrow\quad P_x^iR_j^{xx'}=0. \tag{3.1}
\]
Summing over `j` gives `Σ_jR_j^{xx'}=M`. The form `⟨⟨·,·⟩⟩` is a
positive-semidefinite Hermitian form on Hermitian matrices. It is Hermitian:
for Hermitian `A,B`, `overline{⟨⟨A,B⟩⟩}=(1/d)Tr(MBA)=(1/d)Tr(BAM)=⟨⟨B,A⟩⟩`
by cyclicity. It is positive: for Hermitian `A`,
`⟨⟨A,A⟩⟩=(1/d)Tr(A†AM)=(1/d)Tr(M^{1/2}A†AM^{1/2})≥0` since
`M^{1/2}A†AM^{1/2}` is PSD.
Let `V_x=Σ_iP_x^i`. One checks, using (3.1) and the orthogonality of the
same-message projectors `P_x^iP_{x'}^i=0` for `x≠x'`:

- `⟨⟨P_x^i,P_{x'}^i⟩⟩=0` for `x≠x'` (same message);
- `⟨⟨P_x^i,P_{x'}^j⟩⟩=0` for an edge `xx'` and all `i,j`: for `i=j` from
  same-message orthogonality; for `i≠j` because every `k` kills one factor
  in `P_x^iR_k^{xx'}=0` or `P_{x'}^jR_k^{xx'}=0` (from (3.1));
- `⟨⟨P_x^i,P_x^j⟩⟩=0` for `i≠j`: pick a neighbour `x'` of `x` (exists in
  `C_n^2`, `n≥5`) and use the same `k`-split with `R_k^{xx'}`.

Define the `|V|×|V|` matrix `B_{xy}=⟨⟨V_x,V_y⟩⟩`. Then `B≽0`, Hermitian,
and for every edge `xy`,
\[
B_{xy}=\sum_{i,j}\langle\!\langle P_x^i,P_y^j\rangle\!\rangle=0.
\]
Moreover
\[
\operatorname{Tr}B
=\sum_{x,i,j}\langle\!\langle P_x^i,P_x^j\rangle\!\rangle
=\sum_{i,x}\langle\!\langle P_x^i,P_x^i\rangle\!\rangle
=\frac1d\sum_i\operatorname{Tr}\big((\textstyle\sum_xP_x^i)M\big)
=\frac1d\,m\,\operatorname{Tr}M=m,
\]
and, using `Σ_xV_x=mI_A`,
\[
\langle J,B\rangle
=\sum_{x,y}\langle\!\langle V_x,V_y\rangle\!\rangle
=\langle\!\langle mI_A,mI_A\rangle\!\rangle
=\frac{m^2}{d}\operatorname{Tr}M=m^2.
\]
Thus `X=B/TrB` is primal-θ-feasible and `⟨J,X⟩=m`, so `θ(G)≥m`. ∎

Comments relevant to the audit.

1. The proof never uses a maximally entangled state or `H=I/d`; arbitrary
   finite-dimensional `H` is allowed. It is a genuine general-`H` proof.
2. The only dimension restriction is finite dimension (traces, eigendecompositions).
3. The step `P_x^iR_j^{xx'}=0` uses positivity of both factors and the trace
   form; for an indefinite `R`, vanishing trace would not imply operator
   vanishing. This is the kind of place where "generically indefinite
   remainders" must be handled carefully.
4. The argument proves the bound for every abstract θ-feasible matrix of the
   form `B`; it stops at `θ`. Any proof of a strict improvement below
   `⌊θ⌋` must use an extra property of the protocol which is **not** encoded
   in θ-feasibility.

The ensemble dictionary for the same Gram matrix (in the gauge where
`S=D≥0` is diagonal, via SVD and local unitaries leaving `|Φ⟩` invariant):
`ρ_i^u=(1/d)D P_u^i D`, `H=D^2/d`, and, with `V_u=Σ_iρ_i^u`,
\[
B_{uv}=\operatorname{Tr}(V_uH^{-1}V_v),\qquad
\operatorname{Tr}(V_uH^{-1}V_v)=\frac1d\operatorname{Tr}(V_uV_vM),
\]
where the second identity is the diagonal-gauge algebra
`D P D·D^{-2}·D P' D = D P P' D`. This formula is a useful dictionary; it is
reconstructed here, not in the preview, and its proof uses the gauge choice.
It shows that `B` is not an arbitrary θ-feasible matrix: it is a Gram matrix
of the `V_u=Σ_iρ_i^u` under the `H^{-1}`-weighted form.

### 3.2 Operator inequalities actually needed/probable (all standard; numerically audited in task-7)

The following are rigorous for finite-dimensional matrices; task-7's
`operator_lemmas.md` / `operator_inequalities.json` verifies them
numerically and gives the sharpness/counterexample statements.

1. **Powers–Størmer.** For PSD `A,B`,
   \[
   \|A^{1/2}-B^{1/2}\|_2^2
   =\operatorname{Tr}A+\operatorname{Tr}B-2\operatorname{Tr}(A^{1/2}B^{1/2})
   \le\|A-B\|_1. \tag{PS}
   \]
   Equality when `AB=0`; homogeneous of degree 1. No factor `2` on the left.
   It is false for general Hermitian (indefinite) `A,B` with the principal
   square root, and for non-Hermitian matrices (explicit counterexamples in
   task-7). Hence the phrase "Powers–Størmer for generically indefinite
   clique remainders" cannot mean applying (PS) directly to an indefinite
   remainder; a positive-part split or a domination hypothesis is required.

2. **Unitary/trace-norm Cauchy–Schwarz.**
   \[
   \|X\|_1=\max_{U\ \mathrm{unitary}}|\operatorname{Tr}(UX)|,\qquad
   |\operatorname{Tr}(U X)|^2\le d\,\|X\|_2^2,\qquad
   \|X\|_1\le\sqrt{\operatorname{rank}X}\,\|X\|_2\le\sqrt d\,\|X\|_2\le d\,\|X\|_2. \tag{CS}
   \]
   The Hilbert–Schmidt Cauchy–Schwarz inequality is
   `|Tr(X†Y)|²≤Tr(X†X)Tr(Y†Y)`. The factor `d` in the unitary form is
   necessary (task-7 counterexample). A "unitary Cauchy–Schwarz estimate"
   in the paper is most plausibly one of these forms applied with `U` the
   polar unitary of an operator, but the preview gives no index/operator to
   identify it.

3. **Twisted CS.** For `M≥0`,
   \[
   |\operatorname{Tr}(X^\dagger YM)|^2
   \le \operatorname{Tr}(X^\dagger XM)\operatorname{Tr}(Y^\dagger YM). \tag{tCS}
   \]
   This is the positive form used by Beigi; it is **false for indefinite
   `M`** (task-7 counterexample). Any "Hamiltonian-distance" decomposition
   using matrix entries must keep track of this positivity.

4. **Indefinite-remainder norm bounds.** For arbitrary `d×d` `R` and `B`
   nothing like `||R||_1≤d||B||_2` holds without a structural relation
   (task-7 counterexample). Sufficient correct readings:
   - `R=B`: `||B||_1≤√d||B||_2≤d||B||_2`;
   - `-B≤R≤B` with `B≽0`: `||R||_1≤TrB≤√d||B||_2`;
   - `rank R≤d` and `||R||_2≤√d||B||_2`: `||R||_1≤d||B||_2` (sharp).
   The preview supplies none of these relations, and `R_B`, `d_B`, `B` are
   not defined anywhere in the accessible text. Treat the lead's
   `||R_B||_1≤d_B||B||_2` as an **unverified candidate form**, not as a
   quotation.

### 3.3 Clique sums, trace defects, and the exact arithmetic reduction

For `G=C_n²` let `Q` range over the `n²` maximal `2×2` cliques `Q_{a,b}`.
For a protocol (E) define, for each message `i` and clique `Q`,
\[
A_i(Q):=\sum_{u\in Q}\rho_i^u,\qquad
S(Q):=\sum_{i=1}^m A_i(Q),\qquad
R(Q):=H-S(Q),\qquad
d(Q):=\operatorname{Tr}R(Q)
=1-\sum_{i=1}^m\operatorname{Tr}A_i(Q). \tag{3.2}
\]
Basic facts, all proved here:

**(F1) `0≤A_i(Q)≤H`.** `A_i(Q)` is a partial sum of the PSD decomposition
`H=Σ_{u∈V}ρ_i^u`, so `A_i(Q)≤H`. (This is true for any subset, not only a
clique.)

**(F2) `A_i(Q)A_j(Q)=0` for `i≠j`.** For `i≠j` and `u,v∈Q`, `u≃v` because
`Q` is a clique, so `ρ_i^uρ_j^v=0` by (E); summing gives the claim.

**(F3) `d(Q)≥0` and `Σ_Q d(Q)=n²-4m`.**
*Proof of nonnegativity.* Let `P_i` be the orthogonal projection onto
`ran A_i(Q)`; (F2) makes the `P_i` pairwise orthogonal. From
`0≤A_i(Q)≤H` one gets `ker H⊆ker A_i(Q)`, hence `ran A_i(Q)⊆ran H`, and
`A_i(Q)≤P_iHP_i`: for `x=x_i+x_\perp` with `x_i=P_ix`,
`⟨x,A_ix⟩=⟨x_i,A_ix_i⟩≤⟨x_i,Hx_i⟩=⟨x,P_iHP_ix⟩`. Therefore
\[
\sum_i\operatorname{Tr}A_i(Q)
=\sum_i\operatorname{Tr}(P_iA_i(Q)P_i)
\le\sum_i\operatorname{Tr}(P_iHP_i)
=\operatorname{Tr}\Big(\big(\sum_iP_i\big)H\Big)
\le\operatorname{Tr}H=1,
\]
using that `Σ_iP_i` is a projection. Thus `d(Q)≥0`.
*Double counting.* Each vertex lies in exactly four of the `n²` squares, so
\[
\sum_Q\sum_i\operatorname{Tr}A_i(Q)
=\sum_i\sum_{u\in V}4\operatorname{Tr}\rho_i^u
=4m,
\]
hence `Σ_Qd(Q)=n²−4m`. ∎

**(F4) `R(Q)=H−Σ_iA_i(Q)` is Hermitian but need not be PSD.** In the
uniform/maximally-entangled case `H=I/d`, `A_i(Q)A_j(Q)=0` gives with
`E_i(Q)=dA_i(Q)` that `E_i(Q)` are pairwise orthogonal contractions, so
`Σ_iE_i(Q)≤I`, which is `Σ_iA_i(Q)≤H`, i.e. `R(Q)≥0`. For non-uniform `H`,
`A_iA_j=0` does not imply `H^{-1/2}A_iH^{-1}A_jH^{-1/2}=0`; indefiniteness
arises from the noncommutation. Explicit 2×2 example:
\[
H=\begin{pmatrix}1/2&3/10\\3/10&1/2\end{pmatrix},\quad
A_1=\frac{8}{25}\begin{pmatrix}1&0\\0&0\end{pmatrix},\quad
A_2=\frac{8}{25}\begin{pmatrix}0&0\\0&1\end{pmatrix}.
\]
Then `0≤A_i≤H` (check `H−A_1` and `H−A_2`), `A_1A_2=0`, but
`A_1+A_2=(8/25)I` and `H−(A_1+A_2)` has eigenvalues `12/25` and `−3/25`,
so it is not PSD. This is the "generically indefinite clique remainder"
phenomenon, and it is a non-uniform-state effect.

**(F5) The target is exactly the following "defect gap lemma".**
The preview's square bound `m≤(n²−9)/4` is, by (F3), **equivalent** to
\[
\sum_{Q} d(Q)\ \ge\ 9 \qquad\text{for every protocol on }C_n^{\boxtimes2},
\quad n\ \text{odd}\ge7. \tag{Gap}
\]
Indeed `Σ_Qd(Q)=n²−4m`. So no proof can avoid (Gap) in some form. This is
the sharpest reconstruction I can give of the missing content.

**(F6) Sanity check of the constant 9.** For a classical (commuting)
Hales-type independent set of size `α=⌊n(n−1)/4⌋`, each square contains at
most one chosen vertex; a square containing one has `d(Q)=0` and an empty
square has `d(Q)=1` (take `H=|0⟩⟨0|`, `ρ_i^{x_i}=H`). There are `4α`
occupied squares, so `Σ_Qd(Q)=n²−4α`. At `n=7,9` this is `9`; at `n=11` it
is `13`. The claimed bound is therefore exact/tight at `n=7,9` and weak for
`n≥11` (it is not claiming to improve Hales there). This is consistent with
the preview's `(n²−9)/4` formula and explains why `n=5` is excluded: at
`n=5` the Hales set has size 5 and `Σ_Qd=5<9`; indeed `(25−9)/4=4<5=α`.
The pattern `Σ_Qd≥9` is the whole content.

**(F7) Relation to `θ`.** `m≤θ` is the Beigi bound; the target is
`m≤θ²−δ` with `δ=θ²−(n²−9)/4∈[δ_7,9/4−π²/8)≈[1.006916,1.016300)` (δ_7=1.006915699…). Since `m` is an integer and
`⌊θ²⌋=(n²−5)/4`, the target is exactly `m≤⌊θ²⌋−1`. Any proof must produce
a quantitative gap of at least `δ>1` below `θ` (or a direct integrality
argument), not merely a tiny strict inequality.

### 3.4 Explicit Lovász dual certificate for `C_n²`; what the Hamming split is

For odd `n`, put `c=cos(π/n)` and `t=θ(C_n)²=n²c²/(1+c)²`. Consider the
translation-invariant matrix
\[
S=tI-J+\alpha\,A_{\rm axis}+\beta\,A_{\rm diag},
\qquad
\alpha=\frac{t}{2c},\qquad
\beta=\frac{t}{4c²}, \tag{θ-dual}
\]
where `A_axis` is the adjacency matrix of the four "side" moves
`(±1,0),(0,±1)` and `A_diag` that of the four diagonal moves `(±1,±1)`.
Equivalently `Y=αA_axis+βA_diag` is supported on the edge set of `C_n²` and
splits the edge set by **Hamming distance** 1 (side) and 2 (diagonal).
Fourier diagonalisation on `Z_n²` gives eigenvalues
\[
s_{j,k}=t-n²\delta_{j0}\delta_{k0}
+2\alpha(\cos\tfrac{2πj}{n}+\cos\tfrac{2πk}{n})
+4\beta\cos\tfrac{2πj}{n}\cos\tfrac{2πk}{n}.
\]
At `(0,0)`, `(j,k)=(±(n−1)/2,0)`, `(0,±(n−1)/2)`, and
`(±(n−1)/2,±(n−1)/2)` these vanish; all other modes are nonnegative
(numerically checked for `n=7,9,11`; the minimum eigenvalue is at roundoff
`≈−2·10⁻¹⁴`). Thus `S≽0` and `t=θ²`; this is a dual certificate with
edge weights only in the two Hamming classes.

The "Lovász Gram slack" for a feasible primal `X` is then
`⟨S,X⟩=t−⟨J,X⟩` (for `TrX=1`). For a protocol-constructed Beigi matrix
`B/TrB` it equals `θ−m`. It can be made arbitrarily close to zero on
θ-optimal `X`; hence this identity alone cannot yield the needed `>1` gap.
A "Hamming-distance decomposition retaining within-clique cross terms" is
very plausibly a decomposition of this or a related expression into side vs
diagonal terms: dropping the diagonal weight (`β=0`) gives the much weaker
axis-only bound `23.223…` (n=7) and `39.240…` (n=9) after reoptimizing the axial weight; setting `β=0` while retaining the full-certificate `α=θ²/(2c)` is not itself a dual certificate, so the diagonal
(distance-2) terms—precisely the diagonals *inside* each `2×2` clique—cannot
be discarded. This is a reconstruction of the phrase's likely meaning, not
a quotation or a verified step of the paper. The actual way the protocol
constraints are fed into the slack is unavailable.

### 3.5 Facts about the cycle `C_n` (context / consistency)

For `C_n`, `α(C_n)=⌊n/2⌋=(n−1)/2` and
`α*(C_n)≤⌊θ(C_n)⌋=(n−1)/2` for odd `n≥5` (the latter follows from Beigi
alone). A one-dimensional analogue of (Gap) holds trivially: for edges
`e={j,j+1}`, `d_e=1−Σ_iTr(ρ_i^j+ρ_i^{j+1})≥0` by the same trace bound (a
two-vertex clique), and `Σ_ed_e=n−2m≥1` because `m` is an integer. Thus the
1D odd-cycle bound needs only trace-defect nonnegativity plus integrality;
the new difficulty in dimension 2 is that the same argument gives only
`n²−4m≥0`, i.e. `⌊n²/4⌋`, which is 12 for `n=7` and 6 for `n=5`, far
weaker than the claimed 10 (and than the classical 10). The claimed
`(n²−9)/4` is a genuinely stronger, dimension-2 phenomenon.

For the higher powers, the square bound plus `θ(C_n)≈n/2−O(1/n)` is
numerically consistent with the claimed `θ(C_n)^k−(6/25)n^{k−2}/2^k` deficit
(the constant is far below what the square deficit times `θ^{k−2}` would
give); but the preview's `k≥3,n≥6k` theorem is not derived here.

---

## 4. Mapping the named ingredients to reconstructed content, and the actual gaps

| Preview phrase | What is rigorous/available | What is missing/unidentified |
| :--- | :--- | :--- |
| "unitary Cauchy–Schwarz estimate" | (CS), (tCS), twisted-form positivity in Beigi's proof | the specific operator/index and the inequality actually used in Theorem 1(a) |
| "Powers–Størmer inequality for generically indefinite clique remainders" | (PS) for PSD pairs; `R(Q)` as in (3.2) can indeed be indefinite for nonuniform `H` (F4); trace bound for orthogonal sub-`H` sums (F1–F3) | how (PS) is applied to an indefinite `R(Q)`; which positive parts `A,B` are used; why it improves the θ bound |
| "Hamming-distance decomposition of the Lovász Gram slack that retains within-clique cross terms" | dual certificate (θ-dual) has exactly side (`h=1`) and diagonal (`h=2`) weights; `⟨S,X⟩=θ−m`; dropping diagonal weights degrades the bound badly | the decomposition of the *protocol-dependent* slack and any inequality bounding its within-clique cross terms downward |
| "halved clique defect" | natural defect is `d(Q)=Tr(H−Σ_iA_i(Q))≥0` (F3); a "halved" candidate could be `(1/2)(TrH+TrS(Q)−||R(Q)||_1)=TrH−TrR(Q)_+` or `d(Q)/2` | the preview gives no definition; no candidate has been derived as the needed lower bound; the final constant is `9`, not `9/2`, so the factor 2 matters |
| "odd-cycle trace-norm alternation criterion" | the only proved 1D trace-defect statement is trivial (`Σ_ed_e≥1`); no alternating trace-norm inequality located in the accessible literature | the theorem statement (Theorem 1(a)) is wholly absent; this is the central missing estimate |
| `α*(C_n^{⊠2})≤(n²−9)/4` | equivalent to (Gap); arithmetic and Hales sharpness checked; `n=7` bound 10, `n=9` bound 18 | a proof of (Gap); no counterexample found |

### 4.1 Candidate precise gap statements

The following are the smallest precise statements whose proof would close the
public reconstruction; all are **not proved here** and are not stated in the
preview.

**Gap Lemma G.** For odd `n≥7`, every finite-dimensional protocol (E) on
`C_n⊠C_n` satisfies
\[
\sum_{(a,b)\in Z_n²}\Big(1-\sum_{i=1}^m\sum_{u\in Q_{a,b}}\operatorname{Tr}\rho_i^u\Big)\ge 9.
\]

Equivalent forms: `m≤(n²−9)/4`; `4m+9≤n²`; with the notation above
`Σ_Q Tr(H−Σ_iA_i(Q))≥9`.

**Stronger operator statement (candidate).** There should be an
operator-valued inequality of the shape
`Σ_Q Φ(H, A_1(Q),…,A_m(Q)) ≥ 9·I` (or a trace version with a trace-norm
remainder) for a function `Φ` built from the positive parts of `R(Q)` and
controlled by (PS). The preview's wording suggests such a statement, but no
formula can be derived from the preview and I did not find one in the
accessible literature. In particular, the "defect" one needs cannot be
obtained by summing nonnegative operator inequalities with the usual
θ-feasible constraints alone, because all such constraints are already
satisfied by θ-optimal matrices.

**Possible "halved defect" side condition (speculative).** The quantity
\[
\widetilde d(Q):=\frac12\big(\operatorname{Tr}H+\operatorname{Tr}S(Q)-\|R(Q)\|_1\big)
=\operatorname{Tr}H-\operatorname{Tr}R(Q)_+
\]
is nonnegative, vanishes when `S(Q)=H`, equals 1 when `S(Q)=0`, and is `≤d(Q)`.
If the paper's "halved clique defect" is this quantity (or `d(Q)/2`), a proof
of a lower bound on `Σ_Q\widetilde d(Q)` combined with (PS) could be the
missing chain. I emphasize this is a guess; the constants do not match
`9` transparently and no such inequality was proved or found.

### 4.2 What is needed to turn the reconstruction into a proof

1. A precise definition of the "halved clique defect" and of the "trace-norm
   alternation criterion" (Theorem 1(a)), including all normalizations.
2. A proof of (Gap), or equivalently of the weighted operator inequality
   above, using only (E) (arbitrary finite-dim `H`, general POVMs) and the
   standard lemmas.
3. A check that the proof does not silently assume `H=I/d`, that all
   effects are projectors on the Bob side, or that different messages'
   clique sums commute with `H`. (F4 shows indefiniteness is real; any
   domination statement such as `−H≤R(Q)≤H` must be proved, not assumed.)
4. A public Lean artifact / full manuscript to verify the page's
   formal-verification claim.

Until items 1–2 exist, a soundness verdict of "proved" is impossible from the
public record; the correct status is "claimed, unverified from accessible
materials". The standard parts I reconstructed are sound and are not in
question; the unresolved part is precisely the strict improvement over θ.

---

## 5. Hypotheses audit (what the claimed theorem must cover)

| Hypothesis | What is actually stated/needed | Reconstruction finding |
| :--- | :--- | :--- |
| finite dimension | preview: "finite-dimensional shared states"; `B` dimension `d_B` finite | **essential.** All trace, square-root, eigenvalue and Naimark arguments are finite-dimensional. No infinite-dimensional extension is claimed; compactness/trace-class limiting arguments would be extra work. `H` may be rank-deficient: use `supp H` or pseudoinverses for `H^{-1}`. |
| arbitrary state vs maximally entangled | preview explicitly: arbitrary finite-dimensional shared states, receiver marginal `H=tr_Aρ_AB` | The θ bound (Beigi) handles arbitrary `H`. The attempted improvement must too; uniform `H` makes `R(Q)≥0` (F4), so the nonuniform case is genuinely harder and cannot be reduced to `H=I/d`. |
| general POVM vs projective | preview: general POVMs | Naimark dilation justifies projective POVMs **on Alice**; Bob-side effects `ρ_i^u` need not be orthogonal projections or commute; same-message adjacent effects can overlap. The reconstruction (E) allows all this. |
| pure vs mixed shared state | not stated in preview | WLOG pure by purifying on an enlarged `A`; no loss. |
| maximally entangled | not assumed; only a special case | Beigi's proof works for arbitrary `H`; no maximally-entangled reduction is available or used in §3.1. |
| rank/support degeneracies | not discussed in preview | `H` can have zero eigenvalues; `H^{-1}` means generalized inverse on `ran H`; the example (F4) is full rank, so indefiniteness is not a degeneracy artifact. |
| integrality | `m` is an integer | Used: `θ(C7)²=11.0069…`, so `m≤θ` gives only `m≤11`; the gap `θ²−(n²−9)/4∈[1.006916,1.016300)` is what makes the target one below the floor. |

---

## 6. Lemma dependency table

Status key: `P` = present in preview (as prose/statement), `S` = standard
literature proof reconstructed here, `R` = reconstructed/proved in this note,
`M` = missing/unavailable, `C` = arithmetic check only.

| ID | Lemma / statement | Status | Source / where | Feeds |
| :--- | :--- | :--- | :--- | :--- |
| D1 | definition `C_n⊠C_n`, `u≃v`, `2×2` maximal cliques, each vertex in 4 | S | standard; §2.1 | all bookkeeping |
| D2 | ensemble definition (E) of `α*(G)`; equivalence with POVM protocol; purification/Naimark reductions | S | Cubitt et al.; Piovesan–Scarpa–Schaffner; §2.2 | statement of main bound |
| D3 | definition of `θ`, primal/dual forms; `θ(C_n)`, `θ(C_n⊠C_n)=θ(C_n)²` | S | Lovász; §2.3 | upper-bound comparison |
| L0 | `α*(G)≤θ(G)` via Beigi Gram matrix for arbitrary finite-dim `H`, general POVMs | S | Beigi 2010 (arXiv:1002.2488); proof recalled §3.1 | gives only `≤11` at `n=7` |
| L1 | `α*(C7²)≥10`, `α*(C9²)≥18` (Hales independent sets) | S/P | Hales; preview's equalities; §3.5 | lower side of exact evaluations |
| L2 | `θ(C7)²=11.006915699018139…`, `θ(C9)²=19.010381158129878…`; floors 11, 19; `(n²−9)/4=⌊θ²⌋−1` for odd `n≥7` | C | exact formula + numerical check §3.4 | shows target is one below floor |
| L3 | Powers–Størmer (PS) for PSD `A,B`; counterexamples for indefinite/non-Hermitian forms | S | Powers–Størmer 1970; task-7 audit | likely used in missing step |
| L4 | trace-norm variational formula / unitary CS / HS CS / twisted CS for `M≥0`; counterexample for indefinite `M` | S | standard; task-7 audit; §3.2 | likely used in missing step |
| L5 | `0≤A_i(Q)≤H`, `A_i(Q)A_j(Q)=0` for `i≠j` | R | (E); §3.3 | defect setup |
| L6 | trace bound `ΣTrA_i(Q)≤TrH=1`; hence `d(Q)≥0` | R | proved §3.3 (F3) | defect nonnegativity |
| L7 | double counting `Σ_Qd(Q)=n²−4m`; target ⇔ (Gap) | R | §3.3 (F3),(F5) | exact reformulation |
| L8 | Hales sharpness: `Σ_Qd(Q)=n²−4α`; equals 9 at `n=7,9`, 13 at `n=11` | C | §3.3 (F6); task-7 arithmetic | consistency of constant 9; excludes `n=5` |
| L9 | `R(Q)` indefinite example `H=[[.5,.3],[.3,.5]]`, `A_1=(8/25)e_1e_1`, `A_2=(8/25)e_2e_2` | R | §3.3 (F4) | refutes any implicit `Σ_iA_i(Q)≤H` assumption for nonuniform `H` |
| L10 | explicit θ-dual certificate (θ-dual) with side/diagonal Hamming weights `α,β`; slack identity | R/S | §3.4; numerically PSD | suggests meaning of "Hamming-distance decomposition"; shows θ alone insufficient |
| L11 | "halved clique defect" definition / inequality | M | not in preview; no formula found | central missing estimate |
| L12 | "odd-cycle trace-norm alternation criterion" (Theorem 1(a)) | M | only named in preview/introduction | would imply (Gap) |
| L13 | Gap Lemma: `Σ_Qd(Q)≥9` for all protocols on `C_n²`, odd `n≥7` | M | equivalent to Theorem 1(b); not proved here | main missing theorem |
| L14 | higher-power deficit `θ(C_n)^k−(6/25)n^{k−2}/2^k`, `k≥3,n≥6k` | P | preview only; not derived here | separate claim |
| L15 | other preview results (`α_*^frac`, `β_*`, asymmetric products, Table II) | P only | preview; definitions unavailable | out of scope of this note |

Dependencies of the conditional proof:
`D1,D2,(E)` → `L5` → `L6` → `L7`; `L7` + `L13` → Theorem 1(b).
The θ route is `D2` → `L0` → `m≤θ`; `L2` sharpens the integer gap but not
the bound. The unreconstructed route would need `L11`/`L12` (and probably
`L3`,`L4`,`L9`,`L10`) to prove `L13`.

---

## 7. Lean-formalization-ready skeleton (conditional; not compiled)

Because the reconstruction does **not** close, the following is a
formalization-ready *conditional* skeleton: the definitions and the exact
combinatorial reduction are spelled out; the missing Gap Lemma is an explicit
hypothesis (or `sorry`). It is written for Lean 4 + Mathlib-style notation and
is schematic—names/PosSemidef/trace API would need adaptation to the pinned
Mathlib version, and I did not compile it (only this markdown file may be
written by task-6).

```lean
import Mathlib

namespace ShannonAlphaStar

open scoped BigOperators
open Matrix

/-- Strong adjacency on the square `C_n ⊠ C_n` (vertices `ZMod n × ZMod n`). -/
def strongSqAdj (n : ℕ) [NeZero n] (u v : ZMod n × ZMod n) : Prop :=
  u ≠ v ∧
    (u.1 = v.1 ∨ u.1 = v.1 + 1 ∨ u.1 + 1 = v.1) ∧
    (u.2 = v.2 ∨ u.2 = v.2 + 1 ∨ u.2 + 1 = v.2)

/-- One-shot entanglement-assisted code on a finite graph `G` with `m`
messages in local dimension `d` (the ensemble form (E)). -/
structure EntAssistCode {V : Type*} [Fintype V] [DecidableEq V]
    (G : SimpleGraph V) (m d : ℕ) : Type where
  H  : Matrix (Fin d) (Fin d) ℂ
  ρ  : Fin m → V → Matrix (Fin d) (Fin d) ℂ
  hH : H.PosSemidef
  htr : H.trace = 1
  hρ : ∀ i u, (ρ i u).PosSemidef
  hsum : ∀ i, ∑ u, ρ i u = H
  horth : ∀ i j, i ≠ j → ∀ u v,
    (u = v ∨ G.Adj u v) → ρ i u * ρ j v = 0

/-- The `n²` anchored `2×2` cliques `Q_{a,b}` of the toroidal king graph. -/
def squares (n : ℕ) [NeZero n] : Finset (Finset (ZMod n × ZMod n)) :=
  Finset.univ.image fun p : ZMod n × ZMod n =>
    { (p.1, p.2), (p.1 + 1, p.2), (p.1, p.2 + 1), (p.1 + 1, p.2 + 1) }

/-- Trace defect `d(Q) = Tr H − Σ_i Tr A_i(Q)`. -/
noncomputable def defect {V : Type*} [Fintype V] [DecidableEq V]
    {m d : ℕ} (code : EntAssistCode (V := V) (⊥) m d) -- placeholder G
    (Q : Finset V) : ℝ :=
  (code.H.trace).re - ∑ i, (∑ u ∈ Q, code.ρ i u).trace.re

/-- The missing Gap Lemma, stated as a hypothesis. -/
def GapLemma (n : ℕ) [NeZero n] : Prop :=
  ∀ {m d : ℕ} (code : EntAssistCode (V := ZMod n × ZMod n)
      (SimpleGraph.fromRel (strongSqAdj n)) m d),
    9 ≤ ∑ Q ∈ squares n, defect code Q

/-- Conditional main theorem: Gap Lemma ⇒ `4m ≤ n² − 9`. -/
theorem alphaStar_sq_le_of_gap (n : ℕ) [NeZero n]
    (hgap : GapLemma n) {m d : ℕ}
    (code : EntAssistCode (V := ZMod n × ZMod n)
      (SimpleGraph.fromRel (strongSqAdj n)) m d) :
    4 * m ≤ n ^ 2 - 9 := by
  -- From (F3): ∑_Q defect = n² − 4m.
  -- This is a finite double-counting lemma (each vertex lies in four squares).
  sorry

end ShannonAlphaStar
```

Notes on the skeleton.

- `SimpleGraph.fromRel` is a schematic device; the real formalization should
  construct the simple graph explicitly (irreflexive/symmetric fields), or use
  `SimpleGraph.strongProduct` of `cycleGraph n` with itself.
- The definitions of `EntAssistCode` use the subnormalized ensemble form (E),
  so no POVM library is needed for the statement. The equivalence with the
  operational POVM definition would be a separate Lean theorem borrowing
  Naimark/HJW (not yet in Mathlib in a canonical form).
- `defect` as written takes a placeholder `G`; in a real file it should take
  only `H`, `ρ`, and `Q`, since the defect does not depend on `G`.
- The only unproved mathematical input in this conditional development is
  `GapLemma` (plus the routine double-counting proof); it is exactly the
  missing statement (Gap). Everything else in the main conclusion is
  elementary finite-sum algebra from (E).
- If one wants the integer floor form rather than `4m≤n²−9`, the arithmetic
  lemma `⌊θ(C_n)²⌋=(n²−5)/4` for odd `n≥7` is a separate real-analysis
  inequality, checked numerically for n up to 2000 in this audit; it is not
  needed for the Lean statement `4*m ≤ n^2 - 9`.

---

## 8. Open items for the team / what would change the verdict

1. **Obtain the full manuscript or Lean source.** Any one of TeX, Lean, or
   a review page with equations would turn §4 from a gap list into a check.
   The public URLs checked so far do not contain them.
2. **Prove or refute (Gap).** A direct proof of `Σ_Qd(Q)≥9`, or a
   counterexample protocol with `m=11` on `C7²`, settles the mathematical
   question. My reconstruction shows exactly where to attack: the remainder
   `R(Q)=H−Σ_iA_i(Q)` is PSD in the maximally-entangled/commuting case and
   indefinite only for nonuniform `H`; a trace-norm/positive-part argument
   must quantify this defect without assuming `Σ_iA_i(Q)≤H`.
3. **Audit the claimed trace-norm alternation criterion** once its statement
   is available: check dimension dependence, whether `H` is arbitrary,
   whether POVMs are projective only on the Alice dilation, and whether the
   constants in `(n²−9)/4` and `(6/25)/2^k` follow from the stated criterion.
4. **Independent numerics** (task-8 NPA/SDP, task-9 POVM search) can test
   whether the `m=11` exclusion is plausible; they do not replace the proof
   of the general n bound.

---

### Evidence pointers (for reproducibility)

- Preview text: `sources/paper_preview.txt` (pypdf text; NUL/control
  characters present; the PDF renders cleaner formulas—see page images or
  `pdftotext` alternatives). The exact theorem summary is on preview page 3
  and the hierarchy/Theorem 2 on page 4. The extracted text drops overbars;
  the PDF image shows `β_*(C̄_{2k+1})`, `α_*(C̄_{2k+1})` etc.
- Page metadata: `sources/paper_page.html`, lines around `badge`, `provenance`.
- Operator audit: `checks/operator_inequalities.py`,
  `results/operator_inequalities.json` (task-7). Summary: 25 tests, 23 passed,
  0 failed, 2 unavailable (the two proof-specific `R_B` / halved-defect
  statements).
- Independent follow-up validation by task-7 (operator-tester, appended to
  its notes/JSON under `remainder_proof_dependent_ambiguity`):
  it reproduced the 2×2 indefinite-remainder example (eigenvalues
  `−0.12, +0.48`, `Tr R=0.36>0`), the exact double-counting identity
  `Σ_Qd(Q)=n²−4m`, the support-projection proof of `d(Q)≥0`, and the
  uniform-`H` fact `R(Q)≥0`; it also confirmed that no
  `||R(Q)||_1≤d_B||B||_2` statement is supported by the preview. Its test
  counts remain 25 tests, 23 pass, 0 fail, 2 unavailable.
- Arithmetic/dual-certificate checks for this note were done locally with
  exact formulas and `numpy`/`scipy`; the values quoted are deterministic
  evaluations of the closed forms, not numerical optimization claims.
