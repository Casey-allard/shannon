# Logical-transfer audit: Nov-2026 Euclidean tensor prices / VP ≠ VNP → Vrana's Δ(G,≤) on C₇ vs C̄₇

**Agent:** `p1d-w1` (Pod 1d statistical mechanics / cluster expansions; Pod 1 transplant).
**Scope of this file:** the written analysis behind the negative verdict. Machine-checked
counts, hashes, quotations and page numbers are in `output.json` (produced by `script.py`
from the verbatim snapshots under `evidence/`).

---

## 0. Verdict in one paragraph

The claimed Nov-2026 **"flat-vs-contracting spectral-point dichotomy"** is **not a theorem
of either named primary text**. The word stem `dichotom` occurs **0 times** in the VP ≠ VNP
paper (TeX and PDF) and **0 times** in the Euclidean tensor-spectrum paper (TeX and PDF);
the phrase does not occur anywhere in the primary texts or in any of the three other
available family-379 LaTeX builds. In the Euclidean paper, "flat" refers only to a
*spectral flat* (a Euclidean space carrying compatible spectral prices), and "contracting"
occurs only as ordinary tensor contraction. Neither paper constructs a
⊠-submultiplicative, ⊔-additive, cohomomorphism-monotone graph functional (an element of
Vrana's Δ(G,≤)), and neither evaluates anything on C₇ or C̄₇. The only repo occurrence of
the claimed phrase is the tournament brief that asks for this audit. The **W32.3 window
remains open**: a G1-tight point with φ(C₇) < ϑ(C₇) must have
φ(C̄₇) ∈ (2.109916264174742, √5].

---

## 1. What the two named primary texts actually state

Snapshots (SHA-256-verified, 107 files) are in `evidence/`. Page numbers below are from
`pdftotext -layout` of the bundled `paper.pdf`; TeX labels are from the bundled `build/`
sources. All quotations are normalized only in whitespace and verified as exact substrings
by `script.py` (30 passages, all found, all unique in their source file).

### 1.1 "VP and VNP are different" (OpenAI, November 23, 2026)

* **Theorem 1.1 (separation), p. 2, `\label{thm:separation}`:**
  "Over every field, border circuits for $f_n$ require
  $\exp(\Omega((\log n)^{5/4}))$ gates. This is so even measuring approximation in degree
  $n$ only."
* **Corollary 1.2, p. 2, `\label{thm:projections}`:** the same lower bound for the directed
  Hamiltonian cycle polynomial and (outside characteristic two) the permanent; also
  determinantal complexity, including border determinantal complexity.
* **Theorem 3.1 (stretch), p. 6**; Lemma 3.2 (replay, p. 6), Lemma 3.3 (boundary
  evaluation, p. 7), Lemma 4.1 (p. 8), Proposition 4.2 (p. 8), Lemma 5.1 (Residue pins,
  p. 11), Lemma 5.2 (p. 12), Lemma 7.1 (epoch, p. 18).
* The abstract names the two proof inputs: "the rigidity of tensor networks priced in
  Euclidean space, and the ability to diagonalize even against degenerating nonuniform
  circuits by replaying their computations inside a wire budget."
* **No graph spectral point, no spectral flat, no dichotomy.** Counts in
  `Paper.tex`: `spectral point` 0, `spectral flat` 0, `flat` 0, `dichotom` 0,
  `asymptotic spectrum` 0, `Shannon` 0, `strong product` 0, `homomorphism` 0,
  `independence number` 0, `ξ`/Vrana 0.
  The single occurrence of `graph tensor` (Paper.tex line 261) reads
  "Place the graph tensor as $C_{D,m}$, one diameter per edge ($D=O(d)$), ..." — an
  individual graph tensor used inside the Euclidean wire-price proof, not a functor on all
  finite graphs and not an element of Δ(G,≤). The single `disjoint union` (line 794) is
  about memory buckets, not the graph semiring. `contracting` occurs once in the TeX (and
  twice in the rendered PDF), always as ordinary tensor contraction.

### 1.2 "Euclidean geometry in the asymptotic spectrum of tensors" (OpenAI, November 24, 2026)

**Definitions.**

* **Tensor spectral point** (`prices.tex` lines 23–29): "A \emph{spectral point} $F$
  assigns a nonnegative real number to each tensor. It preserves $0$ and $1$, is monotone
  under restriction, and satisfies $F(X\otimes Y)=F(X)F(Y)$, $F(X\oplus Y)=F(X)+F(Y)$."
  Here "$J$ is a finite set of at least two parties"; this is a Strassen **tensor**
  spectral point at a fixed party set, not a function on graphs.
* **Spectral flat** (`intro.tex` lines 170–172): "A \emph{spectral flat} of dimension $d$
  is a copy of $R^d$ with compatible spectral prices whose binary wires cost their
  Euclidean lengths." So "flat" is a Euclidean space carrying spectral prices — not a
  class of spectral points opposed to a "contracting" class.

**Theorems.**

* **Theorem 1.1 (Euclidean prices), p. 2, `\label{thm:main}`:** for every field $k$ and
  every real Hilbert space $K$ there is a compatible assignment $H(T;x)$ to every tensor
  over $k$ and every placement $x=(x_1,\dots,x_r)$ of its indices in $K$, with
  (1) wire cost $\|u-v\|$ and $H(\Delta_S(q))=W(S)\log_2 q$; (2) for each finite
  $S\subset K$ of positive diameter there is a tensor spectral point $F_S$ with
  $H(T;x)=W(S)\log_2 F_S(T)$ for tensors placed in $S$; (3) $H$ depends only on labelled
  distances and $H(T;tx)=tH(T;x)$.
* **Theorem 1.2 (Existence of spectral flats), p. 3, `\label{thm:flats}`:** "Over every
  field there is a spectral flat of every positive finite dimension."
* Proof architecture (repo-verified labels): by contradiction assuming a largest flat
  dimension $k$ (`ports.tex` lines 4–7: "We prove Theorem~\ref{thm:flats} by
  contradiction..."); field transfer (Lemma 7.1, p. 30), cube exclusion, bounded-degree
  port graphs, routing protocol, compression/descent/diagonal. This is a proof of
  *existence* of flats, not a dichotomy between two classes of spectral points.
* Other named results: Theorem 3.1 (Exact extension, p. 11); Corollary 3.4 (Geodesic
  extension, p. 15); Theorem 4.1 (Shifted crossing, p. 16); Theorem 4.3 (Curvature: every
  complete geodesic spectral space is CAT(0), p. 21); Lemma 5.1 (Homogeneous flat prices,
  p. 23); Proposition 5.2 (Copying a common label, p. 23); Theorem 5.3 (Mean width of a
  shared label, p. 25, `\label{thm:flatlaw}`); Theorem 6.1 (Isometry-invariant spectral
  prices, p. 27).

**Counts in the 24 Euclid `.tex` files (301,093 bytes).**
`flat` 82 (78 lines), `spectral flat` 14, `spectral point` 41, `contracting` 3,
`dichotom` 0, `dichotomy` 0, `asymptotic spectrum` 4 (title and intro usage),
`asymptotic spectrum of graphs` 0, `Shannon` 0, `zero-error` 0, `strong product` 0,
`independence number` 0, `independent set` 0, `homomorphism` 0, `cohomomorphism` 0,
`disjoint union` 0, `Lovasz/Lovász` 0, `clique` 0, `graph tensor` 2,
`Vrana` 1 (only as co-author in `intro.tex` line 140: Christandl, Vrana and Zuiddam
quantum functionals; the bibliography is not counted), `monotone` 2,
`C_7`/`C_{7}`/`C7` 0, `odd cycle` 0.
(The 90 `asymptotic spectrum` hits in the pdftotext file are the running page header
"Euclidean geometry in the asymptotic spectrum" repeated on each page; the body count is 4.)

All three occurrences of `contracting` are ordinary tensor contraction:
`intro.tex:6` ("contracting its first index with a two-dimensional index of another
tensor..."), `intro.tex:22` ("contracting wires produces a tensor whose price is at most
the sum of their prices"), `curvature.tex:125` ("Contracting the indices at the centers
against the two factors..."). None defines a class of spectral points.

The two occurrences of `graph tensor` are in `intro.tex:126–128`:
"For a single graph tensor, the tensor product of its edge wires~\cite{cvzgraph}, each
edge of dimension $q$ contributes its length times $\log_2 q$." The citation `cvzgraph`
is Christandl–Vrana–Zuiddam, *Asymptotic tensor rank of graph tensors* (Computational
Complexity 28, 2019). This is a price of one tensor; no strong-product identity, no
graph-semiring statement, and no C₇ / C̄₇ evaluation is given.

### 1.3 Absence of the claimed "flat-vs-contracting spectral-point dichotomy"

Patterns scanned case-insensitively (whole corpus, DOTALL for the within-N-chars ones):

| pattern | VP TeX | Euclid TeX | 3 companion TeX | VP PDF | Euclid PDF |
|---|---:|---:|---:|---:|---:|
| `flat-vs-contracting (any spacing/hyphen)` | 0 | 0 | 0 | 0 | 0 |
| `flat-vs-contracting literal` | 0 | 0 | 0 | 0 | 0 |
| `contracting spectral` | 0 | 0 | 0 | 0 | 0 |
| `spectral[- ]point dichotomy` | 0 | 0 | 0 | 0 | 0 |
| `dichotom (stem)` | 0 | 0 | 0 | 0 | 0 |
| `flat … contract` within 30 chars | 0 | 0 | 0 | 0 | 0 |
| `contract … flat` within 30 chars | 0 | 0 | 0 | 0 | 0 |

Companion TeX corpus = 69 `.tex` files (784,956 bytes) from the three other available
Nov-24 family-379 builds (matrix multiplication, sunflowers, circuit lower bounds).
Across all five available family-379 builds: `dichotom` 0. The one `Shannon` hit in the
companions is "Shannon entropy in bits" (`entropy.tex:199` of the circuit lower-bounds
paper), not Shannon capacity. `/home/callard/shannon` repo-wide ripgrep (excluding `runs/`)
finds the claimed phrase only in `COMMON_BRIEF.md:81` (the tournament brief itself).
Local repo-wide grep over `research/` (excluding `runs/`) for
`flat[- ]vs[- ]contract|flat.{0,5}contracting|contracting spectral|spectral.point dichotomy`
matched exactly one file, `COMMON_BRIEF.md:81`.

**Conclusion.** The phrase and its mechanism are rumor (or an externally fabricated
paraphrase) as far as the available primary record goes. Recorded as an absence with hit
counts; no theorem number or page can be cited because no such theorem exists. This is a
verifiable negative result, not a claim about unpublished work.

---

## 2. Vrana's asymptotic spectrum of graphs Δ(G,≤)

Primary-ish source in evidence: `evidence/refs/vrana_1903.01857.txt` = P. Vrana,
*Probabilistic refinement of the asymptotic spectrum of graphs*, arXiv:1903.01857v1
(5 March 2019). It restates Zuiddam's (arXiv:1807.00169) definition of Δ(G) (p. 1):

* **(S1)** `f(G ⊔ H) = f(G) + f(H)` — additive under disjoint union;
* **(S2)** `f(G ⊠ H) = f(G) f(H)` — multiplicative under the strong product;
* **(S3)** if there is a homomorphism `H → G` between the complements then `f(H) ≤ f(G)`
  (cohomomorphism monotonicity; the ⊠ and overlines are lost in pdftotext; the repo
  convention is `G ≤ H` iff there is a homomorphism `Ḡ → H̄`, matching map §4);
* **(S4)** `f(K_1) = 1`;
* **duality:** `Θ(G) = min_{f ∈ Δ(G)} f(G)` (eq. (2), p. 1);
* **Theorem 1.2, p. 2:** maps `F` on probabilistic graphs satisfying (P1)–(P4) are in
  bijection with Δ(G) via `f(G) = max_P 2^{F(G,P)}`;
* **Theorem 5.10, p. 23:** equivalent characterization by convex-corner-valued maps
  `G ↦ C_f(G) ⊆ R_+^{V(G)}` satisfying (C1)–(C4) (C_f(K1)=[0,1],
  C_f(G)⊗C_f(H) ⊆ C_f(G⊠H) ⊆ (C_f(G)*⊗C_f(H)*)*, C_f(G⊔H)=C_f(G)⊕C_f(H),
  homomorphism pullback). This is the form used in MASTER_OBSTRUCTION_MAP §5 Target (b);
  the map's five axioms are the repo's repackaging.

**Attribution note (repo commentary).** MASTER_OBSTRUCTION_MAP §4 says "From Vrana (2019,
Theorem 1.2) applied to {C5, C7, Cbar7, ...} with all exact co-homomorphisms ... and
strong-product bounds". In the actual Vrana 2019 paper, Theorem 1.2 is the converse
probabilistic characterization, not a theorem producing the affine-cone signature. The
signature (φ(C7)φ(C̄7) ≥ 7; φ(C̄7) ≤ φ(C5) ≤ φ(C7); etc.) follows directly from (S1)–(S4)
plus known point values and the cohomomorphism inequalities — the window arithmetic is
elementary and is re-derived exactly in `numeric_window` of `script.py`.

---

## 3. Transfer obligations and where the primary texts leave them

To turn the Euclidean/tensor-price machinery into an element of Δ(G,≤), one needs all of
the following. None is supplied by either primary text.

| # | obligation | VP ≠ VNP | Euclidean tensor spectrum |
|---|---|---|---|
| O1 | a single tensor spectral point (or compatible family) on graph-derived tensors of unbounded order | absent (`spectral` 0) | only `F_S` for a fixed finite site set `S` (`H(T;x)=W(S) log₂ F_S(T)`); no graph attachment |
| O2 | `G ↦ T_G` with `T_{G⊔H} ≅ T_G ⊕ T_H` (gives S1) | no functor; only one individual `graph tensor C_{D,m}` at line 261 | no functor; only `a single graph tensor` remark via CVZ (`intro.tex:126`) |
| O3 | `T_{G⊠H} ≅ T_G ⊗ T_H` (gives S2) | absent (`strong product` 0) | absent (`strong product` 0); only tensor-product multiplicativity `F(X⊗Y)=F(X)F(Y)` |
| O4 | cohomomorphism monotonicity `Ḡ→H̄ ⇒ T_G ≤ T_H` under local linear maps (gives S3) | absent (`homomorphism` 0) | absent (`homomorphism` 0); monotonicity is only under local linear maps at tensor parties |
| O5 | `T_{K_1}=1`, clique calibration `φ(K̄_m)=m` (S4 and gate) | absent | only `F(1)=1` for the unit tensor; no `K_1` assignment, no clique evaluation |
| O6 | graph-only value, independent of any placement `x` / site set `S` | n/a | **not supplied**: `H(T;x)` depends on labelled distances, is homogeneous `H(T;tx)=tH(T;x)`; on a flat the shared-label price is forced to normalized mean width `W(S)` (Thm 5.3); `F_S` changes with `S`; no canonical placement is attached to a graph |
| O7 | explicit evaluation/dichotomy on C₇ vs C̄₇ | absent (`C7`/`C_7`/`odd cycle` 0) | absent (`C7`/`C_7`/`odd cycle` 0) |

### Why the type mismatch is not cosmetic

1. **Object mismatch.** Δ(G,≤) consists of scalar functions on isomorphism classes of
   finite graphs with exact rules (S1)/(S2) for disjoint union and strong product.
   The Euclidean result is a price `H(T;x)` on the pair (tensor, placement in a real
   Hilbert space), or a tensor spectral point `F_S` at a fixed finite party set `S`
   (Strassen's tensor spectrum). A graph is not a tensor, and a placement is extra data
   absent from Vrana's object.
2. **Operation mismatch.** Tensor product of tensors and direct sum of tensors correspond
   to strong product and disjoint union of graphs only after choosing a graph-tensor
   functor. Neither text states or proves `T_{G⊠H}=T_G⊗T_H` or `T_{G⊔H}=T_G⊕T_H`.
   The single `graph tensor` usage in each paper is one tensor in a price calculation.
3. **Order mismatch.** Tensor monotonicity is under local linear maps ("restriction").
   Vrana's (S3) is monotonicity under homomorphisms between complements. No functor
   mapping graph homomorphisms to tensor restrictions is given (0 `homomorphism` hits in
   both papers).
4. **Normalization / scaling.** Even on the same tensor, `F_S(T)=2^{H(T;x)/W(S)}` depends
   on `S` through `W(S)`. On a spectral flat, `W(S)` is the normalized mean width of the
   convex hull of the sites (Thm 5.3, `thm:flatlaw`). There is no graph-canonical `S`.
5. **Unbounded order.** `C₇^{⊠n}` has `7^n` vertices; any natural graph tensor has order
   growing with the graph. `F_S` in Theorem 1.1 is tied to a fixed finite site set `S`
   (at least two parties); Theorem 6.1 supplies one compatible system in a fixed Hilbert
   space `K`, but its price still depends on placement `x`. No family over growing party
   sets, and no graph evaluation, is constructed.
6. **No C₇/C̄₇ content at all.** Neither paper mentions `C₇`, a 7-cycle, an odd cycle, or
   any graph value. So there is not even a numerical pair `(φ(C₇), φ(C̄₇))` to compare.

**Therefore no dichotomy of the claimed kind can be transferred: there is no object in
Δ(G,≤) to transfer it to.** The negative statement is about the available primary texts;
it does not assert that Δ(G,≤) lacks new points.

---

## 4. Repo commentary (not primary text; not re-proved here)

* **OAI-379 evidence card** (`research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md`
  lines 82–131): labelled "UNVERIFIED EXTERNAL CLAIM (abstract-level; no proof check)";
  across the 7 family-379 PDFs it records `zero-error` 0, `independence polynomial` 0,
  `strong product` 0, `independence number` 0, `theta function` 0, and 2 `Shannon capacity`
  hits that are bibliographic references to Alon 1998. It states the family "does not give
  a point of the graph asymptotic spectrum Δ(G)" and "supplies no reduction from
  α(C₇^{⊠n}) to a tensor price. Tensor rank/subrank-type prices are not capacity bounds."
  and that the arithmetic-complexity applications "imply nothing about α(C₇^{⊠n}) or
  Θ(C₇)". Our independent counts over the available snapshots agree with the card.
* **gen1_phase_d.md** (`research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_phase_d.md`):
  Theorem 9 (Universal Peeling–Haemers Collapse) gives, for every field, every order
  `s≥2`, every connected pattern `T` and every `T`-fitting `s`-tensor, `H_f(G) ≤ sr~(T) ≤
  ρ^θ(supp K)`; Theorem 8 gives `Φ(T)/b ≥ H_f(C_{2m+1}) = (2m+1)/2` for every spectral
  point on tight-rank odd-cycle blowups; Theorem 6 gives
  `2^{H_wire/W(S)} ≥ minrk(G)` for every pure wire-network factorization. On C₇ these are
  all `≥ H_f(C₇) = 7/2 = 3.5 > ϑ(C₇) = 3.317667...`.
  These are repo written proofs, not primary text; they close tensor-pullback routes.
* **Stage 41** (`research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/STAGE41_REPORT.md`
  lines 25–26, 87, 111): CS41-All-s-PR / CS41-Cross-All-s seal all ⊠-sound partition-rank
  invariants and OpenAI Nov-24 R1 crossing sums at `≥ H_f ≥ 3.5` (conditional on Stage 34
  T2.1/T2.2(1)). Repo written proof; not re-verified in this audit.
* **Escape C untouched.** gen1 §4 (lines 149–172) leaves intrinsic points of Δ(G,≤)
  outside tensor pullbacks (graph limits, `d_Δ`, non-tensorial graph-semiring valuations)
  open. The OAI-379 card's "Escape C" requires a candidate in the W32.3 window. Our
  negative audit does not close Escape C.

---

## 5. Exact window arithmetic (elementary, recomputed)

For any φ ∈ Δ(G,≤) (or any valid ⊠-submultiplicative monotone upper bound satisfying
complement duality):

* `C₇ ⊠ C̄₇ ⊇ K₇` gives `φ(C₇) φ(C̄₇) ≥ 7`.
* Hence `φ(C₇) < ϑ(C₇)` forces `φ(C̄₇) > 7/ϑ(C₇) = ϑ(C̄₇) = 1 + sec(π/7) = 2.109916264174742…`.
* With the cohomomorphism `C̄₇ ≤_co C₅ ≤_co C₇` ("C̄₇ ≤ C₅ via C₇ → C₅", C₅
  self-complementary), `φ(C̄₇) ≤ φ(C₅)`. If G1-tight `φ(C₅)=√5=2.23606797749979`, this is
  the W32.3 window `φ(C̄₇) ∈ (2.109916264174742, √5]`.
* `ϑ(C₇) = 7 cos(π/7)/(1+cos(π/7)) = 3.3176672073940958…`; `7/ϑ(C₇)` agrees with
  `1+sec(π/7)` to <1e-12. `H_f(C₇)=3.5 > ϑ(C₇)` (gap 0.18233279…).
* `script.py` re-checks these identities and the Lean/audited floor inequalities.

No numerical approximation enters the primary-source verdict; the only numerical content is
this exact window arithmetic (double-precision outputs; status `computer-assisted (exact
arithmetic)` would be an overstatement for floats, so call it numerical/elementary).

---

## 6. What was killed, what survives, and falsifiers

**Killed (as claims about the primary record):**

1. The existence of a Nov-2026 VP ≠ VNP "flat-vs-contracting spectral-point dichotomy":
   `dichotom` = 0 and every phrase variant = 0 in VP, Euclid, and the three other
   available family-379 builds; the only repo hit is the tournament brief itself.
2. Any claim that VP ≠ VNP or the Euclidean tensor-spectrum paper constructs an element of
   Vrana's Δ(G,≤): no graph functor, no strong-product multiplicativity, no cohomomorphism
   monotonicity, no clique normalization, no graph-only value.
3. Any claim that either paper evaluates a spectral point on C₇ or C̄₇ (0 hits).
4. The naive identification "tensor spectral point = graph spectral point": the axioms
   differ in object, operations and order (see §3).

**Not killed / still open:**

* The W32.3 window `φ(C̄₇) ∈ (2.109916…, √5]` with `φ(C₇) < ϑ(C₇)`.
* Intrinsic points of Δ(G,≤) outside tensor pullbacks (gen1 Escape C; graph limits,
  circle graphs, `d_Δ`, non-tensorial valuations).
* Tensor-price machinery as an arithmetic-complexity tool (VP ≠ VNP etc.); it is simply
  not a C₇ upper-bound engine in the available text.

**Falsifiers (smallest runnable checks):**

```bash
cd <this directory>
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
# refutes the absence verdict if any claimed_phrase_patterns occurrence becomes nonzero,
# or if a primary text yields a passage mentioning "dichotom"/"flat-vs-contracting".
grep -rniE "dichotom|flat[- ]vs[- ]contract|contracting spectral" \
  evidence/primary/VP_build evidence/primary/Euclid_build evidence/family379_other | wc -l   # expected 0
grep -rniE "spectral point|flat" evidence/primary/VP_build/Paper.tex | wc -l                  # expected 0
grep -rniE "strong product|homomorphism|Shannon|C_7|C7" evidence/primary/Euclid_build/*.tex | wc -l  # expected 0
```

A positive refutation of the *transfer* part would be an explicit formula `G ↦ T_G` and a
tensor spectral point `F` satisfying O1–O7 (in particular `T_{G⊠H}=T_G⊗T_H`,
`T_{G⊔H}=T_G⊕T_H`, cohomomorphism-to-restriction monotonicity, and a graph-only value)
together with distinct certified values on C₇ and C̄₇. None exists in the two papers.
