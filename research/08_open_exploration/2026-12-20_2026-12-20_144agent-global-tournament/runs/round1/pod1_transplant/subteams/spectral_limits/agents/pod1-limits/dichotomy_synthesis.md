# Lead synthesis — the claimed Nov 2026 "flat-vs-contracting" dichotomy and its graph analogue

Sources inspected directly by the lead (primary LaTeX in
`.../subteams/operator_spaces/agents/p1c-w1/sources/`, and by `p1f-w1` after its
own download; see `agents/p1f-w1/source_dossier.md` for commit hashes and full
audit trail):

- OpenAI, **"VP and VNP are different"**, 23 Nov 2026,
  `vpvnp/build/Paper.tex` (1317 lines).
- OpenAI, **"Euclidean geometry in the asymptotic spectrum of tensors"**,
  24 Nov 2026, `euclid/build/main.tex` + 18 part files.
- Companion 24 Nov 2026 family-379 papers: `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent`,
  `The-matrix-multiplication-exponent-is-nine-fourths`, `Paths-trees-and-grids-separate-Valiants-hierarchy`,
  `An-exponential-bound-for-sunflowers`.

## 1. What the primary text actually says

**The phrase "flat-vs-contracting spectral-point dichotomy" IS a paraphrase of a
verified primary-text construction** — not of the OpenAI papers, but of
**Anthropic, "VP ≠ VNP over every field" (Claude, Anthropic; 70-page PDF with
Lean formalization)**, cached at
`agents/p1f-w1/sources/primary/anthropic/paper.pdf`:

- p.4, **Definition 2.1 (def_cases, "the two hypotheses")**: *"The proof
  consists of two cases, the contracting case and the flat case, according to
  which of two technical hypotheses (described next) holds. Both are hypotheses
  on the field k."*
  - **Contracting hypothesis:** there are an integer $\mu\ge2$ and a real
    $s\ge1$ with $s^2<\mu$ such that, for $V=\mathrm{Mat}_\mu(\mathbb F_2)$
    and every spectral point $\varphi$ on $V$,
    $\mathbb E_{a,W:\,\mathrm{rk}\,W=\mu}\,d_\varphi(a,a+W)^2\le
    s^2\,\mathbb E_{a,W:\,\mathrm{rk}\,W=1}\,d_\varphi(a,a+W)^2$.
  - **Flat hypothesis** (p.30, **Definition D.1**): *"All finite subsets of all
    Euclidean spaces, with their metrics, are prices."* (A price is a limit of
    nonnegative multiples of spectral-point pseudometrics $d_\varphi$;
    spectral points are Strassen spectral points: $\varphi(1)=1$,
    multiplicative, restriction-monotone/subadditive on covers, with
    $\varphi(\langle q\rangle_{uv})=q^{d_\varphi(u,v)}$.)
- p.6, **Theorem 2.2 (thm_alt, "the two cases")**: *over every field at least
  one of the two hypotheses holds*. The paper explicitly says: *"We do not know
  which of the two hypotheses holds, even over $\mathbb R$, nor do we show
  that the two are mutually exclusive."*
- Flat case: Euclidean configurations are prices; balanced wire networks cost
  about $k^{3/2}$ bits, giving $\log L\ge \ell k^{3/2}/16$
  (**prop_flat_rate**) and the bound of Theorem 1.1. Contracting case: no
  property of polynomials other than low degree is used; the argument ends in a
  diagonalization (**thm_contracting**, p.3).
- **Anthropic's own status:** the repository README states the result was
  discovered by an internal research Claude model and *"no human mathematician
  has checked the proof"*; a Lean 4 formalization is supplied.

**Resolution of the cases in the literature (verified primary note).**
Stefan Szeider, Zenodo 24630107 (28 Nov 2026), *"Combining Anthropic's proof of
VP ≠ VNP with OpenAI's spectral flats: the flat case holds, and the lower bound
is quantified"* (`agents/p1f-w1/sources/external/szeider_note.pdf`): OpenAI's
spectral-flats theorem (Thm 1.2 of "Euclidean geometry in the asymptotic
spectrum of tensors": *over every field there is a spectral flat of every
positive finite dimension*) implies Anthropic's flat hypothesis over every
field. *"Whether the contracting hypothesis also holds remains open."* The note
gives a Lean-checked combined lower bound $>2(\log_2 m)^{4/3}/1600^2$ using no
module of the contracting case. Also in the cache: arXiv:2611.38525 (Huanyi
Zhou, 28 Nov 2026), *"Asymptotic Spectral Geometry and the Complexity of
Tensors"*.

**The OpenAI papers (23/24 Nov 2026)** use a different, compatible vocabulary
and are the source of the spectral-flats theorem:
- OpenAI, **"VP and VNP are different"**, 23 Nov 2026,
  `vpvnp/build/Paper.tex` (1317 lines): Theorem 1.1 gives border-circuit lower
  bound $\exp(\Omega((\log n)^{5/4}))$; the proof is organised around a
  **hinge** (§2): a **strict shortening** hypothesis on the wire tensor
  $C_{D,m}$ (Definition, `\label{thm:shortening}`) versus its failure; the
  **stretch theorem** (`\label{thm:stretch}`) says strict shortening implies a
  superpolynomial-stretched lower bound. *"if geometry fails to prove hardness
  directly, its failure powers a hierarchy theorem."*
- OpenAI, **"Euclidean geometry in the asymptotic spectrum of tensors"**,
  24 Nov 2026, `euclid/build/main.tex` + 18 part files: defines a **spectral
  flat** (a copy of $\mathbb R^d$ with compatible spectral prices whose binary
  wires cost Euclidean lengths), proves the **mean-width law**
  (`\label{thm:flatlaw}`: the shared-label price on a flat is the normalized
  mean width; half the perimeter for a triangle), and **Theorem 1.2
  (`\label{thm:flats}`): over every field there is a spectral flat of every
  positive finite dimension**, by contradiction: largest flat $k\to$ cube
  exclusion $\to$ port graphs/compression/tagged permutations/catalysts/
  descent/diagonal argument.
- Companion 24 Nov family-379 papers: `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent`,
  `The-matrix-multiplication-exponent-is-nine-fourths` (*"Prices coming from
  Euclidean flats give ratio two. A different geometry is needed to reach
  9/4."*), `Paths-trees-and-grids-separate-Valiants-hierarchy`,
  `An-exponential-bound-for-sunflowers`.

So: the flat-vs-contracting dichotomy is **not rumor**; it is in Anthropic's
paper (and the flat case is proved from OpenAI's spectral-flat theorem by
Szeider). The exact phrase "flat-vs-contracting spectral-point dichotomy" is a
secondary paraphrase of Anthropic's "flat case / contracting case"; the words
"contracting case" and "flat case" are verbatim in the primary text.

## 2. Transferable global-in-$d$ proof operations

1. **Geometric price / wire-distance law**: price of a shared label is forced
   by the geometry of its placement (mean width). Global because it constrains
   one price system across all sites/labels simultaneously.
2. **Hinge dichotomy**: either the flat/rigidity regime forces the bound
   directly, or the failure of rigidity is converted into a
   compression/diagonalisation mechanism. A proof must supply *one of the two
   branches*, not a single inequality.
3. **Geodesic extension + shifted crossing → CAT(0)**: extend a spectral point
   to a new site along an interval, use exterior algebra for joint convexity,
   derive nonpositive curvature and a quadrilateral inequality.
4. **Largest-flat → cube-exclusion → port graphs/compression → contradiction**:
   a global obstruction built from bounded-degree graph control of mean squared
   distances and amortised simulation.
5. **Exterior/fermionic biased-sector prices and flag spaces** (in the
   companion papers: `exterior.tex`, `flags.tex`, `values.tex`, `packing.tex`)
   and **Cartier/curve residue** linearisation for border limits.

## 3. Graph analogue in Vrana's asymptotic spectrum $\Delta(\mathcal G,\le)$

A graph spectral point $\phi$ is monotone under co-homomorphisms, multiplicative
under strong product, additive under disjoint union, normalised. The relevant
known points on the minimal poset:
- **Flat / Hilbert-space points**: Lovász $\vartheta$, and the variants
  $\vartheta'=\vartheta^+=\vartheta$ (on $C_5,C_7,\overline{C_7},C_7^{\boxtimes2}$);
  these are the exact analogues of the Euclidean/Hilbert spectral prices. They
  all collapse to $\vartheta(C_7)=7\cos(\pi/7)/(1+\cos(\pi/7))$, with
  $\vartheta(C_7)\vartheta(\overline{C_7})=7$ exactly.
- **Other known points**: fractional Haemers $\mathcal H_f^{\mathbb F}$ (value
  $7/2$ on $C_7$, $7/3$ on $\overline{C_7}$) and fractional clique cover
  $\bar\chi_f$ (value $7/2$); both are strictly above $\vartheta(C_7)$ and
  agree on $C_7,\overline{C_7}$ in the relevant symmetric sense.

**The dichotomy to test.** "Flat" points = the Euclidean/Hilbert (Lovász /
$\ell_2$-Bessel / theta-body) class. "Contracting" = a non-Hilbert spectral point
whose body $C(G)$ is not the theta body of $\overline G$, i.e. one that breaks
the $\ell_2$-Bessel symmetry between $E$ and $\overline E$. The exact closed
assumptions a candidate must break are therefore Bucket 3 (Hilbert/PSD spectral
point / orthogonal representation) and Bucket 13 ($\ell_p$/Schatten pinching);
the missing graph analogue of the euclid compression branch is the Vrana
dual-corner lemma (map §5 Target (b)): a Kruskal-closed anti-blocking body that
bulges on $C_7$ and dents on $\overline{C_7}$ without being an $\ell_2$-Bessel
body.

**What our exact computations add (agents/pod1-limits/script.py).**
- The flat/Hilbert point $\vartheta$ is exact on all strong powers
  ($\vartheta(C_7^{\boxtimes d})=\vartheta^d$ via $M_7^{\otimes d}$), while the
  naive "mean-width-like" spectral observable on the tensor power, the Hoffman
  ratio bound, is **not** multiplicative: it equals $\vartheta$ at $d=1$ but
  exceeds $\vartheta^d$ with ratio growing like $\approx0.21(7/\vartheta)^d$.
  The same happens on $C_5$ (ratio $1.315,2.253,4.526,\dots$), so this is a
  calibration-consistent obstruction of the spectral-limit family, not a
  false $C_5$/$C_7$ separation.
- The full exact adjacency spectrum of $C_7^{\boxtimes d}$ (d=1..8) has
  empirical normalized spectral measure $\to\delta_0$; edge density
  $(3^d-1)/7^d\to0$ and degree $3^d-1\to\infty$. Thus dense graphon limits and
  finite-degree Benjamini–Schramm limits are trivial. (Dense graphon collapse is
  prior art: F24-C2 in the 2026-12-18 pan-math synthesis ledger; only
  rate-valued flag limits survive there.)

**Conclusion.** The primary VP≠VNP proof is verifiable: Anthropic's paper states
the flat-vs-contracting spectral-point dichotomy (the two cases) and OpenAI's
spectral-flats theorem supplies the flat case over every field (Szeider's Lean
note); the contracting case remains open. For Vrana's graph spectrum the
analogous dichotomy is precisely the open missing lemma: no non-Hilbert
(asymmetric/"contracting") spectral point is known, the flat/Hilbert points all
give $\vartheta$, and the standard spectral-limit observables we computed are
trivial or non-multiplicative. The true obstruction is the flat-spectrum
Inverse Theorem (map §5 Target (a)) / the asymmetric body lemma (§5 Target (b)).
