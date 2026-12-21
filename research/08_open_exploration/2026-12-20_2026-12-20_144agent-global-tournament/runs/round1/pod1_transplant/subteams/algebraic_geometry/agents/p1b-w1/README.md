# p1b-w1 — Primary-source audit of the claimed Nov-2026 VP ≠ VNP “flat-vs-contracting spectral-point dichotomy”

**Agent:** `p1b-w1` (Pod 1b, `algebraic_geometry`). **Status label:** `killed`
(as a primary-source attribution only; the preprints’ theorems are not refuted here).
`is_candidate=false`, `gate_passed=false`.

**Audit question.** Does the Nov-23/24-2026 OpenAI family-379 primary text contain a
theorem literally called or stating a *“flat-vs-contracting spectral-point dichotomy”*
proving VP ≠ VNP, or is that label an unattested paraphrase?

## Verdict

**Not verifiable from the available sources as stated; no such named dichotomy exists
in the audited LaTeX.** The five preprints (98 `.tex` files, 167,971 words) have
**0 occurrences** of `flat-vs-contracting`, `flat vs contracting`, `flat vs. contracting`,
and **0 occurrences of the stem `dichotom`**. All **10** occurrences of `contracting`
are ordinary tensor-index / wire contraction (none mentions flat, spectral, or
dichotomy). The VP/VNP Nov-23 paper contains **0** occurrences of `flat` and **0**
of `spectral point`; its only “hinge” is the **strict-shortening hinge**.

What *is* verified primary content:

1. **VP/VNP Nov 23** (`Paper.tex`): a **strict-shortening hinge**. No strict shortening
   of the diameter tensor $C_{D,m}$ ⇒ direct lower bound by an expander + hub-displacement
   argument; a strict shortening exists ⇒ Theorem `thm:stretch` boosts the border cost to
   $2^{n^\sigma}$ (replay / boundary / Cartier machinery).
2. **Euclidean geometry Nov 24**: spectral flat definition, Theorem `thm:flats`
   (*Existence of spectral flats*: over every field, every positive finite dimension),
   Theorem `thm:flatlaw` (mean width), Theorem `thm:hilbert`, Theorem `thm:geometry`
   (every complete geodesic spectral space is CAT(0)), and Definition `def:ports` /
   Proposition `lem:ports` (a largest spectral flat dimension $k$ ⇒ the finite field has
   ports). The proof of `thm:flats` is a **proof by contradiction on a $k$-dimensional
   grid**: largest flat dimension $k$ ⇒ cube exclusion ⇒ port graphs ⇒ compress exact
   networks using tagged permutations ⇒ approximate tagged gates ⇒ simulate ⇒ diagonal
   contradiction (`Z(a)-\widehat Z(a)=I` contradicts the strict price bound).
3. **Matrix multiplication Nov 24**: `intro.tex:154-155` — *“Prices coming from
   Euclidean flats give ratio two. A different geometry is needed to reach \(9/4\).”* —
   then tripod-ratio $6/(8/3)=9/4$, excluded under the strict-saving hypothesis, and
   compression of tensor powers (`thm:shaving`) contradicting list-distinctness volume
   (`thm:many`).
4. **Circuit lower bounds Nov 24**: an explicit **ports / no-ports case split on field
   characteristic** — *“Either outcome gives a circuit lower bound (Figure 1.1). The
   proof requires no classification of the characteristics.”* No ports ⇒ exterior
   minors, one row placement, entropy (Theorem `thm:loggraph`: $\beta\ge c\log n/\log(d+1)$
   for classes of Hadamard spaces without ports). Ports ⇒ compression/self-simulation
   contradiction.

## Provenance (captured read-only from `wick`)

- Source root: `/mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/`
- Repo `git HEAD`: `3344da59991ed94f9ba711217b29c1d760badfa6`,
  `2026-11-24 16:18:47 -0800`, “Merge pull request #6 from openai/codex/update-11-24”.
- Full manifest: `sources_snapshot.json` (112 files: sha256, bytes, lines, `.tex` words,
  all phrase hits) and `evidence/source_manifest.json`. Exact raw copies of the quoted
  source files are in `evidence/raw/` and were hash-checked against the remote inventory.

| preprint (README edition) | README sha256 | paper.pdf sha256 | `.tex` files | `.tex` words |
|---|---|---:|---:|---:|
| `VP-and-VNP-are-different-November-23-2026` | `e6e7e516…f65b1c` | `a5c07d85…4e811` | 5 | 14,477 |
| `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026` | `06a50b3c…fd2c8` | `7800f8d8…385e5` | 24 | 43,290 |
| `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026` | `c8386471…127834` | `ddde9ab7…5a01` | 28 | 54,327 |
| `Circuit-lower-bounds-for-Hamiltonian-cycle-and-the-permanent-November-24-2026` | `0251484a…de52` | `a7bab8a7…2be01` | 25 | 38,856 |
| `An-exponential-bound-for-sunflowers-November-24-2026` | `c1c6ddc9…feb75` | `47b3518a…990c` | 16 | 17,021 |

(Full 64-hex hashes are in `sources_snapshot.json` / `evidence/source_manifest.json`.)

Key `.tex` hashes (sha256 prefix): VP `build/Paper.tex` `e67f1b60…` (85,754 B, 1,317 lines);
Euclidean `build/intro.tex` `d954afc0…` (17,497 B, 314 lines), `diagonal.tex` `8b3c04de…`
(17,534 B, 324 lines), `ew.tex` `c32803ed…`, `hilbert.tex` `1747ba05…`, `curvature.tex`
`917a2c4c…`, `port-graphs.tex` `e723c3f8…`, `ports.tex` `a834dff8…`; MMM `build/intro.tex`
`e65c9d0d…`, `boundary.tex` `04391783…`, `obstruction.tex` `278bc0cc…`; Circuit
`build/intro.tex` `39c801f4…`, `entropy.tex` `41371df9…`.

**README statements.** VP/VNP README line 3: “OpenAI · November 23, 2026 edition”.
Line 5: *“The November 24 preprints in family 379, Euclidean tensor geometry and its
applications to complexity and combinatorics, subsume the results of this preprint.”*
Line 6 links `../Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026/paper.pdf`.
Line 13 links `../../lean/OAI/Computability/VPVNP/ClassSeparation.lean`.

**Absence / git-only records.**
- `Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026` is **not present**
  in the wick `preprints/` working-tree listing (the only matching dir is an unrelated
  Potts-Reconstruction-on-Trees preprint). It **is tracked in git HEAD** (16 files;
  hashes recorded). Its tracked `.tex`+README have 0 `contracting`, 0 `dichotom`,
  0 `compression`, 9 `flat` (not audited further).
- The `lean/` directory is **not checked out** in the wick copy. `ClassSeparation.lean`
  exists in git HEAD as blob `513ce5b4c02108143cadee0e1e612156349d2202`,
  **697 bytes, 29 lines**, sha256 `00840d6c82d4bf7f578f1766d3e153a401a3146ee60f355dbee8f185b8669c68`.
  It was read from the git blob but **not compiled/type-checked or axiom-audited**.
  Other referenced Lean files (`SpectralFlatLaw.lean`, `ExactExponent.lean`,
  `Separation.lean`, `FixedBase.lean`, `docs/107.md`, `docs/379.md`) are likewise
  tracked only; sizes/sha256 in the snapshot.
- `refs/family379_tex/*.tex` (10 files) are byte-identical to the corresponding
  Euclidean `build/*.tex`; they are not independent evidence.

## Phrase audit (all 98 `.tex` files; hits by file in `sources_snapshot.json`)

| phrase | occurrences | hit lines |
|---|---:|---:|
| `flat-vs-contracting` | 0 | 0 |
| `flat vs contracting` | 0 | 0 |
| `flat vs. contracting` | 0 | 0 |
| `contracting` | 10 | 10 |
| `flat` | 121 | 113 |
| `euclidean flat` | 7 | 7 |
| `spectral flat` | 14 | 14 |
| `ratio two` | 2 | 2 |
| `dichotom` | 0 | 0 |
| `compression` | 33 | 33 |
| `tagged permutation` | 12 | 12 |
| `cube exclusion` | 5 | 5 |
| `hinge` | 3 | 2 (only VP `Paper.tex:188,195`) |
| `tripod` | 28 | 26 |
| `spectral point` | 62 | 62 |

- `flat` by preprint: Euclid 82, Circuit 27, Sunflower 7, MMM 5, **VP 0**.
- `spectral point` by preprint: Euclid 41, Sunflower 10, MMM 9, Circuit 2, **VP 0**.
- `spectral flat` is entirely Euclidean (14). `euclidean flat` = Euclid 5, MMM 1,
  Sunflower 1. `ratio two` = MMM `intro.tex:155` (the quote spans 154–155) and a different context at
  Euclidean `width.tex:112` (compaction graph). `tagged permutation` = Euclid 5, MMM 7.
  `cube exclusion` = Euclidean 5. `compression` = MMM 14, Euclid 9, Circuit 9, VP 1.
- **All 10 `contracting` hits** (none mentions flat / spectral / dichotomy; all are
  tensor/wire/index contraction):
  `VP build/Paper.tex:867`, `VP build/references.tex:218`,
  `Circuit build/prices.tex:4`, `Euclid build/curvature.tex:125`,
  `Euclid build/intro.tex:6`, `Euclid build/intro.tex:22`,
  `MMM build/assembly.tex:144`, `MMM build/background.tex:49`,
  `MMM build/prices.tex:7`, `MMM build/shaving.tex:24`.
- `hinge`: only VP `build/Paper.tex:188` (“proof around that hinge…”) and `:195`
  (`\section{The hinge}\label{sec:hinge}`; two occurrences on that line). Absent from
  all four Nov-24 preprints.

## Closest actual primary statements (verbatim; full text in `evidence/primary_excerpts.md`)

**VP/VNP Nov 23 — the actual hinge** (`build/Paper.tex:185-195`, `278-288`):

> “if geometry fails to prove hardness directly, its failure powers a hierarchy theorem.
> We organize the proof around that hinge.” (186–188)
>
> `\section{The hinge}\label{sec:hinge}` (195). Definition `thm:shortening`: “A strict
> shortening is a finite sum identity for this tensor over a field, using \(A\) networks
> in the ball each of cost \(\le w\) where \(w+2D\log_2 A<2Dm\).” (203–211)
>
> Theorem `thm:stretch` (282–288): “If a strict shortening exists in the characteristic
> over consideration (which may be zero), then the border cost in
> Theorem~\ref{thm:separation} exceeds \(2^{n^\sigma}\), some \(\sigma >0\), for all
> sufficiently large \(n\).”

Subsection `\subsection{If wire cannot be saved}` (`:231`) gives the complementary
direct bound (bounded-degree expander, balanced cuts, hub displacement).

**Euclidean Nov 24 — the two questions and the contradiction flow**
(`build/intro.tex:166-177`, `204-211`, `243-247`, `diagonal.tex:1-7`, `301-310`):

> “There are two questions. If a spectral space contains a Euclidean flat, which tensor
> prices does its geometry force? And why must there be such flats in arbitrarily large
> dimensions? A \emph{spectral flat} of dimension \(d\) is a copy of \(\mathbb R^d\)
> with compatible spectral prices whose binary wires cost their Euclidean lengths.”
> Theorem `thm:flats`: “Over every field there is a spectral flat of every positive
> finite dimension.” (168–177)

> “We prove Theorem~\ref{thm:flats} by contradiction. If some Euclidean dimension cannot
> be realized, we will find a finite field over which spectral spaces uniformly exclude
> the corners of a fixed Euclidean cube.” (`ports.tex:4-6`)

Figure `fig:map` caption (`intro.tex:243-247`): “The proof by contradiction. The left
branch reduces network size exactly if it may use gates for tagged permutations. The
right branch implements those gates with a controlled error. …”

`diagonal.tex:3-7`: “Suppose that $k$ is the largest dimension of a spectral flat over a
finite field $F$. We shall construct two tensors on the same external wire ends whose
difference has price strictly below that of the through identity $I$. We shall then
compute this difference entry by entry and obtain $I$ itself.”

`diagonal.tex:301-310`: “$Z(a)-\widehat Z(a)=I,\qquad H(Z(a)-\widehat Z(a))=2RE.$ This
contradicts the strict inequality in Equation~\eqref{eq:diagonal-price}. Spectral flats
over each finite field therefore have unbounded dimension. … proves
Theorem~\ref{thm:flats} over every field.”

Supporting statements: `ew.tex:3` defines spectral flat; Theorem `thm:flatlaw`
(`ew.tex:161-166`) gives $\delta(V)=W(V)$ and $(\log q)W(V)$ for a shared $q$-label;
`curvature.tex:176-179` Theorem `thm:geometry` says every complete geodesic spectral
space is CAT(0); `port-graphs.tex:20-36,56-59` Definition `def:ports` and Proposition
`lem:ports` (“If a finite field $F$ has a largest spectral flat dimension $k$, then $F$
has ports.”).

**Matrix multiplication Nov 24** (`build/intro.tex:154-155`, `188-198`;
`boundary.tex:1-35`; `obstruction.tex:28-39,53-60`):

> “Prices coming from Euclidean flats give ratio two~\cite{oaG}. A different geometry is
> needed to reach \(9/4\).” (154–155)
>
> “The critical ratio occurs at three tips of a tripod with unit arms. The distances
> between tips are all two. If the shared-label rate is \(8/3\), the ratio is
> \(6/(8/3)=9/4\). Under the strict-saving hypothesis such a tripod cannot occur.” (188–191)

Proposition `prop:tripod` is the *Tripod principle* (`boundary.tex:15`). Theorem
`thm:shaving` (Compression of tensor powers) and Theorem `thm:many` (Volume of list
distinctness) close the contradiction.

**Circuit lower bounds Nov 24** (`build/intro.tex:131-140`, `144-166`, `183-197`;
`build/entropy.tex:4-13`, `54-65`):

> “A characteristic \emph{admits ports} when there are regular graphs of bounded degree
> and arbitrarily large order with the following expansion property. … Either outcome
> gives a circuit lower bound (Figure~\ref{fig:plan}). The proof requires no
> classification of the characteristics.” (131–140)
>
> “When expansion fails. … Part~\ref{part:no} chooses \emph{one placement of the rows}
> at which every low-rank term is cheap to supply. … In Euclidean space some bisection
> of any centered set of unit vectors gains only \(O(\sqrt d)\), by averaging over
> random bisections. Failure of expansion yields directions with the larger gain through
> an entropy inequality for random walks.” (144–166)
>
> “When expansion holds. In Part~\ref{part:port} the same geometry yields identities
> that compress a tensor network while preserving its value~\cite{oaG}. … A sufficiently
> small network for its coefficient table would let a program use compression to
> simulate its own count within its allotted time and add one.” (183–190)

Theorem `thm:loggraph` (`entropy.tex:54-65`): “Suppose that $\mathcal V_\pi(x)\le
\beta\mathcal E_P(x)$ for every placement $x$ in every member of a class of Hadamard
spaces without ports. Then $\beta\ \ge\ c\,\log n/\log(d+1)$.”

**Sunflowers Nov 24** uses the same geometry framework; its `.tex` has 7 `flat` and 1
`euclidean flat` hit, and no `contracting` / `dichotom`.

## Comparison with the repository paraphrase

`research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md`
§1, “The Asymptotic-Spectrum Hinge Dichotomy (Escaping Flat Euclidean Stagnation)”
(sha256 `245421d20a9e1aa4fb2e727826d019b0c47ed5a302443a8e5c516ba3f37990ec`).

**Supported by primary text.**
- Euclidean spectral flats / mean-width geometry are real primary objects (`thm:flatlaw`,
  `thm:hilbert`).
- The quotation “Prices coming from Euclidean flats give ratio two. A different geometry
  is needed to reach 9/4.” is verbatim — but in **MMM** `build/intro.tex:154-155`, not
  in Euclidean `intro.tex`.
- The tripod with three unit arms, common-label rate 8/3 and ratio 9/4 is in MMM
  `intro.tex:188-198` / `boundary.tex:1-35`.
- A ports / no-ports case split over field characteristic is in Circuit
  `intro.tex:131-140,144-166,183-197`, with the $c\log n/\log(d+1)$ Poincaré lower
  bound in `entropy.tex` Theorem `thm:loggraph`.
- VP/VNP Nov 23 has an actual “hinge” (`Paper.tex:185-195`).

**Repository interpretive synthesis, not verbatim.**
- “Hinge Dichotomy” as a *single unified theorem* across VP/VNP, Per/HC and $\omega=9/4$:
  the word `hinge` occurs only in VP/VNP Nov-23 `Paper.tex` (3 occurrences, lines 188
  and 195); `dichotom*` occurs **0** times in all 98 audited `.tex` files.
- “Branch 1 (Non-Euclidean / No-Ports Geometry) vs Branch 2 (Ports / Flat Rigidity ⇒
  Compression-to-Contradiction)” is not stated as a dichotomy in any one primary
  theorem. The Circuit paper splits by port admission (both outcomes give a lower bound);
  the Euclidean paper proves `thm:flats` by contradiction from a largest flat dimension;
  the MMM paper argues by contradiction from $\omega<9/4$ and excludes a tripod under
  the strict-saving hypothesis.
- Calling $\vartheta(C_7)$ “the exact complexity analogue” of the Euclidean-flat bound
  is repository interpretation; the audited primary texts state no graph / Shannon-capacity
  / $C_7$ analogy here.
- “a port-free Hadamard cone violating uniform Poincaré expansion by $\Omega(\log n)$ in
  `entropy.tex`” paraphrases Theorem `thm:loggraph`; the theorem’s statement says
  “class of Hadamard spaces without ports” and does not say “cone”.
- The repo’s “The primary VP/VNP hinge” is the **strict-shortening hinge**, not a
  flat-vs-contracting spectral-point split.

## What could not be verified / limitations

- No literal “flat-vs-contracting” theorem/phrase: 0 hits across the 98 `.tex` files
  (including `flat vs. contracting`: 0 in the first probe).
- `Paths-trees-and-grids…` is not on the wick working tree; only git HEAD objects
  recorded (16 files; no deep proof audit).
- Lean files are git-HEAD-only; not compiled or axiom-audited here.
- PDFs were not text-parsed; their sha256/size are recorded. The LaTeX sources are
  treated as the full proof text, per the READMEs (“The LaTeX source contains the full
  proof”).
- No web search: the audit is of the local wick snapshot at git HEAD `3344da5…`
  (2026-11-24).

## Reproduce

```sh
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/algebraic_geometry/agents/p1b-w1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
```

- `script.py` is offline, deterministic, prints one JSON object (0.13 s), and reads only
  `sources_snapshot.json` (sha256
  `c268d3cac141e485faa9e91077889aa4a4882e6df2c36cc58a8641005a326379`, 190,872 B).
- `output.json` is the exact captured stdout of `script.py` (102,345 B).
- `evidence/build_snapshot.py` deterministically rebuilds `sources_snapshot.json` from
  the captured probes in `evidence/remote_*.json` plus the hash-checked raw copies in
  `evidence/raw/` (no network needed to rebuild; the probes were captured once from wick).
- `evidence/primary_excerpts.md` collects the selected verbatim lines with file:line.

## Closed-bucket note

Not a candidate and no bound is proposed. Closest buckets: **3** (Hilbert-space/PSD:
the Euclidean-flat/Hilbert mean-width geometry is its continuous tensor-spectrum
analogue) and **4** (Banach-space/operator-norm extensions: the ports/no-ports Poincaré
expansion split). Nothing closed is re-proposed; the deliverable is source provenance
and a negative attribution result.
