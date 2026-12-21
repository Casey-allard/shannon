# `p1f-w1` — Primary-source dossier: the claimed Nov-2026 “VP ≠ VNP flat-vs-contracting spectral-point dichotomy”

**Agent:** `p1f-w1` (Pod 1 / `spectral_limits`, worker 1)  
**Date:** 2026-12-20 (America/New_York)  
**Write scope:** this agent directory only; all files below are inside it unless marked *in-repo secondary* or *sibling cache (read-only)*.  
**Companion artifacts:** [`script.py`](script.py), [`output.json`](output.json), [`logs/script_run.log`](logs/script_run.log), [`README.md`](README.md), [`submission.json`](submission.json).

---

## 0. Bottom line (verifiability verdict)

1. **The claimed Nov-2026 VP ≠ VNP work is real primary text, not rumor, and I reached it directly.**
   - **OpenAI, “VP and VNP are different” (Nov 23, 2026 edition)** — `github.com/openai/math`, folder
     `preprints/VP-and-VNP-are-different-November-23-2026/`, `build/Paper.tex`, pinned commit
     `3344da59991ed94f9ba711217b29c1d760badfa6` (GitHub blob-verified).
   - **Claude (Anthropic), “VP ≠ VNP over every field”**, Hexagon preprint `2611.00954v1`, Nov 23 2026 —
     `github.com/anthropics/formal-math`, folder `vp-vnp`, commit
     `11b6c7e3c927df2658f513b6b68ea7f8929c62c5`; PDF `paper.pdf` (70 pp.) and Lean files fetched and SHA-verified.
     **Warning:** `arxiv.org/abs/2611.00954` resolves to an unrelated paper (“Spontaneous Chirality and
     Collective Chern Bands in a Dipole-Conserving Bose System”); `2611.00954v1` is hosted at
     `hexagonmath.org/2611.00954v1`, not on arXiv.
   - **OpenAI, “Euclidean geometry in the asymptotic spectrum of tensors” (Nov 24, 2026 edition)** — same repo/commit, `build/*.tex`.
   - **OpenAI, “The matrix multiplication exponent is nine fourths” (Nov 24, 2026 edition)** — same repo/commit, `build/*.tex`.
   - **OpenAI, “Circuit lower bounds for Hamiltonian cycle and the permanent” (Nov 24, 2026 edition)** — same repo/commit, `build/*.tex`.
   - **External secondary (independent) note:** Stefan Szeider, Zenodo DOI `10.5281/zenodo.24630107` (record 24630109),
     “Combining Anthropic’s proof of VP ≠ VNP with OpenAI’s spectral flats: the flat case holds, and the lower bound is quantified”, 28 Nov 2026.
2. **The exact phrase “flat-vs-contracting spectral-point dichotomy” is NOT in any primary text.** The words
   “flat-vs-contracting”, “flat vs contracting”, “contracting spectral point”, “dichotomy” and “non-Euclidean”
   all have **0 occurrences** across the five primary corpora (`vpvnp`, `euclid`, `nine-fourths`, `circuit`, Anthropic PDF extract).
   The phrase is a **secondary shorthand** — it occurs in the campaign brief `COMMON_BRIEF.md` line 81
   (1 occurrence) and is elaborated in the in-repo secondary note
   `research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md`.
3. **The *notion* is primary, but it lives in Anthropic’s paper, not in OpenAI’s VP≠VNP paper:**
   - Anthropic, **Definition 2.1** (`def_cases`, p. 4–5): “The proof consists of two cases, the contracting case and the
     flat case, according to which of two technical hypotheses (described next) holds. Both are hypotheses on the field k.”
     It defines a **Flat hypothesis** (every finite subset of a Euclidean space is approximated by scaled
     spectral-point pseudometrics) and a **Contracting hypothesis** (∃ μ≥2, ∃ s≥1 with s²<μ such that for
     `Mat_μ(F₂)` and **every spectral point φ**, `E_{a,W: rk W=μ} d_φ(a,a+W)² ≤ s² E_{a,W: rk W=1} d_φ(a,a+W)²`).
   - Anthropic **Theorem 2.2** (`thm_alt`, p. 6) / **Theorem D.2** (p. 30): over every field at least one of the
     two hypotheses holds; the paper explicitly says “We do not know which of the two hypotheses holds, even
     over ℝ, nor do we show that the two are mutually exclusive.” So it is a **case split (at least one holds),
     not an exclusive/proved-exhaustive dichotomy** with a known case.
   - **OpenAI’s VP ≠ VNP paper does not use “flat” or “contracting” at all** (`flat`=0, `contracting`=1 as the
     verb “contracting” in tensor contraction; `spectral`=0). Its hinge is **“strict shortening”**: Definition
     `thm:shortening` (Paper.tex lines 203–211); “If wire cannot be saved” (line 231) gives the direct proof, and the
     **stretch theorem** `thm:stretch` (lines 282–287) handles the existence of a strict shortening. Abstract:
     “The proof trades two kinds of hardness against one another: the rigidity of tensor networks priced in
     Euclidean space, and the ability to diagonalize even against degenerating nonuniform circuits by replaying
     their computations inside a wire budget.” “We organize the proof around that hinge.” (lines 187–188)
   - **OpenAI’s Euclidean-geometry paper proves the flat case** in the form: **Theorem `thm:flats`** (Theorem 1.2):
     “Over every field there is a spectral flat of every positive finite dimension.” (intro.tex lines 174–177).
     It is proved by contradiction: assume a largest spectral-flat dimension `k≥1` (intro.tex line 204), then
     cube exclusion + port graphs/compression/protocol + diagonal argument give a contradiction. Its geometry
     theorem `thm:geometry` says every complete geodesic spectral space is CAT(0) (a “Hadamard spectral space”).
     The paper openly uses the word **“spectral flat”**, **never “contracting”**.
   - **Szeider’s note** (external secondary, with Lean formalization) observes that OpenAI’s spectral-flat theorem
     implies Anthropic’s flat hypothesis over every field; the contracting hypothesis remains open. Szeider:
     “Anthropic’s proof of VP ≠ VNP distinguishes two cases, flat and contracting, and leaves open which of them
     occurs. We observe that a theorem of OpenAI on spectral flats, released one day later, shows that the flat
     case occurs over every field.”
   - **OpenAI’s “The matrix multiplication exponent is nine fourths”** is where the **tripod / 9/4** geometry is
     primary: “Prices coming from Euclidean flats give ratio two~\cite{oaG}. A different geometry is needed to
     reach \(9/4\).” (intro.tex lines 154–155); “The critical ratio occurs at three tips of a tripod with unit
     arms. The distances between tips are all two. If the shared-label rate is \(8/3\), the ratio is
     \(6/(8/3)=9/4\). Under the strict-saving hypothesis such a tripod cannot occur.” (lines 188–191). The word
     **“tripod” occurs 28 times in that paper and 0 times in the other four primary corpora**; the word
     **“non-Euclidean” occurs 0 times anywhere** — primary terminology is “nonpositive curvature”, “CAT(0)”,
     “Hadamard”, “tripod”.
4. **Status of “proved”:** these are primary research manuscripts (and Lean developments) released by OpenAI
   and Anthropic; they are *not* human-refereed. Anthropic’s README says “Both were written by AI models, and no
   human mathematician has checked the proof.” I verified file existence, provenance, hashes, verbatim wording and
   recomputed the stated constants; **I did not compile the Lean proofs or independently verify the proofs.**
   For C7 transplant purposes the artifacts are nonetheless genuine primary proof texts from which operations
   can be extracted.

---

## 1. Source map and exact provenance

| Short name | Paper | Edition | Where verified | Commit | Format verified |
|---|---|---|---|---|---|
| `vpvnp` | **VP and VNP are different** | Nov 23 2026 | `github.com/openai/math` → `preprints/VP-and-VNP-are-different-November-23-2026/` | `3344da59991ed94f9ba711217b29c1d760badfa6` | `build/Paper.tex` (85,754 B) + `references.tex`, `README.md`, `paper.pdf` listing |
| `anthropic` | **VP ≠ VNP over every field** (Claude, Anthropic) | Hexagon `2611.00954v1`, Nov 23 2026 | `github.com/anthropics/formal-math` → `vp-vnp/`; `hexagonmath.org/2611.00954v1` | `11b6c7e3c927df2658f513b6b68ea7f8929c62c5` | `paper.pdf` (70 pp, 1,023,554 B), `README.md`, `Statement.lean`, `Paper.lean`; own pypdf extract |
| `euclid` | **Euclidean geometry in the asymptotic spectrum of tensors** | Nov 24 2026 | `openai/math` → `preprints/Euclidean-geometry-...-November-24-2026/` | `3344da5...` | `build/*.tex` (25 files), `README.md` |
| `nine_fourths` | **The matrix multiplication exponent is nine fourths** | Nov 24 2026 | `openai/math` → `preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/` | `3344da5...` | `build/*.tex` (29 files), `README.md` |
| `circuit` | **Circuit lower bounds for Hamiltonian cycle and the permanent** | Nov 24 2026 | `openai/math` → `preprints/Circuit-lower-bounds-...-November-24-2026/` | `3344da5...` | `build/*.tex` (26 files), `README.md` |
| (context) | **Paths, trees and grids separate Valiant’s hierarchy**; **An exponential bound for sunflowers** | Nov 24 2026 | same repo/commit | `3344da5...` | `README.md` fetched; directory listings saved |
| (external secondary) | Szeider, *Combining Anthropic’s proof … with OpenAI’s spectral flats …* | 28 Nov 2026 | Zenodo record 24630109 (DOI `10.5281/zenodo.24630107`) | n/a | PDF fetched directly + pypdf extract; note is not a referee report |

**Repository HEAD at retrieval time (2026-12-20):** `openai/math` `main` =
`25d68c071b4859f800ddbe07a3d51f37830104d2` (committer date `2026-12-20T01:19:35Z`, message “Merge pull request #10 … Add December 19 mathematics manuscripts …”).
All cited files were pinned and fetched at Szeider’s cited commit `3344da59991ed94f9ba711217b29c1d760badfa6`, not at moving `main`.

**Hash verification:** `script.py` verified **93/93** Git blob SHA-1s against saved GitHub contents listings,
plus SHA-256 of every downloaded file (full list in `output.json → hash_audit`). Raw.githubusercontent downloads
of all primary `.tex`/README files returned HTTP 200. The Anthropic `paper.pdf` has SHA-256
`882f5eefb1e067cc8c99ddfe660c10d1d67f9fcee7b69364bd0bab06c0c1f97c` (same as the same-pod sibling cache).
The Szeider note PDF is 291,904 B (its own pypdf extract is `sources/external/szeider_note_pypdf.txt`).

---

## 2. Full retrieval / verification audit trail

| # | Tool / command / URL | Outcome |
|---|---|---|
| 1 | `curl https://raw.githubusercontent.com/openai/math/main/README.md` | HTTP 200, 4,417 B; stored `sources/raw_openai_README.md` |
| 2 | `curl https://api.github.com/repos/openai/math/contents/` | HTTP 200, 7,632 B; root listing |
| 3 | `curl https://api.github.com/repos/openai/math/commits/main` | HTTP 200; HEAD `25d68c0…`, date 2026-12-20T01:19:35Z |
| 4 | `git ls-remote https://github.com/openai/math.git HEAD` | exit 0, HEAD `25d68c0…` (git has network access) |
| 5 | `gh api repos/openai/math --jq .full_name` | exit 0, printed `openai/math` (gh CLI has network access) |
| 6 | `curl https://api.github.com/repos/openai/math/contents/preprints` | HTTP 200, 918,881 B; 787 entries; family-379 folders located |
| 7 | `curl …/contents/preprints/<folder>?ref=3344da5…` for 6 family-379 folders | 6/6 HTTP 200; listings saved in `sources/gh/` |
| 8 | `curl raw.githubusercontent.com/openai/math/3344da5…/preprints/<folder>/build/<file>` | 25 euclid + 26 circuit + 2 vpvnp + 29 nine-fourths build files + READMEs, all HTTP 200; 93/93 Git blob SHAs match API |
| 9 | `curl https://api.github.com/repos/anthropics/formal-math/commits/11b6c7e…` | HTTP 200; commit date 2026-11-23T21:43:48Z, message “vp-vnp: VP != VNP, paper and Lean proof” |
| 10 | `curl raw.githubusercontent.com/anthropics/formal-math/11b6c7e…/vp-vnp/{README.md,paper.pdf,Statement.lean,Paper.lean}` | 4/4 HTTP 200; `paper.pdf` 1,023,554 B, SHA-256 `882f5eef…`; blob SHAs match `anthropic_vpvnp.json` |
| 11 | `curl https://hexagonmath.org/2611.00954v1` | HTTP 200, 176,161 B; `<title>VP $\neq$ VNP over every field · Hexagon</title>` — real host of `2611.00954v1` |
| 12 | `curl https://arxiv.org/abs/2611.00954` | HTTP 200 but **wrong paper**: title “[2611.00954] Spontaneous Chirality and Collective Chern Bands in a Dipole-Conserving Bose System”. The Anthropic id is a Hexagon preprint, not arXiv. |
| 13 | `curl https://zenodo.org/records/24630109` and `…/24630107` and `https://doi.org/10.5281/zenodo.24630107` | all HTTP 200, 85,730 B, all redirect to record 24630109; title “Combining Anthropic’s proof of VP ≠ VNP with OpenAI’s spectral flats: the flat case holds, and the lowe[r bound is quantified]” |
| 14 | `curl -L https://zenodo.org/records/24630109/files/vpvnp_note.pdf?download=1` | HTTP 200, 291,904 B; stored `sources/external/szeider_note.pdf`; 4 pp. |
| 15 | `curl https://arxiv.org/abs/2611.38525` and `ar5iv.labs.arxiv.org/html/2611.38525` | HTTP 200; follow-up “Asymptotic Spectral Geometry and the Complexity of Tensors” (Huanyi Zhou, 28 Nov 2026; cites Anthropic Def. D.1 flat hypothesis and OpenAI spectral flats). Saved in `sources/web/`. Secondary context only. |
| 16 | `web_search` queries: “VP VNP November 2026 openai math”, “flat contracting spectral point VP VNP”, “Euclidean geometry asymptotic spectrum tensors”, “OpenAI VP and VNP are different November 23 2026” | returned Zenodo 24630109, follow-up 2611.38525, New Scientist, 36kr, kepuchina, Chinese technical press; confirmed public existence/context, no contradiction |
| 17 | `ssh -o BatchMode=yes wick 'cd /home/callard/shannon && CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B scripts/archive_search.py "<q>"'` for 5 queries + 1 `--all` | exit 0 every time; each 8 hits; mostly unrelated C7 uses of flat/spectral/contraction; only relevant hit is `c7_frontier_v2/seminar1/algebra_complexity_pos1.md` (the secondary note). Log: `logs/archive_search_remote.log` |
| 18 | local `python3 -B -W error scripts/archive_search.py "flat contracting spectral point"` | **fails:** `FileNotFoundError: … '/System/Volumes/Data/home/callard/shannon/.agents/state'` (hardcoded Linux path); remote index used instead |
| 19 | `git clone --depth 1 https://github.com/openai/math` | not needed (ls-remote + API contents + raw files at pinned commit gave full LaTeX); recorded honestly as not performed |
| 20 | `pdftotext` on macOS | not installed; independent extraction done with `pypdf` (available in Python) to `paper_pypdf.txt` (70 pages, 250,484 chars) and `szeider_note_pypdf.txt`; all cited Anthropic quotes were re-found in the pypdf extract |

No network attempt failed. All file hashes matched. Only audit anomalies: (i) arXiv id maps to a different paper;
(ii) local `archive_search.py` path failure; (iii) `pdftotext` absent (pypdf used instead).

---

## 3. Verified primary quotes (verbatim; file + lines from `output.json`)

Line numbers are from the files in this directory (`sources/primary/...`); matching is whitespace-insensitive
because the LaTeX and PDF extracts break lines/spaces differently. All 57 quotes in `script.py` were located
(57/57); the full list with exact line ranges is in `output.json → quotes`.

### 3A. Claude (Anthropic), “VP ≠ VNP over every field” (`sources/primary/anthropic/paper.pdf`; pypdf extract `paper_pypdf.txt`)

- **Definition 2.1 (`def_cases`, p. 4–5):**
  > “The proof consists of two cases, the contracting case and the flat case, according to which of two
  > technical hypotheses (described next) holds. Both are hypotheses on the field k.”
  (`paper_pypdf.txt` lines 185–187.)
- **Flat hypothesis (p. 5):**
  > “Flat hypothesis: For every finite subset V of a Euclidean space and every ε > 0 there are a spectral point φ
  > on V and a real number c ≥ 0 such that |c d_φ(u,v) − ‖u−v‖| ≤ ε for all u, v ∈ V.”
  (`paper_pypdf.txt` line 248; the PDF text extraction interleaves the math symbols.)
- **Contracting hypothesis (p. 5):**
  > “Contracting hypothesis: There are an integer μ ≥ 2 and a real number s with 1 ≤ s and s² < μ such that, for
  > the set V = Mat_μ(F₂) of the μ×μ matrices over the field with two elements and for every spectral point φ on V,
  > E_{a,W: rk W=μ} d_φ(a,a+W)² ≤ s² E_{a,W: rk W=1} d_φ(a,a+W)², where the means are over all matrices a and
  > all matrices W of the rank shown.”
  (`paper_pypdf.txt` lines 200–214 in the sibling extract layout; quote fragment verified at pypdf line 200.)
- **Theorem 2.2 (`thm_alt`, p. 6):**
  > “Over every field k at least one of the two hypotheses of Definition 2.1 holds, that is, one of the two cases
  > occurs.” (`paper_pypdf.txt` lines 268–269.)
  > “We do not know which of the two hypotheses holds, even over R, nor do we show that the two are mutually
  > exclusive.” (`paper_pypdf.txt` lines 270–271.)
- **Definition D.1 (p. 30):**
  > “Flat hypothesis: All finite subsets of all Euclidean spaces, with their metrics, are prices.”
  > “Contracting hypothesis: There are an integer μ ≥ 2 and a real number s with 1 ≤ s and s² < μ such that
  > D(μ) ≤ s D(1) for all prices on Mat_μ(F₂).”
  (`paper_pypdf.txt` lines 1575 and 200/1576; “We say that we are in the flat case if the flat hypothesis holds, and in
  the contracting case if the contracting hypothesis holds.”)
  > “Thus the contracting hypothesis says that for some μ the bound D(μ) ≤ √μ D(1) can be improved by a constant
  > factor.” (`paper_pypdf.txt` line 1580.)
- **Theorem D.2 (the two cases, p. 30):**
  > “At least one of the two hypotheses of Definition D.1 holds, that is, one of the two cases occurs.”
  (`paper_pypdf.txt` lines 1582–1583.)
  > “We do not show that the two cases exclude each other.” (`paper_pypdf.txt` line 1654; also “Theorem D.2 is not
  > effective: we do not know which case occurs, and the contracting case comes without a value for μ.”)
- **Proof-shape overview (p. 7–8):**
  > “In the flat case, Euclidean metrics are available and (2.4) gives the bound directly (Section 2.3). In the
  > contracting case the geometry is used differently: inequalities between lengths that hold for all spectral
  > points turn, by a duality, into identities between tensors (Section 2.4).”
  (`paper_pypdf.txt` lines 346–349.)
- **Nonpositive curvature (Appendix C, p. 24–25):**
  > “Appendix C. Prices have nonpositive curvature”; “Theorem C.1 (curvature bound for prices)”;
  > “every price is pulled back from the metric of a CAT(0) space”. (`paper_pypdf.txt` lines 1324, 1332, 1589.)
  The displayed bound is the Bruhat–Tits inequality:
  `|z y|² ≤ ½|z x|² + ½|z x′|² − ¼|x x′|²` for a midpoint `y` of `x, x′`, with equality in Euclidean space.
- **Proof architecture (p. 5, Figure 1 / §2.1):** common part tensors → prices → two crossing wires → nonpositive
  curvature (`thm_cn`) → **flat case or contracting case (`thm_alt`)**; flat case: Euclidean configurations are prices,
  balanced sets cost about `k^{3/2}` bits, lower bound `log L ≥ ℓ k^{3/2}/16` (`thm_flat_rate`);
  contracting case: Poincaré inequality (`thm_poincare`) → laws (`thm_laws`) → trees (`thm_tree`) → computations can
  be cut (`thm_cut`) → accelerator (`lem_circuit`) → diagonal argument, there are none (`thm_noacc`, `thm_contracting`).
- **Source note:** README: “The result was discovered by an internal research Claude model. This folder holds the paper
  and its Lean 4 formalization. Both were written by AI models, and no human mathematician has checked the proof.”
  (Anthropic README, 1799 B; also cited in Szeider note.)

### 3B. OpenAI, “VP and VNP are different” (`sources/primary/vpvnp/build/Paper.tex`)

- **Abstract (lines 30–35):**
  > “We prove that VP differs from VNP over every field. The lower bound holds for border circuits and is
  > superpolynomial, of the form exp(Ω((log n)^{5/4})). In particular it applies to the permanent outside
  > characteristic two. The proof trades two kinds of hardness against one another: the rigidity of tensor
  > networks priced in Euclidean space, and the ability to diagonalize even against degenerating nonuniform
  > circuits by replaying their computations inside a wire budget.”
- **Theorem 1.1 (separation, lines 70–73):**
  > “Over every field, border circuits for f_n require exp(Ω((log n)^{5/4})) gates. This is so even measuring
  > approximation in degree n only.”
- **The hinge (lines 185–188):**
  > “Thus the proof is not just a rigidity argument and not just an algorithmic lower bound …: if geometry fails
  > to prove hardness directly, its failure powers a hierarchy theorem. We organize the proof around that hinge.”
- **Strict shortening (Definition on lines 203–211):**
  > “In dimension D ≥ 2, let C_{D,m} consist of width-m cables on the D coordinate diameters of the Euclidean unit
  > ball (m ≥ 1). … A strict shortening is a finite sum identity for this tensor over a field, using A networks in
  > the ball each of cost ≤ w where w + 2D log₂ A < 2Dm.”
- **No strict shortening → direct proof (line 231, 233):**
  > “If wire cannot be saved” … “Suppose no strict shortening works (any D,m) over an algebraically closed field.”
- **Stretch theorem (lines 282–287):**
  > “If a strict shortening exists in the characteristic over consideration (which may be zero), then the border
  > cost in Theorem 1.1 exceeds 2^{n^σ}, some σ > 0, for all sufficiently large n.”
- **Border / Zariski (lines 58–59):** “By this we mean that we may take coefficient-wise limits of circuits, in the
  sense of Zariski closure over the algebraic closure.”
- **Cartier operators (lines 181–182):** “Cartier operators in positive characteristic are key to this step, even if
  we began in characteristic zero.”
- **Section headings:** `The hinge`; `If wire cannot be saved`; `Stretch theorem and reduction`;
  `Evaluation on the boundary: slicing to a curve`; `Reading a boundary value with residues`;
  `Architecture of replay`; `A geometry for iterating the saving`; `Clearing exterior links`;
  `Assembling the programs`.
- **Word audit:** `flat`=0, `spectral`=0, `dichotomy`=0, `hinge`=3, `strict shortening`=6, `contracting`=1
  (only “contracting” in the sense of tensor contraction).

### 3C. OpenAI, “Euclidean geometry in the asymptotic spectrum of tensors” (`sources/primary/euclid/build/*.tex`)

- **Theorem 1.1 (`thm:main`, intro.tex lines 40–58):**
  > “Let k be any field and K any real Hilbert space. There is a compatible assignment H(T;x) to every tensor over
  > k and every placement x=(x₁,…,x_r) of its indices in K with the following properties.”
  (1) binary wire between u,v costs ‖u−v‖; `H(Δ_S(q)) = W(S) log₂ q`;
  (2) for each finite S there is a spectral point F_S with `H(T;x)=W(S)log₂F_S(T)`;
  (3) price depends only on labeled distances and is homogeneous.
- **Theorem 1.2 (`thm:flats`, intro.tex lines 174–177):**
  > “Over every field there is a spectral flat of every positive finite dimension.”
- **Definition (intro.tex lines 170–172):** “A spectral flat of dimension d is a copy of ℝ^d with compatible spectral
  prices whose binary wires cost their Euclidean lengths.”
- **Theorem 4.3? — `thm:geometry` (curvature.tex lines 176–179):**
  > “Every complete geodesic spectral space X is CAT(0). In particular every spectral space embeds with prices in
  > such a space, called below a Hadamard spectral space.”
- **Proof strategy (intro.tex lines 166–211, 251–283):**
  > “There are two questions. If a spectral space contains a Euclidean flat, which tensor prices does its geometry
  > force? And why must there be such flats in arbitrarily large dimensions?” … “Assume there is a largest flat.”
  > “A configuration approaching the corners of a Euclidean (k+1)-cube could be filled in, rescaled, and passed to
  > a limit to give a larger flat. The bound on dimension thus excludes those corners uniformly. The rest of the
  > argument uses this geometric obstruction twice (Figure 1).”
  > “Under cube exclusion, bounded-degree graphs control the mean squared distance between all pairs of vertices by
  > the mean squared distance along their edges, for every placement in a spectral space.”
  Subsequent paragraphs: compress exact networks via tagged-permutation gates (`prop:oracle-descent`), approximate
  the tagged gates with borrowed wires (`thm:cheaptag`), then program the diagonal contradiction (`thm:collapse`).
- **Mean width law (`thm:flatlaw`, ew.tex lines 161–166; proof lines 203–223):**
  > “Suppose ℝ^D embeds isometrically in a spectral space. For every nonempty finite set V ⊆ ℝ^D, the price of its
  > binary diagonal is δ(V)=W(V). Consequently the price of a common q-valued label on V is (log q)W(V).”
  > “Averaging gives W(K)=½ per(K), with a segment counted twice in the perimeter.” (ew.tex lines 288–289;
  > for a planar convex polygon. For a triangle: `W(T)=½ per(T)` by lines 203–211.)
  `W(K)=√(2π) E s_K(G)=∫_{S^{D-1}} s_K(u)dσ_D(u)`, `G∼N(0,I_D)` (ew.tex lines 142–159).
- **Zariski-closure lemma (`lem:spectral-closure`, prices.tex lines 133–139):**
  > “In a fixed finite tensor format, if H(U;x) ≤ B for all nonzero U in a set A, the same bound holds at every
  > nonzero point of its Zariski closure.”
- **Field transfer (`lem:transfer`, ports.tex lines 12–14):**
  > “Fix an integer a ≥ 1. If spectral a-flats exist over every finite prime field, then they exist over every field.”
- **Contradiction start (ports.tex lines 4–9, 40–59):**
  > “We prove Theorem 1.2 by contradiction.” … “By Lemma 5.1, failure of Theorem 1.2 gives a finite prime field F
  > over which some dimension is missing. … There is consequently a largest realized dimension k ≥ 1.”
  > “Consider the distance matrix of the corners of the Euclidean unit (k+1)-cube. … Otherwise a pointed ultralimit
  > would realize the corners exactly. The flat rectangle theorem then fills in the cube by successive interpolation
  > on its coordinate edges (Section 4). Rescaling about its center by factors tending to infinity and taking a
  > pointed ultralimit would produce an entire (k+1)-flat.”
- **Word audit:** `flat`=45 (whole word; 82 raw substrings incl. flattening), `spectral flat`=14, `contracting`=3
  (all as tensor-contraction verb), `CAT(0)`=1, `tripod`=0, `non-Euclidean`=0, `dichotomy`=0, `hinge`=0.

### 3D. OpenAI, “The matrix multiplication exponent is nine fourths” (`sources/primary/nine_fourths/build/*.tex`)

- **Theorem (`thm:square`, intro.tex lines 13–15):**
  > “Over every field F, the exponent of square matrix multiplication is ω_F = 9/4.”
- **Flat vs tripod (`intro.tex` lines 153–155, 188–191):**
  > “Thus the ratio of a triangle’s perimeter to its shared-label rate is a lower bound on the exponent. Prices
  > coming from Euclidean flats give ratio two [oaG]. A different geometry is needed to reach 9/4.”
  > “The critical ratio occurs at three tips of a tripod with unit arms. The distances between tips are all two.
  > If the shared-label rate is 8/3, the ratio is 6/(8/3)=9/4. Under the strict-saving hypothesis such a tripod
  > cannot occur.”
- **Tripod principle (`prop:tripod`, boundary.tex lines 15–32):**
  > “Over an algebraically closed field, place three sites at pairwise distances a_i+a_j for i≠j, where
  > a₁,a₂,a₃ ≥ 0. Their common-label rate D(a) satisfies
  > D(a) ≥ D_*(a) := a₁+a₂+a₃ − (a₁⁻¹+a₂⁻¹+a₃⁻¹)⁻¹.”
  The reciprocal term is zero when any a_i=0. The second part: on three infinite rays forming a metric tripod with
  origin O, if the defect `D(a)−D_*(a)` vanishes at one positive triple, it vanishes at every positive triple
  (and similarly if it tends to zero as one arm tends to infinity with the other two fixed positive).
- **Boundary block (boundary.tex lines 3–13):**
  > “Consider a square matrix product of side n, with its two inputs and its output at the tips of a tripod with
  > three unit arms. Each of the three matrix indices is shared by two tips at distance 2, so the product tensor
  > has price 6 log n. A rank-r decomposition supplies that tensor from a label with r values shared by all three
  > tips. If the rate of this shared label is 8/3, its price is (8/3) log r, and price monotonicity gives r ≥ n^{9/4}.”
- **Nonpositive curvature connection (intro.tex lines 139–140):**
  > “The companion paper [oaG] extends these distances to spaces of nonpositive curvature.”
- **Word audit:** `tripod`=28, `9/4`=58 raw occurrences (many in formulas), `CAT(0)`=7, `strict-saving`=2,
  `flat`=5 raw (all as “flattening”/“flats” in the Euclidean-flat and flattening-rank senses; 0 whole-word `flat`),
  `non-Euclidean`=0, `dichotomy`=0.

### 3E. OpenAI, “Circuit lower bounds for Hamiltonian cycle and the permanent” (`sources/primary/circuit/build/*.tex`)

- **“Admits ports” (intro.tex lines 131–140):**
  > “A characteristic admits ports when there are regular graphs of bounded degree and arbitrarily large order with
  > the following expansion property. Place the vertices in any of its wire metric spaces. The mean squared
  > distance between two independent uniform vertices must be at most a fixed multiple of the mean squared distance
  > along a uniform edge. The same constant must work for all the graphs and placements. This is a nonlinear
  > Poincaré inequality. Either outcome gives a circuit lower bound (Figure 1). The proof requires no classification
  > of the characteristics.”
- **The two branches (intro.tex lines 144, 183):** “When expansion fails.” … “When expansion holds.” Under failure:
  one placement of the rows where every balanced cut is cheap (Part I); under expansion: port-graph compression +
  diagonalization (Part II).
- **Logarithmic Poincaré obstruction (`thm:loggraph`, entropy.tex lines 54–69):**
  > “Let P be the walk on a d-regular multigraph with n ≥ 2 vertices, d ≥ 1, and uniform stationary law π. Suppose
  > that V_π(x) ≤ β E_P(x) for every placement x in every member of a class of Hadamard spaces without ports. Then
  > β ≥ c (log n)/(log(d+1)) for an absolute constant c > 0.”
- **Binary lamp certificate (`lamp:certificate`, lamps.tex lines 26–43):**
  > “For every list of L balanced layouts on [n] there is a Hadamard metric cone in M, with unit points x₁,…,x_n of
  > barycenter zero and two points Z_{ℓ,0},Z_{ℓ,1} per layout, such that d(Z_{ℓ,0},Z_{ℓ,1}) ≤ 1,
  > ‖Z_{ℓ,v}‖ ≤ C√(m+log L), Σ_i ⟨x_i, Z_{ℓ,b_ℓ(i)}⟩ ≥ c n/√m for every layout. The constants are absolute.”
- **Exterior biased-sector price (`values.tex` lines 30–38):**
  > “A supplier (A_i,y_i,θ_i) puts this input at the site y_i and credits it θ_i units per degree. The value of a
  > list of suppliers is the largest biased sector price per copy, optimized over the number of copies,
  > λ((A_i,y_i,θ_i)_i) = sup_{ℓ≥1} (1/ℓ) max_p { H(Ω_{ℓ,p};y) + Σ_i θ_i p_i }.”
  where `Ω_ℓ((A_i))` is the exterior/top-degree wedge form of `⋀*(A_i ⊗ K^ℓ)`; `Ω_{ℓ,p}` fixes the exterior degree
  p_i at each input with Σp_i=ℓ dim E. Theorem `ext:star` (Exterior near-star estimate, lines 61–75) gives a
  Vandermonde matrix C with `0 ≤ Σ_i A(1,θ_i) − λ(C;y,θ) ≤ C₀M(1+N/q²)log N`; §“Exterior price rules” records
  superadditivity/Fekete limit, monotonicity, bias shift `+a dim E`, joint convexity/homogeneity, merge and
  diminishing-increments inequality.
- **Weighted price on ordinary tensor powers (`packing.tex` lines 21–52):**
  > `B_x(A)=lim_{ℓ→∞}(1/ℓ) max_a ( H([A^{⊗ℓ}]_a;x) + Σ_{i=1}^d a_i )`.
  > “At any fixed placement, the weighted price has Zariski-closed sublevels. It is monotone under legwise maps
  > preserving weight spaces and additive on grouped products when weights on pairs of letters are added.”
  Lemma `pack:value` also gives the sum estimate `B_x(Σ_j A_j) ≤ max_j B_x(A_j)+D_x log L` and transport estimate
  (lines 45–51). Theorem `pack:witness` (Packed binary witness, lines 100–123) constructs a single 0-1 tensor
  depending only on d,w with common side q₀ and a rowwise restriction to a weighted tensor controlling
  `dF(1)−Cd ≤ B_x(Û) ≤ dF(1)` and derivatives.
- **Pair laws without a common probability space (`flags.tex` lines 274–316; `values.tex` lines 94–103):**
  > “An event is a subspace expression in X, with its dimension in [0,1] interpreted as a probability. A finite
  > flag F is a decreasing filtration of X by such expressions, with finitely many real jump levels. … Two flags F,G
  > also have a pair law, determined by Pr(F≥a,G≥b)=dim_*(F_{≥a}∩G_{≥b}).”
  > “A family of these pair laws may fail to admit a common probability space. For example, take three distinct
  > lines in a two-dimensional space and normalize dimension by 1/2. Each line has probability 1/2, while each
  > pair has intersection probability zero. Three events with these probabilities would have union probability
  > 3/2. We therefore combine many events one pair at a time.”
  > “The same grid gives the joint law of any two such functions of F,G. This permits interpolation between two
  > flags even when a third flag has no joint law with them.”
  > “Intersection dimensions give a probability law for each pair of events. These laws need not extend to a joint
  > law for all the events, so in general we cannot sample a subset I and count its members.”
- **Flag metric (`prop flag:metric`, flags.tex lines 328–333):**
  > “After identification at distance zero, finite flags have a CAT(0) metric, with geodesic H_t=((1−t)F+tG)
  > defined by the two-flag construction. The completion is Hadamard. Positive dilation is a homothety. For fixed
  > Q the pairing with Q is ‖Q‖-Lipschitz.”
- **Dimension calculus (`prop flag:dimension`, flags.tex lines 175–190):**
  > “dim_* T = r binom(P,Q) − r(Q) is nonnegative, respects universal inclusions and adds on direct sums. For any
  > scalar map M, dim_* T = dim_* M(T) + dim_*(T ∩ ker M).”
- **Word audit:** `CAT(0)`=5, `tripod`=0, `non-Euclidean`=0, `dichotomy`=0; `contracting`=1 (verb only);
  `fermion`=0 (uses exterior/wedge language, not the word fermionic).

### 3F. Szeider external secondary note (`sources/external/szeider_note.pdf`, pypdf extract)

- Page 1 abstract:
  > “Anthropic’s proof of VP ≠ VNP distinguishes two cases, flat and contracting, and leaves open which of them
  > occurs. We observe that a theorem of OpenAI on spectral flats, released one day later, shows that the flat case
  > occurs over every field. Our contribution is this observation together with a Lean 4 development in which it
  > is checked.”
  (`szeider_note_pypdf.txt` line 8–10; whitespace-normalised matching.)
- It says the Lean proof of the combined theorem uses “no module of the contracting case”; Anthropic’s flat-case
  theorem is `Theorem E.11` with constant `c=1/1600²`; OpenAI `Theorem 1.2` = spectral flat in every positive finite
  dimension; cites Anthropic `hexagonmath.org/2611.00954v1`, OpenAI commit `3344da5…`.
- Szeider is a secondary observer; the note itself says no second kernel checker was run and that he did not read the
  two flat definitions or the Lean proofs. It is not a peer-reviewed verification.

---

## 4. Phrase audit (script-computed, whole-word unless noted)

| corpus | flat-vs-contracting | flat vs contracting | contracting spectral point | non-Euclidean | tripod | CAT(0) | spectral flat | hinge | strict shortening | strict-saving | contracting | flat |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `vpvnp` LaTeX | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 6 | 0 | 1 | 0 |
| `euclid` LaTeX | 0 | 0 | 0 | 0 | 0 | 1 | 14 | 0 | 0 | 0 | 3 | 45 |
| `nine_fourths` LaTeX | 0 | 0 | 0 | 0 | 28 | 7 | 0 | 0 | 0 | 2 | 4 | 0 |
| `circuit` LaTeX | 0 | 0 | 0 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 1 | 21 |
| Anthropic PDF extract | 0 | 0 | 0 | 0 | 0 | 25 | 0 | 0 | 0 | 0 | 68 | 73 |
| Szeider secondary note | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 0 | 0 | 0 | 8 | 15 |
| in-repo `COMMON_BRIEF.md` | **1** | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 2 |
| in-repo seminar1 `algebra_complexity_pos1.md` | 0 | 0 | 0 | 0 | 2 | 7 | 0 | 0 | 0 | 0 | 0 | 7 |

Additional raw substring checks: `dichotom` = 0 in all five primary corpora; `photon` = 0 in all five;
`fermionic` = 2 in `euclid`, 2 in `nine_fourths`, 0 in `circuit`; `contracting` in `vpvnp` is only the verb
“contracting” in tensor contraction (Paper.tex line 867); `flat` raw-substring counts include “flattening” /
“flatness” and are intentionally not used for the headline.

**Conclusion of phrase audit:** the exact label “flat-vs-contracting spectral-point dichotomy” is **secondary**.
The constituent **notion** “two cases: flat / contracting” is **primary in Anthropic’s paper** (Def. 2.1/D.1,
Thm 2.2/D.2); “spectral flat” and the existence theorem are **primary in OpenAI’s Euclidean-geometry paper**;
the **tripod / 9/4 vs Euclidean-flat / 2** geometry is **primary in OpenAI’s nine-fourths paper**.

---

## 5. What is proved, what is secondary gloss, what remains unverified

### 5A. Directly verified primary statements (existence + wording + hashes)
- OpenAI `vpvnp`: Theorem 1.1 (border circuit lower bound `exp(Ω((log n)^{5/4}))` over every field); Corollary 1.2
  (HC/permanent consequences); Definition of strict shortening; stretch theorem; the hinge proof organization;
  Zariski/border closure and Cartier operator use.
- Anthropic: Definition 2.1 / D.1 (flat and contracting hypotheses), Theorem 2.2 / D.2 (at least one holds),
  Theorem 1.1 / M.3 (permanent and HC lower bound under cases), nonpositive curvature Appendix C, proof architecture.
- OpenAI `euclid`: `thm:main` (Euclidean prices), `thm:flats` (spectral flat in every positive finite dimension over
  every field), `thm:geometry` (every complete geodesic spectral space is CAT(0)/Hadamard), `thm:flatlaw` (mean width
  of shared label on a flat), `lem:spectral-closure` (Zariski closure), `lem:transfer` (field transfer), cube-exclusion
  and port-graph/compression contradiction structure.
- OpenAI `nine_fourths`: `thm:square` (ω_F=9/4), `prop:tripod` (tripod principle, `D_*(a)=Σa_i−(Σa_i⁻¹)⁻¹`),
  unit-arm tripod ratio 6/(8/3)=9/4, Euclidean flats ratio two, `cor:tight`.
- OpenAI `circuit`: `thm:main` (border circuit lower bound `exp(c (log N)^2/(log log N)^2)`), `thm:loggraph`
  (logarithmic Poincaré obstruction for Hadamard spaces without ports), `lamp:certificate`, `ext:star`,
  `ext:value` (exterior biased-sector price), `pack:value` (weighted price Zariski-closed sublevels),
  `pack:witness`, `flag:dimension`, `flag:metric`, pairwise laws with no common probability space.
- Szeider external secondary: observation that OpenAI spectral flats imply Anthropic flat hypothesis over every
  field; Lean-checked port; contracting case open; lower bound quantified. (Secondary; not human-refereed.)

### 5B. Secondary gloss / interpretation only (not verbatim in primary)
- “flat-vs-contracting spectral-point dichotomy” (brief; seminar1 note): the *word* “dichotomy” is absent from all
  primary texts; Anthropic proves a **non-exclusive case split** (“at least one holds”, “we do not show that the two
  cases exclude each other”).
- “non-Euclidean / negatively curved CAT(0) spectral point” (seminar1): primary says “CAT(0)”, “nonpositive
  curvature”, “Hadamard spectral space”, “tripod”; never “non-Euclidean” or “negatively curved”.
- “flat Hilbert-space bound = Lovász θ(C7) stalling” analogy (seminar1): an analogy proposed by the secondary note,
  not a theorem in any primary text. No primary text mentions C7, θ, Shannon capacity, Vrana, or graphs as C7.
- “the flat/Euclidean rigidity forces explicit algebraic wire-shortening / network-compression identities, which
  compress a universal counting computation too cheaply and self-contradict” (seminar1): this is a fair *summary* of
  the euclid `thm:flats` proof-by-contradiction, but the primary text's `thm:flats` is a proof of existence of flats
  by contradiction (largest flat k → cube exclusion → compression/protocol → diagonal), not a separate theorem
  about graphs.
- “entropy photon-number inequality”, “fermionic biased-sector free energy”, “Cartier-Operator … eigenvector law”
  as named in the seminar1 note: no occurrence of “photon” in primaries; the primary names are `thm:loggraph`
  (logarithmic Poincaré obstruction), `ext:value` (largest biased sector price), `flag:*`, `entry` Cartier in
  `cartier.tex` (circuit paper) and `vpvnp` (Paper.tex lines 181–182). Treat these seminar labels as interpretive.
- “Zariski/border closure” — verified as primary operations (`lem:spectral-closure`; border in vpvnp/circuit/nine).
- “ported to Vrana's asymptotic spectrum on C7 vs Cbar7” — **no primary text mentions Vrana, C7, or Cbar7**;
  the transplant is entirely our own proposed mapping, not sourced.

### 5C. Unverified by this audit (no fabrication, no overclaim)
- I did not compile or kernel-check either Lean development, nor replay either proof. Statements “proved” below
  mean *stated as theorem in a primary research manuscript with Lean formalization claimed by authors*.
- The AI-generated proofs have not been human-refereed (Anthropic README explicitly says so; OpenAI README calls the
  manuscripts raw research data, not polished papers). The Lean proofs are claimed by OpenAI README (Lean proof
  pointer) and by Szeider's note for the combined theorem; I did not run `lake build`.
- Whether `VP ≠ VNP` is true is a mathematical fact claim by these manuscripts; my verification is provenance/text-level,
  not proof-level. Szeider's note itself says “We have no record that the two flat definitions were read against the
  papers in this way. The correspondence between the definitions and their description is not formally verified.”
- The arXiv id `2611.00954` is **not** the Anthropic paper (wrong paper on arXiv in this world); do not cite it as arXiv.
- The “flat-vs-contracting dichotomy” exact phrase should not be quoted as a primary quotation; quote Anthropic
  Def. 2.1/D.1 and Thms 2.2/D.2 instead.

---

## 6. Extracted concrete GLOBAL-in-d proof operations

Each row: operation → primary location → what is actually stated → status → role in the global-in-d argument →
C7/Vrana transplant caveat.

### O1. The strict-shortening hinge (OpenAI VP≠VNP)
- **Source:** `vpvnp/build/Paper.tex` §2 “The hinge” lines 195–277; Definition lines 203–211; stretch theorem
  lines 282–287; abstract lines 32–35; “We organize the proof around that hinge.” lines 187–188.
- **Stated:** either no strict shortening of the `C_{D,m}` diagonal tensor exists → direct expander + wire-rerouting
  proof of `exp(Ω((log n)^{5/4}))` (lines 231–276), or a strict shortening exists → stretch theorem `thm:stretch`:
  border cost exceeds `2^{n^σ}` for some σ>0. Stretch proof reduces to `thm:replay` (matrix weights by counting,
  lines 310–323), `thm:boundary` (eigenvector law from a curve residue, lines 328–337), and boundary evaluation by
  slicing to a curve / Cartier extraction (sections 4–5); the contradiction is `e_*Ω=0`.
- **Status:** definitions + theorems in primary LaTeX (written proof; Lean claimed in README; not human-refereed;
  not machine-checked here).
- **Global-in-d role:** the dichotomy is the whole proof architecture; both branches are uniform in the size
  parameter (all sufficiently large n), not a fixed-level bound. The strict shortening is a single fixed local tensor
  identity reused at all scales via tensor powers.
- **C7 caveat:** the hinge is about tensor-network wire cost in Euclidean space on `C_{D,m}` diameters and the VNP
  family `f_n`; no asymptotic-spectrum/graph theorem is stated. Porting “strict shortening” to `C7` would require a
  graph-tensor family with a comparable local identity; none is proposed or verified here.

### O2. Flat case vs contracting case (Anthropic)
- **Source:** Anthropic `paper_pypdf.txt` pp. 4–10 (Def. 2.1, Thm 2.2, §2.3–2.4), pp. 29–31 (Def. D.1, Thm D.2,
  proof Steps 1–8); Appendix C (p. 24–25).
- **Stated:** at least one of Flat (every finite Euclidean metric set is a price) or Contracting (∃μ≥2, s≥1,
  s²<μ with `D(μ) ≤ s D(1)` for **all** prices on `Mat_μ(F₂)`) holds over every field.
  - Flat branch: one Euclidean placement serves all balanced sets; complete-graph network `f_{k,ℓ}` has
    `2k²/9` wires crossing every balanced cut; with `k=r², ℓ=100r` gives `log L ≥ ℓ k^{3/2}/16`, i.e.
    `Ω((log m)^{4/3})` gates (Sections 2.3, E; Thm `thm_flat_rate`).
  - Contracting branch: `thm_poincare` on unitriangular groups `U_h` → Strassen duality → `thm_laws` rerouting
    laws → `thm_tree` tree networks cut into small subtrees → `thm_cut` cutting computation into short pieces →
    `lem_lowdeg` low-degree evaluation → accelerator → diagonal contradiction `V=1+V` (`thm_noacc`,
    `thm_contracting`); gives `2^{c(log m)^2/log log m}`.
  - Proof of Theorem D.2: failing contracting ⇒ compactness gives price on `Mat_μ(F₂)` with equality in
    quadrilateral inequality ⇒ Steps 1–7 show `|a,a′|²=rk(a−a′)` ⇒ CAT(0) flat-rectangle fills a Euclidean cube
    ⇒ flat hypothesis (p. 30, lines 1582–1648 of extracted text).
- **Status:** primary theorem statements + proof outline; full appendix proofs in the 70-page PDF; Lean formalization
  claimed in repo README; not read/compiled here.
- **Global-in-d role:** works at the level of all tensors on a fixed party set `V`, uniformly in circuit size;
  flat branch uses one placement for all `2^k` balanced cuts; contracting branch gives a theorem for all scales.
- **C7 caveat:** contracting is a hypothesis about *all spectral points on a fixed 7×7 matrix group* `Mat_μ(F₂)`
  (or general prices), not a property of a graph spectral point. Flat hypothesis is resolved by OpenAI's theorem.
  No direct graph-semiring theorem.

### O3. Euclidean spectral flats and mean-width law (OpenAI euclid)
- **Source:** `euclid/build/intro.tex` Theorem 1.2 (`thm:flats`) lines 174–177; `prices.tex` §1–2 definitions
  (spectral points, prices, placement, lines 8–131); `ew.tex` Theorem `thm:flatlaw` lines 161–245 and
  `W(K)=√(2π)E s_K(G)` lines 142–159; `curvature.tex` `thm:geometry` lines 176–179.
- **Stated:** over every field there is a spectral flat of every positive finite dimension; on a Euclidean flat,
  prices of tensors at sites are forced to be `W(S) log₂ F_S(T)` where `W(S)` is mean width of the convex hull
  (for a triangle `W=P/2`); the price of a common q-label is `(log q) W(V)`.
- **Status:** primary definitions/theorems with full proofs in tex; Lean pointer in README
  (`SpectralFlatLaw.lean#L98-L104`).
- **Global-in-d role:** proves flat case for all fields and all dimensions; the shared-label law is what makes
  Euclidean placement a universal price system. Flatness exists without specifying a single finite construction.
- **C7 caveat:** the graph analogue “flat ↔ Lovász θ” is **not** stated. For graph strong products one would need
  to relate graph spectral points to tensor spectral points on `Δ_S(q)` (CVZ edge-wire construction), which is the
  separate content of CVZ and is not in these papers.

### O4. Nonpositive curvature / CAT(0) spectral space (euclid + Anthropic + nine-fourths)
- **Source:** euclid `curvature.tex` Theorem `thm:geometry` (lines 176–179), proof lines 180–241 via shifted crossing
  `thm:crossing` (lines 21–38) and norm rigidity `lem:norm` (lines 94–168); Anthropic Appendix C `thm_cn`
  (p. 24–25); nine-fourths intro lines 139–140 & 188–202.
- **Stated:** every complete geodesic spectral space is CAT(0) (Hadamard); in every price the Bruhat–Tits
  midpoint inequality holds, with equality in Euclidean space; CAT(0) flat-rectangle property is used to fill cubes.
  In nine-fourths, “three tips of a tripod with unit arms … distances between tips all two … shared-label rate 8/3
  … ratio 6/(8/3)=9/4. Under the strict-saving hypothesis such a tripod cannot occur.”
- **Status:** primary theorems/proofs (euclid full proof; Anthropic appendix proof sketch/Theorem C.1; nine-fourths
  `prop:tripod`).
- **Global-in-d role:** gives the geometric space in which the flat case lives and supplies the non-Euclidean
  possibility used for the 9/4 bound; the tripod exclusion is the key rigidity input that makes the sphere-price
  computation work in all dimensions.
- **C7 caveat:** no C7 analogue; the tripod is a 3-site tensor configuration, not a graph spectral point.

### O5. Exterior / fermionic biased-sector price & threshold rank (circuit paper)
- **Source:** `circuit/build/values.tex` lines 14–43 (suppliers, `Ω_{ℓ,p}`, `ext:value`), Theorem `ext:star`
  lines 61–75, “Exterior price rules” lines 105–156; `flags.tex` `flag:dimension` lines 175–190, `flag:capacity`
  (threshold rank) lines 63–145; `packing.tex` §1 weighted price `pack:weighted` lines 13–52, `pack:witness`
  lines 100–123; `exterior.tex` lines 1–232 (threshold rank → price, random insertion).
- **Stated:** exterior wedge `Ω_ℓ((A_i))`; for suppliers `(A_i,y_i,θ_i)` value is `λ = sup_ℓ (1/ℓ) max_p
  {H(Ω_{ℓ,p};y)+Σθ_i p_i}`; individual column budget `A(r,t)=r log(1+e^{t/r})` (`A(0,t)=max(0,t)`);
  threshold rank `r_E(L−s)` recovered by differentiating bias; dimension calculus `dim_*T=r binom(P,Q)−r(Q)`
  is nonnegative, inclusion-monotone, additive on direct sums; weighted prices `B_x(A)` have Zariski-closed
  sublevels. `ext:star` gives a Vandermonde matrix matching the star upper bound up to `C₀M(1+N/q²)log N`;
  `pack:witness` packs one binary tensor for all placements.
- **Status:** primary definitions/lemmas/theorems with proofs in tex.
- **Global-in-d role:** this is the technical engine that makes the flat-case lower bound work for all k (not just
  one placement): exterior tensors/minors whose price can be estimated by intersection dimensions of subspaces,
  and biased-sector prices turn rank lower bounds into a multiplicative/additive price calculus.
- **C7 caveat:** These are tensor-price tools for `d` legs at `d` sites; mapping to graph strong-product factors
  would require graph tensors whose legs are the `2^d` coordinates, not established here.

### O6. Flag spaces and pairwise laws without a classical joint law (circuit paper)
- **Source:** `circuit/build/flags.tex` lines 274–400 (`flag:pair` formula, three-lines example, `flag:metric`),
  `values.tex` lines 94–103; `flags.tex` `flag:dimension` lines 175–190; proofs via modular lattice / supermodular
  minimization lines 334–400.
- **Stated:** dimensions in [0,1] are probabilities; a flag is a decreasing filtration; pair law
  `Pr(F≥a,G≥b)=dim_*(F_{≥a}∩G_{≥b})`; pair laws need not come from one probability space (three lines in ℝ²
  normalized by 1/2 give each 1/2 and pairwise intersections 0, total union 3/2 > 1); “We therefore combine many
  events one pair at a time”; any two monotone functions of two flags have a joint law; finite flags form a CAT(0)
  metric space (Hadamard completion) with geodesic `H_t=((1−t)F+tG)`.
- **Status:** primary proposition/lemma with proof; finite-dimensional modular lattice calculus.
- **Global-in-d role:** replaces impossible high-order classical joint laws/pseudodistributions by exact pairwise
  laws and a CAT(0) metric; allows iterative insertion along a curve and control of rank loss for all subsets.
- **C7 caveat:** no direct relation to graph semiring; it is a templated algebraic-probabilistic device.

### O7. Port graphs, cube exclusion, compression & diagonal contradiction (euclid + circuit + Anthropic contracting)
- **Source:** euclid `intro.tex` lines 204–211, 251–314; `ports.tex` lines 1–59; `ports-appendix.tex`,
  `compressor.tex`, `protocol.tex`, `width.tex`, `diagonal.tex`; circuit `intro.tex` lines 131–210, `entropy.tex`
  `thm:loggraph` lines 54–69, `lamps.tex` `lamp:certificate` lines 26–52; Anthropic pp. 7–10 §§2.2–2.4.
- **Stated:** if there is a largest flat dimension k, the (k+1)-cube corner distance matrix is uniformly excluded
  from CAT(0)-realizable matrices (`ports.tex` lines 50–59); bounded-degree graphs with the “ports” expansion
  property satisfy a nonlinear Poincaré inequality; cube exclusion + port graphs bound pairwise mean squared
  distances by edge mean squared distances; tagged-permutation gates compress networks; approximate gates with
  borrowed wires give a smaller simulation; diagonal argument makes `Z−Ẑ` have price `<H(I)` while exact
  contraction returns `Ẑ+I`, whose error is `I`, contradiction. In circuit paper, expansion failure gives
  `β≥c log n/log(d+1)` (log Poincaré obstruction) and the lamp certificate gives one Hadamard cone placement
  saving on all balanced layouts; expansion gives port compression + diagonalization with stretch bound `2^{N^ε}`.
- **Status:** primary lemmas/theorems; large proofs in appendices; Lean development claimed for circuit/euclid
  (`lean/OAI/LinearAlgebra/SpectralBooks/ExactExponent.lean`, `SpectralFlatLaw.lean`) but not compiled here.
- **Global-in-d role:** the recursive/self-referential compression is uniform in all scales; this is the part that
  turns a geometric local statement into an all-n impossibility.
- **C7 caveat:** these are tensor-network algorithms, not graph-product spectral bounds.

### O8. Zariski / border closure and Cartier/residue boundary extraction
- **Source:** euclid `prices.tex` Lemma `lem:spectral-closure` lines 133–150; vpvnp Paper.tex lines 58–59,
  181–182, 310–337, sections 4–5; circuit `border.tex`, `cartier.tex`, `intro.tex` lines 199–206; nine-fourths
  intro lines 51–62 (`cor:tight`, geometric border rank).
- **Stated:** if a price bound holds on a set of tensors at a fixed placement, it holds on its Zariski closure
  (proof by tensor powers and a polynomial-dimension bound on the span, then ordinary-sum estimate);
  border objects handled by curve slicing + residues + Cartier operator giving finite matrix eigenvector laws
  (`(Σ W_μ)Ω = zΩ`); degree-component border size defined via Zariski closure over algebraic closure.
- **Status:** primary lemma/theorem/proof.
- **Global-in-d role:** allows replacing unbounded circuits/sums by finite algebraic closure arguments, so
  asymptotic/border limits are covered uniformly.
- **C7 caveat:** applies to tensor formats; no graph-semiring border statement.

### O9. Secondary-only proposals (not extracted as primary operations)
- “Non-Euclidean weighted-spectrum hinge for circular graphs K_α” (seminar1 Proposal 2), “catalyst-border compiler”,
  “Vrana asymptotic spectrum on C7 vs Cbar7” — these are in-repo research proposals built on analogies; **no
  primary text in the vpvnp/euclid/circuit/nine-fourths family mentions C7, Vrana, Lovász theta, or Shannon
  capacity**. Do not represent them as sourced.
- “Flat Hilbert-space bound = ϑ(C7) = 3.317667 stalling” — an analogy invented by seminar1, not primary.
- “entropy photon-number inequality” — no “photon” in any primary text.

---

## 7. Independent exact / numerical checks (all runnable in `script.py`)

All results below are recomputed from scratch by `script.py` and stored in `output.json → exact_and_numerical_checks`.

| Check | Exact/value | Status |
|---|---|---|
| Euclidean flat triangle: `W = ½·perimeter` (`euclid` `ew.tex` `thm:flatlaw` lines 161–166 and 288–289; `nine_fourths` intro lines 153–155) | equilateral unit: P=3, W=3/2, ratio **2**; 3-4-5: P=12, W=6, ratio **2**; 5-6-7: P=18, W=9, ratio **2** | exact (Python `Fraction`) |
| Unit-arm tripod (`nine_fourths` `boundary.tex` `prop:tripod`, `intro.tex` lines 188–191) | pairwise tip distances 2,2,2; perimeter sum 6; `D_*(1,1,1)=3−1/3=8/3`; ratio `6/(8/3)=9/4`; excess over flat 2 is **1/4** | exact (`Fraction`) |
| Tripod is not Euclidean | tip Gram matrix diag 1, off-diag −1 (from `⟨u_i,u_j⟩=1−d²/2=−1`); det **−4**; eigenvalues **−1, 2, 2** → not PSD, no Hilbert embedding; Euclidean equilateral side 2 has circumradius `2/√3≈1.1547≠1` | exact det + numpy eig |
| Gaussian mean width Monte Carlo `W(S)=√(2π) E max_s ⟨g,s⟩` (`euclid` intro lines 33–35; `ew.tex` lines 148–151) | 2,000,000 samples/seed 20261220: equilateral 1.498862 vs 1.5 (err 1.1e-3); 3-4-5 5.994337 vs 6 (5.7e-3); 5-6-7 8.991979 vs 9 (8.0e-3) | numerical sanity check (all within 0.01) |
| Graph calibration: C7 Lovász θ from 7×7 adjacency | eigenvalues `2cos(2πk/7)`; λ_min = −1.8019377358; `θ(C7)=7(−λ_min)/(2−λ_min)=3.317667207394` = `7cos(π/7)/(1+cos(π/7))` (diff 0.0e+00) | numeric from matrix; closed form |
| Complement C̄7 | dual `θ(C̄7)=7/θ(C7)=2.109916264175`; closed `1+sec(π/7)=2.109916264175` (diff 4.4e-16); product **7.000000000000** | numeric calibration from matrices; note C̄7 is not edge-transitive so direct `7(−λ_min)/(d−λ_min)` formula is **not** applied |
| Hash audit | **93/93** Git blob SHA-1 matches; 0 mismatch | exact |
| Quote audit | **57/57** verbatim quotes located in cited primary files | exact |

**Interpretation of the numerical calibration:**
- The flat/tripod constant extraction is **exact and verified**; it confirms `6/(8/3)=9/4`, `D_*(1,1,1)=8/3`,
  and the Euclidean flat ratio two from primary data.
- The graph calibration is only an **analogy marker**: `θ(C7)≈3.317667` is the known Lovász value; it is not
  derived from or used by any primary VP/VNP proof. No statement in the primary texts licenses identifying the
  “flat” bound with `θ(C7)`.

---

## 8. Falsifiers, limits, and what is killed

- **Kill of a misinterpretation:** “The flat-vs-contracting spectral-point dichotomy is stated in OpenAI's
  VP≠VNP paper” — **false**. Paper.tex contains 0 occurrences of `flat`, `spectral`; its hinge is strict shortening.
  The two-case notion is in Anthropic’s paper, and the flat case is proved by OpenAI’s separate Euclidean-geometry
  paper. The exact phrase is in no primary text (0/5 corpora).
- **Kill of another:** “contracting spectral point occurs in the primary text” — **false** (0 occurrences).
  The contracting hypothesis is a universal inequality over *all* spectral points/prices on `Mat_μ(F₂)` for some μ,
  not a particular spectral point or a particular graph.
- **Kill of a source claim:** arXiv:2611.00954 is not the Anthropic paper on arXiv (it resolves to an unrelated
  chirality/Chern-bands paper); the Hexagon URL is the real host. Also the Zenodo DOI in the note redirects to
  record 24630109, not 24630107.
- **Kill of a naive C7 transplant as a theorem:** no primary text names C7/Vrana/θ; any “flat = θ(C7)” or
  “tripod = non-Euclidean graph spectral point” statement is at best a conjecture/analogy to be separately tested
  under the Vrana 5-axiom framework (species 2). Nothing in this dossier should be quoted as a proof of a
  Θ(C7) bound.
- **Remaining open / unverified:** (i) proof correctness of the AI-written primary manuscripts (Lean builds not
  run here; no human refereeing); (ii) whether the contracting case holds over any field (Szeider: open); (iii) any
  quantitative graph-spectrum analogue for C7 vs C̄7 (not addressed by primary texts).
- **No files outside this agent directory were written.** Sibling caches were read only as permitted by the lead's
  checkpoint messages; our own independent downloads/hashes are stored in `sources/`.

---

## 9. Reproduce

```sh
cd ".../subteams/spectral_limits/agents/p1f-w1"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py \
    > logs/script_run.log 2>&1
echo $?          # 0
python3 -B -W error -c "import json; d=json.load(open('output.json')); print(d['hash_audit_summary'], d['quotes_summary'])"
```

Expected: `{'n_checked_entries': 93, 'n_matching': 93, 'n_mismatching': 0, 'all_match': True}` and
`{'n_quotes': 57, 'n_found': 57, 'failed_ids': []}`.

**File inventory (this directory):**

- `source_dossier.md` — this audit trail and extracted operations.
- `README.md` — short verdict / what is proved / numerical / rumor-killed / open.
- `submission.json` — campaign-vocabulary submission.
- `script.py` — runnable audit + exact/numerical calibration.
- `output.json` — machine-readable full output.
- `logs/script_run.log` — captured stdout of the final script run.
- `logs/archive_search_remote.log`, `logs/curl_*.err` — raw retrieval logs.
- `sources/primary/{vpvnp,euclid,circuit,nine_fourths,paths,sunflowers,anthropic}/` — pinned primary files
  (LaTeX + READMEs; Anthropic PDF + own pypdf extract).
- `sources/gh/`, `sources/api_*.json`, `sources/raw_openai_README.md` — saved GitHub API listings/commit JSON.
- `sources/external/szeider_note.pdf` + pypdf extract; `sources/web/` — Zenodo/arXiv follow-up snapshots.
