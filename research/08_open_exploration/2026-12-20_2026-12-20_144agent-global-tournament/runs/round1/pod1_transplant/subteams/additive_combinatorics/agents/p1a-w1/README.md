# p1a-w1 — Primary-text audit: the Nov-2026 VP ≠ VNP flat-vs-contracting spectral-point dichotomy

**Agent:** `p1a-w1` · **Pod:** `pod1_transplant` · **Subteam:** `additive_combinatorics` · **Shared task:** `task-7` (owned by parent `pod1-addcomb`; not modified here)
**Scope:** literature / proof-operation audit only. **No new Θ(C₇) bound, no candidate spectral point, no gate run** (`is_candidate=false`). `submission.json` status is `computer-assisted (exact arithmetic)` in the sense of exact SHA-256 / manifest / log verification; it is **not** a new mathematical proof.

## 1. Verdict in one paragraph

The claimed **primary-text content is verified from retrieved artifacts**: Anthropic's 70-page preprint defines *spectral points*, the *flat hypothesis* and the *contracting hypothesis*, proves that at least one of the two holds over every field, and says it does not know which holds and does not show them mutually exclusive. OpenAI's 86-page preprint defines a *spectral flat* and its Theorem 1.2 states: *"Over every field there is a spectral flat of every positive finite dimension."* Szeider's 4-page technical note observes that this theorem implies Anthropic's **flat** hypothesis over every field, and states that whether the **contracting** hypothesis also holds remains open. The note's Lean supplement is present and hash-consistent; its supplied logs report successful Lean builds with only the standard three axioms. **This audit did not rerun Lean and did not independently check the mathematical proofs.** Neither principal paper mentions C₇, Shannon capacity, or Vrana's graph asymptotic spectrum; the Vrana mentions are bibliographic only. **There is no verified implication or new spectral point for Vrana's Δ(G,≤), and nothing here changes the Θ(C₇) corridor.**

Everything below is quoted from files actually retrieved and cached under `sources/`; exact raw extractor strings are in `output.json`. PDF quotes in `output.json` are whitespace-normalized `pypdf` `extract_text()` substrings (the extractor sometimes drops spaces around math glyphs, e.g. `pointon𝑉`); the prose spacing below is only a readability transcription of the same wording. LaTeX source was also retrieved (`sources/anthropic_src_2611.00954v1.zip`, member `main.tex`).

## 2. What exactly the flat-vs-contracting dichotomy says

### 2.1 Anthropic's definitions

- **Spectral point** — Definition A.1, p.19 (`output.json` id `anthropic_p19_definition_A_1_spectral_point`):
  > "A spectral point on 𝐼 is a function 𝜑 ≥ 0 on the tensors on 𝐼 such that 𝜑(1) = 1, such that 𝜑(𝑠𝑡) = 𝜑(𝑠)𝜑(𝑡) for all tensors 𝑠 and 𝑡, and such that 𝜑(𝑠) ≤ ∑_{𝑗=1}^{𝑟} 𝜑(𝑡_𝑗) whenever 𝑠 is covered by 𝑡₁, . . . , 𝑡_𝑟."

  The §2.1 version, Definition 2.1, p.4, says the same in restriction form:
  > "A spectral point on 𝑉 (def_spectral, after Strassen [Str87, Str88]) is a function 𝜑 from the 𝑉-tensors to [0,∞) such that 𝜑(1) = 1 for the tensor 1 with all 𝑛_𝑣 = 1 and entry 1, such that 𝜑(𝑠𝑡) = 𝜑(𝑠)𝜑(𝑡), and such that 𝜑(𝑠) ≤ ∑_𝑗 𝜑(𝑡_𝑗) whenever 𝑠 = ∑_𝑗 𝑠_𝑗 with every 𝑠_𝑗 a restriction of 𝑡_𝑗."

- **Price** — Definition A.4, p.20:
  > "A price on a finite set 𝑉 is a limit of functions 𝑐 𝑑_𝜑, where 𝑐 ≥ 0 is a real number and 𝜑 is a spectral point on 𝑉."

- **Contracting hypothesis** — Definition 2.1, p.4:
  > "There are an integer 𝜇 ≥ 2 and a real number 𝑠 with 1 ≤ 𝑠 and 𝑠² < 𝜇 such that, for the set 𝑉 = Mat_𝜇(F₂) of the 𝜇×𝜇 matrices over the field with two elements and for every spectral point 𝜑 on 𝑉,
  > E_{𝑎,𝑊: rk 𝑊=𝜇} 𝑑_𝜑(𝑎, 𝑎+𝑊)² ≤ 𝑠² E_{𝑎,𝑊: rk 𝑊=1} 𝑑_𝜑(𝑎, 𝑎+𝑊)²,
  > where the means are over all matrices 𝑎 and all matrices 𝑊 of the rank shown."

- **Flat hypothesis** — Definition 2.1, p.5:
  > "For every finite subset 𝑉 of a Euclidean space and every 𝜀 > 0 there are a spectral point 𝜑 on 𝑉 and a real number 𝑐 ≥ 0 such that |𝑐 𝑑_𝜑(𝑢, 𝑣) − ‖𝑢−𝑣‖| ≤ 𝜀 for all 𝑢, 𝑣 ∈ 𝑉."

- **Equivalent price form** — Definition D.1, Appendix D, p.30:
  > "Flat hypothesis: All finite subsets of all Euclidean spaces, with their metrics, are prices.
  > Contracting hypothesis: There are an integer 𝜇 ≥ 2 and a real number 𝑠 with 1 ≤ 𝑠 and 𝑠² < 𝜇 such that 𝐷(𝜇) ≤ 𝑠 𝐷(1) for all prices on Mat_𝜇(F₂)."

  Here 𝐷(𝑟) is the root-mean-square distance of a rank-𝑟 increment; p.5 explains: *"So the contracting hypothesis says that, for some 𝜇, every price on Mat_𝜇(F₂) falls short of a Euclidean rectangle by a fixed factor, and the flat hypothesis says that prices can be Euclidean."* The Lean definitions are stated for prices (p.5).

### 2.2 The dichotomy theorem and what Anthropic says is unknown

- **Theorem 2.2 (the two cases; thm_alt), p.6:**
  > "Over every field k at least one of the two hypotheses of Definition 2.1 holds, that is, one of the two cases occurs."
- **Theorem D.2 (the two cases), p.30:**
  > "At least one of the two hypotheses of Definition D.1 holds, that is, one of the two cases occurs."
- **p.6, immediately after Theorem 2.2:**
  > "We do not know which of the two hypotheses holds, even over ℝ, nor do we show that the two are mutually exclusive."
- **p.31, Appendix D.3:** *"We do not show that the two cases exclude each other. … Theorem D.2 is not effective: we do not know which case occurs, and the contracting case comes without a value for 𝜇."*
- **p.60, Appendix L "Remarks and open questions":** *"The constant 𝑚₀ in our theorems is not effective … We do not know whether we are in the flat case or in the contracting case, and we have not shown that the two cases exclude each other (see the end of Section D). To make 𝑚₀ effective along the lines of this proof we would have to decide which case holds, and in the contracting case we would also need values for the numbers 𝜇 and 𝑠 of Definition D.1, which the proof of Theorem D.2 does not provide."*
- **p.17:** *"Section E treats the flat case completely, and nothing after it is needed for that case except Section L."*
- **p.11 (and p.66):** *"The proofs in this paper were found and written by AI. No human mathematician has checked the proofs."* / *"Whether the statements say what is meant was judged only by AI readers. No human mathematician has checked the development, the statement file or the proofs."*

### 2.3 OpenAI's spectral flat and Theorem 1.2

- **Spectral point, p.1:**
  > "A spectral point on a fixed finite set of two or more sites assigns a nonnegative number F(T) to each tensor. Applying a linear map at each site is a restriction and cannot increase F. Tensor products multiply its values, and direct sums add them. Here a direct sum places the two tensors in separate blocks at every site. The normalization is F(0) = 0 and F(1) = 1."
- **Spectral flat, p.3 (§1.3):**
  > "A spectral flat of dimension d is a copy of ℝᵈ with compatible spectral prices whose binary wires cost their Euclidean lengths."
  p.23 (§5): *"A spectral flat is a Euclidean space equipped with spectral prices, or an isometric copy of such a space inside a larger spectral space."*
- **Theorem 1.2 (Existence of spectral flats), p.3:**
  > "Over every field there is a spectral flat of every positive finite dimension."
- **Theorem 1.1 (Euclidean prices), p.2:** *"Let k be any field and K any real Hilbert space. There is a compatible assignment H(T;x) … 1. A binary wire between u and v costs ‖u−v‖. More generally, H(Δ_S(q)) = W(S) log₂ q for every nonempty finite S ⊂ K and every integer q ≥ 1. …"*
- **p.84, end of the proof of Theorem 1.2:** *"Spectral flats over each finite field therefore have unbounded dimension. Restricting to coordinate subspaces gives flats of every finite dimension, and the field transfer in Lemma 7.1 proves Theorem 1.2 over every field."*

### 2.4 Szeider's observation (the note is an independent technical note, not Anthropic/OpenAI text)

- **p.1:** *"Theorem 1.2 of OpenAI's paper on the asymptotic spectrum of tensors [3] states: 'Over every field there is a spectral flat of every positive finite dimension.' We observe (Section 2) that this theorem implies Anthropic's flat hypothesis over every field. Whether the contracting hypothesis also holds remains open."*
- **p.2 (the bridge argument):** *"OpenAI's spectral points are additive under direct sums and monotone under restriction, an ordinary sum is a restriction of a direct sum [3, Section 2], and Anthropic's spectral points are required to be subadditive on covers, so OpenAI's spectral points satisfy Anthropic's definition."* On a spectral flat, binary wires cost Euclidean lengths; the distance induced by the corresponding spectral point is proportional to Euclidean distance, giving the flat hypothesis (p.2; note [2, Theorem E.11] flat-case theorem; note [3, Section 2.2]).
- **p.1 also records the Anthropic quotes at p.6 and p.60** and that the note's Theorem 1 connects the two developments in Lean. **p.3:** *"Each theorem of Final.lean depends on no axioms other than propext, Classical.choice and Quot.sound."*

**So:** the dichotomy itself is Anthropic's Theorem 2.2/D.2. The new content of Szeider's note is the observation (with a Lean bridge) that **OpenAI Theorem 1.2 discharges the flat hypothesis over every field**, so the flat-case bound suffices; **the contracting hypothesis is not decided** by these sources (although it is not needed once the flat case is available). Since flat and contracting are not shown mutually exclusive, "whether contracting also holds" remains a separate open question.

## 3. What is verified primary text vs. secondary vs. unverifiable

### 3.1 Verified from retrieved primary text/artifacts

- The definitions and theorems quoted above (page locators in `output.json`, `exact_quotes`, 27 entries).
- **Zenodo record 24630109** exists; API returns DOI `10.5281/zenodo.24630109`, title, publication date `2026-11-28`; the two files have the API-declared MD5 checksums. (Minor discrepancy: the note's own PDF p.1 prints DOI `10.5281/zenodo.24630107`.)
- **Hexagon 2611.00954v1** landing page + full 70-page PDF + source zip retrieved. **OpenAI PDF** retrieved at pinned commit `3344da59991ed94f9ba711217b29c1d760badfa6` (86 pp.). Both PDFs' SHA-256 recorded in `sources/fetch_manifest.json`.
- **GitHub commits exist** (API HTTP 200, returned SHA matches citation): `anthropics/formal-math@11b6c7e3c927df2658f513b6b68ea7f8929c62c5` (2026-11-23) and `openai/math@3344da59991ed94f9ba711217b29c1d760badfa6` (2026-11-25). Folders `vp-vnp` and `lean` exist (200; 18 and 12 entries). Raw files `OAI/Hierarchy/FlatPrices.lean` (defines `HasSpectralFlat`), `PrimeFlats.lean` (`theorem prime_flats : UnboundedPrimeFieldFlats`), `PaperBounds.lean` (`theorem UnboundedPrimeFieldFlats.all_dimensions`), Anthropic `Paper/Flat.lean` (SHA-256 identical to the supplement member) and Anthropic `README.md` were fetched (HTTP 200).
- **Lean artifacts present in supplement:** 508 zip members; `MANIFEST.txt` verifies **459/459** listed files by SHA-256+size; `Final.lean` SHA-256 `3081ba…` matches the supplied `combined2_result.txt`; supplied logs report `build_exit=0`, `build_seconds=810`, `built_Combined=3`, `sorry_warnings=0`, `error_lines=0`, `axioms_exit=0`; `combined2_axioms.txt` has **10** `depends on axioms` lines, every one exactly `[propext, Classical.choice, Quot.sound]`. `Final.lean` contains 10 theorems: `flats_every_field`, `flat_every_field`, `perm_explicit_every_field`, `hc_explicit_every_field`, `perm_approx_explicit_every_field`, `hc_approx_explicit_every_field`, `perm_all_every_field`, `hc_all_every_field`, `perm_approx_all_every_field`, `hc_approx_all_every_field`.
- The bridge is present in the supplement: `Bridge.caseOne_of_flats : (∀ d, OAI.Hierarchy.HasSpectralFlat K d) → Nc.Flag.CaseOne K`, `Combined.flat_of_flats`, and `Combined.flats_every_field` from OpenAI's `prime_flats` + `UnboundedPrimeFieldFlats.all_dimensions`.
- **The supplement's own `vpvnp_numbers.py`**, run offline from an extracted temporary copy, exits 0 with **40 `ok` lines, 1 `note` line** (it did not run the optional comparison against an original Anthropic clone), and `ALL OK`. Its note-run logs: Anthropic original build `build_exit=0`, 323 local oleans, 5 `sorry` warnings all from `Challenge.lean`; OpenAI stage-1 build `build_exit=0`, 18,768 oleans, `build_seconds=57818`; DEPS counts: 319 Anthropic modules in env, 20 contracting paper modules, 177 contracting-only cone modules, 64 ported modules used by the final bounds and 0 contracting modules (walk). These are **supplied-log values**, rechecked by the supplied script.

### 3.2 Secondary / news / search snippets (not evidence for the mathematics)

- **36kr article** `https://eu.36kr.com/zh/p/4084522222611072` (新智元; HTTP 200, 54,920 bytes, secondary) was retrieved. It reports the 70-page Anthropic paper, ~73,000 Lean lines and an OpenAI paper ~3h47m later. Its visible text has **zero** mentions of flat/contracting/spectral flat; it says nothing about this dichotomy.
- **36kr newsflash** `https://m.36kr.com/newsflashes/4085827197545094`: HTTP 200 but only a Volcano Engine anti-bot page (25,361 bytes, "正在进行安全检测"). Its headline/snippet ("两大AI公司同日公布 VP≠VNP 问题证明") exists only as search-index data.
- **机器之心** `https://www.jiqizhixin.com/articles/2026-11-24-3`: HTTP 200 but only a data-service interstitial (3,375 bytes); article body **not retrieved**. Search snippets print the alphaxiv URL below.
- **alphaxiv placeholder** `https://www.alphaxiv.org/pdf/2611.vp-vnp-arithmetic-lower-bounds`: HTTP 200, 100,471 bytes, **`text/html`** (not `%PDF`), title `VP ≠ VNP Over Every Field | alphaXiv`, body `Loading PDF…` — a placeholder shell, no paper content. The numeric **alphaxiv** URL `https://www.alphaxiv.org/abs/2611.00954` resolves to an **unrelated** paper ("Spontaneous Chirality and Collective Chern Bands in a Dipole-Conserving Bose System").
- Other search-only hits (e.g. Zenodo record 24568943 "An Audit of the Lean Formalization…", MathWorld, Zhihu/Toutiao copies) were **not retrieved or relied on**.

### 3.3 Unverifiable / not checked here

- **Mathematical correctness** of Anthropic's proof, OpenAI's proof, or Szeider's bridge was not independently verified; only statements, provenance and artifact integrity were checked.
- **Lean kernel acceptance was not independently reproduced**: no Lean recompilation (`lake build`) and no second kernel checker (`lean4checker` / Comparator / nanoda) were run in this audit. We rely on the supplied logs and manifest, which are internally consistent. The supplement README itself says: *"No second kernel (lean4checker, Comparator, nanoda) was run on the result."* and that matching Lean definitions to prose statements is not machine-checked.
- The supplement README "What is not" section (kept verbatim in `output.json` → `lean_artifact_status.supplied_readme_what_is_not`) flags: definitions-vs-prose fidelity, fields in the lowest universe, precompiled Mathlib cache, no second kernel, logs are records of the author's runs, and *"We did not read the proofs of the two developments."*
- **Whether the contracting hypothesis holds** is open in the primary text and in Szeider's note; nothing retrieved decides it.
- **No new Θ(C₇) value or Vrana Δ(G,≤) point** is verified from these sources.

### 3.4 Links that were dead, blocked, or useless

| URL | Observed |
|---|---|
| `https://hexagonmath.org/pdf/2611.00954v1` | first GET **HTTP 503** JSON `temporarily_unavailable`; retry **200** (985,801 B PDF) |
| `https://hexagonmath.org/src/2611.00954v1` | first GET **HTTP 503** JSON; retry **200** (322,262 B zip) |
| `https://m.36kr.com/newsflashes/4085827197545094` | HTTP 200 but anti-bot security-check page only |
| `https://www.jiqizhixin.com/articles/2026-11-24-3` | HTTP 200 but data-service interstitial only |
| `https://www.alphaxiv.org/abs/2611.00954` | HTTP 200 but unrelated paper |
| `https://www.alphaxiv.org/pdf/2611.vp-vnp-arithmetic-lower-bounds` | HTTP 200 but HTML `Loading PDF…` placeholder, not a PDF |
| `https://github.com/openai/math/raw/.../paper.pdf` | HTTP 200 via redirect (861,799 B) |
| Zenodo API/files, GitHub API/raw, arXiv abs | HTTP 200 |

## 4. Does this yield anything for Vrana's Δ(G,≤) or Θ(C₇)? **No verified implication.**

- **Different objects.** Anthropic's spectral point is a function on **V-tensors** (Def A.1, p.19); OpenAI's is on tensors with indices placed at **sites in a Hilbert space** (p.1). Vrana's graph asymptotic spectrum Δ(G,≤) consists of graph functionals with co-homomorphism monotonicity and strong-product multiplicativity. Neither paper defines or uses Δ(G,≤).
- **Term scan (normalized page texts; exact counts in `output.json` → `term_scan`):**

  | term | Anthropic PDF (70 pp.) | OpenAI PDF (86 pp.) |
  |---|---|---|
  | `Vrana` | 4: pp.13, 16 — bibliography only (`[CVZ19]`, `[CVZ23]`, `[VC17]`, `[Vra22]`) | 4: p.3, p.84 — bibliographic Christandl–Vrana–Zuiddam only |
  | `Shannon` | 1: p.16 — only in bibliography title `[Zui19]` "The asymptotic spectrum of graphs and the Shannon capacity" | **0** |
  | `C_7`, `C7`, `7-cycle`, `odd cycle`, `independence number`, `strong product`, `zero-error`, `graph spectrum` | **0 each** | **0 each** |
  | `asymptotic spectrum` | 7 (Strassen/background) | 91 (title running header etc.) |
  | `spectral flat` | 0 | 14 |
  | `flat hypothesis` | 7 | 1 — OpenAI's own "maximal-flat hypothesis" p.33, unrelated |
  | `contracting hypothesis` | 10 | 0 |

  The Anthropic LaTeX source `main.tex` gives the same picture (`Vrana` 4, `Shannon` 1, all others 0). The single Anthropic `Shannon` is inside the title of Zuiddam's graph paper; the paper does not use graph asymptotic spectrum or Shannon capacity.
- **Context only:** Vrana & Zuiddam, *The asymptotic spectrum of tensors is connected*, arXiv:2611.34664v1 (submitted 25 Nov 2026), abstract retrieved: *"We prove path-connectedness of the asymptotic spectrum of complex tensors of every fixed order k ≥ 3 …"*; it mentions graphs/Shannon capacity only as another application of its interpolation method matching Vrana (2019). It is about the **tensor** asymptotic spectrum, not a C₇ computation.
- **No new Θ(C₇) engine or bound.** If one tried to transplant Euclidean tensor prices, the closest closed families in the obstruction map would be **Bucket 3** (Hilbert-space / PSD / Lovász-type spectral points) and **Bucket 24** (scalar strong-product 3-tensor functors). This audit proposes neither; nothing here changes `MASTER_OBSTRUCTION_MAP_2026-12-20.md` or the Vrana dual-corner constraints. `submission.json` is `is_candidate=false`, `gate_passed=false`.

## 5. Prior-art / search hygiene (local, before writing)

`rg -i` over `research/`, `docs/`, `memory/`, excluding the tournament `runs/` tree outside this agent's directory (exact snapshot: `sources/local_prior_art.json`):

| term | files | matches |
|---|---:|---:|
| `Vrana` | 281 | 931 |
| `asymptotic spectrum` | 202 | 580 |
| `\bflat\b` | 770 | 2,814 |
| `contracting` | 70 | 89 |
| `spectral point` | 347 | 1,350 |
| `spectral flat` | 15 | 24 |
| `VP\s*[≠!=]\s*VNP` | 4 | 9 |
| `contracting hypothesis`, `flat hypothesis`, `Szeider`, `2611.00954`, `24630109` | **0 each** | **0 each** |

High-signal local prior hits (already in the repo, not written by this audit):
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle38/option1_euclidean_spectral_flat_bound.py` — local code explicitly citing "OpenAI Nov 2026 Euclidean Geometry in the Asymptotic Spectrum of Tensors" and a "Euclidean spectral-flat mean-width bound".
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/OAI_EVIDENCE_CARDS.md` — F379 evidence card; records no Shannon-capacity/C₇ theorem and says the arithmetic-complexity applications imply nothing about α(C₇^{⊠n}) or Θ(C₇).
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle16/OPENAI_2026_INSTRUMENTS_REVIEW.md` — earlier review of OpenAI 2026 instruments (Thm 1.1 prices, mean width).
- `research/01_spectral_and_upper_atlas/c7_frontier_v2/wave4/plane4/report.md` — "Euclidean spectral flat" mean-width scaling probes on C₇.
- `research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/P2_1A_NONFLATTENING_TENSORS_AND_OPENAI379.md` — audit of OpenAI #379 and the Vrana–Zuiddam spectrum hull on C₇ vs C̄₇.
- `docs/notes/review_2026-12-16/EXTERNAL_FRONTIER_AUDIT.md` — notes the Nov 23 VP≠VNP event "via asymptotic spectrum"; says Anthropic copy was not separately read.

No local prior work states the Szeider flat-vs-contracting observation or the exact hypotheses; the related local work is on Euclidean **tensor-price** spectral flats (cycle38 / cycle16 / plane4 / stage37), consistent with this audit's conclusion that nothing there gives a Vrana graph-spectrum point on C₇.

## 6. Artifacts and reproduction

Directory: `runs/round1/pod1_transplant/subteams/additive_combinatorics/agents/p1a-w1/`

| Path | Contents |
|---|---|
| `sources/` | primary artifacts: Szeider note + supplement zip, Anthropic landing HTML + PDF + LaTeX source zip, OpenAI PDF, Vrana–Zuiddam arXiv abs HTML; GitHub API/raw files; secondary snapshots; `fetch_manifest.json` (URL, HTTP status, bytes, SHA-256), `local_prior_art.json`, `search_snippets.json` |
| `extract_sources.py` | offline deterministic ledger extractor (only local `sources/` + pypdf + stdlib; runs the supplied `vpvnp_numbers.py` in a temp extraction) |
| `output.json` | exact structured ledger captured from `extract_sources.py` stdout (110,350 bytes; SHA-256 `e3b874e1…` at this writing) |
| `README.md` | this file |
| `submission.json` | submission contract (`is_candidate=false`, `gate_passed=false`) |

Reproduce offline:

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/additive_combinatorics/agents/p1a-w1
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  python3 -B -W error extract_sources.py > output.check.json
cmp output.json output.check.json && echo "ledger reproduced"
```

`extract_sources.py` exits 0 and is deterministic (two consecutive runs yielded identical output). It makes no network calls; it re-hashes every cached source against `sources/fetch_manifest.json`, re-verifies `MANIFEST.txt` and the logged `Final.lean` hash, and fails loudly if any of those checks disagrees.

**Falsifiers:** a SHA-256/size mismatch for any listed source, a missing quote marker in a cached PDF, a failed `MANIFEST.txt` check, or a positive hit for C₇ / Shannon capacity / Vrana graph-spectrum use in either principal paper's body would refute the corresponding verified-primary-text claim; rerun `extract_sources.py`.
