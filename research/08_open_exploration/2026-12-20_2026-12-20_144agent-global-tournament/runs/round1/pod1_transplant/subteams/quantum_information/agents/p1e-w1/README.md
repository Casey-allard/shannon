# p1e-w1 — primary-source audit: the claimed Nov-2026 "flat-vs-contracting spectral-point dichotomy"

**Pod:** `pod1_transplant` · **Subteam:** `quantum_information` · **Agent:** `p1e-w1` · **Date:** 2026-12-20
**Verdict:** The Nov-2026 VP≠VNP releases exist and were read locally. Anthropic's paper has a **non-exclusive two-hypothesis case split ("flat" / "contracting") in Strassen's tensor asymptotic spectrum**; OpenAI's Theorem 1.2 supplies the **flat** hypothesis over every field, as observed and Lean-checked by Szeider (Zenodo 24630109). **The contracting hypothesis remains open.** The exact phrase "flat-vs-contracting" is **not** in any primary text, and the result is **not** about Vrana's graph asymptotic spectrum: applying it to C₇ vs C̄₇ is a **category error** unless an explicit graph→tensor bridge is supplied. No primary text connects the split to Shannon capacity, odd cycles, or Θ(C₇).

This directory is a **literature-audit + exact consistency check**, not a candidate: `is_candidate=false`, no gate was run, no Θ(C₇) bound is claimed.

---

## 1. What is verified (primary text, local bytes, hashes)

All three primary documents were downloaded read-only into `sources/`; `script.py` re-checks MD5/SHA-256 of every stored file and page-locates every quotation in the extracted text. `output.json` is the exact captured stdout (exit 0, `all_internal_checks_passed: true`).

| Source | Local file | MD5 / SHA-256 | Where / URL |
|---|---|---|---|
| Claude (Anthropic), **"VP ≠ VNP over every field"**, Hexagon preprint **2611.00954v1**, 23 Nov 2026 | `sources/anthropic_paper.pdf` (70 pp, 1,023,554 B) | md5 `dc036a9728cc8dceadcdbae2adbd702c`; sha256 `882f5eef…c1f97c` | <https://hexagonmath.org/2611.00954v1> · pinned repo PDF <https://raw.githubusercontent.com/anthropics/formal-math/11b6c7e3c927df2658f513b6b68ea7f8929c62c5/vp-vnp/paper.pdf> · repo <https://github.com/anthropics/formal-math/tree/11b6c7e3c927df2658f513b6b68ea7f8929c62c5/vp-vnp> |
| OpenAI, **"Euclidean geometry in the asymptotic spectrum of tensors"**, 24 Nov 2026 (86 pp) | `sources/openai_euclidean_paper.pdf` (861,799 B) | md5 `0372c40c9d9a684f7ba63c05f68fd0cf`; sha256 `7800f8d8…c385e5` | pinned commit `3344da59991ed94f9ba711217b29c1d760badfa6`: <https://github.com/openai/math/blob/3344da59991ed94f9ba711217b29c1d760badfa6/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf> |
| Stefan Szeider, **"Combining Anthropic's proof of VP ≠ VNP with OpenAI's spectral flats: the flat case holds, and the lower bound is quantified"**, v1, 28 Nov 2026 (4 pp + Lean supplement) | `sources/vpvnp_note.pdf` (291,904 B) · `sources/vpvnp_supplement.zip` (1,623,259 B) | note md5 **`2b14c9037b495f51f2310dd22e864a07`**; zip md5 **`78a7a9de1bd72399903f71c8aa8ea799`** — both match the Zenodo API | record <https://zenodo.org/records/24630109> · version DOI **10.5281/zenodo.24630109** · concept DOI **10.5281/zenodo.24630107** (the PDF title page prints the concept DOI; both are the same Zenodo record family: `conceptrecid=24630107`, `recid=24630109`) |

**Venue warning (verified):** `arxiv.org/abs/2611.00954` is an unrelated condensed-matter paper, "Spontaneous Chirality and Collective Chern Bands in a Dipole-Conserving Bose System" (Yue, Yan-Guang). The Anthropic VP≠VNP preprint is the **Hexagon** preprint 2611.00954v1, *not* an arXiv paper. Do not cite the arXiv ID. (`sources/arxiv_2611.00954.html`, `sources/hexagon_landing.html`.)

**Third-party only (not primary proof text):** `sources/xennygrimmato_c1_notebook.md` (md5 `a80ed4eeba648f052464bd04e4081789`) is a working notebook titled *"c1 notebook: deciding the flat/contracting dichotomy of 'VP ≠ VNP over every field'"*. It is where the *label* "flat/contracting dichotomy" is used explicitly; it cites Anthropic's Def. 2.1/D.1, Thm 2.2/D.2, Prop. A.7–A.8, B.3, C.3, Lemma C.4 and labels its own assertions `[R]`/`[K]`/`[N]`/`[C]`. It says "Undecided over ℂ" and its key B.3-in-CAT(0) claim is marked `[C]` (conjecture). It is unrefereed secondary analysis and is not leaned on here for any claim about the primary papers.

**Secondary web mentions not used as proof text:** Zhihu article <https://zhuanlan.zhihu.com/p/2108632120423867581> (search snippet describes "Spectral Points" and "Flat / Contracting" cases); 36kr <https://eu.36kr.com/en/p/4084424614570375>, <https://eu.36kr.com/en/p/4094426831880965>; shiftdelete <https://shiftdelete.net/en/anthropic-openai-vp-vnp-proofs-ai-math>; community tracker <https://subroy13.github.io/awesome-ai-proofs/problems/valiant-vp-vnp-conjecture.html> (fetched: marks both releases unrefereed/self-reported and says complexity specialists had not completed human peer verification).

**Repository prior-art audit (2026-12-20):**
- `flat-vs-contracting` occurs in the whole repo **only** in `COMMON_BRIEF.md:81` (the tournament brief itself), i.e. the assignment phrase, not any proof text.
- `git log -S'flat-vs-contracting'` / `-S'contracting spectral'` return only the tournament seed commit `4e44506f`.
- Remote `archive_search.py` queries `"VP VNP flat contracting spectral point"` and `"VP VNP asymptotic spectrum"` each return 8 prior-art hits (Stage 37/Family 379 inventory, cycle16 review, stage27 chair briefs). None contains a flat/contracting spectral-point theorem or proof.
- `EXTERNAL_FRONTIER_AUDIT.md:10,31,67` records "Nov 23 VP≠VNP via asymptotic spectrum" only as a secondary audit line; no proof text.

---

## 2. Exact primary-text quotations (checked by `script.py`)

### Anthropic, *VP ≠ VNP over every field* (Hexagon 2611.00954v1)

p. 4, §2.1: "**The proof consists of two cases, the contracting case and the flat case, according to which of two technical hypotheses (described next) holds.** Both are hypotheses on the field k."

Definition 2.1 (p. 4–5), verbatim (PDF-extraction math symbols normalised to plain text):
- **Contracting hypothesis:** "There are an integer μ ≥ 2 and a real number s with 1 ≤ s and s² < μ such that, for the set V = Mat_μ(F₂) of the μ×μ matrices over the field with two elements and for every spectral point φ on V, E_{a, W: rk W = μ} d_φ(a, a+W)² ≤ s² E_{a, W: rk W = 1} d_φ(a, a+W)², where the means are over all matrices a and all matrices W of the rank shown."
- **Flat hypothesis:** "For every finite subset V of a Euclidean space and every ε > 0 there are a spectral point φ on V and a real number c ≥ 0 such that |c d_φ(u, v) − ‖u − v‖| ≤ ε for all u, v ∈ V."
- "A **spectral point** on V … is a function φ from the V-tensors to [0,∞) such that φ(1)=1 … φ(st)=φ(s)φ(t), and such that φ(s) ≤ Σ_j φ(t_j) whenever s = Σ_j s_j with every s_j a restriction of t_j." Here "V-tensors" are arrays with one index per party over the field k, "the product st of two V-tensors is their tensor product taken party by party", and "s is a restriction of t if s = (⊗_v A_v) t for linear maps A_v". (This is Strassen's tensor asymptotic spectrum.)

p. 6, **Theorem 2.2 (thm_alt):** "Over every field k at least one of the two hypotheses of Definition 2.1 holds, that is, one of the two cases occurs."
Immediately after: "**We do not know which of the two hypotheses holds, even over R, nor do we show that the two are mutually exclusive.**"
And p. 17: "**Section E treats the flat case completely, and nothing after it is needed for that case except Section L.**"
And p. 11: "**The proofs in this paper were found and written by AI. No human mathematician has checked the proofs.**"
And near p. 60: "To make m₀ effective along the lines of this proof we would have to decide which case holds …"; "we have not shown that the two cases exclude each other".

Appendix D (p. 29–30):
- **Definition D.1. Flat hypothesis:** "All finite subsets of all Euclidean spaces, with their metrics, are prices." **Contracting hypothesis:** "There are an integer μ ≥ 2 and a real number s with 1 ≤ s and s² < μ such that D(μ) ≤ s D(1) for all prices on Mat_μ(F₂)." ("We say that we are in the flat case if the flat hypothesis holds, and in the contracting case if the contracting hypothesis holds.")
- **Theorem D.2 (the two cases):** "At least one of the two hypotheses of Definition D.1 holds, that is, one of the two cases occurs."

**Term counts in the extracted paper text:** `flat` 79, `contracting` 71, `spectral point(s)` ~71; **`dichotomy` 0**, **`flat-vs-contracting` 0**, **`flat vs contracting` 0**. "Shannon capacity" occurs once and only in a bibliography entry (Zuiddam 2019, *The asymptotic spectrum of graphs and the Shannon capacity*); "Vrana" occurs only in bibliography entries. There is no statement about C₇, odd cycles, graph spectra, or Θ(C₇).

### OpenAI, *Euclidean geometry in the asymptotic spectrum of tensors* (Nov 24, 2026, 86 pp)

p. 3, §1.3: "**A spectral flat of dimension d is a copy of Rᵈ with compatible spectral prices whose binary wires cost their Euclidean lengths.**"
p. 3, **Theorem 1.2 (Existence of spectral flats):** "**Over every field there is a spectral flat of every positive finite dimension.**"
p. 23, §5: "**A spectral flat is a Euclidean space equipped with spectral prices, or an isometric copy of such a space inside a larger spectral space.**" The flat's price for a shared bit is the mean width of the convex hull (Theorem 5.3); §6 (Theorem 6.1) extends to Hilbert-space isometry-invariant prices.

**Term counts in the extracted paper text:** `spectral flat` many; **`Shannon` 0**, **`independence number` 0**, **`odd cycle` 0**, **`C_7`/`C7` 0**, **`strong product` 0**, **`graph spectrum` 0**, **`asymptotic spectrum of graphs` 0**, **`dichotomy` 0**, **`flat-vs-contracting` 0**, **`contracting spectral` 0**. "Vrana" appears only in references (Christandl–Vrana–Zuiddam). So OpenAI's "flat" is a **tensor-placement Euclidean metric**, not a graph-spectrum object.

### Szeider note (Zenodo record 24630109, v1, 28 Nov 2026)

Abstract (extraction): "Anthropic's proof of VP ≠ VNP distinguishes two cases, flat and contracting, and leaves open which of them occurs. We observe that a theorem of OpenAI on spectral flats, released one day later, shows that the flat case occurs over every field. Our contribution is this observation together with a Lean 4 development in which it is checked. … The result is a Lean theorem without a threshold: for every m ≥ 2, every arithmetic circuit for the m×m permanent over a field in which 2 ≠ 0 has more than 2^((log₂ m)^(4/3)/1600²) gates, and likewise for the Hamiltonian cycle polynomial over every field. Its Lean proof uses no module of the contracting case."

§1–2: "**Whether the contracting hypothesis also holds remains open.**" · "Anthropic's flat hypothesis is that the distances on each finite subset of a Euclidean space are a price, that is, a limit of nonnegative multiples of pseudometrics d_φ of spectral points φ [Def. A.1, A.4, D.1]." · "OpenAI's spectral points are additive under direct sums and monotone under restriction … Anthropic's spectral points are required to be subadditive on covers, so OpenAI's spectral points satisfy Anthropic's definition." · On a spectral flat, the binary wire w_ab costs δ(S) log₂ F_S(w_ab) = ‖a−b‖, and d_{F_S}(a,b) = log₂ F_S(w_ab) (Lemma A.2), so the distances on S are exactly δ(S)d_{F_S}; hence OpenAI Theorem 1.2 ⇒ flat hypothesis over every field.
§3: bound exceeds the trivial m² when log₂ m > (2·1600²)³ = 134,217,728,000,000,000,000 ≈ 1.34×10²⁰ (steady with the note's arithmetic and the supplement's `vpvnp_numbers.py`).

**Term counts (extracted note):** `dichotomy` 0, `flat-vs-contracting` 0. The note says "distinguishes two cases, flat and contracting" and "leaves open which of them occurs"; it never calls it a dichotomy or says the cases are exclusive.

---

## 3. What is actually proven vs. Lean-kernel / trust caveats

**Claimed by the primary authors:** VP ≠ VNP over every field; Anthropic proves Thm 1.1 / Cor 1.2 (superpolynomial `m^{c(log m)^{1/3}}` lower bounds; border/approximate and determinantal corollaries) via the two-case split; OpenAI proves Theorem 1.2 (spectral flats in every dimension over every field); Szeider observes + Lean-checks that OpenAI's flats give Anthropic's **flat** case, yielding a threshold-free bound `2^{(log₂m)^{4/3}/1600²}` for every m ≥ 2 (permanent in char ≠ 2, Hamiltonian cycle over every field), and says the Lean proof uses no module of the contracting case.

**What this audit independently checked (machine, no network):**
- All primary bytes/hashes recorded; quote probes located on pages; term counts; exact arithmetic below; supplement MANIFEST integrity; supplement numbers script; Lean statement/axiom log contents.

**What this audit did NOT do (so it is not independently verified here):**
- **Did not rebuild Lean** and did not run a second kernel checker. The supplement's README says an OpenAI-library build needs ~18,768 modules, ~16 h wall time, ~141 GB disk and ~256 GB RAM; the note says the final `Combined/Final.lean` build took 810 s on 32 CPUs *on top of* that cone, and the combined result was checked in one Lean environment only. The Lean claims are taken from the supplement's statements, logs, and axiom output. This is a trust chain, not an independent proof check.
- The supplement's own `vpvnp_numbers.py` was run by us under `python3 -B -W error` from `sources/vpvnp_supplement/vpvnp_supplement/`: **exit 0, 42 lines, ends `ALL OK`** (`sources/vpvnp_numbers_output.txt`). It checks arithmetic, hashes, counts and log-derived values; it is **not** a proof of the theorems. Its MANIFEST check: **459/459 files match SHA-256 and size, 0 bad, 0 missing** (also re-run inside `script.py`).
- The supplement's `cluster_logs/combined2_axioms.txt` lists 10 theorems (including `Combined.perm_all_every_field`, `hc_all_every_field`, both approx variants, `flat_every_field`, `flats_every_field`) each ending `depends on axioms: [propext, Classical.choice, Quot.sound]`; `Final.lean` contains all ten named declarations. Per the note, no `sorry` warnings were printed.
- **Explicit caveats stated in the note/supplement itself** (not our invention): "No second kernel checker was run." · "The correspondence between the definitions and their description is not formally verified." · "The walk does not cover the proof of OpenAI's flats." · "The author did not read the two flat definitions or the Lean proofs." · theorems quantify over fields in the lowest universe (`K : Type`); Mathlib came from a precompiled cache; the `m²` gate count and §3 arithmetic are not Lean-proved (a weaker `m` gate count is). Anthropic's repo README says both paper and Lean were written by AI models and "no human mathematician has checked the proof"; it says their CI runs `Comparator` against a second independently written kernel `nanoda` — we did not run that CI either. All releases are unrefereed.
- **Open:** whether Anthropic's contracting hypothesis also holds (possibly for some fields and not others; Anthropic says it may depend on the field). Szeider explicitly: "Whether the contracting hypothesis also holds remains open." Also open: peer review / human verification of either VP≠VNP release.

---

## 4. The phrase audit: "flat-vs-contracting spectral-point dichotomy"

1. **"flat" and "contracting" exist as the two case hypotheses** in Anthropic's tensor-spectrum setup (Def. 2.1/D.1, Thm 2.2/D.2). The paper proves "at least one holds"; it does **not** call it a dichotomy and explicitly says it does not know which holds and does not show them mutually exclusive.
2. **OpenAI's Theorem 1.2** ("spectral flat of every positive finite dimension over every field") is what makes the **flat** case hold over every field (Szeider's observation; Lean-checked bridge `Bridge.caseOne_of_flats` / `flat_of_flats` per the supplement's statements).
3. **After that, the case split is not "either/or"**: flat holds; contracting may or may not also hold and remains open. Anthropic's flat-case bound (Thm E.11 → Thm M.3) is what becomes unconditional; the contracting case is not needed for the permanent/Hamiltonian cycle results (per Szeider's dependency walk).
4. **"flat-vs-contracting" as one phrase is not in any primary text** (`dichotomy` count 0 in all three; `flat-vs-contracting` count 0). It comes from a third-party notebook title / informal paraphrase.
5. **The "spectral point" here is Strassen's tensor-spectrum point, not Vrana's graph-spectrum point.** Domain: V-tensors over a field k with party-wise tensor product and local-linear-map restriction vs finite simple graphs with strong product ⊠, disjoint union, and co-homomorphism order. Anthropic's "flat" = Euclidean distances are prices on finite configurations of parties; "contracting" = D(μ) ≤ sD(1), s²<μ, on Mat_μ(F₂). Neither notion is defined for graphs, convex corners C_f(G), C₇, or C̄₇ in the primary texts.

**Therefore:** accurate only as a loose nickname for Anthropic's *tensor-spectrum* case split; inaccurate as "dichotomy" (not exclusive); **a category error if applied directly to Vrana's graph asymptotic spectrum on C₇ vs C̄₇**. It would be made meaningful only by explicitly constructing a graph→tensor bridge and proving the induced graph functional is a Vrana spectral point (below). **No primary source connects the result to Θ(C₇).**

---

## 5. Exact logical shape needed for this to matter for Θ(C₇) (inference, not from the papers)

**Vrana graph spectral point** (repo-formulation; map §5 Target (b), `research/.../curvature-asymmetry/notes/theory_audit.md` §1): f: finite graphs → ℝ≥0 with
- (S1) f(G ⊔ H) = f(G) + f(H);
- (S2) f(G ⊠ H) = f(G)·f(H);
- (S3) if φ: H̄ → Ḡ is a graph homomorphism then f(H) ≤ f(G) (co-homomorphism monotonicity; direction matters);
- (S4) f(K₁) = 1.

Equivalently f(G) = max_P 2^{F(G,P)} for a probabilistic refinement F satisfying Vrana (P1)–(P4), or a convex-corner family C_f(G) ⊆ ℝ₊^{V(G)} with (C1)–(C4): C_f(K₁)=[0,1]; C_f(G)⊗C_f(H) ⊆ C_f(G⊠H) ⊆ (C_f(G)*⊗C_f(H)*)*; C_f(G⊔H)=C_f(G)⊕C_f(H); φ*(C_f(G))⊆C_f(H). The tournament's gate adds validity C(G)⊆STAB(G)°={b≥0: Σ_{v∈I} b_v ≤ 1 ∀ independent I}, Kronecker closure, contravariance, the C₇ bulge c∈(0.301417,0.306858], and the C̄₇ shrink radius ≤1/(7c(C₇))<0.473952.

Consequences every Vrana point obeys: α(G) ≤ f(G) ≤ χ̄_f(G); on co-order C̄₇ ≤ C₅ ≤ C₇, f(C̄₇) ≤ f(C₅) ≤ f(C₇); f(C₅)∈[√5, 5/2]; f(C₇)∈[Θ(C₇), 7/2]; f(C̄₇) ≤ 7/3; complement duality f(C₇)f(C̄₇) ≥ 7; every known explicit point has f(C₇) ≥ ϑ(C₇).

**What a transplant would need (T1–T5):**
- **T1 Encoding.** An explicit strong-product-compatible map from graphs to V-tensors over a field k (graph tensor / coefficient tensor / network), T_{G⊠H} = T_G ⊗ T_H up to relabelling, monotone in co-homomorphism order.
- **T2 Spectral limiting.** A family/net of tensor spectral points φ giving a graph functional f(G) = lim φ(T_G)^{1/d} (or an equivalent entropy/rate) that is multiplicative on ⊠ and additive on ⊔, and then a proof that it satisfies (S1)–(S4)/(C1)–(C4). A mere tensor-spectrum spectral point or circuit lower bound is not automatically a graph spectral point.
- **T3 Graph-level "flat"/"contracting".** A definition of flat (e.g. the price pseudometric d_φ induced on the encoding's parties is Euclidean on every finite configuration, in Anthropic's sense) and contracting (D(μ) ≤ sD(1), s²<μ on Mat_μ(F₂) for the induced price) for the graph-functional construction. Neither definition exists in the primary texts; any such definition would be new inference.
- **T4 Valuation bridge.** Anthropic's flat case only lower-bounds arithmetic-circuit size for the permanent/Hamiltonian-cycle polynomial (via wire-network polynomial f_{k,ℓ} and its coefficient tensor). Nothing there evaluates a graph invariant at C₇ or proves f(C₇)<ϑ(C₇); this step is absent from all three sources.
- **T5 Known-fact sieve.** Any resulting f would need (to be a new Θ(C₇)-relevant point): f(C₅) ≥ √5; f(C₇) ≥ Θ(C₇) > 3.2588407547461085; f(C₇)f(C̄₇) ≥ 7; f(C̄₇) ≤ 7/3 and ≤ f(C₅) ≤ 5/2; and to beat Lovász, f(C₇) < ϑ(C₇) = 3.3176672073940954, forcing f(C̄₇) > 1+sec(π/7) = 2.109916264174742 (up to 7/3 ≈ 2.333333) and a genuinely new extreme point outside the convex hull of known points.

**Kill:** the flat/contracting tensor result does not by itself supply any of T1–T4; no primary text does. The correct statement is that it says nothing about Vrana's graph spectrum or Θ(C₇).

---

## 6. Exact consistency checks against known facts (`script.py`, high-precision Decimal + exact ℚ algebra)

- **Exact closed forms (50 digits, computed independently of `math.cos`):**
  - ϑ(C₇) = 7cos(π/7)/(1+cos(π/7)) = `3.31766720739409539273320829807238137146193102199667…`
  - ϑ(C̄₇) = 7/ϑ(C₇) = 1+sec(π/7) = `2.10991626417474238284438974201282096213457772494182…`
  - √5 = `2.23606797749978969640917366873127623544061835961152…`
  - Gate constants are accurate to <1e-15 (differences: −7.27e-18, +3.83e-16, −3.04e-16 respectively). ϑ(C₇)·ϑ(C̄₇)=7 to 1e-70; 1+sec(π/7)=7/ϑ(C₇) to 1e-70.
  - **Exact ℚ checks:** with x=2cos(π/7), x³−x²−2x+1=0; substituting x=2y/(7−y) gives 7(y³+7y²−49y+49)=0, so y=ϑ(C₇) is a root of y³+7y²−49y+49; z=7/y is a root of z³−7z²+7z+7. Verified with `fractions.Fraction` polynomial arithmetic, not floating point.
  - Note on the brief's "θ(C₇)=3.317667…": the certified exact fact is the **upper bound** ϑ(C₇)=3.3176672073940954…; whether Θ(C₇)=ϑ(C₇) is **open**. Certified corridor: `3.258840066218353 ≤ 3.2588407547461085 < Θ(C₇) ≤ ϑ(C₇)`; width ϑ−d700 = `0.0588264526479868927…`.
- **Complement duality / W32.3 squeeze** (any Vrana point with f(C₇)<ϑ(C₇) must have f(C̄₇) ≥ 7/f(C₇)):

  | f(C₇) | lower bound 7/f(C₇) | excess over ϑ(C̄₇)=2.109916264… | < √5? | < 7/3? |
  |---|---|---|---|---|
  | 3.29 | 2.1276595744680851… | +0.0177433103… | yes | yes |
  | 3.25884 | 2.1480035840974089… | +0.0380873199… | yes | yes |
  | 3.2588407547461085 (d700 lower) | 2.1480030866207084… | +0.0380868224… | yes | yes |

  Window is nonempty and consistent: ϑ(C̄₇)=2.109916… < lower bounds < √5=2.236068… < 7/3=2.333333… < 5/2. 7/√5=3.130495… < ϑ(C₇). If f(C₅)=√5 then f(C̄₇) ≤ √5.
- **α / α\*:** brute force gives α(C₇)=3, α(C₅)=2; ⌊ϑ(C₇)⌋=3. Repository record (map §3, commit `6952a737`, Beigi relaxation): α\*(C₇) ≤ ⌊ϑ(C₇)⌋ = 3, with α(C₇)=3 hence α\*(C₇)=3. No conflict: α\* is an entanglement-assisted one-shot independence bound, not a classical graph-spectral upper bound on Θ(C₇).
- **Fixed-level Lasserre/Terwilliger kill (Bucket 27):** with the map's vertex-transitivity lower bound `(1−(3/7)^d)ϑ(C₇)^d`, the d-th roots are 2.99754 (d=2), 3.22823 (d=3), 3.28932 (d=4), 3.30802 (d=5), 3.317598 (d=10), 3.31766720739409539271 (d=50), → ϑ(C₇) (d=200). Consistent with lim_d ϑ_k(C₇^d)^{1/d}=ϑ(C₇): any beating point must be asymptotic/not fixed-level.
- **Minor internal audit note (Bucket 27 parenthetical):** the map prints the values of `(1−(3/7)^d)ϑ(C₇)^d` at d=2,3,4 as `(9.985, 34.643, 118.065)`; the displayed expression actually gives `(8.985237, 33.642745, 117.065010)`. The printed triple equals the displayed RHS **+1** to rounding. The asymptotic kill (d-th root → ϑ(C₇)) is unaffected; the parenthetical or the displayed formula appears to have a +1 slip. Flagged only as an exact-arithmetic observation.
- **No inconsistency found** between any primary-source statement and the known exact facts (Θ(C₅)=√5, complement duality, α\*(C₇)≤3, fixed-level Lasserre kill, Θ corridor). The primary sources make no Θ(C₇)-related claim to conflict with them.

---

## 7. Verified vs. inference vs. killed/unverifiable

| Item | Status |
|---|---|
| Anthropic Hexagon 2611.00954v1 contains flat/contracting hypotheses (Def. 2.1/D.1) and Theorem 2.2/D.2 ("at least one") | **Verified primary text** (local PDF, quotes, pages) |
| Anthropic explicitly: does not know which holds; does not show mutual exclusivity; proofs AI-written, no human check | **Verified primary quotes** |
| OpenAI Thm 1.2: "Over every field there is a spectral flat of every positive finite dimension"; definition of spectral flat | **Verified primary text** (86-pp PDF) |
| OpenAI/Anthropic texts say nothing about Shannon capacity, odd cycles, C₇, Vrana graph spectrum | **Verified by term search** (0 hits except bibliography) |
| Szeider note: OpenAI Thm 1.2 ⇒ Anthropic flat hypothesis over every field; contracting remains open; Lean-checked; threshold-free bound; no contracting module in proof | **Verified as text/logs/hashes + numbers script**; **not independently Lean-rebuilt here** |
| Lean bridge/kernel results | **Reported from supplement; one Lean environment only; no second kernel by Szeider; definitions-vs-prose not formally verified** — unverified independently by this worker |
| "flat-vs-contracting" is a primary phrase / "dichotomy" is the primary term | **Killed** (0 occurrences; third-party notebook / paraphrase only) |
| Mutual exclusivity of flat vs contracting | **Not claimed by primary text; open** |
| The split is about Vrana's graph spectrum on C₇ vs C̄₇ | **Killed as category error without an explicit graph→tensor bridge**; no primary text provides one |
| arXiv:2611.00954 is the Anthropic preprint | **Killed** (that arXiv ID is a different cond-mat paper; use Hexagon 2611.00954v1) |
| Contracting hypothesis status | **Open** (per Szeider note and Anthropic p. 6) |
| Any Θ(C₇) corridor change / new Vrana spectral point below ϑ(C₇) | **None; not claimed.** Corridor unchanged. No candidate, no gate. |
| Consistency with known exact facts | **Verified arithmetic, no conflict** (Section 6) |
| Third-party xennygrimmato notebook ("flat/contracting dichotomy", ρ_μ price test) | **Secondary/unrefereed only**, its `[C]` statements are conjectures; not used for primary claims |

**Falsifier (smallest runnable check):** `python3 -B -W error script.py` exits nonzero or any `self_check_summary` entry is false; or a primary-source passage in the three documents defines "flat"/"contracting" for Vrana graph spectral points or proves a C₇/C̄₇ graph-spectrum statement from them; or a Lean rebuild of the supplement shows a nonstandard axiom / `sorry`.

## 8. Artifacts and reproduction

- `script.py` — self-contained audit/consistency checker (only stdlib + local `sources/`); run:
  `cd <this dir> && CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`
- `output.json` — exact captured stdout of that command (42,539 bytes JSON; `all_internal_checks_passed: true`, all 25 self-checks pass; no network).
- `submission.json` — template-conformant submission (`agent: p1e-w1`, `status: computer-assisted (exact arithmetic)`, `is_candidate: false`, `gate_passed: false`).
- `sources/` — downloaded primary PDFs (`anthropic_paper.pdf`, `openai_euclidean_paper.pdf`, `vpvnp_note.pdf`), `vpvnp_supplement.zip` + extracted `vpvnp_supplement/`, pypdf text extracts (`*_paper.txt`, `vpvnp_note.txt`), `vpvnp_numbers_output.txt` (exit 0, `ALL OK`), `zenodo_record.json`, `xennygrimmato_c1_notebook.md`, `anthropic_vpvnp_README.md`, `anthropic_Statement.lean`, `arxiv_2611.00954.html`, `hexagon_landing.html`.
- No `candidate/` directory: no quantitative candidate was justified (`is_candidate=false`). All writes stayed inside `agents/p1e-w1/`; no `__pycache__` (all Python run with `-B` / `PYTHONDONTWRITEBYTECODE=1`).
