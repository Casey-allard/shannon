# `p1f-w1` — Primary-source verification & proof-operation extraction

**Verdict in one line:** the Nov-2026 VP ≠ VNP source material is **real, primary and verifiable** (OpenAI `openai/math` commit `3344da59991ed94f9ba711217b29c1d760badfa6`; Anthropic `anthropics/formal-math` commit `11b6c7e3c927df2658f513b6b68ea7f8929c62c5` / Hexagon `2611.00954v1`), but the exact phrase **“flat-vs-contracting spectral-point dichotomy” is not primary** — it is a secondary shorthand. The notion comes from **Anthropic’s “VP ≠ VNP over every field”** (Definition 2.1 / D.1 and Theorems 2.2 / D.2): a non-exclusive split between a **flat case** and a **contracting case** over spectral points/prices. OpenAI’s VP ≠ VNP paper uses a different hinge (**strict shortening**); OpenAI’s companion contains the **spectral flat** existence theorem and **CAT(0)** geometry; OpenAI’s nine-fourths paper contains the **Euclidean flats → ratio 2 / unit tripod → 9/4** calculation.

## What is verified (primary text)

- **OpenAI, “VP and VNP are different” (Nov 23 2026)** — `sources/primary/vpvnp/build/Paper.tex`, Git-blob-verified at commit `3344da5…`. Theorem 1.1: border circuit lower bound `exp(Ω((log n)^{5/4}))` over every field. **Hinge:** Definition of *strict shortening* (`thm:shortening`, lines 203–211), direct proof “If wire cannot be saved” (line 231), **stretch theorem** (`thm:stretch`, lines 282–287). Counts: `flat`=0, `spectral`=0, `hinge`=3, `strict shortening`=6. Its abstract: “the rigidity of tensor networks priced in Euclidean space, and the ability to diagonalize …”; “We organize the proof around that hinge.”
- **Claude / Anthropic, “VP ≠ VNP over every field” (Hexagon 2611.00954v1, Nov 23 2026)** — `sources/primary/anthropic/paper.pdf` (70 pp., SHA-256 `882f5eef…`, own `pypdf` extract). **Definition 2.1 (`def_cases`):** “The proof consists of two cases, the contracting case and the flat case…”; **Flat hypothesis:** every finite subset of a Euclidean space is approximated by scaled spectral-point pseudometrics; **Contracting hypothesis:** ∃ μ≥2, s≥1, s²<μ such that for `Mat_μ(F₂)` and **every spectral point φ**, `E_{rk W=μ} d_φ(a,a+W)² ≤ s² E_{rk W=1} d_φ(a,a+W)²`. **Theorem 2.2 (`thm_alt`) / D.2:** over every field at least one holds; “We do not know which of the two hypotheses holds, even over ℝ, nor do we show that the two are mutually exclusive.” Appendix C: **prices have nonpositive curvature / CAT(0)**. No “dichotomy”/“contracting spectral point” wording. **Anthropic README: “Both were written by AI models, and no human mathematician has checked the proof.”**
- **OpenAI, “Euclidean geometry in the asymptotic spectrum of tensors” (Nov 24 2026)** — `sources/primary/euclid/build/*.tex`. `thm:main` (Euclidean prices); **`thm:flats` (Theorem 1.2): “Over every field there is a spectral flat of every positive finite dimension.”**; `thm:geometry`: every complete geodesic spectral space is **CAT(0)** (Hadamard); `thm:flatlaw`: shared label price `= (log q) W(V)`, `W(K)=½ per(K)` for planar convex polygons; `lem:spectral-closure` (Zariski closure); `lem:transfer`; proof by contradiction from a largest flat via cube exclusion + ports/compression/protocol + diagonal.
- **OpenAI, “The matrix multiplication exponent is nine fourths” (Nov 24 2026)** — `sources/primary/nine_fourths/build/*.tex`. `thm:square` ω_F=9/4; intro: “**Prices coming from Euclidean flats give ratio two** … A different geometry is needed to reach 9/4.” and “**The critical ratio occurs at three tips of a tripod with unit arms. The distances between tips are all two. If the shared-label rate is 8/3, the ratio is 6/(8/3)=9/4. Under the strict-saving hypothesis such a tripod cannot occur.**” `prop:tripod`: `D_*(a)=Σa_i−(Σa_i⁻¹)⁻¹`. `tripod` appears 28× here, 0× in the other primary corpora; `non-Euclidean` appears 0× anywhere.
- **OpenAI, “Circuit lower bounds for Hamiltonian cycle and the permanent” (Nov 24 2026)** — `sources/primary/circuit/build/*.tex`. §“admits ports” vs “When expansion fails”/“When expansion holds”; `thm:loggraph` (`β ≥ c log n/log(d+1)`); `lamp:certificate` (one Hadamard cone placement saving for every balanced layout); `ext:value` (exterior **biased-sector price** `λ=sup_ℓ(1/ℓ)max_p{H(Ω_{ℓ,p};y)+Σθ_i p_i}`); `pack:value` (weighted price has Zariski-closed sublevels); `flag:dimension`; `flag:metric` (flags form a CAT(0) space); pair laws `Pr(F≥a,G≥b)=dim_*(F_{≥a}∩G_{≥b})` need not come from a common probability space (three lines in ℝ² example, union probability 3/2).
- **External secondary:** Szeider, Zenodo record 24630109 (DOI `10.5281/zenodo.24630107`), 28 Nov 2026 — observes OpenAI spectral flats ⇒ Anthropic flat hypothesis over every field; **contracting hypothesis remains open**; Lean-checked combined theorem uses no module of the contracting case. Not human-refereed.

All hashes: **93/93 Git blob SHAs matched** saved GitHub listings; **57/57 verbatim quotes** located in cited files. Full table in [`source_dossier.md`](source_dossier.md), machine output in [`output.json`](output.json).

## What is secondary gloss / not verifiable as primary

- Exact strings **“flat-vs-contracting”**, **“flat vs contracting”**, **“contracting spectral point”**, **“dichotomy”**, **“non-Euclidean”** occur **0 times** in all five primary corpora. “flat-vs-contracting” occurs only in the campaign brief (`COMMON_BRIEF.md` line 81); “tripod”/“CAT(0)” only in the secondary seminar1 note as applied to C7.
- “Euclidean flat ↔ Lovász θ(C7)”, “non-Euclidean CAT(0) spectral point on K_α”, “Vrana asymptotic spectrum analogue on C7 vs Cbar7” — **no primary text mentions C7, Vrana, θ, Shannon capacity or graphs as C7**. These are analogies/proposals, not sourced theorems.
- “entropy photon-number inequality” — “photon” occurs 0 times in the primary texts.
- arXiv `2611.00954` is **not** the Anthropic paper on arXiv (it resolves to an unrelated chirality/Chern-bands paper); the Hexagon URL is the real host. Zenodo DOI 24630107 redirects to record 24630109.
- Proof correctness was **not** verified here: no Lean build was run; both releases are AI-produced research artifacts; Anthropic README says no human mathematician has checked the proof. Szeider's note is a secondary observation, not peer review.

## Numerical / exact calibration done here (independent)

- **Flat Euclidean triangle:** `W = P/2`, so `P/W = 2` exactly (equilateral unit, 3-4-5, 5-6-7 all computed in `Fraction`). Gaussian mean-width Monte Carlo (2M samples, seed 20261220) agrees with `P/2` within 0.01 for all three triangles.
- **Unit-arm tripod:** pairwise tip distances `2,2,2`; perimeter sum `6`; `D_*(1,1,1) = 3 − 1/3 = 8/3`; ratio `6/(8/3)=9/4`; excess over flat `=1/4`. All exact.
- **Tripod is non-Euclidean:** tip Gram matrix (diag 1, off-diag −1) has det **−4**, eigenvalues **−1, 2, 2** (not PSD); Euclidean equilateral side 2 has circumradius `2/√3≈1.1547≠1`. Exact det + numpy eig.
- **Graph calibration (not a transplant theorem):** from the 7×7 adjacency matrix of `C7`, `λ_min = −1.8019377358`, `θ(C7)=7(−λ_min)/(2−λ_min)=3.317667207394` matches `7cos(π/7)/(1+cos(π/7))` (diff 0.0); `θ(C̄7)=7/θ(C7)=2.109916264175` matches `1+sec(π/7)` (diff 4.4e-16); product 7.000000000000. This is the standard Lovász value, not derived from the primary VP/VNP texts.

## What was killed / what remains open

- **Killed:** “OpenAI's VP≠VNP paper states the flat-vs-contracting spectral-point dichotomy” — false; its hinge is strict shortening (0 occurrences of flat/spectral). **Killed:** “contracting spectral point” wording in any primary text. **Killed:** arXiv:2611.00954 as the Anthropic paper.
- **Killed as a claim for the tournament:** any direct Θ(C7) bound from these primary texts; no gate-passing Species 1/2 candidate is proposed here. The graph calibration is known θ(C7) (Bucket 3), not a new bound.
- **Open:** correctness of the AI-written proofs (Lean not compiled here), whether the contracting hypothesis ever holds, and any honest C7/Vrana analogue (not addressed by primary texts).

## Re-run

```sh
cd ".../agents/p1f-w1"
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > logs/script_run.log 2>&1
# exit 0; hash_audit 93/93 match; quotes 57/57 found
```

Deliverables: [`source_dossier.md`](source_dossier.md) · [`script.py`](script.py) · [`output.json`](output.json) · [`logs/script_run.log`](logs/script_run.log) · [`submission.json`](submission.json).
