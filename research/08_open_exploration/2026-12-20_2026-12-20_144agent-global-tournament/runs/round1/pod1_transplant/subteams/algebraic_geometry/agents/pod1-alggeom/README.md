# pod1-alggeom — lead artifact

**Claim (status: computer-assisted exact arithmetic + source audit; not a candidate).**
The claimed Nov 2026 "VP ≠ VNP flat-vs-contracting spectral-point dichotomy" is **not**
a verbatim theorem in the available primary texts. What the primary texts do contain is
a *Euclidean-flat* theory of tensor prices (mean-width law, existence of spectral flats,
proof by contradiction via cube exclusion and network compression) and a *non-Euclidean
(CAT(0) tripod)* improvement for matrix multiplication (`ratio two` → `9/4`). For Vrana's
graph asymptotic spectrum Δ(G,≤), the analogue of the "flat" branch is the
Hilbert/PSD/orthogonal-representation class, which is closed at Lovász θ(C7); no graph-side
"contracting" branch is proved, and reaching φ(C7) < θ(C7) is exactly the open Target (b).

## What is verified here (fully runnable, exact)

`script.py` uses exact arithmetic in Q(ρ), ρ = 2cos(π/7), ρ³ = ρ² + 2ρ − 1, and double-precision
logs for the bit values; `output.json` is its captured stdout.

1. **Exact Lovász values.**
   - θ(C7) = 7ρ/(2+ρ) = 3.317667207394...; verifies the cubic θ³+7θ²−49θ+49 = 0 exactly.
   - θ(C̄7) = 7/θ(C7) = 5+2ρ−2ρ² = 2.109916264175... (identity checked exactly; product θ·θ̄ = 7 exact).
   - e_Lov = 2+ρ−ρ² = 0.554958132087...
2. **exp90 7th-vertex curvature asymmetry** (all matched to map §4):
   - J(C7) = log2(θ/3) = 0.145207 bits, J(C̄7) = log2(θ̄/2) = 0.077186 bits,
     J(C7)+J(C̄7) = log2(7/6) = 0.222392 bits (checked numerically to 1e-13; exact identity checked).
   - Squeeze rows for φ(C7)=3.25884, 3.27, 3.29, 3.30, 3.31: e.g. at 3.25884,
     φ(C̄7) ≥ 7/3.25884 = 2.148003584097... (exceeds θ̄ by 0.0380873...), with jump bounds
     0.119396 bits (C7) and 0.102996 bits (C̄7, lower), ≤0.160964 bits if φ(C5)=√5,
     ≤0.321928 bits if only φ(C5) ≤ 5/2, and the tighter unconditional cap ≤ log2((7/3)/2) =
     0.222392 bits from φ(C̄7) ≤ χ̄_f(C̄7) = 7/3 (map §4). Map §4 numbers reproduced.
3. **Known-point hull does not beat θ.** On (C7, C̄7) the known Vrana points used are θ
   (product 7) and the fractional clique cover / fractional Haemers point (3.5, 7/3)
   (product 49/6). By Vrana log-convexity (Thm 34-T2.1; Prop B23.2b vertex-transitive
   collapse) the hull is the segment in log-space; along it
   φ(C7) = exp((1−t)ln θ + t ln 3.5) ≥ θ, equality only at t=0. No point in the hull is in
   the W32.3 strict window (φ(C7) < θ). Checked for t = 0, 0.1, …, 1.

## Primary-source verdict (distinguish text from rumor)

Checked on `ssh wick /mnt/nvme2tb/shannon_exact_attack/refs/openai-math/preprints/`
(reads only; full audit with hashes/excerpts in worker directory `agents/p1b-w1/`).

- **No occurrence** of the literal phrase "flat-vs-contracting" / "contracting spectral-point
  dichotomy" in the Nov 23/24 LaTeX sources; it is not a named theorem. Treat the phrasing as
  **rumor / repository paraphrase**, not verified primary text. Across the Nov 23/24 LaTeX
  sources: `flat-vs-contracting` 0 hits, `flat vs contracting` 0, `dichotom` 0; `contracting`
  occurs only in wire/tensor-index contraction contexts.
- **The actual primary "hinge" (verified in `VP-and-VNP-are-different-November-23-2026/build/Paper.tex`):**
  `\section{The hinge}` (line ~195): "if geometry fails to prove hardness directly, its failure
  powers a hierarchy theorem. We organize the proof around that hinge." Definition `thm:shortening`
  (strict shortening of the diameter tensor C_{D,m}); `\subsection{If wire cannot be saved}`
  (expander + balanced cuts + hub displacement, proving the separation in the no-shortening case);
  and `\section{Stretch theorem and reduction}`, Theorem [stretch] (`thm:stretch`): "If a strict
  shortening exists ... then the border cost ... exceeds 2^{n^σ}, some σ>0". So the real primary
  dichotomy is *no strict shortening ⇒ direct lower bound* vs *strict shortening exists ⇒ stretch
  theorem / replay / Cartier operators*, i.e. a computation/contraction hinge, **not** a dichotomy
  between two spectral points of a graph or tensor asymptotic spectrum.
- **Verified primary content:**
  - `Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex`:
    definition of *spectral flat*; Theorem *Existence of spectral flats* ("Over every field
    there is a spectral flat of every positive finite dimension"); the proof strategy with two
    questions (what prices a Euclidean flat forces; why flats must exist in arbitrarily large
    dimensions).
  - `.../build/ew.tex`, Theorem `thm:flatlaw` (*Mean width of a shared label*): on an
    isometric embedding of R^D in a spectral space, the price of the binary diagonal on
    V ⊂ R^D is the mean width W(V), and a common q-valued label costs (log q) W(V).
  - `The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex`:
    "Prices coming from Euclidean flats give ratio two. A different geometry is needed to
    reach 9/4." The tripod with unit arms has tip distances 2 and shared-label rate 8/3,
    giving 6/(8/3)=9/4.
  - `.../build/intro.tex` (Euclidean): circuit lower bounds by contradiction via cube
    exclusion → bounded-degree port graphs → compress exact networks using tagged
    permutations → approximate tagged gates → simulate → diagonal contradiction. This is a
    proof architecture on tensor prices, **not** a dichotomy of spectral points of a graph poset.
  - `VP-and-VNP-are-different-November-23-2026/README.md`: the Nov 24 family-379 preprints
    subsume the Nov 23 VP ≠ VNP result; Theorem 1.1 gives a border circuit lower bound
    exp(Ω((log n)^{5/4})) for an explicit VNP family over every field. The README-referenced
    `Paths-trees-and-grids-separate-Valiants-hierarchy-November-24-2026` is **not present**
    in the checked-out preprints working tree (recorded as an absence there), but it **is tracked
    in git HEAD** (16 files; 0 contracting/dichotom/compression, 9 flat; not proof-audited).
- **Repo paraphrase:** `research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar1/algebra_complexity_pos1.md`
  §1 calls this an "Asymptotic-Spectrum Hinge Dichotomy (Escaping Flat Euclidean Stagnation)"
  with a "Non-Euclidean / No-Ports Geometry" branch and a "Ports / Flat Rigidity ⇒
  Compression-to-Contradiction" branch. That is the repository's interpretive synthesis;
  the primary text supports the Euclidean-flat/tripod statements above, not the exact
  "flat-vs-contracting spectral-point dichotomy" label.

## Graph-spectrum transfer test (what the analogue would be)

- **Flat branch = Hilbert-space / Euclidean / PSD / orthogonal-representation spectral points.**
  On C7 this class is *closed at θ*: Bucket 3 (all contractive ℓ2 projections are Hermitian
  → θ; θ_α ≥ θ; Φ_3 ≥ θ), Bucket 10 (Schrijver/Szegedy = θ), Bucket 13 (Schatten-p pinching
  collapses to θ), Bucket 15 (biorthogonal Lovász = θ). Vrana log-convexity and the
  vertex-transitive collapse make the whole known-point hull stay ≥ θ (verified above).
- **Non-flat branch** would have to be a genuinely new monotone, multiplicative, additive
  spectral point on graphs (e.g. a non-Hilbert convex corner C(G) satisfying the five axioms
  of map §5 Target (b)). The tensor-side tripod/CAT(0) argument has no known graph-poset
  counterpart; it prices *tensors* at sites in a spectral space.
- **"Contracting" branch** would require a graph-side algebraic compression identity
  (cube exclusion + tagged permutations in the tensor proof). None is proved or implied by
  the five Vrana axioms.
- **Therefore:** no analogue of the claimed dichotomy is verified for Δ(G,≤) on C7 vs C̄7.
  The only verified statement is the negative/calibration one: the flat branch is pinned at
  θ, and any point beating θ must be a genuinely non-flat new spectral point satisfying the
  exp90 curvature asymmetry and complement squeeze (both verified above). Existence is open.

## What is NOT proved

- Nothing here is a new upper bound on Θ(C7); the corridor is unchanged.
- No candidate functional is proposed; `is_candidate=false`, no gate run for this directory.
- The primary-source audit is read-only; the remote bundle is not included in the repo.
  Exact quotes/hashes are in `agents/p1b-w1/` and `agents/p1b-w2/` (worker evidence).

## Files

- `script.py` — runnable (`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py`).
- `output.json` — exact captured stdout.
- `submission.json` — machine-readable submission.
- `README.md` — this file.
