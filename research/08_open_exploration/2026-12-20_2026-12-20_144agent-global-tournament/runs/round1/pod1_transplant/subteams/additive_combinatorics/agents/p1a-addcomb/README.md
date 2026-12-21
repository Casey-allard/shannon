# p1a-addcomb — Pod 1a lead: flat-vs-contracting audit and Vrana boundary obstruction

**Agent:** p1a-addcomb (Pod 1a subteam lead, additive combinatorics / Behrend-type sets)
**Tree/tasks:** tree=c5f2cc0dd3e255de; tasks=pod1-addcomb,pod1-transplant; shared task `task-7`.
**Scope of this directory:** lead-level primary-source audit, exact boundary computation, and a
gate kill record. This is NOT a new Θ(C7) bound; no corridor movement is claimed.

## What is in this directory

- `sources/`: cached primary artifacts fetched 2026-12-20:
  - `anthropic_paper.pdf` — Anthropic, *VP ≠ VNP over every field*, Hexagon 2611.00954v1
    (70 pages; `https://hexagonmath.org/pdf/2611.00954v1`), plus the HTML landing page and
    `anthropic_src` (the 322 kB source zip served by `/src/2611.00954v1`).
  - `openai_paper.pdf` — OpenAI, *Euclidean geometry in the asymptotic spectrum of tensors*,
    Nov 24 2026 (86 pages; GitHub `openai/math` commit `3344da59991ed94f9ba711217b29c1d760badfa6`).
  - `szeider_vpvnp_note.pdf` — S. Szeider, Zenodo record 24630109 (4 pages, 2026-11-28).
  - `*.txt`: pypdf text extracts of the three PDFs.
- `script.py` + `output.json`: deterministic evidence ledger and exact arithmetic.
  Re-run with
  `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json`.
  `output.json` is the exact captured stdout (exit 0).
- `candidates/flat_theta_kill/`: a failed Species-2 candidate retained as a kill record
  (`manifest.json`, `evaluate.py`, `output.json`, `gate_result.json` from the shared 60 s verifier).
- `submission.json`: machine-readable summary.

## What is verified primary text (with page locators in `output.json`)

Anthropic (cached PDF):
- **Spectral point on V-tensors** (Def 2.1, PDF p. 4): a function φ on V-tensors with φ(1)=1,
  φ(st)=φ(s)φ(t), and φ(s) ≤ Σ_j φ(t_j) whenever s=Σ_j s_j with every s_j a restriction of t_j.
  Every spectral point gives a pseudometric d_φ on the parties via φ(⟨q⟩_uv)=q^{d_φ(u,v)}.
- **Contracting hypothesis** (Def 2.1, PDF p. 4): there are μ≥2 and 1≤s with s²<μ such that for
  V=Mat_μ(F₂) and every spectral point φ on V,
  E_{a,W:rk W=μ} d_φ(a,a+W)² ≤ s² E_{a,W:rk W=1} d_φ(a,a+W)².
- **Flat hypothesis** (Def 2.1, PDF p. 5): for every finite subset V of a Euclidean space and every
  ε>0 there are a spectral point φ on V and c≥0 with |c d_φ(u,v)−‖u−v‖|≤ε for all u,v∈V.
- **Theorem 2.2** (PDF p. 6): over every field at least one of the two hypotheses holds.
  The paper states on the same page: *"We do not know which of the two hypotheses holds, even over
  R, nor do we show that the two are mutually exclusive."* (exact quote verified).

OpenAI (cached PDF):
- **Spectral point** on a fixed finite set of sites (Sec 1, PDF p. 1): nonnegative value on tensors,
  restriction-monotone, multiplicative under tensor products, additive under direct sums, F(0)=0, F(1)=1.
- **Spectral flat** (Sec 1.3, PDF p. 3 and Sec 5, PDF p. 23): a copy of R^d with compatible
  spectral prices whose binary wires cost their Euclidean lengths.
- **Theorem 1.2** (PDF p. 3): *"Over every field there is a spectral flat of every positive finite
  dimension."*

Szeider note (cached PDF): observes that OpenAI's Theorem 1.2 yields Anthropic's flat hypothesis
over every field; reports porting Anthropic's Lean development to OpenAI's Lean/Mathlib and
compiling the combination. The contracting case remains open. The note itself lists trust
assumptions (AI-written proofs, referee models, no second kernel checker, definition fidelity not
formally verified). We did not rebuild the Lean projects; this is a document-level audit.

## What is NOT established / not verifiable from these sources

- The contracting hypothesis is not proved in any source read here; per Szeider it remains open.
- No source read here states any theorem about **Vrana's graph asymptotic spectrum Δ(G,≤)**,
  Shannon capacity, C7, or Cbar7. The tensor "flat" theorem is about Strassen's spectral points on
  tensor parties with wire pseudometrics, not about Vrana graph functionals.
- Secondary press claims (36kr, jiqizhixin, alphaxiv placeholder links) were not used as proof
  evidence; primary PDFs were retrieved and hashed directly.

## Exact arithmetic and the C7 vs Cbar7 boundary (proved / computer-assisted exact)

Let ρ=2cos(π/7), the root of ρ³−ρ²−2ρ+1=0 in Q(ρ). Exact identities verified by the script:
- ϑ(C7) = 7ρ/(2+ρ) = 3.3176672073940953927…;
- ϑ(Cbar7) = 5+2ρ−2ρ² = 7/ϑ(C7) = 2.1099162641747423828…;
- ϑ(C7)·ϑ(Cbar7) = 7 **exactly** in Q(ρ);
- ϑ(C5)²=5 **exactly** in Q(√5).

(Normalization used here: Vrana spectral points satisfy f(G⊔H)=f(G)+f(H), f(G⊠H)=f(G)f(H), f(K_1)=1 and monotonicity under co-homomorphisms; hence f(Kbar_m)=m, whereas f(K_n) is not fixed by the axioms.)

Lovász theta is the canonical Euclidean/Hilbert-space ("flat") Vrana spectral point: for every
orthonormal-representation bound the value is ≥ϑ(G), and ϑ is the minimum over them. On C7 it
sits exactly on the Gate-3 boundary: φ(C7)=vartheta(C7) (not `<`), φ(Cbar7)=vartheta(Cbar7) (not `>`).

The seven-vertex curvature asymmetry (map §4) is reproduced exactly:
log₂ϑ(C7)−log₂3 = 0.145206677217731…, log₂ϑ(Cbar7)−1 = 0.077185744118717…,
sum = log₂(7/6) = 0.222392421336448….

Complement squeeze for any gate-passing φ (duality φ(C7)φ(Cbar7)≥7 and co-homomorphism chain
Cbar7 ≤ C5 ≤ C7): at φ(C7)=3.258840066218353 the dual lower bound forces
φ(Cbar7) ≥ 2.148003540450818, i.e. ≥ +0.038087276276075 above ϑ(Cbar7). Full table in `output.json`.

## Known Vrana points on the gate graphs (exact)

| point | C5 | C7 | Cbar7 | gate verdict |
|---|---|---|---|---|
| Lovász ϑ ("flat") | √5 | 3.317667207394095 | 2.109916264174742 | fails Gate 3 by equality (both strict inequalities) |
| fractional clique cover χ_f | 5/2 | 7/2 | 7/3 | fails gate3.C7_below_vartheta |
| fractional Haemers R^F_f | 5/2 | 7/2 | in [7/3,5/2] | fails gate3.C7_below_vartheta |
| Schrijver ϑ' / Szegedy ϑ+ | =ϑ on C5,C7,Cbar7,C7² (map exp99) |  |  | same boundary as ϑ |

## Killed ideas (this directory)

1. **"Transplant the tensor flat branch to Vrana's Δ(G,≤) to get a point below ϑ(C7)."**
   Killed as a category error: neither "flat" nor "contracting" is defined for graph spectral
   points (no parties, wires, pseudometric d_φ, or Mat_μ(F₂) rank-stratified family in Vrana's
   axioms). The only transferable Euclidean/flat graph point is Lovász ϑ, which is pinned to
   vartheta(C7) and cannot satisfy strict Gate 3. Closest closed buckets: 3, 10.
2. **Lovász theta as a Species-2 candidate** — killed at Gate 3 by exact equality.
   `candidates/flat_theta_kill/gate_result.json` (shared gate v5 `2026-12-20-v5`): `passed:false`,
   `failed_checks:["gate3.C7_below_vartheta","gate3.Cbar7_above_vartheta"]`, both margins 0.0.
   This is a deliberate kill record, not a surviving candidate.
3. **Fractional clique cover / fractional Haemers as candidates** — killed at Gate 3
   (C7 values 7/2>vartheta(C7)); already closed Buckets 1/16.

Gate evolution note for Pod 6: the original v1 float gate could let a 70-digit-decimal replica of
theta pass gate3.C7_below_vartheta by 1 ulp (4.44e-16). The shared gate was then patched to v3+
with STRICT_MARGIN=1e-9 and v4/v5 added alpha anchors (P3,C4,P6,C9,Pet). Under v5 the
flat_theta_kill candidate emits all required keys and fails exactly the two strict Gate-3 checks
with margin 0.0 (passed=false). Exact mathematics is equality in both cases. The v5 key values for
Lovász theta on the extra anchors are P3=2, C4=2, P6=3 (perfect graphs), C9=9cos(pi/9)/(1+cos(pi/9))
=4.3601..., Pet=4; fractional clique cover values are P3=2, C4=2, P6=3, C9=9/2, Pet=5.

## Companion work by the three workers

The subteam's three workers (p1a-w1 primary-source evidence ledger, p1a-w2 Vrana
spectrum/additive-combinatorics candidate search, p1a-w3 Behrend-type construction and Species-1
test) write under `../p1a-w1/`, `../p1a-w2/`, `../p1a-w3/`; aggregate verdicts are in
`../../SUBTEAM_REPORT.json` and `../../SUBTEAM_REPORT.md`.
