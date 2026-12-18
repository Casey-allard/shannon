# Step 22 Wave 1 — seat `stat_mech` (statistical physics)

**Task:** task-19 (H22-008, H22-010, H22-011, H22-023 seeds) · **Date:** 2026-12-16 · **Anchor:** 110162c (wick)
**Corridor:** 3.258840066218353 [Lean] ≤ 3.2588407547461085 [audited] < Θ(C₇) ≤ ϑ = 3.3176672073940954; δ=ln(ϑ/Θ)∈[0,0.01789035].
**Scope:** Round 1 independent (no other Wave-1 seat read). Wrote only this dir. No commits. CPU only, ≤8 threads.
**Files:** scripts + `results_h1.json`, `results_h3.json`, `980_optima.txt/.npy` (all in this dir).

## 0. One-screen outcome

- **H22-008 (two-replica 1RSB + annealed–quenched bridge): REFUTED at the first test.**
  The Stage-28 annealed–quenched gap is not o(n). At α=1 it is exactly
  `gap_n = (α_n − (7/3)^n)/(2n)` = **0.3333 (n=1), 1.1389 (n=2), 3.3827 (n=3)** — growing
  exponentially (α_n dominates). Reason: `D_n(α)=7^{2n}/(2·1ᵀK₊1)` exactly (uniform σ is the
  concave maximizer), and at α=1 `1ᵀK₊1=21ⁿ` so `D_n=(7/3)^n/2` — the quenched exponent is the
  known Bethe/random-greedy ceiling (7/3)ⁿ, the annealed exponent is α_n. The finite-β minimum
  of the gap is ≈0.245 at n=1 (exact Gauss–Hermite quadrature) and ≈0.33–0.41 at n=2 (β≈10), and
  it is small only where the annealed bound is vacuous. No o(n) window at n=1,2.
  The type-overlap PSD test from the 980 optima passes only trivially (a Gram/covariance matrix is
  PSD by construction); the data are fully liquid: 20 translation orbits with identical mean
  overlap 100/49, only 3 distinct type profiles over the 980 codes.
- **H22-010 (real-space RG / block decimation): REFUTED at the first test — the map is trivial.**
  Every linear decimation of W^{⊗2} is a scalar×W (product marginal) or W² (Fourier diagonal).
  The only nontrivial map tried, W→W² (sum over the intermediate coordinate), generates ±2 (then ±3)
  couplings but flows to the trivial uniform fixed point (1,1,1,1) from every s∈[u₁,1]; no
  nontrivial fixed point exists and the linearization eigenvalues (2.390, 1.066 at s=u₁; 1.767,
  0.415, −0.404 at s=1) do not predict δ. The conditional-mean map from the exact n=2 optimizer is
  a Hadamard product W∘M, hence support-preserving: it never generates ±2/±3.
- **H22-011 (SDPI) and H22-023 (7-loop holonomy) were not executed** in this Round-1 sitting (the
  two priority first tests used it; see §5). No job is running; no files outside this dir touched.
- **Calibration:** G1 passes (same pipeline on C₅ gives E₁=1/2, E₂=1/5 ⇒ (1/E₂)^{1/2}=√5 exactly).
  C₅ also shows a non-zero gap (0.1667, 0.5556), so gap>0 is not C₇-specific. W32.3 / G27 / G0 are
  not applicable: H1/H3 are thermodynamic objects, not new multiplicative graph functionals.

---

## H22-008 — two-replica 1RSB with a type-overlap kernel + annealed–quenched bridge

**State: refuted** (both sub-tests negative).

**Claim (exact, one sentence):** The annealed–quenched gap of the exact Stage-28 Gaussian spin-glass
representation is o(n), so a Guerra m∈(0,1) 1RSB bound with a two-replica (type-overlap) field can
upper-bound Ψ_COP(α) and hence Θ(C₇) < ϑ.

**Type:** structural lemma / exact computation.
**Assumption broken:** the one-body Guerra sign obstruction (m∈(0,1) vs m=1) can be evaded by a
*two-replica* overlap field indexed by the cyclic-distance type q=(q₀,q₁,q₂,q₃), combined with a
concentration bound on the annealed–quenched gap (Open Lemma 3A-GT(i)).
**Nearest prior:** Stage 28 Thm 3A.1(b,c) (`research/05_exact_theta_stages/stage28_direct_c7_attack/attack3_exact_mechanism/ATTACK3_EXACT_MECHANISM.md:71-101`),
Open Lemma 3A-GT(i); Stage 38 D7-1/2 (Bethe/TRW/DJPR/1-body Guerra sealed); Stage 41 §3.2 #6 leaves
genuine 2-body 1RSB unsealed; PROBLEM_ANATOMY_PHYSICS.md §4 H1.
**Why not sealed:** earlier Guerra seals differentiate a field linear in ONE replica; a two-replica
type-overlap kernel was never tested; and the annealed–quenched gap at finite n was never computed.
**Path to Θ(C₇) (3 lines):** (1) prove gap_n(α)=o(1) for some α∈(u₁,1] (Open Lemma 3A-GT(i));
(2) then the m∈(0,1) Guerra 1RSB bound controls the annealed target Ψ_COP(α)=1/E_n(α);
(3) integrate the exact Danskin identity (Thm R30-1) over α to get log(ϑ/Θ)>0. Otherwise kill.
**First test (exact; kill criterion):** compute the β→∞ limit of
  gap_n(α) := (1/(βn))(log E_g e^{Ψ_β} − E_g Ψ_β) = (1/(2n))[1/E_n(α) − 2D_n(α)],
  D_n(α)=max_{σ∈[0,1]^{7ⁿ}}[1ᵀσ − ½σᵀK₊(α)σ], at n=1,2 (and n=3, α=1); plus a finite-β scan;
  plus the type-overlap PSD test on the 980 optimal C₇² 10-codes. KILL if the gap is Θ(n) (here:
  β→∞; the anatomy wording says β≫1).

**Calibration:** G1 — same pipeline on C₅ at α=1: E₁=1/2, E₂=1/5, so 1/E₁=2 and (1/E₂)^{1/2}=√5 =
Θ(C₅) exactly; D₁=5/6, D₂=25/18 (gaps 0.1667, 0.5556 ⇒ gap>0 is not C₇-specific). W32.3: N/A (no
multiplicative Φ∈Δ(𝒢) produced). G27: N/A (no graph functional). G0: N/A — the annealed object is
a first-moment/conic object and is not claimed to fail G0.

### Result / evidence

**Exact structure (all n):** since K₊ is symmetric translation-invariant, σ=c·1 is stationary for the
concave max and therefore optimal: D_n(α)=7^{2n}/(2·1ᵀK₊^{(n)}(α)1). At α=1, 1 is the constant
Fourier mode with K₊1=3ⁿ1 (λ₀=3), so 1ᵀK₊1=21ⁿ and **D_n=(7/3)ⁿ/2**. Hence at α=1:
**gap_n = (α_n − (7/3)ⁿ)/(2n)**:

| n | α_n | 1/E_n=α_n | D_n=(7/3)ⁿ/2 | gap_n |
|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 1.166667 | **0.333333** |
| 2 | 10 | 10 | 2.722222 | **1.138889** |
| 3 | 33 | 33 | 6.351852 | **3.382716** |

Numerically D_n=7^{2n}/(2·1ᵀK₊1) was also verified by L-BFGS-B in the 49-dim and 343-dim box
(maximizer uniform: σ*₁=1/3, σ*₂=1/9, σ*₃=1/27). Because α_n ≥ 3.2588ⁿ,
gap_n ≥ (3.2588ⁿ−(7/3)ⁿ)/(2n) → ∞ — exponentially large, not Θ(n) in the per-coordinate sense.

**α-profile** (gap_n(α), n=1,2; 1/E values: α≥0.7 from the Stage-30 certified 9K₁+K₄ phase
`1/E₂=9+4/(1+α)²`, α<0.7 from projected-gradient QP; u₁ from the exact ϑ):

| α | 1/E₁ | D₁ | gap₁ | 1/E₂ | D₂ | gap₂ |
|---:|---:|---:|---:|---:|---:|---:|
| u₁=0.554958 | 3.317667 | 1.658834 | 0 | 11.006916 | 5.503458 | 0 |
| 0.60 | 3.258065 | 1.590909 | 0.0381 | 10.723048 | 5.061983 | 0.1498 |
| 0.65 | 3.212121 | 1.521739 | 0.0843 | 10.499455 | 4.631380 | 0.3092 |
| 0.70 | 3.176471 | 1.458333 | 0.1299 | 10.384083 | 4.253472 | 0.4693 |
| 0.75 | 3.142857 | 1.400000 | 0.1714 | 10.306122 | 3.920000 | 0.6165 |
| 0.80 | 3.111111 | 1.346154 | 0.2094 | 10.234568 | 3.624260 | 0.7465 |
| 0.90 | 3.052632 | 1.250000 | 0.2763 | 10.108033 | 3.125000 | 0.9645 |
| 1.00 | 3.000000 | 1.166667 | 0.3333 | 10.000000 | 2.722222 | 1.1389 |

At fixed α the gap grows ≈3.4–3.9× from n=1 to n=2 (all α); it never goes to 0 as α→u₁⁺ in a way
that helps (at α=u₁ both sides equal ϑ, gap=0 trivially; for α close to u₁ the annealed value is
already ≈ϑ, no room). **Finite β** (n=2, MC with M=4000 samples; n=1 exact 80×80 Gauss–Hermite
quadrature since rank K₋=2): n=1 gap is 0.245–0.252 for β∈[0.05,10], 0.283 at β=100, →0.333 as
β→∞. n=2: gap 0.407 at β=10 (A′=10.37), then MC under-samples; using the exact theorem bound
A′≥1/E=10 gives gap≥(10−Q′)/4 = 0.49 at β=15, 0.59 at β=20, 0.82 at β=50, 0.92 at β=100, →1.139.
So the **minimum over β grows 0.245 → ≈0.33–0.41 → (n=3: 3.38 at β→∞)**: the gap is not o(n);
the annealed bound is within the corridor only where the gap is already large. **KILL applies.**

**Type-overlap PSD test (980 optima):** re-enumerated all 980 optimal C₇² 10-codes exactly (0.44 s;
independent backtracking). Reproduces the anatomy: overlap histogram 0:85946, 1:115052, 2:132006,
3:76440, 4:31262, 5:14896, 6:10388, 7:7056, 8:4508, 9:2156 (Σ=479710); 20 translation orbits of
size 49; chirality c=0 for 384/980, 4 negation-invariant. Type-overlap kernel (10 cyclic-distance
types q=(q₀,q₁,q₂,q₃), each unordered pair of optima gives h∈N¹⁰ = the 100-pair type histogram):
K₂=E[h hᵀ] has eigenvalues {6.64e−3, 3.07e−2, 5.80e−2, 0.268, 0.944, 1.368, 2.302, 18.06, 67.74,
1204} — PSD; the centered covariance is PSD (rank 9, one 0). So the **Guerra sign passes, but only
trivially** (it is a Gram/covariance matrix). There is no clustering: every orbit pair has the same
mean overlap 100/49 (the 20×20 orbit overlap matrix is constant; ultrametric violation is vacuous),
and only 3 distinct single-code type profiles occur (counts 196/392/392). A full-RSB/type-overlap
kernel is not contradicted by PSD, but the n=2 data show no overlap structure to support it.

**Verdict:** H22-008 **refuted** at first test: the annealed–quenched bridge is not o(n); the
type-overlap PSD sub-test survives only trivially. No route to Θ<ϑ remains from this card.

---

## H22-010 — real-space RG / block decimation on the 7-state boundary

**State: refuted** (first test: all natural decimations trivial).

**Claim (exact, one sentence):** one k=2 block-decimation step of the W_s family generates nonzero
±2/±3 couplings and an RG fixed point whose eigenvalue predicts δ=ln(ϑ/Θ)=0.01789035.
**Type:** structural lemma / exact computation.
**Assumption broken:** a single symmetric one-body kernel W_s (the Stage-30 family) is a sufficient
variational family for the strong power; RG would generate the higher-body interactions it misses.
**Nearest prior:** Stage 30 coupling-constant family W_s and its no-GL₃-matrix obstruction;
Stage 29 White Space 7 and Stage 25 handoff mention RG only aspirationally; archive search for
“real-space renormalization block decimation RG” returns no actual calculation.
**Why not sealed:** no RG/decimation computation exists in the record; H3 was untested.
**Path to Θ(C₇) (3 lines):** (1) iterate the RG map on the 4-parameter symmetric-circulant family
(weights on distances 0,±1,±2,±3); (2) a nontrivial fixed point gives a critical theory whose
RG eigenvalue gives the capacity / δ; (3) if the map is trivial, the route is closed.
**First test (exact; kill criterion):** write W^{⊗2} (49×49); apply candidate decimations from
W_s (s=u₁,1, and 0.6–0.9) — partial trace, product marginal, Fourier shell, exact-optimizer
conditional mean, and W→W²; ask whether ±2/±3 couplings are generated, whether there is a
nontrivial fixed point, and whether any linearization eigenvalue equals e^{−δ} or δ-related;
C₅ must differ. KILL if the map is trivial (stays in the original family / no nontrivial fixed point).
**Calibration:** G1 — C₅ square-flow also → (1,1,1) (step1 1,2/3,1/3); no over-kill question because
no functional is claimed. W32.3 / G27 / G0: N/A (no spectral point or graph functional constructed).

### Result / evidence

**Linear decimations are trivial exactly** (verified numerically):
- partial trace: Σ_z W^{⊗2}_{(x,z),(y,z)} = W_xy Σ_z W_zz = 7·W_xy (since W_zz=1);
- product marginal: Σ_{z,z′} q(z)q(z′) W^{⊗2}_{(x,z),(y,z′)} = (qᵀWq)·W_xy — a scalar×W;
- Fourier shell (diagonal k₁=k₂) → W²; full Fourier sum → (Σλ)·W.
So no linear decimation of a tensor power can generate ±2/±3 couplings.

**W→W² (sum over the intermediate coordinate), normalised diag=1, class weights (w₀,w₁,w₂,w₃):**
from s=u₁: (1,0.55496,0,0) → (1,0.68685,0.19059,0) → (1,0.81119,0.42305,0.14787) → … ; it does
generate ±2 at step 1 and ±3 at step 2, **but the flow converges to the trivial uniform fixed
point (1,1,1,1)** for every s∈{u₁,0.6,0.7,0.8,0.9,1}. Newton from 20 random starts finds only
[1,1,1,1]; no nontrivial fixed point. Linearisation at W_s: eigenvalues {2.390,1.066,0,0} (s=u₁),
{1.767,0.415,−0.404,0} (s=1) — none matches e^{−δ}=0.98227; no RG eigenvalue predicts δ. C₅ flow
→(1,1,1) also (step1 1,2/3,1/3), so the C₅ vs C₇ difference is quantitative only.

**Conditional-mean decimation from the exact n=2 optimizer p*:** W_eff[x,x′]=W[x,x′]·Σ_{z,z′}
r(z|x)r(z′|x′)W[z,z′] is a Hadamard product W∘M, so its support equals supp(W): **zero ±2/±3
weights at every s**. At s=u₁, W_eff = E₁(u₁)·W = 0.3014166·W exactly (translation-invariant
optimizer; as the marginalisation identity predicts); at s=1 the symmetrised class weights are
(0.748,0.0103,0,0). It stays in the original 2-parameter family.

**Verdict:** H22-010 **refuted** at first test — the RG map is trivial; no nontrivial fixed point,
no ±2/±3 generation that survives, no eigenvalue. Do not re-open without a genuinely nonlinear
block variable (e.g. a block state that is not a coordinate-fibre product).

---

## 5. Deferred seeds, limits, ledger additions

- H22-011 (SDPI on the full-support W_{s₀} kernel) and H22-023 (7-loop holonomy on d=4,5
  champions): **not executed** this sitting; both remain `raised` for Round 2.
- H22-009 (C₁₄→C₇ twist): naive counting ratio already killed by anatomy (K22-03); not repeated.
- Ledger suggestion (KILL): K22-08 annealed–quenched gap of Thm 3A.1 is exponential (exact
  D_n=(7/3)ⁿ/2 at α=1; gap_n=(α_n−(7/3)ⁿ)/(2n)); K22-09 naive RG on the W_s family is trivial.
- Honest caveats: (i) n=3 gap uses exact α₃=33 and the exact D₃ formula, but no finite-β scan;
  (ii) n=2 finite-β gap for β≥15 uses the exact theorem bound A′≥1/E (MC under-samples log-MGF);
  (iii) α<0.7 values of 1/E₂ are from a projected-gradient QP (local; conservative for the gap);
  (iv) the type-overlap kernel construction is our reading of the H1 prescription — a Gram kernel is
  PSD by construction, so this sub-test can only be diagnostic (it shows no clustering).

## 6. Reproduction

`h1_enum980.py` (980 optima/hist/orbits/chirality) · `h1_gap_profile.py` (D_n, α-profile, n=3) ·
`h1_finite_beta.py`, `h1_finite_beta_n1.py`, `h1_n1_quad.py` (finite-β) · `h1_type_overlap.py`
(type-overlap PSD) · `h3_identities.py`, `h3_probe1.py`, `h3_flow.py` (RG). Run on wick with
`CUDA_VISIBLE_DEVICES= OMP_NUM_THREADS=8 /home/callard/shannon/.venv/bin/python -B <script>` from
this directory. `results_h1.json`, `results_h3.json` hold all numbers. No long-running job.
