# Pod 1c lead (`pod1-opspace`) — operator-space spectral audit

Scope: operator spaces / noncommutative Lp; independent subteam-lead verification and synthesis.

## Artifacts

- `script.py` + `output.json` — zero-shared-code audit of the gate constants, the Vrana wedge LP, the Schatten-p spectral-point family, the theta↔fractional-clique-cover interpolation, and the theta curvature jumps.
- `candidates/schatten_p1/{manifest.json,evaluate.py,output.json,gate_result.json}` — Species-2 gate candidate `POD1C-SCHATTEN-P1`, retained as a **kill**.

## What is proved (written proof)

**Proposition (Schatten-p multiplicative α-upper bounds).** Let `N(G) = I + A_G`. Then `N(G ⊠ H) = N(G) ⊗ N(H)` exactly. For every `p ≥ 1`
`φ_p(G) := ||N(G)||_{S_p}^p` satisfies
1. `φ_p(\bar K_m) = ||I_m||_{S_p}^p = m`;
2. `φ_p(G ⊠ H) = φ_p(G) φ_p(H)` (Kronecker multiplicativity of the Schatten p-norm);
3. `φ_p(G) ≥ α(G)`: for an independent set `I`, `P_I^T N(G) P_I = I_{|I|}`, so Fan's compression monotonicity gives `|I|^{1/p} ≤ ||N(G)||_{S_p}`, i.e. `|I| ≤ φ_p(G)`.

From (2)+(3), `φ_p(G)^n = φ_p(G^n) ≥ α(G^n)`, so each `φ_p(G)` is a valid upper bound on `Θ(G)`. **However `φ_p` is NOT a point of Vrana's asymptotic spectrum `Δ(G,≤)`**: it is not monotone under co-homomorphisms. Gate v6 exposes this explicitly: `Cbar7 ≤ C5` in the co-homomorphism order, but `φ_1(Cbar7) = 11.987918415 > φ_1(C5) = 7.472135955` (and the same inequality holds on the whole p-grid). This is exactly why Vrana's monotonicity axiom cannot be dropped. The family is an instance of the Bucket 4/13 operator-norm/Schatten family and is killed by Gate 3 (and, under v6, by `gate0.monotonicity.Cbar7_le_C5`).

## What is numerical / computer-assisted

- Primal Lovász-θ SDPs (CLARABEL): θ(C5)=2.2360679793, θ(C7)=3.3176672104, θ(Cbar7)=2.1099162676, matching √5, 7cos(π/7)/(1+cos(π/7)) and 1+sec(π/7) to ~3e-9; product θ(C7)θ(Cbar7)=7.0000000177.
- Schatten values at p=1: φ_1(C5)=7.472135955, φ_1(C7)=10.207750943, φ_1(Cbar7)=11.987918415. On the grid p∈{1,1.05,1.1,1.2,1.5,2,3,4,6}, φ_p(C7) is minimized at p=1 and equals 10.207750943 (≈ 3.08×θ(C7)); φ_p(Cbar7) is minimized at p=1 at 11.987918415.
- Shared-gate result for `POD1C-SCHATTEN-P1` under the final **Gate v6** (`2026-12-20-v6`): `passed: false`, failed checks `gate0.monotonicity.Cbar7_le_C5` (φ(Cbar7)=11.987918 > φ(C5)=7.472136, violating Cbar7≤C5) and `gate3.C7_below_vartheta` (observed value 10.207750943, θ=3.3176672074, margin −6.890083736). All other 36/38 checks pass. Failure exit code 2; gate log retained. (The v6 monotonicity failure is a genuine mathematical obstruction: φ_p is not in Δ(G,≤), only a multiplicative α-upper bound.)
- Vrana wedge LP (minimal single-copy constraints: Cbar7≤C5≤C7, complement product ≥7, φ(C5)≥√5, record-code lower bounds 108^{1/4},367^{1/5},1109^{1/6},3686^{1/7}, and known upper points): feasible with min φ(C7)=3.257865967 (corner φ(C5)=2.5, φ(Cbar7)=7/3). The finite poset constraints alone do **not** exclude a point with φ(C7)<θ(C7). At φ(C7)=3.29 the squeeze is φ(Cbar7)∈[2.12766, 2.33333].
- Curvature jumps under θ at the P6→uniform step: C7 +0.1452067 bits, Cbar7 +0.0771857 bits, sum 0.2223924 = log2(7/6) (float agreement 3e-16).

## What is killed

1. **Schatten-p family (p≥1)** as a sub-θ route: killed by Gate 3 (C7 value 10.20775 > 3.317667). Limiting p→0 or p<1 is Bucket 23 (nonconvex Schatten quasi-norm, locked ≥3.5 by Weyl + minrank).
2. **Naive flat-vs-contracting interpolation** `φ_t = θ^{1−t} χ̄_f^t` (a valid product of spectral points): `d/dt log φ_t(C7)|_{t=0} = log(3.5/θ(C7)) = 0.0534 > 0`, so every t>0 raises φ(C7) above θ(C7); d/dt log φ_t(Cbar7)|_0 = 0.1008 > 0 as well. The "contraction" direction toward the fractional clique cover fails the gate immediately (at t=0.01, φ(C7)=3.319443>θ).
3. **The claimed Nov 2026 "flat-vs-contracting spectral-point dichotomy"**: corrected by `p1c-w1`'s primary-source audit. The verbatim dichotomy IS in the **Anthropic** `VP != VNP` paper (`agents/p1c-w1/sources/anthropic/paper.txt` §2.1 Def 2.1 / Thm 2.2, App D Def D.1 / Thm D.2); it is absent from OpenAI's `VP-and-VNP-are-different-November-23-2026/build/Paper.tex` (0 occurrences of "flat"/"contracting"). It is a dichotomy on **tensor spectral points** on the party set `Mat_μ(F₂)` (flat hypothesis: Euclidean configurations are prices; contracting hypothesis: `D(μ) ≤ s D(1)` with `s²<μ` for every price), not on Vrana's graph spectral points on `C7/Cbar7`. OpenAI's companion Euclid preprint proves existence of Euclidean **spectral flats** over every field (`thm:flats`, `thm:main`) and uses a largest-flat → port-compression contradiction. Primary-source forensic audit is in `p1c-w1`.

## Gate-loophole warning (independently verified here)

`p1c-w2` found and this script independently re-verifies a **literal-gate loophole**:

`Ψ_{p,q}(G) = ( ||I+A_G||_{S_p} / ||I+A_G||_{S_q} )^{pq/(q−p)}` at `(p,q)=(1.0708, 200)` gives
`Kbar_2/3/4 = 2/3/4` (to 1e-15), `C5 = 2.4123211`, `C7 = 3.3039747`, `Cbar7 = 2.2826763`, `C5_sq = 5.8192932`, `C7_sq = 10.9162491`, `C7×Cbar7 = 7.5419048`.

Under the original gate v1 it passed all checks. Under **Gate v4/v5** the new α anchors close the loophole: `Ψ(P3)=1.544187 < 2`, `Ψ(C4)=1.931966 < 2`, `Ψ(P6)=2.809891 < 3` (all three fail); `C9=4.084754 ≥ 4` and `Pet=4.320506 ≥ 4` pass. The candidate manifest was retained and its stale gate result superseded: the v4/v5 gate now rejects it (`gate0.known_lower_bound.P3`, `.C4`, `.P6` fail), which is the correct outcome. This is a clean example of the gate hardening loop working.

Under the original v1 gate the family passed **every literal Species-2 verifier check**: Gate 1 (normalization + strong-product submultiplicativity, exact by Kronecker multiplicativity of Schatten norms), Gate 2 (`C5 ≥ √5`), Gate 3 (`C7 < ϑ(C7)` with margin +0.0136925, `Cbar7 > 1+sec(π/7)`), and complement duality (`7.5419 ≥ 7`).

**But it is NOT a Vrana spectral point and NOT an upper bound on Θ.** For the induced/direct-sum graph `K₂ ⊔ K₁` (3 vertices, α=2) one gets `Ψ = 1.4791519 < 2`; for `K₃ ⊔ K₁` (α=3), `Ψ = 1.3102832 < 3`. So the omitted axiom is exactly monotonicity/`φ ≥ α` on graphs outside the nine gate graphs. Any passing gate result for this family is a **gate-loophole kill**, not a survivor; the shared verifier does not test `φ(G) ≥ α(G)` on `K₂ ⊔ K₁`. This is the most important negative result of the subteam and must go to Pod 6 / the root.

## Falsifier

Sum of |eigenvalues| of `I + A_{C7}`: eigenvalues `3, 2.2469796 (×2), 0.5549581 (×2), −0.8019377 (×2)` → `3 + 2(2.2469796+0.5549581+0.8019377) = 10.207750943 > θ(C7) = 3.3176672074`. Any claim that this family beats θ is falsified by this one-line computation.

## Status vocabulary

- Proposition (Schatten-p spectral points): proved (written proof).
- Gate result, SDP values, LP: computer-assisted numerical / exact-arithmetic check (floats; SDP tolerances ~1e-8).
- Schatten-p candidate and interpolation: killed (retained).
