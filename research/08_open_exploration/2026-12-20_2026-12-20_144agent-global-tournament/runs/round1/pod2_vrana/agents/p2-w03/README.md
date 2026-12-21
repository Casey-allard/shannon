# p2-w03 — `antiblocking_cuts` (Pod 2, pod2_vrana)

**Assignment:** start from the anti-blocking cone and search for graph-dependent multiplicative
cuts shrinking it asymmetrically so the uniform radius `c(G)` (max `c` with `c·1 ∈ C(G)`,
`φ(G)=1/c` on vertex-transitive graphs) moves from `(c(C7),c(Cbar7))=(1/3,1/2)` into the target
window `c(C7)∈(1/θ(C7)=0.3014166092, 0.306858]`, `c(Cbar7)∈(0.4655, 0.4739524582)`.

## Bottom line

- **Two cut families pass the full shared v5 gate (14 keys)** with safe margins and land in the
  target window: `P2-W03-THETA-GEOM-CAP` (λ=0.0395267644) and `P2-W03-CLIQUE-OH-CUTS` (λ=0.02).
- **Neither is a genuine survivor.** Both fail Vrana's co-homomorphism contravariance axiom (C3/P4)
  on the smallest co-hom relation `K2 ≤ Cbar7`: `a=e_0 ∈ C(Cbar7)` pulls back to `(1,1) ∉ C(K2)`.
  `P2-W03-THETA-GEOM-CAP` additionally fails tensor closure (C2) on `C5 ⊠ C5` with an explicit
  vertex product of weight `10−4√5 = 1.055728... > 1`.
- **The premise that `STAB(G)°` is tensor-closed is false.** `b=c=1/2·1_5 ∈ STAB(C5)°` but
  `b⊗c=1/4·1_25 ∉ STAB(C5⊠C5)°` because an independent 5-set of `C5⊠C5` has weight `5/4>1`
  (also `1/3·1_7 ∈ STAB(C7)°` gives weight `10/9>1` on an independent 10-set of `C7^2`).
  `P2-W03-BASE-STAB` records this zero-cut control.
- **Obstruction theorem (written proof):** validity `C(G)⊆STAB(G)°` plus tensor closure
  `C(G)⊗C(H)⊆C(G⊠H)` imply `c(G)^n ≤ 1/α(G^n)` for every `n`, hence
  `φ(G)=1/c(G) ≥ Θ(G)`. A genuine tensor-closed valid family in the target window
  (`c(C7)>1/θ(C7)`) would prove `Θ(C7)<θ(C7)`. So every finite-gate pass must either be a real
  breakthrough or fail a global axiom; here both gate-passers fail one explicitly.

No certified corridor movement was produced. No Θ(C7) bound is claimed.

## Files

- `script.py` — self-contained reproducible research script (exact values, gate v5 mirror,
  λ-window, closure/contravariance witnesses, co-hom poset).
- `output.json` — exact captured `script.py` stdout.
- `submission.json` — machine-readable worker submission.
- `candidates/<ID>/` — five candidates, each with `manifest.json`, self-contained `evaluate.py`
  (emits all 14 v5 keys), captured `output.json`, and `gate_result.json` produced by the shared
  `checks/verify_candidate.py` (GATE_VERSION `2026-12-20-v5`).
- `work/` — prototype/exploration scripts kept for provenance (not required by the gate).

## Shared gate v5 results (all candidates emit 14 keys)

| Candidate | C5 | C7 | Cbar7 | C9 | Pet | v5 gate | failed checks |
|---|---:|---:|---:|---:|---:|---|---|
| `P2-W03-BASE-STAB` | 2 | 3 | 2 | 4 | 4 | **FAIL** | gate0 C7; submult C5_sq,C7_sq,C7×Cbar7; gate2 C5; gate3 Cbar7; complement duality |
| `P2-W03-THETA-CORNER` | √5 | θ7=3.3176672074 | 2.1099162642 | 4.3600895814 | 4 | **FAIL** | gate3.C7_below_vartheta, gate3.Cbar7_above_vartheta (exact equality) |
| `P2-W03-FRAC-CLIQUE` | 2.5 | 3.5 | 7/3 | 4.5 | 5 | **FAIL** | gate3.C7_below_vartheta only |
| `P2-W03-THETA-GEOM-CAP` | √5 | **3.258840754685** | **2.148003086661** | 4.2331061802 | 4 | **PASS (v5)** | none (killed globally, below) |
| `P2-W03-CLIQUE-OH-CUTS` | √5 | **3.287770301321** | **2.129102509743** | 4.2953686786 | 4 | **PASS (v5)** | none (killed globally, below) |

All five also have `Kbar_2=2,Kbar_3=3,Kbar_4=4,P3=2,C4=2,P6=3,C5_sq=5`; `C7_sq` and
`C7_x_Cbar7` are `10,7` (BASE), `θ7²=11.0069156990,7` (THETA-CORNER), `12.25,8.1666666667`
(FRAC-CLIQUE), `10.6200430644,7` (THETA-GEOM-CAP), `10.8094335542,7` (CLIQUE-OH-CUTS).
Gate runtimes 3–7 s (limit 60 s). `gate_result.json` files are v5.

## Candidate definitions and numerical/exact results

1. **`P2-W03-BASE-STAB`** — zero-cut control `C(G)=STAB(G)°`, `φ=α`:
   `(Kbar2,3,4;P3,C4,P6,C9,Pet;C5,C7,Cbar7;C5²,C7²,C7×Cbar7)`
   `= (2,3,4; 2,2,3,4,4; 2,3,2; 5,10,7)`. Fails 7 v5 checks.
   *Smallest tensor-closure witness:* `C5⊠C5`, `b=c=0.5·1_5`, independent 5-set
   `[(0,0),(1,2),(2,4),(3,1),(4,3)]` (flat indices `0,7,14,16,23`), weight `5/4=1.25>1`.

2. **`P2-W03-THETA-CORNER`** — Lovász theta corner `C(G)=TH(G)°`, `φ=θ` with exact values
   `θ(C5)=√5`, `θ(C7)=θ7=7cos(π/7)/(1+cos(π/7))`, `θ(Cbar7)=7/θ7=2.1099162642`,
   `θ(C9)=9cos(π/9)/(1+cos(π/9))=4.3600895814`, `θ(Pet)=4`, products `5,θ7²,7`.
   Fails exactly the two strict gate3 inequalities by equality (+1e-9 required margin).
   Calibration boundary only; tensor-closed but cannot give a strict separation.

3. **`P2-W03-FRAC-CLIQUE`** — fractional clique cover point `φ=chi_bar_f` (known symmetric
   above-theta spectral point): `(2,2,3,4.5,5; 2.5,3.5,7/3; 6.25,12.25,49/6)`.
   Fails only `gate3.C7_below_vartheta` (`3.5 > θ7`).

4. **`P2-W03-THETA-GEOM-CAP`** — θ-geometric uniform cut at `λ=0.0395267644`:
   `φ_λ(G)=max(α(G), θ(G)^{1−2λ} n(G)^λ)`,
   `C(G)=STAB(G)° ∩ {Σ_v b_v ≤ n(G)/φ_λ(G)}`.
   Values: C7 `3.258840754685` (margin to θ7 `0.0588264527`), Cbar7 `2.148003086661`
   (margin to 1+sec(π/7) `0.0380868225`), product `7.0`, C9 `4.2331061802`, Pet `4`.
   Uniform radii: `c(C7)=0.3068575838 ∈ (0.3014166092, 0.306858]`,
   `c(Cbar7)=0.4655486792 ∈ (0.4655, 0.4739524582)` — inside the target window.
   **Gate v5 passes all 14-key checks.** *Global kill:* on `C5⊠C5`, the exact vector
   `v=(3−√5, 3−√5, √5−2, √5−2, √5−2)` lies in `C(C5)` (STAB° pair sums ≤1, sum `=√5`),
   but `v⊗v` has weight `10−4√5 = 1.0557280900008412 > 1` on the independent 5-set above.
   Hence `C(C5)⊗C(C5) ⊄ C(C5⊠C5)`. *Also* fails contravariance at `K2 ≤ Cbar7`.

5. **`P2-W03-CLIQUE-OH-CUTS`** — orbit-invariant clique + induced odd-hole linear cuts at
   `λ=0.02`: `r(G)=1/max(α(G),θ(G)^{1−2λ}n(G)^λ)`,
   `C(G)=STAB(G)° ∩ {Σ_{v∈K} b_v ≤ |K| r(G) ∀ maximal cliques K}
   ∩ {Σ_{v∈H} b_v ≤ |H| r(G) ∀ induced odd holes H (length≥5)}`.
   Values: C7 `3.287770301321` (θ7 margin `0.0298969061`), Cbar7 `2.129102509743`
   (margin `0.0191862456`), product `7.0`, C9 `4.2953686786`, Pet `4`.
   Uniform radii: `c(C7)=0.3041575014`, `c(Cbar7)=0.4696814716`, both in window.
   **Gate v5 passes all 14-key checks.** Tensor closure on `C5⊠C5` was checked exactly over
   all 62 vertices of `C(C5)` and all 10 independent 5-sets: maximum product weight
   `0.9999999999999999` (`≤1`, no violation). *Global kill:* co-hom contravariance fails
   already on the two-vertex graph `K2 ≤ Cbar7` via the constant co-homomorphism
   `bar K2 (empty on 2) → bar Cbar7 = C7`: `a=e_0 ∈ C(Cbar7)` is feasible (edge sums ≤1,
   clique sums 1≤3r(Cbar7), odd-hole sums 1≤|H|r, uniform cap 1≤7/φ(Cbar7)), but its pullback
   `(1,1)` on `K2` violates the uniform cap `Σ≤2/φ_λ(K2)=1.9724654090` (and the K2-clique cut).

## Exact λ window (theta-geometric family)

`φ_λ(C7)=θ7^{1−2λ}7^λ` is strictly decreasing in λ. Gate v5 passes (`φ_λ(C7) ≥` certified Lean
lower bound `3.258840066218353`, strict margin 1e-9) exactly for
`λ ∈ [6.66×10⁻¹⁰, 0.0395272311586]`. At λ=0.02: `c(C7)=0.3041575014`,
`c(Cbar7)=0.4696814716`; at λ=0.0395267644: `c(C7)=0.3068575838`,
`c(Cbar7)=0.4655486792`; at λ_max: `φ(C7)=3.258840066218353`.
C5 is λ-invariant (`φ=√5`); C5², C7², C7×Cbar7 saturate submultiplicativity at all λ.

## Co-homomorphism poset and contravariance

`script.py` computes the relation `T ≤ H ⇔ ∃ hom(bar T → bar H)` on
`{K2,P6,C5,C7,Cbar7,C9,Pet}` (20 ordered pairs, stored in `output.json`). Under this direction
`f(T)≤f(H)` is the Vrana (P4) consequence. The smallest violation is `K2 ≤ Cbar7` above; the
prototype `work/proto_contra.py` additionally finds violations on `P6 ≤ C7`, `C5 ≤ C7`,
`C7 ≤ C9`, `C7 ≤ Pet`, etc.

## Prior-art search / novelty

`rg` over `research/` located the pyramid-cap reduction only in
`research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` §5 Target (b)
(`exp104`–`exp105b` lines 109–114; no standalone exp104/105 source found). Read
`research/08_open_exploration/2026-12-20_2026-12-20_curvature-asymmetry/README.md` and notes:
the reflection-mixture point `F_t` is the same log-θ/complement interpolation as our θ-geometric
“cap” on vertex-transitive graphs; it was killed there by Gate-1 normalization at `Kbar_2` and
validity at `P6`. Here the same family is realized as an explicit cone cut capped by `α`; it
passes the finite 14-key gate but is killed by the stronger global closure witness on `C5⊠C5`
and by contravariance. Closest closed buckets: 1 (volume/clique cover), 3 (PSD/orthogonal
representation), 10 (non-self-dual matrix cones), 18/26 (optimal-face/2-point cuts).
The construction breaks the closed assumptions by using a graph-dependent nonlinear cap rather
than a fixed-level SDP, rank, entropy or finite-degree moment bound; it does not claim a
new proof of `Θ(C7)<θ7`.

Searches run: `STAB(G)^circ tensor closure strong product`, `anti-blocking cone cuts uniform
radius`, `minimal pyramid cap STAB(C7)^circ r0=1/Theta(C7)`, `theta geometric mean reflection
mixture spectral point`, `odd hole clique LP anti-blocking cut`, `C7 x Cbar7 tensor closure
counterexample`, `fractional clique cover multiplicativity`.

## What is proved vs numerical

- **Exact/computer-assisted exact:** all table values on the 14 gate graphs (closed-form θ,
  exact MILP α, exact LP fractional clique cover, rational/surd arithmetic); tensor-closure
  witnesses (weights 5/4, 10−4√5); contravariance witness (uniform-cap sums
  `2/φ_λ(K2)` vs 2); C5² vertex enumeration (62 vertices, exact feasibility checks with
  tolerance 1e-8); λ-window endpoints (floating bisection on an elementary monotone formula).
- **Numerical:** the shared gate runtime coordinates; LP/MILP solver tolerances; vertex
  enumeration rounding. No asymptotic Θ(C7) statement is claimed beyond the short written
  obstruction inequality `φ≥Θ` for any valid tensor-closed family.
- **Killed:** `BASE-STAB` (tensor closure, gate), `THETA-CORNER` (strict boundary),
  `FRAC-CLIQUE` (C7>theta), `THETA-GEOM-CAP` (tensor closure C5² + contravariance),
  `CLIQUE-OH-CUTS` (contravariance; no C5² closure violation found).
