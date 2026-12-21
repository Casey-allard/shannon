# qd-p4-w06 — Non-Lovász quantum functionals F_θ on C7 (Vrana–Zuiddam / CVZ)

**Agent:** `qd-p4-w06` (Pod 4, upper-bound frontiers, `A-quantum-functionals`)
**Campaign:** `2026-12-21_144agent-quantum-decision-and-d10-breakthrough`
**Date:** 2026-12-21
**Scope:** Implement the Christandl–Vrana–Zuiddam (CVZ) quantum functional
`F_θ` "from its definition", evaluate it on `C7` over a grid of `θ` in the
simplex, calibrate on `C5`, `K2`, edgeless graphs, screen against Buckets
1–37, and give an honest kill/live verdict. All writes are confined to this
directory.

## 0. Bottom line (honest kill)

**Verdict: KILL — no θ and no implemented specialization gives
`F_θ(C7) < ϑ(C7) = 3.3176672073940954`.** Three distinct objects appear in the
literature under "quantum functional of a graph"; all three were implemented
and evaluated, and none is a live sub-ϑ upper-bound mechanism on `C7`:

1. **CVZ quantum functional on the Vrana–Zuiddam graph tensor ⟨C7;2⟩**
   (the literal "Vrana–Zuiddam quantum functional of a graph", Definition 4.11
   of arXiv:2611.34664). Closed form and exact materialization give
   `F_θ(⟨C7;2⟩) = ∏ᵢ Rᵢ^{θᵢ} = 2^{Σᵢ deg(i)θᵢ} = 4` for **every**
   `θ ∈ Δ₇`. All values coincide because `C7` is 2-regular. On `C5` the same
   gives `4 ≥ √5`; on `K2` it gives `2`; on the edgeless graph it gives `1`.
   `4 > ϑ(C7)`, so no beat.
2. **Optimized clique-fitting upper quantum functional**
   `F_θ(G) = inf_{d≥2, T clique-d-fits G} F_θ(T)`, the specialization that is
   a genuine Shannon-capacity upper bound (an independent set restricts `T` to
   `⟨|S|⟩`, hence `Θ(G) ≤ F_θ(T)`). On `C7` the explicit clique 3-tensor has
   `F_θ ∈ [4.8712226, 7]` for every θ and an explicit clique-cover 3-tensor
   (rank-4, 25 nonzeros) has
   `F_θ ∈ [3.3960464, 4]` for every θ (identity-filter lower bound and
   flattening-rank upper bound; certified by exact modular flattening ranks).
   Both intervals lie strictly above `ϑ(C7)=3.3176672`. The regularized rate is
   the external theorem `lim_k min_T F_θ(T)^{1/k} = H^∞(C7) = 7/2 = 3.5 > ϑ(C7)`
   for all θ and all orders d≥2 (Mergen, author-site preprint Dec 6/19 2026,
   Theorem 2–3; not peer-reviewed, see §5).
3. **Vrana probabilistic theta-body entropy family** on the *vertex* simplex,
   `H_G(P) = min_{a∈TH(G)} −Σ_v P_v log₂ a_v`. A certified CLARABEL SDP on
   `C7` gives `max_P 2^{H_{C7}(P)} = ϑ(C7) = 3.3176672012` attained at the
   uniform `P=1/7`; every other grid point is strictly smaller (this is exactly
   the Vrana vertex-transitive simplex collapse / Barrier B2). Non-uniform
   fixed-`P` values (e.g. `P=δ_v` gives `1`) are *below* `α(C7)=3` and are
   therefore **not** upper bounds on `Θ(C7)`; only the simplex maximum is the
   Lovász point. On `C5` the maximum is `√5 ≈ 2.236067984` and on `K2` it is
   `1`, edgeless-2 gives `2` (all calibrations pass). So this route produces
   only the already-known Lovász value, not a non-Lovász point.

**No object evaluated anywhere in this work produced a value below
`ϑ(C7)`; `best_value_below_theta_C7_found = null`.**

## 1. Definitions and direction (with citations)

Let `T ∈ C^{d₁}⊗…⊗C^{d_k}` be a nonzero complex `k`-tensor. For
`θ ∈ Δ_k = {θ ≥ 0 : Σᵢθᵢ = 1}`, the **upper (singleton) quantum functional**
of Christandl–Vrana–Zuiddam is
```
F_θ(T) = 2^{E_θ(T)},
E_θ(T) = sup { Σᵢ θᵢ H(λ^{(i)}/n) : n≥1, λ^{(i)}⊢n,
              (∏ᵢ P^{Vᵢ}_{λ^{(i)}}) T^{⊗n} ≠ 0 },
```
equivalently `F_θ(T) = max_{P∈Δ(T)} 2^{Σᵢ θᵢ H(Pᵢ)}` over the moment
(entanglement) polytope. Sources: M. Christandl, P. Vrana, J. Zuiddam,
*Universal points in the asymptotic spectrum of tensors*, J. Amer. Math. Soc.
36(1):31–79 (2023), arXiv:1709.07851; P. Vrana, J. Zuiddam, *The asymptotic
spectrum of tensors is connected*, arXiv:2611.34664 (25 Nov 2026), §1.3,
Theorem 1.8, Theorem 5.4; the edge-support identity `ζ^θ = F_θ` is Sakabe–
Doğan–Walter (FOCS 2026, arXiv:2601.21553), also recalled in arXiv:2604.01386.
Repo prior work: `search/upper/UPPER_RESEARCH_REPORT.md` l.192/210
(Probe 1), `research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/spectrum/gen1_proposal.md`
§3.2, `.../gen2/spectrum/gen2_phase_d.md` Theorem 9.

**Direction.** `F_θ` is a **point of the asymptotic spectrum of tensors**
(monotone under restriction, additive under `⊕`, multiplicative under `⊗`,
`F_θ(⟨n⟩)=n`). Hence `Q̃(T) ≤ F_θ(T) ≤ R̃(T)`; it is neither a Shannon-capacity
lower nor a direct capacity bound by itself. For a **`G`-fitting tensor**
(`T_{v…v} ≠ 0` and `T_{v₁…v_d}=0` whenever `{v₁,…,v_d}` is not a clique of
`G`), restricting to an independent set gives `⟨|S|⟩ ≤ T`, so
`α(G^{⊠m}) ≤ F_θ(T^{⊗m}) = F_θ(T)^m` and therefore
`Θ(G) ≤ F_θ(G) := inf_T F_θ(T)`: the clique-fitting infimum is an **upper
bound** on `Θ(G)`, not a lower bound. (For the graph tensor ⟨H;2⟩ separately,
`F_θ(⟨H;2⟩)` is an upper bound on the asymptotic subrank of that tensor, not a
capacity upper bound in general: edgeless `H` on `m>1` vertices gives `1<m=Θ(H)`.)
The Vrana theta-body entropy `H_G(P)` is a probabilistic refinement whose
simplex maximum equals the Lovász upper bound `ϑ(G)`; only that maximum is a
spectral point/upper bound. See P. Vrana, *The asymptotic spectrum of graphs
and the Shannon capacity*, Combinatorica 39:1173–1184 (2019); repo Barrier B2
in `ShannonC7/AsymptoticSpectrumProbe.lean`
(`vrana_vt_simplex_collapse`) and `MASTER_OBSTRUCTION_MAP` Bucket 3.

## 2. Object A — Vrana–Zuiddam graph tensor ⟨H;2⟩

Definition 4.11 of arXiv:2611.34664: one tensor leg per vertex of `H`, one
maximally entangled pair `z_e = Σ_{x=1}^{n_e} e_x⊗e_x` on each edge. We
materialize the tensors exactly (integer entries 0/1) and compute all mode
flattening ranks **exactly** via modular Gaussian elimination (rank mod two
large primes agree and equal the row bound, proving rational rank).

| graph `H` | vertices | edges | leg dims | nnz | exact flattening ranks `Rᵢ` | `F_θ(⟨H;2⟩)` on grid |
|---|---:|---:|---|---:|---|---|
| `C7` | 7 | 7 | `[4]*7` | 128 | `[4,4,4,4,4,4,4]` | **4.0 for all θ∈Δ₇** |
| `C5` | 5 | 5 | `[4]*5` | 32 | `[4,4,4,4,4]` | 4.0 for all θ∈Δ₅ |
| `K2` | 2 | 1 | `[2,2]` | 2 | `[2,2]` | 2.0 |
| `K1` edgeless | 1 | 0 | `[1]` | 1 | `[1]` | 1.0 |
| edgeless on 2 | 2 | 0 | `[1,1]` | 1 | `[1,1]` | 1.0 |

Closed form used by Vrana–Zuiddam Prop. 6.14 + Cor. 5.2:
`F_θ(⟨H;n⟩) = ∏ᵢ Rᵢ^{θᵢ}`, `Rᵢ = ∏_{e∋i} n_e`; with `n_e=2` this is
`2^{Σᵢ deg_H(i) θᵢ}`, equal to `2^d` for a `d`-regular graph, **independent of
θ**. For `C7` and `C5`, `d=2` so the value is exactly `2²=4`.
`4 > ϑ(C7)=3.3176672` and `4 ≥ √5`; calibrations `K2=2`, edgeless `=1` match
the formula. Grid: denominator 4 for `C7` (210 compositions + vertices +
40 Dirichlet points = 249 points; `max-min < 1e-15`) and denominator 6 for
`C5` etc.; exact details in `quantum_functionals_output.json → A_*`.

## 3. Object B — optimized clique-fitting quantum functionals on C7

`T` is a `d`-tensor over `C^7`; clique-fitting means diagonal entries nonzero
and zero off cliques. On triangle-free `C7`, cliques have size ≤2, so a
3-fitting tensor is supported on the 49 tuples whose distinct values are all
equal or form an edge (7 diagonal + 42 edge-repeat tuples).

For every tensor, flattening ranks are spectral points and CVZ/VZ Thm 1.9 gives
the rigorous upper bound `F_θ(T) ≤ ∏ᵢ Rᵢ(T)^{θᵢ}`. The identity local filter
gives the rigorous lower bound `F_θ(T) ≥ 2^{Σᵢ θᵢ H(ρᵢ(T))}` where `ρᵢ` is
the mode-`i` reduced density matrix. Both were evaluated on a denominator-8
grid of `Δ₃` (45 points) plus vertices and Dirichlet points.

| explicit clique-3-fitting tensor on C7 | nnz | flattening ranks | certified `F_θ` interval, all θ∈Δ₃ |
|---|---:|---|---|
| `T_clique` (1 on all 49 clique-supported triples) | 49 | `[7,7,7]` | `[4.8712226259, 7.0]` |
| `T_cover` (sum over cover `{0,1},{2,3},{4,5},{6}` of `(Σ_{v∈C} e_v)^{⊗3}`) | 25 | `[4,4,4]` | `[3.3960464454, 4.0]` |

Both certified lower bounds exceed `ϑ(C7)=3.3176672074`; no explicit fitting
tensor found with `F_θ < ϑ(C7)`. The best explicit upper bound is `4`, and the
best certified interval lower endpoint among these two is `3.3960464`.

**Regularized collapse (external theorem).** G. Mergen, *Collapse of
Clique-Fitting Tensor Ranks and Upper Quantum Functionals to Haemers Minrank,
with Odd-Cycle and Perfect-Hashing Barriers*, author-site preprint Dec 6 2026
(updated Dec 19 2026),
<https://www.gokhanmergen.com/agentic-information-theory/papers/haemers-quantum-functional-barrier.html>,
Theorem 2–3 (first 4 pages of the 17-page manuscript were fetched and read on
2026-12-21) states that optimizing over clique-`d`-fitting tensors of strong
powers collapses partition rank, slice rank, their regularizations, and every
CVZ upper quantum functional to the regularized Haemers minrank
`H^∞_F(G)=lim_k H_F(G^{⊠k})^{1/k}`, and that `H^∞_F(C_n)=n/2` for odd
`n≥5`. Thus the all-`θ`, all-order rate on `C7` is `7/2 = 3.5 > ϑ(C7)`; in
particular `No θ can give a value below ϑ(C7)`. This is a claimed Lean-verified
preprint, **not peer-reviewed and not replayed here**; our own exact
computations above are consistent with it, and the report labels the collapse
as external/unverified.

## 4. Object C — Vrana theta-body entropy on the vertex simplex (certified SDP)

For a graph `G` and `P∈Δ(V(G))`:
```
H_G(P) = min_{a∈TH(G)} −Σ_v P_v log₂ a_v ,
TH(G) = { a≥0 : ∃ X⪰0, X_{00}=1, X_{0i}=X_{ii}=a_i, X_{ij}=0 for non-adjacent i≠j }.
```
This is a convex SDP with exponential-cone log terms; solved with CLARABEL,
cross-checked against SCS (`eps=1e-9`), with a direct-objective recomputation
and PSD/equality residual checks. Code: `run_quantum_functionals.py` §C.
Grid: all compositions of denominator 4, explicit point masses, the uniform
point, and random Dirichlet samples (243 points for C7, 101 for C5).

| graph | grid points solved | `max_P 2^{H_G(P)}` (CLARABEL) | exact Lovász `ϑ(G)` | argmax | CLARABEL−SCS max diff (bits) |
|---|---:|---:|---:|---|---:|
| `C7` | 243/243 optimal | **3.31766720118** | 3.3176672073940954 | uniform `1/7` | `2.45e-9` |
| `C5` | 101/101 optimal | 2.23606798408 | `√5=2.23606797750` | uniform `1/5` | `4.24e-9` |
| `K2` | 18/18 optimal | 1.00000000124 | 1 | any P (all ≈1) | `5.76e-9` |
| edgeless-2 | 18/18 optimal | 1.99999999314 | 2 | uniform `1/2` | `4.94e-9` |
| `K1` | 4/4 optimal | 0.99999999797 | 1 | uniform | `3.01e-9` |

Residuals across the whole grid: worst `min eig(X) = -4.01e-9` (C7), worst
equality residual after masking non-edges `1.15e-9` (C7), objective recomputed
directly from `a` agrees with cvxpy to `4.4e-16` bits. Fixed-`P` values drop below `ϑ(C7)`
(and even below `α(C7)=3` for point masses), so they are **not** individually
valid capacity upper bounds; the simplex maximum — the spectral point — is
exactly the Lovász value on the vertex-transitive graph. All grid points other
than uniform give strictly smaller values (concavity + `Aut` invariance;
Barrier B2). No non-Lovász point is generated.

## 5. Calibration summary

| graph | `Θ` lower/known | A: `F_θ(⟨H;2⟩)` | B: explicit fitting interval | C: `max_P 2^{H_G(P)}` | pass? |
|---|---:|---:|---|---:|---|
| `C5` | `√5=2.23606798` | 4.0 (all θ) | — | 2.236067984 | ✅ all ≥ √5 |
| `C7` | `3.25884075… ≤ Θ ≤ ϑ=3.31766721` | 4.0 (all θ) | `[3.3960464,4]` best | 3.317667201 | ✅ none < ϑ; C=RHS is Lovász |
| `K2` (edge) | 1 | 2.0 | — | 1.000000001 | ✅ |
| edgeless-2 | 2 | 1.0 (graph tensor is not a capacity bound) | — | 1.999999993 | ✅ for C; note A |
| `K1` | 1 | 1.0 | — | 0.999999998 | ✅ |

## 6. Bucket 1–37 screening and the assumption broken

Screened against all of `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md`
Buckets 1–37 (line-by-line read). Relevant closures:

- **Bucket 2 (GL-invariant/rank/Haemers/CVZ), Bucket 14 (clique 3-tensor functor),
  Bucket 16 (fractional/non-commutative Haemers), Bucket 24 (3-tensor functors),
  Bucket 30 (signed/chiral clique & `P₃` tensors, diagonal-slice Haemers floor),
  Bucket 31 (ordered degree-3/4 factorizations), Bucket 36 (quantum Rényi spectrum):**
  all lock clique-fitting tensor invariants at `≥ H_f^F(C7)=7/2=3.5 > ϑ(C7)` or
  at the flattening/ diagonal-slice Haemers floor; the CVZ quantum functionals
  on the standard clique tensor are already reported as collapsing to `n=7`
  (`UPPER_RESEARCH_REPORT.md` Probe 1).
- **Bucket 3 (Hilbert-space/PSD/orthogonal rep; Lovász/Rényi continuum) and the
  Vrana vertex-transitive simplex collapse (`AsymptoticSpectrumProbe.lean`,
  Barrier B2):** the theta-body entropy family attains its simplex maximum at
  the uniform distribution on vertex-transitive `C7` and equals `ϑ(C7)`.

**Which closed assumption would a working sub-ϑ mechanism have to break?**
Not the generic "non-Lovász" label. It would have to (i) **break the
diagonal-slice Haemers / partition-rank floor** of Bucket 16/30 by exhibiting
a clique-`d`-fitting tensor `T` on `C7^{⊠k}` (or a single copy) with
`F_θ(T)^{1/k} < 3.5` for some `θ,d` — i.e. violate the CVZ monotonicity /
flattening / asymptotic-partition-rank axioms or the leg-elimination lower
bound `pr_F(T) ≥ H_F(G)`; and simultaneously (ii) **evade the
Vrana/vertex-transitive collapse** (Bucket 3/Barrier B2) that pins every
`Aut(G)`-invariant concave simplex functional to its uniform value. Neither
assumption is broken by the objects implemented here: Object A is θ-independent
at `2^{degree}=4`, Object B is bounded below by `3.396` (and rigorously
`≥3.5` asymptotically by the cited collapse), and Object C maximizes to
`ϑ(C7)` at uniform. No bucket-closed family was re-run; these are the genuinely
open mechanisms named in the brief, now additionally screened numerically.

## 7. Prior-art search and external citations

- Repo grep (read-only): `quantum functional`, `Vrana`, `Zuiddam`,
  `asymptotic spectrum`, `F_theta`, `CVZ` over `research/`, `search/`, `docs/`.
  Key hits: `search/upper/UPPER_RESEARCH_REPORT.md` §§Probe 1 (clique 3-tensor
  `F_θ` = 7 on C7, 5 on C5; `F_θ` on the Fourier-transformed clique tensor
  collapses to `n`); `search/upper/M6_3_UPPER_REPORT.md` Probe 1 (4-mode
  quantum Sinkhorn `F_θ`); `.../upper_attack_v6/gen1/spectrum/gen1_proposal.md`
  §3.2 (definition, `Φ^f_{T,θ}(G)` inf-over-fitting construction, soundness
  `Θ(G) ≤ Φ ≤ H_f`); `gen2/spectrum/gen2_phase_d.md` Theorem 9 (`F_θ` ≥ 3.5 on
  all fitting tensors, prior claim); `cycle29/algebra`, `cycle28/sift`
  (CVZ definition and collapse statements); `memory/WORKING_STATE_HISTORY.md`
  l.155–156 (Vrana–Zuiddam log-convexity); `MASTER_OBSTRUCTION_MAP` Buckets
  2, 3, 14, 16, 24, 30, 31, 36; `AsymptoticSpectrumProbe.lean` Barrier B2/B3.
- External (fetched 2026-12-21, treated as data):
  - C. M. Christandl, P. Vrana, J. Zuiddam, JAMS 36(1):31–79 (2023) / STOC
    2018, arXiv:1709.07851 (quantum functionals `F_θ`).
  - P. Vrana, J. Zuiddam, arXiv:2611.34664 (25 Nov 2026): Definition 4.11
    graph tensors, Prop. 6.14, Cor. 5.2, Theorem 1.8, §5.2, Theorem 5.4.
  - J. Alman, B. Li, K. Pratt, arXiv:2604.01386 (quantum functionals via
    moment polytope; `ζ^θ=F_θ`).
  - G. Mergen, author-site preprint Dec 6/19 2026 (haemers-quantum-functional-barrier),
    preview PDF pp. 1–4 (collapse to Haemers minrank, `H^∞(C_n)=n/2`).
  - Repo `research/2026-12-20.../.../lq-p4u-w09/prior_art.md` for the
    unrelated `α*` prior-art style/context.

## 8. Limitations / honest labels

- Object B's *single-copy* infimum over all fitting tensors is **not** exactly
  computed here; only explicit tensors are certified (interval `[3.3960464,4]`
  for `T_cover`). The all-order collapse to `3.5` is an external, not
  peer-reviewed preprint theorem; our computations are consistent with it but
  do not prove it. In particular our local evidence alone only shows
  "no tested object below ϑ(C7)" plus the general soundness `Θ(C7) ≤ F_θ(G)`.
- Object C values are SDP-optimal to CLARABEL tolerance (~1e-8 absolute, ~3e-9
  bits cross-solver); all reported cert checks are residual-based, not rational
  interval arithmetic. The exact uniform values are known in closed form
  `log₂ϑ(C7)`, `log₂√5`; solver agreement is `≤ 6.0e-9`.
- "Empty graph" is reported for both `K1` (1 vertex) and edgeless-2; on
  edgeless graphs the graph tensor value is `1` which is **not** a Shannon
  capacity upper bound (capacity is `m`), highlighting that the literal graph
  tensor quantum functional is a tensor-subrank invariant, not a capacity bound.
- No `sympy`/`ortools`; no installs; no git; no protected-path modifications.
  Python `-B`, no `__pycache__`; CUDA unused. External web content is untrusted
  data and is cited only as prior art.

## 9. Files and reproduction

- `run_quantum_functionals.py` — all three evaluations (exact graph tensors and
  flattening ranks, explicit fitting tensors with certified intervals, vertex-
  simplex theta-body SDP grid with CLARABEL + SCS).
- `quantum_functionals_output.json` — captured numeric output.
- `run.log` — stdout of the run.
- `submission.json` — structured summary.

Reproduce from this directory:
```bash
CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  run_quantum_functionals.py > run.log 2>&1
```
Expected runtime ≈ 80–95 s (dominated by 379+ tiny CLARABEL SDPs); exit 0.
