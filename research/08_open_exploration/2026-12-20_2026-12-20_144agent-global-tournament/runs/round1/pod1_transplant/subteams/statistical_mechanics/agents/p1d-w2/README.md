# p1d-w2 — Statistical mechanics / cluster expansions against Θ(C7)

**Agent:** `p1d-w2` (worker, Pod 1d statistical mechanics / cluster expansions)
**Directory (only writes):** `research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/statistical_mechanics/agents/p1d-w2/`
**Date:** 2026-12-20 (Round 1)
**Status:** `killed` (no candidate, no gate run). The exact computation is `computer-assisted (exact arithmetic)`.

## 0. One-screen verdict

I extracted the concrete global-in-`d` proof operations from statistical mechanics / cluster expansions, named for each the closed Bucket 1–28 assumption it hits, and ran an exact deterministic computation on `C7^d` for `d = 1,2,3`. **No operation produces a genuine asymmetric spectral point in Vrana's Δ(G,≤), and none produces an all-`d` upper bound below `vartheta(C7) = 3.3176672073940954`. No candidate is proposed; no gate run is claimed.** The exact data sharpen the obstruction record:

- `Z(C7^d; z)` is 100% real-negative-rooted for `d = 1,2,3` (exact Sturm, simple roots; degree `3,10,33`).
- The Mayer/Taylor radius collapses: `R_d = min|root| = 0.2630237709, 0.0731503247888, 0.0212083230383`; equivalently `1/R_d^{1/d} = 3.80194, 3.69736, 3.61269`. Exact Eneström–Kakeya ratios are `1/7^d` for all `d = 1,2,3`; any E–K zero-free disk has radius `≤ 7^{-d}` for every `d`.
- Root gaps: `d=2` has `9` gas roots + `1` satellite (`gap ratio 44.7066`); `d=3` has `27` gas + `3` mid-satellite (`gap 6.14482`) + `3` ultra-satellite (`gap 4.70559`; internal `6.94444` split `1+2`). The satellites carry the supermultiplicative surplus `α_d − 3^d = 0,1,6`.
- Exact multiplicative Mayer coefficients: `c1=7^d`, `c2=−21^d/2`, `c3=(3·63^d−49^d)/6`, and the `m=4` closed form was derived by enumerating all 38 connected labelled graphs on 4 vertices and verified exactly against `[z^4] log Z_d` at `d=1,2,3`.
- The Newton/real-rootedness degree test is **vacuous for every integer `A ≥ α_d`**, not merely on a finite range: exact rational thresholds give `A_min = 3, 10, 33` for `d=1,2,3`, so every `A ≥ α_d` passes (0 finite checks needed).
- `α_d = 3,10,33`; `α_d^{1/d} = 3, 3.16227766, 3.20753433`; `(ln Z_d(1))^{1/d} = 3.36730, 3.79494, 3.83032`. Proved (written, all `d`): `(ln Z_d(λ))^{1/d} → Θ(C7)` and `(ln Z_d(λ)/ln λ)^{1/d} → Θ(C7)` for every fixed `λ>0` (`λ>1`); hence the annealed hard-core bound is asymptotically exact in the `d`-th-root exponent and cannot certify `Θ(C7) < vartheta(C7)` without proving the open theorem. `(1/d) ln Z_d(λ) → +∞` (F19-C1), so no finite-activity Gibbs pressure per dimension exists.

## 1. Prior art read and queries run (diagnostic only)

Mandatory first reads (read tool): `COMMON_BRIEF.md`, `research/01_spectral_and_upper_atlas/MASTER_OBSTRUCTION_MAP_2026-12-20.md` (Buckets 1–28), campaign `README.md`, `checks/README.md`.

Targeted prior-art reads (line ranges only):
- `research/05_exact_theta_stages/stage38_full_frontier_attack/phase0_blackboard/00_HISTORY_CHECK_STAGE38.md` L106–139 (Door 7).
- `research/02_discovery_stages/stage11/seminar/pos1_e1.md` L20–61 (O1 Dobrushin/Kotecký–Preiss, O2 Lee–Yang pinching, O3 Pirogov–Sinai, O4 reflection positivity, O5 Hubbard–Stratonovich).
- `research/06_socratic_steps/socratic_step22_grand_blackboard/PROBLEM_ANATOMY_PHYSICS.md` L78–101 (hard-core thermodynamics dictionary `I_1,I_2,I_3`; physics row for Mayer/cluster/Pirogov–Sinai and Bethe/Guerra).
- `research/07_mechanism_campaigns/c7_grand_blackboard_2026_12_17/WAVE1/W1_STAT.md` L245–292 (W1-STAT-03 Newton/Lee–Yang degree test; assumption ledger).
- `research/07_mechanism_campaigns/operation_c7_crash/phase0/fresh-eyes-generalist/PHASE_A_DIVERGENCE.md` L60–74 (FE-5 hard-core pressure).
- `research/01_spectral_and_upper_atlas/c7_frontier_v2/seminar2/field_fluid_pos1.md` L39–78 (exact all-`d` free-energy identity, exact Lee–Yang roots of odd cycles, exact multiplicative Mayer expansion, 2-line low-fugacity kill).
- `research/08_open_exploration/2026-12-18_pan-math-synthesis/wave1/LEDGER.md` L437–464 (F19-C1 pressure divergence, F19-C2 stationary-source collapse).
- `research/05_exact_theta_stages/stage37_first_principles_reset/new_processes/02_OPENAI_WHOLE_CUBE_AND_PHASE_SHIFT.md` L195–238 (Law LY-2 satellite bands; Theorem LY-Blindness).
- `research/01_spectral_and_upper_atlas/c7_new_math/cycle29/packing/cycle29_packing.md` L12–24, 78–79 (high-fugacity Pirogov–Sinai radius collapse 59×; exterior-sector failure of G1/G3).
- `research/02_discovery_stages/stage17/round1/quasicrystal_r1.md` L40–80 (Bethe/Dobrushin/Mayer convergence scale `(7/4)^d`; Kesten–Stigum).

Archive searches (via the prescribed ssh command; each returned 8 diagnostic hits unless noted):
`"cluster expansion"`, `"Mayer"`, `"polymer"`, `"Dobrushin"`, `"Lee-Yang"`, `"hard-core pressure"`, `"Shearer"`, `"Kotecky"`, `"Pirogov-Sinai"`, `"Ursell"`, `"LY-Blindness"`, `"Heilmann"`, `"reflection positivity"`, `"Dobrushin-Shlosman"` (0 hits), `"Mayer cumulant"`, `"polymer gas"`.
No other pod's outputs were read.

## 2. Inventory: global-in-`d` statistical-mechanics proof operations

Legend: “closed bucket” = the MASTER_OBSTRUCTION_MAP entry whose closed assumption the operation hits. "Vrana point?" asks whether the operation can yield a valid multiplicative (strong-product submultiplicative), co-homomorphism-monotone `φ` with `φ(C5)≥√5`, `φ(C7)<vartheta`, `φ(Cbar7)>2.109916`.

| # | Operation (global in all `d` coordinates?) | What it actually yields (exact / prior) | Closed bucket + exact assumption hit | Vrana asymmetric point? / gate fate |
|---|---|---|---|---|
| S1 | **Exact multiplicative Mayer / cluster expansion.** Yes: `hom_clos(F→G⊠H)=hom_clos(F→G)hom_clos(F→H)`, so for all `d`, `c_m(d)=[z^m]log Z_d(z)=(1/m!)Σ_{F conn. on [m]}(−1)^{|E(F)|} hom_clos(F→C7)^d`. | Our exact forms `m=1..4`; radius `R_d=min|root|`; low-fugacity truncations see only the gas band, not the satellites (LY-Blindness). | **Bucket 28** (Lee–Yang zeros/real-rootedness) + **Bucket 7** (entropic: `3^d−1` coordination, sub-extensive density); also pan-math **F19-C1** (no extensive pressure). | No. Finite-`m` truncations cannot upper-bound the degree (adding `ε z^D` changes no `c_m`, `m<D`); the only natural limit `(ln Z_d)^{1/d}` is `Θ(C7)` itself (tautological, Gate 3 circular). **Kill.** |
| S2 | **Polymer-gas convergence** (Kotecký–Preiss, Fernández–Procacci, cluster-expansion convergence). Yes, an all-`d` criterion. | On `C7^d`, Δ=3^d−1; KP needs `|λ|≲e^{-1}3^{-d}`. FP replaces this by the neighbourhood independence polynomial; `N[0]` contains the `2^d`-claw `{-1,+1}^d`, giving `|λ|=O(2^{-d})`. Dilute phase density `~(7/3)^d`. | **Bucket 7** (entropic/tree-locality); Shearer tree entropy also **Bucket 1** (nonnegative packing/clique cover). | No. The convergent region is the dilute paramagnet; pressure there is controlled by the tree/Bethe value `(7/3)^d < Θ`, an invalid underestimate, not an upper bound. **Kill.** |
| S3 | **Dobrushin uniqueness.** Yes: `Σ_v C_uv = (3^d−1)λ/(1+λ) < 1 ⇔ λ < 1/(3^d−2)`. | Uniqueness, analyticity, no phase transition; equilibrium density `~(7/3)^d`. | **Bucket 7** (exponential influence/tree-locality; same `(7/3)^d` wall as quasicrystal_r1 §1.1). | No. Strict uniqueness regime cannot reach the high-fugacity crystal; gives no strict bound below `Θ`. **Kill.** |
| S4 | **Dobrushin–Shlosman complete analyticity / mixing.** Dependencies only on distance-`r` balls (global in coordinates but not in `d`). | Would imply exponential decay and uniqueness; strictly stronger hypothesis than Dobrushin-type mixing. Archive search: **0 hits**. | **Bucket 7** (tree-locality/exponential degree; any finite-radius ball already has `3^r` internal degree). | No; same or smaller regime as S3. **Kill.** |
| S5 | **Lee–Yang / Fisher zero-free regions.** All-`d` real-rootedness is *not* known; exact real-negative roots verified here for `d=1,2,3`. | Exact `R_d` values; all roots simple; bands `3; 9+1; 27+3+3`. E–K zero-free radius `≤7^{-d}` (all `d`); if real-rooted, `R_d≤3^{-d}`. | **Bucket 28** (Lee–Yang zeros / real-rootedness; Turán gives lower bounds only) + **Bucket 7** (low-fugacity blindness). | No. Real-rootedness/Newton gives only **lower** bounds on `α`; the Newton degree test excludes **no** `A≥α_d` (proved for all `A` at `d=1,2,3`). Satellites live at high fugacity. **Kill.** |
| S6 | **Heilmann–Lieb / claw-free real-rootedness.** `C7` is claw-free; `C7^d` is **not** for `d≥2` (`{-1,+1}^d` is a `2^d`-claw at `0`). | Explains why the d=1 theorem does not propagate; real-rootedness at d=2,3 is an exact finite-`d` fact, not a theorem family. | **Bucket 28** (real-rootedness family; W1-STAT-03). | No; even if real-rootedness held for all `d`, only lower bounds follow. **Kill.** |
| S7 | **Hard-core pressure / free energy / annealed first-moment bound.** Yes. | `p(λ)=lim (1/d) ln Z_d(λ)=+∞` for every fixed `λ>0` (F19-C1). The finite quantity `(ln Z_d(λ))^{1/d} → Θ(C7)`; `(ln Z_d(λ)/ln λ)^{1/d} → Θ(C7)` for `λ>1`; `inf_{λ>0} ln Z_d(λ)/ln λ = α_d` (attained as `λ→∞`). | **Bucket 7** (entropic/extensivity) + **F19-C1**; closest map target is §5 Target (a) / Bucket 17–18 Fourier sectors only as a non-convex missing theorem. | No. `α_d^{1/d}` underestimates `Θ` and fails C5 (`2<√5`); annealed finite-`d` values can dip below `θ` (e.g. `d=3, λ=1000: 3.29817`) but the sequence limit is `Θ` itself. **Kill.** |
| S8 | **Reflection positivity / transfer-matrix trace.** Global in all coordinates via `Z_d=Tr(W_{d-1}^7)`. | Single-edge reflection form `C=[[1,1],[1,0]]` has `det C=−1` (indefinite); bipartite modes `μ_±≈±λ^{α_{d-1}/2}` cancel in the odd 7th power at leading order; collapses to `3.5·α_{d-1}`. | **Bucket 3** (Hilbert-space / PSD relaxation) + **Bucket 7** (sign cancellation). | No; positivity discards the odd-cycle cancellation and lands on `QSTAB`/symmetric points (`≥3.5`). **Kill.** |
| S9 | **Pirogov–Sinai high-fugacity contours.** All-`d` construction fails. | High-fugacity zero-free radius `R_u` collapses `0.753020 (C7) → 0.012766 (C7^2)` (`59×`, cycle29 P29.1a); no periodic ground state (NonPerron cubic third root `−11.591794`, conjugate `r_2≈2.24698`); phason zero-energy walls; void percolation. | **Bucket 28** (Lee–Yang/zero-free radius) + **Bucket 7** (entropic/tree-locality); cycle29 `Thm P29.1`; pos1_e1 O3. | No. **Kill.** |
| S10 | **Replica / cavity: RS Bethe–Kikuchi, 1-body Guerra, 1RSB/Guerra–Toninelli–AS2 interpolation.** | RS Bethe/Kikuchi collapses to `1.75^d` (`(7/3)^d=2.333^d` as entropy scale); 1-body Guerra collapses to `vartheta` (symmetric) or needs `K_-≼K̃`; 1RSB annealed–quenched gap is exponential; no rigorous all-`d` interpolation constructed. | **Bucket 7** (tree-locality) + **Bucket 9** (Fourier/hypercontractivity saddle) + Bucket 3 (PSD/Guerra equilibrium); PHYSICS anatomy §3 row “Guerra–Toninelli … definite sign fails”. | No. Bethe is an underestimate (fails validity, C5); Guerra is `≥ϑ` symmetric. **Kill.** (Only genuinely open sub-route: high-fugacity non-convex chirally asymmetric two-replica/1RSB — Door 7, map’s unexecuted door.) |
| S11 | **Shearer entropy / nonnegative clique-cover / fractional clique cover.** All-`d` valid submultiplicative bound. | `φ(G)=|V|/2` type bound; `φ(C7)=3.5`, `φ(Cbar7)=3.5`, `φ(C5)=2.5`. | **Bucket 1** (nonnegative packing/fractional clique cover) + **Bucket 7** (Shearer entropy). | No asymmetric point. Passes C5 and submultiplicativity but **fails Gate 3** (`3.5 > vartheta(C7)`). **Kill.** |
| S12 | **Ursell / free-cumulant positivity.** Exact finite-`d`; multiplicative `p1,p2`. | `p1,p2` multiplicative; `kappa_4(C5^2)=−25/16<0`; `p3/p4` positivity route refuted (W1-OPALG-03). | **Bucket 3** (PSD positivity) + **Bucket 28** (independence-polynomial roots). | No; positivity fails exactly. **Kill.** |
| S13 | **Regular-graph Viennot `P_4` (Stage 18, Lean-certified submultiplicative).** All regular graphs incl. `C7^d`. | Gives a submultiplicative matching/independence invariant; no computation of it below `θ` on `C7` exists; only lower-bound/Turán-type control. | **Bucket 7/28** (independence-polynomial roots). | No verified asymmetric point; any extension to high fugacity is outside the proved statement. **Kill/not a candidate.** |

**Concrete assumption a new attempt would have to break.** Every operation above dies at one of: (i) **analyticity/positivity direction** — real-rootedness and Mayer coefficients constrain the *low-fugacity* gas band and yield lower bounds; they cannot see the high-fugacity satellite zeros carrying `α_d−3^d`; (ii) **extensivity/tree-locality** — the pressure in the `d`-normalization is `+∞`, and all local/cavity/uniqueness estimates land on `~(7/3)^d` or `3.5^d`; (iii) **symmetry/positivity** — reflection positivity and 1-body interpolation collapse to `ϑ` or `QSTAB`. A new statistical-mechanics attempt must break a genuinely new assumption: operate at **high fugacity / close packing** (`z=Ω(1)` or `z→∞`, the reversed polynomial `W_d(w)` near `w=0`), with a **non-convex, chirally asymmetric two-replica/1RSB interpolation** or **complex/chiral-fugacity Lee–Yang zeros** coupled to an `Ω(d)`-coordinate observable. That is exactly map Door 7; it remains open (no rigorous all-`d` construction exists), and it is not a claim of this submission.

## 3. Exact computation (own, runnable)

Command (from the workspace root):

```
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/statistical_mechanics/agents/p1d-w2/script.py \
  --json-out research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round1/pod1_transplant/subteams/statistical_mechanics/agents/p1d-w2/output.json
```

Exact captured stdout/stderr are in `run_log.txt` / `run_stderr.txt`; the complete machine-readable output is `output.json`. Runtime ≈ 4–11 s, pure stdlib + numpy; **mpmath and sympy are NOT installed** (checked: both `ModuleNotFoundError`). All root values are obtained by **exact Sturm isolation + exact dyadic rational bisection** (`2^-190` intervals), and independently cross-checked by `numpy.roots` (all `max |imag| = 0.0`) and the archived 60-digit Stage-37 roots of `C7^3` (33/33 agree to `max rel diff 2.70e-58`).

### 3.1 Independence polynomials

| Graph | degree `α_d` | exact polynomial / coefficients | sum `Z_d(1)` |
|---|---:|---|---:|
| `C7` | 3 | `1 + 7z + 14z^2 + 7z^3` | 29 |
| `C7^⊠2` | 10 | `[1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]` (computed by own exact 29-state, 7-slice transfer matrix; matches archive) | 1,796,859 |
| `C7^⊠3` | 33 | 34 exact coefficients imported from Stage-37 `p2_2_c7_cubed_exact_poly.txt`; independently re-verified (positivity, `i_1=343`, `i_2=54194`, sum, Sturm) | 2,544,256,835,855,451,311,632,423 |

Exact all-`d` coefficient identities used as checks: `i_1=7^d`, `i_2=7^d(7^d−3^d)/2` (verified `d=1,2,3`).

### 3.2 Exact real-rootedness and zero geometry

Sturm on `Q(x)=Z(−x)` (number of positive roots) and on `Z` (squarefree): exact chain length `4, 11, 34`; `V(0)−V(+∞) = 3, 10, 33 = degree`; all roots simple and negative. Root magnitudes (positive) `x_k = −z_k` sorted ascending:

| `d` | `R_min = min|root|` | `R_max = max|root|` | `R_min^{1/d}` | `1/R_min^{1/d}` | bands (magnitude order, ratios >4) |
|---:|---:|---:|---:|---:|---|
| 1 | 0.263023770900421757661913692994829902 | 1.327985277605681767796032025004549906 | 0.26302377 | 3.80193774 | `[3]` |
| 2 | 0.073150324788837821207597569168751314 | 78.332741320244784303008978979853542507 | 0.27046317 | 3.69736113 | `[9,1]`; gap `44.706565484` |
| 3 | 0.021208323038318355460552878701900902 | 4632.702210759746547340559718305983381356 | 0.27680172 | 3.61269438 | `[27,3,1,2]`; gaps `6.144816215`, `4.705590438`, `6.944438270` |

The three `C7^3` satellite tiers are `27` gas roots (up to `2.16414`), then `3` (`13.2982, 27.5906, 64.8774`), then `3` (`305.287, 2120.04, 4632.70`), matching Stage-37 `27+3+3` with gaps `6.14×`, `4.71×`. The `C7^2` single satellite at `78.3327` carries the one surplus `α_2−3^2=1`. All 45-decimal-place root strings are in `output.json` (`sturm_and_roots.*.roots_negative_high_precision_45dp_ascending`).

**All-`d` radius statements.** Eneström–Kakeya: the smallest coefficient ratio is exactly `a_0/a_1=1/7^d` at `d=1,2,3`; for every `d`, `min_k a_k/a_{k+1} ≤ a_0/a_1 = 7^{-d}`, so any E–K-certified zero-free disk has radius `≤7^{-d}→0`. Conditional on all `d` roots being real negative, with `w_k=1/x_k>0`, Vieta gives `Σw_k=i_1=7^d` and `Σw_k^2=i_1^2−2i_2=21^d`, so `max w_k ≥ 21^d/7^d = 3^d` and hence `R_d ≤ 3^{-d}`. (The `d≤3` values satisfy this: `0.2630≤0.3333`, `0.07315≤0.1111`, `0.02121≤0.03704`.) This conditional upper bound is a **new exact observation**; all-`d` real-rootedness itself is not proved.

### 3.3 Exact Mayer / cluster coefficients

`c_m(d) = [z^m] log Z(C7^d; z)`, exact rationals. Closed forms verified for `d=1,2,3`:

- `c_1(d) = 7^d`
- `c_2(d) = −21^d/2`
- `c_3(d) = (3·63^d − 49^d)/6`
- `c_4(d) = (1/24) Σ_{F connected labelled on 4 vertices} (−1)^{|E(F)|} hom_clos(F→C7)^d`.

The `m=4` connected-graph multiset from all 38 labelled connected graphs: `(edges, hom_clos, multiplicity) = (3,189,16), (4,133,3), (4,147,12), (5,119,6), (6,105,1)`. Exact checks: `c_4(1)=−245/4`, `c_4(2)=−55517/4`, `c_4(3)=−11966241/4`, matching `[z^4] log Z_d` exactly.

| `d` | `c_1,…,c_4` | `|c_n|^{1/n}` at `n=20,80,140` | `1/R_min` |
|---:|---|---|---:|
| 1 | `7, −21/2, 70/3, −245/4` | `3.2731, 3.5993, 3.6701` | `3.80194` |
| 2 | `49, −441/2, 4753/3, −55517/4` | `11.7745, 12.9418, 13.1964` | `13.67048` |
| 3 | `343, −9261/2, 316246/3, −11966241/4` | `40.7348, 44.6380, 45.5160` | `47.15130` |

The `d=3` first eight coefficients reproduce the archived Stage-37 audit values (`343, −9261/2, 316246/3, −11966241/4, 479943093/5, −3331539449, 122098444804, −37251800120465/8`); all exact strings through the degree are in `output.json`. `|c_n|^{1/n}` approaches `1/R_min` from below as required by the nearest singularity (over 140 terms, no convergence obstruction observed). The Taylor series cannot be continued past the nearest gas-band zero `R_min`.

### 3.4 Hard-core pressure / free energy vs `log Θ(C7)`

`θ = vartheta(C7) = 3.317667207394096` (the gate's own float expression; complement `2.109916264174742`, `sqrt5=2.23606797749979`).

| `d` | `α_d` | `α_d^{1/d}` | `Z_d(1)` | `ln Z_d(1)` | `(1/d)ln Z_d(1)` | `(ln Z_d(1))^{1/d}` |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3.000000 | 29 | 3.367296 | 3.367296 | 3.367296 |
| 2 | 10 | 3.162278 | 1,796,859 | 14.401551 | 7.200775 | 3.794938 |
| 3 | 33 | 3.207534 | 2,544,256,835,855,451,311,632,423 | 56.195881 | 18.731960 | 3.830318 |

Exact annealed bounds `B_d(λ) = ln Z_d(λ)/ln λ` and their `d`-th roots (all exact `Z_d(λ)` integers in `output.json`):

| `λ` | `B_1^{1}` | `B_2^{1/2}` | `B_3^{1/3}` |
|---:|---:|---:|---:|
| 2 | 6.988685 | 5.278835 | 4.697114 |
| 3 | 5.297667 | 4.520172 | 4.203958 |
| 5 | 4.436120 | 4.065415 | 3.886841 |
| 10 | 3.927934 | 3.757652 | 3.658677 |
| 100 | 3.426870 | 3.410391 | 3.380668 |
| 1000 | 3.281989 | 3.317926 | 3.298174 |

Full precision is in `output.json` `thermodynamics.fixed_lambda`. Finite-`d` values with large `λ` can be below `θ` because they are converging to `α_d^{1/d}<θ` for each fixed `d`; this is **not** an all-`d` bound. The proved all-`d` statement is the opposite: the `d`-th roots tend to `Θ(C7)` itself. Proof sketch (written): `(1+λ)^{α_d} ≤ Z_d(λ) ≤ (α_d+1) C(7^d,α_d)(1+λ)^{α_d}`, so `ln Z_d(λ) = O(d·α_d)`; taking `d`-th roots and using `α_d^{1/d}→Θ(C7)` (Fekete/definition) gives both identities. `(1/d)ln Z_d(λ)` diverges as `d→∞` (F19-C1), so the standard thermodynamic pressure does not exist.

### 3.5 Newton / real-rootedness degree test is vacuous for ALL `A ≥ α_d`

For a candidate degree `A ≥ d`, set `b_k = i_k / C(A,k)`. Newton requires `b_k^2 ≥ b_{k−1}b_{k+1}` (`k=1..d−1`), equivalent to `R_k := i_k^2/(i_{k−1}i_{k+1}) ≥ ((A−k+1)(k+1))/(k(A−k))`. With `T_k = R_k·k/(k+1) >1`, this holds for every integer `A ≥ k + 1/(T_k−1)`. Exact thresholds:

| `d` | `max_k [k + 1/(T_k−1)]` (exact rational) | `A_min` | finite checks `A=d..A_min−1` | failures |
|---:|---|---:|---:|---:|
| 1 | — (`A_min=3`) | 3 | 0 | 0 |
| 2 | `8422025/929497 ≈ 9.0605` | 10 | 0 | 0 |
| 3 | `366477236039546479/11331446583399161 ≈ 32.3390` | 33 | 0 | 0 |

Thus **no candidate degree `A ≥ α_d` is excluded** by the Newton degree test at `d=1,2,3`; this strengthens W1-STAT-03 from finite ranges to all integers `A`. The Newton lower bound is `i_1^2/(i_1^2−2i_2)=(7/3)^d` (`2.3333, 5.4444, 12.7037`), far below `α_d` and below `√5` on `C5` (`5/3`), so it fails Gate 2 as an upper-bound functional.

## 4. What is proved / exact / numerical / killed

- **Proved (written, all `d`):** (a) exact multiplicative Mayer cumulant identity and the closed forms `c_1,c_2,c_3`, plus the `m=4` connected-graph identity by the standard exponential formula; (b) `(ln Z_d(λ))^{1/d}→Θ(C7)` and `(ln Z_d(λ)/ln λ)^{1/d}→Θ(C7)` for every fixed `λ>0` / `λ>1`, and `(1/d)ln Z_d(λ)→∞`; (c) all-`d` Eneström–Kakeya radius `≤7^{-d}`; (d) conditional all-`d` real-rooted radius `R_d≤3^{-d}`; (e) `C7^d` is not claw-free for `d≥2` (`2^d`-claw).
- **Computer-assisted (exact arithmetic):** exact transfer-matrix `I(C7^2;z)`; exact Sturm real-rootedness, simplicity, root isolation (`2^-190` intervals) and high-precision roots for `C7, C7^2, C7^3`; archived `C7^3` coefficients and 60-digit roots verified; exact Mayer tables and closed-form checks; exact Newton-degree vacuity for all `A≥α_d` at `d=1,2,3`.
- **Numerical (secondary method only):** `numpy.roots` confirms all roots real (`max|imag|=0.0`) and agrees with exact roots.
- **Killed:** S1–S13 as routes to a strict all-`d` upper bound or an asymmetric Vrana spectral point. Especially: low-fugacity Mayer/Lee–Yang (Bucket 28 + LY-Blindness), KP/FP polymer convergence and Dobrushin/Dobrushin–Shlosman (Bucket 7, `(7/3)^d`), reflection positivity (Bucket 3), high-fugacity Pirogov–Sinai (cycle29 radius collapse + NonPerron), RS Bethe/Kikuchi/1-body Guerra (Buckets 7/9/3), Shearer/fractional clique cover (Bucket 1; fails Gate 3 at `3.5`), Ursell/free-cumulant positivity (Bucket 3; `κ_4<0`).

## 5. Candidate / gate status

No quantitative multiplicative functional was proposed, so there is **no `candidate/` directory and no `gate_result.json`**. The would-be candidates from these operations fail as follows: `α`/Bethe/Newton lower bounds are not upper bounds and fail Gate 2 on `C5` (`2<√5`, `5/3<√5`); Shearer/fractional clique cover passes C5/submultiplicativity but fails Gate 3 (`φ(C7)=3.5>3.3177`); Lee–Yang/Newton cannot be completed to a degree bound; `(ln Z_d)^{1/d}` limits equal `Θ(C7)` (tautological); reflection-positivity/PSD gives `ϑ` or `QSTAB`. **Surviving candidate: none.** The only unsealed door is map Door 7 (high-fugacity non-convex Guerra/AS2/1RSB or chiral-fugacity Lee–Yang coupled to an `Ω(d)` observable), which requires breaking analyticity/tree-locality/positivity as described in §2.

## 6. Files and minimal falsifiers

- `script.py` — runnable deterministic exact computation (above command).
- `output.json` — complete exact captured output; all `checks` true.
- `run_log.txt`, `run_stderr.txt` — exact captured stdout/stderr.
- `commands.log` — commands and exit statuses.
- `submission.json` — machine-readable submission.
- Falsifier of the main negative claim: an explicit Vrana-compatible multiplicative `φ` built from a cluster/polymer/Lee–Yang/cavity operation with `φ(C5)≥√5`, `φ(C7)<vartheta(C7)`, `φ(Cbar7)>2.109916`, plus evidence it is not a known bucket. Falsifier of the exact polynomial/root statements: rerun `script.py`; a real root outside the printed intervals, a non-real root, a failing exact coefficient identity, or a Newton failure at any `A≥α_d` would refute them.
