# p2-w05 — gadget_composition (Pod 2, `pod2_vrana`)

**Assignment.** Build asymmetric multiplicative candidates from fixed-gadget graph
compositions of known spectral points: evaluate exactly θ(G), χ̄_f(G), α(G) (and
related invariants) on graphs obtained from C7, C̄7, C5, K̄_m by joins, disjoint
unions, lexicographic products, Mycielski constructions, cones and K_r gadget
adjacency; record composition identities; test Gate 1 and co-homomorphism
monotonicity (P4) on the minimal poset; run the shared gate on every quantitative
candidate and keep kills with smallest falsifying witnesses.

**Status:** no surviving candidate. All six candidate functionals fail the final
shared verifier **GATE_VERSION `2026-12-20-v5`** (14 Species-2 keys). The certified
corridor is unchanged:
`3.258840066218353 <= Theta(C7) <= vartheta(C7) = 3.317667207394096...`.

## Files

- `script.py` — self-contained deterministic reproduction (<12 s); writes `output.json`.
- `output.json` — captured full output: composition tables, identity residuals,
  exact gate invariants, minimal-poset relations, candidate ledger, LP feasibility.
- `make_candidates.py` — generator of the six candidate directories.
- `candidates/<P2-W05-...>/` — each contains `manifest.json`, self-contained
  `evaluate.py` (emits all 14 v5 keys), captured `output.json`, and v5
  `gate_result.json` from `checks/verify_candidate.py`.
- Supporting exploratory scripts (`explore*.py`, `gadget_tools.py`,
  `verify_identities.py`, `search_*.py`, `find_mono.py`, `check_mono_candidate.py`)
  are kept as provenance; the authoritative reproducible run is `script.py`.

## 1. Composition identities (proved or standard; numerically verified)

Write `∨` for join, `⊔` for disjoint union, `[ ]` for lexicographic product, `⊠` for
strong product. The following identities are used throughout; `script.py` checks
them on 6 deterministic random pairs (graphs of 3–5 vertices) with residuals below
`5e-8` (θ SDP tolerance) and `0.0` for the exact integer/LP invariants.

| Identity | Status |
| :--- | :--- |
| `θ(G ∨ H) = max(θ(G), θ(H))` | **Proved here**: in the θ-SDP every feasible X is block diagonal across `V(G),V(H)` because all cross pairs are edges; trace split `t` gives `t θ(G)+(1−t)θ(H)`, maximized at `max`. |
| `θ(G ⊔ H) = θ(G) + θ(H)` | Standard Lovász identity (verified numerically). |
| `θ(G[H]) = θ(G)·θ(H)` | Standard Lovász lexicographic-product identity (verified numerically; also consistent with `θ(G[K_r])=θ(G)` and `θ(G[K̄_r])=rθ(G)`). |
| `χ̄_f(G ∨ H) = max(χ̄_f(G), χ̄_f(H))` | Fractional-clique-cover LP identity (verified exactly on random pairs). |
| `χ̄_f(G ⊔ H) = χ̄_f(G) + χ̄_f(H)` | LP identity (verified). |
| `χ̄_f(G[H]) = χ̄_f(G)·χ̄_f(H)` | LP identity (verified). |
| `α(G∨H)=max(αG,αH)`, `α(G⊔H)=αG+αH`, `α(G[H])=αG·αH` | Trivial (verified). |
| `ω(G∨H)=ωG+ωH`, `ω(G⊔H)=max(ωG,ωH)`, `ω(G[H])=ωG·ωH` | Complement of the α identities (verified). |
| For vertex-transitive `G`: `θ(G)θ(Ḡ)=|V(G)|`, `χ̄_f(G)=|V(G)|/ω(G)` | Standard Lovász / fractional-chromatic identities (verified on the gate and poset tables). |

Key consequence: **no monotone supergraph gadget containing G as an induced
subgraph can lower θ below θ(G)**; in particular cones, `K_r`-joins, `K_r`-blow-ups
and lexicographic gadgets leave θ(G) at θ(G) or raise it by a multiplicative
constant (θ(G[K_r])=θ(G), θ(G[K̄_r])=rθ(G)). The exact-gadget table in
`output.json` records `(n, m, α, ω, χ̄_f, θ, θ̄)` for every gadget applied to
`K̄_2, K̄_3, C5, C7, C̄7`. Selected C7/C̄7 rows (θ values are numerical SDP, 8 dp):

| gadget on C7 | n | α | ω | χ̄_f | θ | θ̄ |
|---|---:|---:|---:|---:|---:|---:|
| id | 7 | 3 | 2 | 3.5 | 3.31766721 | 2.10991627 |
| cone = ∨K1 | 8 | 3 | 3 | 3.5 | 3.31766721 | 3.10991626 |
| join K2 | 9 | 3 | 4 | 3.5 | 3.31766721 | 4.10991627 |
| disjoint-union K1 | 8 | 4 | 2 | 4.5 | 4.31766721 | 2.10991627 |
| lex K2 | 14 | 3 | 4 | 3.5 | 3.31766721 | 4.21983254 |
| lex K̄2 | 14 | 6 | 2 | 7.0 | 6.63533442 | 2.10991627 |
| Mycielski | 15 | 7 | 2 | 7.5 | 7.00000001 | 2.30812675 |
| join C̄7 | 14 | 3 | 5 | 3.5 | 3.31766721 | 5.42758348 |
| union C̄7 | 14 | 5 | 3 | 5.83333333 | 5.42758348 | 3.31766721 |

| gadget on C̄7 | n | α | ω | χ̄_f | θ | θ̄ |
|---|---:|---:|---:|---:|---:|---:|
| id | 7 | 2 | 3 | 2.33333333 | 2.10991627 | 3.31766721 |
| cone = ∨K1 | 8 | 2 | 4 | 2.33333333 | 2.10991627 | 4.31766721 |
| join K2 | 9 | 2 | 5 | 2.33333333 | 2.10991627 | 5.31766720 |
| disjoint-union K1 | 8 | 3 | 3 | 3.33333333 | 3.10991626 | 3.31766721 |
| lex K2 | 14 | 2 | 6 | 2.33333333 | 2.10991627 | 6.63533442 |
| lex K̄2 | 14 | 4 | 3 | 4.66666667 | 4.21983254 | 3.31766721 |
| Mycielski | 15 | 7 | 3 | 7.0 | 7.0 | 3.36533581 |
| join C7 | 14 | 3 | 5 | 3.5 | 3.31766721 | 5.42758348 |
| union C7 | 14 | 5 | 3 | 5.83333333 | 5.42758348 | 3.31766721 |

Exact gate-graph invariants (`n, α, ᾱ, χ̄_f, χ̄_f̄, θ, θ̄`) are in
`output.json["gate_graph_exact_invariants"]`. All nine original gate graphs are
vertex-transitive, so θ values are closed forms: `θ(C_n)=n cos(π/n)/(1+cos(π/n))`,
multiplicativity under `⊠`, and `θ(Ḡ)=n/θ(G)`.

## 2. Minimal poset and P4 co-homomorphism test

On `{K2, P6, C5, C7, C̄7, C9, Pet}` the exact co-homomorphism relations obtained
by testing `hom(Ḣ → Ḡ) ⇒ F(H) ≤ F(G)` (P4 uniform consequence) are:

```
K2 <= P6,C5,C7,Cbar7,C9,Pet;   P6 <= C7,C9,Pet;   C5 <= P6,C7,C9,Pet;
C7 <= C9,Pet;                  Cbar7 <= P6,C5,C7,C9,Pet.
```

P4 uniform violations (smallest witnesses):

- `P2-W05-COMP-THETA` (`θ(Ḡ)`): **fails P4**; e.g. `C5 ≤ P6` has
  `φ(C5)=√5=2.23607 > 2=φ(P6)` (excess `0.23607`), and `Cbar7 ≤ P6` has excess
  `1.31767` (9 violations total). It also fails gate normalization at `K̄_2`.
- `P2-W05-JOIN-COMP-THETA` (`max(θ,θ̄)`): **fails P4** on `Cbar7 ≤ C5`
  (`3.31767 > √5`, excess `1.08160`) and `Cbar7 ≤ P6` (`3.31767 > 3`, excess
  `0.31767`); it also fails strict `C7 < ϑ(C7)` with exact equality margin `0`.
- `P2-W05-CONE-THETA` (`θ(G∨K1)=θ(G)`), `P2-W05-ALPHA`, `P2-W05-CHIBARF`,
  `P2-W05-MONO-COMP-ARTIFACT` satisfy the uniform P4 inequalities on the poset
  (0 violations); the first three still fail gate v5 (below), and the monomial
  fails validity on `P3,C4,P6,K2`.

## 3. Candidate ledger — all failed on GATE_VERSION `2026-12-20-v5`

Each row is backed by `candidates/<id>/gate_result.json` from the shared verifier
(exit 2 = failed). All candidate `evaluate.py` emit the 14 required v5 keys:
`Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Pet, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7`.

| Candidate | Definition | C7 | C̄7 | v5 result / smallest kill |
| :--- | :--- |---:|---:| :--- |
| `P2-W05-JOIN-COMP-THETA` | `θ(G ∨ Ḡ) = max(θ(G),θ(Ḡ))` | 3.317667207394096 | 3.317667207394096 | **fail** `gate3.C7_below_vartheta`: C7 equals ϑ(C7) exactly, margin `0.0` (< required strict margin `1e-9`); also P4 fail `Cbar7≤C5`. |
| `P2-W05-CONE-THETA` | `θ(G ∨ K1) = θ(G)` | 3.317667207394096 | 2.109916264174742 | **fail** `gate3.C7_below_vartheta` (margin 0) and `gate3.Cbar7_above_vartheta` (margin 0). |
| `P2-W05-COMP-THETA` | `θ(Ḡ)` | 2.109916264174742 | 3.317667207394096 | **fail** `Kbar_2/3/4` normalization (1 < 2,3,4), `gate0` P6/C9/Pet/C7/C7_sq; also 9 P4 violations. |
| `P2-W05-CHIBARF` | `χ̄_f(G)` | 3.5 | 7/3 | **fail** `gate3.C7_below_vartheta`: 3.5 exceeds ϑ(C7) by `0.1823327926059046`. Known point; all other 13 keys pass. |
| `P2-W05-ALPHA` | `α(G)` | 3.0 | 2.0 | **fail** `gate0.C7` (3 < 3.25884 lower), `gate2.C5` (2 < √5), `gate3.Cbar7` (2 < 2.109916), `gate1` submult at all three products (5>4, 10>9, 7>6), `complement_duality` (6<7). |
| `P2-W05-MONO-COMP-ARTIFACT` | `|V(G)|·θ(Ḡ)^{2/3}/α(Ḡ)^{9/5}` | 3.306898469046 | 2.155269889597 | **fail v5** `gate0.known_lower_bound.P3` (1.3675837 < 2), `.C4` (1.8234450 < 2), `.P6` (2.7351675 < 3). It passed the old 9-key v3 gate; independent validity kill at `K2`: `φ(K2)=2^(-2/15)=0.911722488558 < 1=α(K2)`. |

Notes on boundary kills: `JOIN-COMP-THETA` and `CONE-THETA` give C7 exactly
`ϑ(C7)` (margin 0) and `CONE-THETA` gives C̄7 exactly `ϑ(C̄7)` (margin 0); per the
lead rule these are rounding/boundary false positives and kills.

### LP-feasibility note (why the gate was gameable at v3)

`script.py` solves a log-linear LP for monomials in the seven base invariants
`(θ, θ̄, α, ᾱ, χ̄_f, χ̄_f̄, n)` constrained by all gate v5 inequalities and all 20
minimal-poset uniform P4 inequalities. Without validity constraints the LP is
feasible and lowers C7 to `3.264504668` (margin `0.05316`); the fitted exponents sit
at the artificial `±30` box bounds and the resulting monomial is not a spectral
point. Adding the single validity constraint `φ(K2) ≥ α(K2)=1` (or `φ(P6) ≥ 3`)
drives the C7 margin to `~3e-15` (i.e. exactly the boundary `θ(C7)=ϑ(C7)`); the
v5 validity keys `P3,C4,P6,C9,Pet` directly kill the best simple artifact on
`P3,C4,P6`. So within this monomial family, gate + poset monotonicity + validity
cannot produce a strict separation.

## 4. What is proved vs numerical vs killed

- **Proved (written proof here):** `θ(G∨H)=max(θ(G),θ(H))`; the exact composition
  identities for `α, ω, χ̄_f` are elementary LP/independence arguments; vertex-transitive
  θ-complement and χ̄_f identities are standard.
- **Computer-assisted / exact arithmetic:** all gate-graph θ, α, χ̄_f values in the
  evaluators (closed forms + exact integer/rational values); α and χ̄_f in the
  composition table via exact MILP/LP (HiGHS); P4 relation list via backtracking.
- **Numerical:** θ values of arbitrary composed graphs in `composition_table` are
  CLARABEL SDP outputs (residuals ≤ `4.3e-8`); LP feasibility uses floating HiGHS.
- **Killed:** all six candidate functionals above; in particular the LP-fitted
  monomial artifact is killed by validity on `K2` (and by v5 `P3,C4,P6`), the
  complement/join/cone θ-gadgets are killed by normalization or exact boundary
  equalities and P4 monotonicity (`C5≤P6` / `Cbar7≤C5`), and `α`, `χ̄_f` are the
  canonical baseline gate kills.

No claim is made that `Theta(C7) < vartheta(C7)` was proved or refuted; the corridor
did not move.
