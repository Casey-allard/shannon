# Pod L — PHASE 1 POD REPORT

**Pod:** `c7-pod-l` + same five workers (`c7-l-w1`…`c7-l-w5`), headcount 6.
**Tree/task:** `tree-6be26c8968d658d3`, `task-56` (`solve-p1-l`).
**Campaign phase-1 dir:** `runs/phase1/pod_l_lower/`.
**Full report:** `PHASE1_RESULTS.md` (this file is the short pod report);
blockers/ledger: `BLOCKER.md`, `LEDGER.md`; roster: `ROSTER.json`;
machine report: `POD_REPORT.json`.

---

## Executive verdict

`Θ(C7)` remains open; corridor unchanged
`3.2588407547461085 ≤ Θ(C7) ≤ θ(C7)=3.3176672073940954`. No θ-tight block
system (Lemma L★) was found; no finite candidate is promoted to a capacity
proof. Phase 1 turned VBP/L★ into a concrete finite test and produced:

1. **Weighted-theta ceiling (proved, lead + w3).** For every block system `A`
   of pairwise disjoint independent sets in `C7^m`:
   `θ_w(G_A) ≤ θ(C7)^m` and `R_m(A) ≤ θ_w(G_A)^{1/m} ≤ θ(C7)`.
   Equality `R_m(A)=θ` requires `θ_w(G_A)=θ^m` **and** weighted capacity =
   weighted theta plus vanishing umbrella handle defect.
2. **Perfect-conflict no-go (proved, w3).** If `G_A` is perfect (covers
   `s≤4`, bipartite, chordal, comparability, disjoint unions of cliques),
   `θ_w=α_w≤α_m<θ^m`, so no θ-tight block system.
3. **`m=1` equality classification (proved + exhaustive, lead/w3/w4).**
   `θ_w(G_A)=θ` iff `A` is the 7-singleton system; 1317 families, 72 types,
   unique max; second best `1+√5=3.236068`.
4. **`m=2` screen (exact/numerical).** Full catalog: 83,181 maximal codes
   `{7:28,8:9016,9:73157,10:980}`; 980 10-codes in 3 Aut orbits; disjoint
   max-code families max size 4 → `R_2=√10`. Single separated-pair merges keep
   `θ_w=θ^2` (numerical, optimal-face block-constancy feasible), so
   `θ_w=θ^m` is not singleton-only; merging larger codes lowers θ_w
   (10-code 10.88362; line7 11.00506). Random systems/partial colourings max
   root `3.01693<θ`; pair partition `θ_w=9.01277`.
5. **New finite θ-tightness target (w5, m=3).** Eight coset-line systems
   `H=⟨(1,b,c)⟩`, `bc≡±1 mod 7`, have `θ_w=θ³`; quotient `Q_H` on `Z7²`
   (49 vertices, degree 26) has `θ(Q_H)=θ³/7=5.2167547527` and `α(Q_H)=4`
   exact. **If `Θ(Q_H)=θ(Q_H)` then `Θ(C7)=θ`.** Greedy 16-set in `Q_H^⊠2`
   lifts to a 784-word code in `C7^6` (rate 3.036589). Open.
6. **Arithmetic (w2).** Systematic reduction `H={(u,uB)}`; witnesses
   `(m,L)=(4,6)` n=10 and `(5,7)` n=12 verified; `D_7(5)∈{12,13}` still open
   (best nondegenerate residual R=8); row-type set-cover reduction is
   **invalid** (false negatives); no density `>2.5`; affine tests weak.
7. **Noninteger weights/recursive products (w3/w5/w1).** No new tight
   realized system from fractional reweighting; product recursions satisfy
   root `√(r_A r_B)≤max` and cannot exceed their primitive base.

## Per-member deliverables (all present)

| member | README | submission | scripts | outputs | key phase-1 focus |
|---|---:|---:|---:|---:|---|
| `c7-pod-l` (lead) | ✓ | ✓ | 7 | 14 | weighted theta/compression, m=1 classification, m=2 catalog/merges, synthesis |
| `c7-l-w1` | ✓ | ✓ | 16 | 19 | exact MILP weighted MIS, random/partial colorings, 10-code contractions, induced subsets, orbits, non-tight near cases |
| `c7-l-w2` | ✓ | ✓ | 4 | 23 | systematic arithmetic reduction, `D_7(5)` search, density >2.5, affine families |
| `c7-l-w3` | ✓ | ✓ | 7 | 11 | flat orthonormal representation, θ_w ceiling, perfect no-go, umbrella identity, noninteger weights |
| `c7-l-w4` | ✓ | ✓ | 5 | 13 | exact engine/MILP weights, Fraction-LDL PSD certificates, m=2 catalog/orbits, cross-worker verification |
| `c7-l-w5` | ✓ | ✓ | 6 | 10 | theta-primal weights, recursive products, fractional weights, gauge/orbit screening, `Q_H` target |

## Status / blockers

- **L★ open.** `θ_w=θ^m` necessary, not sufficient for `m≥2`; θ_w-tight
  systems exist (single-pair merges m=2; 8 coset lines m=3) but weighted
  capacity tightness is unproved.
- **No all-`m` impossibility:** the universal singleton system is θ_w-tight at
  every `m`; excluding it would prove `Θ(C7)<θ`.
- **Next:** attack `Θ(Q_H)=θ(Q_H)` (49-vertex finite target); classify
  `θ_w=θ^m` systems at m=2,3; weighted clique-cover/Haemers/umbrella-defect
  capacity upper bounds; uniform Fourier-defect gap.

All runs CPU-only with `CUDA_VISIBLE_DEVICES=""` and pinned
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`; no installs, network,
git, pycache/binaries, or protected/old-path writes. Only
`runs/phase1/pod_l_lower/` was written.
