# c7-pod-l — Phase 2 lead member: the eight 49-vertex quotient graphs Q_H

**Role:** lead of Pod L (`c7-pod-l`), same roster as Phase 0/1
(lead + `c7-l-w1`..`c7-l-w5`).
**Tree/task:** `tree-6be26c8968d658d3`, `task-58` (`solve-p2-l`).
**Phase-2 dir:** `runs/phase2/pod_l_lower/`; Phase-1 input:
`runs/phase1/pod_l_lower/PHASE1_RESULTS.md` and
`members/c7-l-w5/outputs/tight_candidates.json`.

## Objective

Decide theta-tightness of the eight 49-vertex quotient graphs `Q_H`
(`H=⟨(1,b,c)⟩`, `bc≡±1 mod 7`), `θ(Q_H)=θ(C7)³/7=5.216754752740535`,
`α(Q_H)=4`. If any `Q_H` is theta-tight (`Θ(Q_H)=θ(Q_H)`) then `Θ(C7)=θ`.
Also compute `θ(Q_H²)` symmetry-reduced, search `α(Q_H²)` up to
`floor(θ(Q_H)²)=27`, identify graph structure/isomorphism, and look for
all-`n` coset codes or an upper obstruction.

## Lead checks (exact/numerical, labelled)

- Reconstructed `Q_H` from `S_H=π({−1,0,1}³\{0})`, `|S_H|=26`: 49 vertices,
  637 edges, degree 26, triangles 3038; adjacency symmetric/regular/no loops.
- **All eight `Q_H` are GL(2,7)-isomorphic** to `Q=Q_{(1,2,3)}` (explicit
  matrices in `outputs/lead_qh_bounds.json`; stabilizer order 6). Hence one
  isomorphism class; work with `H=(1,2,3)`.
- Spectrum (11 distinct values, all Galois-conjugate groups):
  `{26^1, 10.344814283^2, 2.740938811^6, 1.801937736^6, 0.445041868^6,
  −0.829084811^2, −1.246979604^6, −1.515729472^2, −2^6, −2.335125604^6,
  −6.405813207^6}` (matches w3/w5; three cubic minimal polynomials).
- `α(Q)=4` exact (HiGHS MILP optimal); `ω(Q)=8` exact; counts of independent
  sets `k=0..6`: `1,49,539,1372,735,0,0` (w4).
- **Delsarte LP bound = 5.216754752740533 = θ(Q)** (no LP gap).
- **Schrijver theta′ SDP = 5.2167547527505 = θ(Q)** (no `θ′` gap).
  w2: `θ′(Q^n)=θ(Q)^n` for all `n`, so Schrijver theta′ can never separate Q.
- Fractional clique cover bound `49/ω(Q)=49/8=6.125` (weak).
- `θ(Q²)=θ(Q)²=27.214530150240957` by multiplicativity; w2/w3 symmetry-reduced
  orbit LP gives `27.2145301502392/27.2145301502409` (primal/dual, 66 orbits,
  45 free variables, unique invariant vertex).
- **`α(Q²)≥20`**: verified 20-set found by w5/w1 (`(1→2)`-swap/ILS); lead
  randomized greedy found 18. Upper `α(Q²)≤θ(Q)²=27.21453` (so ≤27).
  `α(Q³)≥80` via product `A₂×A₁` (rate `4.308869`), coset lifts give verified
  codes of size 980 in `C7^6` (rate 3.15165) and 27440 in `C7^9`.
- **No strict upper obstruction for Q found.** Haemers probes (w2) only
  explicit ranks ≥30; F2 CSP rules out symmetric rank-5 Haemers ansatz
  (4816 nodes) and nothing stronger. No result of form `Θ(Q)<θ(Q)`.
- **No theta-tightness proof / no all-n construction found.** Finite evidence
  is far from tight: `α/θ=4/5.21675=0.767`, `α₂/θ²≥20/27.2145=0.735`.

## Files

| path | purpose |
|---|---|
| `scripts/qh_basic.py` | Q_H construction, spectra, triangles (`outputs/qh_basic.json`) |
| `scripts/qh_search.py` | first greedy search for Q² independent sets (best 16) |
| `scripts/qh2_fast.py` | fast bitset greedy/min-degree search (best 16; uniform best in `qh2_uniform_best.json` = 18) |
| `scripts/lead_qh_bounds.py` | consolidated checks: GL isomorphism, α, ω, Delsarte LP, θ, θ′ |
| `scripts/weighted_theta.py` (phase1 copy not duplicated) | — |
| `outputs/lead_qh_bounds.json/.txt` | exact/numerical table |

All runs CPU-only (`CUDA_VISIBLE_DEVICES=""`,
`/opt/homebrew/opt/python@3.15/bin/python3 -B -W error`); no installs/git/
protected paths.

## Status

Phase 2 complete: **theta-tightness of `Q_H` remains undecided**; finite
bounds `20≤α(Q_H²)≤27`, `Θ(Q_H)≥√20=4.4721`, `Θ(Q_H)≤5.21675`; no all-n
construction and no strict upper obstruction. Conditional statement retained:
`Θ(Q_H)=θ(Q_H) ⇒ Θ(C7)=θ`.
