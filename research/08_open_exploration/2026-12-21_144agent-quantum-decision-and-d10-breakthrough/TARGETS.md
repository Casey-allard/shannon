# Targets — quantum decision and d=10 breakthrough

**Base commit:** `a5a45703` (origin/main at launch).
**Certified corridor:** `3.2588407547461085 <= Theta(C7) <= 3.3176672073940954`.
**Quantum target:** decide `alpha*(C7⊠²) in {10,11}`.

## Exact integer thresholds above the certified lower bound

The least integer M with `M > (3.2588407547461085)^d` is:

| d | threshold M to beat the lower bound | M^(1/d) |
|---:|---:|---:|
| 7 | **3,904** | 3.258913474021 |
| 8 | **12,721** | 3.258855894815 |
| 9 | **41,455** | 3.258847982729 |
| 10 | **135,093** | 3.258841848016 |
| 11 | **440,246** | 3.258841362307 |
| 12 | **1,434,689** | 3.258840818218 |

Known starting points include d10 `M=134705` (copied materialized seed) and the
prior BPZ d10 `M=134753` (already reconstructed in the prior campaign); the
d10 threshold is 135093, so 340 remain from 134753. Also d8 `M=12143`, d5
`M=367`, d6 `M=1120`, and d9 `M=39636` (from the
prior campaign; verify before relying on any copy). **d5 M=368** or **d6 M=1198**
also beat the lower bound, but the brief explicitly forbids further local
polishing in those two rigid basins.

## Important threshold correction for Pod 3

The brief lists intermediate targets `d8 M>=12566` and `d9 M>=40948`. Those are
below the certified baseline: `12566^(1/8)=3.25386576` and
`40948^(1/9)=3.25439527`, both < `3.2588407547461085`. Treat them as
intermediate non-K5 seed milestones only; a certified-baseline improvement
needs **d8 >= 12721** or **d9 >= 41455**. The listed d11 `440247` and d12
`1434696` do exceed their minimal thresholds (440246 and 1434689).

## Quantum targets

- **Upper (alpha* <= 10):** symmetry-reduced degree-4 NPA with exact `2×2`
  clique localizers; direct m=11 feasibility or exact/Farkas infeasibility;
  `CLARABEL`/high-precision conic solve; rational or interval dual certificate
  (zero float-only or SCS-only claims). A certificate must close the four
  blockers from prior SYNC_02: explicit-zero bloat, 552 missing zero rows,
  23 redundant inequalities, and max-p objective in the unreduced 4,957-var
  K-lift.
- **Lower (alpha* >= 11):** polish the corrected site-dependent GNS Gc
  (3.2636e-5) and d6 (2.5093e-6) leads; test local Hilbert dimensions
  d=7,8,9,10,11 (especially the Z7^2/Heisenberg-covariant d=7 case) and
  non-commuting projective representations. Any `<1e-12` survivor must be
  lifted to an exact cyclotomic/algebraic certificate over Q(zeta7) before
  claiming m=11.
- **Lean:** kernel-verify an O(M) spatial-bucket independence checker for d=5
  M=367, d=6 M=1120, d=10 M=134705 (and any new Pod-3 record); build an exact
  rational PSD/Cholesky Farkas verifier for Pod-1 dual certificates and Pod-2
  cyclotomic POVMs.
- **Upper-bound frontiers (Pod 4):** only mechanisms explicitly allowed by the
  brief that are not closed by Buckets 1–37/exp168–173: asymptotic spectrum /
  Strassen–Zuiddam–Vrana duals, higher-order Lasserre/Schrijver on C7^3,
  asymmetric subrank/slice-rank lifts. Do not re-run closed families.

## Surviving new claims

A lower-bound claim needs explicit integer coordinates in `Z7^d` (new Pod 3)
or an exact rational torus witness, verified by pinned
`checks/verify_lower_and_quantum.py`. A quantum upper claim needs a verified
CLARABEL/rational Farkas package; a quantum lower claim needs an exact m=11
POVM manifest passing the verifier. A Lean claim needs a compiled module with
`#print axioms` subset `{propext, Classical.choice, Quot.sound}`.
