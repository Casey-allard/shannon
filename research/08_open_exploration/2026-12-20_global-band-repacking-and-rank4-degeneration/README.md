# Global band CP-SAT repacking + rank-4 degeneration tensors

Status: active (first probe). Created 2026-12-20 after closing
`2026-12-19_discrete-torsion-flux-lp` as non-liftable/superseded.

## Archived closure

The torsion-flux C7^3 LP was closed unconverged; all dependent subtests were
dropped. Final d=8 |H|=49 linear-quotient best archived as M=10633 (217 cosets,
|H|=49, 0 conflicts, 0 duplicates, 10633^(1/8)=3.18663247), below Pow8Lower.lean
M=12119 (3.2392). No further linear |H|=49 searches.

## Track A — d=6 global 2-slice band CP-SAT

Seed: verified d6 M=1109, coordinate-0 slice counts
[165,156,161,156,165,152,154].

`checks/d6_band_repack.py` freezes the five slices outside an adjacent pair,
removes all 2-slice vertices conflicting with the frozen set, and solves the
exact maximum independent set on the remaining band with CP-SAT (32 workers).
Within-slice and cross-slice conflict edges are included exactly.

| band | candidates | CP-SAT 300 s | objective bound | outcome |
|---|---:|---:|---:|---|
| (5,6) | 3712 | FEASIBLE 306 | 308 | known band 306; not proven tight; target>=307 run UNKNOWN |
| (6,0) | 4254 | FEASIBLE 319 | 322 | matches original band; no improvement |

The (5,6) band has within-slice edges 43993 and 44027, cross edges 49054.
The targeted constraint `band>=307` on (5,6) returned UNKNOWN after 300 s.
No new M>=1110 witness was found. (4,5) and 3-slice band were not run; d7
global multi-fiber repacking was not run.

## Track B — rank-4 degeneration 3-tensors

Not started in this round. No pre-gate numbers are claimed.

## d6 three-slice band setup

With slices 0-3 frozen, the (4,5,6) band has 20732 candidates after conflict
filtering (per-slice 2061,16807,1864; original band471). The symmetric
(5,6,0) band has 20773 candidates (1848,16807,2118). No CP-SAT solve was run on
these 20k-candidate bands yet.

## Track A d7 local fiber-neighborhood probe

Fiber support of M3670: 10 base cells in C7^2, each with 367 points in C7^5.
After freezing all other vertices and freeing a base cell plus neighboring empty
fiber cells, the allowed base cells are pairwise adjacent in C7^2:
single center -> 16807 candidates (one full C7^5 fiber); cross5 -> 50421 across
3 allowed cells; 3x3 box -> 67228 across4 allowed cells. All allowed base cells
form a C7^2 clique, so any independent set projects injectively to C7^5 and
has size <=367; these neighbor-fiber freeings cannot beat M=3670.
`checks/d7_fiber_candidates.py` is the reproducible check. A non-clique
2-4 fiber global release was not completed.

## d6 three-slice (4,5,6) CP-SAT result

Corrected full-edge model (all 728 offsets with i<j; 3,081,671 conflict edges,
20,732 candidate vertices, 32 workers, 240 s):
**FEASIBLE band=471 = original band, full M=1109; objective bound=705.**
No improvement and no optimality proof. A preliminary run with a broken
symmetry-halved offset filter wrongly reported OPTIMAL 10229; that invalid run
was discarded and is not a result.

## Remaining d6 band probes

- Two-slice (4,5), 4124 candidates, 300 s: FEASIBLE band317 (original), bound321. No improvement.
- Targeted three-slice (4,5,6) with constraint band>=472: UNKNOWN after300 s, bound706.
Thus all three under-packed adjacent pairs were tested: (5,6)306,bound308; (6,0)319,bound322; (4,5)317,bound321. None proved tight or improved.

## d7 neighborhood release screen (1-3 occupied fiber neighborhoods)

For freeing the radius-1 base-cell neighborhood of r=1,2,3 occupied fibers,
the surviving allowed base-cell graph was screened for its largest independent
set:
- r=1: max alpha_base=1
- r=2: max alpha_base=2 (45 pairs)
- r=3: max alpha_base=3 (120 triples)
No such local neighborhood release has alpha_base>r; the largest base code
remains the original r occupied cells. This is a strong obstruction to
improving M3670 via these local fiber-neighborhood releases, though not a full
product-graph proof for every r-particle configuration.

## Track B — rank-4 tensor track stopped by prior theorem (A29.1/F09)

Prior repo result (Socratic Step19 review, Thm A29.1): complex-phase-weighted
clique-support 3-tensors have CVZ F_{1/3}=N exactly after GL-scaling for C5,
C7, C7bar regardless of phase; compressed d-dimensional tensors give d=xi(G)
(3,4); unstable W-state tensor has F=1.8899 but subrank 1. The F09 ledger marks
border-rank/Strassen/CVZ/non-polystable degeneration as killed or theta-tight.
No new rank-4 boundary/degeneration tensor was constructed; no pre-gate numbers
(F(C5),F(C7),F(C7bar)) are claimed. The track is stopped on prior-art saturation.

r=4 radius-1 neighborhoods (210 clusters) gave max alpha_base=4 and no surviving
base independent set of size 5 (max active cells13). So all r<=4 local
fiber-neighborhood releases have alpha_base<=r; no such local release improves
the base code. Commit with extended d7_cluster_screen.py.

## Exhaustive 4-cell base-quotient screen (d7)

Over all C(49,4)=211876 4-cell free sets, 129625 contain at least one occupied
fiber. Using the base-cell quotient (a base cell is active iff no frozen
occupied fiber is adjacent to it), every such F has alpha(active_base) <=
|F cap O|. No arbitrary 4-cell base release has a larger independent base
code than the freed occupied fibers. This ignores possible partially allowed
fibers adjacent to frozen support, so it is not a full CP-SAT refutation.
