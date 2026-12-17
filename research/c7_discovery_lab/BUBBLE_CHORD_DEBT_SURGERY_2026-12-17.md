# BUBBLE CHORD-DEBT SURGERY ON THE 34-STATE TRELLIS (2026-12-17)

## The 34-state starting point

Captured the exact Stage17 34-state primitive trellis: 34 states, 64 edges, sound (synchronized confusion DAG), exact Perron root 3.2144679503. Edges in `checks/trellis34_edges.json`.

## Exhaustive simple chord-debt insertions

- **One edge added at any (u→v,label):** 34×34×7=8092 candidates (64 existing); no candidate that is both sound and raises rho. (all candidates tested with the Stage17 sync-confusion verifier).
- **One new state plus a length-2 detour** u→new→root: 1666 candidates (u∈34, two labels 7²); `any sound = 0`.
- **A standalone new root→root path** of length 1,3,4 via new states: 7+343+2401 candidates, `sound=0`. Length2 was already included in the detour scan.

Thus no small direct chord-debt add-on exists to the current best 34-state trellis.

## New Bell-catalytic compatibility graph H=J(6,2)

The Stage17 catalytic theorem permits (E\in\mathcal{I}(\bar H\boxtimes C_7\boxtimes H)). The full Bell Johnson graph H=J(6,2) (15 vertices, α=3, θ=3, complement θ=5) was not among the 12 H candidates screened in Round 4 (they screened L(K5), not J(6,2)). It gives θ-bound θ(C7)·θ(H)·θ(Hbar)=3.317667·15=49.765.

- Built the 1575-vertex conflict graph: (u,a,v) conflicts with (u',a',v') iff u=or~Hbar u', a=or~C7 a', v=or~H v'. It has 148050 conflict pairs.
- CP-SAT (300 s, 8 workers): **FEASIBLE independent set size 45**, CP upper bound 51 (the θ ceiling is 49.765).
- The 45-edge automaton M_E (15 states) has eigenvalues with ρ=3.0 (slightly irregular; 5 SCCs); it is maximal (0 allowed additions) and an exhaustive 1-swap search over all 45×candidate pairs cannot increase ρ above 3.0.
- Scripts: `checks/bubble_catalytic_J62_alpha.py`, log `checks/bubble_catalytic_J62.log`, `checks/bubble_catalytic_J62_1swap.py`.

## Where this leaves the attempt

Direct small chord-debt attachments to the 34-state trellis are exhausted. The only new viable target is the **J(6,2)-catalytic automaton**: the size-45 independent set exists but is spectrally weak. Next computation is a Perron-reweighted CP-SAT: maximise (u^T M_E v) to find a size-49 (or balanced) independent set; a 15-state set with 49 edges would have average row 3.267 and can reach the desired 3.25884+ if balanced.

## Perron-reweighted CP-SAT follow-up (same day)

- Built the linear objective (u^T M_E v) from the leading left/right Perron eigenvectors of the 45-edge set and solved the weighted independent-set CP-SAT in the 1575-vertex conflict graph. Status **OPTIMAL for the weighted objective** (objective 37626, 191 s), returned a 45-edge set with **rho = 3.0 exactly**, row sums `[0,0,6,0,3,0,6,0,3,6,0,3,6,9,3]`.
- The reweighted LP did not move off the vertex-transitive baseline 3|V(H)|=45; the result is consistent with catalytic rigidity of this J(6,2) candidate. Files: `checks/bubble_catalytic_J62_perron.py`, `.log`, `bubble_catalytic_J62_perron_result.json`.
- Next Bell-family catalyst: delete/flag one J(6,2) state or use a lift of J rather than the full vertex-transitive graph; the full J appears stuck at rho3.

