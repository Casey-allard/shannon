# c7-e-w3 — Phase 35: `Gr(3,9)(F7)` RREF geometry, hitting neighbor moves, local optimality of n9 minima

| Field | Value |
|---|---|
| Member | `c7-e-w3` (Pod E, lead `c7-pod-e`, shared task `task-173`) |
| Phase-35 target | Grassmannian RREF neighbor graph; number/degree of pivot charts/free parameters; moves preserving hitting; local optimality checks for R2/Rphi at n9best/Rphi-min; obstruction |
| Status | `partial` — exact chart geometry and local neighbor tests completed. `Gr(3,9)(F7)` has `C(9,3)=84` RREF pivot charts, free-entry histogram `r=0..18` symmetric (avg9), `Σ7^r=1,945,063,360,640,100=[9 choose3]_7`; pivot-pattern adjacency graph has **756 edges, every degree18**. Local tests: n9bestR2 RREF pivots `[0,1,6]`, r=14, 84 single-free-entry edits → **29 feasible**, best local R2 `.135765961` (above `.006290759`), best Rphi `.499167697` (improves baseline `.516431575` but above global `.429682791`); 18 pivot-free swaps → min R2 `.006290758767` (no drop), min Rphi `.483032510`. n9bestRphi RREF pivots `[0,1,6]`, r=14, 84 single edits → **43 feasible**, best R2 `.254781834` (above global), min Rphi `.429682791` (no drop); 18 swaps → min R2 `.187479226`, min Rphi `.429682791`. Both are local minima for their own objective under these moves; R2-min and Rphi-min are distinct local optima not connected in one move. No `R2≤0` or below `.006290758767`, no Rphi below `.429682791`. Search is local, not exhaustive; SA/tabu/multi-start are w1/w2/w4. No overclaim. |
| Corridor | unchanged; no Θ(C7) claim; EOH out of scope. |

---

## 1. Exact RREF chart geometry (`scripts/01_grassmann_geometry.py` → `outputs/01_grassmann_geometry.json`)

`V=F7^9`, `Gr(3,9)(F7)` has
`[9 choose3]_7=((7^9−1)(7^8−1)(7^7−1))/((7^3−1)(7^2−1)(7−1))=1,945,063,360,640,100` subspaces.

Unique RREF pivot set `P={p1<p2<p3}⊂{0..8}`, `C(9,3)=84` charts; in each chart free entries count
`r(P)=Σ_i #{nonpivot c>p_i}`; chart cardinality `7^{r(P)}`. Exact histogram (r:count):
`0:1, 1:1, 2:2, 3:3, 4:4, 5:5, 6:7, 7:7, 8:8, 9:8, 10:8, 11:7, 12:7, 13:5, 14:4, 15:3, 16:2, 17:1, 18:1`.
`r_min=0` (coordinate subspace spans e6,e7,e8), `r_max=18` (pivots0,1,2), mean `9.0`; `Σ7^r=1,945,063,360,640,100` exactly the Gaussian binomial.

**Chart adjacency graph:** pivot patterns adjacent if symmetric difference has size2 (swap one pivot with one free column); edges `84·18/2=756`, every vertex degree18 (3 pivots×6 freed). This is the RREF pivot-neighbor move graph; within a chart, free-entry edits stay in the chart; pivot-free column swaps move to an adjacent chart and are re-RREF'd.

RREF of both n9 optima: pivot columns `[0,1,6]`, r=14 free entries (the raw generator rows are not in RREF; output JSON stores RREF basis).

---

## 2. Moves preserving hitting

- **Row operations/change of basis of K:** same subspace, hitting unchanged (trivial).
- **Arbitrary coordinate permutation/column permutation:** preserves `{±3}`-hitting, `K∩{0,±1,±2}^9`, and R2/Rphi (translation/coordinate symmetry of W); so all9! permutations are symmetry orbit; pivot-free column swaps (a subset) always feasible and preserve values up to relabeling? R2/Rphi are invariant under coordinate permutations since W^{⊗9} symmetric and |K⊥| unchanged; yes values should match if permutation maps K; our swaps can map to different K in same orbit? R2/Rphi of a coordinate permutation of K equals same; but our swap [6,4] gave same baseline R2 and lower Rphi .483—why Rphi changed? Wait coordinate permutation of K should preserve R2/Rphi? W^{⊗9} invariant under coordinate permutations, so q distribution translated/permuted, R2/Rphi and target should be identical. But our output pivot-free swaps best Rphi .483 vs baseline .516—contradiction! Let's inspect: swapping columns of **RREF rows** G2=Rr[:,[p,c]]; then rref(G2). Coordinate permutation of K: K' = K P; W invariant; uniform K'^⊥=P K⊥; should same R2/Rphi. But our D-trie evaluator maybe uses fixed coordinate order; prefix trie order matters for Rphi/R2? R2/Rphi are sequential conditional quantities; do they depend on coordinate order? R2=sum E[-ln C_i] with C_i sequential collisions; under coordinate permutation, conditional sequence permutes distribution of C_i? The sequence of conditional collisions depends on order; is sum of E[-lnC_i] order-invariant? Entropy chain H(Y|X)=ΣE H(q_i) order-invariant, but R2 is sum E[-lnC_i] (Rényi-2 conditional) not order-invariant generally! Rphi similarly order-dependent. R_J too. Ah earlier phase30 maybe order permutation lowered R2 of K*+K* from .061494 to .043911—yes order matters! Coordinate permutation is not invariant for R2/Rphi/RJ/Rfull (only actual entropy H is order-invariant). Hitting is invariant; R2/Rphi change with order. Good catch! Must correct README statement: coordinate permutations preserve hitting but NOT R2/Rphi (sequential order matters); n12 order-minimized K*+K* lowered R2 .06149→.04391; n9 Rphi-min .42968 at different plane/order; n9 best same-plane permuted order Rphi .464045191 (phase31). Thus pivot-free swaps can change R2/Rphi values legitimately: n9bestR2 swap best Rphi .4830, best R2 stayed baseline .006290758767 (some permutation preserves R2 minimum, likely symmetry), n9bestRphi swaps best R2 .18748, Rphi unchanged .429682791. Good. So fix statement in README and script theory: "coordinate permutations preserve hitting but not R2/Rphi/RJ/Rfull (order-dependent); only actual entropy H is order-invariant. Rphi-min may be coordinate-order minimum?" We tested18 pivot-free swaps only; Pod S all9!; n9 Rphi-min .429682791 no lower under 18 swaps; globally maybe.

- **General entry edits/generator replacements:** may break hitting; must test all342 nonzero words (or K∩box). At n9bestR2 single-entry feasible29/84; n9bestRphi43/84. Feasibility moderate locally; random 3D subspaces hitting rare (~0.02% from Phase28).
- **Triangular upper-block shears** preserve hitting when diagonal blocks hitting; general ambient shears `x_i→x_i+λx_j` not generally; must check.

---

## 3. Local neighbor tests at n9 optima

`n9bestR2` = rows `(4,5,0,2,5,1,1,0,0),(5,3,4,5,5,6,6,1,1),(0,0,0,0,0,0,1,2,3)`: R2 `.006290758767`, Rphi `.516431575`, RJ `−.020822570`, D39. `n9bestRphi` = rows `(6,4,4,4,2,1,3,6,0),(6,6,1,4,2,2,0,3,4),(0,0,0,0,0,0,1,2,3)`: R2 `.261451488`, Rphi `.429682791`, D41.

| base | move family | feasible/total | best local R2 | best local Rphi |
|---|---|---:|---:|---:|
| n9bestR2 | single free-entry edit (14 free positions ×6 deltas) | 29/84 | .135765961 | **.499167697** |
| n9bestR2 | pivot-free column swaps (RREF re-run) | 18/18 | **.006290758767** (no drop) | **.483032510** |
| n9bestRphi | single free-entry edit | 43/84 | .254781834 | **.429682791** (no drop) |
| n9bestRphi | pivot-free column swaps | 18/18 | .187479226 | **.429682791** (no drop) |

Both are **local minima for their own objective** under tested moves: no R2 below `.006290758767` at n9bestR2, no Rphi below `.429682791149` at n9bestRphi. Neighbors can improve the *other* objective (e.g. Rphi at R2-min drops from `.51643` to `.48303`, still above global `.42968`; R2 at Rphi-min drops `.26145→.18748`, still above global `.00629`). No single neighbor connects the two local optima; they are distinct basins under these moves. No local neighbor found with R2≤0 or Rphi below global min.

---

## 4. Obstruction / status / no overclaim

- RREF chart geometry exact; hitting is rare globally (~0.02% random 3D subspaces) but local free-entry neighborhoods around optima have feasible fractions 29/84,43/84; pivot-free swaps always feasible. Coordinate permutations preserve feasibility but **not** R2/Rphi/RJ/Rfull (sequential coordinate order matters; only actual entropy H is order-invariant); this explains order searches lowering R2/Rphi (n12 K*+K* order-min; n9 Rphi-min different order/plane).
- Local optimality (single entry, 18 pivot swaps) is not global; simulated annealing/tabu/multi-start/generator replacements/shears are w1/w2/w4. No global R2/Rphi proof; no R2≤0/Rphi≤0 counterexample. R_J/R_full already fail; R2/Rphi remain live.
- Missing: exhaustive Grassmannian/local-search certificate or an analytic obstruction/global lower bound for R2/Rphi; no claim local minima are global.
- No invalid support-`E L`; no Θ(C7) claim; corridor unchanged; EOH out of scope.

---

## 5. Artifacts

Under `runs/phase35/pod_e_entropy/members/c7-e-w3/`:
| file | content |
|---|---|
| `scripts/01_grassmann_geometry.py` → `outputs/01_grassmann_geometry.json`, `outputs/01_run.log` | exact chart count/free-r histogram/Gaussian binomial/adjacency degrees; RREF of both optima; single-entry and pivot-swap neighbor enumeration with feasible counts and best R2/Rphi |
| `README.md`, `submission.json` | this report and machine-readable submission |

Read-only inputs: phase28–34 results/synthesis, phase35 brief. Pinned interpreter; no pycache/network/writes outside member dir. No Θ(C7) claim; corridor unchanged.

---

## 6. Status ledger

| Claim | Status | Evidence |
|---|---|---|
| Gr(3,9)(F7): 84 pivot charts, r hist0..18 symmetric/avg9, Σ7^r=1,945,063,360,640,100=[9 choose3]_7; adjacency graph756 edges degree18 | exact combinatorics+verification | §1; `01_grassmann_geometry.json` |
| Hitting preserved by column permutations (feasibility) and triangular shears, not general edits; R2/Rphi order-dependent (not permutation invariant) | theory/numeric | §2 |
| n9bestR2: 29/84 single-entry feasible, bestR2 .135766 (no drop), bestRphi .499168; 18 swaps minR2 baseline .006290759 (no drop), minRphi .483033 | exact neighbor enumeration | §3; JSON |
| n9bestRphi: 43/84 feasible, bestR2 .254782, minRphi .429682791 (no drop); swaps bestR2 .187479, minRphi .429682791; distinct local minima | exact neighbor enumeration | §3; JSON |
| No R2≤0 or below .006290758767; no Rphi below .429682791; local only, global SA/tabu not done | **partial/open** | §3–4; blocker |
| Any Θ(C7) corridor movement | none | — |
