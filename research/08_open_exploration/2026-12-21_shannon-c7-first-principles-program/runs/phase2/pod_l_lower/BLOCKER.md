# Pod L — PHASE 2 BLOCKER: theta-tightness of the 49-vertex graph Q

**Pod:** `c7-pod-l`; **tree/task:** `tree-6be26c8968d658d3`, `task-58` (`solve-p2-l`).
**Status:** all eight `Q_H` are isomorphic to one graph `Q` (`H=⟨(1,2,3)⟩`);
**`Θ(Q)=θ(Q)` remains undecided.** No strict upper obstruction, no all-n
construction, no corridor movement.

---

## 1. The single undecided question

> **Q★.** Is `Θ(Q) = θ(Q)` for the 49-vertex graph `Q=Cay(Z7²,S_H)`,
> `H=⟨(1,2,3)⟩`, `S_H=π({−1,0,1}³\{0})`, `|S_H|=26`,
> `θ(Q)=θ(C7)³/7=5.216754752740535`, `α(Q)=4`?

- **If yes:** `Θ(C7) ≥ (7·Θ(Q))^{1/3} = θ(C7)` via the coset weighted lift,
  hence **`Θ(C7)=θ`** (with the known upper bound).
- **If no (`Θ(Q)<θ(Q)`):** this particular equality target is refuted; it
  does **not** by itself prove `Θ(C7)<θ` (only that the coset block system
  is not θ-tight).
- Equivalence of thresholds: `Θ(Q)≥θ(Q)` ⇔ `Θ(C7)≥θ`; to beat the certified
  `C7` lower checkpoint `B=3.2588407547461085` through Q requires
  `Θ(Q) ≥ B³/7 ≈ 4.9438`; current lower bound is `√20≈4.4721`.

---

## 2. Proved/established structure (Phase 2)

| id | statement | evidence |
|---|---|---|
| P2-1 | All eight `Q_H` are GL(2,7)-isomorphic to `Q_{1,2,3}` (one class; stabilizer order 6); `Q` is a normal Cayley graph on `Z7²`. | lead `lead_qh_bounds.json`; w3/w4/w5 |
| P2-2 | `49` vertices, `637` edges, `26`-regular, connected, diameter 2, vertex-transitive, `3038` triangles; `Aut(Q)=Z7²⋊C6` order 294; rank-11 symmetric translation association scheme. | w3 `q_structure.json`; w4 |
| P2-3 | Spectrum (11 distinct values, exact in cubic Galois groups) `26^1,10.344814283^2,2.740938811^6,1.801937736^6,0.445041868^6,−0.829084811^2,−1.246979604^6,−1.515729472^2,−2^6,−2.335125604^6,−6.405813207^6`; not SRG, edge-regular, distance-regular, PDS, Paley(49), or a 7-vertex product. | w3; w5; lead |
| P2-4 | `S_H` is union of 21 affine cube frames; 168 matrices `M∈GL(2,7)` with `M(B2\{0})⊆S_H`; `T=S∪{0}` is a bijective cube image with nonuniform difference distribution. | w5 |
| P2-5 | `α(Q)=4` exact (735 maximum 4-sets, independent-set counts `1,49,539,1372,735,0,0`); `ω(Q)=8`; `8≤χ(Q)≤15`; Hoffman bound 9.686066. | w4; w5; lead |
| P2-6 | `θ(Q)=θ(C7)³/7=5.216754752740535` exact; rational upper cert `437986921/83956736=5.216816921` exact PSD for `H0`; CLARABEL SDP matches to 4.2e−8. | w4; Pod V audit |
| P2-7 | Delsarte LP bound = `θ(Q)` (5.216754752740533); Schrijver `θ′=θ(Q)` on Q and `θ′(Q^n)=θ(Q)^n` all n; complement `θ=49/θ(Q)=9.392812644`; fractional clique cover 6.125. | lead; w2 |
| P2-8 | `θ(Q²)=θ(Q)²=27.214530150240957`; symmetry-reduced LP (66 orbits, 45 free variables) primal/dual equal to 1.8e−12; unique invariant vertex. | w3 `q_squared_lp.json`; w2 |
| P2-9 | `α(Q²)∈[20,27]`: verified 20-set (non-product; projection sizes 17×10); upper theta floor 27; corrected MILP timed out. | w5/w1; w4 audit |
| P2-10 | `α(Q³)∈[80,141]`: product `20×4=80` verified; direct greedy 56; theta upper 141. | w1; w5 |
| P2-11 | `Θ(Q)≥√20=4.472135955` all-n (via `W₂^k`); coset lifts give verified 980-word `C7^6` code rate 3.151647805 and 27440-word `C7^9` code; linear lines rates ≤`√7` or `7^{1/3}`; no family approaching `θ(Q)`. | w1; w5 |
| P2-12 | Homomorphisms: `C7²↠Q` bijective (168 maps), `C7³↠Q` quotient; `Θ(Q)≤Θ(C7)²` and `≤Θ(C7)³/7`; no `Q→` triangle-free/C7^m; no surjective `Q↠C7^m`; all line quotients degenerate. | w5 `q_maps.json` |
| P2-13 | Umbrella/Fourier defect identity for Q (flat rep rank 17, handle `1/√θ(Q)=0.4378242272`); optimal invariant dual w values `49^1,25.270744^2,14.024205^6,11.246539^6,2.227515^2,0^32`; finite defects: max4-sets `δ=0.23324, φ∈[0.093,0.128]`; 16-set Q² `δ=0.41208, φ=0.05912`. | w3 `q_theta_defect.json` |
| P2-14 | Haemers probes: const-diag `(rank A,rank(A+I))=(42,49),(49,30),(49,49),(49,49)` for F2,F3,F5,F7; local-search ranks 49,40,45,46; F2 CSP rules out symmetric rank-5 ansatz; fractional Haemers not implemented. | w2 |

---

## 3. What is missing / exact blockers

1. **No multiplicative upper bound below `θ(Q)`.** Every standard screen
   (Lovász θ, Schrijver θ′, Delsarte LP) equals `θ(Q)`; fractional clique
   cover is worse (6.125); Haemers explicit ranks ≥30, and only a symmetric
   F2 rank-5 ansatz was ruled out. **Fractional Haemers** (or another new
   multiplicative functional) is the main untested upper route.
2. **No all-n lower construction approaching `θ(Q)`.** Current best is
   `√20=4.4721` (product of the verified 20-set in `Q²`); threshold to beat
   certified `C7` baseline is `4.9438`, equality threshold `5.21675`.
   Finite `α(Q²)∈[20,27]`, `α(Q³)∈[80,141]` exact values open.
3. **Analytic gap:** uniform umbrella/Fourier-defect lower bound on Q (same
   difficulty as the C7 lattice Fourier-defect gap).
4. **Computational:** corrected MILP for `α(Q²)` timed out (1672 vars,
   444,588 edges, 889,176 nonzeros); SDP/LP values numerical (`~1e−12`);
   rational PSD certificate only for `θ(Q)` upper; no symmetry-reduced/CP
   exact `α(Q²)` determination.
5. **No reduction:** no known-graph capacity theorem applies; no smaller
   quotient or product decomposition; no hom to a triangle-free theta-tight
   graph; `Q` is non-perfect so Phase-1 perfect no-go does not apply.

**Bottom line.** The single missing item is Q★ (`Θ(Q)=θ(Q)` or a strict
multiplicative upper obstruction). Positive ⇒ `Θ(C7)=θ`; negative ⇒ refutes
the Q target only. No finite-only claim is made.
