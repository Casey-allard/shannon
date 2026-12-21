# Pod S — Phase 14 BLOCKER (task-113, tree-6be26c8968d658d3)

Pod `c7-pod-s`. Task: search codes in Q_H² (117649 vertices) for m=4 θ-tight
quotient Q_H=(1,1,2,3) with exact α=15; targets m≥226 or≥248, ceiling
floorθ²=299; seed 15×15 products; ILS/sym/row-fibre; report no gain.

## VERIFIED in Phase 14

1. G=Q_(1,1,2,3): 343v, degree80, edges13720, simple/symmetric/connected;
   adjacency matches Phase12 A_E_1123.npy (spectrum diff1.1e-13); inertia
   (113,230,0), λmin−17.2174396, λmax80. α(G)=15 exact (Phase12 Pod V MILP;
   witness [42,47,69,77,82,146,154,159,174,231,236,251,264,308,328] zero
   conflicts). θ(G)=17.3074561721845; θ′=θ (w4 corrected; w5 agrees 1.3e-13;
   w4 S_size field81 typo vs degree80 flagged).
2. G²: 117649 vertices, degree6400; θ(G²)=θ(G)²=299.548039152089; floor299.
   θ′(G²)=θ(G²) (X_G⊗X_G feasible, X_G≥0; no Schrijver improvement).
   Inertia (43705,73944,0), λmin−1314.6126, λmax6400; inertia bound43705,
   Hoffman20048.04; useless. α(C7^8) theta ceiling floorθ^8=14677 /49→floor299
   same. So 225≤α(G²)≤299.
3. Product baseline: A×A size225 zero conflicts (w2 checked25200 pairs, w5
   verified); lift H²-invariant code size49*225=11025 words in C7^8 verified
   independent. Targets: m226→11074, m248→12152; not reached.
4. w2 ILS/destroy-repair ~110s: best225; all225 single-removal greedy refills
   none>225; baseline row-fibre saturated/maximal (N_closed(A)=all343; outside
   neighbor counts 1:2,2:52,3:115,4:82,5:50,6:19,7:7,8:1). Search not
   exhaustive.
5. w3 structural: 46 sampled max independent sets; private rows for fixed a
   form clique; max independent subset in private rows ≤1 across46; reducing
   row by s recovers≤s ⇒ single-row reduction gain≤0 (46 sampled not all max
   sets). No construction>225.
6. w1: all maximal cliques14798 sizes7:4851,8:2058,9:3430,10:1715,11:1029,
   12:686,13:686,16:343; clique number16. Row-fibre clique LP upper321.5625;
   MILP120s incumbent310 (0:52,1:272,2:19), dual bound320 gap.03226; best
   row-fibre upper320 >225 and >θfloor299; scalar row counts only, no
   column/y constraints, incumbent not realizable code. No proof product
   optimal.
7. w5 audit pass true core_checks_pass true: G exact, α witness zero
   conflicts, product225 zero conflicts, lift11025 independent, θ match,
   w4 corrected θ′ accepted; residual S_size typo flagged; earlier buggy w4
   draft (θ′6797.59/19.8) removed/retracted.

## REMAINING BLOCKERS

### B1. Find code size ≥226 (strict gain) or ≥248 (new C7^8 record)
OPEN. Best remains product225. No construction>225; ILS ~110s limited,
structural moves single-row only; broader row-fibre/symmetry/multi-row
destroy-repair and C7^8-code/H²-invariant constructions not exhausted.
Ceiling299 huge gap74.

### B2. Upper bound below299 / exact α(G²)
Only θ(G²)=θ′=299.548 (floor299); inertia/Hoffman useless; row-fibre LP
321.56/MILP dual320 >299. Need stronger SDP/higher-order or full row-fibre
with column/y_xy constraints; exact α(G²)∈[225,299] open. No proof product
optimal (would need upper225).

### B3. Structural classification
All max independent sets of G not enumerated (46 sampled); single-row
private-neighbor gain≤0 only sampled; multi-row trades may exist. C7^8
H²-invariant code constructions beyond product/lifts not found; general
C7^8 records cannot simply project to invariant codes.

### B4. w4 residual typo
S_size field81 in w4 01_theta_prime.json (should80; D4 distinct coset images
incl0=81); theta′ result θ=θ′=17.307456 correct and matches w5; w4 README/
submission should note. Earlier draft retracted. Audit pass true otherwise.

### B5. No Θ claim
Corridor unchanged3.2588407547461085≤Θ(C7)≤3.3176672073940954; no finite-only
Θ claim; no new C7^8 record.

## Single most important blocker to carry forward

> **No Q_H² code of size≥226 found (best225 product, lift11025); upper remains
> θ² floor299, far from225; row-fibre clique bound320 too weak. Need larger
> ILS/symmetry/multi-row search or new H²-invariant C7^8 construction; any
> witness must be verified (225 pair checks etc).**
