# Submission — c7-pod-s/c7-s-w4, Phase 4 (task-68)

**Scope:** `runs/phase4/pod_s_spectral/w4_quotient_corners/` only. Prior phase dirs read-only.

## Bottom line

No asymmetric/weighted-type/quotient corner mechanism produced a C1–C4 admissible corner or a valid monotone multiplicative functional below `theta(Q)`. All escapes reduce to Kbar2 forcing, exact λ/product thresholds, or the wrong direction of the covering inequality.

## Q calibration (independent)

`Q=Q_H=Q_{<(1,2,3)>}` on Z7²: 49 vertices, 637 edges, 26-regular, Qbar 49 vertices/539 edges/22-regular; vertex-transitive under Z7² translations; α(Q)=4 (HiGHS MILP witness verified), ω(Q)=8=α(Qbar) (HiGHS), θ(Q)=5.216754752740535 (CLARABEL 5.216754757, SCS 5.216754753; exact θ(C7)³/7), θ(Qbar)=9.392812643580507 (exact 49/θ(Q)), θ(Q²)=27.214530150240957, fractional clique cover=49/8=6.125, α(Q²)∈[21,23] recorded.

## Exact asymmetric-corner results

1. **Kbar2 forcing / Qbar asymmetry.**
   - Wrong-side `TH(G)`: f(Q)=θ(Qbar)=9.3928126≥4 (passes at Q), f(Qbar)=θ(Q)=5.2167548<8=α(Qbar) (fails).
   - Wrong-side `VP(G)`: f(Q)=49/4=12.25, f(Qbar)=49/8=6.125<8.
   - Antiblocker `C_theta(G)*`: same as TH wrong side; f(Qbar)=5.21675<8.
   - All fail already at Kbar2 (`f=1<2`); Qbar gives additional exact α-witnesses.

2. **`C_λ(G)=conv(TH(Gbar) ∪ λ VP(G))`**, vertex-transitive formula `f_λ(G)=1/max(1/θ(G), λα(G)/n)`:
   - Q: `λ_Q = 49/(4θ(Q)) = 2.3482 > 1`, so `f_λ(Q)=θ(Q)` for all λ≤1 (set can enlarge: at λ=1 an independent-set indicator of Q is outside TH(Qbar)).
   - Qbar: `λ0 = θ(Q)/8 = 0.6520943`; for λ>λ0, `f_λ(Qbar)=49/(8λ)<θ(Qbar)`. Kbar2 forces λ≤0.5.
   - Product: `f_λ(Q)f_λ(Qbar)≥49=α(Q⊠Qbar)` (diagonal verified independent) iff λ≤λ0.
   - Exact conflict: lowering Qbar needs λ>0.6520943; Kbar2 allows λ≤0.5. Thus every Kbar2-admissible λ leaves Q and Qbar values unchanged; every λ lowering Qbar violates product. λ=1 gives Qbar `49/8=6.125<8` invalid and product <49.

3. **Tensor-root sets `D_k^A,B`**: sup geo on Q=1/θ(Q) (value 5.21675 if convex), on Qbar 1/θ(Qbar)=9.39281; never below θ; axiom/convexity status as Phase 2.

4. **Quotient/coset mechanism (b): negative upper bound.**
   - Verified `π:C7³→Q` is a 7-fold covering map (H=< (1,2,3)>, H∩D3={0}, π(D3)=S_H, closed neighborhood bijection). Preimage of a Q 4-independent set is a 28-independent set in C7³ (0 conflicts; recorded α(C7³)=33).
   - `α^H(C7^{3n})=7^n α(Q^n)` ⇒ `Θ(C7)^3 ≥ 7 Θ(Q)` ⇒ `Θ(Q) ≤ Θ(C7)^3/7`: lower-bound direction for C7, wrong for upper-bounding Q.
   - `θ(C7)^3/7=θ(Q)`; θ and fractional clique cover satisfy `f(Q)=f(C7)^3/7` (equalities); `H_f(Q)≤49/8=H_f(C7)^3/7`.
   - H-invariant code rate is exactly Θ(Q) (tautological/unknown); weighted theta on cover =θ(Q). No all-graph monotone multiplicative functional built.

5. **Weighted-type corners (c):** no P-dependent enlargement satisfying P1–P4 constructed; uniform type falls under Kbar2 λ thresholds; weighted coordinate is w2.

## Calibration gates

- C5: θ=√5; `C_λ(C5)=√5` for λ≤1; no new C5-tight corner.
- G27: θ=9; `C_λ` window [9/14,3/4] passes G27≤7 but violates Kbar2/product; tensor roots 9>7.
- C7 ladder: α 3,10,33; θ 3.3176672, 11.0069157, 36.5172833; no admissible operation changes values.

## Files

`README.md`, `submission.md`;
scripts: `01_q_calibration.py`, `02_q_corners.py`, `03_quotient_mechanism.py`, `04_q_corner_ledger.py`;
outputs: `01_q_calibration.json`, `02_q_corners.json`, `03_quotient_mechanism.json`, `q_corner_ledger.json`.

## Single most important missing lemma / falsifier

To separate Q below θ(Q) one still needs a C1–C4 corner family with `C(Q)⊋TH(Qbar)`, `C(Qbar)⊊TH(Q)` and C5 tight (avoiding Kbar2 forcing), or an all-graph monotone multiplicative functional with `f(Q)<θ(Q)`. The exact falsifiers for the natural mechanisms are: Kbar2 forcing at `(λ,λ)`, the product bound `f(Q)f(Qbar)≥49` at `λ0=θ(Q)/8`, Qbar α=8 for wrong-side/antiblocker operations, and the covering inequality direction `Θ(C7)^3≥7Θ(Q)`. Tensor-root `D_2^A(Q)` could resolve the functor-level C5 rigidity question if convexity/C4/C2-right/C3 hold, but its value is still θ(Q).
