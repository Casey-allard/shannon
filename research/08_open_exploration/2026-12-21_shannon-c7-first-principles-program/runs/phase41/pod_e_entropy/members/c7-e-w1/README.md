# c7-e-w1 — Phase 41: full P6 sparse face matrix verified; first HiGHS LP timed out (no vertex)

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 41 (`task-191`) |
| Target | Locate/verify full n6 face matrix; known crystal feasibility/baseline; HiGHS random-objective LP vertices; evaluate R2/Rphi |
| Status | **Matrix and known-crystal baselines verified; no LP vertex obtained.** Sparse face equality `A=Wsel^{⊗6}` shape `(15625,117649)`, `nnz=11,390,625`, rank5^6=15625, `b=θ^{-6}1`; K* and lead K uniform crystals satisfy `A p=b` to `8.7e−19`, sum1, support2401, and reproduce D-trie values. First HiGHS random-objective LP (seed4101, bounds≥0, presolve) ran **>180 s with no status/vertex** and was killed; no objective/support/R2/Rphi of any LP vertex. Baseline-orbit pairing flag recorded. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase40.md](README_phase40.md), [README_phase39.md](README_phase39.md).
Natural logs.

---

## 0. Outcome in one screen

1. **Exact sparse P6 face matrix located/derived and verified:**
   `W1=tensor_W(u1,1)` 7×7 has rank5; choose `Wsel=W1[:5,:]` (rank5).
   `A=Wsel^{⊗6}` is `15625×117649`, `nnz=11,390,625` (each row 3^6=729
   nonzeros), built sparse CSR in `.33 s`. Rank `5^6=15625` by tensor
   independence of Wsel rows. RHS `b=θ^{-6}·1` (`.00074989952619577`).
   Since rows of `A` span rowspace of `W^{⊗6}` and the uniform point
   `p0=7^{-6}1` satisfies `A p0=b`, constraints `Ap=b,p≥0` are equivalent to
   full face `W6 p=θ^{-6}1,p≥0`; sum p=1 is implied by the constant mode.
   This matches independent w5 matrix `R=W1[:5,:], A=R^{⊗6}` shape/nnz/rank.
2. **Known n6 crystals feasible:**
   - K* rows `[[4,2,1,4,3,0],[4,3,1,1,0,2]]`, K⊥ support2401, sum1,
     `A p=b` residual `8.67e−19`; D-trie D=11:
     `R2=.0307471079749511`, `R_phi=.328194578472768`,
     `R_J=−.020398119959694`, `R_full=.048171111078547`,
     `H−L=.588069270740904`.
   - lead K rows `[[1,1,2,4,6,4],[5,3,2,1,5,6]]`, support2401, sum1,
     residual `8.67e−19`; D=13:
     `R2=.190253473026168`, `R_phi=.328820050559287`,
     `R_J=.105648766899413`, `R_full=−.065347000818146`,
     `H−L=.588069270740905`.
   These match prior Phase27/28 values exactly.
3. **Baseline orbit flag:** the brief/lead pairing `R2=.030747107975` (K*)
   with `R_phi=.296847404346` mixes different n6 orbits: K* Rphi is
   `.328194578473`; `.296847404346` is the n6 R_phi-minimum at another orbit
   recorded in prior phases. Similarly n6 R2-min `.0219554322`/Rphi
   `.327422050` is another orbit; not conflated here.
4. **First HiGHS LP attempt failed by timeout (no result):**
   random Gaussian objective seed4101, variables117649, equalities15625,
   bounds `p≥0`, method `highs`, presolve True. After 60 s still running
   (moved to background); waited another120 s with no output/status; killed
   at `≥180 s`. No objective, support, vertex, or LP R2/Rphi. No memory
   measurement; CSR A about140MB (`nnz11.39M` data+indices). No claim of
   infeasibility or unboundedness; only timeout/practical cost.
5. **Consequences:** w1 has verified matrix/known crystals and exact LP
   setup, but **no random objective vertices**; w2/w4 vertex scanning not
   performed; no n6 drop or counterexample; no R2/Rphi evaluation of any
   sampled vertex. w5 also reports no sampled vertices in other members.
   No proof; no unconditional Theta claim; EOH out of scope.

---

## 1. LP formulation

```
W1 = I + u1*A_C7 (7x7); rank(W1)=5; Wsel=W1[:5,:] (5x7, rank5)
A = Wsel ⊗ Wsel ⊗ ... ⊗ Wsel (6 factors): shape (5^6,7^6)=(15625,117649)
nnz = 5^6 * 3^6 = 11,390,625
b = θ^{-6} * ones(15625)
LP: minimize c^T p  s.t. A p = b, p >= 0
```
For any p in the face, `W1^{⊗6}p=θ^{-6}1`; conversely selected rows span
all rows, and uniform point p0 gives same RHS so solution sets coincide.
`sum p=1` follows from constant-mode row combination; verified at known
crystals (sum1). Random objective c~N(0,1) in `outputs/p6_lp.json`.

---

## 2. Status / artifacts

**Verified:** W1/Wsel rank5, A shape/nnz/rank theoretical15625, b value,
K*/K feasibility residual, D-trie baseline values, orbit-pairing flag.

**Failed/incomplete:** HiGHS full LP solve timed out ≥180s, no vertex; no
random objective samples; no R2/Rphi at LP vertices; w2/w4 scans absent.

Artifacts: `outputs/p6_lp.json` (matrix facts, known baselines, LP timeout
status), `scripts/p6_lp.py` (builder/known verification/LP attempt; note it
saves outputs only on completion, so `p6_lp.json` was written manually with
completed facts). Uses copied `trie21.py`, `phi_collision.py`, `entropy_lib.py`.
No pycache/network/installs/git; writes only this member directory.

---

## 3. Handoff to lead

- P6 matrix verified: `A=W1[:5,:]^{⊗6}` shape15625×117649,nnz11,390,625,
  build .33s, rank15625, b=θ^-6 ones; matches w5 independent `R⊗6`.
- K* feasible residual8.7e−19,D11 `R2=.030747107974951,Rphi=.328194578473`;
  lead K feasible,D13 `R2=.190253473026168,Rphi=.328820050559287`.
  Note lead .296847404346 Rphi is another orbit; flag recorded.
- HiGHS first LP random objective seed4101 ran ≥180s no status/vertex; killed;
  no LP vertex/R2/Rphi; no memory measured; CSR~140MB.
- No samples/vertices; no drop/negative; no proof; no unconditional Theta
  claim.
