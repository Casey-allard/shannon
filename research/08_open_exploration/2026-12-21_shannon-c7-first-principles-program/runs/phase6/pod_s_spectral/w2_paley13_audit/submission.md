# Phase 6 submission — Paley(13) audit and rigorous H3 lower bound

**Worker:** c7-s-w2 (task-80, tree-6be26c8968d658d3).

## 1. Paley(13) definition and exact alpha values

- Paley graph: vertices `Z13`; `i~j` iff `(j-i) mod13` is a nonzero square. Squares:
  `{1,3,4,9,10,12} = {±1,±3,±4}`; graph is 6-regular with 39 edges.
- **`alpha(P13)=3`**: independent triple `{0,2,7}`; exhaustive check over all 715
  4-subsets shows every 4-subset contains an edge. Exact alpha=3.
- **`theta(P13)=sqrt13`**: P13 is vertex-transitive and self-complementary.  Lovász's
  identity for vertex-transitive graphs gives `theta(G)theta(Gbar)=|V(G)|`; hence
  `theta(P13)^2=13`.  SDP verification: CLARABEL `3.6055512991`, SCS `3.6055598129`
  vs `sqrt13=3.6055512755`.  Multiplicativity of theta under strong product gives
  `theta(P13^2)=13`.
- **`alpha(P13^2)=13` exact**:
  * explicit independent set `{2,20,38,43,61,66,84,102,107,125,130,148,166}` in the
    169-vertex graph P13²: all 156 pairs checked, **0 conflicts**;
  * upper bound `alpha(P13^2) <= theta(P13^2)=13` (theta multiplicative);
  * an exact HiGHS MILP (169 vertices / 4056 edges) independently returned status 0
    optimal with alpha=13 and the same witness (81.0 s; `00_p13sq_witness.py`).
  Hence alpha(P13²)=13 and `Theta(P13)=sqrt13` exactly.

## 2. Rigorous rho2(P13) <= 3.000053 (rational certificate)

The Paley13 level-2 Lasserre SDP has basis independent subsets `|S|<=2` (53 elements)
and, by Aut(P13) invariance, only 3 variables; numerical primal value 3.0000000188
(alpha=3 gives lower bound 3).  Dual:
`min <Y,M0> s.t. <Y,M_i>=-c_i (i=0..2), Y>=0`, with `M0` the single entry at (empty,empty)
and `c=(13,0,0)`.

By averaging, an optimal dual `Y` is Aut(P13)-invariant; the invariant commutant has
27 orbit variables and the 3 stationarity constraints become an exact integer matrix
equation `A y = -c` (`A` is 3x27, rank 3).  Algorithm (`scripts/02_rho2_cert.py`):

1. solve the dual SDP with CLARABEL (value 3.0000000188) and average entries into the 27
   orbit values `y0`;
2. round all but 4 orbit values to denominator `D=10^7`, fix the objective orbit to
   exactly `3`, and solve the remaining 4 variables **exactly over Q** (fractions) so
   that `A y = -c` holds with zero rational residual;
3. add `delta*I` with `delta=10^-6`; the resulting 53x53 rational matrix is verified
   **positive definite by exact rational LDL^T** (all 53 pivots > 0; 0.88 s);
4. using `|mu_U|<=1` for every independent subset `U` (from the PSD moment matrix),
   weak duality gives
   `rho2(P13) <= <Y+delta I, M0> + delta*sum_i tr(M_i)`
   `= 3.000001 + 10^-6*(13+39+0) = 3.000053 = 3000053/1000000`.

Therefore, with `alpha(P13^2)=13`:

```
R(P13,P13) = rho2(P13^2)/rho2(P13)^2 >= 13 / (3000053/1000000)^2
           = 1.4443934087598571   [rigorous]
```

This improves the Phase-5 numerical `13/9=1.4444444` to a certified value (difference
`5.1e-5`), and is above the Phase-4 Q-based lower bound `1.3082` (which used a
numerical SDP upper bound) and the exact universal `5/4` from C5².  A crude
`rho2(P13)<=3.01` would give only `1.43486`.

## 3. Calibration / verdict

- C5: `rho2(C5)=2`, `R(C5,C5)=5/4` exact (unchanged); G27: `rho2(G27)=6<=7`, alpha=6
  (unchanged); alpha ladder C7/C7² consistent with Phases 1-5.  No finite-only
  `Theta(C7)` claim.
- H3 (`rho2(G boxtimes H)<=C rho2(G)rho2(H)`) remains open; the best certified lower
  bound on C is now **1.4443934087598571** from Paley(13).  No unbounded ratio sequence
  was found; Paley17 was not prioritized in Phase 6.
- Files: `scripts/00_p13sq_witness.py`, `02_rho2_cert.py`, `03_theta_p13.py`;
  outputs `00_p13sq_witness.json`, `02_rho2_cert.json`, `03_theta_p13.json`.
