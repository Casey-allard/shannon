# Submission — c7-pod-s/c7-s-w4, Phase 2 (task-61)

**Scope:** `runs/phase2/pod_s_spectral/w4_asymmetric_corners/` only. Phase-0/1 inputs read-only.

## Bottom line

No C1–C4 admissible asymmetric convex-corner family with a strict sub-theta C7 value was found. The exact obstruction is Kbar2: C1+C3 force `C(Kbar2)=simplex`, and every wrong-side/asymmetric enlargement tested violates C3/validity already there. Separately, tensor-root sets are strictly larger than TH on C5 (explicit numeric witness) but their sup geo is exactly `1/theta(G)` (no sub-theta value); their convexity and several axioms remain open. The set-level claim "C5 tight forces equality with TH on C5" is false for single convex corners and open for C1–C4 functors.

## Main exact results

1. **Kbar2 forcing theorem.** Every corner functor satisfying C1 and C3 has
   `C(Kbar_m)=simplex {x>=0:sum x<=1}` and `f(Kbar_m)=m`. Exact witnesses:
   - `VP(G)` wrong side: C(Kbar2)=square `[0,1]^2`, `f=1<2`; C3 fails.
   - `TH(G)` wrong side: C(Kbar2)=cube, `f=1<2`; `f(C7)=theta(C7bar)=2.1099<3`; C3 fails.
   - antiblocker `C_theta(G)*`: C(Kbar2)=cube, `f=1<2`; `f(C7)=7/theta=2.1099<3`; C3 fails.

2. **Asymmetric enlargement `C_lambda(G)=conv(TH(Gbar) ∪ lambda VP(G))`.**
   For vertex-transitive G: `f_lambda(G)=1/max(1/theta(G), lambda alpha(G)/n)`.
   - C5: `f_lambda(C5)=sqrt5` (tight) for all `lambda<=1`.
   - C7: `f_lambda(C7)=7/(3lambda)` for `lambda>7/(3theta)=0.703306...`; valid iff `lambda<=7/9`.
   - C7bar: unchanged `theta(C7bar)=2.1099163` for `lambda<=1`.
   - Kbar2: for `lambda>1/2`, `(lambda,lambda) in C_lambda(Kbar2)` has sum `2lambda>1`, outside the forced simplex; `f_lambda(Kbar2)=1/lambda<2`.
   - G27: `f=9/(2lambda)` for `lambda>1/2`; valid iff `lambda<=3/4`; quality `<=7` iff `lambda>=9/14`.
   - C7²: e.g. `lambda=1/2` gives `f=49/(0.5*10)=9.8<10=alpha(C7²)`.
   - Product/W32.3: `f(C7)f(C7bar)>=7` iff `lambda<=7/(3theta)`, exactly the condition opposite to `f(C7)<theta`. Thus any lambda lowering C7 violates the W32.3 product constraint.
   - Sample deceptive point `lambda=3/4`: C5=`2.236068` tight, C7=`3.111111<theta`, G27=`6<=7`, but Kbar2=`1.3333<2` and product `6.56418<7`.
   - Exact incompatibility: `f(C7)<theta` needs `lambda>0.703306...`; Kbar2 C3/validity needs `lambda<=0.5`.
   **Verdict: KILLED.**

3. **Tensor-root sets.** `D_k^A(G)={x:x^{⊗k}∈C_theta(G^k)}` and `D_k^B(G)={x:x^{⊗k}∈TH(Gbar^{⊠k})}`.
   - Both down-closed, satisfy C1. A: C2-left proved, C4 open. B: C4 proved, C2-left open. Convexity, C2-right, C3 open for both.
   - For vertex-transitive G, every point of either set has `geo<=1/theta(G)` and the uniform point attains equality, so sup geo over the set is `1/theta(G)`; if convex, value is exactly `theta(G)` for all k: C5=`sqrt5`, C7=`theta`, C7 ladder `theta^n`, G27=`9` (fails <=7). Never below theta.
   - Strict C5 set enlargement: `x=(0.8,0.4,0,0,0.4)` is outside TH(C5) (CLARABEL and SCS both infeasible) but `x⊗x∈C_theta(C5²)=TH(overline{C5²})` (both solvers optimal). So `D_2^A(C5)⊋TH(C5)`.
   **Verdict: dead for a strict sub-theta value; spectral-point/axiom status unresolved.**

4. **Claim (d) audit.**
   - Single convex corners: **set-level counterexample found.** `A=conv(TH(C5)∪{x})` with the above `x` is strictly larger than TH(C5) and has max geo `0.447213595 ≈1/sqrt5` (maximization over homogenized convex hull; CLARABEL=0.447213595, SCS=0.447213834). So tight value does not force equality for individual corners.
   - C1–C4 corner functors: **open**; no admissible counterexample found. Kbar2 is the minimal exact witness killing all tested wrong-side/asymmetric operations; P6 is not needed for these kills.

## Law-by-law/calibration summary

- `C_theta` baseline: C5=`sqrt5`, C7=`3.3176672073940954`, C7²=`11.006915699`, C7³=`36.517283269`, G27=`9`.
- C7 alpha ladder: `3,10,33`.
- `C_lambda` at lambda=.5: C5=sqrt5, C7=theta, C7²=9.8<10, G27=9. At lambda=.75: C5=sqrt5, C7=3.1111, C7²=6.533<10, G27=6 (Kbar2=1.333<2; C7*C7bar=6.564<7).
- `D_k^A/B`: C5=sqrt5, C7=theta, C7²=theta², C7³=theta³, G27=9.
- Wrong-side `VP(G)`: C7 density `7/3<alpha`; `TH(G)`, `C_theta*`: C7 `2.1099<alpha`; all Kbar2 `f=1<2`.

## Files written

Report: `README.md`, `submission.md`.
Scripts: `scripts/01_asymmetric_enlargement.py`, `scripts/02_tensor_root_corners.py`, `scripts/03_claim_audit.py`, `scripts/04_corner_ledger.py`.
Outputs: `outputs/01_asymmetric_enlargement.json`, `outputs/02_tensor_root_corners.json`, `outputs/03_claim_audit.json`, `outputs/corner_ledger.json`.

## Single most important missing lemma / falsifier

For a genuine sub-theta corner beyond TH, the missing object is a C1–C4 functor with `C(C7)⊋TH(C7bar)`, `C(C7bar)⊊TH(C7)`, and `C(C5)` C5-tight, avoiding the exact Kbar2 forcing and the product bound `f(C7)f(C7bar)>=7`. Concrete open test: decide whether the tensor-root `D_2^A(C5)` (strictly larger than TH(C5), value still sqrt5) extends to a convex C1–C4 functor — resolve convexity, C4, C2-right and C3. If all hold, it refutes the functor-level "C5 tight ⇒ equal TH on C5" claim, though its C7 value is still `theta`, not below. Exact falsifier for the asymmetric enlargement idea: Kbar2 witness `(lambda,lambda)` and product `f(C7)f(C7bar)<7` for every lambda that lowers C7.
