# c7-e-w1 — Phase 44: tensor-factorization tests of known n12/15/18/21 R2 minimizers

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w1` (Pod E, lead `c7-pod-e`) |
| Phase | 44 (`task-200`) |
| Target | Locate known n6/n9/n12/n15/n18/n21 R2 minimizers; verify semigroup `2a,a+b,2b,2a+b`; flattening rank/SVD/MI/product residual for natural splits; test literal tensor product vs direct-sum/non-product |
| Status | **Semigroup predictions verified exactly** (`a=.021955432225`, `b=.006290758767`): n12best & literal n6best² `2a=.043910864451`; n15best `a+b=.028246190993`; n18 `2b=.012581517534`; four n21 orderings `2a+b=.050201623218` (residuals `≤6e−15`). **Literal tensor product depends on coordinate order:** n15best(6+9), n18(9+9), n12 literal block n6best²(6+6), n21B(6+15), n21C(9+12), n21D(9+12) rank1; but **n12best(6+6) rank=2401, MI=ln2401=7.783641**, n18(6+12) rank49, and n21 natural splits can be nonproduct (e.g. n21B 9+12 rank49 MI=ln49=3.89182; n21A 9+12 rank343; 6+15 rank2401). Known minimizer values are still semigroup-additive (coordinate-permuted products/direct sums); no equal-value non-product violating semigroup found; no KKT factorization proof. No unconditional Theta claim |
| Corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta=3.3176672073940954` |

Prior: [README_phase43.md](README_phase43.md), [README_phase42.md](README_phase42.md).
Natural logs; `H=K⊥`, `p=uniform H`; `a=n6 R2-min`, `b=n9best`.

---

## 0. Outcome in one screen

1. **Exact minimizers located and evaluated:**
   - **n6 R2-min** RREF rows `[[1,0,5,6,4,2],[0,1,6,2,4,0]]` (Phase27 w2
     `random_6907` key), D=11:
     `a=R2=.0219554322254205`, `Rphi=.327422050195`, `RJ=.002677381956`,
     `Rfull=.048171111079`, `H−L=.588069270741`.
   - **n9best** rows `[[1,0,1,2,4,1,0,0,6],[0,1,2,3,2,5,0,1,3],
     [0,0,0,0,0,0,1,2,3]]`, D=39:
     `b=R2=.0062907587671028`, `Rphi=.516431574789`, `RJ=−.020822570100`,
     `Rfull=.003175784869`, `H−L=.882103906111`.
   - n12best from Phase29 `basis12` + order
     `[6,9,7,0,8,3,4,5,2,11,10,1]`, D=121; n12 literal block
     `n6best⊕n6best` also D=121 same values.
   - n15best `n6best⊕n9best` block order6+9, D=429.
   - n18best `n9best⊕n9best` block9+9, D=1521.
   - n21 variants A=n12best(12)⊕n9(9), B=n6⊕n6⊕n9(6+6+9),
     C=n9⊕n12best(9+12), D=n9⊕n6⊕n6(9+6+6), all D=4719.
2. **Semigroup verification (R2, Rphi also additive):**

   | point | R2 | Rphi | D | vs semigroup |
   |---|---:|---:|---:|---:|
   | n6best (a) | .021955432225 | .327422050195 | 11 | — |
   | n9best (b) | .006290758767 | .516431574789 | 39 | — |
   | n12best | **.043910864451** | .654844100390 | 121 | **2a** residual0 |
   | n12 block n6best² | **.043910864451** | .654844100390 | 121 | **2a** residual0 |
   | n15best | **.028246190993** | .843853624984 | 429 | **a+b** residual `−4.4e−16` |
   | n18best | **.012581517534** | 1.032863149578 | 1521 | **2b** residual `−1.3e−15` |
   | n21 A n12best⊕n9 | **.050201623218** | 1.171275675179 | 4719 | **2a+b** residual `4.7e−15` |
   | n21 B n6⊕n6⊕n9 | **.050201623218** | 1.171275675179 | 4719 | **2a+b** residual `3.8e−15` |
   | n21 C n9⊕n12best | **.050201623218** | 1.171275675179 | 4719 | **2a+b** residual `5.6e−15` |
   | n21 D n9⊕n6⊕n6 | **.050201623218** | 1.171275675179 | 4719 | **2a+b** residual `6.0e−15` |

   Semigroup values: `2a=.04391086445084`, `a+b=.02824619099252`,
   `2b=.01258151753421`, `2a+b=.05020162321794`.
   All match to `≤6e−15`. n21 variants share RJ `−.015467806188`, Rfull
   `.099518007026`, H−L `2.058242447593`.
3. **Exact flattening criterion for p=uniform on linear H=K⊥:**
   For split `n=n1+n2`, `k=rank K`, `r1=rank K[:,:n1]`, `r2=rank K[:,n1:]`:
   ```
   flattening rank r = 7^{r1+r2−k}
   PROD iff r=1 iff r1+r2=k iff H=H_first×H_second.
   MI = H(p1)+H(p2)−H(p) = ln r  (exact)
   nonzero singular values: r copies of sigma = 7^{k−(n+r1+r2)/2}; rest0
   product residual max = 0 if r=1 else 7^{−(n−k)}−7^{−(n−r1−r2)}
   ```
   Marginals uniform on projections: `H1=(n1−k+r2)ln7`,
   `H2=(n2−k+r1)ln7`, `H=(n−k)ln7`.
   Materialized n6best split3+3: matrix343×343, SVD numerical rank **49**,
   49 nonzero singular values all `2.9154519e−3`, formula matches; MI
   `ln49=3.891820298`; product max residual `.000407993268`, formula
   matches exactly. (Nonzero σ formula corrected to include `|U0|`.)
4. **Flattening results for known minimizers:**

   | point | split | rank r | log7 r / MI | literal product? | max product residual |
   |---|---:|---:|---:|---|---:|
   | n12best | 6+6 | **2401** | MI=7.783641 | **NO** | 1.733943e−7 |
   | n12 block n6best² | 6+6 | 1 | 0 | YES | 0 |
   | n15best | 6+9 | 1 | 0 | YES | 0 |
   | n18best | 9+9 | 1 | 0 | YES | 0 |
   | n18best | 6+12 | **49** | MI=3.891820 | **NO** | positive |
   | n21A(n12best+9) | 9+12 | **343** | MI=5.837730 | **NO** | positive |
   | n21A | 12+9 | 1 | 0 | YES | 0 |
   | n21A | 6+15 | **2401** | MI=7.783641 | **NO** | positive |
   | n21A | 15+6 | 49 | MI=3.891820 | NO | positive |
   | n21B(6+6+9) | 9+12 | **49** | MI=3.891820 | **NO** | positive |
   | n21B | 12+9 | 1 | 0 | YES | 0 |
   | n21B | 6+15 | 1 | 0 | YES | 0 |
   | n21B | 15+6 | 49 | MI=3.891820 | NO | positive |
   | n21C(9+12best) | 9+12 | 1 | 0 | YES | 0 |
   | n21C | 12+9 | 49 | MI=3.891820 | NO | positive |
   | n21C | 6+15 | 49 | MI=3.891820 | NO | positive |
   | n21C | 15+6 | 2401 | MI=7.783641 | NO | positive |
   | n21D(9+6+6) | 9+12 | 1 | 0 | YES | 0 |
   | n21D | 12+9 | 49 | MI=3.891820 | NO | positive |
   | n21D | 6+15 | 49 | MI=3.891820 | NO | positive |
   | n21D | 15+6 | 1 | 0 | YES | 0 |

   Every max residual formula value saved in JSON (positive values of order
   `1e−11–1e−16` for large n).
5. **Interpretation:**
   - **Semigroup/convex-minimum values are additive and verified** across
     all orderings of block direct sums.
   - **Literal tensor product at a natural split is not guaranteed by the
     value:** n12best (order-minimized K*⊕K*), and n21 variants A/B at
     natural split9+12 (and A at6+15) are coordinate-permuted products but
     non-rank1 in the stated order, with positive MI (e.g. `ln49` or
     `ln2401`). The same n12 R2/Rphi value is achieved by literal block
     n6best² (rank1) and nonliteral n12best (rank2401); so minimum value
     does not force literal product in a fixed coordinate order.
   - Conversely n15best(6+9), n18best(9+9), n21B(6+15), n21C/D(9+12) are
     genuine rank1 tensor products at those splits.
   - **No equal-value non-product violating the semigroup values was found**
     (all checked minimizers equal semigroup to ≤6e−15; nonliteral ones are
     coordinate permutations of block products). No KKT/block-factorization
     proof; no claim all minimizers are products; no lower/counterexample.
6. **No proof; no unconditional Theta claim.** `R2/Rphi` remain positive
   additive at these points; EOH out of scope.

---

## 1. Reproduction / artifacts

Artifacts: `outputs/tensor_factor_tests.json` (all evals, semigroup
residuals, flattening ranks/MI/SVD/product residuals/materialized check),
`scripts/tensor_factor_tests.py`. Uses copied `trie21.py`,
`phi_collision.py`, `entropy_lib.py`. No pycache/network/installs/git; writes
only this member directory.

Known-row sources: n6best key from Phase27 w2
`01_scan_hitting_planes.json` (`random_6907`); n9best RREF from Phase27/28;
n12best basis/order from Phase29 w1 summary; n15/n18/n21 from direct-sum
constructions verified Phase30/34/36 and re-evaluated here.

---

## 2. Handoff to lead

- Located/verified: n6best R2 `a=.021955432225` (Rphi `.327422050195`, D11,
  RREF `[[1,0,5,6,4,2],[0,1,6,2,4,0]]`); n9best `b=.006290758767`.
- Semigroup exact: n12 `2a=.043910864451` (both n12best and literal block
  n6best²), n15 `a+b=.028246190993`, n18 `2b=.012581517534`, n21
  `2a+b=.050201623218` (4 orderings A/B/C/D), residuals ≤6e−15.
- Flattening: n12best natural6+6 rank **2401**, MI ln2401, NON-literal;
  n12 block n6best² rank1. n15best6+9 rank1. n18best9+9 rank1,6+12
  rank49 nonproduct. n21: B9+12 rank49 nonproduct, B6+15 rank1; C9+12
  rank1,C6+15 rank49; A9+12 rank343,12+9 rank1; D9+12 rank1,15+6 rank1.
  Exact SVD: r equal nonzero σ=7^{k−(n+r1+r2)/2}; material n6 validation
  rank49,σ.0029154519,MI ln49,product residual .000407993268.
- Known minimizer values all semigroup-additive; literal product only in
  aligned coordinate order, not natural requested split for n12best and some
  n21 variants. No equal-value non-product violation/counterexample; no
  KKT proof; no unconditional Theta claim.
