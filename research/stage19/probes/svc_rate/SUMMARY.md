# svc_rate: invariant strict vector colourings of H_d = C_7^{⊠d}

The question was whether lim k_d^{1/d} < 2.109916, where k_d is the least dimension of a translation-invariant strict vector colouring.

**Verdict:** I found no construction with rate below 2.11. The data and the structure both point to a rate above 2.11 for the invariant case. Nothing here is a proof.

## Values

| d | k_d (invariant) | status | (k+1)^{1/d} | k^{1/d} |
|---|---|---|---|---|
| 1 | 2 | exact | 3 | 2 |
| 2 | 4 | exact | 2.236 | 2 |
| 3 | 8 | exact (MILP) | 2.080 | 2 |
| 4 | 16 ≤ k_4 ≤ 22 | the bound 22 is certified (`verify_cert.py`: c rationalised to 1e-4, max_E f = −0.00763 with c ≤ 1). Local search fails at 16, 18 and 20 (best LP t = +0.049, +0.027, +0.014 at m = 8, 9, 10) and finds 22. | ≤ 2.19 | ≤ 2.166 |
| 5 | k_5 ≤ 68 | upper bound only | ≤ 2.33 | ≤ 2.325 |

For d = 5, 68 comes from pruning the product support. Random-start local search fails at every m from 20 to 34 (t falls from +0.055 to +0.007). Cyclic-orbit local search also fails at m = 20, 25 and 30. At least 41 would be needed for a rate below 2.11, so k_5 ≤ 41 looks unlikely.

**Non-invariant svc, by L-BFGS on cosines:**
- svc(H_2) = 4 numerically: k = 3 fails from random starts.
- svc(H_3) ≤ 8 was found from random starts; k = 7 was not found.
- At d = 4, random starts fail even at k = 22–24, where an invariant colouring exists. So these numerics say nothing at d = 4.

**C_7→C_5 homomorphism bound:** the invariant minimum on C_5 is 2, 4, 10 for d = 1..3. This is worse than C_7.

## Structural results

1. **Cube reformulation.** E_d = Q − Q \ {0} with Q = {0,1}^d. So an invariant colouring is the same as 2^d pairwise-obtuse vectors v_x = (√c_s ω^{s·x})_s. In other words, k_d is the least number of product-character atoms ⊗_i(1, ω^{s_i}) whose positive combination is an obtuse Gram matrix on the cube. A clique bound of 2^d is the only lower bound obtained.

2. **Products need flatness.** Take the umbrella F = (f_a + C)(f_b + B) − BC, with f(0) = 1 and f ∈ [−M, −ε] on E. It is a valid colouring iff B/M_b + C/M_a > 1 together with C < ε_a(1+B) and B < ε_b(1+C). Roughly, this needs r_a + r_b ≳ 1, where r = ε/M.
   - **Exactly flat colourings (r = 1):** they are closed under the product with C = ε_a, B = ε_b, giving k+1 sub-multiplicativity. But the flat minima are 2, 6, ≤ 18 (rates 3, 2.65, ≤ 2.67).
   - **Optimal colourings:** r = 1, 0.154, 0.0177, 0.0117 for d = 1..4. The LP over the full product support (S_a ∪ 0) × (S_b ∪ 0), with every frequency weight free, is infeasible for 2×2, 3×2 and 3×3 (`support_lp.py`). So 9^{1/3} = 2.08 cannot be iterated.
   - **Block-symmetric product LP** (`flat_product.py`): this fails as well.

3. **Product-of-cosines (parity) construction.** f = Π_{i ≤ r} cos(2π ℓ_i·z/7) has dimension at most 2^r. It is a valid colouring iff the number of i with ℓ_i·z ∈ {±2, ±3} is odd for every z ∈ E. This gives k_d ≤ 2^{r(d)}. Exhaustive meet-in-the-middle search gives r(1) = 1, r(2) = 2 (this explains k_2 = 4: f = 2cos(4π(z1+z2)/7)·cos(2π(z2−z1)/7)), r(3) = 4 and r(4) ≥ 6. So this construction does not reach rate 2.

4. **Doubling recursion** {(s, a_s), (s, b_s)}: it fails already for d = 1→2, and for 2→3 and 3→4.

## Files

- `ls_support.py`: local search for supports, LP-scored, with pricing moves.
- `ls_descend.py`, `chain.sh`: descent from a feasible support.
- `orbit_sa.py`: cyclic-symmetric search.
- `flat_milp.py`, `flat_product.py`, `support_lp.py`: flatness and products.
- `parity.py`, `parity_fast.py`: parity construction.
- `doubling.py`: doubling recursion.
- `svc_lbfgs.py`, `svc_descent.py`: non-invariant search.
- `milp_exact.py`: exact MILP.
- `verify_cert.py`: certificate check.
- `ihs.py`: implicit hitting-set lower bound (too weak at d ≥ 3).
