# Submission — c7-pod-s/c7-s-w4, Phase 5 (task-74)

**Scope:** `runs/phase5/pod_s_spectral/w4_h3_cert/` only. Prior dirs read-only.

## Results

1. **Q² 21-set independently certified.** Read phase3 `q2_21set.json`, rebuilt Q independently; 21 unique points encode exactly to `indices_Q2`; all 210 pairs nonadjacent in `Q⊠Q`; **0 conflicts** ⇒ `alpha(Q²)≥21`.

2. **Best H3 constant lower bound.**
   - Using recorded Phase4 w1 rounded-dual `rho2(Q)≤4.006566105809835`: `C≥21/4.006566105809835² = 280000000000000000000000000000/214034292802989145985882436363 = 1.3082015799109814`.
   - Using rounded `4.00657`: `C≥210000000000/160526031649 = 1.3081990368962577`.
   - If `rho2(Q)=4` exactly (numeric evidence): `C≥21/16=1.3125`.
   - This exceeds `theta(Q)/4=1.3041886881851337`; hence H3 with `C≤5/4` or any C<1.3041887 is dead. H3 remains open; no all-n Theta bound claimed.
   - `rho2(Q)` upper is a numerical rounded dual certificate (Fourier coefficients floating; PSD min eig 8.24e-6, residual 0.006556); lower `rho2(Q)≥alpha(Q)=4` is exact.

3. **Q³ bound (weaker).** `alpha(Q³)≥84 ⇒ C≥sqrt(84/rho2(Q)³)`: with `rho2(Q)≤4.0065661`, `C²≥1.3060576517`, `C≥1.1428287937`; if rho2(Q)=4, `C≥sqrt(21/16)=1.1456439237`.

4. **Candidate alpha(G²) table (exact HiGHS MILP).**
   - C5: α=2, α(G²)=5 ⇒ C≥5/4=1.25 (rho2=2 exact).
   - C7: α=3, α(G²)=10 ⇒ C≥10/9=1.1111 (rho2=3 exact).
   - C7bar: α=2, α(G²)=4 (rho2 upper theta=2.1099) C≥0.8985.
   - C9: α=4, α(G²)=18 (θ=4.3601) C≥0.9469 (optimistic rho2=α would give1.125).
   - C11: α=5, α(G²)=27 (θ=5.3863) C≥0.9306 (optimistic 1.08).
   - Petersen: α=4, θ=4, α(G²)=16, C≥1.0.
   - Grötzsch (Mycielski C5): α=5, θ=5, α(G²)=25, C≥1.0.
   - Grötzsch complement: α=2, α(G²)=5 (θ=2.3997) C≥0.8683 (optimistic rho2=α gives1.25).
   - Paley9=rook3: α=3, θ=3, α(G²)=9, C≥1.0.
   - Paley13: α=3, θ=3.60555, α(G²) MILP timed out at45s — not claimed.
   - KG(6,2): α=5, θ=5, α(G²)=25, C≥1.0.
   No candidate exceeds Q's bound; none has alpha(G²)/alpha(G)²>1.3125.

5. **Pair search (45 pairs, exact alpha(G⊠H)).** Max R_lower is
   `1.25` at C5×C5; next C5×C7=1.1667, C7×C7=1.1111, C7×C7bar=1.1059, rest≤1.0418. **No pair >1.3125 or >1.3082.**

6. **Unbounded family:** none certified. w3 proves only upper shape `rho2(G⊠H)≤min(|G|/rho2(G),|H|/rho2(H))rho2(G)rho2(H)` (linear, not constant). w1 exhaustive n≤6 max ratio 1.25; pair n≤5 max1.25. No w2/w1 claimed unbounded family present at wrap-up. Necessary condition: finite-constant H3 ⇒ `sup_G Θ(G)/rho2(G)<∞` (open).

## Files

`README.md`, `submission.md`;
scripts: `01_q21_and_C_bounds.py`, `02_candidate_alpha_squares.py`, `03_pair_search.py`, `04_h3_summary.py`;
outputs: `01_q21_and_C_bounds.json`, `02_candidate_alpha_squares.json`, `03_pair_search.json`, `h3_summary.json`.

## Closing note

Best rigorous-relative-to-recorded-bound H3 lower: **C≥1.3082015799109814** (or 21/16=1.3125 if rho2(Q)=4). No pair R>1.3125 found; no unbounded lower-bound family certified; Q² remains the binding witness.
