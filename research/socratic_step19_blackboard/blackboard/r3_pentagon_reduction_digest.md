# Round-3 key reduction: everything collapses to ONE weighted pentagon (lead-verified)

Source: dual prover, `blackboard/r3_dual_prover.md`, Theorem D2. The lead re-checked it with `verify/v_pstar.py`.

## The sandwich
P* = C₅[359,19,8,8,348], the cycle B–A–V–H–D–B with the D blob holding D(26) and N(322).
N is adjacent only to B, so merging N into D adds edges on the same blown-up vertex set. Hence:

  Θ_w(P*) ≤ Θ_w(H₆) ≤ 322 + Θ_w(Q),

and for the R-route, P_R = C₅[327,316,8,8,19] ≤ R[w] ≤ G₆₇₈.

## Numbers checked by the lead
- ϑ_w(P*) = 367.58856. CLARABEL and SCS agree; the prover has an exact rational certificate in [367.5885373, 367.5893002]. Its 5th root is 3.2589102, above C23.
- Exact α_w(P*^m) from CP-SAT (OPTIMAL):

| m | α_w(P*^m) | rate | share of ϑ |
|---|---|---|---|
| 1 | 367 | 367.000 | 99.840% |
| 2 | 134,753 | 367.087 | 99.864% |
| 3 | 49,475,407 | 367.110 | 99.870% |

- To beat C23 a code needs 99.98934% of ϑ_w(P*).

## Consequences
- **Primal:** a P* code family reaching 99.9893% of ϑ gives Θ(C₇) > C23. P_R needs 99.988%. That is a 5-letter alphabet.
- **Dual:** sealing the letter route requires proving that a weighted 5-cycle has Θ_w < ϑ_w, with margin ≥ 0.039. No known spectral point does this: fractional Haemers equals χ̄_f (Theorem D1), and ϑ is pendant-additive.
- **Type-class view:** log Θ_w(C₅) = max_p [C(C₅;p) + Σ_i p_i log q_i], where C(C₅;p) is the capacity at fixed letter type p. Marton (1993) gives an upper bound by a probabilistic-graph ϑ.
  - **Open question:** is C(C₅;p) = log ϑ(C₅,p) for non-uniform p? Lovász settles only the uniform type.
