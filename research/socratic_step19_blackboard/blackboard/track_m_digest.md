# Track M digest (lead-verified where marked)

## ϑ values
- **ϑ(G₇₁₀) ∈ [368.510472, 368.511006]** [VERIFIED by lead with `verify/v_theta_cert.py`, which shares no code with Track M].
  - The graph was rebuilt from raw vertices: 2014 edges match the certificate.
  - The upper bound is confirmed by Cholesky.
  - ϑ^{1/5} = 3.260543, which is above C23.
- **Step-18 correction:** the "primal" values 368.5398 (G710) and 368.9432 were SCS overshoots. They lie above the certified upper bounds.
- **α = 367 (CP-SAT OPTIMAL)** on every graph below:

| graph | ϑ |
|---|---|
| I∪X | exactly 367 |
| G_712 = G710 + two (2,1)-bridges | [368.88994, 368.89043] |
| g3frame | [368.5105, 368.5813] |
| Step-18 three-frame unions | ≤ 368.571 |

## Frames versus ports
- **No frame map:** X is not an Aut- or AGL₅(F₇)-image of I. The rotation T does not iterate into new frames; at k ≥ 2 its boxes give α ≈ 275–282.
- **Ports are frame flips:** taking Aut-images that differ from the union in at most 4 points closes at exactly G₇₁₂, which has 12 frames.
- **Correction to the brief:** P8 consists of 6 ports of type (1,1) and 2 of type (1,5).
- **Whole frames barely move ϑ:**

| frames K | ϑ when the new frame is a rotation | ϑ for the most independent frame |
|---|---|---|
| 3 | +0.37 | [367.688, 367.737] |
| 4 | — | ≤ 367.864 |

  The ϑ excess of G₇₁₀ (+1.5) and G₇₁₂ (+1.9) comes entirely from the 8–10 flip ports.

## Powers
| power | value | status | upper bound |
|---|---|---|---|
| square | 134,753 | OPTIMAL on the 27-atom quotient of G₇₁₂ | ≤ 135,703.7 |
| cube | 49,496,015 | no improvement after hours of local search on G₇₁₀³ | ≤ 50,039,286 |

- Twin compression only removes the 32 isolated vertices.
- α(G₇₁₀²) = 22,464 + α(G₆₇₈²).

## Interpretation
- The fractional room is real, but every integer quantity sits at the letter optimum.
- The ϑ excess lives in a bounded 10-port closure, so there is no obvious scaling handle.
