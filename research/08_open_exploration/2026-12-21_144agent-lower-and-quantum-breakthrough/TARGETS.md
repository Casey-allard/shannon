# Lower-bound targets and threshold audit

**Certified baseline to beat:** `Theta(C7) >= 3.2588407547461085`.
**Upper certification:** `Theta(C7) <= vartheta(C7) = 3.3176672073940954`.
**Quantum bracket:** `10 <= alpha*(C7⊠²) <= 11`.

The exact integer threshold in dimension `d` is the least integer `M` with
`M > (3.2588407547461085)^d`. Values below were computed with 60-digit Decimal
arithmetic; any final claim must use exact rational comparison in the verifier.

| d | starting record / benchmark | minimal integer M to beat certified lower bound | root `M^(1/d)` |
|---:|---:|---:|---:|
| 5 | 367 | **368** | 3.259639438693 |
| 6 | 1,118 | **1,198** | 3.258938285739 |
| 7 | 3,686 | **3,904** | 3.258913474021 |
| 8 | 12,143 | **12,721** | 3.258855894815 |
| 9 | — | **41,455** | 3.258847982729 |
| 10 | — | **135,093** | 3.258841848016 |
| 11 | — | **440,246** | 3.258841362307 |
| 12 | — | **1,434,689** | 3.258840818218 |
| 13 | — | **4,675,422** | 3.258840760599 |
| 14 | — | **15,236,456** | 3.258840763860 |
| 15 | — | **49,653,182** | 3.258840755504 |
| 16 | — | **161,811,813** | 3.258840755326 |

## Important threshold correction

The mission text gives intermediate “record-beating thresholds” for d=6,7,8:
`1,186`, `3,865`, `12,596`. Those numbers are larger than the old integer
records `1,118`, `3,686`, `12,143`, but they are **below** the certified
lower-bound threshold: `1186^(1/6)=3.2534748`, `3865^(1/7)=3.2542426`,
`12596^(1/8)=3.2548358`, all less than `3.2588407547461085`. They are useful
intermediate milestones only. A weight that beats the certified lower bound
must reach **1198, 3904, or 12721** respectively.

At d=5, M=368 is both above the old record and above the certified threshold.
For a d=4 validation, M=113 would be needed (baseline^4=112.7853...), but the
current d=4 record is 108.

## What counts as a certified lower-bound witness

- **Discrete:** `M` distinct integer points in `Z_7^d`, pairwise non-confusable
  in `C7^⊠d`; certify `Theta(C7) >= M^(1/d)`.
- **Continuous torus:** `M` exact rational points in `(R/(7/2)Z)^d`, pairwise
  cyclic `L_infinity` distance at least 1; certify `Theta(C7) >= M^(1/d)` via
  the standard rational torus-cube blow-up theorem. Every coordinate must be an
  exact rational (`"p/q"` or integer string), never a float.
- A witness is only a candidate until `checks/verify_lower_and_quantum.py`
  verifies it deterministically and the independent red-team reproduces it.

## Quantum targets

Decide whether `alpha*(C7⊠²)=10` (constructive proof / exact valid protocol
exclusion via degree-4 NPA with explicit `2×2` clique localizers and exact
dual-eigenvalue receipt using CLARABEL) or `alpha*(C7⊠²)=11` (construct an
exact 11-message zero-error entanglement-assisted POVM code and verify Gram /
orthogonality). The old degree-3 NPA near-feasible SCS point is **not** a
certificate and **not** a code.
