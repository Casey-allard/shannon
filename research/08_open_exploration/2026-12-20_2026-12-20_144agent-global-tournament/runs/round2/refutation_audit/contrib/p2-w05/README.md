# p2-w05 — independent refutation-audit reproduction (gate v7 co-homomorphisms)

Scope: independent verification (no import of any Round-1 evaluator) of the four
gate-v7 co-homomorphism certificates and of the exact v7 failure numbers for
`P2-W04-CLOSEDWALK-FCC` and `P2-W22-MS-QUAD-47`.

## Files

- `script.py` — self-contained deterministic script (~1.6 s); prints `output.json`.
- `output.json` — captured output.
- `copies/P2-W04-CLOSEDWALK-FCC/`, `copies/P2-W22-MS-QUAD-47/` — copies of the
  frozen Round-1 candidate files made only for an independent rerun of the shared
  verifier; each has `gate_result_v7.json` written under this contrib directory.

## 1. Explicit co-homomorphism witnesses for the four v7 relations

A relation `X <= Y` means there is a homomorphism `bar(Y) -> bar(X)` (Vrana P4
contravariance); equivalently the required map below is `bar(X) -> bar(Y)`.
All maps were checked edge-by-edge in `script.py` (`is_hom`):

| Relation | Required hom | Explicit map | domain edges | verified |
| :--- | :--- | :--- |---:|---|
| `P3 <= Kbar_2` | `bar(P3) -> bar(Kbar_2)=K2` | `0->0, 1->0, 2->1` | 1 | True |
| `C4 <= Kbar_2` | `bar(C4)=2K2 -> K2` | `0->0, 1->0, 2->1, 3->1` | 2 | True |
| `P6 <= Kbar_3` | `bar(P6) -> K3` | colour classes `{0,1},{2,3},{4,5}`: `[0,0,1,1,2,2]` | 10 | True |
| `P6 <= C7` | `bar(P6) -> bar(C7)` | `[0,0,2,2,4,4]` (pairs `0,1->0`, `2,3->2`, `4,5->4`) | 10 | True |

`bar(P3)` is the single edge `0-2`; `bar(C4)` is the 2-edge matching
`(0,2),(1,3)`; `bar(P6)` has 10 edges, all mapped into edges of `K3` or
`bar(C7)` by the listed maps.

## 2. P2-W04-CLOSEDWALK-FCC — independent LP values and v7 failures

Recomputed from the frozen definition using a fresh corner LP
(`max r` subject to `b_v >= r`, `b(I)<=1` for maximal independent sets `I`, and
`b_v <= w_v sum_{C ni v} lambda_C`, `sum lambda_C <=1`) with
`w_v=c4(v)^3*c5(v)^(-2.23)`:

| Quantity | Value |
|---|---:|
| `phi(Kbar_2)` | 2.0 |
| `phi(Kbar_3)` | 3.0 |
| `phi(P3)` | 2.4369773604518072 |
| `phi(C4)` | 2.068510089292281 |
| `phi(P6)` | 3.3737208639109952 |
| `phi(C7)` | 3.278602262107157 |
| `phi(C5)` | 2.5516105845956147 |
| `phi(Cbar7)` | 2.406254882200663 |

The four v7 monotonicity failures and exact excesses:

- `P3 <= Kbar_2`: `2.4369773604518072 > 2`, excess `0.4369773604518072`.
- `C4 <= Kbar_2`: `2.068510089292281 > 2`, excess `0.068510089292281`.
- `P6 <= Kbar_3`: `3.3737208639109952 > 3`, excess `0.3737208639109952`.
- `P6 <= C7`: `3.3737208639109952 > 3.278602262107157`, excess `0.0951186018038382`.

The two retained co-hom checks pass: `Cbar7<=C5` (`2.406259 <= 2.551611`) and
`C5<=C7` (`2.551611 <= 3.278602`).

**Shared verifier v7 on the copy:** `gate_version=2026-12-20-v7`,
`passed=false`, `failed_checks = [gate0.monotonicity.P3_le_Kbar_2,
gate0.monotonicity.C4_le_Kbar_2, gate0.monotonicity.P6_le_Kbar_3,
gate0.monotonicity.P6_le_C7]` — exactly the four checks above.

## 3. P2-W22-MS-QUAD-47 — exact rational values and the single v7 failure

For `q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x`, `phi(G)=1/q(G)`, computed by exact
`Fraction` KKT/support enumeration over all nonempty vertex subsets:

| Graph | exact `q` | exact `phi` | decimal |
|---|---:|---:|---:|
| `Kbar_3` | `1/3` | `3` | 3.0 |
| `P6` | `61/201` | `201/61` | 3.2950819672131146 |
| `C7` | `61/201` | `201/61` | 3.2950819672131146 |
| `P3` | `1/2` | `2` | 2.0 |
| `C4` | `1/2` | `2` | 2.0 |
| `Kbar_2` | `1/2` | `2` | 2.0 |
| `C5` | `3/7` | `7/3` | 2.3333333333333335 |
| `Cbar7` | `61/140` | `140/61` | 2.2950819672131146 |

The exact KKT minimizer on `P6` is
`x = (49/201, 7/67, 7/67, 49/201, 0, 61/201)`
(support `{0,1,2,3,5}`; the all-positive support `{0,...,5}` is only a local
stationary point with `q=251/826`, so restricting to interior points would be
wrong). The exact v7 failure is

- `P6 <= Kbar_3`: `phi(P6)=201/61 > 3=phi(Kbar_3)`, excess `18/61 = 0.2950819672131147`.

All other v7 co-hom checks pass, including `P6<=C7` as an equality
(`201/61 = 201/61`), `P3<=Kbar_2` (`2<=2`), `C4<=Kbar_2` (`2<=2`),
`Cbar7<=C5` (`140/61 <= 7/3`), `C5<=C7` (`7/3 <= 201/61`).

**Shared verifier v7 on the copy:** `gate_version=2026-12-20-v7`,
`passed=false`, `failed_checks = [gate0.monotonicity.P6_le_Kbar_3]` — exactly one.

## 4. Verdict

Both Round-1 provisional objects are proof-level killed by v7 co-homomorphism
monotonicity (independent of the PO-1 tensor-closure refutation recorded in
`runs/round2/po1_closedwalk_fcc/contrib/p2-w05/`). No Θ(C7) bound moved.
