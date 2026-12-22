# Phase 96 synthesis — nested/recursive F2 mixing, 84 further lengths

**Date:** 2026-12-22. **Team:** Pods E,S,V.
**Verdict:** no solution; finite structural records improved; corridor
unchanged `3.2588407547461085 ≤ Θ(C7) ≤ ϑ(C7)=3.3176672073940954`.
Pod V live Phase-96 ledger: **33 entries, 0 solution claims**.

## Nested F2 mixing

Mixing an already-improved Phase-95 record as the B factor with A=n21 or
n12 via `K=[[U,K_A],[K_B,0]]` gives strict lower first-level records:

| n | R_phi | rank | D |
|---:|---:|---:|---:|
| 45 | **2.045838826880699631948…** | 15 | 172,312,299 |
| 54 | **2.450731391890805354186…** | 18 | 8,791,677,369 |
| 57 | **2.580683479524308776860…** | 19 | 32,345,284,499 |
| 60 | **2.713337323670910870525…** | 20 | 118,867,596,917 |
| 63 | **2.840086430179001913151…** | 21 | 443,581,757,513 |
| 66 | 2.992577093132652237185… (first level) | 22 | 1,330,745,272,539 |
| 69 | **3.132302610887621848930…** | 23 | 5,586,777,055,099 |
| 72 | **3.258812999753183054985…** | 24 | 20,466,715,513,399 |

All eight first-level candidates have actual K rows, RREF/rank, D and
hitting verified (triangular factor theorem), plus exact Decimal values;
w5 nested audit PASS134/134 after fixing its own checker.  n54 uses
A=n12+B=new42; the A=n21+B=new33 alternative is slightly worse.

## Recursive closure tower

The exact additive+F2 Pareto recurrence was iterated; the tower improves
**84 multiples of 3 over Phase 95: every multiple of 3 from n45 to n300
except unchanged n48 and n51**.  Thus n24,n27,n30,n33,n36,n39,n42,n48,n51
and nonmultiples of 3 stay at their Phase-95 values.

Highlights of the recursive values:

- n66 **`2.992425431624652987396…`** (further below its first-level value)
- n75 `3.397307576578104204943…`, n87 `3.939010289853827456006…`,
  n93 `4.205397755999184420003…`
- n150 `6.778764223322309756916…`, n189
  `8.519594491901765007038…`, n240 `10.831490216442057344211…`
- n300 `13.544733847571177862537462225403738923942…` (rank100)

First-level records use explicit K/D; deeper tower uses exact recursive
construction recipes, ranks and D definitions (not all materialized).
The additive-only fallback values are weaker and are superseded by the
recursive closure.  No R_phi≤0 and no negative R2 at a new record;
R_phi remains the sole live positive entropy relaxation.
