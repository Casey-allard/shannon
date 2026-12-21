# p2-w11 — independent reproduction of the Round-2 gate-v7 co-homomorphism kills

Short independent audit (no frozen candidate evaluator imported).

## (A) Four gate-v7 co-homomorphism maps verified

Convention: `G <= H` iff `hom(bar(G) -> bar(H))`; Vrana co-hom contravariance gives
`phi(G) <= phi(H)`.  Each map below is from `V(bar(lower))` to `V(bar(upper))`;
exhaustive search confirms existence and every source edge in the complement is
mapped to a target edge.

| pair | explicit hom map | # homomorphisms | source edges → target edges |
|---|---|---:|---|
| `P3 <= Kbar_2` | `[0,0,1]` | 4 | 1 → 1 |
| `C4 <= Kbar_2` | `[0,0,1,1]` | 4 | 2 → 1 |
| `P6 <= Kbar_3` | `[0,0,1,1,2,2]` | 6 | 10 → 3 |
| `P6 <= C7` | `[0,0,2,2,4,4]` | 168 | 10 → 14 |

All four maps are edge-preserving (certified in `script.py`).

## (B) Gate-v7 failure numbers for both provisional candidates

### PO-1 `P2-W04-CLOSEDWALK-FCC`
Independent recomputation of `C(G)=D_w QSTAB(G)^∘ ∩ STAB(G)^∘` via integer
closed-walk counts and a fresh corner LP gives
`Kbar2=2, Kbar3=3, P3=2.4369773604518072, C4=2.068510089292281,
P6=3.3737208639109952, C7=3.278602262107158, C5=2.5516105845956156,
Cbar7=2.406254882200663`.

Failing v7 co-hom checks (excess = lhs−rhs):

| check | lhs | rhs | excess | result |
|---|---:|---:|---:|---|
| `gate0.monotonicity.P3_le_Kbar_2` | 2.4369773604518072 | 2 | **0.4369773604518072** | FAIL |
| `gate0.monotonicity.C4_le_Kbar_2` | 2.068510089292281 | 2 | **0.068510089292281** | FAIL |
| `gate0.monotonicity.P6_le_Kbar_3` | 3.3737208639109952 | 3 | **0.3737208639109952** | FAIL |
| `gate0.monotonicity.P6_le_C7` | 3.3737208639109952 | 3.278602262107158 | **0.0951186018038372** | FAIL |

Passing: `Cbar7<=C5` (2.4062548822 ≤ 2.5516105846), `C5<=C7`
(2.5516105846 ≤ 3.2786022621).

Official v7 verifier on the frozen manifest: `exit 2`, `passed:false`,
`failed_checks` = exactly the four checks above.

### PO-2 `P2-W22-MS-QUAD-47`
Exact rational KKT/support enumeration over all 63 nonempty supports of `P6`
(and all supports for P3,C4,C5,C7,Cbar7) for
`q(G)=min_{x∈Δ} x^T(I+(4/7)A_G)x`, `phi=1/q`, gives:
`Kbar2=2, Kbar3=3, P3=2, C4=2, P6=201/61, C7=201/61, C5=7/3, Cbar7=140/61`.
The minimiser on P6 has support `{0,1,2,3,5}` and
`x=(49/201, 7/67, 7/67, 49/201, 0, 61/201)`, `q=61/201`.

Failing v7 co-hom check:

| check | lhs | rhs | excess | result |
|---|---:|---:|---:|---|
| `gate0.monotonicity.P6_le_Kbar_3` | `201/61 = 3.2950819672131146` | 3 | **`18/61 = 0.29508196721311464`** | FAIL |

Passing: `P6<=C7` (both `201/61`), `P3<=Kbar2` (2≤2), `C4<=Kbar2` (2≤2),
`Cbar7<=C5` (140/61 ≤ 7/3), `C5<=C7` (7/3 ≤ 201/61).

Official v7 verifier on the frozen manifest: `exit 2`, `passed:false`,
`failed_checks = ['gate0.monotonicity.P6_le_Kbar_3']`.

## Files / reproduction

- `script.py` — self-contained independent reproduction (brute-force hom search,
  fresh PO-1 corner LP, exact Fraction KKT enumeration), emits `output.json`.
- `output.json` — captured output.
- `gate_v7_P2-W04-CLOSEDWALK-FCC.json`, `gate_v7_P2-W22-MS-QUAD-47.json` —
  official shared v7 gate results on the frozen Round-1 manifests.
- `submission.json` — machine-readable summary.

```bash
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p2-w11
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```
