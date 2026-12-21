# p2-w09 — independent refutation-audit reproduction (gate v7 co-homomorphisms)

**Agent:** `p2-w09` · **Workstream:** `refutation_audit` · **Gate version:** `2026-12-20-v7`  
**Object:** `P2-W04-CLOSEDWALK-FCC`  
**Status:** `computer-assisted (exact arithmetic)` for the clean-room LP values; the four homomorphism maps are exact finite combinatorial certificates. Never imported any candidate evaluator.

Files: [`script.py`](script.py), [`output.json`](output.json), [`submission.json`](submission.json), [`README.md`](README.md).  
SHA256: `script.py` = `fa52f0cff13bc730daf1a61a758a2e03cd323c061b7315b39afc57b466da9d9d`; `output.json` = `7cf1e21228e88f7b79a8d4d35c121b5b35fde868a0d04ff527d2742e3e64f8a9`.

## 1. Four explicit co-homomorphism maps (all verified edge-by-edge)

A relation `H <= G` in Vrana's co-order is a graph homomorphism `bar(H) -> bar(G)`.
`script.py` checks every ordered edge pair of `bar(H)`; all four maps are homomorphisms:

| Relation | Map `bar(H) -> bar(G)` | domain edges checked | `is_homomorphism` |
|---|---|---:|---|
| `P3 <= Kbar_2` | `bar(P3) -> K2`: `0->0, 1->0, 2->1` (list `[0,0,1]`) | 2 ordered pairs | **true** |
| `C4 <= Kbar_2` | `bar(C4)=2K2 -> K2`: `0->0, 1->0, 2->1, 3->1` (`[0,0,1,1]`) | 4 ordered pairs | **true** |
| `P6 <= Kbar_3` | `bar(P6) -> K3`: colour classes `{0,1}->0, {2,3}->1, {4,5}->2` (`[0,0,1,1,2,2]`) | 20 ordered pairs | **true** |
| `P6 <= C7` | `bar(P6) -> bar(C7)`: `i -> i` for `i=0..5` (`[0,1,2,3,4,5]`) | 20 ordered pairs | **true** |

For the last map, every non-edge `|i-j|≥2` of the path maps to cyclic distance `2..5`, i.e. a non-edge of `C7` = an edge of `bar(C7)`. For `P6<=Kbar_3`, the classes are the three edges of `P6`, i.e. independent sets in `bar(P6)`, so `P6` is properly 3-coloured by them.

Each verified homomorphism `bar(H)->bar(G)` forces `phi(H) <= phi(G)` for every co-homomorphism-monotone functional.

## 2. Independent clean-room recomputation of the W04 corner values

`phi_w04(G)` is computed directly from the frozen definition
`w_v=c4^3 c5^-2.23`, `C(G)=D_w QSTAB(G)^circ ∩ STAB(G)^circ`,
`phi(G)=1/max_{b∈C(G)} min_v b_v`, by a single LP over `(b, alpha, t)` with
`t <= b_v`, `b_v <= w_v sum_{C∋v} alpha_C`, `sum alpha <=1`,
`sum_{v∈I} b_v <=1` for maximal independent sets `I`. The closed-walk counts `c4,c5`
are exact Python integers. No other agent's evaluator or code is imported.

| graph | exact `c4` (first vertices) | exact `c5` | clean-room `phi` | redirect reference |
|---|---|---:|---:|---:|
| `Kbar_2` | `[1,1]` | `[1,1]` | `2.0000000000` | 2 |
| `Kbar_3` | `[1,1,1]` | `[1,1,1]` | `3.0000000000` | 3 |
| `P3` | `[9,17,9]` | `[21,41,21]` | `2.4369773605` | 2.4369773605 |
| `C4` | `[21,21,21,21]` | `[61,61,61,61]` | `2.0685100893` | 2.0685100893 |
| `P6` | `[9,18,19,19,18,9]` | `[21,46,51,51,46,21]` | `3.3737208639` | 3.3737208639 |
| `C7` | `[19]*7` | `[51]*7` | `3.2786022621` | 3.2786022621 |

## 3. Resulting gate-v7 inequalities — all four FAIL

Gate v7 checks `phi(lower) <= phi(upper) + 1e-12`:

| gate check | lower | upper | excess `phi(lower)-phi(upper)` | passed |
|---|---|---:|---:|---|
| `gate0.monotonicity.P3_le_Kbar_2` | 2.4369773605 | 2 | **+0.4369773605** | **false** |
| `gate0.monotonicity.C4_le_Kbar_2` | 2.0685100893 | 2 | **+0.0685100893** | **false** |
| `gate0.monotonicity.P6_le_Kbar_3` | 3.3737208639 | 3 | **+0.3737208639** | **false** |
| `gate0.monotonicity.P6_le_C7` | 3.3737208639 | 3.2786022621 | **+0.0951186018** | **false** |

All four excesses are many orders of magnitude above the `1e-12` tolerance, so `P2-W04-CLOSEDWALK-FCC` fails gate v7 at all four verified co-homomorphisms. Combined with the independent P1–P4 refutation in
`runs/round2/po1_closedwalk_fcc/contrib/p2-w09/`, the object is proof-level killed as a Vrana spectral point.

## 4. Reproduction

```bash
cd runs/round2/refutation_audit/contrib/p2-w09
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```
Deterministic, runtime ≈ 1 s, no `__pycache__`, no Round-1 files modified.
