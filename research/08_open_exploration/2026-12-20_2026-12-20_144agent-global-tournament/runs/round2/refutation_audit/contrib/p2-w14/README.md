# p2-w14 — Clean-room Fraction re-implementation of the gate-v7 co-homomorphism checks

**Agent:** `p2-w14` · **Pod:** `pod2_vrana` · **Workstream:** Round-2 `refutation_audit` · **Status:** `computer-assisted (exact arithmetic)` / **verdict: refuted**

## Assignment
Clean-room re-implementation of the six gate-v7 co-homomorphism (monotonicity) checks using exact
`fractions.Fraction` arithmetic, independently reproducing that

* **P2-W04-CLOSEDWALK-FCC** fails **4** co-hom checks:
  `P3 <= Kbar_2`, `C4 <= Kbar_2`, `P6 <= Kbar_3`, `P6 <= C7`;
* **P2-W22-MS-QUAD-47** fails **1**:
  `P6 <= Kbar_3` (`phi(P6) = 201/61 > 3 = phi(Kbar_3)`).

No candidate evaluator and no shared verifier code was imported. All graph definitions and maps
were re-implemented from scratch; the frozen Round-1 files were only read for a post-hoc numeric
cross-check.

## Co-homomorphism maps verified edge-by-edge (`bar(lower) -> bar(upper)`)
A relation `lower <= upper` is certified by a graph homomorphism `bar(lower) -> bar(upper)`.
All six maps check out (`hom_maps_ok` all `true` in `output.json`):

| relation | map `f: bar(lower) -> bar(upper)` | edges checked |
|---|---|---|
| `Cbar7 <= C5` | `[0,2,0,2,4,1,3]` | 14/14 |
| `C5 <= C7` | `[0,0,2,2,4]` | 5/5 |
| `P3 <= Kbar_2` | `[0,0,1]` | 1/1 |
| `C4 <= Kbar_2` | `[0,0,1,1]` | 2/2 |
| `P6 <= Kbar_3` | `[0,0,1,1,2,2]` | 10/10 |
| `P6 <= C7` | `[0,0,2,2,4,4]` | 10/10 |

The gate-v7 check is `phi(lower) <= phi(upper) + 1e-12` (implemented as `Fraction(1, 10**12)`).

## Independent values and verdicts

### P2-W22-MS-QUAD-47 — exact rational KKT support enumeration
`q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x`, `phi = 1/q`; all values are exact rationals obtained by
enumeration of all nonempty supports `S`, exact Gaussian elimination of `M_SS x = 1`, `x > 0`.

| graph | q exact | phi exact | float |
|---|---:|---:|---:|
| Kbar_2 | 1/2 | 2 | 2.0 |
| Kbar_3 | 1/3 | 3 | 3.0 |
| P3 | 1/2 | 2 | 2.0 |
| C4 | 1/2 | 2 | 2.0 |
| P6 | 61/201 | **201/61** | 3.295081967213115 |
| C5 | 3/7 | 7/3 | 2.3333333333333335 |
| C7 | 61/201 | 201/61 | 3.295081967213115 |
| Cbar7 | 61/140 | 140/61 | 2.2950819672131146 |

Checks (exact Fractions, tolerance 1/10^12):
- `P6_le_Kbar_3`: `201/61 <= 3 + 1e-12` is **FALSE**; exact excess `201/61 - 3 = 18/61 = 0.29508196721311475`.
- `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_C7`, `Cbar7_le_C5`, `C5_le_C7`: PASS (P6=C7 and P3,Kbar2/C4,Kbar2 equalities hold).

**MS-QUAD fails exactly 1 of 6: `P6_le_Kbar_3`.**

### P2-W04-CLOSEDWALK-FCC — exact integer walks + rational interval weights + exact rational LP duals
`N = I + A`, `c_j(v) = (N^j)_{vv}` (exact integers), `w_v = c4(v)^3 c5(v)^{-2.23} = c4^3 / c5^{223/100}`.
`C(G) = D_w QSTAB(G)^circ cap STAB(G)^circ`, `phi(G) = 1 / max_{b in C(G)} min_v b_v`.
For each `w_v` we construct an exact rational enclosure `[L_v,U_v]` via integer 100th-root bisection:
`L_D^100 <= c5^223 <= U_D^100` is checked with big integers (resolution 2^-80).

- Empty graphs: `w=1`, `Kbar_2: phi=2`, `Kbar_3: phi=3` exactly.
- Regular vertex-transitive graphs: `phi = chi_bar_f(G)/w`, with exact `chi_bar_f(C4)=2, C5=5/2, C7=7/2, Cbar7=7/3`
  (the uniform clique cover; the `STAB^circ` constraints are certified non-binding via `w*alpha <= chi_bar_f`).
- `P3`, `P6`: the corner LP `max t s.t. x=sum_C q_C 1_C, q>=0, sum q<=1, t<=w_v x_v, sum_{v in I} w_v x_v<=1`
  was re-implemented independently. An exact rational **dual LP certificate** (rounded from an independent
  HiGHS dual solve, repaired and verified in exact `Fraction` arithmetic against the `[L_v,U_v]` enclosures)
  gives certified upper bounds on `t*` and hence certified lower bounds on `phi`:
  - `P3`: `1/t* >= 709041/290951 = 2.436977360449... > 2`
  - `P6`: `1/t* >= 957742/283883 = 3.373720863877... > 3`
  - `C4`: `phi in [2.06851008929228..., 2.068510089292281...] > 2`
  - `C7`: `phi <= 3.278602262107159...`
  - `C5`: `phi in [2.55161058459561..., 2.55161058459562...]`
  - `Cbar7`: `phi in [2.40625488220066..., 2.40625488220067...]`

| check | W04 exact-interval verdict | exact margin |
|---|---|---|
| `P3_le_Kbar_2` | **FAIL** (`phi(P3)>=2.436977... > 2`) | `+0.4369773604` |
| `C4_le_Kbar_2` | **FAIL** (`phi(C4)>=2.068510... > 2`) | `+0.0685100893` |
| `P6_le_Kbar_3` | **FAIL** (`phi(P6)>=3.373720... > 3`) | `+0.3737208639` |
| `P6_le_C7` | **FAIL** (`phi(P6)>=3.373720... > phi(C7)<=3.278602...`) | `+0.0951186018` |
| `Cbar7_le_C5` | PASS (`2.4062549 < 2.5516106`) | slack `0.1453557024` |
| `C5_le_C7` | PASS (`2.5516106 < 3.2786023`) | slack `0.7269916775` |

**W04 fails exactly 4 of 6: `P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `P6_le_C7`.**

### Numeric cross-check against frozen Round-1 outputs (read-only)
Our independently computed floats match the frozen candidate `output.json` values: MS-QUAD to `<=4.5e-16`,
W04 regular graphs to `<=4.5e-16`; W04 P3/P6 certified lower bounds are within `2.8e-12` / `3.4e-11` of the
published values (our clean-room LP float values match exactly).

## Evidence classification
- **Computer-assisted (exact arithmetic):** all verdicts above. MS-QUAD values are exact rationals from
  KKT support enumeration. W04 regular-graph values use exact rational root enclosures (certified with
  big-integer inequalities); W04 P3/P6 failure bounds use exact rational dual LP certificates verified
  against those enclosures. Every gate comparison is performed with `Fraction` arithmetic and tolerance
  `1/10^12`. All co-homomorphism maps are checked edge-by-edge.
- **Numerical only:** the float LP cross-check values (agree to ~1e-15).
- **Not claimed:** no global inequality, no new bound, no modification of Round-1 artifacts.

## Files / reproduction
```
runs/round2/refutation_audit/contrib/p2-w14/
  script.py       clean-room exact evaluator + checks (deterministic, ~0.3 s)
  output.json     exact captured output (includes intervals, Fraction strings, maps, dual certificates)
  README.md
  submission.json
```
Command (from campaign root):
```
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error \
  runs/round2/refutation_audit/contrib/p2-w14/script.py
```
