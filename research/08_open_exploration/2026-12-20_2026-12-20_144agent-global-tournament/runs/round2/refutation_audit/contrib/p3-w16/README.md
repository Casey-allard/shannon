# Round-2 refutation audit (p3-w16) — gate-v7 co-homomorphism kills of P2-W04 and P2-W22

- **Agent:** `p3-w16` · **Pod:** `pod3_globald` · **Workstream:** `refutation_audit` (Round 2, root gate v7)
- **Status:** `refuted` (both round-1 candidates confirmed dead) · **is_candidate:** `false`
- **Verdict:** gate v7's co-homomorphism refutations of `P2-W04-CLOSEDWALK-FCC` and `P2-W22-MS-QUAD-47` are **correct**. Rescue attempts failed; no candidate survives under the Vrana Species-2 contract.

## Reproduction

```
cd research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2/refutation_audit/contrib/p3-w16
CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
```

Wall time ≈ 6 s. `script.py` prints one JSON object (captured verbatim in `output.json`). It does **not** read any stored round-1 `gate_result.json` or `output.json`: it imports both round-1 `evaluate.py` modules fresh, calls their `compute_values()`, recomputes the relevant values with an independent implementation, and runs the frozen `checks/verify_candidate.py` (v7) fresh, writing `v7_fresh/gate_v7_P2-W04.json` and `v7_fresh/gate_v7_P2-W22.json`.

## Fresh gate v7 result

`checks/verify_candidate.py` gate version `2026-12-20-v7`; both runs `passed: false`, exit code 2.

| candidate | evaluator runtime | failed v7 checks |
|---|---:|---|
| `P2-W04-CLOSEDWALK-FCC` | 1.23 s | `gate0.monotonicity.P3_le_Kbar_2`, `C4_le_Kbar_2`, `P6_le_Kbar_3`, `P6_le_C7` |
| `P2-W22-MS-QUAD-47` | 1.46 s | `gate0.monotonicity.P6_le_Kbar_3` |

(For P2-W04 the previously checked `Cbar7<=C5`, `C5<=C7` pass; for P2-W22 the other five monotonicity checks pass, including `P6<=C7` at equality 201/61.)

## Graph definitions, complement order, and co-homomorphisms

All graphs were rebuilt from standard definitions and checked adjacency-for-adjacency against the graph builders inside both round-1 evaluator modules (`definitions_match` all true; `C5_sq` strong-product definition also matches).

- `Kbar_m` = **empty graph on m vertices** (complement of `K_m`, no edges) — both candidates use `empty_graph(m)`; `Kbar_2=2` isolated vertices has `C` = simplex and `φ=2` exact, `Kbar_3` gives `φ=3` exact.
- `P3,P6` = paths on 3/6 vertices; `C4,C5,C7` = cycles; `Cbar7 = complement(C7)` (4-regular).
- Co-homomorphism order `G <= H` means a map `f: V(G) -> V(H)` that maps **every distinct non-adjacent pair of G to a distinct non-adjacent pair of H** (a homomorphism of complements, injective on non-edges). This is the order under which Vrana contravariance `b in C(H) => b o f in C(G)` is stated, and it is the order used by the gate names. Maps used (exhaustively verified over all non-adjacent pairs):

| gate pair | explicit map `G -> H` | non-adjacent pairs checked | passes |
|---|---|---:|---|
| `P3 <= Kbar_2` | `[0,0,1]` | 1 | true |
| `C4 <= Kbar_2` | `[0,1,1,0]` | 2 | true |
| `P6 <= Kbar_3` | `[0,0,1,1,2,2]` | 10 | true |
| `P6 <= C7` | `[0,1,2,3,4,5]` | 10 | true |
| `Cbar7 <= C5` | `[0,2,4,1,3,0,2]` | 7 | true |
| `C5 <= C7` | `[0,0,2,2,4]` | 5 | true |

**Monotonicity direction is not a bug.** If `b in C(H)` pulls back to `b o f in C(G)` for a co-hom `f:G->H`, then for `b*` maximizing `min_v b_v` over `C(H)` we have `b* o f in C(G)` and `min_u (b* o f)_u = min_u b*_{f(u)} >= min_v b*_v`; hence `t(G)=max_{b in C(G)} min_v b_v >= t(H)` and `φ(G)=1/t(G) <= 1/t(H)=φ(H)`. So the gate's checks `φ(lower) <= φ(upper)` are necessary for any cone family satisfying Vrana contravariance, and the reversal direction cannot rescue either candidate.

## Independent recomputation — P2-W04-CLOSEDWALK-FCC

Candidate formula: `c_j(v)=((I+A)^j)_{vv}`, `w_v=c4(v)^3*c5(v)^(-2.23)=c4^3/c5^(223/100)`, `C(G)=D_w QSTAB(G)^circ ∩ STAB(G)^circ`, `φ(G)=1/max_{b in C(G)} min_v b_v`.

Independent implementation: exact integer closed-walk counts; rigorous rational enclosures `[w_lo,w_hi]` of each `w_v` (prec=25 digits, obtained by integer 100th-root bounds and verified by exact integer comparisons `B^100 <= c5^223*10^2500 < (B+1)^100`); two exact rational LP certificates (primal + dual, exact `Fraction` arithmetic) per graph, one with `w_lo` and one with `w_hi`, giving rigorous intervals `t_lo <= t* <= t_hi` and hence `[1/t_hi, 1/t_lo]` for `φ(G)`.

| graph | c4 / c5 | independent exact interval for φ (float endpoints) | fresh candidate value | agreement |
|---|---|---:|---:|---|
| Kbar_2 | 1 / 1 | [2.0, 2.0] (exact 2) | 2.0 | yes |
| Kbar_3 | 1 / 1 | [3.0, 3.0] (exact 3) | 3.0 | yes |
| P3 | [9,17,9] / [21,41,21] | [2.4369773604518072, 2.4369773604518072] | 2.4369773604518072 | yes |
| C4 | 21 / 61 | [2.068510089292281, 2.068510089292281] | 2.068510089292281 | yes |
| P6 | [9,18,19,19,18,9] / [21,46,51,51,46,21] | [3.3737208639109952, 3.3737208639109952] | 3.373720863910995 | yes |
| C7 | 19 / 51 | [3.2786022621071584, 3.2786022621071584] | 3.278602262107158 | yes |
| C5 | 19 / 53 | [2.5516105845956156, 2.5516105845956156] | 2.5516105845956156 | yes |
| Cbar7 | 93 / 451 | [2.4062548822006637, 2.4062548822006637] | 2.4062548822006633 | yes |

(Exact rational endpoints are in `output.json`; the intervals are tighter than 1e-15, and the fresh float value agrees within 4.5e-16.)

**Proven violated inequalities (exact interval residual lower bounds):**

| check | independent φ lower-minus-upper | exact residual lower bound |
|---|---:|---|
| `P3 <= Kbar_2` | +0.43697736045180724 | > 0, fraction in `output.json` |
| `C4 <= Kbar_2` | +0.0685100892922811 | > 0, fraction in `output.json` |
| `P6 <= Kbar_3` | +0.37372086391099535 | > 0, fraction in `output.json` |
| `P6 <= C7` | +0.09511860180383702 | > 0, fraction in `output.json` |

Closed-form witnesses for two of them (rigorous with exact integer arithmetic):
- `P3`: `φ(P3)=2/w_endpoint` with `w_endpoint=9^3/21^(223/100)`; `9^300 < 21^223` exactly ⇒ `w_endpoint<1` ⇒ `φ(P3)>2=φ(Kbar_2)`.
- `C4`: `φ(C4)=2/w` with `w=21^3/61^(223/100)`; `21^300 < 61^223` exactly ⇒ `w<1` ⇒ `φ(C4)>2`.

### Direct cone-level contravariance witness (stronger than scalar monotonicity)

`C(Kbar_2)` = simplex `{b>=0: b_a+b_b<=1}` (`w=1`); take `b=(1,0)`, a vertex. With co-hom `f: P3 -> Kbar_2`, `f=[0,0,1]`, `b o f=(1,1,0)`. The `STAB(P3)^circ` constraints hold (`b0+b2=1`, `b1=1`), but the `QSTAB` part fails: the test point `x=(1/2,1/2,0)` lies in `QSTAB(P3)` and `(b o f / w) . x >= 1.0111565876189041 > 1` (rigorous rational lower bound from the rational weight upper bounds; exact fraction in `output.json`). Hence `b in C(Kbar_2)` but `b o f not in C(P3)`: **co-hom contravariance fails**, not merely the scalar gate.

## Independent recomputation — P2-W22-MS-QUAD-47

Candidate formula: `φ(G)=1/min_{x in Δ} x^T (I+(4/7)A_G) x`, i.e. `q(x)=sum_i x_i^2 + (8/7) sum_{i~j} x_i x_j` on `sum x_i=1, x>=0`; `φ=1/q_min`.

Independent projected-gradient solver (own code, 80 starts, 8000 iters, seed 20261220) reproduces all fresh candidate values to ≤4.5e-16 (P6: 3.2950819672131146 vs 3.295081967213115). Exact rational `x` witnesses (`Fraction` arithmetic):

| graph | rational x (sum=1 exactly) | exact q(x) | exact φ lower bound |
|---|---|---:|---:|
| Kbar_2 | [1/2, 1/2] | 1/2 | 2 |
| Kbar_3 | [1/3, 1/3, 1/3] | 1/3 | 3 |
| P3 | [1/2, 0, 1/2] | 1/2 | 2 |
| C4 | [1/2, 0, 1/2, 0] | 1/2 | 2 |
| **P6** | **[61/201, 0, 49/201, 7/67, 7/67, 49/201]** | **61/201** | **201/61** |
| C7 | [61/201, 0, 49/201, 7/67, 7/67, 49/201, 0] | 61/201 | 201/61 |
| C5 | [1/5]*5 | 3/7 | 7/3 |
| Cbar7 | [0, 0, 0, 3/20, 7/20, 7/20, 3/20] | 61/140 | 140/61 |

For `Kbar_m`, `q_min=1/m` exactly (Cauchy–Schwarz `sum x_i^2 >= 1/m`), so `φ(Kbar_3)=3` exactly. The P6 witness gives `q_min(P6) <= q(x)=61/201 < 1/3`, hence **`φ(P6) >= 201/61 = 3.2950819672131146 > 3 = φ(Kbar_3)`**, violating `P6 <= Kbar_3`. Exact residual lower bound: `201/61 - 3 = 18/61 = 0.29508196721311475 > 0`. The other five v7 monotonicity checks for P2-W22 pass (`P3=Kbar_2=2`, `C4=Kbar_2=2`, `P6=C7=201/61`, `Cbar7=140/61 < C5=7/3 < C7=201/61`).

## Rescue attempt — what was checked and why nothing rescues the candidates

1. **Graph-definition bug?** None: adjacency matrices of all nine small graphs match between our from-scratch builders and both candidate modules; `Kbar_m` is the edgeless graph in both.
2. **Complement-order / `Kbar` convention bug?** None: `Cbar7=complement(C7)`; the six gate pairs are true co-homomorphisms in the complement-homomorphism order, and all six pass exhaustive non-edge checks (table above). Under ordinary edge-preserving homomorphism order the earlier gate pairs `C5<=C7`, `Cbar7<=C5` would not even exist, confirming the gate uses the co-hom order.
3. **Map bug?** None: explicit maps listed above, each verified on every distinct non-adjacent pair.
4. **Monotonicity-direction bug?** None: contravariance implies `φ(G)<=φ(H)` for a co-hom `f:G->H` (proof above). Reversing the inequality would contradict the definition of `φ`.
5. **Normalization bug?** None: integer closed-walk counts reproduce the candidate's rounded float weights; the exponent `-2.23=-223/100` is exact; `w` is tensor-multiplicative; the P2-W22 quadratic form uses `A` with off-diagonal 1s, so `x^T A x = 2 sum_{edges} x_i x_j`, matching the manifest's `(8/7) sum_{ij in E}` term; `x` sums to 1 exactly in the rational witnesses.
6. **Valid interpretation rescue?** None within the tournament contract.
   - P2-W04: `C(G)` is explicitly a Vrana cone family; both scalar monotonicity failure and the direct cone witness `b=(1,0)` refute co-hom contravariance. Not a spectral point.
   - P2-W22: `φ` remains a valid upper bound on `α` (`φ>=α`) and is not refuted as an arbitrary non-monotone upper-bound formula; its failure is specifically of the Vrana co-hom monotonicity required by gate v7. Its only open PO-2 obligation (global strong-product submultiplicativity) was unproved anyway, and the monotonicity failure kills the PO-2 obligation independently.
7. **Conclusion:** no rescue. PO-1 and PO-2 obligations are dead; both candidates are `refuted` at gate v7.

## Files

- `script.py` — self-contained audit script (fresh candidate imports, independent graph/interval/LP computations, co-hom checks, direct cone witness, fresh v7 verifier runs). No stored gate results trusted.
- `output.json` — exact captured stdout of `script.py` (all exact rational endpoints, residuals, maps, witnesses, fresh gate summaries).
- `v7_fresh/gate_v7_P2-W04.json`, `v7_fresh/gate_v7_P2-W22.json` — frozen verifier v7 outputs written by this audit.
- `submission.json` — evidence-contract record (`is_candidate: false`, `status: refuted`).
- `README.md` — this file.

Round-1 artifacts were read only. All new writes are confined to `runs/round2/refutation_audit/contrib/p3-w16/`. (The earlier PO-1 closure search was stopped at the round-2 redirect; its halted artifacts remain under `runs/round2/po1_closedwalk_fcc/contrib/p3-w16/` and found no closure violation up to `|V(G)|+|V(H)|=12`.)
