# Pod S — POD_REPORT (Phase 26)

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / task | `tree-6be26c8968d658d3` / `task-147` |
| Phase | 26 — arbitrary-p R_J slicing violations/equality crystals |
| Write scope | `runs/phase26/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-26 complete |

## Verdict
**Arbitrary-p slicing inequality R_J(p)≥Σw_aR_J(p_a) is FALSE.** Lead witness n2 D=−.04867655767; w1 found **90 negative-surplus arbitrary distributions**: n2 52/959 min **D=−.09094932236** (support5), n3 38/494 min **D=−.06873338256** (support5); w5 independently matched. w4 found arbitrary-p n2 with **R_J itself negative** (−.000276158, weighted slices +.000001503,D=−.000277661); R_J≥0 also false off P_n. All known P_n points remain positive/satisfy inequality (p2 D .124612993, H .081251211,p1² .204999903,uniform .703599411,p1³ .204999903,p1⊗p2 .204999903,uniform3 .703599411); P_n restriction essential; no P_n violation or P_n R_J≤0 found. **Equality families:** crystals supported on independent sets: R_J=0,E=0,target0, deterministic rows, slices also crystals, D=0 (0=0); positive-R_J equality p=w⊗r with w supported on an independent set of first coordinate and r arbitrary on rest: first coordinate deterministic, slices all r, R_J(p)=R_J(r)=weighted slice; tested n2 w⊗uniform7 R_J=.703599410785,D≈4e−16; n3 w⊗uniform49 R_J=1.407198821570,D≈2e−15. Not all first-marginal-independent distributions equality: different slices D=−.017228<0. **P_n exclusion:** no crystal in P_n (W_SS=I would force p_x=θ^-n support and |S|=θ^n, impossible θ²=11.0069>α2=10, θ³=36.5173>α3=33); rigorous support residual lower bounds .0091480277(n2)/.0029187369(n3); ℓ1 lower .0914802772/.0963183171. Nonzero-R_J equality examples δ⊗p1 (r∞.21056), δ⊗p2/δ⊗p1² (r∞.06347) far from P_n; no zero-residual equality found. w3 p2 tradeoff baseline D=.114214659 is wrong (naive q weighting; correct .124612993) — flagged; crystal exclusion bounds independent/valid. n3 H→crystal D initially rises to .278618 at t=.2 then falls to0 at residual .01287236; no D→0 near P_n. w5 final audit pass true,audit_complete true. No finite-only Θ claim.

## Key points
- w1: 90 negatives; best witnesses saved; lead example verified.
- w2: crystal equality, positive-RJ equality w⊗r, random310 families only; no equality in P_n.
- w3: rigorous crystal exclusion bounds, equality distances/tradeoff; p2 tradeoff bug flagged.
- w4: theory/proof crystal equality/P_n contradiction; arbitrary-p R_J negative example; n1 evidence.
- w5: final audit pass; independently verified violations/crystals/exclusion; no P_n violation/R_J≤0 Pn.
- Lead: found lead violation; synthesis.

## Blockers
Arbitrary-p inequality false; equality characterization incomplete; quantitative exclusion only rigorous for crystals, other equality families sampled far from P_n but no general uniform lower bound; P_n positivity/surplus unproved; w3 p2 tradeoff numeric bug; no finite-only Θ claim; corridor unchanged.

Files: PHASE26_RESULTS.md, BLOCKER.md, LEDGER.md, ROSTER.json,
POD_REPORT.md/json, README.md, lead/, w1_violation_search/,
w2_equality_crystals/, w3_exclusion_quant/, w4_equality_theory/,
w5_phase26_audit/.
