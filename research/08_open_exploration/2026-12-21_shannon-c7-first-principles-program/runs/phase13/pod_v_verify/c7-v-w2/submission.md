# c7-v-w2 — Phase 13 submission: m4 α closures (Pod L) and m5 quotient screening (Pod S)

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-111; tree-6be26c8968d658d3). **Targets:** `runs/phase13/pod_l_lower/`, `runs/phase13/pod_s_spectral/`. **Machine-readable:** `submission.json` (7 entries, 8 doc issues).

## 0. Explicit answer
**No complete proof of Θ(C7).** Corridor unchanged `3.2588407547461085≤Θ(C7)≤θ=3.3176672073940954`; no finite-only Θ claim. Pod L m4 direct MILPs/no16 closures (no α(C7^4)=108): **α=15 exact for (1113),(1112); α=14 exact for (0123),(1122),(0113); (0112) 14≤α≤15; no16 in all six; (1123)=15 retained**. Authority only `108≤α(C7^4)≤112` (Lean114); 108 not exact/never used upper; Phase12 upper15 via108 retracted. Pod S m5: 14 orbits, 12 θ-tight numerically at θ^5/7=57.420379786, two non-tight; α lower verified28–38, upper floorθ36/54/57; ratios .627–.767; exact α/θ′/Θ-tightness open; screening negative. Invalid initial lead α343/all-vertex and w1 α0/empty MILP outputs refused as model bugs. Prior conditional bounds/refutations/α(Q_H²)=21/K1 unchanged.

## 1. Verdict ledger
| id | claim | verdict |
| :--- | :--- | :--- |
| P13-M4-ALPHA-DIRECT-EXACT-CLOSURES | α=15 exact (1113,1112), α=14 exact (0123,1122,0113), (0112)14≤α≤15, no16 all six | **VALID** (direct finite certificates; no108) |
| P13-M4-THETA-VALUES-NUMERIC-MISLABEL | six Lovasz-tight17.307456172; non-tight0012 11.006916,0113 16.576864; θ′ deg68 17.180196, deg74 15.367025; w5 mislabels θ′ as θ | **VALID_FRAGMENT** (numeric; doc error) |
| P13-M5-THETA-SCREENING-NEGATIVE | 14 orbits; 12 θ-tight numerically; α witnesses28–38 verified; upper floorθ36/54/57; ratios .627–.767; exact α/Θ-tightness open | **VALID_FRAGMENT** (negative screen; numeric θ) |
| P13-LIFT-EQUALITY-2D-STRUCTURED | lift equality valid; H3⊕H3 α21 targetθ27.21453 ratio.7716; K49⊠C7² .9085 but θ11.0069 below target | **VALID_FRAGMENT** (proof valid one-way; open) |
| P13-SOLVER-ARTIFACT-AUDIT | initial lead α343/all-vertex and w1 α0/empty invalid model bugs; caught; no invalid value used; bb_lower naming etc | **VALID_FRAGMENT** (artifact audit) |
| P13-ROOT-DOCS-AUDIT | roots accurate/honest; minor doc errors no16 coverage/θ mislabel/stale snapshot/partial theta audit | **VALID_FRAGMENT** |
| P13-PRIOR-STATUS-NO-SOLUTION | no Θ proof; finite alpha finite only; prior conditional/K1/α(Q_H²)=21 unchanged | **PRIOR_ART** |

## 2. Exact receipts
- `131_line_orbits_check.txt`: m4 400 lines=40 bad+360 admissible,8 orbits sizes[24,32,32,32,48,48,48,96]; m5 2801=121 bad+2680 admissible,14 orbits sizes[40,80,80,80,120,120,160,160,160,160,240,320,480,480].
- `132_theta_constants_check.txt`: θ=3.317667207394096; θ^4/7=17.307456172184565; θ^5/7=57.420379785867276; θ^6/49=27.214530150240954; m5 12 θ-tight within≤1.5e−9; R00 36.517283269184, R05 54.996518237044.
- `133_m5_witness_check.txt`: all14 Pod S w3 ILS independent sets valid: sizes R00–R13 [28,37,37,36,38,36,37,36,38,36,36,37,37,37], 0 conflicts.
- `134_m4_alpha_witness_check.txt`: w1 witness15_1113 and witness15_1112 size15 0 conflicts valid; w4 deg74_result status kOptimal alpha14 witness_valid True.
- Direct MILP logs: w1 no16_1113 kInfeasible148.4s nodes5629; no16_1112 kInfeasible244.9s nodes26301; no16_1122 kInfeasible85.2s nodes4649; no16_0112 kInfeasible149.0s nodes32594; w3 1122 kOptimal14 gap0 347.38s;0123 kOptimal14 gap0 128.3s; w4 deg74 kOptimal14 120.3s; deg68 kTimeLimit incumbent14 dual bound−14 ⇒α≤15 300.3s; w2 verification phase12 w3 1123 kOptimal15 78.3s.
- Invalid: lead initial addRows starts bug → all343 bad_pairs13377; w1 initial addVars [−1,0] → alpha0 empty; w2 flagged; w1 invalid removed; lead overwritten valid kTimeLimit size14 bad_pairs0 lower-only, old log trace remains. No invalid value in final exact claims.
- θ doc: w2 six tight17.307456; non-tight0012 11.006915699,0113 16.576864043; w5 README wrongly labels θ′17.180196/15.367025 as θ for 0112/0113; θ′ deg68 17.180196<θ,deg74 15.367025<θ. θ numerical LP not exact algebra; θ′ m5 open.
- Pod S: w5 partial9/14 theta consistent; remaining5 worker-only; w3 witnesses/w4 not audited by w5, I verified witnesses. Lift equality valid one-way; H3⊕H3 θ27.21453 α21 phase9 exact .7716; K49⊠C7² .9085 θ11.0069 below target; no proof.
- Prior: α(Q_H²)=21 finite stands; conditional Θ bounds unchanged conditional only; K1 n2 lower .092765173 gap .000491897; p*,n2 s<1,n4 global OPEN; no unconditional Θ; EOH out of scope.

Deliverables: README.md, submission.json, submission.md, scripts/60,140+carried, outputs131–134 receipts,poll log,pod_l/pod_s snapshots. All runs pinned.
