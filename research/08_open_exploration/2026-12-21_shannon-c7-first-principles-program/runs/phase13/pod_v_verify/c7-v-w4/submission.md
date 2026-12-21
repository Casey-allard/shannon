# c7-v-w4 — Phase-13 independent audit: Pod S m5/higher theta-tight quotients, lift theorem, Pod L m4 alpha closures

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-111`
**Window:** 2026-12-21 17:01–17:12 EST. Write scope: `runs/phase13/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 11 candidates (`S13-01..S13-07`, `L13-01..L13-03`, `ALL13-01`).

## 0. FINAL ANSWER

**No complete proof of Θ(C7) exists in the audited Pod S/Pod L phase-13 material; no theta-tightness proof; no `α(C7⁴)=108` misuse in the verified exact per-graph results.** Corridor unchanged `3.2588407547461085 < Θ(C7) ≤ 3.3176672073940954`. No finite-only Θ claim. Pod A phase13 absent; Pod L root not present at cutoff (worker outputs audited).

### Pod S — m=5 line quotients / higher theta-tight screening
- **Exact line/orbit enumeration (S13-01, VALID):** F7⁵ projective lines `2801`; `2680` admissible (`H∩D5={0}`), `121` bad; under signed coordinate perms (order3840) **14 orbits** sizes `[40,120,120,80,160,160,240,480,80,80,160,320,160,480]`. w5 independently reproduced counts/sizes. Each `Q_H` has 2401 vertices, degrees188–242, simple connected.
- **Theta table (S13-02, VALID NUMERICAL LP; partial independent audit):** target `θ(C7)^5/7=57.42037978586719`. w2 completed all14: **12 θ-tight** within `1e-8` (typical ~1e-12; max deviation `1.5e-9`; dual gaps ≤`7.92e-10`); non-tight only
  `(0,0,0,1,2)` degree188 **θ=36.517283269 = θ(C7)³** and `(0,0,1,1,3)` degree224 **θ=54.996518237**.
  **Numerical LP only, not exact algebraic theta/rational certificate.** w5 independently re-solved only **9/14** (consistent); remaining5 are w2-only worker claims (w5 `full_audit=false`). **Schrijver θ′ for m5 not obtained.** My `audit_m5_claims.out` confirms file has14 successes, 12 tight, two exceptions, max dual gap `7.92e-10`.
- **m5 alpha lower bounds (S13-03, VALID FINITE LOWER only):** w3 ILS witnesses sizes `[28,37,37,36,38,36,37,36,38,36,36,37,37,37]`; I independently rebuilt all14 quotient graphs with `m5_lib` and verified **all witnesses unique and conflict-free (0 conflicts)**. α≤floorθ gives upper 36/54/57; **α/θ lower ≤.7668**, tight reps `.627–.662`; exact α open all14, no α(Q²) code; no theta-tightness.
- **Lift theorem (S13-04, VALID PROVED one-way):** for `H≤F7^m`, `|H|=7^d`, `H∩D_m={0}`, quotient `Q_H=Cay(F7^m/H,S)`, `α^H(C7^{mn})=|H|^n α(Q_H^n)` and **`Θ(C7)^m ≥ |H| Θ(Q_H)`**; no injectivity of π needed (preimage independent; H^n-invariant set descends—checked edge argument). If `θ(Q_H)=θ^m/|H|` **and** `Θ(Q_H)=θ(Q_H)`, then `θ^m=|H|θ(Q_H)=|H|Θ(Q_H)≤Θ(C7)^m≤θ^m` ⇒ `Θ(C7)=θ`. Contrapositive: `Θ(C7)<θ` ⇒ every target quotient has `Θ(Q_H)<θ(Q_H)`. Necessary target condition `θ(Q_H)=θ^m/|H|`. **One-way only; no theta-tightness proved.**
- **Structured m=6,d=2 (S13-05, VALID NEGATIVE):** target `θ^6/49=27.2145301502`. `H3⊕H3` gives `Q3⊠Q3`, theta target, exact `α(Q3²)=21`, ratio `.77165` (22→.8084) — only structured family hitting target, low ratio. `H2⊕H4`: `K7⊠Q4`, theta17.307<target, α=α(Q4)=14 exact (Pod L). `H4dim2⊕0²`: `K49⊠C7²`, alpha/theta `10/11.0069=.9085` close to1 but theta far below target27.2145 ⇒ cannot trigger equality implication. No promising target-tight quotient; theta-tightness open.
- **Screening conclusion (S13-06):** no theta-tightness for any of 12 m5 θ-tight or H3⊕H3; no α(Q²) constructions; α/θ far from1 at target; θ′ m5 open; finite α not an asymptotic proof; corridor unchanged, no Theta bound. **Honest negative.**

### Pod L — m=4 exact alpha closures (audited; no 108 misuse)
- **Exact per-graph results (L13-01, VALID COMPUTER-ASSISTED):**
  - `(1,1,1,3)` deg78: **α=15 exact** — no16 feasibility MILP HiGHS `kInfeasible` (148.4s, nodes5629, has_x=false) + conflict-free 15-set witness `p13_witness_0` (my verification).
  - `(1,1,1,2)` deg72: **α=15 exact** — no16 `kInfeasible` (244.9s, nodes26301) + verified conflict-free 15-set `p13_witness_1`.
  - `(1,1,2,2)` deg76: **α=14 exact** — w3 HiGHS `kOptimal` inc14 ub14 gap0 (347.4s) + w1 no16 `kInfeasible` (85.2s, nodes4649) + verified 14-set.
  - `(0,1,2,3)` deg80: **α=14 exact** — w3 HiGHS `kOptimal` inc14 ub14 gap0 (128.3s); witness in log (JSON overwritten).
  - prior `(1,1,2,3)` deg80 α=15 exact (phase12 w3 own MILP), `(0,0,1,2)` deg62 α=10 exact.
  - **Unresolved:** `(0,1,1,2)` deg68 lower14 (w4 valid witness), w4 deg68 feasibility ge15 timed out 181s no witness; w1 infeas_0112 still running at cutoff; upper via theta/theta′ floor ≤17 or lift upper112 gives≤16 ⇒ **not exact**. `(0,1,1,3)` deg74 non-tight lower14, θ′=15.367 ⇒ α≤15, so `14≤α≤15`.
  - My `audit_m4_alpha.out`: rebuilt graphs; `p13_witness_0/1` sizes15 conflicts0; w3 `1122` size14 conflicts0; no16_1113/1112/1122 `kInfeasible`; w3 kOptimal14 ub14 gap0. Model audit: fix vertex0=1 WLOG by translation; variables non-neighbors; edge x_u+x_v≤1; sum free≥15; kInfeasible ⇒ no16-set ⇒ α≤15. Valid. **No `α(C7⁴)=108` used.**
- **Alpha/theta correction (L13-02, PRIOR/VALID):** `α(C7⁴)` only `108≤α≤112` (Lean114); 108 is NOT exact and never used as upper in per-graph MILPs. w2 retracts invalid m≤15 from108; lift upper112 gives≤16 only. Early lead `alpha_1_1_1_3.json` kOptimal size343/bad_pairs13377 invalid model flagged, not used. **Theta table m4:** six Lovasz θ=target17.307456 (`(0,1,2,3),(1,1,1,2),(1,1,1,3),(0,1,1,2),(1,1,2,2),(1,1,2,3)`); five also Schrijver θ′=θ; **deg68 θ′=17.180196<θ** (not θ′-tight); non-tight deg74 θ=16.576864, θ′=15.367025; deg62 θ=θ′=11.006916. θ values numeric LP. w2 alpha table (`15≤…≤16` etc) is stale; w1/w3 phase13 exact closures supersede. Theta-tightness open for Lovasz θ; deg68 θ′<θ would preclude θ-tightness under any multiplicative θ′ bound.
- **L13-03 docs:** Pod L root not present at cutoff17:10 (worker outputs only); no Pod A directory; w2 stale table and early lead invalid MILP flagged; no overclaim in valid exact results; deg68 unresolved; no theta-tightness/Theta proof.

### Root/docs/audit status
- **Pod S root present 17:07**, honest: theta numerical only; θ′ m5 missing; alpha lower only; θ-tightness open; w5 partial9/14, full_audit=false; w1 incomplete excluded; no finite-only Θ; target corrected57.42038. No material overclaim. My audit extends w5 by verifying all14 ILS witnesses and theta table completeness/tight count.
- **Pod A phase13 absent; Pod L root absent at cutoff; corridor unchanged; H3/closure unchanged.**

### Verdict table
| id | object | verdict |
|---|---|---|
| S13-01 | m5 lines/orbits 2801/2680/14 | **VALID EXACT FINITE** |
| S13-02 | m5 theta all14/12 tight | **VALID NUMERICAL LP, partial independent audit9/14**; not exact; θ′ open; theta-tightness NOT proved |
| S13-03 | m5 alpha ILS lower28–38 | **VALID FINITE LOWER witnesses all14 conflict-free**; exact α open; ratio low |
| S13-04 | general lift equality/implication | **VALID PROVED ONE-WAY theorem**; theta-tightness open |
| S13-05 | m6 d2 structured screen | **VALID STRUCTURED NEGATIVE**; only H3⊕H3 target but α/θ.7716; K49⊠C7² high ratio but theta below target |
| S13-06 | m5/higher theta-tight screening conclusion | **OPEN / HONEST NEGATIVE**; no theta-tightness/no high α/θ target; no Theta bound |
| S13-07 | Pod S root/docs/overclaim | **VALID DOC AUDIT**; honest numeric/open labels; w5 partial; w1 excluded; no overclaim |
| L13-01 | m4 exact per-graph alpha closures | **VALID COMPUTER-ASSISTED EXACT** for 1113=15,1112=15,1122=14,0123=14 (+prior1123=15,0012=10); deg68 unresolved, deg74[14,15] |
| L13-02 | no108; m4 theta/theta′ table/corrections | **PRIOR/VALID CORRECTION**; never108 upper; six Lovasz-tight, five θ′-tight, deg68 θ′<θ; w2 alpha table stale; early lead MILP invalid |
| L13-03 | Pod L root/docs | **DOC AUDIT**: root absent cutoff; worker exact results valid; no Pod A; no theta-tightness/Θ |
| ALL13-01 | FINAL | **OPEN / EXPLICIT NO COMPLETE PROOF OF Θ(C7); no theta-tightness; no108 misuse; no Θ bound** |

## 1. Independent receipts (`outputs/`)
| check | result | artifact |
|---|---|---|
| Pod S m5 theta table + all14 ILS witnesses | PASS: 14 theta successes, tight count12, non-tight only R00 `36.51728326918`, R05 `54.99651823704`, max dual gap `7.92e-10`; all14 witnesses rebuilt conflict-free sizes `[28,37,37,36,38,36,37,36,38,36,36,37,37,37]` | `outputs/audit_m5_claims.out` |
| Pod L m4 alpha witnesses/MILP statuses | PASS: witnesses 15/15/14 conflict-free; no16_1113/1112/1122 `kInfeasible`; w3 `kOptimal14 ub14 gap0` for1122/0123; no108 | `outputs/audit_m4_alpha.out` |

## 2. Audit conclusions
1. **No Θ(C7) proof:** the quotient route remains conditional on theta-tightness of a target quotient; none proved; alpha ratios low at target; m6 only H3⊕H3 hits theta but α=21/27.2145. General lift theorem valid one-way.
2. **Theta claims are numerical LP**, not exact algebraic/rational; 9/14 independently re-solved by w5, all14 file consistent; θ′ m5 open; m4 deg68 θ′<θ (five θ′-tight, six Lovasz θ-tight). Do not call θ-tightness of Θ proven.
3. **Exact alpha closures in Pod L are valid computer-assisted per-graph MILPs**, independent of invalid `α(C7⁴)=108`; deg68/deg74 remain open. Early lead invalid model and stale w2 table flagged. `α(C7⁴)` authority `[108,112]` (Lean114); never108 upper.
4. **Pod S w5 audit partial** honestly; I verified witnesses and table counts. Pod L root absent at cutoff; Pod A absent. No finite-only Theta; corridor unchanged; H3 unchanged. No overclaim material beyond stale w2 table/early invalid alpha lead model already flagged.

## 3. Coverage
Polled phase13 dirs 17:01–17:12 EST. Pod S lead/w1–w5 outputs/READMEs; Pod L w1–w5 outputs/scripts/READMEs; Pod V lead files; no Pod A. Anything later not audited.
