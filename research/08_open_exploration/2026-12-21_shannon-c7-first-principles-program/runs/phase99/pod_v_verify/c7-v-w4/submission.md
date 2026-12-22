# c7-v-w4 — Phase-99 FINAL: **n63 outer-A near miss resolved NEGATIVE**. Independently reconstructed actual K63/rank/RREF; computed actual structured global coset min `2.839491093919078` at `tB=(s=0,t=±t*)`, outer `u=0`; lower-bound proof excludes all other cosets. Actual q profiles/H63 minimal fixed point `p*=.5260475418008436` (same as original p*); δ63 `.000595336259924`; effective rate ` .04507576595242737 > γ21 .04507545880914533` by3.07e−7; required p `.5585502265 > p*`, no feasible realizability/improvement. PodE w2 preliminary R63_0 +3.35e−5 mismatch rejected; our baseline matches established exact/PodS w2. **No new candidate/record**; general multi-coset bounds/search no map raises p; finite recurrence-only, **not Θ/capacity**; Rφ sole live positive unproved; R₂ dead finite; α(C7⁴)=108 never upper; n2 OPEN.

**5 entries** S99-01..04,ALL99-01. `submission.json` sha256 `d79ab69980d1c7230448860e792a4935b2301719af4b94aef8e0ecb7d05743f0`.

## S99-01 — actual n63 structure and global structured coset minimum
- Actual K63 reconstructed `K63=[[U,K21],[K42,0]]`, U only column34=−t*; **rank21**, piv `[0,1,2,3,4,7,10,11,21,22,23,24,25,32,34,42,43,44,45,46,53]`, matches w5 nested audit. K42 rank14.
- **R63_0 independent float `2.840086430179002`** matches established exact `2.8400864301790019131509299025945620108826344324050824450144390853989307398615…` and PodS w2 `2.840086430180287` within ~1e−12. **PodE w2 preliminary `R63_0=2.840119953386941` is +3.35e−5 mismatch → rejected as normalization/baseline bug.**
- n42 structured formula `R42(s,t)=R21(t)+P_t(y10=0)R21(s)+P_t(y10=+1)R21(s+t*)+P_t(y10=−1)R21(s−t*)`, `P10≈[.5031465054091663,.24842674729541683,.24842674729541683]`.
- Vectorized all `s∈F7^7`: R42(s,0)=R21(0)+R21(s) min `1.8934998254350366` at s0; R42(s,±t*) min **`1.8929044891751308` uniquely at s=0**; other t have `R21(t)≥1.002783877…` so R42≥1.949>threshold.
- n63 `R63(u,tB)=R42(tB)+Σ_v P_tB(y34=v)R21(u+v t*)`; lower bound `R63≥R42(tB)+R21min` excludes all tB except `t=±t*,s=0` (only s=0 has R42(s,t*)+R21min=2.839206963<current min; t=0 bound2.8398023>current; other t≥2.89539). q34 sign≈`[.26136945,.4772611,.26136945]`; scanning all `u∈F7^7` gives **actual global structured min `R63_min=2.839491093919078` at u=0** (PodS w2 2.839491093922519 diff3.4e−12); **δ63=.000595336259924** (not PodE preliminary .000662807). So actual min is established, not assumed attained.

## S99-02 — actual H63 fixed point and effective rate: no improvement
- Actual q profiles: `qA0` max **.5256725652747727 at coord55** (matches Phase97 pmax); `qAlow` max **.5797618105524005 at coord13**. q profiles in receipt.
- `H63(p)=max(p,max_k[(1−p)qA0[k]+p qAlow[k]])`; **minimal fixed pstar63=.5260475418008436 = same p***; G(p*)=p*.
- **Effective rate63=(R63_0−δ63·p*)/63 = .04507576595242737 > γ21=.04507545880914533**, difference `+3.072e−7` → NOT below γ21.
- **Required p to beat γ21 = .558550226537 > p*=.5260475418008436**; no feasible fixed point/realizability. n63 outer-A near miss resolved negative; no new candidate K/D/hit/record.

## S99-03 — general multi-coset/multi-column maps: negative finite/caveat
Outer n21 objective: `E[R_A]=R0−δQ+Σ_outside loss·P ≥ R0−δQ+μO`, Q=prob target ∈±t*, O=outside, μ=.05588606702368182. Beatγ21 requires `Q−(μ/δ)O>p*=0.5260475418008436`; μ/δ=93.8731; since Q≤1−O, allowed outside mass **O<0.004997**. Any improvement must map >99.5% mass into {0,±t*}. Phase98 rank1/pair exhaustive and our nested rank1 searches show no improvement; random rank1–7 samples bad mass≥.718≫allowed; PodS w4 independent inequality confirms. Large general rank≥2 maps not exhaustively proven impossible; honest finite negative/caveat. No verified map raises effective p above p*.

## S99-04 — ledger
- γ21=.04507545880914533 remains best validated recursive rate; γ12=.04643498454347987 higher; p*=.5260475418008436 recurrence-only.
- n42 outer-A min1.89290448917513 at (s0,t±t*), effective rate .04507587262524>γ21 (required p=.555241589>p*) — near miss negative.
- n63 actual structured min2.839491093919078, effective rate .04507576595243>γ21, required p .55855>p* — near miss negative.
- No new candidate K/RREF/D/hit/exact record; Phase96/97 closure84≤300+frontier>300 unchanged; no proof/Θ; **recurrence-only, not capacity/limsup alpha claim**; corridor unchanged; R₂ dead finite; α(C7⁴)=108 never upper (authority108–112 Lean114); n2 OPEN.

## Verdicts
| id | verdict |
|---|---|
| S99-01 | VALID actual K63/rank/RREF and global structured min R63_min=2.839491093919078 at (tB=(0,±t*),u0); lower bound excludes all other cosets; PodE prelim baseline rejected |
| S99-02 | VALID actual H63 p*=.5260475418008436, rate63=.04507576595242737>γ21, required p=.5585502265>p*; no candidate/improvement |
| S99-03 | VALID general-map penalty bound O<~.005; finite rank1/rank2 searches no p raise; no global impossibility proof |
| S99-04 | VALID no new record; γ21 best; n42/n63 near misses negative; recurrence-only, not Θ/capacity |
| ALL99-01 | PHASE99 FINAL: n63 resolved negative; no new candidate; finite recurrence only not Θ/capacity; α108 never upper; n2 OPEN |

## Receipts
- `outputs/audit_phase99_n63_structured_clean.json` + `.out` — independent K63/structured min/q profiles/H63 fixed/rate
- `outputs/audit_phase99_final_summary.json`
- `scripts/n63_outer_audit99.py`, `scripts/build_submission99.py`
- `submission.json` — **5 entries** S99-01..04,ALL99-01; sha256 `d79ab69980d1c7230448860e792a4935b2301719af4b94aef8e0ecb7d05743f0`
