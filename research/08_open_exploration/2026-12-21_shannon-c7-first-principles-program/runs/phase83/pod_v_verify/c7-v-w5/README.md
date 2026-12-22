# c7-v-w5 (Phase 83) — **FINAL SNAPSHOT 04:30:08, EVIDENCE ONLY: NO strict lower n27 Rphi below exact additive Decimal160 record `1.2437452145094772325`; no Rφ≤0/no proof/Θ; partial workers and PodS w4 conflict → no negative proof. Count: 8 entries.**

## Independent full-kernel baseline and candidate audits

`scripts/audit_p83_n27.py` → `outputs/independent_phase83_n27_candidates.json`: my own numpy MITM13+14 full D rebuild with ternary difference coefficients {0,1,6}, kernel check on every D row, exact histogram, full trie metrics, and vectorized enumeration of **ALL 40,353,606 nonzero F7⁹ coefficient tuples** with hitting test any coordinate∈{3,4}.

| dataset | rank/pivots | D/hist sum | full hitting | Rφ | R₂ | R_J | Rfull |
|---|---|---:|---|---:|---:|---:|---:|
| **baseline current n27** | 9 / [0,1,2,3,4,7,11,21,22] | 84,931 | 40,353,606 bad0 | **1.2437452145094037** | .775533797146017 | .5620598867444251 | −.42000420806011984 |
| w1 D86735 | 9 / [0,1,2,3,4,7,11,21,24] | 86,735 | 40,353,606 bad0 | 1.308510722137564 | .7844403088835072 | .5675050207572765 | −.4373634762084784 |
| w1 D107291 | 9 / [0,1,2,3,4,7,11,19,21] | 107,291 | 40,353,606 bad0 | 1.2901696435722743 | .8403574895993611 | .5714344207058257 | −.6939626234056693 |
| w2 D108283 | 9 / [0,1,2,3,4,7,11,21,24] | 108,283 | 40,353,606 bad0 | 1.6257388614232386 | 1.1119971726807245 | .8236302343502206 | −.8207505055044813 |

- **Exact baseline:** brief exact additive Decimal160 Rφ `1.24374521450947723254340422972370701946694620926202771671489840924906060680251687810200696657591728…` (~1.2437452145094772325), float1.2437452145094772; brief Decimal R₂.77553379714625456578…,R_J.56205988674194342122…,Rfull−.42000420806012129664…,Ea9.26564206445699152…,target `5.456190130131173705…`, Cfull.006498486846214765926…,Z14.10193071756907996…. My baseline float Rφ differs −7.35e−14, R₂+2.4e−13, R_J+3e−12; Phase79 direct1.243745214509489; w1 safe1.2437452145072143/p36 .5094783,w2 direct .5138996,w4 .507718,w5 .509409; all rounding; exact Decimal authoritative.
- **Baseline metrics:** Z14.101930717569086,Ea9.265642064456992,target5.456190130131173,Cfull.006498486846214761,H−L2.6463117183340703. Hist sum84931: {0:1,3:4,4:8,5:16,6:26,7:60,8:108,9:232,10:446,11:692,12:1170,13:1838,14:2906,15:4522,16:5964,17:7298,18:9058,19:11076,20:12500,21:11774,22:8508,23:4524,24:1704,25:428,26:64,27:4}.
- **All three structural D-changing candidates valid** rank9, all40,353,606 nonzero hittingbad0, full MITM D exact, hist sum=D, kernel all rows; genuinely D changed from84931, piv changed, **not gauge**. **All strictly worse Rφ** vs exact baseline: D86735 +.0647655076271; D107291 +.0464244290593; D108283 +.3819936469138 → **NOT records.**
- Tradeoffs: D86735 Rfull−.4373634762 more negative/better, Cfull.00649238167334786 lower/better; but Rφ/R₂/R_J/Ea9.296717540503582/target5.474489315931253 worse. D107291 Rfull−.6939626234 better, Cfull.006410987953827324 better; Rφ/R₂/R_J/Ea9.753895832696124/target5.7437045163694265 worse. D108283 Rfull−.8207505055 better,Cfull.006321536151466337 better; Rφ/R₂/R_J/Ea9.99306712014805/target5.884543543921744 worse. w1 reported vs my D86735 Rφ diff~4.9e−12, D107291~3e−12, w2 Rφ/R₂/R_J diff≤1.1e−11 rounding. Z14.101930717569086,H−L2.6463117183340703 all.

## Finalization status 04:30:08 (evidence only)

- **PodS:** root `PHASE83_RESULTS.md` present final with partial workers. w1 frozen partial SA4 proposals,2 hitting-valid structural candidates both higher (independently audited above); w2 14 generated,14 rank9,11 screen pass,1 fullhit pass col_random j25 D108283 Rφ1.62573886,10 fullhit reject; w3 rowGL/sign exact ties, replacements/shears valid all higher; w4 conflict: fallback gauge-only vs live JSON attempts11/accepted8/wall188.43 partial baseline/no lower — **conservatively partial, not completed evidence**; w5 early semi-audit superseded.
- **PodE:** final root `PHASE83_RESULTS` present04:27:17 per lead. w3 ALL checks PASS baseline80/80+guidance57/57+probes11/11; 18 exact probes none below; best genuinely D-changing D89069 Rφ1.289362545054343 (higher than baseline, not record); one exact tie diff5e−149. w5 baseline PASS+26 audited (4 exact ties,22 worse),0 strict better/0fail/0≤0. w1/w2 live states after root at04:29:13 still partial: w1 improvements0 evals97/100/90 best gauge tie .5094792 D84931; w2 feasible evals120/120/75/142/125/131/147/130 best init1.2437452145092847 D84931; all rounding/gauge ties.
- **No strict lower found; valid D-changing candidates D86735,D107291,D108283,D89069 all worse; gauge/exact ties only.** PodS partial and PodE w1/w2 partial, w4 conflict → **evidence only, NOT negative proof; final state needed.**

## Gauge/stale/rounding/overflow/transport audit

- Current target n27=current n21 D7721⊕current n6best D11, K27 rows PHASE83 brief. Not old D7633/D7015; no stale old factor. Valid structural D86735/D107291/D108283 genuinely changed D/pivs, not gauge/stale. n21/n24/n33/n36 identities other lengths unchanged.
- Gauge GL(9,7)/sign flips preserve code/D/hist/exact Rφ; order interleaving neutral; exact ties diff5e−149 etc rounding only, not records.
- Rounding baseline exact Decimal160 vs float variants ≤~4.4e−12 evaluator rounding; candidates vs reported ≤1.1e−11; Rφ gaps +.0464 to +.382 far beyond rounding. My baseline Rφ float differs exact by−7.35e−14.
- Full independent MITM13+14 D rebuild for all four datasets; all D rows kernel-checked; hist sums exact; independent vectorized all40,353,606 hittingbad0 for each (not only theorem for candidates); numpy int16 dot safe (sum≤324<32767); Python counts arbitrary, no int64 overflow; no D-slicing/shrunken transport/Phase78 fake shears. Invalid rank/hitting rejected by workers not records.
- No Rφ≤0/no negative R₂ at records/no proof/Θ; Rφ sole live relaxation all-n unproved; R₂ positivity refuted Phase46/47 remains independent; corridor unchanged `3.2588407547461085≤Θ≤3.3176672073940954`; α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(Q_H²)=21; θ open; **n2 global OPEN**; no Pod T; no pycache/npy from me (PodE worker own pycache/dylib in its scopes noted).

## Records

n27 CURRENT identity exact Decimal160 Rφ1.2437452145094772325 / float1.2437452145094772,rank9,D84931,piv[0,1,2,3,4,7,11,21,22],hit40353606bad0 — **unchanged**. n21 D7721 `.9468978101681209–.3643`; n24 D23163 exact Decimal100 `1.0993884731217695325`; n33 identity `1.5059860904577344` D1181313; n36 identity `1.6343827662191055` D4346923; n39 `1.7670465138281628` D15974749; n42 `1.8937956203362614` D59613841; n45 `2.0462862832899127` D178841523; n48best `2.1906430246776196` D655752251; n18 `.8201487036600299` D2069; n15 `.6874849560509868` D563; n12 `.5590882802896155` D153; n9 `.429682791149` lower absolute; all positive. No new n27 lower → no propagation. **Count 8. No complete proof; no corridor movement.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p83_n27.py`,
`scripts/verify_lib_ref.py`, `outputs/independent_phase83_n27_candidates.json`,
`outputs/verify_p83_n27_candidates_output.txt`,
`outputs/independent_phase83_n27_order_reference.json`,
`outputs/prior_art_phase83.txt`, `outputs/final_sha256.txt`.
Pinned env; only in-scope writes; no git/installs/pycache/npy from me.
