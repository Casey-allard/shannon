# c7-v-w4 — Phase-72 CRITICAL audit: S w2/w5 initial massive lower-left records `.250971/.300947` are **REFUTED / OVERCLAIM artifacts from D undercount** — subset D873/341 vs actual full-kernel **D7985/30869**. Actual complete metrics are **WORSE than current records**: n21 Rφ `1.0536207548918899` (not .250971), n24 `1.28463250633928` (not .300947). Only Rfull more-negative and Cfull lower improve; R2/RJ/Ea/target regress. S root/w2 corrected retract; w5 corrected JSON n21 stats still internally wrong (Z4431/Ea14.525/Rφ.37839 vs true Z7.832/Ea7.83048/Rφ1.05362). Current n21 `.9726393666136803` D6207 and n24 `1.1169961080013882` D22759 hold; genuine S w1 partial/S w4/S w2 orders/PodE w2 running baseline no lower at monitor. NO Rφ≤0; no global proof/Θ; corridor unchanged; α(C7⁴)=108 never upper

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · timeline solve-phase72 · **4 candidates** (`S72-01..03`,`ALL72-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 4 candidates |
| [submission.md](submission.md) | full phase-72 audit/refutation report |
| `scripts/audit_phase72_lowerleft_v2.py`, `outputs/audit_phase72_lowerleft_v2_clean.json`, `.out` | independent generic MITM+direct brute on actual S w2 lower-left witnesses; corrected D7985/30869 |
| `outputs/audit_phase72_method_check.out` | method validation reproducing baselines D6207/Rφ.9726393666136994 and D22759/Rφ1.1169961080013815 |
| `outputs/audit_phase72_summary.json` | complete summary/refutation receipt |

## FINAL ANSWER
**S w2 `.250971/.300947` “new records” are REFUTED artifacts of D-subset undercount; actual full-kernel n21 D7985 Rφ `1.0536207548918899`, n24 D30869 Rφ `1.28463250633928` are WORSE than current n21 `.9726393666136803` D6207 and n24 `1.1169961080013882` D22759.** No genuine new record/no Rφ≤0 at monitor. No global proof/Θ; corridor unchanged; α(C7⁴)=108 never upper.

- **S72-01 VALID genuine probes baseline:** n21 `.9726393666136803` D6207 rank7; S w1 partial props1058 valid473 unique479 best baseline; S w4 n21/n24 baseline diff−5e−13 n24 rounding; S w2 genuine orders329/335+edits baseline no lower; ll artifact separately refuted; positive>n9 by `.542956575465`.
- **S72-02 VALID n24 baseline/PodE monitor:** current n24 `1.1169961080013882` D22759 rank8; PodE w2 genuine search running baseline wall~43/360; PodE w1 no search state; w3/w5 baseline; S w4/w2 baseline; old factors stale.
- **S72-03 REFUTED S ll `.250971/.300947`:** D subset873/341 vs actual7985/30869; actual n21 Rφ `1.0536207548918899`,R2 `.7027565535646492`,RJ `.48971753918759564`,Rfull `−.6304466544747749`,Ea7.830479360903055,target4.6110764808244245,Cfull.018673874335061073; actual n24 (actual rows tails `[0,0,0,1,2,3]`/`[3,1,2,0,0,1]`) Rφ `1.28463250633928`,R2 `.8742440173323711`,RJ `.6040954259618285`,Rfull `−.9138483667316981`,Ea9.322012163178973,target5.489384373351641,Cfull.010300776413665568; matches lead/w1; both worse than current records, only Rfull/Cfull improve; S corrected root retracts; w5 corrected JSON n21 stats still inconsistent Z4431.3407/Ea14.525/Rφ.37839 (correct Z7.832192/Ea7.830479/Rφ1.05362075); my earlier D30855 wrong-tail intermediate corrected to D30869. See `submission.md`.
