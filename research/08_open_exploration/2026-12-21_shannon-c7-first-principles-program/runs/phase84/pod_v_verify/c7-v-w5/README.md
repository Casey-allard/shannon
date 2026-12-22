# c7-v-w5 (Phase 84) — **SNAPSHOT04:35:28 EVIDENCE ONLY: NO strict lower n18 Rphi below exact Decimal70/80 `.8201487036600281658577679…`; no Rφ≤0/no proof/Θ; no n18 lower → no n39 propagation; partial workers/PodE incomplete → no negative proof. Count: 8 entries.**

## Independent full-kernel baseline audit

`scripts/audit_p84_n18.py` → `outputs/independent_phase84_n18_audit.json`:
- Brief K18: **rank6,RREF piv `[0,1,2,3,5,9]`, brute ALL117648 nonzero hittingbad0, full-kernel MITM D2069, hist sum2069** `{0:1,3:2,4:4,5:12,6:16,7:38,8:68,9:100,10:152,11:184,12:274,13:412,14:414,15:262,16:104,17:24,18:2}`.
- My direct float: **Z5.836946568352741,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113029,Rphi.8201487036600326,R2.5210083565049728,RJ.3715502260713177,Rfull−.3661345472349433,H−L1.7642078122227134.**
- Exact Decimal70 `.820148703660028165857767889573380878146407734779547047446448609530270` / Decimal80 `.8201487036600281658577678895733808781464077347795470474464486095301803406474230` (~`.8201487036600281658`), float `.8201487036600299`; my float diff4.4e−15 rounding. Brief Decimal R2.5210083565049737 positive,RJ.3715502260715797,Rfull−.3661345472349429,Ea6.359843424194515,target3.7450739710074648,Cfull.03408358381113028,Z5.836946568352741; my carried/direct R2/RJ/Rfull/Cfull diff≤3e−13 rounding. Exact Decimal authoritative.

## Order search — complete, no lower; secondary R2/RJ tradeoff not record

- **Pod S w2:** MITM D2069 rank6 hit117648 bad0 baseline safe `.8201487036631887`; all720 last6 coords[12..17] identity best Rφ/R₂/R_J; all720 first6 coords[0..5] identity best Rφ, bestR₂ `.5155842533348691` at perm `[1,2,4,5,0,3,6..17]` Rφ`.8751201914941849`, bestR_J `.3653217026745912` at `[2,4,1,0,3,5,6..17]` Rφ`.8783696508008152`. unique1806 evals,153 swaps+100 random+150 SA+59 insertions+40 reversals sec26.5; best Rφ identity; `no_Rphi_below_baseline True`,`no_Rphi_nonpositive True`. w3 swaps/random worse; w4 partial order1800 wall47.17 best baseline.
- **My independent full audit bestR₂ order:** rank6,piv `[0,1,3,4,5,9]`, brute117648 bad0,MITM D2069,hist sum2069; **Rφ`.8751201914926559` WORSE baseline by +.0549714878326; R₂`.5155842533348092` LOWER/better by −.0054241031702; R_J`.3667235268356248` lower/better; Rfull/Z/Ea/target/Cfull same.** Secondary R₂/R_J ordering tradeoff at much worse Rφ, **NOT Rφ record.**

## Partial structural/gauge searches — no lower at snapshot

- **w1 random-gauge structural SA partial (2 states):** main proposals1223,rank_reject661,rank6=562,hit_reject0,hit_pass562,D_rebuilds562,stats562,sec41.2459; b proposals1187,rank_reject626,rank6=561,hit_pass561,D_builds561,stats561,sec41.042. Best both **Rphi.8201487036600725,R2.5210083565050341,RJ.37155022607158417,D2069,rank6**; archive baseline first; states complete False; chain logs globalbest `.820148704` D2069, chain bestchains mostly above baseline (e.g .8343,.8369,.8263,.8407,.8208). No below.
- **w3 gauge/probes complete:** baseline D2069; rowGL4/sign2 valid exact ties Rφ`.8201487036600299`,D2069; random perms30 best `.9385586264734402` worse; swaps153 best baseline/minR₂.23515981790806562; nonzero scalings6 invalid; replace1 30 trials valid1 best Rφ`.9515904725625637`,R₂`.6264491080954357`; replace2 15 trials valid0; shears30 trials valid12 best Rφ`.878482428505249`,R₂`.49174048727909137` — all valid structural worse. margin.767503866191205,Iq17.84164000543358,Iq_ratio21.754152540646263 finite only.
- **w4 partial:** order evals1800,wall47.169s,best baseline `.8201487036600725`,D2069; no structural stage completed at snapshot. **w5 early semi-audit:** baseline independently full MITM9/9 D2069,hit117648bad0 PASS,Rφ`.8201487036600312`; at that early time no candidate outputs yet → superseded.
- **PodE:** w5 baseline n18 audit present04:35:08 PASS; w1/w2 scripts/n18libs starting, no candidate outputs; **roots S/E absent poll04:35:28.** Searches partial/incomplete → **evidence only, NOT negative proof; final state needed.**

## Gauge/stale/rounding/overflow/propagation audit

- Active target CURRENT n18 D2069 canonical K18 (rank6,piv `[0,1,2,3,5,9]`,hit117648bad0); **not old D1689/D2101**. Full MITM9+9+brute baseline/order verifies D2069/hist sum2069; gauge rowGL/sign same D ties not new; valid structural probes all worse; nonzero scaling/replacements invalid rejected. No new structural D-changing lower candidate reported; D unchanged high rounding ties not new records.
- Rounding: my baseline Rφ vs exact diff4.4e−15; w2 safe `.8201487036631887` offset+3.16e−12; w1 `.8201487036600725` +4.4e−14; w3/w5 `.8201487036600299/.0312`; all evaluator rounding. Secondary bestR₂ Rφ +.05497 is genuine higher (worse), not rounding; bestR₂ R₂/R_J genuine lower tradeoff only.
- No D-slicing/shrunken transport/Phase78 fake shears; full-kernel MITM+brute all117648 bad0; Python ints safe, no int64 overflow.
- **Propagation: none.** Only current n39 among the seven Phase79 additive records uses current n18: old n39 `1.7670465138281628`,D15974749,R₂1.124587363701652,R_J.787719093361611,Rfull−.8343098663736095,Ea13.855093931045628,target8.15874671530836,Cfull.0006592308054220345,Z45.71608749047432, old additive ref1.7808284354017636 — unchanged. New n18 Rφ equals current record; no strict lower → no new additive record.
- No Rφ≤0/no negative R₂ at records/no proof/Θ; Rφ sole live relaxation all-n unproved; R₂ positivity refuted Phase46/47 remains independent; corridor unchanged `3.2588407547461085≤Θ≤3.3176672073940954`; α(C7⁴) authority only `108≤α≤112` (Lean114), never upper; α(Q_H²)=21; θ open; **n2 global OPEN**; no Pod T; no pycache/npy from me (worker own pycache/dylib in scopes noted).

## Records

**n18 CURRENT D2069 exact Decimal70/80 Rφ.8201487036600281658,float.8201487036600299,rank6,piv[0,1,2,3,5,9],hit117648bad0 — unchanged.** n39 `1.7670465138281628` D15974749 unchanged/no propagation. n21 D7721 `.9468978101681209–.3643`; n24 D23163 exact Decimal100 `1.0993884731217695325`; n27 identity exact Decimal160 `1.2437452145094772325` D84931; n33 `1.5059860904577344` D1181313; n36 `1.6343827662191055` D4346923; n42 `1.8937956203362614` D59613841; n45 `2.0462862832899127` D178841523; n48best `2.1906430246776196` D655752251; n15 `.6874849560509868` D563; n12 `.5590882802896155` D153; n9 `.429682791149` lower absolute; all positive. **Count 8. No complete proof; no corridor movement.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p84_n18.py`,
`scripts/verify_lib_ref.py`, `outputs/independent_phase84_n18_audit.json`,
`outputs/verify_p84_n18_output.txt`, `outputs/prior_art_phase84.txt`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes;
no git/installs/pycache/npy from me.
