# c7-e-w5 Phase-91 independent PTC audit - **PASS**

**Date:** 2026-12-22T11:28:54Z. **Role:** p91-w5. **Timeline:** tree-6be26c8968d658d3. **Pod:** pod_e_entropy.
**Scope:** independent PTC audit of the n27 K27 baseline (K18 D2069 (+) n9 KORDER D47), peer-output poll (w1/w2/w3/pod-e) for any candidate/new best, and propagation audit of n48, n57, n60, n51 for a lower n27.
**Write scope:** `runs/phase91/pod_e_entropy/members/c7-e-w5/` only.

## Bottom line

| Item | Independent verdict |
|---|---|
| n27 K27 baseline | **PASS** - 112/112 checks, 0 failed |
| rank / pivots | rank **9**, canonical RREF, pivots `[0, 1, 2, 3, 5, 9, 18, 20, 22]` |
| D | **97243** = 2069 x 47; full Cartesian product + independent full-K27 MITM(13,14) set-equal; all rows in box, syndrome 0, unique, zero included |
| hitting | **bad 0 / 40,353,606** nonzero words: full direct 7^9 brute (vectorized base-7 digits) **AND** full factor-outer enumeration (F7^6 x F7^3) both bad 0 |
| R_phi (Decimal180) | **1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621345** |
| R2 (Decimal180) | **0.66376492229732290138057619914217757984469497476335338874899238088768703048239967527634930868396302576676180607230223890919692263134457803544645521194075071046535959142270629126524** (> 0) |
| direct Decimal80 full-D27 trie | matches Decimal180 additive predictions; max abs residual **0.00000000000000000000000000000000000000000000000000000000000000000000000000580416021272176050352952430536458243647849109332595788272179954489277668350222812779737649648723423991795** |
| float64 trie | R_phi `1.2391139908767528`; additive-neutral under all 9 tested interleavings (max diff 1.268e-13); matches Decimal within float rounding |
| record comparison | strictly lower than archived n27 = n21 D7721 (+) n6 D11 (`1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917352`) by `-0.00463122363273808828066238836377413126258251989536157464660276277406701510985258907296324784501387565967677853310818891119938778712655204359173777600093937799692420763356545378655` |
| peer poll `snap1` | 14 peer files, 2 raw matrix occurrences, 1 distinct RREFs (1 rank-9); 0 rank-9 audited; near-band 1; exact ties 0; strictly lower **0**; invalid 0 |
| candidate lower n27 | **none in final poll snapshot; baseline remains best** |
| corridor | unchanged `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`; no global/all-n proof; Rphi remains the sole live positive entropy relaxation |

## Baseline n27 K27 = blockdiag(K18 D2069, K9 KORDER D47)

- K rows: `[[1,0,0,0,0,0,1,0,4,0,0,0,3,5,2,1,0,0,0,0,0,0,0,0,0,0,0],[0,1,0,0,0,0,3,0,0,0,0,3,2,0,0,6,0,0,0,0,0,0,0,0,0,0,0],[0,0,1,0,2,0,0,0,0,0,0,2,0,3,0,0,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,1,0,0,0,5,0,0,3,0,0,0,0,0,0,5,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,1,0,0,0,0,0,0,0,0,5,0,5,3,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,1,0,3,0,0,0,5,0,0,0,0,0,0,0,0,0,0,0],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,4,0,5,0,6,1,6,4],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,0,0,1,0,3,5],[0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,4,2,4,6]]`
- pinned rows equal `blockdiag(K18_D2069_ROWS, K9_KORDER_ROWS)`: **True**; exact F7 RREF == K27, rank 9, pivots `[0, 1, 2, 3, 5, 9, 18, 20, 22]`.
- factors audited independently: n18 rank 6 piv `[0,1,2,3,5,9]` D=2069 hit bad0/117,648 (A+B); n9 rank 3 piv `[0,2,4]` D=47 hit bad0/342 (A+B), D=47 by direct 3^9 scan + MITM splits + syndrome DP set-equal. Factor Decimal180 values agree with Phase-90 audited strings to < 1e-170.
- n27 hitting: full direct 7^9 enumeration: bad_nonzero **0**, hit_nonzero **40353606** / 40,353,606; independent factor-outer full enumeration: bad_nonzero **0**, bad_including_zero **1**; methods agree.
- D27: full Cartesian product rows **97243**; syndrome-zero=True, in-box=True, unique=True, zero-present=True, D_valid=True.
- D27 lex digest `cd1f409ff0f30279c0645c4ee0b7ae910603e57104fd7c05e97601bad36dd946`; weight hist `{"0":1,"3":4,"4":6,"5":16,"6":30,"7":68,"8":118,"9":192,"10":384,"11":672,"12":1178,"13":1976,"14":3010,"15":4390,"16":6212,"17":8348,"18":10574,"19":13280,"20":15600,"21":14660,"22":9996,"23":4740,"24":1492,"25":276,"26":20}`; equals convolution of factor hists.
- independent full-K27 MITM(13,14): size 97243, set-equal to Cartesian=True, digest equal=True.
- Decimal180 metrics (additive of independently audited factor Decimal180 tries):
  - `R_phi` = `1.23911399087673914426274184135993288820436368936666614206829564647499359169266428902904371873090347634032322146689181108880061221287344795640826222399906062200307579236643454621345`
  - `R2` = `0.66376492229732290138057619914217757984469497476335338874899238088768703048239967527634930868396302576676180607230223890919692263134457803544645521194075071046535959142270629126524`
  - `R_J` = `0.45875967978467033685499240384113620385503403325971702664807311591528603558933646060206201311215699285365236530447257141508379061318246650592991822380667020557062224631791607328815`
  - `R_full` = `-0.49065779007062331960689322677910904316251840032654433241788218694101274167026583476682002952257831468320317270733311897600893347851102950644285555793116601052570653156708239108984`
  - `Ea` = `9.40298301112371476843921912508432546866948438469814875446205558843338981065533586021272176050352952430536458243647849109332595788272179954489277668350222812779737649648723423991795`
  - `target` = `5.53706507786311623417097607254605241715709346749225048973383515797313899759010984371169704100457910473822069532210379658991108144976953967455463148620995654671798554058139522507678`
  - `C_full` = `0.0064324017508474905828556515743559930793998316725432363658424383074722917085362973315703542372654544160267344890272627633782581901232565432115265184829104385638573219194379000482585623687423254016755095`
  - `Z` = `14.101930717569079967861182528317256896675509078388899772150275840232414914906194732451140602320319912032744763785481113698111168145245603501127480052007907659941093441467380225778767449356316167081661`
  - `HminusL` = `2.64631171833406971959682797434251889050124322589738696644200062401175755826095375112766666679296544750936578748001376545806924493513336135496081273986439918685430245172385946832600`
- direct Decimal80 trie over all 97,243 D27 rows (independent of additivity): residuals vs Decimal180 additive prediction all < 1e-55; max `0.00000000000000000000000000000000000000000000000000000000000000000000000000580416021272176050352952430536458243647849109332595788272179954489277668350222812779737649648723423991795`; per-level EP/EL/EC/EH level-wise concat of the two factor Decimal80 tries max residual < 1e-60 (see JSON).
- float64 full trie: R_phi `1.2391139908767528`, R2 `0.6637649222974202`, R_J `0.45875967978507326`, R_full `-0.49065779007038923`, Ea `9.402983011123393`, target `5.537065077862925`, C_full `0.006432401750847212`, Z `14.101930717569086`; independent pure-Python dict trie agrees.
- interleaving invariance: 9 order-preserving interleavings of the n18/n9 coordinate blocks (alternating both ways, swapped blocks, 6 random merges) all reproduce additive Decimal180 within <= 1.268e-13. Within-factor shuffle control changes R_phi to `1.6775160975277128` (delta 4.384e-01), confirming order sensitivity only when relative within-factor order changes.
- archived n27 = n21 D7721 (+) n6 D11 R_phi `1.243745214509477232543404229723707019466946209262027716714898409249060606802516878102006966575917352`; delta `-0.00463122363273808828066238836377413126258251989536157464660276277406701510985258907296324784501387565967677853310818891119938778712655204359173777600093937799692420763356545378655`; strictly lower=True; matches brief delta prefix `-0.00463122363273808828`.
- HminusL = ln Z identity: residual < 1e-160 at Decimal180; R_full = -ln Cfull - target residual < 1e-160.

## Peer-output poll and candidate audit

- snapshot `snap1` at 2026-12-22T11:28:49Z; 14 peer files; 2 raw matrix occurrences; 1 distinct RREF matrices (1 rank-9); rank-9 fully audited: 0; skipped: 0.
- near-band (float R_phi <= baseline + 1e-2): 1; Decimal120 classification: exact ties 0, strictly lower **0**, invalid lower 0.
- numeric claim scan: 78 claims; minimum value `{'who': 'c7-e-w2', 'file': 'members/c7-e-w2/outputs/01_verify_baseline.json', 'key': 'R_phi_n9_80', 'value': 0.418965287216711, 'raw': '0.41896528721671097840497395178655201005795595458711909462184703694481325104524139'}`; claims below baseline-1e-9: 50; nonpositive: 0.
- top distinct RREFs by audited float R_phi:
  - `e7c7c053f9a90fe3` rank 9 D 97243 float_Rphi `1.2391139908767528` decimal_relation `None` min_reported `None` provenance 2 (baseline)

## Limits / honest caveats

- Finite-n audit only: n27 code and additive propagation effects; no global optimality proof over codes, no all-n proof, no Theta(C7) claim; corridor unchanged.
- n57/n60 have no authoritative current record in the available Phase-89/90 ledgers (`n60+ not targeted` in Phase-89 ledger); they are reported as threshold/conditional analyses vs the best independently audited additive compositions, not as certified records.
- Propagation relies on the exact direct-sum theorem for blockdiag codes: rank/pivots/D Cartesian product/Decimal180 additive prediction verified for each constructed target, with random Cartesian syndrome samples; full Cartesian D is materialized only for n27 (97,243 rows) and audited factors. n48/n57/n60 Cartesian D are not materialized (up to 35.3M rows).
- Float64 trie accumulation differs from exact Decimal at ~1e-13 (n27); all exact record judgements use Decimal180/Decimal120.
- Candidate poll is a finite snapshot of peer output files; search randomness cannot prove absence of lower candidates outside reported artifacts.
- R2 is positive for every audited object; R_phi remains the sole live positive entropy relaxation; EOH out of scope.

## Artifacts

- baseline audit JSON: `outputs/ptc_phase91_baseline_audit.json`; log `outputs/01_audit_baseline.log`
- factor Decimal180 cache: `outputs/ptc_phase91_factor_decimals.json`
- candidate audit JSON: `outputs/ptc_phase91_candidates_audit.json`; inventory `outputs/ptc_phase91_candidate_inventory.json`; poll snapshot `outputs/ptc_phase91_poll_<tag>.json`
- propagation audit JSON: `outputs/ptc_phase91_propagation_audit_baseline.json` (and `..._candidate.json` if a lower candidate was audited)
- scripts: `scripts/audit_lib.py` (own Phase-79/90 audit library), `scripts/p91_lib.py` (pinned Phase-91 constants), `scripts/01_audit_baseline.py`, `scripts/02_poll_candidates.py`, `scripts/03_propagate.py`, `scripts/04_final_report.py`

## Method

- `scripts/01_audit_baseline.py`: pinned K27 blockdiag check; exact F7 RREF/rank/pivots; factor audits (hitting by vectorized base-7 digits + pure-Python odometer, D by multiple MITM splits, direct 3^9 + syndrome DP for n9, float trie + Decimal180 trie); full 7^9-1 direct hitting brute against K27 and independent full factor-outer enumeration; full Cartesian D27 built and validated; independent full-K27 MITM(13,14); full float trie + independent pure-Python dict trie; additive/multiplicative Decimal180 predictions; direct Decimal80 full-D27 trie and level-wise concat; order-preserving interleavings; archived-record delta.
- `scripts/02_poll_candidates.py`: snapshots w1/w2/w3/pod-e output files (json/jsonl/log/md/txt), extracts 27-column F7 matrices (incl. transposed) and numeric R_phi claims, dedupes by RREF, audits distinct rank-9 n27 codes (rank, pivots, random hitting precheck, D by full-K27 MITM 13/14, D validity, float trie), Decimal120 for near-band, full 40,353,606 hitting brute for any strictly lower candidate.
- `scripts/03_propagate.py`: audits seven basic additive factors independently (rank/pivots/exhaustive hitting/MITM splits/D validity/float + Decimal180); min-plus DP over their values; constructs blockdiag targets n48, n51 candidate, n57 (n30+n27, n15+n42, n18+n39), n60 (n33+n27, n18+n42) with RREF/rank/pivot/D-formula/additive-Decimal/random Cartesian syndrome checks; computes record deltas and exact R_phi(n27) thresholds.
- `scripts/04_final_report.py`: assembles this README, submission.json, submission.md, report JSON/txt.

