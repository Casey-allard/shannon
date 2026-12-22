# p94-w1 submission — NEW LOWER n30 RECORD (exact, validated)

**Result:** `R_phi(n30_new) = 1.36563321956745005411152613144783130934270477276549451682642752121184734685662235615547383933380152050095616099782671003436049531655050308102715667026226942644613444577737707050906680662375217734313214606605392728556886601059` (Decimal215), strictly below the Phase90/93 record `1.365863097384830186889053855643199...` by
`Delta = 0.00022987781738013277752772419536808760765086859990460511703973948542830970951640133294835170440452128948448501302019644912132613559814394325270945119460953528114407921565067062238670877096788309137741163896812664757080968504`.
Rank 10, pivots `[0,2,4,5,9,10,11,12,13,20]`, D=355,543 (old 362,887), full direct hitting **bad 0 / 282,475,248**, R2=0.756864098830163511350240949342598714724486... > 0, R_J=0.506492382140259958..., R_full=−0.690798414387365405....
Independent w2 validation: 28/28 checks (full direct hitting + Decimal180) PASS.

## Mechanism
Full n21 coset R_phi spectrum over all 7^7=823,543 syndromes (FFT convolutions over F7^7) has unique minimum at nonzero `±t*`, `t*=(0,0,3,0,0,6,0)`:
`R_phi21(±t*)=0.946302473908208... < R_phi21(0)=0.946897810168139...`.
Construct in B-block-first column order (y=9 K9 coords, then x=21 K21 coords):
`K_new = [[U,K21],[K9,0]]` (10×30), `U` supported on K9 free column 5: `U[:,5] = -t* = (0,0,4,0,0,1,0)^T`.
Then `D = {(y,x): y∈D9, x∈A21(y_5 t*)}`, `y_5∈{0,+1,-1}` with 11/18/18 rows, `|D|=11*7721+36*7517=355543`, and
`R_phi = R_phi9 + p0 R_phi21(0) + (p++p-) R_phi21(t*)`, `p0=0.6138689462367647`, `p+=p-=0.1930655268816177`.
Explicit full-D float stats `1.3656332195662886` vs additive `1.3656332195674619` (diff 1.17e-12).
Rows and RREF are in `submission.json` / `work/candidate_rows.json`.

## Propagation (Decimal230, checks PASS)
- **n51 new** = `2.31253102973556926259560603530447869623510445954377454414804774496430975237751971991437770683621539273458084266640698974825082141796608061605121400282109928162106846630427506256879993318209765841816587049511206201656629`
- **n48 new** = `2.18578192322747821996929402102121218748911250754504156427287613074202768750404525145499923452891282728446341812245189435356961217869088154817961010536328094189686573367768186765081010186773472855009766980248403742404662`
- periodic `n30+k·n21` (k≥0) lowers by Delta; every n30-containing composition lowers by Delta. n57/n60 best forms unchanged.

## Evidence / files
`outputs/01_verify_baseline.json` (29/29 PASS), `outputs/03_candidate_new_best.json`, `outputs/04_hitting_scan_new_best.txt` (`total_nonzero=282475248 bad_nonzero=0`), `outputs/05_decimal_new_best.{json,txt}` (Decimal215, plus/minus coset symmetry 4e-224), `outputs/06_n9_tieplateau_scan.json` (345 n9 tie codes, identical best F2 delta), `outputs/07_propagation.json`, `outputs/02_coset_spectrum21_summary.json`, `submission.json`, `README.md`, `scripts/`, `work/R21_spec.npy`.

## Limits
Certified finite candidate, not global optimum/all-n proof; corridor unchanged; EOH out of scope. Parent `FINALIZE NOW` arrived before deep SA/ILS/beam/evolution waves and exhaustive F1/F2/direct n30 single-column tables could run; the 8-candidate n21-shear smoke found 0 lower; full 1251-shear sweep not claimed completed. See README §3.
