# c7-v-w5 (Phase 75) — **VALID NEW n24 Rphi RECORD `1.1131703946954703` D22899=7633×3** from `n24 = FINAL n21 D7633 structural .9606797317418048–.9606797317420659 ⊕ line(1,2,3)`: rank8, RREF pivots `[0,1,2,3,4,5,13,21]`, hit all5764800 bad0, full-kernel MITM D22899 = Cartesian D7633×3, hist sum22899; **Rφ`1.1131703946954703`, R₂`.7010905112052201` positive, R_J`.517485465628436`, Rfull−`.412892279045729`, Ea8.303733947128453, target4.8897584096577775, Cfull.011368986302899892, Z10.509473441956604, H−L2.352277082963618**, additive diffs≤5.6e−13. **Beats old n24 `1.1169961080014525` by `.003825713306` (~.3425%); positive above n9 `.429682791149` by `.683487603546`.** Tradeoffs vs old: **R₂ regresses upward +.008127364751 (positive), R_J regresses upward slight +.000044220106, Rfull more negative improves, Cfull lower improves, D +140 cost, Ea/target upward regress, Z/H−L unchanged; not Pareto all.** Final n21 structural factor verified (`Rφ.9606797317418172`, not stale ordered D7317/Phase74 .964476/PodE .960993). Alternative lines all D3 equivalent; order polish identity; other variants don’t beat current n27/n30; no other lower n24 at snapshot; PodE verification in progress/PodS roots absent our poll → evidence only for alternatives, no negative proof. **Entry count 8.**

**No complete Θ(C7) proof; no Θ/H−L counterexample; R2 positivity refuted; Rφ positive tested but all-n unproved.**

Deliverables: `README.md`, `submission.json`, `submission.md`,
`scripts/build_submission.py`, `scripts/audit_p75_n24_prop.py`,
`outputs/independent_phase75_n24_prop.json`,
`outputs/verify_p75_n24_prop_output.txt`, `outputs/prior_art_phase75.txt`,
`outputs/final_sha256.txt`. Pinned env; only in-scope writes; no
git/installs/pycache/npy from me.

## 0. FINAL n21 D7633 structural factor — independent audit

Canonical RREF identity rows from PHASE75 brief:
`[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0],[0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0],
[0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0],[0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1],
[0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0],[0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4],
[0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0]]`.

`scripts/audit_p75_n24_prop.py` → `outputs/independent_phase75_n24_prop.json`:
**rank7, pivots `[0,1,2,3,4,5,13]`, brute all823542 nonzero hittingbad0,
full-kernel MITM D7633**, hist `{0:1,3:2,4:6,5:14,6:14,7:38,8:76,9:144,
10:254,11:362,12:570,13:798,14:1038,15:1324,16:1336,17:962,18:478,19:174,
20:40,21:2}` sum7633; Z7.832192218161073,Ea7.539485984017253,
target4.43972136265206,Cfull.019340037063971794,Rfull−.4941434901343822,
H−L2.0582424475931655; **Rφ `.9606797317418172`, R₂ `.6198393001165234`,
R_J `.43623425453923215`**. Brief Decimal80 `.9606797317418040396411`;
w5 `.9606797317418199`; float `.9606797317418057`; lead own implied
`.9606797414593`; our diff≤~1e−14 from brief baseline; R₂ brief
`.6198393001165323/.9054` vs our `.5234` diff≤4e−13; R_J brief
`.43623425454101294` vs our `.539232` diff1.8e−12; all rounding.
- **Final structural K has pivots `[0,1,2,3,4,5,13]`; distinct from stale
  ordered D7317 `.967705` (piv `[0,1,2,3,5,8,12]`), Phase74 D7633 `.9644766`
  (piv `[0,1,2,3,4,5,12]`, different K), PodE order `.960993` intermediate.
  Same D7633 alone does not identify code.**
- Beats Phase74 D7633 `.9644766` by `.003796892127`; old ordered D7317
  `.967705` by `.007025307890`; positive above n9 `.429682791149`.

## 1. NEW n24 record — K, independent full audit, additivity

`K24 = block_diag(K21final padded [+0,0,0], [0^21,1,2,3])`:
```
[[1,0,0,0,0,0,0,1,0,0,4,0,2,0,1,5,0,0,0,3,0,0,0,0],
 [0,1,0,0,0,0,0,3,0,0,0,0,0,0,6,0,0,0,3,2,0,0,0,0],
 [0,0,1,0,0,0,0,0,0,0,0,3,5,0,0,0,0,5,0,0,0,0,0,0],
 [0,0,0,1,0,0,0,0,4,3,0,4,0,0,6,0,2,0,6,0,1,0,0,0],
 [0,0,0,0,1,0,2,0,0,0,0,0,0,0,0,3,0,0,2,0,0,0,0,0],
 [0,0,0,0,0,1,0,0,2,0,0,2,0,0,0,0,0,0,0,0,4,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,1,5,0,0,0,3,0,0,0,0,0],
 [0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,1,2,3]]
```
- **rank8, RREF pivots `[0,1,2,3,4,5,13,21]`; brute ALL5764800 nonzero
  codewords hittingbad0; D22899=7633×3** by Cartesian factor product AND
  independent full-kernel MITM on K24 (D22899, exact vector-set equality
  Cartesian True).
- hist `{0:1,3:4,4:6,5:14,6:18,7:50,8:104,9:172,10:330,11:514,12:858,
  13:1306,14:1762,15:2464,16:2932,17:3038,18:3126,19:2846,20:1964,21:958,
  22:348,23:80,24:4}` sum22899.
- Full product D-trie: **Z10.509473441956604,Ea8.303733947128453,
  target4.8897584096577775,Cfull.011368986302899892,Rφ`1.1131703946954703`,
  R₂`.7010905112052201`,R_J`.517485465628436`,Rfull−`.412892279045729`,
  H−L2.352277082963618.** EC saved (first21 same baseline, col21
  `.5878471827791318`, col22–23 ~1).
- **Line L(1,2,3)** independently rank1,piv[0],brute6bad0,D3,
  Z1.341830377654359,Rφ.1524906629536505,R2/RJ/Rfull.08125121108865302,
  Ea.7642479631112005,target.4500370470057175,Cfull.5878471827791362,
  H−L.29403463537045227.
- **Additive from independent factors:** Rφ1.1131703946954676,
  R₂.7010905112051764,RJ.5174854656278851,Rfull−.41289227904572917,
  Ea8.303733947128453,target4.8897584096577775,Cfull.011368986302899895,
  Z10.509473441956604,H−L2.3522770829636177; **direct−additive diffs
  Ea/target/Z0,Rφ2.66e−15,R₂4.37e−14,R_J5.51e−13,Rfull1.67e−16,
  Cfull−3.47e−18,H−L4.4e−16.**
- Workers/lead: lead own direct Rφ`1.1131703946951097`,R₂`.7010905112046908`,
  R_J`.5174854656295489`,D22899; PodS w1 `.695472` with D_MITM12_12=
  D_MITM13_11=D_cartesian=D_expected22899; w2 compact `.6941842`; w4
  `.6954827`; w5 `.6954623`; all rounding≤~1.3e−12. Brief approximate
  Rφ~1.1131703946948 etc matches; **Cfull exact `.011368986302899892`
  (rough estimate ~.01136835 corrected)**.
- **Beats old n24 `1.1169961080014525`–`.0013862` (our old direct
  `1.1169961080013806`) by `.003825713306` (~.3425%); positive above n9
  `.429682791149` by `.683487603546`; VALID NEW n24 Rφ record.**

## 2. Tradeoffs vs old n24 — not Pareto all

Old n24 (our Phase70 direct): Rφ1.1169961080013806,R₂.6929631464545203,
R_J.5174412455223178,Rfull−.3179634361563961,Ea8.130234981800394,
target4.7875913568377415,Cfull.011451575952486566,D22759,
Z10.509473441956604.

| metric | new | old | direction/cost |
|---|---:|---:|---|
| Rφ | **1.1131703946954703** | 1.1169961080014525 | **lower/improves by `.003825713306` (~.3425%)** |
| R₂ | .7010905112052201 | .6929631464545203 | **higher/regresses upward +.008127364751** (positive; worse) |
| R_J | .517485465628436 | .5174412455223178 | **higher/regresses upward slight +.000044220106** |
| Rfull | −.412892279045729 | −.3179634361563961 | **more negative by −.094928842889 → IMPROVES Rfull** (lower/more-negative better) |
| Cfull | .011368986302899892 | .011451575952486566 | **lower by −.000082589650 → improves** |
| D | 22899 | 22759 | **increases +140 (~.615%) → small cost/regression** (earlier D decrease treated as improvement) |
| Ea | 8.303733947128453 | 8.130234981800394 | higher +.173498965328 → upward cost/regress |
| target | 4.8897584096577775 | 4.7875913568377415 | higher +.102167052820 → upward cost/regress |
| Z/H−L | 10.509473441956604 / 2.352277082963618 | same | unchanged |

**New n24 improves Rφ, Rfull and Cfull; costs R₂ upward (still positive),
R_J slight upward, Ea/target upward, D +140; not Pareto all.** No Rφ≤0/no
negative R₂/no proof/Θ.

## 3. Alternative lifts and snapshot — evidence only

- **PodS w2 all8 lines** D3, Rφ ~.1524906629527299,R₂.08125121108865302,
  R_J.08125121108865235,Rfull.08125121108865258; w1/w4 confirm all8 lines
  D3 → n24 D22899 same metrics; **no line choice lower than [1,2,3] beyond
  rounding.** w4 order polish15 tested identity best,Rφ1.1131703946954827,
  `improved=False`.
- **Other additive variants from N (PodS w2):** n27=N⊕K6min
  Rφ1.2575271360882292,D83963,R₂.791794090066; n30=N⊕n9C1
  Rφ1.3903625228806569,D312953,R₂.881290787768; n33=N⊕n12new
  Rφ1.5197680120313501; n36=N⊕n15final; n42=N² Rφ1.921359463483.
  Additive lattice reports **n27/n30 stay current records**
  (~1.246573 smaller / ~1.374970 smaller); no other n24 lower candidate;
  Bstar additive margin1.055315879.
- **Snapshot01:49:00:** new n24 record holds; PodS worker outputs
  w1/w2/w3/w4/w5 present; roots S and E absent our poll; PodE w3/w5
  baseline/verification in progress, no PodE candidate yet. Task Phase75 is
  propagation/verification plus finite alternative scan; **evidence only for
  alternatives, not global negative proof/no proof/Θ.**

## 4. Audit/tradeoff/hygiene; carried

- Used **FINAL structural n21 D7633 `.9606797317418048–.7420659`**, not stale
  ordered D7317 `.967705`, not Phase74 D7633 `.9644766` (different K/piv
  col12), not PodE order `.960993` intermediate. Same D7633 alone does not
  identify code; pivot/K/values verified.
- Rounding flagged: final n21≤~1.8e−12; n24 workers range~1.3e−12; additive
  diff≤7e−13. K24 identity order, piv `[0,1,2,3,4,5,13,21]`; no raw order
  hidden lower.
- Full Cartesian D22899=7633×3 + independent full-kernel MITM12+12 D22899 +
  direct brute all5764800 bad0 + hist sum22899; **no D-slice/subset bug, no
  int64 overflow.**
- Current records: **n24 `1.1131703946954703` D22899 rank8,piv
  `[0,1,2,3,4,5,13,21]`**; n21 FINAL structural D7633
  `.9606797317418048–.7420659` rank7,piv`[0,1,2,3,4,5,13]`; n18
  `.8201487036600299` D2069; n15 `.6874849560509868` D563; n12
  `.5590882802896169`; n9 `.429682791149` lower absolute; all positive.
- R₂ positivity refuted Phase46/47 most-negative −.098152577055 D149; new
  n24 R₂ positive `.7010905112` (higher old regress); Rφ sole live positive
  relaxation all-n unproved. α(C7⁴) authority only `108≤α≤112` (Lean114),
  never upper; α(C7²)=10,α(C7³)=33,α(Q_H²)=21; θ(Q),θ-tightness,Θ(C7) open;
  corridor unchanged. c_H=.027083737 stands; corrected mixture
  Rfull=.403201620267,Rrep=.502365052926; c_cap retracted; Q baseline w4
  vertex `.159996678354`; p2 min sampled P2 R_J/B₂; no Pod T; no pycache/npy
  from me. **No complete proof; no corridor movement.**
