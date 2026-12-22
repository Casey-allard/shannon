# c7-v-w4 — Phase-101 FINAL/current: **PARTIAL/OPEN**. Independently reconstructed authoritative D_B/W bases/dims/weights; confirmed no **verified** counterexample P_+>p* and no tested actual-gain beat; **rejected PodE w3 universal Fourier P1<p* certificate as off-model/invalid** (uses Lee/absolute u^{|x|} weights, not actual Hamming u^{1[x≠0]}, and full subspace W distribution, not signed-ternary D_B subset). Best found P_+ values remain below p*: n21 `.4968534945908336` e10, n24new `.4984566348240828` sparse, n30new `.5101904411334428` e22. n21 forced-enumeration low-row stage: `3^11` assignments → `16389` survivors; full extension gain evaluation/n24/n30 global proof NOT completed; global P1max≤p* / G_A≤δ_A p* **gap OPEN**. Recurrence-only, **not Θ/capacity/−lnα**; Rφ sole live positive unproved; R₂ dead finite; α(C7⁴)=108 never upper (authority108–112 Lean114); n2 OPEN.

**5 entries** S101-01..04,ALL101-01. `submission.json` sha256 `0e80ce3f151d96b27825ca338059058ee0cbc4dd19ffec32bbc772ee0b6253e4`.

## S101-01 — Authoritative reconstruction/search
- D/W verified: n21 D7721 rankK7 **dimW13** Z7.832192218161072; n24new D22755 rankK8 **dimW14** Z10.509473441956603; n30new D355543 rankK10 **dimW19** Z18.922399020411333. W dims 13/14/19, NOT ker dims14/16/20. Greedy signed-row basis weights in summary.
- Separate PodS/PodE searches (exhaustive supports≤2, n24 support≤3, random dense SA/hillclimb) found no P_+>p*: best found values above (margins −.029194/−.027591/−.015857). Search evidence only, not proof.

## S101-02 — w3 Fourier certificate REJECTED (off-model)
- w3 φ polynomials/values `3.0677,2.4008,1.7338,1.5408,1.7279,1.5348,.8679` correspond to per-coordinate Lee/absolute weight `u^{|x|}` with `|x|∈{0,1,2,3}`, NOT actual Hamming nonzero weight `u^{1[x≠0]}`.
- Actual single-coordinate F7 Fourier transform of actual Hamming kernel: `φ(0)=1+6u=4.329749…`, `φ(s)=1−u=.445042…` for every `s≠0` (all positive). w3 certificate does not prove any inequality for this kernel.
- Even a corrected full-space positive-definiteness argument would apply to the **full W** distribution `Z_W=Σ_{y∈W}u^{wt(y)}`, not signed-ternary **D_B** subset distribution (`Z_B=7.832/10.509/18.922`, |D_B|≪|W|=7^13/7^14/7^19). No transfer; theorem withdrawn.
- Note PodV w5 alternate Hamming φ list `[2.1099,1.6920,.7530,0,0,…]` is also not the actual F7 Fourier transform; rejection stands.

## S101-03 — Actual gain G_A including ±2/±3 losses
Line values: outer n21 δ=.000595336259905821, loss2=.07895234525637385, loss3=.12407636167606295; outer n12 δ≈.0035518952554371985, loss2≈.09552743, loss3≈.12033794. `G_A=δ_A p_+ − loss2_A p2 − loss3_A p3`.
- n21 e10 p=(.4968534945908336,0,0): G21=.00029579490119084 < δ21 p*=.0003131751760673; G12≈.00176477 < δ12 p*≈.0018684.
- n24 sparse p1=.4984566348240826,p2=.0632865452009544: G21=−.00469987185809, G12≈−.00427513536191.
- n30 e22 p1=.5101904411334428,p2=p3=0: G21=.0003037348690641 < target by9.44e−6; G12 similarly below target.
- No tested candidate beats target; dense searches no p_+>p*, penalties worsen gain. **Global all-functional gain proof not closed.**
- Rigorous n21 low-row forced stage: threshold `Pbad=.00354706860664`; forced rows wt≤6 =41 rows rank11; enumerated all `3^11=177147` assignments allowed good on those rows → **16389 survivors**; full49 extensions per survivor (≈803k functionals) gain evaluation not completed; n24new/n30new global forced/BnB not completed. Thus actual-gain no-improvement remains **partial/open**.

## S101-04 — Ledger/caveats
No verified counterexample/candidate/new record; γ21=.04507545880914533 best validated recurrence rate; γ12=.04643498454347987; p*=.5260475418008436 recurrence-only. Phase97–100 baseline unchanged; Rφ sole live positive unproved; R₂ dead finite; α(C7⁴)=108 never upper (authority108–112 Lean114); n2 OPEN; recurrence-only, finite only, no Θ/capacity/−lnα claim.

## Verdicts
| id | verdict |
|---|---|
| S101-01 | VALID authoritative D/W/weights; best-found P1 below p*; finite search only; gap OPEN |
| S101-02 | VALID rejection w3 Fourier off-model wrong weight/support; withdrawn |
| S101-03 | VALID tested gains below target; n21 forced low-row stage 16389 survivors only; global proof open |
| S101-04 | VALID no verified candidate/counterexample; baseline unchanged; recurrence-only not Θ |
| ALL101-01 | PHASE101 PARTIAL/OPEN: w3 invalid; no counterexample/candidate; global P1/gain proof gap open; recurrence-only not Θ/capacity |

## Receipts
- `outputs/audit_phase101_final_summary.json`
- `outputs/prep_rank1_1001.out`, `outputs/prep_n21.npz`, `prep_n24new.npz`, `prep_n30new.npz`
- `outputs/audit_w3_fourier_scope.out/.json`
- `outputs/enum_n21_forced.out`
- `submission.json` — **5 entries** S101-01..04,ALL101-01; sha256 `0e80ce3f151d96b27825ca338059058ee0cbc4dd19ffec32bbc772ee0b6253e4`
