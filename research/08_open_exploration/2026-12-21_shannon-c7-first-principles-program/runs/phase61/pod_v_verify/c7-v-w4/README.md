# FINAL UPDATE (supersedes prior .5642481330892415 intermediate) — NEWEST VALIDATED n12 Rphi RECORD `.559088280289616` D153 from Pod S w1_anneal 02_anneal_state.json best.K

**6 candidates** (`S61-01..05`,`ALL61-01`). independent receipt `scripts/audit_d153_w1best.py` -> `outputs/audit_d153_w1best.out`: **rank4,num_codewords2401,hitting_bad0/2400,D153,Ea4.029036883450888,target2.3725491578988067,Cfull .10772813676838934,R2 `.33406636697896586`,RJ `.25179456745263407`,Rphi `.559088280289616`,Rfull `−.14440468029020348`.** K RREF pivots0,1,2,3: `[[1,0,0,0,2,2,0,0,0,3,0,0],[0,1,0,0,0,0,2,5,4,0,0,4],[0,0,1,0,0,0,4,0,5,0,0,0],[0,0,0,1,0,4,6,5,6,0,2,0]]`. Matches Pod S w1 own T.phi `.5590882802865407`/lead `.5590882802896151` within3.1e−12. **Beats previous w2 perm `.5642481330892415` by `.0051598527996`; Phase60 D153 base `.5650165430524434` by `.0059282628`; old D141 `.5692533082091198` by `.0101650279195`.** Still POSITIVE NOT≤0; R2>0; RJ>0; Rfull negative allowed; **still ABOVE n9 `.429682791149` by `.12940548914`**; not global minimum. S w1 anneal stochastic; w1 final docs pending at cutoff/state saved and independently verified by me; finite stochastic no global proof/no Θ counterexample. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper.

---

# c7-v-w4 — Phase-61 audit: NEW VALIDATED n12 Rφ RECORD `.5642481330892415` via D153 coordinate permutation, independently recomputed twice (pS and pE orders). Rank4, hitting2400 bad0, D153, R2 `.3392741907888168`, RJ `.2557037819542387`, Rfull `−.14757344989641386`. Below Phase60 D153 base `.5650165430524434` by `.0007684099632`; below old D141 `.5692533082091198` by `.0050051751198`. Still POSITIVE NOT≤0; R2>0; still ABOVE n9 `.429682791149` by `.13456534194`; new n12 record not global. All66 swaps/all288 edits no genuine lower (105 feasible,183 hitfail,0 rankfail); best edits pivot-sign equivalent base within4.4e−16. E w2 current final valid `.5642481330892415`; earlier transient 2.609/2.495 overwritten — artifact claim RETRACTED. Stochastic finite no global proof/Θ counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · task-244 · **5 candidates** (`S61-01..04`, `ALL61-01`).

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 5 candidates |
| [submission.md](submission.md) | full phase-61 audit report |
| `scripts/audit_d153_perm.py`, `outputs/audit_d153_perm.out` | independent recompute of pS K rows |
| `scripts/audit_d153_eorder.py`, `outputs/audit_d153_eorder.out` | independent recompute of E w2 pE order |
| `outputs/_snap_e2_final.json` | snapshot E w2 current final output sha256 `4d975590ab129ebac092dda87f9d001006308deb3734c94dcc7c4b83ce9f2926` |

## FINAL ANSWER
**New validated n12 Rφ record `.5642481330892415` via D153 coordinate permutation**; **no Rφ≤0**, no complete global proof/counterexample for Θ(C7). Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper.

**S61-01 — VALID NEW RECORD:** base D153 `B=[[1,0,0,0,4,0,3,2,3,0,0,1],[0,1,0,0,2,0,3,1,6,2,0,4],[0,0,1,0,0,2,0,2,0,0,3,0],[0,0,0,1,0,0,5,0,3,0,0,0]]`. pS=`[0,1,2,4,5,9,3,8,11,6,7,10]` → K rows `[[1,0,0,4,0,0,0,3,1,3,2,0],[0,1,0,2,0,2,0,6,4,3,1,0],[0,0,1,0,2,0,0,0,0,0,2,3],[0,0,0,0,0,0,1,3,0,5,0,0]]` (programmatic; w5 hand transcription row2 missed final3); pE=`[0,1,2,4,5,8,6,9,7,10,11,3]` same value. My independent eval: **rank4,hitting_bad0/2400,num_codewords2401,D153,Ea4.034708077850381,target2.3758887122106733,Cfull .10770974002124672,R2 `.3392741907888168`,RJ `.2557037819542387`,Rφ `.5642481330892415`,Rfull `−.14757344989641386`.** Matches S w5 `.5642481330892415`/R2 `.33927419078881726`; S w2 reported `.5642481330958686` diff6.6e−12; E w2 current final `.5642481330892415`/R2 `.3392741907888168`/RJ `.2557037819542396`/Rfull `−.1475734498964143`. Beats Phase60 D153 base `.5650165430524434` by `.0007684099632`; old D141 `.5692533082091198` by `.0050051751198`. Positive not≤0; R2>0; Rfull negative allowed; **still above n9 `.429682791149` by `.13456534194`; not global.** Order-only improvement same D153 subspace; stochastic finite no global proof.

**S61-02 — VALID all66/288 negative:** E w2 current final all66 min `.5650165430524434` swap[3,6] equals base; E w4 swaps min `.56502300602676` grid offset >base; S w2 66 best baseline `.5650165430592486`,bestR2 `.21949567` diff perm Rφ `.594763>0`; signflip−4.4e−16 noise; greedy steps0. Edits **raw288,rankfail0,hitfail183,feasible105** agreed; best `[0,0,6]`/pivot-sign equal base within4.4e−16 row-sign equivalence; no genuine edit lower/new subspace. **E w2 current final sha256 `4d975590ab129ebac092dda87f9d001006308deb3734c94dcc7c4b83ce9f2926`,mtime22:59:43,size170331 has correct baseline `.5650165430524434`/`.3432971489908172`; earlier wrong2.609/2.495 transient overwritten; artifact claim RETRACTED.**

**S61-03 — VALID searches:** S w2 evals16337 unique perms16337,29.9s,total30.6; pS best `.5642481330958686`/R2 `.33927419078882615`/RJ `.25570378195425425`; best_R2 `.066686` diff perm Rφ `.681887>0` not lower; best_RJ `.022767` same diff perm. E w2 current final SA best `.5642481330892415` via pE,R2 `.3392741907888168`,RJ `.2557037819542396`,Rfull `−.1475734498964143`,below_record true,any≤0 false,unique orders2804,timing11.938s; `02_verify_new` correct RREF rank4 bad0 D153. E w4 hill0/SA1210 no improve base exact `.5650165430524439`,below_record[],negative_Rphi[],31.026s. S w1 anneal running/partial; E w1 running/no completed final audited; no other lower/no≤0.

**S61-04 — docs/audit/QH²:** E/S roots present. **S w5 urgent independently verifies `.5642481330892415`,R2 `.33927419078881726`,D153**; hand transcription row2 error corrected programmatic; my values match. E w2 current final valid hash; initial transient wrong overwritten, artifact claim RETRACTED; `02_verify_new` RREF rank4 bad0 D153. Theory coordinate perm preserves rank/hitting/D/rowspace, Rφ order-dependent; stochastic finite no global proof. Roots should supersede to `.56424813308924` (over Phase60 `.565016543052`/D141 `.569253308209`). No Pod A/L/T; no Q_H² updates; carried product225/`α(G²)∈[225,299]`; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ; corridor/H3 unchanged. See `submission.md`.


## FINAL UPDATE — S61-05 VALID NEWEST LOWER n12 Rφ RECORD .559088280289616 D153
Pod S w1_anneal `outputs/02_anneal_state.json` best.K (RREF pivots0,1,2,3):
```
[[1,0,0,0,2,2,0,0,0,3,0,0],
 [0,1,0,0,0,0,2,5,4,0,0,4],
 [0,0,1,0,0,0,4,0,5,0,0,0],
 [0,0,0,1,0,4,6,5,6,0,2,0]]
```
Independent `scripts/audit_d153_w1best.py`→`outputs/audit_d153_w1best.out`: rank4,num_codewords2401,hitting_bad0/2400,D153,Ea4.029036883450888,target2.3725491578988067,Cfull .10772813676838934,R2 `.33406636697896586`,RJ `.25179456745263407`,Rφ `.559088280289616`,Rfull `−.14440468029020348`. Matches w1 own `.5590882802865407`/lead `.5590882802896151` within3.1e−12. Below previous w2 perm `.5642481330892415` by `.0051598527996` (~0.914%); below Phase60 D153 base `.5650165430524434` by `.0059282628`; below old D141 `.5692533082091198` by `.0101650279195` (~1.786%). Still positive not≤0; R2>0; RJ>0; Rfull negative allowed; still above n9 `.429682791149` by `.12940548914`; not global. S w1 stochastic annealing; full final docs pending at cutoff/state independently verified by me; no global proof/no Rφ≤0/no Θ counterexample. Earlier `.564248` record preserved as previous intermediate.
