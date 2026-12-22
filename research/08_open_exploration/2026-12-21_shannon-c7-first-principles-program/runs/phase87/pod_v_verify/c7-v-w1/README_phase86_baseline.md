# c7-v-w1 — Phase-86 independent n12 structural/order verifier

Worker c7-v-w1 (Pod V, lead c7-pod-v), Phase 86 (goal round 85), timeline solve-phase86, tree tree-6be26c8968d658d3; no new team task. Write scope only runs/phase86/pod_v_verify/c7-v-w1/; phase0–85 read-only. Pinned env as assigned. Baseline docs README_phase85_baseline.md, submission_phase85_baseline.md; phase85 hash baseline outputs/phase85_hashes_baseline.json.

## Answer — NO genuine strict lower n12 candidate; D153 rank4 record holds; no n33 propagation

Exact converged baseline Decimal180: **`0.55908828028961520566307259018894090429271738215182274541628341144610136818243395712797887889478262851309354661480792857122872515821041729895872860001911609302312461664106715341427…`** (prec100 rounded ending `…894782636`); brief converged prefix `.5590882802896152056630725901889…`; float `.5590882802896151–.6155`; strict comparisons exact Decimal. Own full baseline RREF/MITM/trie/brute all2400 nonzero: **rank4,pivots[0,1,2,3],hitbad0/2400,D153,Z3.241831803464918,Ea4.029036883450888,target2.3725491578988067,Cfull.10772813676838934,Rphi float `.5590882802896155`,R2 `.334066366978965`>0,RJ `.251794567452627`,Rfull `−.14440468029020348`**; hist `{0:1,3:2,4:4,5:8,6:8,7:20,8:30,9:32,10:32,11:14,12:2}` sum153. **No candidate strictly lower beyond rounding; no Rphi≤0. No new n12 lower → no propagation; n33 current holds.**

### PodS w2 exhaustive probes — no lower; top exact tie/rounding
4216 candidates tried, **918 fully evaluated** (rank4+hitting2400+full MITM D+stats), D range121–183, **lower_count0**; best raw float `.5590882802865402` single_entry row1 col11 4→3 D153 vs its baseline `.2865407` (−5e−16 rounding). **Own full top K: rank4,piv[0,1,2,3],D153,hitbad0/2400,hist baseline equal,Rphi float `.5590882802896155`,R2 `.33406636697896497`,RJ `.25179456745262696`,Rfull `−.14440468029020348`.** **PodV w4 independent Decimal100 candidate vs baseline delta `0E−99`, strictly_lower False** (exact tie); PodV w5 independent full audit confirms single-entry exact tie. **NOT new record.** bestR2 `.13442345045715998` order swap perm[0,1,9,3,4,5,6,7,8,2,10,11] Rphi`.624879` worse tradeoff; bestRJ `.0748744101376424` order perm[0,9,2,3,4,5,6,7,8,1,10,11] Rphi`.650022` worse. No Rphi≤0; propagation n33 unchanged.

### PodS other workers
- **w1:** partial/frozen structural SA main+b each14040 proposals/rank4~5.7k/hitpass same D rebuilds/stats, archive top20 unique D153, best baseline gauge `.5590882802896218`; order66 swaps best `.5590882802896213?` tie/hillclimb steps0; order SA3000 iters no improvements; all D153; no lower.
- **w3:** rowGL8/sign4 exact ties D153;66 swaps tie/minR2`.13442345045714976`;random50 higher;scalings0/10; **replace1 100 trials13valid bestRphi`.6038948`,D127–193 worse**; no lower.
- **w4:** deep SA **1626 full evals** (41 order+10 gauge+123 single-entry accepted+1452 SA accepted from4000 attempts),wall11.05s,best baseline identity D153,genuine_below_baselineFalse,delta+6.66e−15,Rphi_le0False; no lower.
- **w5:** passTrue independent baseline full D/hitting; early semi-audit.

### PodE / PodV status and audit discrepancy
- **PodE w1/w2:** at final snapshot w1 only baseline `01_baseline.json/log` + scripts (own libs), w2 only `n12_lib.py`; no structural candidate search outputs. **PodE w3:** baseline verify + feasibility explore logs only (rowGL8/sign4 ties; non±scalings invalid). No candidate lower.
- **PodE w5 baseline audit:** 29 checks, **1 failed `baseline_decimal_Rphi_prefix`**. Investigated: **formatting/truncation issue only, NOT numerical discrepancy.** True converged prec180 baseline `…894782628513…` matches brief converged prefix and w3 prec160 baseline `…782628513…`; prec100 rounded string ends `…894782636`; check compared rounded 100-digit output against its prefix string. All numeric checks pass, precision stability100vs180 diff0, HminusL=lnZ exact; no lower.
- **PodV w4/w5:** independent full checks baseline and w2 best single-entry/order candidates; all D153 hist same, single-entry exact tie, order candidates worse; no lower.

## Propagation
No genuine new lower n12 → **no n33 propagation**. Current n33 own Phase79 w5: **Rphi `1.5059860904577462`,D1181313=7721×153,rank11,hit40353606bad0,Z25.39064982368501,R2 `.9376453741756441`>0,RJ `.6679634347429166`,Rfull `−.6125799994288696`,Ea11.524287390302002,target6.786221902199703,Cfull.002083633774017888** unchanged; brief rounded1.5059860904577344/.414 e−12; old superseded. n12 factor only in n33 among current records; old n24 n12 historical not current n24D23163. Other records n15D563,n18D2069,n21D7721,n24D23163,n27D84931 identity,n30,n36,n39,n42,n45,n48 unchanged.

## Rounding/stale/hygiene
Converged Decimal180 baseline above; own float `.2896155`; w2 implementation base `.2865407`/best `.2865402` rounding tie; w3 `.2896155–.6151`; w4 `.2896218`; w5 `.2896155`; all e−15/e−16 float rounding only. Top w2 single-entry own float `.2896155`,hist same,D153; PodV w4 Decimal100 delta0E−99 exact tie; order secondary R2/RJ lower at Rphi.6249/.6500 worse tradeoffs. PodE w5 prefix check failure formatting only (prec180 matches brief). No stale factors; full D/hitting; no D subset/transport; no raw key/order/pivot/int64 overflow; no Rphi≤0.

## Verdict/carried
**No genuine strict lower n12 structural/order/gauge candidate; current D153 rank4 exact Decimal record holds; no Rphi≤0; no n33 propagation.** Finite fresh stochastic/structural/order search **not global proof/no all-n proof/no Θ**; corridor unchanged `3.2588407547461085≤Θ(C7)≤θ(C7)=3.3176672073940954`; R2 positivity dead finite; Rphi actual positive sole live/unproved; **α(C7⁴)=108 never upper** (authority108–112,Lean114); n2 global OPEN.

## Receipts
outputs/selftest_phase86.json,outputs/phase86_claim_audit.json,outputs/deepsearch_phase86_audit.json,outputs/own_baseline_n12_phase86.json,outputs/own_w2_best_single_entry_phase86.json,outputs/weak_trmi_conditional_audit.json,outputs/weak_trmi_linear_K_audit.json,outputs/hashes.json,outputs/check_hashes.txt; submission.json mirrors hashes.
