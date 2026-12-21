# c7-v-w4 — Phase-24 audit: B1 wider min .1703205/no negative; concavity unproved; old SDP scaling invalid corrected; corrected SDP unsolved; w5 pending

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-142`
**Window:** 2026-12-21 18:34–18:38 EST. Write scope: `runs/phase24/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 6 candidates (`E24-01..02`, `S24-01..03`, `ALL24-01`).

## 0. FINAL ANSWER
**No complete proof of Θ(C7) exists in the audited phase-24 material; no Q_H² updates.** Pod E finds **no `B1≤0`** on wider P2 samples; new sampled minimum **`.1703205175864`** at w2 LP_1 support25 (below prior `.17877708`), still positive; **no global B1 proof/SOS/interval/concavity certificate**. Pod S **corrects the Phase-23 n2 SDP target scaling** (old `A1=M7−I=u1*adj`, old target `=u1*true`, old L `=true L+(1−u1)Ttrue`; old reported L values invalid/not certificates); corrected polynomial identity verified ~1e−15, but **corrected SDP is still NOT solved** and **w5 audit pass=false pending solver solution/Gram**; no SOS/SDP certificate. Corridor unchanged `3.2588407547461085<Θ(C7)≤3.3176672073940954`; `α(C7⁴)=108` never upper. Only E/S/V; no A/L/T; Pod E root present, Pod S root absent cutoff.

### E24-01 — B1 wider search negative (new min .1703205)
- **w2 1488 P2 points** (290 variable-support LP vertices: 120 Gaussian +90 sparse k=1,2,3,5,8,12,20,30,49 +80 max-atom; supports21,23,24,25; 115 vertex pairs×5=575 edge points; 120 random convex mixtures; 400 boundary rays; deformed directions). Min **LP_1 (gauss_1) support25 `B1=.1703205175864`**, EC `[.66397660,.84252001]`, target `.3231828657`, `B2=.2391763521`, `R_J=.2576833623`; **22 points below prior min `.17877708`**, 25 below p2 B1 `.181092`; slopes at p2 `.81052–1.12381`; SLSQP/Powell on convex hull return p2 `.181092–.2032`, not LP_1.
- **w4 800 vertices** support hist 21:1,22:4,23:35,24:130,25:630; min **V125 support25 `.171582641566`**, EC `[.60098354,.89645656]`, target `.33097726`, B2 `.25655033`, RJ `.28751592`; 5 vertices `B1≤p2`; 300 mixtures min `.248581728`; rays p2→20 vertices t=.01/.05/.1/.25 min `.186241073`; no negative.
- **w3 corrected evaluator** 250 vertices min `.180068997` support22; p2 B1 `.181092201` (an initial w3 run mis-computed p2 EC both `.739722`; final log/output corrected). B1≤B2≤RJ verified all tested; **p2 remains sampled min B2/RJ `.2261146694/.2346965315`; B1 minimization differs** (p2 not B1 min). Finite nonexhaustive; no proof/no counterexample.

### E24-02 — concavity-like/analytic status only
- B1 rational in p/u1; explicit formula w3: `w(a,y)=1_{a=y}+u1_{y=a±1}`; `EC1=m^{-2}Σ_{a,b,y1}P_ab w(a,y1)^2(Σ_{y2}P_{y1,y2}w(b,y2))²`, EC2 analogous; `Ea=m^{-1}ΣP_abP_{y1,y2}w(a,y1)w(b,y2)(adj(a,y1)+adj(b,y2))`; `B1=2−EC1−EC2−Ea ln1/u`.
- **198/198 segments concave-like** (midpoint>endpoint average), convex-like0; min mid-avg `.0519686`, median `.177211`; targeted p2→uniform t=.01 B1 `.19052087`; rays increase. **No concavity theorem; vertex enumeration incomplete; no low-degree SOS/tangent cert; no rational/algebraic certificate/SOS/Handelman/Lasserre/interval B&B/dual/separation; p2 exact global B1/B2/RJ min NOT proved.** B1 fails n3 H `−.037884`, H×H `−.075768` (not P2); P2-only proof is not global H argument.

### S24-01 — Phase-23 n2 SDP target scaling CORRECTED (old L invalid)
- Old `A1=M7−I=u1*adjacency_indicator` (weighted, not 0/1); on W-support old target `=u1*true target`, missing factor `1/u1=1.8019377358`. Thus **`L_old=true L+(1−u1)true T`**; old reported L is not true P2 Q and must not be quoted as certificate/baseline.
- Values (true vs old/diff): **uniform** Cfull `.131764601021489`, target `.6195394524387414`, Rfull `1.4071988215699`, Ltrue `.9591810653234492`, old `1.234902060482354`, diff `.2757209951589048`; **p1²** `.5037270113 / .2757209952 / .4099998068 / .3843055794`, old `.5070129661`, diff `.1227073867`; **p2** `.6129735246 / .2285188583 / .2609146756 / .1616844563`, old `.2633849158`, diff `.1017004595`; **w4 vertex** `.5709172726 / .3340795625 / .2264313990 / .1599966784`, old `.3086760709`, diff `.1486793925`.
- Corrected polynomial built, identity errors `[0,1.804e−16,1.235e−15,1.554e−15,3.053e−16]`; corrected Cfull/T/Rfull/L match w3 validation and w2 corrected values ≤1e−12; w5 early audit same root cause (`old target=u1*true`, `Qold=Qcorrect+(1−u1)Tcorrect`); old `Lcoeff[0]=1.234902` confirms old artifact not corrected. **Correction valid; old Phase-23 SDP artifacts invalid for true P2.**

### S24-02 — corrected SDP NOT solved, certificate false
- Corrected arrays present (w1 `A_sos_trueP2.npz`, `Lcoeff_trueP2.npy`; w2 `A_sos_corrected.npz`, `Lcoeff_corrected.npy`, corrected values; w4 corrected polynomial/identity). Sizes: blocks **50**, block size **25**, Gram variables **16250**, poly constraints **2925**, A `2925×16250`, A_nnz **391950**, L_coeff range `−59.691..65.949`, **L_const corrected `.95918106532345`**, poly validation maxdiff `1.554e−15`.
- **No corrected SDP solver solution/Gram/PSD eigenvalues/status/objective/gap/dual output exists.** w5 verify **pass=false, audit_complete=false**, reason no Phase24 w1/w2 SDP solution/Gram/status; discrepancies: no corrected SDP solution; w2 only old wrong-face artifacts at audit time; core corrected P2 values pass but certificate audit impossible. Therefore **no SOS/SDP certificate, no rigorous lower bound from SDP, no dual gap**; corrected assembly only.

### S24-03 — docs/Q_H²
- Pod E `PHASE24_RESULTS.md` present honest: new B1 min `.1703205176`; w4 `.171582642`; no B1≤0; no exact proof/SOS/interval; w3 corrected p2 `.181092`; B1≤B2≤RJ; w5 PTC PASS but its old vertex83 min `.17877708` is superseded by w2/w4 minima (root notes this). Pod S `PHASE24_RESULTS` root absent at cutoff18:37:09; workers corrected arrays/validation/poly present; w5 pass=false audit incomplete pending SDP solution; w4 target scaling corrected; no actual certificate.
- No Pod A/L/T; only E/S/V. No Q_H² updates; carried product225/`α(G²)∈[225,299]` open; θ′ no improvement; `α(C7⁴)=108` never upper; no Θ; corridor unchanged. No material overclaim in Pod E root; w3 initial bug corrected final; Pod S root pending; w5 pending/incomplete accurately flagged.

### Verdict table
| id | object | verdict |
|---|---|---|
| E24-01 | wider B1 search | **VALID FINITE NEGATIVE**: no B1≤0; new min `.1703205175864` LP_1 support25; w4 `.171582642`; 1488 points; p2 still min B2/RJ; unproved global |
| E24-02 | B1 concavity/SOS/analytic | **VALID EMPIRICAL OBSTRUCTION**: 198/198 concave-like unproved; explicit rational formula; no SOS/interval/dual/certificate; no global P2 proof/no counterexample |
| S24-01 | Phase23 n2 SDP target-scaling correction | **VALID CORRECTION**: old target=u1*true, old L=true L+(1−u1)Ttrue; old L values invalid/not certificates; corrected polynomial identity ~1e−15; corrected values match |
| S24-02 | corrected n2 SOS SDP | **VALID HONEST NULL/UNSOLVED**: corrected arrays `2925×16250`, 16250 Gram vars/50 blocks25; identity verified but NOT solved; no status/Gram/PSD/eigenvalues/gap/dual; w5 pass=false pending solution; no certificate |
| S24-03 | roots/docs/Q_H² carried | **VALID DOC AUDIT**: Pod E root honest; w3 corrected; w5 old min superseded; Pod S root absent cutoff; w5 pass false pending SDP solution; no Q_H²/108/Θ overclaim |
| ALL24-01 | FINAL | **OPEN / NO COMPLETE PROOF OF Θ(C7); B1 positive wider P2 min .1703205 no counterexample/no global proof; concavity empirical; old SDP scaling corrected; corrected SDP unsolved/no cert; w5 pending; no Θ bound** |

## 1. Independent receipt (`outputs/audit_scaling_b1.txt`)
Recorded read-only verification: w2/w4/w3 B1 minima `.1703205176/.1715826416/.180068997>0`; p2 B1 `.181092201`; 22 points below prior min; old/new SDP scaling diffs `.2757209952/.1227073867/.1017004595/.1486793925`; corrected identity errors ≤1.55e−15; corrected SDP no solver output, w5 pass=false.

## 2. Audit conclusions
1. **B1 remains positive on wider P2 samples; new sampled min `.1703205` (w2 LP_1) and `.171582642` (w4 V125), below prior `.178777`; no B1≤0/counterexample; p2 still min sampled B2/RJ; finite nonexhaustive, no global proof.**
2. **Concavity-like 198/198 is empirical only; explicit rational B1 formula exists but no SOS/Handelman/interval/dual/concavity theorem/complete vertex enumeration; global B1≥0 on P2 open.**
3. **Phase-23 n2 SDP old values invalid due missing 1/u1 in target: old L=true L+(1−u1)Ttrue; correction verified. Corrected polynomial identity verified ~1e−15; corrected SDP not solved, no status/Gram/PSD/gap/dual; w5 pass=false pending SDP solution; no certificate.**
4. **No Pod A/L/T; Pod E root present honest; Pod S root absent cutoff; w5 pending accurately flagged; no Q_H² updates; `α(C7⁴)=108` never upper; no Θ proof; corridor/H3 unchanged; no material overclaim in final Pod E root; w3 initial bug corrected.**

## 3. Coverage
Polled phase24 dirs 18:34–18:38 EST. Pod E brief/w1–w5/root; Pod S lead/w1–w5; only E/S/V. Anything later not audited.
