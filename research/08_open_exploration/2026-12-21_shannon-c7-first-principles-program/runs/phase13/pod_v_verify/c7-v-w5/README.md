# c7-v-w5 (Phase 13) — m4 alpha closures, m5 theta-tight quotient screening, alpha(C7^4) record, hygiene

| Field | Value |
| :--- | :--- |
| Agent | `c7-v-w5`, direct worker of Pod V (`c7-pod-v`) |
| Tree / shared task | `tree-6be26c8968d658d3` / `task-111` |
| Write scope ONLY | `runs/phase13/pod_v_verify/c7-v-w5/` (phase0–12 read-only) |
| Status | FINAL (17:06 ET); phase13 dirs Pod L/S/V present; no Pod A/E/T phase13 dir seen at poll; Pod L/S/V worker results present; **root PHASE13_RESULTS docs absent at final poll** |

Deliverables: `README.md`, `submission.json`/`submission.md` (6 candidates),
`scripts/{common.py,build_submission.py}`, `outputs/{prior_art_phase13.txt}`.
Pinned env; only in-scope writes; no git/installs/pycache; no background jobs.

## 0. Bottom line

- **No complete proof of Θ(C7); corridor unchanged** `3.258840745 ≤ Θ(C7) ≤
  3.317667207`; Θ(C7) open.
- **α(C7^4) authority ONLY `108≤α(C7^4)≤112` (Lean upper114); 108 is NOT
  exact and NEVER an upper bound.** Phase12 retracted Pod L upper15 claims
  using 108 exact; stale phase12 README/submission lines must be ignored.
  Correct quotient upper from lift `7m≤α(C7^4)≤112` is **m≤16**; bare theta
  gives floor17.307→17.
- **m4 alpha closures (8 signed-permutation orbits; 6 theta-tight, 2 not):**
  - **EXACT α=15** for `(1,1,2,3)` deg80: phase12 Pod L w3 HiGHS kOptimal
    incumbent15 upper15.000000000000036 (integer≤15), gap0,78.3s; witness15
    independently verified w2/w5; own MILP, no α(C7^4)=108 upper. VALID.
  - **EXACT α=14** for `(0,1,2,3)` deg80 theta-tight: phase13 Pod L w3
    kOptimal incumbent14 upper14.0 gap0 128.3s. VALID.
  - **EXACT α=14** for non-tight `(0,1,1,3)` deg74: phase13 Pod L w4
    kOptimal alpha14 valid witness,120.3s. VALID.
  - **EXACT α=10** for non-tight `(0,0,1,2)` deg62: phase12 w4 kOptimal1.3s.
  - Remaining four theta-tight not exact: `(1,1,1,3)` deg78 **15≤α≤16**;
    `(1,1,1,2)` deg72 **15≤α≤16**; `(1,1,2,2)` deg76 **14≤α≤16**;
    `(0,1,1,2)` deg68 **14≤α≤16**. No16-set found; w4 deg68/deg74 phase13
    intermediate only (deg74 solved exact14 not15); no exact proofs.
  - **INVALID artifacts flagged:** Pod L lead first phase13
    `alpha_1_1_1_3.json` reports `kOptimal size343` all vertices,
    `bad_pairs=13377=all edges`, time0; log shows HiGHS ERROR duplicate
    sparse matrix entries for index50 → **MIP has0 rows,0 nonzeros**,
    presolve empty Optimal−343. Edge list duplicated because S included ±s.
    INVALID model; later corrected rerun kTimeLimit25.1s size14 valid.
    Pod L w1 `alpha_1113.json` (mtime17:01:58) stale `kOptimal alpha0`
    `witness[]` because variables added with lower=−ones,upper=zeros
    (bounds[−1,0] instead of[0,1]); INVALID bogus. w2 phase13_summary
    explicitly flags lead invalid; ignore both artifacts. w2 witness
    verification `ALL VERIFIED True`; no16-set found.
  - Lifts: 15-set→105-word code C7^4 rate **3.201085873**; 14-set→98 words
    rate **3.146346284**; below carried lower3.258840745; no corridor movement;
    no α(Q_H²)/theta equality proof.
- **m5 theta-tight quotient screening:** Pod S lead: lines2801, bad121,
  admissible2680, **14 B4-orbits** (sizes40,120,120,80,160,160,240,480,80,
  80,160,320,160,480). Pod S w2 `01_theta_m5.json` all14 reps numeric
  HiGHS LP, target `θ(C7)^5/7=57.42037978586719`. **12 theta-tight within
  ~2.6e−11**: `(0,0,1,2,3)deg242 57.42037978586704; (1,1,1,1,2)226
  57.42037978586734; (1,1,1,1,3)240 57.42037978740365(diff1.5e−9);
  (0,0,1,1,2)206 57.42037978586736; (0,1,1,1,2)218 57.42037978586725;
  (0,1,1,1,3)236 57.42037978586708; (1,1,1,2,2)234 57.42037978586762;
  (1,1,1,3,3)238 57.42037978589298; (0,1,1,2,2)230 57.42037978586695;
  (1,1,1,2,3)242 57.42037978585702; (0,1,1,2,3)?? 57.42037978586746;
  (1,1,2,2,3)?? 57.42037978586750.` **2 non-tight:** `(0,0,0,1,2)` deg188
  θ=36.51728326918375 diff−20.9031; `(0,0,1,1,3)` deg224 θ=54.99651823704445
  diff−2.42386. Theta values numeric LP not exact certificates; **theta-tightness
  Θ(Q_H)=θ(Q_H) OPEN for all12**; one-way if any tight then Θ(C7)=θ(C7), not
  proof. No m5 alpha exact; Pod S w3 m5 ILS lower only (R00 alpha_lower28,
  R01/R02 alpha_lower37 etc independent_check true) far below θ57; lifts 7m
  rates below carried lower; no corridor movement. Pod S w4 structured2d/m6
  partial (m6 H3+H3 theta target27.214 etc), no theta-tight proof. w5 m5 cert
  only first orbit began at poll.
- **n2 B&B correction carried:** Phase12 reported LB1/16 from rational box
  B&B was INVALID (aggregated max box bound instead of min over open leaves);
  correct certified LB from that run is **0**. Phase11 rigorous
  `m2(s)≥.0908519569864053` valid separately. n2 global open; K1 brackets
  lower .09108036/.09195460/.092765173 vs exact candidates gaps
  8.26e−5/.000311/.000492; no counterexample.
- **α(Q_H²)=21 carried exact finite**; no new phase13 claim; α(G′)=20,
  no22-set; finite Θ(Q)≥√21=4.582575695, lift1029 rate3.1773805237,
  α(Q³)≥84, α(Q⁴)≥441, δ₂=.2283533875; θ(Q)=5.216754752740535 and Θ(C7)
  open; no asymptotic bound. No Pod T phase13; carried tensor unchanged.

## 1. Evidence details and audit notes

α(1123)=15 evidence: phase12 `c7-l-w3/outputs/alpha_quotients.json` current
kOptimal, n343, edges13720, incumbent15, upper_bound15.000000000000036,
gap0,time78.299s, witness15. w2 phase13_summary `w3_MILP` confirms
`HighsModelStatus.kOptimal`,15,15.000000000000036; w2/w5 witness pairwise
verified. Integer objective => upper≤15. α(0123)=14: phase13 w3
`alpha_index4.log` status kOptimal inc14 ub14.0 gap0 time128.3; current
alpha_quotients.json accordingly. α(0113)=14: phase13 w4 deg74_result.json
kOptimal alpha14,allowed269,status,120.3s,witness_valid true. α(0012)=10:
phase12 w4 exact. w4 deg68/deg74 phase13 logs at poll bestbound ~−16.03/−15.5
and incumbent13 intermediate; not final certificates; deg74 later exact14.
No alpha16 found; upper16 from lift; no upper15 except own MILP for1123.

α(C7^4): carried authority 108≤α≤112, Lean114; Phase12 README/submission
stale lines claiming `α(C7^4)=108 exact => alpha(Q_H)<=15 for all tight`
are OVERCLAIM/retracted P12-CORR-ALPHA108. Phase13 Pod L w2 summary records
`upper_alpha_QH: via_alpha_C7_4_112 -> m<=16; via_invalid_108 m<=15 INVALID`.
Do not use108 upper anywhere.

m5: `m5_line_orbits.json` n_lines2801 bad121 admissible2680 n_orbits14.
`w2 01_theta_m5.json` nreps14 all theta success optimal; target57.42037978586719.
12 tight incl those with diff up to2.6e−11; 2 non-tight listed. No m5 alpha
exact/cert; Pod S w3 `02_ils_m5.json` alpha_lower values e.g. R00=28,R01=37,
R02=37 etc; w4 structured outcomes no theta tightness proof. w5 m5 cert
only first orbit theta36.517 computed 25.9s at poll. No m5 alpha(Q_H²).

Hygiene: lead invalid alpha_1113 duplicate-matrix artifact; w1 stale invalid
alpha0; Pod S w3 wrote `S4_R*.npz`, `ind_R*_ils.npy` binaries phase13;
w4 `.npy`; Pod L `maxclique` compiled/scratch `.bin`; binary discipline flags;
phase13 root results docs absent at final poll (worker outputs present);
no Pod T phase13; no pycache from me. **No complete proof; no corridor move.**

## 2. POST-AUDIT ADDENDUM 17:17 ET — no16_0112 independently confirmed; α(0112)∈{14,15}

Pod L w1 post-audit `no16_0112.json` / `infeas_0112.txt` for H=(0,1,1,2) deg68:
**HighsModelStatus.kInfeasible,148.96s,nodes32594,has_x false**, model8095
rows/274 cols/274 binary, no duplicate-matrix error. I independently rebuilt
the quotient from scratch (`scripts/audit_no16_0112.py`): H multiples outside
D4; S=pi(D4\{0}) size68 regular symmetric; allowed nonneighbors of0 excluding
0 =274; induced edges among allowed =8094 (matches w1); model edges
x_u+x_v≤1 all8094, sum_free≥15 (+fixed vertex0 ⇒total≥16), objective0, rows
8095 cols274. My own HiGHS rerun: **kInfeasible,180.45s,nodes32594,has_x
false,primal0,dual0** (`outputs/audit_no16_0112.json/.log`). WLOG fixed0
valid: Q_H is Cayley graph on F7^4/H, translations vertex-transitive; any
16-set can translate a selected vertex to0; remaining15 must lie in allowed
nonneighbors and be independent; infeasible ⇒ no16-set ⇒ α(0112)≤15. w5
`p13_search.json` witness for0112 len14 independently reverified pairwise
independent True on my rebuilt graph ⇒ α(0112)≥14. Hence
**14≤α(0112)≤15; exact NOT determined (not exact14; no14 upper)**.

Other no16 receipts at poll (read, NOT independently rerun by me):
`no16_1112.json` kInfeasible244.8899s,nodes26301,allow270,edges8280;
`no16_1113.json` kInfeasible148.3712s,nodes5629,allow264,edges8640;
`no16_1122.json` kInfeasible85.1721s,nodes4649,allow266,edges8434. If valid
with verified lower sets: 1112 has verified15-set ⇒ **α=15 exact**; 1113
verified15-set ⇒ **α=15 exact**; 1122 verified14-set ⇒ α∈{14,15}. Combined
current exact m4: 1123=15, 1112=15*, 1113=15*, 0123=14, 0113=14, 0012=10;
open 1122 and0112 both {14,15}; *1112/1113 pending my independent no16
reruns (receipts kInfeasible). No theta-tightness/Θ(C7) proof follows; no
corridor movement. Exact alpha0112 remains in{14,15} until a 14-upper proof.
