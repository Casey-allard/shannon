# c7-e-w4 — Phase 4: TRMI(1/8) / RENYI(3/2) — sharp local boundaries, PSD proof attempt, certification probes

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 4; same roster) |
| Target | TRMI(1/8) (`Δ_n ≥ I_q/(8n)`) and the stronger sufficient candidate **RENYI(3/2)** `8nΔ_n ≥ D_{3/2}` inside `[u1,3/5]`; certified-global counterexample/classification at n=3/4 and n=2 |
| Status | **partial / negative on proof and global certification; sharp local boundaries improved.** No all-n proof; no certified-global counterexample inside window; no n=2 s=3/5 global certificate. EOH out of scope, not revived. Corridor unchanged. |
| Correction | Phase-2's “case A infeasible” was for an **over-restricted singleton** case (z=0 on all other 48 vertices). The true Stage-30 case A (0 isolated, other mass on the 40-vertex non-neighbour graph H40) is **not** ruled out: DNN LB `m_H ≥ .101101859`, FISTA candidate `m_H ≈ .103866731` (support 18), threshold to beat the S20 candidate `m_H* = .102848412`; numeric implied `m_2 ≈ .09409354 > .09325707`. Corrected formulation is in `scripts/05_milp_tight_n2.py`. |

## 0. Outcome in one screen

1. **No all-n proof of TRMI(1/8) or RENYI(3/2).** The PSD observation `W_{s^{3/2}} ≻ 0`
   for `s^{3/2} ≤ u1` is true on the window (at s≤.6: `s^{3/2}≤.46476<u1`), but it
   does not by itself bound `p^T W_{s^{3/2}}^{⊗n}p` from above (PSD gives a lower
   bound; the eigenvalue/spectral bound is far too weak). Details and exact negative
   steps in §3.
2. **RENYI(3/2) calibration on new candidates (all window points pass; exact/lab):**
   new n=3 refined candidates at s=.56,.57,.58,.59 give `ratio=8nΔ/D_{3/2} =
   1.849799, 1.517992, 1.299531, 1.228310`; p* `1.153203`; n=2 s=.60 `1.297702`;
   n=4 `p2⊗p2` `1.297702`; exact local KKT S62 `1.0043896` (closest to 1), S65
   `1.081989`. Failures outside window: n=2 branch at s=.66 `0.993267`, s=.67
   `0.752484`; certified-global n=2 crystals s=.70–.95 `0.490878…0.485627`; s=1
   crystals ratio 0. `outputs/renyi32_calibration.json`.
3. **Sharp local boundary roots and rational brackets:**
   - n=2 exact phase-3 (support S16): **TRMI** root `s=0.659498565797` with rational
     bracket `[2060933/3125000, 65949857/10^8]` (`[0.65949856,0.65949857]`) and
     **RENYI(3/2)** root `s=0.658651284049` with bracket
     `[8233141/12500000, 65865129/10^8]`. These use exact rational KKT at rational
     endpoints + 70-digit Decimal logs/sqrt (`scripts/04_exact_brackets.py`).
     RENYI(3/2) crosses ~.000847 below TRMI, as expected (it is stronger).
   - n=3 local continuation from p* (support 87 valid from .60 through .618; support
     jumps to 57 between .618 and .619): **TRMI** root `s=0.6154724588` bracket
     `[12309449/20000000, 30773623/50000000]` (`[0.61547245,0.61547246]`);
     **RENYI(3/2)** root `s=0.6150034982` bracket
     `[61500349/10^8, 1230007/2000000]` (`[0.61500349,0.61500350]`). n=3 endpoint
     is float-KKT at rational endpoints (labelled numeric). At .618 support still 87
     with β=.119914 (<.125, so TRMI has already failed above its root); the root
     lies on the smooth support-87 branch before the support jump.
   - All roots are on **local** branches; none is a global minimizer certificate.
     `outputs/exact_brackets.json`, `outputs/roots_sharpened.json`.
4. **RENYI(3/2) convexity upper bound (proved algebra, new).**
   `D_{3/2}=2 ln(E_q[s^{a/2}]/√m)`. With `q_x=Pr_q[a=0]`, `E_q[a]=nΛ`, `a∈{0}∪[1,n]`
   and convexity of `a↦s^{a/2}`, the maximum of `E_q[s^{a/2}]` at fixed `(q_x,Λ)` is
   attained at mass `q_x` on 0 and the remaining mass on `{1,n}`:
   `U := q_x + w_1 s^{1/2}+w_n s^{n/2}`, `w_n=(nΛ−(1−q_x))/(n−1)`,
   `w_1=1−q_x−w_n`; hence `D_{3/2} ≤ D_conv := 2 ln(U/√m)` (proved).
   Therefore the explicit sufficient sublemma `D_conv ≤ 8nΔ` would prove
   RENYI(3/2) and TRMI. It holds at all tested window points:
   p* ratio `8nΔ/D_conv=1.152120` (D_conv=3.391108 vs D_actual=3.387925),
   n=2 s=.60 `1.297702`, S62 `1.003522` (D_conv=3.340525 vs actual 3.337640),
   S65 `1.081158`; fails n=2 crystals (ratio ≈.491–.493). No proof of
   `D_conv ≤ 8nΔ`; it still requires a lower bound on `H+ln m` beyond Rényi-2.
   `outputs/renyi_convexity_bound.json`, `scripts/07_renyi_bound.py`.
5. **Global classification / certification (task b) — negative/incomplete.**
   - K1 n=2 exact rational certificate from w2: `m_K1(.60) ≥ 0.092765173`, gap
     `.000491897` to candidate `143104/1534511=.093257070168`; our independent K1
     reproduces it. K1 does not certify global equality. K1 n=3 was attempted by w2
     (SCS incomplete); not duplicated here.
   - **Case A probe (new correction of phase 2):** true case A reduces to H40
     (`1/m2=1+1/m_H40`). Independent DNN SDP gives `m_H ≥ .101101859`;
     FISTA (20 starts) gives numeric upper `m_H ≈ .103866731` (support18),
     implying candidate `m_2≈.094093542 > .093257070`. Threshold `m_H*=.102848412`;
     DNN LB is below it, so case A is **not ruled out rigorously** (gap
     `.00175`), but is numerically non-competitive. `outputs/caseA_H40_probe.json`,
     `scripts/06_caseA_H40_probe.py`.
   - **Tightened KKT-MILP** (`scripts/05_milp_tight_n2.py`): adds valid K1 lower
     bound `m≥.09276517`, valid incumbent upper bound `m≤.09325708`, all Stage-30
     KKT cuts, warm start for B1a from S20 translated/swapped to the case gauge,
     highspy threads=4. Runs for cases B1a/B2/B1b were **still running/incomplete
     at write time** (logs contain only `WARM CHECK`; no result). Corrected case A
     formulation is included but was not rerun. Therefore no n=2 global certificate.
6. **No certified-global TRMI counterexample inside `[u1,3/5]` at n=3/4.** Nothing
   new certified; p* and refined n=3 candidates, n=4 best `p2⊗p2` remain lab
   candidates only. Candidate local branches outside window: n=3 TRMI fails above
   .615472; n=2 strict-local branch fails above .659499; certified-global n=2
   crystals at s≥.70 fail. Any certified-global violation inside the window remains
   open; smallest test is n=3 p* global optimality or n=4.

## 1. Definitions (fixed)

`W_s=I+sA(C7)`, `W_s^{⊗n}(x,y)=s^{a(x,y)}` if every coordinate equal or adjacent
else 0, `a=#{i:x_i~y_i}`; `m_n(s)=min_{p∈Δ}p^TW_s^{⊗n}p`; `q=p_xp_yW/m`;
`Λ_n=E_q[a]/n`; `Δ_n=(H(p)+ln m_n)/n`; `I_q=2H(p)−H(q)=H(p)−H(Y|X)`;
`I_q/n=Λ_n ln s +(1/n)ln(1/m_n)`; `D_α=1/(α−1)ln(p^TW_{s^α}^{⊗n}p/m^α)`.
TRMI(1/8): `Δ_n ≥ I_q/(8n)`. RENYI(3/2): `8nΔ_n ≥ D_{3/2}`, where
`D_{3/2}=2ln(p^TW_{s^{3/2}}^{⊗n}p/m^{3/2})`; since `D_{3/2}≥D_1=I_q`, it implies
TRMI. Neither is proved.

## 2. Sharp boundaries and RENYI(3/2) calibration

### 2.1 Roots (numeric local branches; n=2 exact-rational KKT at endpoints)
| branch | quantity | root | rational bracket | evaluation |
|---|---|---:|---|---|
| n=2 S16 | TRMI β=1/8 | 0.659498565797 | [2060933/3125000, 65949857/10^8] | exact rational KKT + 70-digit Decimal |
| n=2 S16 | RENYI32 ratio=1 | 0.658651284049 | [8233141/12500000, 65865129/10^8] | exact rational KKT + 70-digit Decimal |
| n=3 supp87 | TRMI β=1/8 | 0.6154724588 | [12309449/20000000, 30773623/50000000] | float KKT at rational endpoints |
| n=3 supp87 | RENYI32 ratio=1 | 0.6150034981549 | [61500349/10^8, 1230007/2000000] | float KKT at rational endpoints |

n=3 branch values: at s=.60 β=.145288/RENYI=1.153203; .605 .139673/1.109181;
.61 .133315/1.059210; .615 .125807/1.000046; .616 .124067/.986312;
.618 .119914/.953482 (support87); .619 support57 β=.108337/RENYI=.861397;
.62 .108224/.860553; .625 .107541/.855405; .63 .106495/.847407; .64 .102130/.813356;
.65 .099701/.794376. (`outputs/n3_trmi_boundary.json`, `scripts/01`.)

### 2.2 RENYI(3/2) ratios `8nΔ/D_{3/2}`
| point | n | s | D_{3/2} | ratio | pass |
|---|---:|---:|---:|---:|---|
| p* | 3 | .60 | 3.387925 | 1.153203 | yes |
| refined supp105 | 3 | .56 | 3.287548 | 1.849799 | yes |
| refined supp99 | 3 | .57 | 3.335367 | 1.517992 | yes |
| refined supp90 | 3 | .58 | 3.367920 | 1.299531 | yes |
| refined supp87 | 3 | .59 | 3.377773 | 1.228310 | yes |
| n=2 S20 | 2 | .60 | 2.238236 | 1.297702 | yes |
| n=2 near u1 | 2 | .56 | 2.211683 | 1.560264 | yes |
| n=2 branch S16 | 2 | .65 | 2.261343 | 1.037910 | yes |
| n=2 branch S16 | 2 | .66 | 2.266145 | 0.993267 | **NO** |
| n=2 branch S14 | 2 | .67 | — | 0.752484 | **NO** |
| n=2 crystal (certified global) | 2 | .70 | 2.305318 | 0.490878 | **NO** |
| n=2 crystal | 2 | .75 | — | 0.492454 | **NO** |
| n=2 crystal | 2 | .80/.85/.90/.95 | — | .492481/.491213/.488867/.485627 | **NO** |
| n=3 local S62 | 3 | .60 | 3.337640 | 1.004390 | yes (min) |
| n=3 local S65 | 3 | .60 | 3.327172 | 1.081989 | yes |
| n=4 p2⊗p2 | 4 | .60 | 4.476471 | 1.297702 | yes |
| n=1 exact window | 1 | .56–.60 | — | 2.445–2.460 | yes |
| n=1 crystals | 1 | 1 | — | ~0 | **NO** |

All 40 rows are in `outputs/renyi32_calibration.json`; `scripts/02`.
Window minimum RENYI ratio is `1.004390` at exact strict-local KKT S62 (margin .00439);
among global-candidate points it is `1.153203` at p*. RENYI(3/2) is stronger than
TRMI and crosses earlier on both local branches (differences .000847 on n=2,
.000469 on n=3).

### 2.3 D_conv upper bound (proved convexity; see §0.4)
p*: `D_conv=3.391108`, ratio `1.152120`; n=2 s=.60: `2.238236`, `1.297702`;
S62: `3.340525`, `1.003522`; S65: `3.329729`, `1.081158`; crystals s=.70–.95:
`D_conv=2.305318…2.302627`, ratios `.490878….485627` (fail). `D_conv` is within
~0.1% of actual `D_{3/2}` at p*/S62, so this sufficient sublemma is nearly tight.

## 3. All-n proof attempts (PSD / Rényi / spectral) — all negative or open

1. **PSD of `W_{s^{3/2}}`.** On the window `s≤3/5`, `r=s^{3/2}≤.464758<u1`, so
   `W_r=I+rA(C7)` is positive definite (all eigenvalues `1+2r cos(2πk/7)>0`) and
   hence `W_r^{⊗n}≻0`. But RENYI(3/2) is an **upper** bound on
   `f(r)=p^TW_r^{⊗n}p=m·E_q[s^{a/2}]`:
   `D_{3/2}=2ln(f(r)/m^{3/2})≤8nΔ`. PSD gives only lower bounds:
   `f(r)≥λ_min(r)^n∑|p̂|²` (too small; at p* n=3 this lower bound is below the
   trivial scale) and spectral norm gives `f(r)≤(1+2r)^n||p||²≤(1+2r)^n m` (garbage
   upper: D bound ~7.5 vs 8nΔ=3.907 at p*, because `(1+2r)^3≈7.19`). No
   operator/Hölder interpolation between `f(1)=m` and `f(2)` improves this:
   log-convexity of `t↦p^TW_{s^t}^{⊗n}p` gives only `f(3/2)≤√(f(1)f(2))`, i.e.
   `D_{3/2}≤D_2`, and RENYI(2) already fails at S62 (`ratio .993988`).
2. **Jensen/Hölder on the overlap `a`.** `E_q[s^{a/2}]≥s^{nΛ/2}` gives back TRMI
   (not the stronger RENYI). Higher moments are unknown; the sharp convex-envelope
   bound `D_conv` above is the best upper bound obtainable from `(q_x,Λ,n,s)` and
   still needs a new lower bound on `H+ln m`.
3. **Shannon–Rényi-2 gap.** `nΔ=−ln q_x+G`, `G=H−H_2≥0`; TRMI requires
   `G≥I_q/8+ln q_x` (at p* G=.139673 vs required .071476; S62 .063919 vs .056355;
   crystal .050250 vs .196437 fail). RENYI(3/2) requires an even larger/graded gap;
   no proof from `K_T≥0`, spectral identities (w3), or log-Sobolev/HGR (MTP2 absent)
   was closed in this phase.
4. **No new sufficient inequality beyond RENYI(3/2)/D_conv was obtained.** S8
   (`8nΔ≥ln(1+χ²)`) fails at S62 per phase-2/3 record; RENYI(3/2) is the strongest
   surviving candidate tested (S62 margin .00439). Any all-n proof must exclude the
   outside-window crystals and be at least as tight as S62 on local KKT points.

## 4. Global classification / certification (task b)

* **K1 n=2:** reproduces Stage-30/w2 value `m_K1(.60)=0.092765173` (exact rational
  LDL^T certificate in w2; independent CLARABEL value `0.092765180` here in phase 2).
  Gap to S20 candidate `143104/1534511=0.093257070168` is `0.000491897` (0.527%).
  K1 n=2 is not exact; K2 dual record `≤0.093122280` leaves `.0001348`; no global
  certificate from this work.
* **Case A (corrected):** true case A reduces to H40 (`1/m2=1+1/m_H40`).
  DNN LB `0.101101859`; FISTA upper candidate `0.103866731` (support 18); threshold
  `m_H*=0.102848412`; numeric implied m2 `.094093542 > .093257070`. Not ruled out
  rigorously by DNN (gap .00175); no K1 H40 completed (a naive generic-index K1
  attempt failed and was replaced by the DNN/FISTA probe). Phase-2's "case A
  infeasible" is withdrawn as an over-restriction (singleton support only).
* **KKT-MILP n=2 s=3/5 (tightened):** valid K1 lower bound `m≥.09276517`, incumbent
  upper bound `m≤.09325708`, Stage-30 linear cuts, warm start B1a from S20 in the
  case gauge, highspy threads=4. B1a/B2/B1b runs were **incomplete at write time**
  (logs only `WARM CHECK`; processes were stopped by the harness restart). No result
  or global claim. The corrected case-A formulation is in the script but untested.
* **n=3/n=4:** no new global certificate. p* global optimality open; n=3 refined
  candidates at .56–.59 are float strict-local KKT; n=4 best `p2⊗p2` is a KKT product
  candidate with no global certificate. Hence no certified-global TRMI
  counterexample inside the window.

## 5. Missing lemma / status

**Missing all-n lemma (one of equivalent forms).**
TRMI(1/8): for all n≥1, s∈[u1,3/5], all global minimizers p,
`8H(p)+9ln m_n(s)−E_q[a]ln s ≥0`.
A stronger sufficient sublemma is RENYI(3/2): `8nΔ_n ≥ D_{3/2}`, or the explicit
convexity-relaxed version `8nΔ_n ≥ D_conv(q_x,Λ,n,s,m)`.
None is proved. A certified-global TRMI counterexample inside the window remains
open; smallest testable n is n=3 (p* global optimality) and n=4. Outside the window
the exact local boundaries are n=2 s≈.659499 (TRMI) / .658651 (RENYI32) and n=3
s≈.615472 (TRMI) / .615003 (RENYI32); certified-global n=2 crystals s≥.70 fail.

| Claim | Status | Evidence |
|---|---|---|
| RENYI(3/2) passes all tested window points incl new n=3 s=.56–.59; fails n=2 .66+, crystals, s=1 | exact/lab calibration | `outputs/renyi32_calibration.json` |
| Sharp local TRMI/RENYI roots and rational brackets n=2 S16 / n=3 supp87 | n=2 exact rational KKT + 70-digit Decimal; n=3 float KKT at rational endpoints | `outputs/exact_brackets.json`, `outputs/roots_sharpened.json` |
| D_conv convexity upper bound and sufficient sublemma `8nΔ≥D_conv` holds at p*/S62/S65/n2 .6, fails crystals | proved algebra + arithmetic | `outputs/renyi_convexity_bound.json` |
| PSD W_{s^{3/2}} true on window but insufficient for an upper bound | negative proof analysis | §3 |
| Case A H40: DNN LB `.101102`, FISTA UB `.103867`, threshold `.102848`; not ruled out rigorously; numeric caseA m2 `.094094` worse than S20 | numeric/lab; correction of phase2 | `outputs/caseA_H40_probe.json` |
| KKT-MILP tight B1a/B2/B1b incomplete; no global n=2 certificate | negative/incomplete | `outputs/milp_tight_0.6_*.log` |
| No certified-global counterexample inside window at n=3/n=4; p*, n=2 s<1, n=4 global OPEN | open | §4 |
| Θ(C7) corridor | unchanged; no finite/conditional Θ claim | — |

## 6. Artifacts / reproduction

Run from this member directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.
Only this member dir written; phases 0–3 read-only; no pycache; no EOH work.

* `scripts/01_n3_trmi_boundary.py` → `outputs/n3_trmi_boundary.json`, `.log` (n=3 continuation s=.60–.65)
* `scripts/02_renyi32_calibration.py` → `outputs/renyi32_calibration.json` (RENYI(3/2) over all points)
* `scripts/03_sharpen_roots.py` → `outputs/roots_sharpened.json` (numeric root bisection)
* `scripts/04_exact_brackets.py` → `outputs/exact_brackets.json` (70-digit Decimal rational brackets)
* `scripts/05_milp_tight_n2.py` → `outputs/milp_tight_0.6_{B1a,B2,B1b}.log` (incomplete; corrected case-A formulation included)
* `scripts/06_caseA_H40_probe.py` → `outputs/caseA_H40_probe.json` (H40 DNN LB + FISTA UB)
* `scripts/07_renyi_bound.py` → `outputs/renyi_convexity_bound.json` (D_conv)

**Read-only inputs:** Phase4 brief, PHASE2/PHASE3 syntheses, phase-0/1/2/3 member
outputs, Stage-30 report/receipts, w2 K1 rational certificate (`04_k1_n2_rational_cert.py`
/ README) for comparison, W6_C1 S62/S65 supports.

*No corridor move, no admission, no commit; EOH out of scope.*
