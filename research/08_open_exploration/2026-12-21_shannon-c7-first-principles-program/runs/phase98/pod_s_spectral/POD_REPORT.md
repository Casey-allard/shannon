# Pod S — POD_REPORT Phase 98

| Field | Value |
| --- | --- |
| Pod | `c7-pod-s` (lead + same five workers `c7-s-w1..w5`) |
| Tree / timeline | `tree-6be26c8968d658d3` / timeline solve-phase98 |
| Phase | 98 — independently search multi-coset/multi-column F2 maps and alternative A factors for recurrence rate lower than `.04507545880914533`; structured coset spectra where feasible; validate any candidate. **Recurrence-only, no Θ overclaim.** |
| Write scope | `runs/phase98/pod_s_spectral/` only |
| Corridor | **unchanged** `3.2588407547461085 ≤ Θ(C7) ≤ 3.3176672073940954`; no finite-only C7 claim |
| Status | Phase-98 complete: **no verified genuine recurrence rate below exact baseline**; target is rounded baseline (exact below rounded target only ~2e−18 roundoff, not a record); n21 ideal bound unachieved; n42 structured coset ideal-only requires p≥.55524; n63 lower-bound only unconfirmed; tested multi-coset/multi-column maps and alt-A spectra no effective lower. w5 final **pass:true,audit_complete:true**; all real outputs/docs present (w3 docs restored). |

## 1. Exact baseline and rounding clarification
Phase97 recurrence n21 active coordinate13: q0=.4664292012952373021808…,q1=.5797618105524004830741…,p*=.5260475418008435153238…; R21_0=.9468978101681192084840…; R21_t=.9463024739082153692898…; delta=.0005953362599038. Exact rate `(R21_0−delta p*)/21 = .045075458809145327895062104727267680710067109733613033441707377264347585586202270583169615853844357306182685634269722366292905221810393468296552495858949969400828732855400651272747372238901602923536829`. Given target `.04507545880914533` is rounded at17 digits; exact baseline is below rounded target by≈2.105e−18—float/rounding artifact, **not genuine new construction**. w3 float rate−target −6.94e−18; w4 independent rate .04507545880914502,p*.5260475418008435,H(p*)−p*=1.11e−16;n12 rate .046434984543479746>n21. Any genuine lower must be below exact baseline and beyond float error.

## 2. Alternative A full/structured coset spectra
**Small/full exact:** n3 min baseline .152490662953 rate .050830220984;n6 baseline .296847404341 rate .049474567391;n9 baseline .418965287217 rate .046551698580;n12 full min .5555363850365973 → ideal .04629469875 (w2 baseline-min .04659069);n15 unique baseline min .687484956051 rate .04583233;n18 unique baseline min .820148703660 rate .04556382;n24 new full nested exact spectrum min baseline1.0992368116128441 at(a0,b0),no lower coset across7^8,rate.0458015338. All>target.
**n21:** full7^7=823543 spectrum; only ±t* belowR0,Rmin .946302473908208 at t*=(0,0,3,0,0,6,0),code100989/17003;all other cosets loss,Rhigh_min1.00278387719;ideal rate `.045062022567057526`,effective baseline `.04507545880914502/33`.
**n42 (w2):** baseline R0=1.8934998254351374; exact structured global coset min Rmin=1.892904489177364 at syndrome(a=0,b=−t*); ideal rate `.045069154504222955`<target; effective at p* `.04507587262524264`>target by≈4.14e−7; requires effective low-coset probability p≥`.5552415911466334`>p*=.52604754. Other B cosets lower bound≥1.893200284;b=0 minR0;b=±t* all a∈F7^7 searched;`full_spectrum_proved:true` claimed w2. **Ideal-only threshold-unlocking candidate, not feasible recurrence improvement.** w5 says clarify certification.
**n63 bound-only:** Rmin lower bound R42min+R21min=2.839206963085572 →ideal .04506677719/effective .04507339347<target; actual n63 coset min/achievability uncomputed;not record.
**Other improved A n30,n33,n36,n39,n45,n48,n54,n57,n60:** baseline R0/n>target;required coset gains≈.000331(n42new) to .0174(n45new);known factor lower bounds>target;full spectra uncomputed.

## 3. Multi-coset/multi-column search
**w1 A=n21 over explicit B=n24new D22755,Z10.5094734:** pmax_all max.4968534945908336 atj13;best singlecol j13 Eff.946602015266923 rate.045076286441282046>target;rank1 dense/SA best same;rank1 pairs1656 exhaustive bestEff.9467461486600799 rate.04508314993619428 worse;random rank1/2/3/4/7 samples40 bestEff1.42808197/1.58065887/1.65674494/1.66184909/1.66350147 (bad mass.72–.90);allowed bad mass to beat single atp*=.005048862782165;penalty ratio93.873;max allowed bad mass ifa1 .00535986. General rank≥2 not completed.
**w3:** explicit B=n21 pmax.4968534945908336 best singlecoord10 c.946602015266923 rate.045076286441282046>target;random descent same. B=n30new D355543 pmax.5101904411334428 bestcoord22 c.9465940752990497 rate.0450759083475698>target. iid generalized H patterns: e0 tie baseline .04507545880914502;e0+2e1 .04683424311,e0+e1 .04559643018,e0+e1+e2 .04603189222,e0+2e1+3e2 .04784456743,e0+2e1+e2 .04703435023,e0+e1+2e2 .04703435023 all worse. Penalty bound need p1−132.618p2−208.414p3>p_req≈.52604754179. No map below baseline.
**w4:** independent fixed-point/rate audit matches;only n21 ideal below target;multi-col rank≥2/mixed towers not exhaustive;mixed towers of known factors cannot beat n21 lowest rate. **No verified lower.**

## 4. Audit/open
w5 final **pass:true,audit_complete:true**:exact baseline rounding target flagged;n21 ideal bound only;n42 ideal-only p≥.55524;n63 bound-only;w1/w2/w4 docs real;w3 outputs+docs real;no verified genuine lower recurrence rate;coverage partial;recurrence-only;no Θ overclaim;no finite-only Θ;corridor unchanged. **Limits:** general rank≥2 multi-column U not exhaustively searched;altA full spectra n30..n60 uncomputed;n42 structured proof not independently rederived by w5;n63 bound only.

**Open:** baseline exact n21 singlecol rate `.045075458809145327895…` holds;target rounded `.04507545880914533` no genuine listed improvement;ideal bound `.045062022567057526` unachieved. n42 ideal-only `.045069154504223` needs effective p≥.5552415911466;n63 lower-bound-only `.04507339347` unconfirmed;altA small spectra all>target;tested maps no better,general rank≥2 incomplete. Recurrence-only parameter, not Θ(C7) bound;no global/all-n/exact cert/no finite-only Θ;corridor unchanged.

Files: PHASE98_RESULTS.md,BLOCKER.md,LEDGER.md,ROSTER.json,POD_REPORT.md/json,README.md,lead/,w1_n21_multimap_rate/,w2_alt_A_cosets/,w3_rate_optimization/,w4_independent_rate_search/,w5_phase98_audit/.
