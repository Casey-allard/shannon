# PHASE13_VERIFICATION — Pod V independent audit (Phase 13 / goal round 12)

**Campaign:** `research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/`
**Phase:** 13 · **Pod:** `pod_v_verify` (lead `c7-pod-v`, same workers `c7-v-w1`…`c7-v-w5`, headcount 6)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-111` (`solve-p13-v`)
**Date:** 2026-12-21. All Phase-13 Pod V writes under `runs/phase13/pod_v_verify/`; earlier phases/other pods read-only; no git/installs/protected paths; no Pod V pycache; Python under `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

Companions: `CLAIM_LEDGER.json`, `CLAIM_LEDGER.md`, `POD_REPORT.json`, `POD_REPORT.md`, `ROSTER.json`.

---

## 0. Bottom line

**Does any complete proof of Shannon capacity of C7 exist in Phase-13 material? NO.** Certified corridor unchanged:
`3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.

- **m=4 α closures: five of six θ-tight quotient reps now EXACT by direct MILPs, independent of invalid α(C7⁴)=108:**
  - (1,1,2,3) deg80 **α=15** exact (w1 own MILP kOptimal76.76s nodes3505 witness15; Pod L w3 78.3s).
  - (0,1,2,3) deg80 **α=14** exact (w1 own kOptimal181.53s nodes8313; Pod L w3 128.27s).
  - (1,1,2,2) deg76 **α=14** exact (Pod L w3 kOptimal347.38s; w1 rebuilt graph/witness verified).
  - (1,1,1,3) deg78 **α=15** exact (Pod L w1 no16 MILP kInfeasible148.37s nodes5629 + verified15 witness).
  - (1,1,1,2) deg72 **α=15** exact (Pod L w1 no16 MILP kInfeasible244.89s nodes26301 + verified15 witness).
  - **(0,1,1,2) deg68 is the ONLY unresolved tight rep: OPEN 14≤α≤16** (w4 kTimeLimit300.3s incumbent14 valid lower only; deg68_feas_ge15 kTimeLimit181.2s no result; upper16 via authoritative α(C7⁴)≤112; θ floor ≤17; no15/16 witness, no upper≤15 cert).
  - Non-tight **α(0,1,1,3)=14** exact (w1 own kOptimal69.91s nodes3041; Pod L w4 120.3s); non-tight **α(0,0,1,2)=10** exact prior.
- **α(C7⁴)=108 is NOT exact; authority only 108≤α(C7⁴)≤112 (Lean upper114). Never used as upper; w3 phase12 exact15 via108 retracted; lift upper from112 is m≤16.** All closures above direct/no108.
- **m=5 screening negative, no θ-tightness proof:** 2801 lines, 121 bad, 2680 admissible, 14 signed-perm orbits sizes[40,80,80,80,120,120,160×4,240,320,480,480]. 2401 vertices, degrees188–242. Target θ(C7)^5/7=57.42037978586719. **12 of 14 Lovász θ-tight numerically** within LP tolerance (~1e-12 typical,maxdev1.5e-9): all except R00 (0,0,0,1,2) deg188 θ=36.517283269 (=θ³ numerically) and R05 (0,0,1,1,3) deg224 θ=54.996518237. θ values are **numerical LP, not exact certificates**; w5 independently re-solved 9/14, remaining5 w2-only; m5 Schrijver θ′ not obtained (open). **α only ILS lowers 28–38** (all14 conflict-free verified w2/w4): R00 28,R01 37,R02 37,R03 36,R04 38,R05 36,R06 37,R07 36,R08 38,R09 36,R10 36,R11 37,R12 37,R13 37; floorθ uppers R00 36,R05 54,other12 57; exact α OPEN all14; certified lower ratios max .7668 (R00), others .627–.662; far from1. No m5 α(Q_H²) computed; no α(C7⁵) upper used. **No theta-tightness candidate/proof; one-way if any tight and θ(Q_H)=θ^5/7 then Θ(C7)=θ(C7) only.**
- **m=6 / 2D structured:** general lift equality valid any H≤F7^m dim d, H∩Dm={0}: α^H(C7^{mn})=7^{dn}α(Q_H^n), Θ(C7)^m≥7^dΘ(Q_H); necessary target θ(Q_H)=θ^m/7^d. m6,d2 target θ^6/49=27.214530150240954. Only H3⊕H3 basis(1,2,3,0,0,0),(0,0,0,1,2,3) hits target: Q=Q3⊠Q3 2401 vertices |S|729 deg728, **α=21 exact carried (old Q_H²)**, ratio .7716 low. H2⊕H4 θ17.307<target. K49⊠C7² α/θ=10/11.0069=.9085 close1 but θ11.0069 far below required target27.2145 ⇒ cannot force equality; no promising2D quotient; θ-tightness open; no new α(Q_H²).
- **Invalid Pod L artifacts flagged/excluded:** lead first `outputs/alpha_1_1_1_3.json` reports `kOptimal` size343/bad_pairs13377 (=all edges) due duplicate sparse-entry error→0-row empty model; w1 initial `alpha_1113.json` kOptimal α=0 empty witness due `addVars` bounds[−1,0]; w2 phase13_summary flags both; corrected reruns used (w4 deg74 kOptimal14 120.3s; w1 no16 1113/1112; lead corrected deg78 kTimeLimit25.1s size14 valid only).
- **Carried:** α(Q_H²)=21 exact finite (four independent kInfeasible); θ(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below θ(Q); one-way implication only; **NO Θ(C7) bound/corridor movement.** α(Q_H²)≤θ²=299.548→299; target≥300 impossible if θ correct; product baseline196/225. Phase12 B&B reported global LB1/16 invalid true0; Phase11 rational lower m_rat=.0908519569864053 valid weak; n2 global OPEN; K1 gaps. True entropy gap/weak TRMI/collision/PZ open/unrefuted no proof/no certified counterexample; CE positivity refuted; Fourier-width refuted all n; Gibbs dual upper-bound wrong direction. H3 route dead/universal C open/Paley13 lower; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open. **NO complete proof.**

**Ledger: 36 entries, 0 solution claims** = 7 lead-curated + w2 7 + w3 5 + w4 11 + w5 6 (w1 audits in `P13-W1-REPRO`). Classes `VALID_FRAGMENT=25`, `OVERCLAIM=3`, `OPEN=4`, `PROVED_FRAGMENT=2`, `PRIOR_ART=2`. w2 final submission (7 candidates) arrived 17:14 and is integrated. Alpha(0112) post-audit in §5.

---

## 1. m=4 α closures — table

| rep H | deg | θ | θ-tight? | α exact/bounds | evidence |
| :--- | ---: | ---: | :--- | :--- | :--- |
| (0,0,1,2) | 62 | 11.006915699 | no | **α=10** | w4 kOptimal1.3s; w3 own rerun kOptimal10 |
| (0,1,1,2) | 68 | 17.307456172 | yes | **14≤α≤16 OPEN** | w4 incumbent14 kTimeLimit300.3s; vacuous floorθ θ≤17; upper16 via α(C7⁴)≤112; no15/16 witness |
| (0,1,1,3) | 74 | 16.576864043 | no | **α=14** | w1 own kOptimal69.91s nodes3041; w4 120.3s |
| (0,1,2,3) | 80 | 17.307456172 | yes | **α=14** | w1 own kOptimal181.53s nodes8313; w3 128.27s |
| (1,1,1,2) | 72 | 17.307456172 | yes | **α=15** | w1 no16 kInfeasible244.89s nodes26301 + verified15 witness |
| (1,1,1,3) | 78 | 17.307456172 | yes | **α=15** | w1 no16 kInfeasible148.37s nodes5629 + verified15 witness |
| (1,1,2,2) | 76 | 17.307456172 | yes | **α=14** | w3 kOptimal347.38s; w1 witness/graph verified |
| (1,1,2,3) | 80 | 17.307456172 | yes | **α=15** | w1 own kOptimal76.76s nodes3505; w3 78.3s |

No16-set found anywhere. No exact α for all five/six without108: only (0,1,1,2) remains open; other five tight exact. θ values numeric LP not exact certificates. Closures independent of α(C7⁴); non-tight exact via direct MILP.

---

## 2. m=5 / m=6 screening details

- Lines: 2801; bad121; admissible2680; signed perm order3840; 14 orbits. Q_H 2401 vertices; S=π(D5\{0}) distinct cosets; simple symmetric; degrees 188,206,218,224,226,230,234,236,238,240,242×4? (R01,R11,R12,R13 degree242; etc.).
- R00 non-tight θ=36.517283269184 (=θ³ numerically); R05 non-tight θ=54.996518237044. 12 tight at target57.42037978586719 within1e-8/1.5e-9. θ values numerical LP only; no θ′ m5 obtained; θ′-tight count OPEN.
- ILS independent sets all conflict-free verified: sizes R00 28,R01 37,R02 37,R03 36,R04 38,R05 36,R06 37,R07 36,R08 38,R09 36,R10 36,R11 37,R12 37,R13 37. Upper floorθ: R00 36,R05 54,others 57. Ratios certified lower R00 28/36.517=.7668; R04/R08 38/57.420=.6618; others .6269–.6618. Exact α open all14; no16/17 etc beyond floorθ.
- m6 H3⊕H3 target θ^6/49=27.214530150240954; Q=Q3⊠Q3 2401 vertices |S|729 degree728; α=21 exact (old Q_H² Phase9) ratio .7716 low. H2⊕H4 θ17.307<target; K49⊠C7² α=10,θ=11.0069 ratio .9085 close1 but θ far below target; no candidate can force equality. θ-tightness open; no new α(Q_H²).

---

## 3. Corrections / hygiene

1. α(C7⁴)=108 NOT exact; authority only108≤α≤112 (Lean114); w3 phase12 exact15 via108 RETRACTED; Phase13 direct closures replace; lift upper112 m≤16 only; no108 used anywhere.
2. Invalid Pod L artifacts: lead first kOptimal343 (duplicate sparse entries→0-row model); w1 initial kOptimal α0 (bounds[−1,0]); w2 flags both; corrected reruns used (lead corrected deg78 kTimeLimit25.1s size14 valid lower only).
3. w4 docstring “two theta-tight” naming: deg74 (0,1,1,3) θ16.576864 non-tight; deg68 (0,1,1,2) θ17.307456 tight. w5 Pod L README mislabels deg68 θ as17.180196 and deg74 θ as15.367025 (θ′ values); root/w2 use Lovász θ. θ values numeric LP not exact; w5 verified9/14 m5 theta LPs, remaining5 worker-only.
4. m5 θ′ not obtained; α exact open all14; no α(C7⁵) upper; no m5 lift upper used. m6 H3⊕H3 α21/θ27.21453=.7716 low; K49⊠C7² close ratio but θ far below target; no promising candidate; no θ-tightness proof.
5. Phase12 n2 B&B LB1/16 invalid true0; Phase11 rational lower m_rat=.0908519569864053 valid weak; n2 global OPEN; K1 gaps; no counterexample.
6. Carried α(Q_H²)=21 finite only (four independent kInfeasible); θ(Q)=5.216754752740535; theta-tightness OPEN; no all-n theta-rate family; no strict multiplicative upper below θ(Q); one-way implication only; NO Θ(C7) bound/corridor movement. H3 route dead; G_p p≥.1238182 proved rest open; Q~ remaining5 hard numeric; TRMI(1/8) refuted at u1; all-KKT/SOSC refuted interior; global-minimizer TRMI strictly (u1,.6] open.
7. Phase13 dirs Pod L/S/V; no Pod A/E/T phase13. Pod S root complete (PHASE13_RESULTS/BLOCKER/LEDGER/POD_REPORT/README/ROSTER); Pod L phase13 root docs absent at final poll (members only); w1/w3/w4/w5 submissions present; w2 submission absent at final ledger build (audits covered via w3/w4/w5/Pod L workers/interim messages; w2 interim verified line counts/theta constants/ILS witnesses). Binary hygiene flags: Pod S w3 wrote S4_R*.npz and ind_R*_ils.npy, w4 .npy; Pod L compiled maxclique/binary scratch; not used as proof; no Pod V pycache. NO complete proof; corridor unchanged.

---

## 4. Worker inventory (Phase 13)

| Worker | Deliverables | Key verdicts |
| :--- | :--- | :--- |
| **c7-v-w1** | 96 files README/submission/scripts/outputs; pre-postaudit manifest sha256 `fe203f5b…` 92 files; post-audit updated manifest sha256 `a05319b3…` 95 files; ALL_PHASE13_SELFTESTS_PASSED, PHASE13_CLAIM_AUDIT_COMPLETE, HASHES_AND_HYGIENE_OK | Own MILPs:1123 α15 kOptimal76.76s,0123 α14 kOptimal181.53s,0113 α14 kOptimal69.91s; no16 MILPs1113/1112 kInfeasible148.37/244.89s;0112 w4 kTimeLimit only; m5 negative screening; α(C7⁴)=108 not used |
| **c7-v-w3** | 5 candidates, README/submission/scripts/outputs | m4 exact closures (w3 kOptimal0123=14,1122=14,1123=15); no16 w1 for1112/1113;0112 open14–16; invalid artifacts flagged; m5 12/14 theta-tight numeric, alpha ILS, no proof; m6 screening negative |
| **c7-v-w4** | 11 candidates, README/submission/scripts/outputs | Pod S/Pod L audit: independently verified all14 m5 ILS witnesses conflict-free; theta numeric; alpha open; no θ-tightness; deg74 α14 kOptimal120.3s; deg68 kTimeLimit incumbent14 only; w2 invalid343/0 flagged |
| **c7-v-w5** | 6 candidates, README/submission/scripts/outputs | Independent m4 closures, invalid artifacts, m5 theta numeric/ILS, prior art/hygiene; no proof |
| **c7-v-w2** | submission absent at final build; scripts/outputs present | Interim audit: line/orbit counts, theta constants, all14 ILS witnesses, invalid Pod L343/0 artifacts, m4 exact values, no proof |

all five worker submissions integrated; w2 final7 candidates arrived17:14; w1 post-audit rerun and hash update integrated; w5 post-audit independent rerun integrated. No Pod V `__pycache__`/`.pyc` remained.


---

## 5. POST-AUDIT UPDATE — α(0,1,1,2) deg68 tightened from [14,16] to {14,15}

- **α(0,1,1,2)∈{14,15}; exact14 vs15 remains OPEN.** Lower14: verified w4/lead/w5 14-set (w5 independently re-verified pairwise independent on rebuilt graph). No verified15-set found for this rep.
- **Upper α≤15 accepted after independent verification of Pod L w1 `no16_0112`:** fixed-vertex0 feasibility MILP for rep [0,1,1,2], Q_H 343 vertices degree68, allowed=274 free non-neighbors of0, induced edges_in_allowed=8094, edge constraints x_u+x_w≤1, require sum_free≥15 (total≥16), objective0, 274 binary vars, 8095 rows. Pod L w1 receipt `outputs/no16_0112.json`, `infeas_0112.txt`: genuine HiGHS `HighsModelStatus.kInfeasible`, time148.9757s, nodes32594, `has_x=false`, primal0/dual0, solving report Status Infeasible (not timeout). Model logic valid: Q_H vertex-transitive Cayley; fix vertex0∈WLOG; remaining selected vertices must be non-neighbors of0 (allowed274); edges among allowed enforce independence; kInfeasible⇒no independent set≥16⇒α≤15. No α(C7⁴)=108 input.
- **Lead Pod V independent confirmation:** inspected script, rebuilt Q_H from scratch, own script `lead/scripts/audit_no16_0112.py`: degree68, total edges11662, allowed274, edges_in_allowed8094, rows8095=8094 edge+1 sum, cols274 binary, require_free_sum15, objective0; own HiGHS run **`kInfeasible`, time186.1649s, nodes32594, has_x=false, primal0** (`lead/outputs/audit_no16_0112.json/.log`). w1 structural audit independently matched degree68/allowed274/edges8094/status; w5 independently reran own MILP **kInfeasible time180.45s nodes32594 has_x=false**. w2 also accepts upper15.
- Therefore α(0112)∈{14,15}; not exact. Other five θ-tight m4 reps remain exact by direct certificates: (1,1,2,3)=15,(0,1,2,3)=14,(1,1,2,2)=14,(1,1,1,3)=15,(1,1,1,2)=15; non-tight (0,0,1,2)=10,(0,1,1,3)=14 exact. No16-set found for any of six tight reps. No θ-tightness/Θ(C7) proof or bound follows; corridor unchanged. w2 submission now present/integrated; ledger 36 entries. No Pod V pycache.
