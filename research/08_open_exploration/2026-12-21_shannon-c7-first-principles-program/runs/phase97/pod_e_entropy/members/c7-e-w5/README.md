# c7-e-w5 — Phase 97 independent PTC audit — **PASS**

**Generated:** 2026-12-22T13:47:11Z. **Role:** p97-w5. **Pod:** pod_e_entropy.
**Write scope:** `runs/phase97/pod_e_entropy/members/c7-e-w5/` only.
**Pinned python:** `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.

## Bottom line

**PASS — 69/69 independent checks.** Independent F2+additive Pareto DP, exact Decimal270/230 replay, exact Q(u) algebra, and a full poll of w1/w2/w3 confirm the Phase97 extension and asymptotics. All 3233 new lengths n=303..9999 are strict records below both additive baselines. No lower multi-column/alternate-coset candidate was found by w1/w2 beyond the audited recurrence. Corridor unchanged; no global Theta(C7) claim; EOH out of scope.

| Script | Verdict | Checks |
|---|---|---|
| `01_recurrence_audit.py` | PASS | 16/16 |
| `02_extension_audit.py` (N=10000) | PASS | 6/6 |
| `03_peer_poll_audit.py` (w1) | PASS | 10/10 |
| `04_w1_recipe_audit.py` (3233 recipes) | PASS | 8/8 |
| `05_peer_w2w3_audit.py` | PASS | 23/23 |
| `06_exact_Qu_proof.py` | PASS | 6/6 |
| **Total** | **PASS** | **69/69** |

## 1. Recurrence and Phase96 closure audit (01, 02)

Independent re-derivation from pinned factors (D tables rebuilt; n3..n21 counts 3,11,47,153,563,2069,7721; n24 23163, n27 97243, n30 355543):
* exact atom R/pmax match the brief; exact `Z_A(s)` constancy over ALL syndromes by integer DP in `u^3=2u^2+u-1` (n12: 2401/2401, n21: 823543/823543 equal, max coeff 61048 / 811626536);
* exact q vectors: `A=n21` delta = 0.000595336259903839194249886735766955966240627310…, max q_t = 0.57976181055240048… at k=13; `A=n12` delta = 0.003551895255437099902947135861650026429986359183…, k=10;
* exact fixed point `H_A(p)=max(p,max_k[(1-p)q0[k]+p qt[k]])`: `p*=max_k q0[k]/(1-qt[k]+q0[k]) = 0.5260475418008435153238273859896598040768669968576…`;
* independent Pareto DP reproduces w1 Phase96 `05_nested_closure` all 100 best R (max |dR| = 8.88e-14) and exact Decimal270 replay matches all 84 w1 exact entries (first 100 digits identical, 0 mismatches);
* independent replay matches the Phase96 w5-audited Decimal230 nested values (n45,54,57,60,63,69,72) to ≥228 digits.

**Finding:** w1's 05/03 exact strings carry only ~115–120 accurate tail digits (w1 uses 120-digit Phase95 tokens); the leading digits used for strict comparisons are exact, and independent Decimal230/270 values are provided here. n66's best record is the recursive Phase96 record (f2 n21 on the nested n45), R = 2.992425431624652987396…, D = 1,307,433,836,355 (distinct from the one-step w1 candidate 2.99257709313265…, D = 1,330,745,272,539).

## 2. Extension beyond 300 (02, 04)

* Independent DP to N=10000 (multiples of 3 up to 9999): frontier sizes max 13 under w1's pruning tolerance eps=1e-13 (exactly reproducing w1's frontier sizes all 3333; =1 for every n≥282); eps=1e-14 keeps near-duplicate fixed-point states (max 14, tail >1). Frontier size is tolerance-dependent, best records are not.
* Reproduces w1 and w2 float rows for all 3333 n: max |dR| = 3.638e-12, max |dpmax| = 1.11e-16 (different float atom tokens explain the 1e-12 drift).
* **3233/3233 lengths n=303..9999 are strict new records below BOTH additive baselines** (additive closure of all Phase96 best records n≤300, and base-atom additive DP). Min absolute delta = **8.3297358687e-5 at n=321**; max = **0.0109816401355 at n=9903**; min relative gain 3.63e-6 at n=573. (Both w1/w2 rows show the min at n321; the pod-lead summary's “min .000238833 at n303” is incorrect.)
* All 3233 w1 recipes independently parsed and evaluated with exact Decimal state: lengths sum to n; rank = n/3 for every record; R reproduces w1's string to rel 1.5e-117 (w1 token precision); pmax reproduces to 4e-210 rel.
* **Hitting proof (structural chain):** atoms n3..n21 hitting (Phase95/96 direct audits); blockdiag (`add`) of hitting kernels is hitting; `K_new=[[U,K_A],[K_B,0]]` is hitting for every U (nonzero y-block or x-block); rank adds; `D_new = cnt_B[j]_-1 |C_A(-t)| + cnt_B[j]_0 |C_A(0)| + cnt_B[j]_+1 |C_A(t)|`. Under the canonical smallest-index pmax-coordinate convention the D recursion matches all 30 w1 milestone `D_size` ≤4500 and every independent DP D for n≤6056; the 5 large w1 milestones (6000,7500,9000,9996,9999) differ only at fixed-point saturation. D is coordinate-choice dependent in general (any pmax-attaining coordinate may be used as the F2 mixing coordinate; kernel symmetries create multiple such coordinates); rank/R/pmax are invariant. E.g. n9 coords 4/5 tie exactly in Q(u) with counts [19,9,19] vs [18,11,18] → valid records with n30 D=355135 vs 355543, n51 D=2695255631 vs 2698013711, n72 ....
* w1 recipes are never worse than my float-DP trees. For all **462 residue-12 lengths** (`n ≡ 12 mod 21`, 306..9987) w1's recipe (a final F2[n12,k=10] on the n−12 state) is genuinely lower by 3.45e-16..3.90e-16; independent recipe evaluation confirms these are valid better records.
* w2 exact records equal w1's audited recipes for 3112 lengths; for **121 residue-12 lengths 306..2826** w2 equals the higher DP-tree value (still a valid record, ≤3.9e-16 above w1; none below w1). w2's D_size table follows a different coordinate/accounting convention from the audited recursive D for 3210/3233 records (from n=369; e.g. n399 w2 5339160479… vs audited 5336559793…, both 74 digits); R/pmax/rank agree. See §4.

Sample exact records (all rank = n/3; R from independent exact state, w1 recipe evaluation; D under canonical smallest-index pmax-coordinate convention):

| n | rank | R_phi (prefix) | D digits |
|---|---|---|---|
| 303 | 101 | `13.671244121418216718163855128708935267465659169301096602917495228824958157028990758366160` | 56 |
| 306 | 102 | `13.809737481384316419623009341344459314358395612119564915145309728577129446408256529129497` | 57 |
| 309 | 103 | `13.939699480057851850435243140252454208743212118189363979306743305816562677781813624024387` | 58 |
| 321 | 107 | `14.491318482563229757178203168082062839607333892779114818455978875980149617766363083128049` | 60 |
| 600 | 200 | `27.061922371273042777978509229716340933579453833948351858383776446713122785254151053085437` | 111 |
| 3000 | 1000 | `135.23518647432916016183065049196968799876261796602451760800353223559413833344286561240776` | 555 |
| 9999 | 3333 | `450.72695803463618024887140836961765020432956133728620896542945104744429943196379397907967` | 1849 |

(n303 = f2[n21]^14(n9); n306 = f2[n21](f2[n12](f2[n21]^12(n21))); n321 = add(n9, n312); n9999 = f2[n21]^476(n3).) Full tables: `outputs/ptc_phase97_extension_audit.json`, `outputs/ptc_phase97_w1_recipe_audit.json`.

## 3. Fixed point / asymptotics (01, 06, 02, 05)

* **Exact Q(u) proof:** the fixed-point candidates p*_21 (k*=13) and p*_12 (k*=10) are EXACTLY equal as elements of Q(u): cross-multiplied triple difference = (0,0,0), with Z constant exactly on cosets 0,±t. Exact value:
  `p* = 0.52604754180084351532382738598965980407686699685761751725992…` (shared by A=n21 and A=n12).
* Exact contraction slopes: `lambda21 = qt13-q013 = 0.1133326092571631808933715542830648465948421588559…`; `lambda12 = 0.1371721198339502951693860670703722651816765443587…`.
* Exact rates at p*: `gamma21 = (R21(0)-delta21 p*)/21 = 0.0450754588091453278950621047272676807100671097336…`; `gamma12 = 0.0464349845434798700080441366510306147906549274857…`. All atom rates > gamma21 (best atom n21 = 0.045090371912767581…); gamma12 > gamma21.
* **Invariants (verified over every DP frontier state):** R ≥ gamma21·n and p ≤ p*; H_A maps [0,p*] into [0,p*]; every operation has marginal rate ≥ gamma21, so `inf_n R(n)/n = gamma21`, approached along the eventually-period-21 tower (repeated F2[n21,k=13] at p*). Finite minimum at n=9996: R/n = 0.045075492100159116564… (gap 3.329101e-8), R(9996)=450.5746190331905… (exact; w1/w3 float row 450.57461903318944).
* **Tail recurrence:** R(n) − (R(n−21) + c21) = 0 with c21 = gamma21·21 = 0.946584634992051885796304… within 4.3e-17 for all n=303..9999; i.e. after the resolved early tower the best records continue by one F2[n21,k=13] step per 21 length. No limit cycle other than the fixed point; p(n) reaches p* to double precision from n≈600 onward.
* Residue constants L_r = lim (R(n)−gamma21·n) independently recomputed: {"0": "0.00033277697383153558546201026810933517", "3": "0.01744540199204662614542320166811078436", "6": "0.02209620482757950399375131940778875222", "9": "0.01338010224718237137803640049979133590", "12": "0.01664708578584643059997023931086227115", "15": "0.01138270803194553257012507796255261416", "18": "0.00881004689317647664433631016664586856"}; match w2/w3 within 1e-10.
* Alternate cosets (w1 table, cross-checked w3 independent full-coset scan): only c=±1 is below R_A(0) (n21: 0.9463024739 < 0.9468978102; n12: 0.5555363850 < 0.5590882803); c=±2,±3 have higher R and higher fixed-point rate; multi-column/rank≥2 on original-eight excluded by Phase96 bounds; nested rank1/rank2 searches (w1/w2) find no lower candidate. No improvement beyond the single-column F2+additive closure.

## 4. Peer poll (03, 05)

* **w1:** float extension matches independent all 3333 n; 3233/3233 strict; baseline tables reproduced; p*/rho match; recipes independently verified (04). Frontier claim reproduced under its eps=1e-13; 237/3333 top-root labels differ only at float near-ties (≤4e-16) where w1's recipe is independently confirmed valid.
* **w2:** extension float matches (max dR 3.64e-12); asymptotics p*, lambda21, gamma21, gamma12, residue gaps, min R/n match independent; tolerance eps=0 vs 1e-13 changes no best R up to N=3000; alternate coset scalar table matches w1; exact records valid, 121 lengths above w1's lower recipe as noted.
* **w3:** verdicts: 01 theory PASS 34/34, 02 exact records PASS 318/318, 03 propagation PASS 4/4, 04 asymptotics PASS 44/44, 05 validate extension FAIL 9/10. The single 05 failure (`w1_all_D`) is **bookkeeping, not math**: D is not unique when several pmax-attaining coordinates tie. We proved exactly in Q(u) that n9 coordinates 4 and 5 tie with counts [19,9,19] vs [18,11,18], giving two valid records with identical R/pmax/rank and D(n30)=355135 vs 355543 (and descendants n51 2695255631 vs 2698013711, n72, ...). More generally any pmax-attaining coordinate may be used as the F2 mixing coordinate, and the D accounting differs across peers (w3 also finds w2's convention not reproducible: 2297 bad; w1 vs w2 3210/3233 from n=369). This does not affect R/pmax/rank or the strict-lower records; the audited recursive D is the one independently confirmed by 04 recipe evaluation (30/35 w1 milestones ≤4500; all independent DP D n≤6056). w3's theory/extension/asymptotic numbers independently match; its w5 crosscheck diff 3.896587e-16 is exactly the residue-12 lower-recipe effect.

**No failure of any substantive claim; corrections are minor:** (i) min delta at n321 not n303; (ii) w2's 121 residue-12 records are not the lowest known; (iii) w1 exact tails ~115 digits; (iv) w3 05 FAIL is a tie-convention artifact.

## 5. Files

- `scripts/`: `01_recurrence_audit.py`, `02_extension_audit.py`, `03_peer_poll_audit.py`, `04_w1_recipe_audit.py`, `05_peer_w2w3_audit.py`, `06_exact_Qu_proof.py`, `07_final_docs.py`, plus own audit libraries `audit_lib.py`, `dec_fast.py`, `p95_lib.py`, `p96_lib.py`, `p96_nodes.py`.
- `outputs/`: `ptc_phase97_recurrence_audit.json`, `ptc_phase97_extension_audit.json`, `ptc_phase97_peer_poll_audit.json`, `ptc_phase97_w1_recipe_audit.json`, `ptc_phase97_peer_w2w3_audit.json`, `ptc_phase97_exact_Qu_proof.json`, `ptc_phase97_final_summary.json`, `ptc_phase97_coset_cache.json` + logs `01..06_*.log`.
- `submission.json`, `submission.md`, `README.md`.
