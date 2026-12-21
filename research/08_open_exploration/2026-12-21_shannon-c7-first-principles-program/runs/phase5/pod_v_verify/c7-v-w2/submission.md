# c7-v-w2 — Phase 5 submission: Pod E audit (TRMI stationary/KKT, RENYI(3/2)/endpoint-MGF, global status)

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-77; tree-6be26c8968d658d3). **Target (read-only):** `runs/phase5/pod_e_entropy/`. **Machine-readable:** `submission.json` (7 entries, 8 doc issues).

## 0. Explicit answer

**No complete proof of TRMI(1/8) / RENYI(3/2) for all global minimizers, no strict Θ(C7) bound; corridor unchanged.** A genuine **all-n theorem is proved for the stationary class**: for `s∈(u1,1]` the unique stationary point is uniform and TRMI(1/8), RENYI(3/2), RENYI-LP hold there for all n with huge margins. At `s=u1` all stationary points are exactly the global minimizers (face `ker R_n∩Δ`), known/sampled face points pass, but the all-n face entropy/collision floor is OPEN. **KKT class in the window: no falsifier found, but NOT proved**; n=1 is exhaustive exact, n=2/3 are searches, S62 exact ratio `.1272978422>1/8` is tightest. No new global certificate; K1 gap `.000491897` unchanged; endpoint-MGF/RENYI-LP all-n reduction remains unproved. No finite-only Θ claim; EOH out of scope.

## 1. Verdict ledger

| id | claim | verdict |
| :--- | :--- | :--- |
| P5-STATIONARY-CLASS-CLASSIFICATION | `W_s^{⊗n}p=m1`: unique uniform stationary for s∈(u1,1]; at u1 stationary=global minimizers | **PROVED_FRAGMENT** |
| P5-UNIFORM-TRMI-RENYI-PROVED | uniform stationary: TRMI/RENYI(3/2)/RENYI-LP all n | **PROVED_FRAGMENT** |
| P5-U1-FACE-OPEN | s=u1 face: reduction to entropy/collision floor; samples pass | **CONDITIONAL** (all-n floor open) |
| P5-KKT-CLASS-OPEN | boundary KKT: n=1 exhaustive pass; n=2/3 searches pass; S62 tight | **CONDITIONAL** (open; no falsifier, no proof) |
| P5-GLOBAL-CERT-AND-ENDPOINT | global/K1/KKT-MILP/endpoint-MGF status unchanged | **PRIOR_ART** (open) |
| P5-W5-CERTIFICATION-AUDIT | w5 PTC harness PASS | **VALID_FRAGMENT** |
| P5-FINAL-ROOT-DOCS-AUDIT | PHASE5_RESULTS, LEDGER, BLOCKER, POD_REPORT, ROSTER | **VALID_FRAGMENT** (honest; no overclaim) |

## 2. What I independently checked

- **Entropy module from scratch** (`scripts/60_entropy_indep.py`): W_s(x,y)=s^{a(x,y)} if all coords equal/adjacent else0; m=pᵀWp; Δ=(H+ln m)/n; I_q=nΛln s−ln m; D_{3/2}=2ln(Σpp s^{3a/2}/m^{3/2}) over allowed pairs. Uniform rows n=1,2,3 at s=u1,.56,.6,.7,1 match w1/w2/w4: TRMI ratio `Δ/(Iq/n)` = .839410/.846023/.897177/1.015176/1.296607 (threshold 1/8); RENYI ratio 6.55574/6.61195/7.04706/8.04864/10.37286 (>1). (My initial D32 had a bug summing disallowed zero-a pairs; fixed before use.)
- **Eigenvalues/R at u1:** W eig [0,0,.753×2,1.692×2,2.1099]; R=W−θ^{-1}J eig [0,0,0,.753×2,1.692×2], row sums0, PSD ⇒ kernel dim3; `R_n=W^{⊗n}−θ^{-n}J^{⊗n}⪰0`, `R_n1=0`, kernel dim `7^n−5^n+1` (=3,25,219 for n=1,2,3) — affine face dim one less (2,24,218; n1 2D polytope 7 vertices). Stationary ⇔ `m=θ^{-n}`, `p∈ker R_n∩Δ`=global minimizers ✓.
- **Independent exact n=1 KKT enumeration at s=3/5** (`outputs/63_kkt_n1_exact_audit.txt`): solved all 127 support systems over Q; exactly **15 KKT**, all TRMI/RENYI pass; min `Δ/Iq=.29152725078` at support {0,1,2,3,4,5}, m=83/270 exact, min RENYI 2.31064518 — matches w2/w3/w4.
- **Independent exact n=2 S20 solve at s=3/5** (`outputs/62_exact_kkt_n2_check.txt`): m=143104/1534511 exact, on-support residual exactly0, p>0, off min slack=51358/7672555 exact; TRMI `nΔ/Iq=.1636008`, RENYI 1.2977019 — matches w4. (First attempt mistakenly used Δ/Iq instead of nΔ/Iq; corrected: threshold is `nΔ/Iq≥1/8`.)
- w4 exact rational KKT rows n2 S20/n3 p*/S62/S65 verified by w4 with 70-digit decimals; I did not re-solve the 62/87-var n=3 systems but checked n1/n2 and cross-checked all reported ratios/status with w2/w3 READMEs. w2 exact rational multistart resolves 40/40/40/39/39 n2 and 7/11/12 n3 supports; S62/S65 continuation valid only at s=.6 (off slack +3.54e-5/+6.14e-5; negative at s<.6) and ratios .1272978422/.13718986.
- **S62 margin:** .1272978422−.125=.0022978422>0; RENYI 1.00438962>1; LP margin .01176522>0. TRMI(1/7) fails (as expected since .1273<.142857).

## 3. Root-doc audit (PHASE5_RESULTS, LEDGER, BLOCKER, POD_REPORT.md/json, ROSTER; README absent)

- **No overclaim:** root docs explicitly: stationary class solved all n (only stationary points); `s=u1` face entropy/collision floor OPEN; KKT class **NOT REFUTED and NOT PROVED**; n2/n3 searches not exhaustive; no new global certificate; no all-n TRMI/RENIY proof beyond stationary class; no finite-only Θ claim; EOH out of scope. KKT-universal constant capped by S62 .1272978422. Huge margins quoted for uniform stationary are correct.
- **Minor doc issues (not overclaims):**
  1. `dim M_n=7^n−5^n+1` (3,25,219) in root/w1/w4 is kernel dim of R_n; affine dim of M_n=ker R_n∩Δ is `7^n−5^n` (2,24,218). Samples/status unaffected.
  2. w2 `02_kkt_search` `summary.min_TRMI_ratio_all_exact_KKT=.153319` excludes its own S62/S65 continuation rows; true min S62 `.1272978422` is reported in w2 README/root docs. Fix summary field.
  3. w4 first `kkt_search.json` run crashed on numpy int64 JSON serialization; later fixed; failure only in log.
  4. w5 PTC harness narrative partly stale re w3/w4 outputs (not yet present when run); overlapping numbers consistent; PASS verifies listed rows, not all-n theorem.
  5. Non-stationary random p violate TRMI (motivation, not a global/KKT counterexample).

## 4. Deliverables / receipts

`README.md`; `submission.json`; `submission.md`; `scripts/60_entropy_indep.py`, `65_build_submission_p5.py`, carried `03/04/poll`; `outputs/60_entropy_calibration.txt`, `62_exact_kkt_n2_check.txt`, `63_kkt_n1_exact_audit.txt`, `pod_e_poll.log`. All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
