# c7-v-w2 — Phase 5 audit of Pod E: TRMI(1/8) on stationary/KKT classes, RENYI(3/2)/endpoint-MGF, global status

**Worker:** c7-v-w2 (Pod V, lead c7-pod-v; task-77; tree-6be26c8968d658d3). **Scope:** only `runs/phase5/pod_v_verify/c7-v-w2/`; target read-only `runs/phase5/pod_e_entropy/`.
**Status:** FINAL. Root docs audited: PHASE5_BRIEF.md, PHASE5_RESULTS.md/json, LEDGER.md, BLOCKER.md, POD_REPORT.md/json, ROSTER.json (root README.md not present); worker READMEs/submissions w1–w5.

## Bottom line

- **No complete proof of TRMI(1/8)/RENIY(3/2) for all global minimizers; no strict Θ(C7) bound; corridor unchanged.** **No KKT falsifier found, but KKT class is NOT proved.**
- **NEW ALL-n THEOREM — stationary class solved (PROVED_FRAGMENT):** for `s∈(u1,1]`, `W_s` eigenvalues `1+2s cos(2πk/7)`; only zero on `[u1,1]` at `s=u1` (`k=3,4`, `1−s/u1`); hence `W_s` invertible and `W_s^{⊗n}p=m1` has the **unique** solution `p` uniform, `m=(1+2s)^n/7^n`. On it, for **all n**:
  `Δ_n=ln(1+2s)`, `q=q1^{⊗n}`, `I_q/n=I1(s)=ln(7/(1+2s))+(2s/(1+2s))ln s ≤ ln7`.
  `8Δ_n ≥ 8ln(1+2u1)=5.973186 > ln7 ≥ I_q/n` ⇒ **TRMI(1/8) proved on stationary class** (ratio `Δ/(Iq/n)` min .8394096 at u1, .8971767 at .6, 1.2966069 at 1; independent of n). **RENYI(3/2):** `D_{3/2}≤D∞=ln(7/(1+2s))≤lnθ=1.199262<5.973186≤8Δ` (ratio min 6.55574). **RENYI-LP:** `F_n≤1 ⇒ B_LP≤L_n=n ln(7/(1+2s))`, `8Δ≥L_n/n` iff `9ln(1+2s)≥ln7`, min at u1 4.774>0.
- **At s=u1 (PROVED classification, face TRMI OPEN):** `W=θ^{-1}J+R`, `R⪰0,R1=0`; `R_n:=W^{⊗n}−θ^{-n}J^{⊗n}⪰0`, `R_n1=0` (this is the PSD difference; cross terms are included, it is not `R^{⊗n}`) and has kernel dim `7^n−5^n+1`; stationary ⇒ `R_np=(m−θ^{-n})1`; pairing with 1 ⇒ `m=θ^{-n}`, `p∈ker R_n∩Δ=Argmin_n(u1)`. **All stationary points at u1 are global minimizers** (affine face dim `7^n−5^n` =2,24,218; root docs quote kernel dim 3,25,219 — minor wording slip). On face `Iq/n≤lnθ`, so TRMI follows from `Δ_n≥lnθ/8=.1499077359` (equiv `H(p)≥(9/8)n lnθ=1.34917n`) or collision `q_x≤θ^{-n/8}`. Known/sampled face points pass with big margins: n1 exact 7 vertices TRMI .30938; n2 p2 .206456; n3 p1⊗p2 .240263 (LP/mix samples min .206456/.284159–.309). **All-n face entropy/collision floor OPEN; samples not exhaustive.**
- **KKT class in window — OPEN (no falsifier, no proof):** `(Wp)_x=m` on supp, `≥m` off. Full-support KKT=stationary (solved). **n=1 exhaustive** all 127 supports × 11 rational s∈[.555,.6]: exactly 15 strict KKT each; **0 violations**; min TRMI `Δ/Iq=.29152725` at s=3/5 support {0,1,2,3,4,5}, `m=83/270` exact (my independent exact enumeration confirms 15 KKT, min .29152725078, min RENYI 2.31064518). n=2: w2 40/40/40/39/39 exact rational KKT at s=.56–.60, 0 violations, min TRMI .16360081 at .6; **S20 exact m=143104/1534511, off slack 51358/7672555** — I independently solved reduced 20×20 rational system and verified KKT/values. n=3: w2 7/11/12 exact rational KKT, 0 violations; p*/S62/S65 exact rational (w4). **S62 tightest: TRMI .1272978422 >1/8=.125 (margin +.00229784), RENYI(3/2) ratio 1.00438962 >1, LP margin .01176522; S65 .13718986; S62 is KKT only at s=.6** (off-slack negative at .56–.59). Any KKT-universal constant ≤.1272978422. n2/n3 scans/support-swaps are **NOT exhaustive** (248/70 local; 40/39/… starts); no KKT-universal proof. At s=1: 15 KKT,14 violate (outside window).
- **Non-stationary random p violate TRMI by large margins (lead clue confirmed)** — stationarity/KKT essential; not a counterexample to global/KKT statements.
- **Global status unchanged (PRIOR_ART/OPEN):** no new certified-global counterexample in window; only outside-window Stage-30 crystals s=.70–.95 & s=1. K1 n=2 exact rational lower `92765173/1e9=.092765173` vs candidate `.09325707` gap `.000491897` (0.52746%) unchanged; K1 n=3 incomplete; w4 tightened KKT-MILP n=2 s=.6 20s: B1a TimeLimit incumbent `.093257070168`, dual `.09276517`, gap `.0052747`; no certificate. RENIY(3/2)/RENIY-LP/endpoint-MGF reduction proved phase4 only as sufficient unproved all-n inequality; no new all-n progress beyond stationary class. Conditional Θ≤3.3093664483 remains conditional only.

## Receipts (this scope)

- `scripts/60_entropy_indep.py` + `outputs/60_entropy_calibration.txt`: independent entropy/TRMI/RENIY implementation (fixed D32 Z over allowed pairs); uniform n=1,2,3 s=u1,.56,.6,.7,1: `Δ/(Iq/n)` .839410/.846023/.897177/1.015176/1.296607; RENIY ratio 6.55574/6.61195/7.04706/8.04864/10.37286; matches w1/w2/w4 digits. Eigen check: at u1 W eig zeros2, R eig zeros3 PSD row sums0; s>.56 nonzero.
- `outputs/62_exact_kkt_n2_check.txt`: independent exact rational solve of S20 at s=3/5: m=143104/1534511 exact, on residual 0, off min slack 51358/7672555 exact, p>0; `nΔ/Iq=.1636008`, RENIY1.2977019 (matches w4).
- `outputs/63_kkt_n1_exact_audit.txt`: independent exhaustive n=1 exact KKT at s=3/5: 15 KKT, all pass, min TRMI .29152725078 (support size6, m=83/270), min RENIY 2.31064518 (matches w2/w3/w4).
- `scripts/65_build_submission_p5.py` → `submission.json` (7 entries, 8 doc issues); `scripts/03,04,poll` carried; `outputs/pod_e_poll.log`.

## Doc issues (minor; not overclaims)

1. Root docs/w1/w4 call `dim M_n=7^n−5^n+1` (3,25,219); that is kernel dim of R_n (includes constant direction). `M_n=ker R_n∩Δ` has affine dim `7^n−5^n` (2,24,218); n=1 face is 2D polytope with 7 vertices. Samples/unproved status unaffected.
2. w2 02_kkt_search `summary.min_TRMI_ratio_all_exact_KKT=.153319` excludes its own S62/S65 continuation rows; S62 `.1272978422` at s=.6 is the true minimum found (w2 README/root report it correctly).
3. w4 `kkt_search.json` first run crashed on numpy int64 JSON serialization; later fixed; log failure only.
4. w5 PTC harness PASS narrative partly stale about w3/w4 phase5 outputs; overlapping numbers consistent; PASS verifies listed rows, not all-n theorem.
5. Root README.md absent at snapshot; six root docs present incl POD_REPORT. No KKT-universal/all-n TRMI overclaim in final root docs; they explicitly say NOT REFUTED/NOT PROVED and face floor OPEN.

All runs pinned `CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error`.
