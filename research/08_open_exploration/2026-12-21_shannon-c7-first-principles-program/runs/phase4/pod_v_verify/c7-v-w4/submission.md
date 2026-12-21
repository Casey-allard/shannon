# c7-v-w4 — Phase-4 independent audit: Pod E TRMI/RENYI, Pod S absence, new spectral-point claims

**Auditor:** `c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-71`
**Window:** 2026-12-21 14:31–14:49 EST. Write scope: `runs/phase4/pod_v_verify/c7-v-w4/` only.
Companion: [`submission.json`](submission.json) — 17 candidates (`E4-01..E4-10`, `S4-01`, `T4-01`, `A4-01..A4-04`, `ALL4-01`).

## 0. FINAL ANSWER — any complete proof exists?

**NO.** No all-`n` proof of TRMI(1/8) or RENYI(3/2) exists in the audited phase-4
material; no certified-GLOBAL counterexample inside `[u1,3/5]`; no new global
certificate; no new admissible spectral point `H(T)<theta`; no `Q(T)=3` witness or
certified `Q~(T)<theta`; no multiplicative upper bound below `theta(Q_H)`.
Corridor unchanged: `3.2588407547461085 < Theta(C7) <= theta(C7)=3.3176672073940954`.
EOH not revived; weighted-C5 NOT A PROOF ROUTE not revived; no finite-only Theta overclaim.

**New proved phase-4 fragment (conditional):**
- **All-`n` endpoint-MGF reduction of RENYI(3/2)** (w1/w4): for `a∈{1..n}`,
  convexity of `a→s^{a/2}` gives `M=E_q[s^{a/2}] <= U=q0+A s^{1/2}+B s^{n/2}`,
  `A=[n(1−q0)−mu]/(n−1)`, `B=[mu−(1−q0)]/(n−1)`, `q0=q_x`, `mu=nΛ`, `A,B≥0`
  (n=1: `U=q0+(1−q0)s^{1/2}`). Since `E_t=mM`, `D_{3/2}=2 ln(mM)−1.5 ln m`, so
  **RENYI(3/2) follows from `D_conv:=2 ln U − ln m <= 8nΔ`**, equivalently the
  entropy lower bound `H(p)≥(1/4)ln U−(9/8)ln m`. I independently derived the chord
  bound and recomputed `U,D_conv,ratio` at exact points; matches w4.

**Key statuses:**
- **RENYI(3/2):** survives the stated window: window min ratio `1.1532028558` at p*;
  exact S62 `1.0043896190` and S65 `1.0819886889` (>1); outside-window certified
  crystals s=.70/.75/.80 fail `.490878/.492454/.492481`. Phase-4 boundary: n=2
  RENYI32 root `0.658651284049103` is slightly BELOW TRMI(1/8) root `0.6594985657972381`;
  n=3 p*-branch RENYI32 crosses near `~.6151`, slightly below TRMI root `~.61547246`.
  Thus RENYI(3/2) is strictly stronger than TRMI and fails on narrow outside-window
  intervals where TRMI holds; no in-window counterexample. **UNPROVED all-n.**
- **Endpoint-MGF tests:** n1 ratio 2.460489; n2 .6 1.297702; p* 1.152120401;
  S62 1.0035219676 (margin tiny); S65 1.081157795; fails crystals n2 s=.70/.75/.80
  and n3 s≥.62. Remaining entropy bound unproved.
- **PSD `W_{s^{3/2}}`:** `t=s^{3/2}∈[.4134,.4648]<u1=.554958`, so `W_t` and
  `W_t^{⊗n}` PSD (min eig at s=.6: .1625 n1, .0264 n2, .0043 n3). PSD+operator-norm
  bound too weak: p* bound .07135 vs actual `E_t=.02609` (factor 2.73); S62 .04221
  vs .02585 (factor 1.63). Valid negative diagnostic.
- **Global certification:** no completion. K1 n=2 exact rational lower bound
  `m_K1>=92765173/1e9=.092765173` (gap `.000491897`, 0.527% to candidate
  `143104/1534511`) unchanged; dedup CLARABEL n=2 values `.09108036/.09195462/.09276516`
  (`optimal_inaccurate`). K1 n=3 incomplete. KKT-MILP n=2 s=.6 all four cases
  time out 30s, no dual bounds. K1 H40 attempt crashed `KeyError (0,0)`. H40 case-A
  DNN `.10110185` vs `m_H` needed `.10284841`; case A not ruled out below candidate.
  p*, n2 s<1, n3, n4 remain OPEN.
- **Local scans:** no local RENYI/TRMI violation in window; n=1 15 KKT pass;
  n=2/n=3 random local KKT pass; S62 closest (`1.004390`). Local KKT ≠ global.
- **Boundary brackets:** n2 TRMI root `.6594985657972381` bracket
  `[2060933/3125000,65949857/100000000]`; n2 RENYI32 root `.658651284049103` bracket
  `[8233141/12500000,65865129/100000000]`; n3 p* support-87 TRMI root `.61547246`
  (bracket width 1e-7), RENYI32 near `.6151`. Interior branches are strict-local KKT,
  not global. Certified-global failures only n2 S13 s=.70–.95 and s=1 crystals.
- **Pod S absent:** `runs/phase4/pod_s_spectral/` does not exist in phase4. No phase-4
  Pod S closure/new-spectral/F2/H3 claim to audit. Pod T reports no new admissible
  spectral point (`H<theta`), Rényi flattening α=2,3,5,∞ fail M1 on restriction
  counterexample, F2 analytic rank fails M3, Koszul-ratio fails M2; E77_9 `Q(T)≥4`
  accepted exact (E77_20 Krawczyk64 pass pending at root cutoff; w1 later accepted
  E77_8/E77_30). No `Q(T)=3`, no certified `Q~(T)<theta`, no new `H`.
- **Pod A:** no upper bound `<theta(Q_H)`. Box secant `r_+∈[3,5]`, rank-5 strict fit
  max nonedge dot `−.05910` → `Phi_box=6>theta`; r=3,4 no strict fit (best +.217,
  +.00225); even r=4 would be **finite-level only** (`1+r_+` not submultiplicative).
  Haemers natural `I+cA` min ranks over F2/F3/F5/F7/F11/F13/F17: 49,30,43,35,43,37,43;
  random symmetric ≥46; circulant full rank49; no fitting rank≤5. θ/θ′ SDP equal
  θ≈5.216754757; complement θ 9.3928; fractional clique cover 6.125. G_p best
  feasible upper 6.3984018114 > θ; d1 7.0684, d2 6.5659, d3 6.3984; no below θ.
  F2 group-circulant probe k=2 feasible (allowed_orbits [8,13], reported rank1,
  eq_rank26) is diagnostic only, not a valid `<theta` bound; no strict bound claimed.
- **Pod E root completeness defect at cutoff:** at 14:49:04 EST
  `runs/phase4/pod_e_entropy/` root had only `PHASE4_BRIEF.md`; no
  `PHASE4_RESULTS.md/json`, `BLOCKER.md`, `LEDGER.md`, `ROSTER.json` yet. Worker
  READMEs w1,w2 and outputs w1–w5 present; w5 harness script present. Root synthesis
  absent at audit cutoff (may be finalized later; not audited). No root overclaim.
- **Compliance:** EOH out of scope not revived; weighted-C5 not revived; conditional
  Theta values only: TRMI(1/8) 3.3093664483, TRMI(1/7) 3.3078383416, EOH 3.3165633946.

## 1. Independent receipts (my scripts; `outputs/`)

| check | result | artifact |
|---|---|---|
| Exact TRMI/EOH ratios at phase0 points | PASS: n1 `.310747/.689267`; n2 `.1636008/.468871`; p* `.1452883/.452159`; S13 crystals fail both | `outputs/verify_entropy_points.out`, `verify_crystal_s13.out` |
| Conditional bounds (conditional only) | PASS arithmetic: `3.3093664483149583` (TRMI1/8), `3.30783834159953` (TRMI1/7), `3.3165633946162583` (EOH) | `outputs/verify_conditional_improved.out` |
| RENYI(3/2) ratios `8nΔ/D_{3/2}` | PASS: n1 s=.6 `2.460489247795`; n2 s=.6 `1.297701934782`; n3 p* `1.153202855765`; S13 s=.7/.75/.8 fail `.4908780269/.4924544505/.4924811252`; matches w4 | `outputs/audit_renyi32.out` |
| Endpoint-MGF reduction `U`, `D_conv=2lnU−lnm`, ratio | PASS: n1 `U=.948166592735`, ratio `2.4604892478`; n2 s=.6 `U=.935120545726`, Dconv `2.23823573965`, ratio `1.297701934782`; p* `U=.919007867403`, Dconv `3.391108135775`, ratio `1.1521204023`; crystals fail; Dconv≤8nΔ true window, false crystals; matches w4 | `outputs/audit_endpoint_mgf.out` |

## 2. Verdict table

VF = valid/proved fragment; C = conditional; R = refuted; O = overclaim; P = prior-art/compliance; OPEN.

| id | object | verdict |
|---|---|---|
| E4-01 | RENYI(3/2) all-n status; window pass; outside-window roots | **CONDITIONAL / UNPROVED** (survives window; fails slightly before TRMI outside) |
| E4-02 | endpoint-MGF all-n sufficient reduction | **VALID PROVED FRAGMENT** (conditional; remaining entropy bound unproved) |
| E4-03 | PSD `W_{s^{3/2}}`; operator norm bound | **VALID PROVED DIAGNOSTIC / insufficient** |
| E4-04 | variance/LP refinement `V*` | **CONDITIONAL / numeric sublemma** |
| E4-05 | local KKT/SOSC scans RENYI/TRMI | **VALID FINITE LAB / negative search** |
| E4-06 | global certification: K1 n2 rational, n3/KKT-MILP/H40 | **VALID NEGATIVE global status; no global cert** |
| E4-07 | boundary exact brackets/roots | **VALID FINITE/EXACT; interior strict-local only** |
| E4-08 | negative proof-route diagnostics | **VALID NEGATIVE / no all-n proof** |
| E4-09 | Pod E overall; root synthesis absent at cutoff | **PRIOR_ART / OPEN** (honest no proof; doc completeness defect noted) |
| E4-10 | EOH/weighted-C5 compliance | **COMPLIANCE confirmed** |
| S4-01 | Pod S phase4 directory absent | **PRIOR_ART / ABSENT** (no closure/F2/H3 phase4 claim) |
| T4-01 | Pod T no new spectral point `H<theta`; Rényi flattening fails M1; E77_9 Q≥4 | **VALID NEGATIVE / no finite-only overclaim** |
| A4-01 | Pod A box secant/Haemers/theta variants; no upper `<theta` | **VALID NEGATIVE / CONDITIONAL** |
| A4-02 | Pod A G_p, F2 circulant probe | **VALID NEGATIVE** (no G_p below θ; F2 probe diagnostic only) |
| A4-03 | Pod A Fourier G_p/subadditivity law checks | **VALID NEGATIVE / law check** |
| A4-04 | spectral-point laws/calibration C5/G27/C7 | **VALID LAW/CALIBRATION AUDIT** |
| ALL4-01 | FINAL: no complete proof | **OPEN / EXPLICIT NO COMPLETE PROOF** |

## 3. Audit details / overclaim checks

1. **RENYI(3/2) calibration.** Exact ratio at p* is 1.1532028558; S62 1.0043896190
   (smallest); S65 1.0819886889. Crystal failures `.490878/.492454/.492481` match my
   independent computation. Phase-4 sharpening: n=2 RENYI root `.658651284049`
   vs TRMI `.659498565797`; n=3 RENYI near `.6151` vs TRMI `.61547246`. Since RENYI
   is strictly stronger than TRMI, these outside-window failures are expected and do
   not refute RENYI on `[u1,3/5]`; they do restrict its validity domain. Window
   `[u1,.6]` remains fully passing (n=1,n=2,n=3 p* and refined s=.56–.60).
2. **Endpoint-MGF proof.** Convexity of `a→s^{a/2}` for s<1 gives chord bound for
   a∈{1..n}; `q0=Pr(a=0)`, `μ=E[a]`, `A,B≥0`; `U` is an upper bound on `M`.
   `D_conv=2lnU−lnm≤D_{3/2}`, so `8nΔ≥D_conv` implies RENYI(3/2) and TRMI.
   At S62 `M_b≤T` has ratio .99413 (margin .005315), extremely narrow; n2 crystal
   fails. Endpoint entropy lower bound unproved; no claim of proof in w1/w4.
3. **Global status unchanged.** K1 n=2 rational lower bound exact `.092765173`,
   gap `.000491897`; all n=2 KKT-MILP cases timeout (no dual bound), K1 n=3 incomplete,
   H40 K1 crashed, H40 case A DNN `.10110185` vs needed `.10284841` → cannot rule out
   case A below candidate. No global equivalence/classification completed.
4. **Local scans.** No in-window local violation for RENYI(3/2) or TRMI(1/8);
   S62 1.004390 is closest RENYI; S62 TRMI .12729784. Local points are not global.
5. **Pod T spectral-point laws.** No new admissible `H` with `H(T)<theta`; Rényi
   flattening entropies fail M1 (H(T)<H(X) on explicit restriction); F2 analytic rank
   fails M3; Koszul-ratio fails M2. `Q(T)≥4` seals at 4>theta are not new spectral
   points and not Theta upper bounds. E77_9 accepted exact Krawczyk64; E77_20 pending
   at root cutoff (w1 later audits E77_8/E77_30 accepted). No finite-only Theta claim.
6. **Pod A upper bounds.** Box secant finite-level only; `1+r_+` explicitly not
   submultiplicative. Rank-5 strict fit gives `Phi_box=6>theta`; rank4 not found
   (best +.00225). Haemers fields no rank≤5; θ/θ′ equal θ; G_p best feasible
   6.3984>θ; no below θ. F2 circulant k=2 feasible diagnostic (allowed_orbits [8,13],
   reported trivial1/rank1/eq_rank26) must not be cited as a `<theta` bound; no Pod A
   claim of such; interpretation should be clarified if ever used.
7. **Pod S absent.** No `runs/phase4/pod_s_spectral/`; no closure/F2/H3 phase4
   material. Phase2/3 closure status unchanged; no phase4 claim to audit.
8. **Pod E root completeness.** At 14:49:04 root only `PHASE4_BRIEF.md`; worker docs
   present. No root `PHASE4_RESULTS/BLOCKER/LEDGER/ROSTER` at cutoff → not audited;
   record as completeness defect only, not an overclaim.
9. **Compliance.** EOH out of scope; weighted-C5 still not a proof route; no finite-only
   Theta overclaim found. Corridor `3.2588407547461085<Theta<=3.3176672073940954`.

## 4. Coverage
Polled phase4 dirs 14:31–14:49 EST. Pod E: brief + w1 README/submission, w2 README,
w3/w4/w5 outputs (w5 harness script); root synthesis absent at cutoff. Pod T root
PHASE4_RESULTS 14:44–14:46 read. Pod A worker README/outputs/lead outputs read.
Pod S absent. Anything after 14:49:04 not audited.
