# c7-e-w4 — Phase 5: stationary/KKT class tests of TRMI(1/8); no exact rational falsifier

| Field | Value |
| :--- | :--- |
| Member | `c7-e-w4` (Pod E, phase 5; same roster) |
| Target | TRMI(1/8) on **all stationary points** `W_s^{⊗n}p=m1` and on **all KKT points** `(Wp)_x=m` on supp, `≥m` off supp, in `s∈[u1,3/5]`; search for an exact rational KKT falsifier; brief global-certification check |
| Status | **partial / negative falsifier search.** Stationary class fully classified (uniform for `s>u1`, optimal-face `ker A_n ∩ Δ` at `s=u1`); TRMI/RENYI(3/2)/RENYI-LP hold with huge margin on the uniform stationary point for all n and on all sampled `u1`-face points. **No exact rational KKT falsifier at n=1,2,3 was found**; all tested KKT points pass TRMI, tightest exact ratio remains S62 `.12729784`. No new global certificate. EOH out of scope; corridor unchanged. |

## 0. Outcome in one screen

1. **Stationary classification proved (all n):**
   - For `s∈(u1,1]`, `W_s` has eigenvalues `1+2s cos(2πk/7)`: `k=0` positive,
     `k=1,2` positive, `k=3 = 1−2s cos(π/7) <0` for `s>u1` and nonzero for
     `s=u1` is the zero case; hence `W_s` is invertible for `s>u1`. Therefore
     `W_s^{⊗n}p=m1` has the **unique** solution
     `p = m/(1+2s)1`, normalization ⇒ `p=uniform`, `m=(1+2s)^n/7^n`.
   - At `s=u1`, write `W_{u1}=(7/θ)Pi0+R` with `R=P SD, R1=0` (equivalently
     `W_{u1}^{⊗n}=θ^{-n}J^{⊗n}+A_n`, `A_n≽0`, `A_n1=0`). If `p∈Δ` and
     `W_{u1}^{⊗n}p=m1`, multiplying by `1^T` gives `m=θ^{-n}`, and
     `A_np=0`; conversely every `p∈ker A_n∩Δ` is stationary and equals
     `Argmin_n(u1)` (global minimum). So **all stationary points at `s=u1` are
     global minimizers**: `M_n=Δ∩ker A_n={p∈Δ: p̂(ξ)=0 ∀ξ∈{0,±1,±2}^n\{0}}`,
     `dim M_n=7^n−5^n+1` (3,25,219 for n=1,2,3).
2. **Uniform stationary point satisfies TRMI/RENYI(3/2)/RENYI-LP with huge margin,
   all n.** Exact formulas (checked numerically on 20001-point grid):
   `Δ_n=ln(1+2s)`; `I_q/n=I_1(s)=ln(7/(1+2s))+(2s/(1+2s))ln s`; hence
   `β=ln(1+2s)/I_1(s)` is independent of n and has grid minimum **0.8394096 at
   s=u1** (0.89718 at s=.6; 1.29661 at s=1) — far above 1/8.
   `RENYI(3/2)` ratio `=8 ln(1+2s)/[2(ln(1+2s^{3/2})−1.5ln(1+2s)+0.5ln7)]` is
   independent of n, grid minimum **6.55574 at s=u1** (7.04706 at .6, 10.37286
   at 1). RENYI-LP ratio `8nΔ/(L_n+2lnF_n)` minimum over grid: n=1 6.5557,
   n=2 6.5557, n=3 6.4865, n=4 6.3875, n=5 6.2796, n=6 6.1736 (all at u1);
   limit n→∞ at u1 is `8ln(1+2u1)/lnθ=5.973/1.199=4.98>1`. `scripts/01`, `outputs/stationary_class.json`.
3. **`s=u1` face (all stationary = global minimizers): sampled LP vertices and
   convex combinations pass with large margin.**
   - n=1: 161 sampled rows (uniform + 80 random-objective LP points + 80 random
     mixes): min β=`0.309380`, min RENYI(3/2) ratio=`2.441163`, min LP margin
     `+1.550878`, violations 0/0/0.
   - n=2: 161 rows: min β=`0.206456`, min RENYI=`1.627585`, min LP margin
     `+1.381997`, violations 0/0/0.
   - n=3: 101 rows (uniform +40 LP +60 mixes): min β=`0.301279`, min RENYI=
     `2.335893`, min LP margin=`+4.119702`, violations 0/0/0.
   These are lab samples, not an exhaustive theorem over the continuum
   `M_n`; the exact n=1 vertices are the 7 shifts of p1. `scripts/02`,
   `outputs/u1_face_scan.json`.
4. **All exact rational KKT points at n=1 enumerated** (all `2^7` supports) at
   s=14/25,57/100,29/50,59/100,3/5: **15 feasible KKT points per s** (7 global
   + 8 non-global KKT/saddle). Every one passes TRMI, RENYI(3/2), RENYI-LP.
   Min β: `.309736, .310293, .310648, .310801, .291527`; min RENYI(3/2):
   `2.445005, 2.451389, 2.456110, 2.459151, 2.310645`; min LP margin
   `1.554631, 1.560854, 1.565434, 1.568346, 1.422942`; 0 violations.
   `scripts/04`, `outputs/n1_all_kkt.json`.
5. **KKT support-swap search at n=2,3 (s∈{.56,.57,.58,.59,.60}) — no TRMI
   falsifier; tightest remains exactly S62.** Hill-climb over support swaps with
   exact KKT feasibility (`W_SSp=m1`, `p>0`, off-slack≥0):
   n=2 best β: `.163601` at .60 (S20), `.172110` at .59, `.179102` at .58;
   n=3 best β: `.234327`(.56, supp105), `.192130`(.57,99), `.164061`(.58,90),
   `.154703`(.59,87), `.145288`(.60,87 p*); starting from S62 at .60 best remains
   **.12729784** (support 62); starting from S65 improved to `.13532328`
   (support 65). No β<.125 found. `scripts/03`, `outputs/kkt_search.json`.
6. **Exact rational KKT re-verification at s=3/5** (`Fraction` solve; on-support
   residual exactly 0, p>0, off-slack>0; 70-digit Decimal logs/sqrt):
   | point | support | β | RENYI(3/2) ratio | LP margin |
   |---|---:|---:|---:|---:|
   | n=2 S20 | 20 | .16360081 | 1.29770193 | .66632711 |
   | n=3 p* | 87 | .14528833 | 1.15320286 | .51585673 |
   | n=3 S62 | 62 | **.12729784** | **1.00438962** | **.01176522** |
   | n=3 S65 (search) | 65 | .13532328 | 1.06714702 | .22078096 |
   n=2 exact m=`143104/1534511`, `E=2057387565/6862333192`,
   `q_x=661685385041/878378648576`, min off-slack `51358/7672555`.
   `scripts/05`, `outputs/exact_kkt_verify.json`. **No exact rational KKT
   falsifier exists in our enumerated/searched sets.**
7. **Brief global certification check:** tightened KKT-MILP at n=2,s=.6 with
   K1 lower bound `m≥.09276517`, incumbent UB `m≤.09325708`, Stage-30 cuts and
   warm start: 20 s highspy runs → case B1a time limit, incumbent
   `0.093257070168`, dual bound `0.09276517`, gap `0.0052747` (0.5275%);
   B2/B1b time limit, no incumbent, dual bound `0.09276517`. No global
   certificate. K1 n=2 exact rational lower `.092765173` (w2) leaves
   `.000491897` to candidate; case-A H40 remains probe-only (phase 4: DNN LB
   `.101101859`, FISTA `.103866731`, threshold `.102848412`, not ruled out).
   `scripts/06`, `outputs/milp_brief_0.6_*.log`, `outputs/milp_tight_*.json`.
   No n=3/n=4 global certificate.

## 1. Stationary class: proof details and exact formulas

Let `W=W_s=I+sA(C7)`, `W^{⊗n}=W_s^{⊗n}`. `W` is a circulant with eigenvalues
`λ_k=1+2s cos(2πk/7)`, `k=0..6`: `λ_0=1+2s>0`; `λ_{±1,±2}>0` for s≥u1;
`λ_{±3}=1−2s cos(π/7)`, which is `0` at `s=u1` and `<0` for `s>u1`.
Thus invertible for `s>u1`. `W1=(1+2s)1`, so `W^{-1}1=1/(1+2s)1` and
`W^{⊗n}p=m1 ⇒ p=m(W_s^{-1})^{⊗n}1=m/(1+2s)^n 1`; sum p=1 gives
`m=(1+2s)^n/7^n` and `p=1/7^n`.
At s=u1, `W_{u1}^{⊗n}=θ^{-n}J^{⊗n}+A_n` (`A_n≽0`, `A_n1=0`) as in W6_SP;
`W^{⊗n}p=m1` summed against `1` gives `m=θ^{-n}`, then `A_np=0`; so
`p∈M_n=ker A_n∩Δ=Argmin_n(u1)`. `A_n` kernel is spanned by constant plus
Fourier modes with at least one coordinate `±3`; equivalently `p̂(ξ)=0` for
`ξ∈({0,±1,±2}^n\{0})`, dimension `7^n−5^n+1`.

Uniform `p`: `q=q_1^{⊗n}`, `q_1(x,y)=W_1(x,y)/(7(1+2s))`; diagonal mass
`1/(7(1+2s))` (7 entries), edge mass `s/(7(1+2s))` (14 ordered entries).
`H(q_1)=ln(7(1+2s))+(2s/(1+2s))ln(1/s)`, so
`I_q/n=2ln7−H(q_1)=ln(7/(1+2s))+(2s/(1+2s))ln s`.
`Δ_n=(H(p)+lnm)/n=ln(1+2s)`. All formulas checked in
`outputs/stationary_class.json`; min values over grid: β `.8394096` at u1,
RENYI(3/2) ratio 6.55574 at u1, LP ratios ≥6.17 for n≤6 (limit 4.98>1).

## 2. KKT class: search and exact rational verification

### 2.1 n=1 exhaustive exact (all 2^7 supports)
As in §0.4: 15 KKT points at each s: 7 global (phases) + 8 other stationary
points. All pass TRMI/RENYI(3/2)/RENYI-LP. Minimum β at s=.6 is `.291527`
(still far above 1/8); minimum RENYI ratio `2.310645`; min LP margin
`1.422942`. No falsifier; exact rational `p,m,E,q_x`. `outputs/n1_all_kkt.json`.

### 2.2 n=2,3 support-swap search
At each rational s, build exact float `W_s^{⊗n}` and `Acount`; solve KKT on a
support (`(k+1)×(k+1)` linear system), accept only `p>0` and off-slack≥0;
hill-climb `β` by swapping one support vertex with an outside vertex (fixed
temperature random acceptance; printed improvements). Starts: phase-0/1 exact
minimizer supports (S20 at n=2; n=3 refined supports at .56–.60) and exact
S62/S65 at n=3,s=.6. Best β values are in §0.5; no violation.

### 2.3 Exact rational verification at s=3/5
`scripts/05_exact_kkt_verify.py` solves the rational KKT system on the best
supports using `Fraction` Gaussian elimination, checks `p>0` on support,
`W_SS p=m1` exactly (residual 0), off-support `(Wp)_x≥m` strictly.
Metrics use 70-digit Decimal logs/sqrt. Outputs in `outputs/exact_kkt_verify.json`.
Exact n=2 S20: `m=143104/1534511`, `E=2057387565/6862333192`,
`q_x=661685385041/878378648576`, off-slack `51358/7672555`, β `.16360081`.
n=3 p*: β `.14528833`; S62 β `.12729784` (RENYI ratio `1.00438962`, LP margin
`.01176522`); S65-search β `.13532328` (RENYI `1.06714702`, LP margin `.22078096`).

## 3. Brief global certification result (task 3)

No new global certificate. Tightened KKT-MILP (`scripts/06_milp_tight_brief.py`,
20 s highspy, threads=4): B1a found/kept incumbent `0.093257070168`, dual bound
`0.09276517` (K1 floor), gap `.0052747`; B2/B1b no incumbent, dual bound
`0.09276517`. Thus the MILP dual bound did not improve past K1 in this short
run. K1 n=2 exact rational certificate `m_2(.60)≥.092765173` (w2; reproduced
previously) gives gap `.000491897` (0.5275%) to the S20 candidate. Case-A H40
probe from phase 4: DNN LB `.101101859`, FISTA UB `.103866731`, threshold
`.102848412`; not ruled out. No n=3/n=4 global certificate; p* global optimality
open. `outputs/milp_brief_0.6_*.log`, `outputs/milp_tight_*.json`.

## 4. Missing lemma / status

**No exact rational KKT falsifier found at n=1,2,3 in our search.** The
all-KKT strengthening of TRMI(1/8) is therefore **not refuted** and remains
open. The stationary class is fully proved to pass (uniform with huge margin;
optimal face at u1 sampled with huge margin). Global-minimizer proof of
TRMI(1/8) (or RENYI(3/2) / RENYI-LP) remains the missing all-n result; the
tightest exact rational point is S62 (n=3,s=3/5):
`Δ=.13967877, I_q/n=1.09725951, β=.12729784` (margin `.00229784` above 1/8),
RENYI ratio `1.00438962`, LP margin `.01176522`. Any proof must be at least
as tight as this local KKT point. Global classification at n=2 s=3/5 remains
open (K1 gap 0.5275%, KKT-MILP dual floor K1).

| Claim | Status | Evidence |
|---|---|---|
| Stationary classification: unique uniform for s>u1; at u1 stationary = Argmin_n(u1) = Δ∩ker A_n, dim 7^n−5^n+1 | proved all n (algebra) | §1; `scripts/01_stationary_class.py` |
| Uniform stationary passes TRMI/RENYI(3/2)/RENYI-LP all n with grid min β .83941, RENYI 6.55574, LP min ≥6.17 (n≤6) | exact formulas + dense grid | `outputs/stationary_class.json` |
| s=u1 face samples n=1,2,3: 0 TRMI/RENYI/LP violations; min β .30938/.20646/.30128 | numeric LP-vertex/mix sampling | `outputs/u1_face_scan.json` |
| n=1 all exact rational KKT points (15 per s at 5 rational s): all pass; min β .291527 at s=.6 | exact rational enumeration | `outputs/n1_all_kkt.json` |
| n=2,3 KKT support-swap search in window: no β<.125; best exact S62 .12729784 | numeric search + exact verification | `outputs/kkt_search.json`, `outputs/exact_kkt_verify.json` |
| Exact rational KKT verification of p*, S62, S65-search, n=2 S20 at s=3/5; residual 0, positivity/slacks | exact Fraction + 70-digit Decimal | `outputs/exact_kkt_verify.json` |
| Brief tightened MILP 20s: B1a gap .5275%, B2/B1b dual bound K1 .09276517; no global cert | incomplete/negative | `outputs/milp_brief_0.6_*.log` |
| No exact rational KKT falsifier: all-KKT TRMI strengthening OPEN, not refuted | open | §0/§4 |
| Θ(C7) corridor | unchanged; no finite-only Theta claim; EOH out of scope | — |

## 5. Artifacts / reproduction

Run from this member directory with
`CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error scripts/<name>.py`.

* `scripts/01_stationary_class.py` → `outputs/stationary_class.json`
* `scripts/02_u1_face_scan.py` → `outputs/u1_face_scan.json`, `.log`
* `scripts/03_kkt_search.py` → `outputs/kkt_search.json`, `.log`
* `scripts/04_n1_all_KKT.py` → `outputs/n1_all_kkt.json`
* `scripts/05_exact_kkt_verify.py` → `outputs/exact_kkt_verify.json`
* `scripts/06_milp_tight_brief.py` → `outputs/milp_brief_0.6_{B1a,B2,B1b}.log`,
  `outputs/milp_tight_{B1a,B2,B1b}.json`

**Read-only inputs:** Phase5 brief, PHASE4_SYNTHESIS, phase-0/1/2/3/4 member
outputs, Stage-30 report/receipts, W6_C1 S62/S65 supports, w2 K1 rational
certificate. No writes outside this member dir; no pycache; no EOH work.
