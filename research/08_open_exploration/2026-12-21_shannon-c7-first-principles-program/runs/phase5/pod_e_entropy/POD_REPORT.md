# POD E REPORT — Phase 5 (goal round 4): TRMI(1/8) on stationary and KKT classes

**Program:** Shannon C7 first-principles program · **Phase:** 5 (goal round 4)
**Timeline:** `tree-6be26c8968d658d3` · **Shared task:** `task-72`
**Lead:** `c7-pod-e` · **Roster unchanged (6):** `c7-pod-e`, `c7-e-w1`, `c7-e-w2`,
`c7-e-w3`, `c7-e-w4`, `c7-e-w5`.
**Corridor unchanged:** `3.2588407547461085 <= Theta(C7) <= vartheta(C7)=3.3176672073940954`.
No `Theta(C7)` bound proved. EOH out of scope. Exact/certified where marked else lab/numeric.

## Outcome

1. **Stationary class `W_s^{otimes n} p = m 1` fully solved.**
   - Eigenvalues `lambda_k(s)=1+2s cos(2pi k/7)`; on `[u1,1]` only zero is at
     `s=u1` (`k=3,4`, `1-2s cos(pi/7)=1-s/u1`). For `s>u1` `W_s` and
     `W_s^{otimes n}` are invertible.
   - `W_s 1=(1+2s)1` ⇒ the unique stationary point is uniform
     `p=7^{-n}1`, `m=(1+2s)^n/7^n` (all n, s∈(u1,1]).
   - On it (all n): `Delta_n=log(1+2s)`, `q=q_1^{otimes n}` with
     `q_1=W_s/(7(1+2s))`, `Lambda=2s/(1+2s)`,
     `I_q/n=log(7/(1+2s))+(2s/(1+2s))log s <= log7`.
   - **TRMI(1/8) proved:** `8Delta_n >= 8log(1+2u1)=5.973186 > log7 >= I_q/n`;
     ratio `Delta/(I_q/n)` min `.8394096` at u1, `.8971767` at .6, `1.2966069` at
     s=1 (independent of n). **RENYI(3/2) proved:**
     `D_{3/2}<=D_infty=log(7/(1+2s))<=log theta=1.199262 << 8Delta_n`; ratio min
     `6.55574`. **RENYI-LP proved:** `F_n<=1`, `B_LP<=L_n`, and
     `8Delta>=L_n` iff `9log(1+2s)>=log7` (min at u1 `4.774>0`).
   - At `s=u1`: `W=theta^{-1}J+R` (`R>=0,R1=0`), `W^{otimes n}=theta^{-n}J^{otimes n}+R_n`;
     stationary `p` ⇒ `R_np=(m-theta^{-n})1` ⇒ pairing with 1 gives
     `m=theta^{-n}` and `p in ker R_n cap Delta = Argmin_n(u1)` (dim
     kernel dim `7^n-5^n+1`=3,25,219, affine dim `7^n-5^n`=2,24,218). **All stationary points at u1 are global
     minimizers.** Face TRMI is the u1-slice of the global problem; known/sampled
     face points pass (n=1 exact min `.30937956`; n=2 sampled min `.206456`; n=3
     p1⊗p2 `.240263`, sampled `.288883/.284159`). Sufficient all-n face floors:
     `Delta_n>=(1/8)log theta=.1499077359` (equiv `H>=(9/8)n log theta=1.34917n`)
     or `q_x<=theta^{-n/8}`; unproved (known u1 min entropy ~.224>.1499).
2. **KKT class not refuted and not proved.**
   - Full-support KKT = stationary (solved). Boundary KKT no exact rational
     falsifier found at n=1,2,3 in window.
   - n=1: exhaustive all 127 supports at 11 rational s∈[u1,.6]: 15 valid exact
     KKT each, **0 violations**; min TRMI `.29152725` at s=3/5 (a saddle,
     support {0,1,2,3,4,5}, m=83/270 exact); other s `.30938-.31080`; min RENYI
     `2.31065`; LP margin ≥`1.4229`. At s=1: 15 KKT, 14 violations (outside
     window).
   - n=2: w2 40/40/40/39/39 distinct exact rational KKT at s=.56/.57/.58/.59/.60,
     0 violations; min TRMI `.19764613/.18488532/.17910182/.17210966/.16360081`;
     S20 s=.6 `.16360084`, RENYI `1.29770193`, LP margin `.66632711`; local scans
     and support-swap search no TRMI<1/8; S65 start improved `.13532328`.
   - n=3: 7/11/12 distinct exact rational KKT at s=.56/.58/.60, 0 violations;
     min TRMI `.24356170/.17839816/.15331925`; p* s=.6 `.14528833`; **S62**
     `.1272978422` tightest anywhere (margin +.00229784; RENYI `1.00438962`;
     LP margin `.01176522`); S65 `.13718986`; TRMI(1/7) fails both. S62/S65 are
     KKT only at s=3/5 (off-support slack negative for s<.6).
   - Random-support KKT search without SOSC filter: 8000 trials n2,s=.6 + 4000
     n3,s=.6 + 2500 n3,s=.58 → 0 feasible KKT supports; 4000 multi-swap around
     S62 → 0 new local KKT. Any KKT-universal TRMI constant ≤`.1272978422`.
3. **Global certification unchanged from Phase 4:** exact rational K1 n=2
   `m_K1>=92765173/1000000000=.092765173` (gap `.000491897`, 0.52746% to
   candidate `143104/1534511`); K1 n=3 and KKT-MILP incomplete; tightened
   KKT-MILP n=2 s=.60 (highspy 20s, K1 LB + Stage-30 cuts): B1a TimeLimit
   incumbent `.093257070168` dual `.09276517` gap `.0052747`; B2/B1b no
   incumbent (dual K1 floor); case A H40 not ruled out (DNN `.101101859`, FISTA
   `.103866731`, threshold `.102848412`); p*, n=2 s<1, n=4 global OPEN; no
   certified-global counterexample inside window (only n=2 Stage-30 crystals
   s=.70-.95 TRMI `.0607-.0616`/RENYI `.486-.492` and s=1 crystals).
4. **w5 PTC harness 11/11 PASS:** exact rational determinant/invertibility checks
   for s∈(u1,1]; unique uniform stationary residual 0 at n=1,2,3 for 8 rational s;
   exact interval TRMI/RENYI(3/2)/RENYI-LP certificates at uniform stationary
   points; consistency of stationary/face claims.

## Member summaries

| Member | Role | Status | Key result |
| :--- | :--- | :--- | :--- |
| `c7-pod-e` | lead: classification, checks, reports | synthesis | stationary theorem; uniform all-n margins; u1 face reduction; root deliverables |
| `c7-e-w1` | stationary proof; u1 face; KKT/global | candidate | rigorous stationary classification; face samples no violation; n=1 KKT exhaustive; n=2/3 scans; no counterexample |
| `c7-e-w2` | stationary verification; exhaustive exact rational KKT n=1,2,3 | partial-negative | n=1 127 supports ×11 s: 0 violations min .29152725; n=2 40/40/40/39/39 exact KKT 0 violations; n=3 7/11/12 exact KKT 0 violations; S62/S65 domain |
| `c7-e-w3` | stationary/KKT theory; exhaustive n=1 | partial | uniform TRMI/RENYI/LP proved all n; face sufficient floors; n=1 all supports at several s; missing KKT/face entropy lemma |
| `c7-e-w4` | KKT falsifier search; exact verification; global cert | partial/negative | n=1 exact KKT at 5 s pass; n2/n3 support-swap no β<.125; S62 tightest; KKT-MILP no improvement/global cert |
| `c7-e-w5` | PTC harness | partial | 11/11 PASS; exact rational stationary/invertibility/interval certificates |

## Missing lemma / handoff

**KKT-class/global TRMI(1/8):** all n, s∈[u1,3/5], all KKT (equiv all global)
minimizers: `Delta_n(s;p)>=(1/8)I_q/n` plus non-crystallinity. Stationary class
proved; s=u1 face reduces to entropy floor `Delta_n>=(1/8)log theta=.1499077359`
(equiv `H>=(9/8)n log theta=1.34917n`) or collision `q_x<=theta^{-n/8}` for all
p∈ker R_n∩Δ; known/sampled face points pass, all-n proof open. KKT class no
counterexample found; S62 exact ratio `.1272978422` caps any KKT-universal
constant; no KKT-universal proof. Stronger sufficient unproved sublemmas remain
RENYI(3/2) (`8nDelta>=D_{3/2}`) and RENYI-LP (`8nDelta>=B_LP`). Conditional
`Theta<=3.3093664483` is conditional only; corridor unchanged; EOH out of scope.
