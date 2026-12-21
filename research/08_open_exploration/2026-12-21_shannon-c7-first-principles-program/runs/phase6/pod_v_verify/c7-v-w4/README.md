# c7-v-w4 — Phase-6 audit: Pod A G_p/top-k, Pod S H3/Paley13, Pod E s=u1 counterexample

`c7-pod-v/c7-v-w4` · tree `tree-6be26c8968d658d3` · shared task `task-83`
Window 2026-12-21 15:26–15:35 EST. Write scope: this directory only.

## Deliverables
| file | contents |
|---|---|
| [submission.json](submission.json) | 14 candidates (`E6-01..02`, `S6-01..05`, `A6-01..06`, `ALL6-01`) |
| [submission.md](submission.md) | full phase-6 audit report |
| `scripts/audit_face_counterexample.py` | independent exact Q(u) verification of s=u1,n=3 counterexample + entropy/TRMI/RENYI |
| `scripts/audit_rho2_certs.py` | exact arithmetic of w1/w4 rho2(Q) interval certificates and H3 C lower bounds vs theta(Q)/4 |
| `scripts/audit_paley13.py` | independent MILP α(P13)=3, α(P13²)=13 |
| `scripts/audit_gp.py` | p*/log7theta arithmetic, pinching truncated retest |
| `outputs/` | captured stdout of all checks |

## FINAL ANSWER
**No complete proof of Theta(C7), H3, or G_p exists in audited phase6 material.**
Corridor unchanged `3.2588407547461085<Theta(C7)<=3.3176672073940954`.
**BUT TRMI(1/8) and RENYI(3/2) are REFUTED on the stated closed window at endpoint
s=u1,n=3:** p uniform on H={x0+2x1+3x2=0 mod7} (|H|=49) is a certified-GLOBAL
minimizer with m=theta^{-3}: I verified W^{⊗3}p=theta^{-3}1 exactly in
Q[u]/(u^3−2u^2−u+1) for all 343 states; W_u PSD, R_3=W_u^{⊗3}−theta^{-3}J_3 PSD,
p∈ker R_3 ⇒ global. TRMI ratio nΔ/Iq=**0.093411091947<1/8**, G=−0.0994339416<0;
RENYI(3/2) D32=3.2740858587, ratio **0.718453084145<1**. Only s=u1; no s>u1
counterexample yet; KKT boundary s>u1 OPEN; no Theta(C7) bound follows (TRMI
conditional bound now vacuous).

**H3 universal C OPEN; no upper C.** Phase6 exact rational interval certs:
w4 rho2(Q)≤U2=4.012217591308461 ⇒ **C≥21/U2²=1.304518790971574>theta(Q)/4=
1.304188688185** (rigorously kills all C≤theta(Q)/4 incl C<1.3041886882 and 5/4;
also 4C≥5.218075>theta(Q) ⇒ no H3 n=1 F2(Q)<theta). w1 U1=4.062881587604917 ⇒
C≥1.272187. **Paley13 exact rational cert rho2(P13)≤3.000053 ⇒ C≥1.444393408760
rigorous (strongest rigorous; alphas/theta exact, my MILP verified α=3, α²=13).**
Paley37 SCS gives best numerical C≥~2.290852 (conservative 2.289547; uncertified).
No C upper; no unbounded family.

**Pod A:** top-k product conjecture unproved/no counterexample (d=1..4 tests all ≥1,
min=1 identity); valid partial rank-7 d=2 theorem top-7 product≥128; weaker e^{−d}
target unproved; G_p(C7)≥B(p) for p≥p*=.12381820485186351 unchanged, p<p* open; no
subtheta d-representation; no fractional Haemers upper<theta; no strict Theta bound.
See `submission.md` for receipts/verdict table.
