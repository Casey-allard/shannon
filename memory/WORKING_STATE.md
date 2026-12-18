# Θ(C₇) — live working state

_Last refreshed: 2026-12-18, after session close. This is a short state sheet, not a chronological log. The pre-cleanup log is [`memory/archive/WORKING_STATE_2026-12-18.md`](archive/WORKING_STATE_2026-12-18.md). Do not append session diaries here; write campaign READMEs and link them from the index._

## Ground truth

- Target: $\Theta(C_7)=\lim_n\alpha(C_7^{\boxtimes n})^{1/n}=\lim_n M_{\max}((\mathbb R/3.5\mathbb Z)^n)^{1/n}$.
- Certified corridor: $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$; Lean floor $3.258840066218353$.
- Both strictness and equality are open. No corridor movement occurred on 2026-12-18.
- Calibration compass: never over-kill $C_5$ ($\Theta(C_5)=\sqrt5$); any multiplicative upper-bound functional with $\Phi(C_5)=\sqrt5$ and $\Phi(C_7)<\vartheta_7$ must lie in the W32.3 window $\Phi(\overline{C_7})\in(2.109916,\sqrt5]$; $\Theta(G_{27})\le7<9=\vartheta(G_{27})$.

## Closed families (do not restart without a new hypothesis)

Constant-degree positivity/quantum/SOS relaxations converge to $\vartheta$ (or stay $\ge3.2721$); rank/submodular/partition-rank/tensor-cut bounds stay $\ge3.5$; fixed-order/marginal/entropy methods dilute; unsigned Fourier and finite-state periodicity are blocked. The theta split closure was the last all-n candidate: at n=2,3 it is below $\vartheta^n$ but the relative gap shrank 46× and is not a multiplicative spectral point. Exchangeable consistency is vacuous; Galois-silence and one-gadget finite certificates are closed. Full diagnostic detail: archived WORKING_STATE §2–§3 and `docs/DISCOVERY_GUIDE.md`.

## Current frontier (after 2026-12-18)

- **Conditional F6/C1 architecture**: $C_1\ge0$ at all global minimizers for all $n$, plus entropy floor SP and global optimality G2, would imply $\Theta<\vartheta$. All three are open. $C_1=2\mathrm{Var}_p(h)+E_q[a]-\mathrm{Var}_q(r)$.
- At $s=3/5$, n=3: p* support 87, exact $m(p^*)=2218112/77998197=0.028437990688425785$, exact C1(p*)=+0.3959177. Level-0 DNN lower bound $0.0273842934$; first symmetry-reduced Lasserre-2 bound $0.0275168605$ (SCS, closes only 12.58% of gap). G2 is open; no global certificate for p* or m₃(3/5).
- SPC (below-product C1>0 at local KKT) survived at s=3/5 after deeper search; a below-product C1≤0 strict KKT point would kill only that proof route. 16,384-run m3 search found nothing below p*.
- Root-identity: $D_o=-\sum_j(1-t_j)^{-2}$; wedge lemma holds but has no below-line separator. Not a proof route.
- Split closure: VSC(C7²)=10.936722<theta²=11.006916, VSC(C7³)=36.512219<theta³=36.517283 with shrinking relative gaps. No all-n result; do not quote the roots as Θ bounds.
- **W-01 (2026-12-18, closed)**: type-refined fractional-Haemers n=2 test gives equality at the nearest 2-type and only finite-level deficits; exact uniform-C5 calibration fails (H_f(C5)=5/2, H_f(C5²)≥21/4) → logical kill of that relaxation. See `research/08_open_exploration/2026-12-18_weighted-c5-type-adaptive/`.
- **Pan-math synthesis swarm (2026-12-18, closed/audit-only)**: wave 1 (99 agents, 24 fields) negative screen: 30 KILLED, 37 WEAKENED, 1 SURVIVES; no new all-n mechanism. **Wave 2 correction**: the F04-C1 "finite decider" is withdrawn (inertia bound is only supermultiplicative; `10<=nu_2(C7^2)<=12`); only new formal object X12 flag cone (n=2 numerical theta-tight). Superseded by the **invention-first blackboard** design `research/08_open_exploration/2026-12-18_invention-first-blackboard/`.
- **Invention-first blackboard session 1 (2026-12-18)**: Rounds 0–4 complete (3 inventors, calculator, librarian, examiner). New small results: proximity–Fourier transform; A-I3 real-rootedness refuted; n=2 threshold theorem; `p_i<=2/3`; `q=(16,16)` for all 980 max n=2 10-codes; `q=(73,70,81)` and 179 P / 420 q vectors over the 1,016 33-code orbits; `U(C10)=1` via nonuniform umbrella, `U({(0,2)})=1/4`. Prior: `W7=TH(C7^c)`, the 980/33-code censuses, row profile. No lead promoted; no corridor movement. See `research/08_open_exploration/2026-12-18_invention-first-blackboard/session1/round4/BOARD_DECISION.md`.
- **No all-n mechanism is currently proved. New strategy is in [`../PLAN.md`](../PLAN.md); immediate handoff is [`../HANDOFF.md`](../HANDOFF.md).**

## Pointers

- `../HANDOFF.md` — full handoff, corrections, next steps
- `../PLAN.md` — prioritized new attack portfolio
- `../research/README.md` — 80-campaign index; newest in `08_open_exploration`
- `archive/WORKING_STATE_2026-12-18.md` — full pre-cleanup chronological state
- `../docs/HANDOFF_CLAUDE_STEP19.md` — historical briefing through Step 18
