# Θ(C₇) — live working state

_Last refreshed: 2026-12-18, after session close. This is a short state sheet, not a chronological log. The pre-cleanup log is [`memory/archive/WORKING_STATE_2026-12-18.md`](archive/WORKING_STATE_2026-12-18.md). Do not append session diaries here; write campaign READMEs and link them from the index._

> **Standing workflow rule (user, 2026-12-18):** save all derivations, scripts and results in this repo; after each substantive step run `python3 -B scripts/research_index.py --check`, commit to `main`, and push; GitHub `main` is the shared source of truth; wick is strictly CPU-only (`CUDA_VISIBLE_DEVICES=""`). Full text: [`STANDING_RULES.md`](STANDING_RULES.md).

## Ground truth

- Target: $\Theta(C_7)=\lim_n\alpha(C_7^{\boxtimes n})^{1/n}=\lim_n M_{\max}((\mathbb R/3.5\mathbb Z)^n)^{1/n}$.
- Certified corridor: $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$; Lean floor $3.258840066218353$.
- Both strictness and equality are open. No corridor movement occurred on 2026-12-18.
- Calibration compass: never over-kill $C_5$ ($\Theta(C_5)=\sqrt5$); any multiplicative upper-bound functional with $\Phi(C_5)=\sqrt5$ and $\Phi(C_7)<\vartheta_7$ must lie in the W32.3 window $\Phi(\overline{C_7})\in(2.109916,\sqrt5]$; $\Theta(G_{27})\le7<9=\vartheta(G_{27})$.

## Closed families (do not restart without a new hypothesis)

Constant-degree positivity/quantum/SOS relaxations converge to $\vartheta$ (or stay $\ge3.2721$); rank/submodular/partition-rank/tensor-cut bounds stay $\ge3.5$; fixed-order/marginal/entropy methods dilute; unsigned Fourier and finite-state periodicity are blocked. The theta split closure was the last all-n candidate: at n=2,3 it is below $\vartheta^n$ but the relative gap shrank 46× and is not a multiplicative spectral point. Exchangeable consistency is vacuous; Galois-silence and one-gadget finite certificates are closed. Full diagnostic detail: archived WORKING_STATE §2–§3 and `docs/DISCOVERY_GUIDE.md`.

## Current frontier (after 2026-12-18)

- **Conditional F6/C1 architecture**: $C_1\ge0$ at all global minimizers for all $n$, plus entropy floor SP and global optimality G2, would imply $\Theta<\vartheta$. All three are open. $C_1=2\mathrm{Var}_p(h)+E_q[a]-\mathrm{Var}_q(r)$.
- **C1/SP stress test (2026-12-18)**: an interval entropy floor ($\Delta_n(s)\ge c$ on some $[s_1,s_2]\subset(u_1,1)$) gives $\Theta<\vartheta$ directly, without C1/LC/G2. C1 is only an amplifier from a point floor. Correct C5 statement: $m_{2k}\equiv5^{-k}$, $\Delta_{2k}=0$ on $[u_1,1]$ (code minimizer exists already at $u_1$; no jump in Δ). C7 $u_1$ face: $\arg\min m_n(u_1)=\Delta\cap\ker(A_n)$, dim $7^n-5^n+1$; its entropy floor is numerical. Track M stress test: the 30-state transfer matrix is fixed $(2,1)$ with $\beta\to\infty$, not proportional rank; DNN is $\vartheta^d$-tight; no non-DNN all-d candidate found. See `research/08_open_exploration/2026-12-18_c1-sp-stress-test/`.
- **u1 Rényi-2 / stability (2026-12-18)**: $\mathcal F_n$ Fourier characterization confirmed. Best sampled $R_n=\max\|p\|_2^2$: .230851, .063173, .015744 at n=1,2,3 (roots .23085,.25134,.25064 $<\vartheta^{-1}=.30142$); max-atom LP and DNN lift both equal $\vartheta^{-n}$ at n=1,2, so no strict quadratic dual. New valid $\mathcal F_3$ point has H=4.32939, below the W6 product value 4.37417; Delta3=.24387. $\Phi(\eta)>0$ for any $\eta>0$ implies $\Theta\le\vartheta e^{-\eta}$; finite n=1,2 curves positive until code thresholds; $\Theta=\vartheta$ forces collapse for every $\eta>0$. See `research/08_open_exploration/2026-12-18_u1-renyi2-stability/`.
- **Scoping: Tracial n=4 vs Track W type-LP; moiré (2026-12-18)**: no compute launched. Tracial n=4 premise stale: valid feasible point 121.130202 (root 3.3175166, only 1.51e-4 below theta), old Aitken invalid; CLARABEL NumericalError, tight SCS infeasible. Track W n=2,3 type-LP cannot see p* (first positive-lambda rational type n=23); no weighted-C5 Delsarte type-LP computation found. Moiré: no universal obstruction; fixed-sublattice multi-coset D2.1, period-2 zero cavities, bounded-complexity periodic, fixed-k windows cannot reach theta; growing-complexity aperiodic is open. See `research/08_open_exploration/2026-12-18_tracial-trackw-moire-scoping/`.
- **Track W small-type check (2026-12-18)**: C5 type-LP calibration unweighted Delsarte = sqrt5^n (n=1..7). At P=(2,1,1,1,1)/6: lambda=.780355, e^{6lambda}=107.9999984, fixed-type theta=45.0003 (root1.886), theta/e^{6lambda}=.4167. At P=(2,2,1,1,1)/7: lambda=.759996, e^{7lambda}=204.3781, theta=104.9995 (root1.944), ratio=.5138. Fixed-type theta finite below Marton but Vrana Prop3.4 gives its nth-root limit = e^{lambda}; no asymptotic gap. Naive type-margin Delsarte LP = sqrt5^n (125,279.5085), does not see P; naive lp limit sqrt5>e^lambda. No lead. See `research/08_open_exploration/2026-12-18_trackw-smalltype-lp/`.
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
