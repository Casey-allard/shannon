# PLAN — research strategy after 2026-12-18

> **Post-wave-2 reset (2026-12-18).** W-01 closed the type-refined fractional-Haemers
> relaxation (uniform-C5 calibration failure). The 24-field pan-mathematics synthesis
> was an audit-first negative screen (99 agents, no all-n mechanism), and its F04-C1
> "finite decider" was withdrawn in wave 2 (the inertia bound is only
> supermultiplicative; bracket restored to `10<=nu_2(C7^2)<=12`). Both are archived as
> negative results. The active next-session **design** is the invention-first
> blackboard in
> `research/08_open_exploration/2026-12-18_invention-first-blackboard/`: generate
> without prior-art gates, develop a lead across multiple rounds, and only then run
> adversarial and prior-art checks. Do not run another field-coverage swarm. The track
> list below is retained as background; do not restart a closed family without a new
> object.

> **Session 1 update (2026-12-18).** The invention-first blackboard session 1 is
> complete (Rounds 0–4; 3 persistent inventors + calculator + librarian + examiner).
> It generated and checked new small statements: proximity–Fourier transform, A-I3
> refuted, n=2 threshold theorem, `p_i<=2/3`, `q=(16,16)` all 980 max n=2 codes,
> `q=(73,70,81)` and P/q variation over the 1,016 33-code orbits, nonuniform umbrella
> `U(C10)=1`, `U({(0,2)})=1/4`. Prior-art and independent checks are recorded; no lead
> was promoted and the corridor did not move. The session design below was executed;
> see `research/08_open_exploration/2026-12-18_invention-first-blackboard/session1/round4/BOARD_DECISION.md`
> for the outcome and the three best leaves for a next loop.

This is the working strategy for the next open-ended session. It replaces the priority ordering in the 2026-12-17 `docs/DISCOVERY_GUIDE.md`. Read [`HANDOFF.md`](HANDOFF.md) first for the state and traps; this file says where to bet and what would make each bet lose.

## 0. Diagnosis: why a reset is needed

The corridor is unchanged: $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$. Forty-one stages, 23 Socratic steps and seven 2026-12-18 campaigns have left a very thick map of what fails, but no all-n mechanism. The main reason is structural: most upper-bound methods are constant-degree relaxations or submultiplicative scalar invariants that are forced up to $\vartheta$ (or above 3.2721), and many hard-looking sentences reduce to $\Theta(C_7)<\vartheta$ again.

Recent outcomes sharpen the point:

- The theta variable-split closure was the last promoted all-n candidate. It is strictly below $\vartheta^n$ at $n=2,3$ ($10.936722$, $36.512219$), but the relative gap fell 46× from $n=2$ to $n=3$ and the closure is not submultiplicative (C5 is a counterexample), so it is not a route without a new product theorem. Closed.
- The level-2 Lasserre moment bound for $m_3(3/5)$ is .02751686 against the exact target .02843799: it closes 12.58% of the 0.0010537 gap. Level 2 is not enough; the problem is a finite $n=3$ certificate, not a path to $\Theta$ by itself.
- C1 at global minimizers, SP and G2 remain the only proved implication $\Rightarrow\Theta<\vartheta$. Every hypothesis is still open. Local below-line C1<0 KKT points exist only above the product line; the global-minimizer C1 inequality fits all data.
- Exchangeable consistency is vacuous, Galois-silent finite certificates are impossible, one-gadget finite certificates are closed, all fixed-order rank/partition-rank paths are closed, and finite-state periodic packings are trapped at the C23 scale.

Therefore the next session should stop adding finite-level relaxations whose only justification is that a small number moved, and should instead open **new structural fronts that are capable of producing either a strict spectral point or a genuine equality theorem**. The portfolio below mixes one recognised open problem, one large untouched variational family, one tensor boundary, one equality-side construction, and the continuing C1 architecture.

## 1. The four funded tracks and one swing

### Track W — Weighted C₅ / type-adaptive spectral point (flagship)

**Formal target.** For a non-uniform full-support probability $P$ on $C_5$, compare the fixed-type capacity $C(C_5,P)$ with Marton's theta-corner entropy $\lambda(C_5,P)$. The recorded reduction (Step 19 Thm D2) says a strict inequality for one $P$ gives $\Theta(C_7)<\vartheta$. Work at the recorded weighted blow-up $C_5[q]$, $q=(359,19,8,8,348)$: $\alpha_w=367$, $\alpha_w^2=134753$, $\alpha_w^3=49475407$, $\vartheta_w\approx367.58856$ (99.87% finite attainment).

**Why this is the best first bet.** Weighted odd cycles are a smaller open problem than $C_7$ itself; no sub-$\vartheta$ bound is known for any weighted odd cycle. This is a type-adaptive spectral point, not another scalar Delsarte invariant. It is not covered by the fixed-type linear/SDP collapses, and the reduction to $C_7$ is recorded as a theorem. The literature still leaves weighted/fixed-type capacity open.

**First experiment (next session).** Re-derive the exact definitions and constants from `research/06_socratic_steps/socratic_step21_breakthrough/spectral_synth/README.md` (S1). Build the $n=2,3$ symmetry-reduced weighted type LPs/SDPs and the type-refined fractional-Haemers bounds $H_f^{\mathbb F}(C_5^{\boxtimes n}[T_p])$ at types approaching $P^*$, for $\mathbb F=\mathbb F_2,\mathbb F_3,\mathbb R$. Calibrate the uniform case to $5^{n/2}$ first. Do **not** rerun HTS, θ*, minrank* or the ordinary Delsarte type-LP: those are proved θ_w-tight.

**Logical kill conditions.** A proposed relaxation equals the theta corner or is dominated by a known θ_w-tight bound; or a proof that $C(C_5,P)=\lambda(C_5,P)$ for all $P$ kills the route. A finite equality is only a negative screen, not a proof. **Success:** any rigorous value $<\lambda(C_5,P)$ at one type. Then rationalise the witness and feed it into the Step-19 reduction.

### Track M — Mixed Lovász–Motzkin proportional-rank kernel

**Definition (Cycle 21 / Stage 26).** For $d\ge k$, $\Psi_{d,k}(C_7)$ is the upper bound from the mixed kernel $M_{d,k}=L_{u_1}^{\otimes(d-k)}\otimes Q_{C_7}^{\otimes k}$, where $L_{u_1}$ is the Lovász-optimal Motzkin–Straus matrix and $Q_{C_7}$ the Lovász matrix. Set $\Theta_{\rm mix}(\theta)=\lim_{k/d\to\theta}\Psi_{d,k}(C_7)^{1/d}$. Then

$$\Theta(C_7)\le\Theta_{\rm COP}(\alpha_\theta)\le\Theta_{\rm mix}(\theta)\le\vartheta, \qquad \Theta_{\rm mix}(\theta)\ge\vartheta^{1-\theta}\Theta(C_7)^\theta,$$

and $\Theta(C_7)<\vartheta$ iff some $\theta$ has $\Theta_{\rm mix}(\theta)<\vartheta$. Fixed-$k$ seals do not apply because the only surviving regime is proportional rank $k/d\to\theta$.

**Why it is alive.** This is a non-conic, proportional-rank family; it is not in the fixed-order conic, rank, or tensor-rank classifications. The question “is $\theta\mapsto\log\Theta_{\rm mix}(\theta)$ affine?” appears never to have been asked. If affine, the family is determined by its endpoints and gives only $\Theta$.

**First experiment.** Compute $\Psi_{d,k}$ for $d=4,5,6$ at $\theta=1/2,1/3,2/3$ (LP/SDP), validate the known C5 identity $\Psi_{d,k}(C_5)=5^{d/2}$, and test whether the log-value is affine or has a strictly concave gap above the line determined by $\Theta_{\rm lo}$ and $\vartheta$. Also try a transfer-matrix recurrence for $\Psi_{2r,r}$ at $\theta=1/2$.

**Logical kill.** Affineness or all computed $\theta$ at or above $\vartheta$ is a negative screen. A $\theta$ with a certified all-$d$ value $<\vartheta$ settles the strict branch. This is a high-upside, mathematically concrete track; the risk is that the family is θ-tight or undefined beyond small $d$.

### Track T — A true sub-partition-rank tensor invariant

**Formal target.** Every all-$s$ partition-rank and crossing-sum invariant is at least 3.5 on $C_7$ (Stage 41). The remaining border-tensor opening is a strictly sub-partition-rank border invariant $\widetilde Q<\widetilde{\rm pr}$ (or a genuinely non-crossing functional $F_S$). If such a ⊠-sound invariant evaluates below $\vartheta(C_7)$ on the fitting tensor, it gives an all-n bound.

**First experiment.** Do definition and calibration before any large compute: write one scalar invariant with (i) monotonicity and tensor multiplicativity, (ii) an explicit relation $\alpha(C_7^n)\le \text{inv}(T^{\otimes n})^{1/n}$, and (iii) values on $C_5,C_7,C_{27}$ in the Calibration Compass. Correct the naming confusion: the true CR$_{0,2}$/non-crossing $F_S$ object is not the old CR$_{0,1}$; if the only expression factors through partition rank, discard it. Evaluate only when the object is defined.

**Status.** This is the “swing for the fences” direction: highest structural payoff if a genuine scalar exists; no defined route yet. Do not substitute old tensor-rank vocabulary for a definition.

### Track C1 — The all-n C1/SP/G2 architecture (keep, but demand global structure)

**Target.** At all global minimizers, $C_1=2\mathrm{Var}_p(h)+E_q[a]-\mathrm{Var}_q(r)\ge0$; the entropy floor SP ($\exists s_0,c>0$: $\Delta_n(s_0)=\min_{p\in\arg\min m_n}(H(p)+\log m_n(s_0))/n\ge c$ for all $n$); and G2. These imply $\Theta<\vartheta$.

**First experiment.** Write one explicit nonlinear entropy inequality on global minimizers (the current info-theory target is a two-replica inequality such as $\Delta_n\ge\beta I_q(X;Y)$ at a stated $\beta$), and test it exactly at the saved $n=1,2,3$ exact minimizers. Use only global optimality: local KKT C1<0 counterexamples are real and are not violations. Do not resume finite local searches; keep them only as calibration.

**Current finite bench.** The live campaign `research/08_open_exploration/2026-12-18_m3-global-certificate/` is in the `gap-close` step: Lasserre-2 gives .0275168605 vs target $m^*=$.0284379907. It is legitimate to continue certification of $m_3(3/5)$ (e.g. non-SOS copositive inequalities or branch-and-bound) as a finite calibration/testbed, but **it cannot prove all-n C1, SP or G2 by itself**. The first proof attempt should be an actual inequality, not another enumeration.

### Track H — PSD sign-rank / box secant (optional high-upside swing)

For $r_+(G)=\min\{\operatorname{rank}X:X\succeq0,\ X_{uv}<0\text{ on non-edges}\}$, $\Phi_{\rm Box}=1+r_+$. The recorded finite beat is $\Phi_{\rm Box}(C_7^2)\le11<\vartheta^2=11.006915699$, while the $n=3$ bound is far above $\vartheta^3$. This is a non-conic, non-tensor-rank invariant, so it is genuinely outside the closed families. **First test:** decide whether a rank-10 PSD matrix with negative entries on every non-edge of $C_7^2$ exists (is $\Phi_{\rm Box}(C_7^2)=10$ or 11?), then look for a certified $n=3$ value below $\vartheta^3$ and an all-n lower-bound mechanism. A rank-10 witness kills the finite bait; an all-n proof $r_+(C_7^n)\ge\vartheta^n-o(\vartheta^n)$ kills the track.

## 2. Small probes worth doing (not main lines)

- **Topological connectivity diagnostic (equality side).** $\eta_1=1,\eta_2=6$ for $\mathrm{Ind}(C_7^n)$; compute the Meshulam game value $\psi(C_7^2)$ and compare with 6. If the game does not even recover $\eta_2$, close this line. A proof $\eta_n\ge(\vartheta-\varepsilon)^n$ would prove $\Theta=\vartheta$; no join inequality is known for the strong-product independence complex.
- **HOC $k$-shell construction probe only.** The high-order-conflict HOC route is largely a restatement of the original gap in the random-set ghost range; do not treat it as an independent upper-bound mechanism. The concrete object is the $[[23,14]]_7$ code with 14 bad edges of weights 3–10 and rate 3.268944: try exact conflict repair. This is a lower-bound construction probe only, not a proof of $\Theta<\vartheta$.
- **Type-adaptive $O_p$** is only a sub-question of Track W after a sound weighted definition; uniform $O_p$ locks at 3.5 and is not worth repeating.
- **Do not restart:** theta split closure at n≥4 without a product theorem; fixed-order type-LP; fixed-level Lasserre; uniform $O_p$; ordinary rank/partition rank; entropy-only Shearer; non-associative/octonion rank without a defined invariant; generic asymptotic-spectrum LP without a construction (W32.3 kills most points).

## 3. Rejected candidate list from the strategy review (for the next session's memory)

| Candidate | Verdict | Reason |
| :--- | :--- | :--- |
| Level-3 type-limit SDP by 25 pair /172 triple types | **Do not use as stated** | Those are local $B_1$ orbit counts, not the n-level Lasserre variable set (compositions grow with n). Actual Las3 n=3 has 15,444 states; the quoted 35.1275 is a different three-point bound. Only restate after fixing definitions; expensive and likely θ-tight. |
| HOC k-shell containers | **Not a main track** | G_{n,<β} keeps low-weight edges; the ghost has rate θ. Containers would need to use rare exact conflict—currently restatement. Keep only the [[23,14]]_7 cleaning probe. |
| Topological connectivity | **Diagnostic only** | η≤α can only prove equality, not strictness; no product/join inequality known. |
| Uniform O_p on C₇ | **Closed numerically** | Locks at 3.5 (archive). Weighted version needs definition. |
| PSD sign-rank | **Swing** | finite n=2 beat exists, but no all-n lower engine and n=3 is far above θ³. |
| Octonion associator cocycle rank | **Speculation only** | no defined invariant, no C5/G27 calibration, no multiplicity; do not fund before a definition. |
| Modular Loewy/Jordan valuation | **Low priority** | earlier characteristic-7 rank signals were weak; no extensive-defect inequality. |
| Nonstationary JSR/substitution | **Equality-side, low near-term** | valid escape from single-matrix Perron barrier, but no compatible switching family has been exhibited (C5 probe saturated at 3.0). |
| FST/cohomomorphism etc. | **Unfunded now** | read the Step-19/Step-21 archives before reviving; no explicit new object is yet written. |

## 4. How the next session should run

1. Run the premise check in `PICKUP.md`; read `HANDOFF.md`, this file, and `memory/WORKING_STATE.md`. Use `scripts/archive_search.py` before naming a mechanism. Do not read the giant archive whole.
2. Start **Track W** and **Track M** as independent campaigns in parallel (or two agents). Use the existing `research_index.py --new` flow; keep one owner per file. The first useful outputs are *definitions and small exact/LP checks*, not big numbers.
3. Keep a **track ledger** in the campaign README: `claim → exact target → least falsifier → calibration → status`. A negative screen = kill only the tested relaxation, not the field.
4. Run heavy SDP/SAT on wick (`/home/callard/shannon`, `.venv`), local only for small symbolic work. Use two solvers or exact rational certificates; mark finite one-shot numerical outputs as numerical, never as Θ bounds.
5. If a route gives a numerical gap: try to extract an all-n structural certificate before spending more compute. If all show θ-tight, return to `HANDOFF.md` and choose the next track; do not drift back to the split-closure hierarchy.
6. The final deliverables of a session are: a campaign README with claims statuses, a short state update in `memory/WORKING_STATE.md` (state only, no diary), and a new `HANDOFF.md`/plan if the frontier changed.

## 5. Immediate first moves (short list)

1. Verify the weighted-C5 reduction and constants from Step 21; write the exact finite LP/SDP definitions before coding.
2. Compute the smallest type-refined weighted bounds at P* (n=2 first); calibrate uniform C5 and W32.3/G27 where applicable.
3. Pull the Cycle-21 mixed-LM definition and check its convexity/affineness at d=4..6; do not confuse Ψ with ordinary θ.
4. If neither gives a new signal, read the exact Stage-41 tensor-boundary statements and start Track T with one written scalar candidate; don't hand-wave about ‘border rank’.
5. In parallel, if you touch the C1 route, attempt one all-n inequality — not another multistart.
