# C7 DISCOVERY LAB — SEAT BRIEF (v1, 2026-12-17)

**Objective.** Decide $\Theta(C_7)$: either $\Theta(C_7)<\vartheta(C_7)$ or $\Theta(C_7)=\vartheta(C_7)$. Produce a genuinely new mechanism/object, or a decisive no-go. This is not a survey exercise.

**Known corridor (unchanged).** $3.2588407547461085<\Theta(C_7)\le\vartheta(C_7)=3.3176672073940954$; $\alpha_1=3,\alpha_2=10,\alpha_3=33$; $\alpha_4\in[108,112]$; theta is cubic, so $\alpha_n<\vartheta^n$ for all finite $n$.

**What is live after Phase 5 (2026-12-17).**
- **IT-GAP/LC (weakened).** $m_n(s)=\min_{p\in\Delta}p^T W_s^{\otimes n}p$, $W_s=I+sA$, $s\in[u_1,.60]$, $u_1=1/(2\cos(\pi/7))$. LC means $s\mapsto\log m_n(s)$ concave. Envelope-identity leaf $\Phi_n=2\langle u,(K|_T)^{-1}u\rangle-(\mathrm{Var}_q a-E_q a)\ge0$ at every minimiser. Sufficient: $\Theta_n=2\mathrm{Var}_p(h)-(\mathrm{Var}_q a-E_q a)\ge0$; CS form; $C_m$ hierarchy. P1 block saturation is FALSE on $(.595688,1]$ (33-code branch). $n=2$ global optimality (G2) open: K2 dual gap $1.35e-4$ at .60; SP all-n open.
- **$\theta$-rank.** $L_2\ge3.27208497$ unconditional; $\tau=(2,3,\ge3,\ge3)$; $\tau(3)$ blocked by a $15,444^2$ block.
- **MH-1 exchangeable local-limit consistency.** Definition recovered: $\Lambda(G,q)=H(q)+\max_{x\in TH(G)}\sum_v q_v\log x_v$; max $=\log\vartheta(G)$; $P_k=$ normalized max face of $TH(G^k)$. Claim: if $\Theta=\theta$, an exchangeable consistent family $q_k\in P_k$ exists; finite-$k$ infeasibility would prove $\Theta<\theta$. (Untested; check for triviality before investing.)
- **Branch A / new spectral point (Face I)**: no engine. **New all-n certificate (Face II)**: open. Reopening a closed lane requires explicitly naming and breaking the assumption that killed it.

**Closed families (do not re-run without a new assumption-breaking idea).** Lovasz/Schrijver theta; fractional Haemers/projective rank; theta_alpha; Vrana; Delsarte/Q-psi type LP strength-blind d<=12; scalar-profile theta-ceiling d<=4; DNN for mixed-LM; fixed-level Lasserre; entropy/SDPI; 1RSB/RG/Lee-Yang; arithmetic/valuation/height/Galois/7-adic; additive/topological/Lefschetz; bias/R0; tracial n<=4; Li O(C7) cheap fits. See reassessment and ledgers for why.

**Required readings (targeted, not whole archives).**
1. `docs/REASSESSMENT_2026-12-17.md` (68 lines).
2. `research/07_mechanism_campaigns/operation_c7_crash/PHASE5_SYNTHESIS.md` (33 lines).
3. At least two other seat memos in `research/07_mechanism_campaigns/c7_discovery_lab/seats/` once they exist; add one explicit fusion or adversarial note in your memo (say which two).
4. For prior-art: `PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B scripts/archive_search.py "<phrase>"` (also try underlying primitives). Prior hits are diagnostic, not a ban. Cite file + line.

**Deliverable.** Write `research/07_mechanism_campaigns/c7_discovery_lab/seats/<your-seat>.md` (do not edit ledgers; lead integrates). Use the required mechanism card template:
- ID / one-sentence claim; field/analogy source.
- Exact claim and quantifiers.
- Old no-go it escapes; hidden assumption broken.
- Closure shape: S (all-n sequence bound), W (spectral witness), D (theta-rank dichotomy), R (contradiction from Theta=theta), A (construction).
- Nearest prior (archive search hit + line), path to Theta(C7).
- First decisive test (cheap, calibration, expected outcome), kill criterion.
- Tags [Proved]/[Numerical]/[Idea]/[Conjecture]/[Refuted].

Produce **2-4 mechanism cards**, not a survey. Add a short 'falsifier I would run first' and 'why this is not a re-run' section. State clearly if a card collapses under your own first check — a sharp no-go is a valid result.

**Conduct.** Work on wick CPU via ssh for compute; never use the RTX 4090. No arbitrary time/compute caps, no quit talk. Never promote a finite-$n$ datum to an asymptotic claim. Calibration: C5 must not be over-killed; use G27/W32.3 where relevant; dual-solver checks for any new numerical claim. Record errors openly.

**Communication.** Return a <=150-word summary plus the memo path. The lead will run a cross-pollination round: each seat must read at least two other memos and append a fusion/adversarial note.
