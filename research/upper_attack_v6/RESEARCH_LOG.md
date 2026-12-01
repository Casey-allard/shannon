# `upper_attack_v6` Research Lab Log

**Objective:** Iterative, multi-generation adversarial mathematical research swarm attacking the upper bound $\Theta(C_7) < \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074$ (or discovering decisive Tier 2/Tier 3 structural breakthroughs).

## Lab Charter & Breakthrough Tiers
- **Tier 1 (Moonshot):** Rigorous asymptotic upper bound strictly `< 3.3176672074` (or proof that $\Theta(C_7) = \vartheta(C_7)$).
- **Tier 2 (Major Stepping Stone):** Any genuinely new $\boxtimes$-submultiplicative invariant $\varphi$ achieving BOTH $\varphi(C_7^c) > 2.109916264$ AND $\varphi(C_7) < 3.5$, OR a rigorous new asymptotic structural theorem constraining near-Lovász sequences $S_d \subset C_7^d$ with $|S_d| \ge (\vartheta(C_7) - \varepsilon)^d$.
- **Tier 3 (Structural / Conditional):** Conditional theorem ("if extremal $C_7^d$ codes satisfy $P$, then $\Theta(C_7) \le \vartheta(C_7) - \delta$") or decisive resolution of a known open corner (e.g., $\mathrm{minrk}_{\mathbb{F}_p}(C_7^{\boxtimes 3}) \le 36$).

## Generation Protocol (4 Phases per Generation)
1. **Phase A (Propose):** `theorist-fourier`, `theorist-spectrum`, and `theorist-wild` post complete mathematical proposals in `gen{N}/{fourier,spectrum,wild}/`.
2. **Phase B (Numerical Probe):** `oracle-coder` tests quantitative scaling and sanity benchmarks in `gen{N}/oracle/`.
3. **Phase C (Red-Team Surgical Attack):** `red-team` checks soundness, scaling, and hidden collapses in `gen{N}/redteam/`, returning **Surgical Obstruction Diagnoses** (minimal counterexample + exact mechanism + patch target).
4. **Phase D (Mandatory Repair / Mutation Round):** Theorists respond directly to `red-team` diagnoses to repair, mutate, or cross-pollinate surviving mechanisms before Generation Gate synthesis and Git commit.

---

## Generation 0 — Baseline & Archive
- Archived `discovery_v5` reports and metrics JSONs into `research/discovery_v5_archive/`.
- Codified `PRIOR_BARRIERS_INDEX.md` covering Lean-verified bounds, M6.3 barriers (B1–B5), and `discovery_v5` M1–M6 results + Active-Mode Conservation Law.
- Initialized `gen1/` workspace and launched 5-agent adversarial research swarm (`theorist-fourier`, `theorist-spectrum`, `theorist-wild`, `oracle-coder`, `red-team`) pinned to `gemini-4-neon-high`.
