# `Theta(C7)` New-Mathematics Invention Lab — Charter

**Single Objective:** Invent genuinely brand-new mathematical mechanisms to prove
$$\Theta(C_7) \;<\; \vartheta(C_7) = \frac{7\cos(\pi/7)}{1+\cos(\pi/7)} \approx 3.3176672074.$$
*(Current proven bracket: `3.258839180620259 <= Theta(C_7) <= 3.317667207395`.)*

---

## The 4 Non-Negotiable Mathematical Gates

Every candidate bound or theorem must pass (or explicitly measure its distance from passing) all four gates:

1. **`G1` ($C_5$ Soundness):** Cannot beat $\Theta(C_5) = \sqrt{5} \approx 2.236068$. Any valid proof mechanism MUST exploit what distinguishes $C_7 \not\cong \overline{C_7}$ from self-complementary $C_5$.
2. **`G2` (Complement-Product Lock & Nonlinearity):** Any $\boxtimes$-submultiplicative graph invariant $f \ge \Theta$ MUST satisfy $f(C_7)\,f(\overline{C_7}) \ge 7$. Because $\vartheta(C_7)\vartheta(\overline{C_7}) = 7$ is tight, beating `3.317667` on $C_7$ **mathematically forces $f(\overline{C_7}) > \vartheta(\overline{C_7}) = 2.109916$** (breaking Hilbert/PSD self-duality!). Direct $n$-dimensional arguments on $C_7^{\boxtimes n}$ must hold for **arbitrary nonlinear independent sets** $I \subset (\mathbb{Z}/7\mathbb{Z})^n$, not just linear codes.
3. **`G3` (Asymptotic / Product Soundness):** Either provably $\boxtimes$-submultiplicative ($f(G \boxtimes H) \le f(G)\,f(H)$) OR a genuine $n \to \infty$ upper bound on $\alpha(C_7^{\boxtimes n})^{1/n}$ (never a finite-power $C_7^2$ / $C_7^3$ drop that fails to tensorize).
4. **`G4` (Beats Lovász):** Strictly `< 3.3176672074` asymptotically (all graph invariants checked against `/mnt/nvme2tb/shannon_exact_attack/agent6_synthesis/gate_harness.py` via `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/benchmark_kit.py`).

---

## THE ANTI-TREADMILL RULE (STRICTLY ENFORCED BY `@gate-critic`)

- **ZERO CREDIT for barrier / no-go papers on known textbook relaxations.** Do NOT waste cycles re-studying or proving impossibility results for Lasserre (`Las_k`, `Las_k^+`), Schrijver $\vartheta'$, Krivine–Stengle/Sherali–Adams, quantum `NPA_k`/`CPSD`, 1-copy Haemers/Strassen/CVZ 3-tensor fitting functionals, Schatten-$p$ projector pinching, copositive cones, DSW operator-system cones, or linear-code parity hyperplanes — those are already ruled out.
- **Required Deliverables (Every Invention Cycle):**
  1. Invent and computationally prototype at least **2 genuinely new mathematical constructions** targeting $\Theta(C_7) < \vartheta(C_7)$.
  2. Test them quantitatively on $C_5, C_7, \overline{C_7}$ (and/or optimal nonlinear independent sets $C_5^2(5)$ vs $C_7^2(10), C_7^3(33), C_7^4(108)$ via `benchmark_kit.py`).
  3. Score **`G1`–`G4`** honestly (report exact numbers, no hand-waving).
  4. Propose concrete **structural mutations** to push closer to `< 3.3176672074` AND `<` -> `>` on $\overline{C_7}$ (`> 2.109916`), plus a **`Cross-Pollination Bridge`** to at least one peer track.

---

## Engineering & Safety Hygiene

- Every script MUST run standalone with `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1`, `-B -u -W error`, `prlimit --as=2147483648` (`<= 2 GiB`), zero warnings, clean exit `0` (clean up `__pycache__` and temporary probes).
- Never edit `papers/paper/`, `papers/arxiv_paper_c7_lower/`, `ShannonC7/`, or `research/01_spectral_and_upper_atlas/upper_attack_v6/`. Put all new work in `/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/`.
- Keep `@verifier-lean` parked at zero cost until a candidate passes `G1`–`G4` strictly `< 3.3176672074`.
